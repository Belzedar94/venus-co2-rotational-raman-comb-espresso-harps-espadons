"""Core of the Venus CO2 rotational Raman test.

Every spectrum is put on one wavenumber grid (nu, step 0.25 cm-1, 3900 to 6800 A) after division by a
running pseudo-continuum. Venus is then fitted, window by window, with the spectrum of a lifeless mirror (R)
plus a small amount of the same mirror spectrum moved in energy by CO2 Raman scattering.

No BLAS call is used in the fits (einsum loops and small dense solves only), so results do not depend on
the number of threads.
"""
import os
for _k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np
from scipy.ndimage import gaussian_filter1d as gf, percentile_filter

C_KMS = 299792.458
KB = 0.695034800          # cm-1 per K (CODATA)
B0 = 0.39022              # cm-1, rotational constant of 12C16O2 (Herzberg; HITRAN ground state 0.390219)
DV = 0.6                  # km/s, step of the logarithmic wavelength grid
D = 0.25                  # cm-1, step of the wavenumber grid
G = np.exp(np.arange(np.log(3860.), np.log(7870.), DV / C_KMS))      # vacuum wavelength, A
nu = np.arange(1e8 / 6800, 1e8 / 3900, D)                           # wavenumber, cm-1
lam = 1e8 / nu
# strong lines of our own air and two chromospheric lines that differ between dates
MASK_A = [(3930, 3937), (3965, 3972), (5870, 5990), (6270, 6340), (6460, 6605), (6860, 6960), (7150, 7350), (7585, 7720), (7810, 7870)]
_M = np.ones(len(G), bool)
for _a, _b in MASK_A:
    _M &= ~((G > _a) & (G < _b))
GOOD = np.interp(lam, G, _M.astype(float)) > .99
ONE = np.ones(len(nu))


def to_nu(s):
    return np.interp(lam, G, s)


def continuum(f, n=400):
    """running 95 percent level: 400 pixel (240 km/s) blocks, 70 percent filter, light smoothing"""
    m = len(f) // n
    e = np.percentile(f[:m * n].reshape(m, n), 95, axis=1)
    x = np.arange(m) * n + n / 2
    e = gf(percentile_filter(e, 70, 9), 3)
    return np.interp(np.arange(len(f)), x, e)


def velocity(a, r):
    """shift in km/s that moves spectrum a onto r (both on the log grid), parabola through the correlation peak"""
    a = a - a.mean(); r = r - r.mean(); N = len(a)
    cc = np.fft.irfft(np.fft.rfft(a, 2 * N) * np.conj(np.fft.rfft(r, 2 * N)))
    j = int(np.argmax(cc)); y = cc[[(j - 1) % (2 * N), j, (j + 1) % (2 * N)]]
    return ((j if j < N else j - 2 * N) + .5 * (y[0] - y[2]) / (y[0] - 2 * y[1] + y[2])) * DV


def normalise(w, f, ref):
    """wavelength + flux -> continuum-divided spectrum on G at the velocity of ref"""
    ok = np.isfinite(f) & (w > 3840) & (w < 7890)
    lw, f = np.log(w[ok]), f[ok].astype(float)
    on = lambda v: gf(np.interp(np.log(G) + v / C_KMS, lw, f), 2.2 / DV)
    s = slice(np.searchsorted(G, 5400), np.searchsorted(G, 5800))
    q = on(0.); n = q / np.maximum(continuum(q), 1e-30)
    v = velocity(n[s], ref[s])
    q = on(v)
    return q / np.maximum(continuum(q), 1e-30), v


# ---------------------------------------------------------------- Raman line lists
def raman_lines(B=B0, T=240., even=True, odd=False, wodd=0., Jmax=100):
    """rotational Raman lines: (shift in cm-1, weight). Negative shift = photon lost energy (Stokes).
    even=True, odd=False is 12C16O2: the two spinless 16O nuclei forbid odd J."""
    J = np.arange(Jmax)
    g = np.where(J % 2 == 0, 1. if even else 0., 1. if odd else wodd)
    p = g * (2 * J + 1) * np.exp(-B * J * (J + 1) / KB / T); p = p / p.sum(); o = []
    for j in J:
        if p[j] < 1e-5:
            continue
        o.append((-B * (4 * j + 6), p[j] * 3 * (j + 1) * (j + 2) / (2 * (2 * j + 1) * (2 * j + 3))))
        if j > 1:
            o.append((B * (4 * j - 2), p[j] * 3 * j * (j - 1) / (2 * (2 * j + 1) * (2 * j - 1))))
    o = np.array(o); o[:, 1] /= o[:, 1].sum()
    return o


def n2_lines(T=280.):
    B, J = 1.98957, np.arange(90)
    p = np.where(J % 2 == 0, 6, 3) * (2 * J + 1) * np.exp(-B * J * (J + 1) / .695035 / T); p = p / p.sum(); o = []
    for j in J:
        if p[j] < 1e-5:
            continue
        o.append((-B * (4 * j + 6), p[j] * 3 * (j + 1) * (j + 2) / (2 * (2 * j + 1) * (2 * j + 3))))
        if j > 1:
            o.append((B * (4 * j - 2), p[j] * 3 * j * (j - 1) / (2 * (2 * j + 1) * (2 * j - 1))))
    o = np.array(o); o[:, 1] /= o[:, 1].sum()
    return o


def template(R, lines, env=0.):
    """mirror spectrum moved by every line: light arriving at nu came from nu - shift. env: extra Gaussian blur, cm-1"""
    out = np.zeros(len(R)); i = np.arange(len(R))
    for d, w in lines:
        out += w * np.interp(i - d / D, i, R)
    return gf(out, env / D) if env else out


def convolve_kernel(R, shift, weight):
    """same as template() for a dense kernel, through an FFT; edges hold the end value"""
    m = np.asarray(shift) / D; lo = np.floor(m).astype(int); fr = m - lo; H = int(np.abs(lo).max()) + 3
    k = np.zeros(2 * H + 1); np.add.at(k, lo + H, weight * (1 - fr)); np.add.at(k, lo + 1 + H, weight * fr)
    x = np.concatenate([np.full(H, R[0]), R, np.full(H, R[-1])]); n = len(x) + 2 * H + 1
    return np.fft.irfft(np.fft.rfft(x, n) * np.fft.rfft(k, n), n)[2 * H:2 * H + len(R)]


# ---------------------------------------------------------------- window fits
def _ortho(P):
    """orthonormal columns by Gram-Schmidt done twice (no BLAS)"""
    Q = np.zeros_like(P)
    for j in range(P.shape[1]):
        v = P[:, j].copy()
        for _ in range(2):
            if j:
                v = v - np.einsum('ij,j->i', Q[:, :j], np.einsum('ij,i->j', Q[:, :j], v))
        Q[:, j] = v / np.sqrt(np.einsum('i,i->', v, v))
    return Q


class Design:
    """Windows of L cm-1. In each window the mirror times a 4th order polynomial, its first derivative (x 1, x) and its
    second derivative are free, which absorbs colour, slope, velocity and line-broadening differences."""
    def __init__(self, R, rng=(1e8 / 6200, 1e8 / 4000), L=300., npoly=5, mask=None):
        M = GOOD if mask is None else mask
        R1 = np.gradient(R); R2 = np.gradient(R1); self.R = R; self.k = []; self.Q = []
        for a in np.arange(rng[0], rng[1] - L + 1, L):
            k = np.where((nu >= a) & (nu < a + L) & M)[0]
            if len(k) < .5 * L / D:
                continue
            x = (nu[k] - a - L / 2) / (L / 2)
            self.k.append(k); self.Q.append(_ortho(np.stack([R[k] * x ** j for j in range(npoly)] + [R1[k], R1[k] * x, R2[k]], 1)))

    def proj(self, v):
        return [v[k] - np.einsum('ij,j->i', Q, np.einsum('ij,i->j', Q, v[k])) for k, Q in zip(self.k, self.Q)]


def stack(Ts):
    """list of projected templates -> per window matrices"""
    return [np.stack([t[j] for t in Ts], 1) for j in range(len(Ts[0]))] if Ts else None


def gls(Y, K, sg=None, good=None):
    """robust linear fit of projected data Y (list of windows) with projected templates K.
    Noise per window from the scatter of the residuals, inflated by their autocorrelation; 4 sigma clipping."""
    nw = len(Y); N = K[0].shape[1] if K is not None else 0; p = np.zeros(N); A = None
    res = lambda j: Y[j] - np.einsum('ij,j->i', K[j], p) if N else Y[j]
    for it in range(4):
        A = np.zeros((N, N)); b = np.zeros(N)
        for j in range(nw):
            r = res(j)
            s = 1.4826 * np.median(np.abs(r)) + 1e-9 if sg is None else sg[j]
            g = (np.abs(r) < 4 * s if (it and N) else np.ones(len(r), bool)) if good is None else good[j]
            if N:
                k = K[j][g]; A += np.einsum('ij,ik->jk', k, k) / s ** 2; b += np.einsum('ij,i->j', k, Y[j][g]) / s ** 2
        if N:
            p = np.linalg.solve(A, b)
    ch = 0.; ss = []; gs = []; per = []
    for j in range(nw):
        r = res(j); s = 1.4826 * np.median(np.abs(r)) if sg is None else sg[j]
        g = np.abs(r) < 4 * s if good is None else good[j]; rr = r[g]
        if sg is None:
            x = rr - rr.mean(); v = np.einsum('i,i->', x, x) + 1e-300
            ac = 0.
            for l in range(1, 8):
                a_, b_ = rr[:-l] - rr[:-l].mean(), rr[l:] - rr[l:].mean()
                ac += np.einsum('i,i->', a_, b_) / np.sqrt(np.einsum('i,i->', a_, a_) * np.einsum('i,i->', b_, b_))
            s = s * np.sqrt(max(1., 1 + 2 * ac))
        ss.append(s); gs.append(g); per.append(np.einsum('i,i->', rr, rr) / s ** 2); ch += per[-1]
    return p, ch, ss, gs, (np.sqrt(np.diag(np.linalg.inv(A))) if N else None), per


def pair(Y, KA, KB_):
    """two rival models judged with the same noise and the same pixels (taken from the first)"""
    _, _, s, g, _, _ = gls(Y, KA)
    a = gls(Y, KA, s, g); b = gls(Y, KB_, s, g)
    return a, b


# ---------------------------------------------------------------- the frozen comb test
SCAN = np.round(np.arange(.86, 1.145, .02), 2)


class CombTest:
    def __init__(self, R, mask=None, T=240.):
        self.R = R; self.D = Design(R, mask=mask); P = self.D.proj
        self.co = template(R, raman_lines(T=T)); self.env = template(R, raman_lines(T=T), 2.); self.odd = template(R, raman_lines(T=T, even=False, odd=True)); self.all = template(R, raman_lines(T=T, even=True, odd=True))
        self.pco, self.penv, self.podd, self.pall, self.pone = P(self.co), P(self.env), P(self.odd), P(self.all), P(ONE)
        self.psc = [P(template(R, raman_lines(B0 * q, T / q))) for q in SCAN]
        self.bands = []
        for a, b in ((3900, 4400), (4700, 5300)):
            d = Design(R, (1e8 / b, 1e8 / a + 1), 300., mask=mask); self.bands.append((d, stack([d.proj(self.co), d.proj(ONE)])))

    def run(self, y):
        Y = self.D.proj(y); one = self.pone; c = []
        for k in self.psc:
            a, _ = pair(Y, stack([k, one]), stack([self.penv, one])); c.append(a[1])
        c = np.array(c); m, e = pair(Y, stack([self.pco, one]), stack([self.penv, one])); m2, o = pair(Y, stack([self.pco, one]), stack([self.podd, one])); m3, al = pair(Y, stack([self.pco, one]), stack([self.pall, one]))
        f = []
        for d, K in self.bands:
            q = gls(d.proj(y), K); f.append([float(q[0][0] * 100), float(q[4][0] * 100)])
        s = gls(Y, stack([one]))
        return dict(best=float(SCAN[c.argmin()]), next=float(np.sort(c)[1] - c.min()), scan=[float(v - c.min()) for v in c], env=float(e[1] - m[1]), odd=float(o[1] - m2[1]), allJ=float(al[1] - m3[1]),
                    comb=float(m[0][0] * 100), comb_err=float(m[4][0] * 100), smooth=float(m[0][1] * 100), fill=float(s[0][0] * 100), blue=f[0], red=f[1])


def shift_nu(a, v):
    """+v km/s: lines appear redder"""
    return np.interp(np.log(nu) + v / C_KMS, np.log(nu), a)


VS = np.r_[np.arange(-30, -3.9, 1), np.arange(4, 30.1, 1)]


class SkyCombTest(CombTest):
    """same test with daytime sky in the model: the mirror at the sky velocity plus its N2 Raman copy"""
    def __init__(self, R, mask=None):
        super().__init__(R, mask); n2 = template(R, n2_lines(280.)); P = self.D.proj
        self.sky = [[P(shift_nu(R, v)), P(shift_nu(n2, v))] for v in VS]

    def run(self, y):
        Y = self.D.proj(y); one = self.pone; K = [stack([one, self.pco] + s) for s in self.sky]
        c = [gls(Y, k)[1] for k in K]; _, _, s, g, _, _ = gls(Y, K[int(np.argmin(c))])
        iv = int(np.argmin([gls(Y, k, s, g)[1] for k in K])); sk = self.sky[iv]
        _, _, s, g, _, _ = gls(Y, stack([self.pco, self.penv, self.pall, one] + sk)); f = lambda t: gls(Y, stack([t, one] + sk), s, g)
        c = np.array([f(k)[1] for k in self.psc]); m, e, o, al = f(self.pco), f(self.penv), f(self.podd), f(self.pall)
        return dict(v=float(VS[iv]), best=float(SCAN[c.argmin()]), next=float(np.sort(c)[1] - c.min()), scan=[float(x - c.min()) for x in c], env=float(e[1] - m[1]), odd=float(o[1] - m[1]), allJ=float(al[1] - m[1]),
                    comb=float(m[0][0] * 100), comb_err=float(m[4][0] * 100), smooth=float(m[0][1] * 100), sky=float(m[0][2] * 100), skyN2=float(m[0][3] * 100))


def weighted_mean(S, snr):
    w = np.asarray(snr, float) ** 2
    return np.einsum('ij,i->j', np.asarray(S, float), w) / w.sum()
