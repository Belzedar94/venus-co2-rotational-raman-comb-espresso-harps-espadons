"""Monte Carlo of sunlight in the Venus atmosphere. Each photon carries the sum of its CO2 rotational Raman shifts.
No input is fitted to the line-filling data. Inputs and sources are listed in SOURCES and in report.md."""
import os
for _k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np

SOURCES = {
    'P(z), T(z)': 'Venus International Reference Atmosphere, Seiff et al. 1985, Adv. Space Res. 5(11), 3 (low latitude, rounded)',
    'CO2 refractive index, King factor': 'Sneep & Ubachs 2005, JQSRT 92, 293, eqs. for CO2 (index of Bideau-Mehu et al. 1973; last term numerator corrected to 0.1218145e-6, see He et al. 2021, ACP 21, 14927); F = 1.1364 + 25.3e-12 nu^2',
    'rotational Raman share': 'from the King factor: share = (3/4)(F-1)/F (Chance & Spurr 1997, Appl. Opt. 36, 5224; Long 2002). Anisotropy check: Penney, St. Peters & Lapp 1974, JOSA 64, 712',
    'Raman line width': 'half width 0.118 cm-1/bar at J=0 falling with J, 300 K (Schenk, Seeger & Leipertz 2005, Appl. Opt. 44, 6526, Table 1); T exponent 0.7 assumed; factor 0.5 tested',
    'cloud layers, nominal': 'standard cloud model of Haus, Kappel & Arnold 2016, Icarus 272, 178 (doi:10.1016/j.icarus.2016.02.048), Table 1: number density profiles of modes 1, 2, 2p, 3 times our Mie extinction. Published check values at 0.55 um (their Table 2): total depth 34.72, unit depth at 70.45 km',
    'cloud layers, layered case': 'Esposito et al. 1983 (in Venus, Univ. Arizona Press), as tabulated by Kane et al. 2018 (arXiv:1804.05889, Table 1): upper 6-8, middle 8-10, lower 6-12; upper haze 0.2-1. This was our first layout; its top (unit depth near 65 km) is too low against published cloud tops of 70-75 km (Ignatiev et al. 2009, JGR 114, E00B43; Perez-Hoyos et al. 2018, JGR Planets 123, 145)',
    'hot band': 'share of CO2 molecules in excited bending states from harmonic levels 667.4 and 1333 cm-1; these have odd and even J, so half of their lines fall midway between the ground state lines',
    'particle sizes': 'log-normal modes of Crisp 1986, Icarus 67, 484: mode 1 (0.30 um, 1.56), 2 (1.0, 1.29), 2p (1.4, 1.23), 3 (3.65, 1.28)',
    'droplet index': '1.44, no absorption (75-85 percent H2SO4, Palmer & Williams 1975, Appl. Opt. 14, 208; Hansen & Hovenier 1974)',
    'upper cloud absorber': 'spread through 57-71 km and scaled so that the model Bond albedo equals the measured one: Irvine et al. 1968, AJ 73, 807, Table XII (low) and Mallama et al. 2017, Icarus 282, 19, geometric albedo times phase integral (high); nominal is the mean',
    'deep blue absorption': 'S3 18 ppt and S4 6 ppt at 10-19 km, 11 and 4 ppt at 0-10 km (Krasnopolsky 2013, Icarus 225, 570); cross sections S3 6e-17 (400 nm), 6e-19 (500), S4 1.5e-17 (450), 8e-17 cm2 (500) (Krasnopolsky 1987, Adv. Space Res. 7(12), 25), Gaussian interpolation',
    'surface albedo': '0.10 (Golovin et al. 1983; Pieters et al. 1986, Science 234, 1379)',
}
Z = np.array([0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 100.])
P = np.array([92.1, 66.65, 47.39, 33.04, 22.52, 14.93, 9.851, 5.917, 3.501, 1.979, 1.066, .5314, .2357, .09765, .0369, .01363, .00476, .00151, .000374, .0000266])
TK = np.array([735, 697, 658, 621, 579, 537, 497, 455, 417, 385, 350, 302, 263, 243, 230, 215, 197, 181, 169, 175.])
BZ = 0.39022


def index_minus_1(lnm):
    s2 = (1e7 / lnm) ** 2                                             # cm-2; 288.15 K, 1013.25 hPa
    return 1.1427e3 * (5799.25 / (128908.9 ** 2 - s2) + 120.05 / (89223.8 ** 2 - s2) + 5.3334 / (75037.5 ** 2 - s2) + 4.3244 / (67837.7 ** 2 - s2) + .1218145e-6 / (2418.136 ** 2 - s2))


def king(lnm):
    return 1.1364 + 25.3e-12 * (1e7 / lnm) ** 2


def rayleigh_cm2(lnm):
    n = 1 + index_minus_1(lnm); N = 2.546899e19; s = 1e7 / lnm
    return 24 * np.pi ** 3 * s ** 4 / N ** 2 * ((n * n - 1) / (n * n + 2)) ** 2 * king(lnm)


def raman_share(lnm):
    return .75 * (king(lnm) - 1) / king(lnm)


def bond_albedo(lnm, which='nominal'):
    lo = np.interp(lnm, [314.7, 359., 392.6, 415.5, 457.3, 501.2, 626.4, 729.7], [.44, .52, .55, .65, .75, .78, .94, .93])
    hi = np.interp(lnm, [365., 440., 550., 640., 700.], [.348 * 1.256, .658 * 1.256, .689 * 1.348, .955, .955])
    return {'low': lo, 'high': max(lo, hi), 'nominal': .5 * (lo + max(lo, hi))}[which]


def sulfur_tau(lnm):
    """vertical absorption depth per layer (0-10 km, 10-19 km)"""
    s3 = 6e-17 * np.exp(-.5 * ((lnm - 400) / 32.95) ** 2); s4 = 9.87e-17 * np.exp(-.5 * ((lnm - 525) / 38.6) ** 2)
    col = lambda a, b: (np.exp(np.interp(a, Z, np.log(P))) - np.exp(np.interp(b, Z, np.log(P)))) * 1e6 / 887. / (43.45 * 1.66054e-24)
    return col(0, 10) * (11e-12 * s3 + 4e-12 * s4), col(10, 19) * (18e-12 * s3 + 6e-12 * s4)


# ------------------------------------------------------------------ Mie scattering (Bohren & Huffman)
def mie_phase(x, m, mu):
    nmax = int(x + 4 * x ** (1 / 3.) + 2); nmx = int(max(nmax, abs(m * x)) + 16); d = np.zeros(nmx + 1); y = m * x
    for n in range(nmx, 0, -1):
        d[n - 1] = n / y - 1 / (d[n] + n / y)
    psi0, psi1, chi0, chi1 = np.cos(x), np.sin(x), -np.sin(x), np.cos(x); S1 = np.zeros(len(mu), complex); S2 = S1.copy(); pi0 = np.zeros(len(mu)); pi1 = np.ones(len(mu)); q = 0.
    for n in range(1, nmax + 1):
        psi = (2 * n - 1) * psi1 / x - psi0; chi = (2 * n - 1) * chi1 / x - chi0; xi = psi - 1j * chi; xi1 = psi1 - 1j * chi1
        a = ((d[n] / m + n / x) * psi - psi1) / ((d[n] / m + n / x) * xi - xi1); b = ((m * d[n] + n / x) * psi - psi1) / ((m * d[n] + n / x) * xi - xi1)
        tau = n * mu * pi1 - (n + 1) * pi0; f = (2 * n + 1) / (n * (n + 1.)); S1 += f * (a * pi1 + b * tau); S2 += f * (a * tau + b * pi1); q += (2 * n + 1) * (a + b).real
        pi1, pi0 = ((2 * n + 1) * mu * pi1 - (n + 1) * pi0) / n, pi1; psi0, psi1, chi0, chi1 = psi1, psi, chi1, chi
    return .5 * (abs(S1) ** 2 + abs(S2) ** 2), 2 * q / x ** 2            # intensity, extinction efficiency


def mode_phase(lnm, r, sig, mu, m=1.44, nr=60):
    lr = np.linspace(-3, 3, nr) * np.log(sig); rr = r * np.exp(lr); n = np.exp(-.5 * (lr / np.log(sig)) ** 2); I = 0.; e = 0.
    for a, w in zip(rr, n):
        x = 2 * np.pi * a * 1e3 / lnm; p, q = mie_phase(x, m, mu); I = I + w * p; e += w * q * np.pi * a * a
    g = np.gradient(mu); return I / np.sum(I * g), e / n.sum()         # unit phase function, mean extinction area in um2


_MU = -np.cos(np.linspace(0, np.pi, 2001))
_cache = {}


MODES = ((.30, 1.56), (1.0, 1.29), (1.4, 1.23), (3.65, 1.28))            # 1, 2, 2p, 3: radius in um, width


def cloud_optics(lnm):
    """per mode: inverse cumulative scattering cosine, asymmetry, mean extinction cross section in cm2"""
    if lnm in _cache:
        return _cache[lnm]
    out = []; gs = []; ce = []; u = np.linspace(0, 1, 8193)
    for r, sg in MODES:
        p, e = mode_phase(lnm, r, sg, _MU); c = np.concatenate([[0], np.cumsum(.5 * (p[1:] + p[:-1]) * np.diff(_MU))]); c /= c[-1]; q = np.interp(u, c, _MU); out.append(q.astype('f4')); gs.append(float(q.mean())); ce.append(e * 1e-8)
    _cache[lnm] = (np.array(out), gs, np.array(ce))
    return _cache[lnm]


def haus_profile(z, up=0.):
    """number densities (cm-3) of modes 1, 2, 2p, 3 at height z (km); up lifts the top of modes 1 and 2"""
    out = []
    for zb, zc, hu, hl, n0, lift in ((49., 16., 3.5, 1., 193.5, 1), (65., 1., 3.5, 3., 100., 1), (49., 11., 1., .1, 50., 0), (49., 8., 1., .5, 14., 0)):
        if lift:
            zc = zc + up if zb < 60 else zc; zb = zb if zb < 60 else zb + up
        n = np.where(z > zb + zc, n0 * np.exp(-(z - zb - zc) / hu), np.where(z < zb, n0 * np.exp(-(zb - z) / hl), n0)); t = 80. + up
        if lift:                                      # upper scale height 2 km above 80 km (note b of the table)
            n = np.where(z > t, n0 * np.exp(-(t - zb - zc) / hu) * np.exp(-(z - t) / 2.), n)
        out.append(np.where(z < 40, 0, n))
    return np.array(out)


# ------------------------------------------------------------------ Raman line sampling
TG = np.arange(160., 761., 40.)


def _line_tables():
    J = np.arange(0, 140, 2); sh = np.concatenate([-BZ * (4 * J + 6), BZ * (4 * J - 2)]); JJ = np.concatenate([J, J]); cum = []
    for T in TG:
        p = (2 * J + 1) * np.exp(-BZ * J * (J + 1) / .6950348 / T); p = p / p.sum()
        w = np.concatenate([p * 3 * (J + 1) * (J + 2) / (2 * (2 * J + 1.) * (2 * J + 3)), np.where(J > 1, p * 3 * J * (J - 1) / (2 * (2 * J + 1.) * np.maximum(2 * J - 1., 1)), 0)]); c = np.cumsum(w); cum.append(c / c[-1])
    m = np.abs(JJ); gam = 1e-3 * np.maximum(118.06 - 7.2798e-2 * m - 3.4403e-2 * m ** 2 + 4.9322e-4 * m ** 3 - 2.0413e-6 * m ** 4, 55.)
    return sh, gam, np.array(cum)


LSH, LGAM, LCUM = _line_tables()


def hot_share(T):
    """share of molecules in excited vibrational states (bending mode counted twice, symmetric stretch once)"""
    h = 1.438777
    return 1 - (1 - np.exp(-h * 667.4 / T)) ** 2 * (1 - np.exp(-h * 1333. / T))


def atmosphere(lnm, layout='haus', upper=1., lower=1., up=0., haze=.5, uvabs=0., deep=1., floor=0):
    z = np.linspace(0, 100, 2001); dz = 5e3; p = np.exp(np.interp(z, Z, np.log(P))); T = np.interp(z, Z, TK); n = p * 1e6 / (1.380649e-16 * T); ray = .965 * n * rayleigh_cm2(lnm) * dz
    c = np.zeros((4, len(z)))
    if layout == 'haus':
        c = haus_profile(z, up) * cloud_optics(lnm)[2][:, None] * dz * np.array([upper, upper, lower, lower])[:, None]
    else:                                             # three uniform decks and a haze (Esposito et al. 1983)
        tau_u, tau_m, tau_l = 7. * upper, 9. * lower, 9. * lower
        k = (z >= 56.5) & (z < 70); w = np.exp(-(z[k] - 56.5) / 4.5); cu = np.zeros_like(z); cu[k] = tau_u * w / w.sum(); k = z >= 70; w = np.exp(-(z[k] - 70) / 4.5); cu[k] += haze * w / w.sum(); c[0] = .15 * cu; c[1] = .85 * cu
        k = (z >= 50.5) & (z < 56.5); c[2, k] = .5 * tau_m / k.sum(); k = (z >= 47.5) & (z < 50.5); c[2, k] = .5 * tau_l / k.sum(); c[3] = c[2]
    ab = np.zeros_like(z); k = (z >= 57) & (z < 71 + up); ab[k] = uvabs * (c[0] + c[1])[k] / (c[0] + c[1])[k].sum(); a1, a2 = sulfur_tau(lnm)
    k = z < 10; ab[k] += deep * a1 * n[k] / n[k].sum(); k = (z >= 10) & (z < 19); ab[k] += deep * a2 * n[k] / n[k].sum()
    e = ray + c.sum(0) + ab
    if floor:                                         # test case: nothing exists under the cloud base (run() then uses a black ground)
        k = z >= 47.5; z, e, ray, ab, p, T = [q[k] for q in (z, e, ray, ab, p, T)]; c = c[:, k]
    ct = np.cumsum(c.sum(0)[::-1]); top = float(z[::-1][min(np.searchsorted(ct, 1.), len(z) - 1)])
    return dict(tau=np.r_[0, np.cumsum(e[::-1])], ray=(ray / e)[::-1], cl=(c / e)[:, ::-1], ab=(ab / e)[::-1], p=p[::-1], T=T[::-1], z=z[::-1], tray=float(ray.sum()), tcloud=float(ct[-1]), top=top)


def _cosine(a, b, u):
    """cosine distributed as a + b mu^2 (closed form)"""
    k = a / b; c = 3 * (2 * u - 1) * (k + 1 / 3.) ; q = c / 2; r = np.sqrt(q * q + k ** 3); return np.cbrt(q + r) + np.cbrt(q - r)


def run(lnm, N, seed, ground=.10, lw=1., **atm):
    """N photons over the sunlit disk. Returns escaping photons: phase angle, weight, total shift, number of Raman events, exit and entry cosines, deepest pressure."""
    A = atmosphere(lnm, **atm); ground = 0. if atm.get('floor') else ground; rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed))); R = lambda n: rng.random(n, dtype='f4')
    cdf = cloud_optics(lnm)[0]; tau = A['tau']; tm = float(tau[-1]); ray, ab, pr, TT = [A[k].astype('f4') for k in ('ray', 'ab', 'p', 'T')]; bnd = (A['ray'] + np.cumsum(A['cl'], 0)).astype('f4'); hot = hot_share(A['T']).astype('f4'); fr = raman_share(lnm); eps = 4.5 * (king(lnm) - 1)
    aC, bC = 180 + 13 * eps, 180 + eps
    # fast lookup of layer from optical depth
    ng = 200000; look = np.searchsorted(tau, np.linspace(0, tm, ng + 1), side='right') - 1; look = np.minimum(look, len(ray) - 1).astype('i4'); tau4 = tau.astype('f4')
    q = np.sqrt(R(N)); mu0 = np.maximum(np.sqrt(1 - q * q), 1e-3); d = np.stack([-np.sqrt(1 - mu0 ** 2), np.zeros(N, 'f4'), -mu0]).astype('f4'); sun = -d.copy(); t = np.zeros(N, 'f4'); w = np.ones(N, 'f4')
    nr = np.zeros(N, 'i2'); S = np.zeros(N, 'f4'); pm = np.zeros(N, 'f4'); pf = np.zeros(N, 'f4'); out = []
    ab1 = ab; keep = 1 - ab
    for it in range(20000):
        n = len(t); s = -np.log(1 - R(n)); t2 = t - s * d[2]; esc = t2 <= 0; gr = t2 >= tm
        if esc.any():
            i = np.where(esc)[0]; c = np.clip((d[:, i] * sun[:, i]).sum(0), -1, 1); out.append(np.stack([np.degrees(np.arccos(c)), w[i], S[i], nr[i], d[2, i], sun[2, i], pm[i], pf[i]]).astype('f4'))
        if gr.any():
            i = np.where(gr)[0]; u = np.sqrt(R(len(i))); f = 2 * np.pi * R(len(i)); su = np.sqrt(1 - u * u); d[0, i] = su * np.cos(f); d[1, i] = su * np.sin(f); d[2, i] = u; w[i] *= ground; t2[i] = tm * (1 - 1e-6); pm[i] = pr[-1]
        sc = ~esc & ~gr; k = np.where(sc)[0]
        j = look[np.minimum((t2[k] / tm * ng).astype('i4'), ng)]; j = np.where(t2[k] >= tau4[np.minimum(j + 1, len(ray))], np.minimum(j + 1, len(ray) - 1), j)
        w[k] *= keep[j]; m = len(k); r1 = R(m) * keep[j]; isr = r1 < ray[j]; md = np.minimum((r1 >= bnd[0, j]).astype('i1') + (r1 >= bnd[1, j]) + (r1 >= bnd[2, j]), 3); x = R(m); ct = np.empty(m, 'f4'); pm[k] = np.maximum(pm[k], pr[j])
        ram = isr & (R(m) < fr); ii = np.where(isr & ~ram)[0]; ct[ii] = _cosine(aC, bC, x[ii]); ii = np.where(ram)[0]; ct[ii] = _cosine(13., 1., x[ii])
        if len(ii):
            jj = j[ii]; Tl = TT[jj]; it_ = np.clip(np.rint((Tl - TG[0]) / 40.).astype(int), 0, len(TG) - 1); u = R(len(ii)); li = (LCUM[it_] < u[:, None]).sum(1); li = np.minimum(li, len(LSH) - 1)
            v = np.tan(np.pi * (R(len(ii)) - .5)); gam = lw * LGAM[li] * pr[jj] * (300. / Tl) ** .7; sh = LSH[li] + np.clip(gam * v, -60, 60); u = R(len(ii)); hs = hot[jj]; sh = sh + 4 * BZ * ((u < .25 * hs).astype('f4') - ((u >= .25 * hs) & (u < .5 * hs))); kk = k[ii]; S[kk] += sh.astype('f4'); pf[kk] = np.where(nr[kk] == 0, pr[jj], pf[kk]); nr[kk] += 1
        for tp in range(4):
            ii = np.where(~isr & (md == tp))[0]; xx = x[ii] * 8192; a = np.minimum(xx.astype('i4'), 8191); fr_ = xx - a; c = cdf[tp]; ct[ii] = c[a] * (1 - fr_) + c[a + 1] * fr_
        ct = np.clip(ct, -1, 1); st = np.sqrt(1 - ct * ct); f = 2 * np.pi * R(m); cf, sf = np.cos(f), np.sin(f); ux, uy, uz = d[:, k]; h = np.sqrt(np.maximum(1 - uz * uz, 1e-10))
        nx = st * (ux * uz * cf - uy * sf) / h + ux * ct; ny = st * (uy * uz * cf + ux * sf) / h + uy * ct; nz = -st * cf * h + uz * ct; nn = np.sqrt(nx * nx + ny * ny + nz * nz); d[0, k] = nx / nn; d[1, k] = ny / nn; d[2, k] = nz / nn
        live = ~esc; lo = live & (w < .02); u = R(n); kill = lo & (u > .2); w[lo & ~kill] *= 5; live &= ~kill
        t, d, sun, w, nr, S, pm, pf = t2[live], d[:, live], sun[:, live], w[live], nr[live], S[live], pm[live], pf[live]
        if len(t) == 0:
            break
    o = np.concatenate(out, 1)
    return dict(phase=o[0], w=o[1], shift=o[2], nr=o[3], mu=o[4], mu0=o[5], pmax=o[6], pfirst=o[7], N=N, bond=float(o[1].sum() / N), tray=A['tray'], tcloud=A['tcloud'], top=A['top'])
