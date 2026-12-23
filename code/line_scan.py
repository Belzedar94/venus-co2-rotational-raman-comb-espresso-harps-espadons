"""Later, stricter spacing scan. In the frozen scan the comb has to carry the smooth glow under the lines as well. Here three smooth
terms (blurred Stokes side, blurred anti-Stokes side, flat) are free at every trial spacing, so only separate lines can prefer a spacing.
The same is done for the parity test: odd J and even J combs are fitted side by side."""
from dataset import *
from harps_test import LS, LA
FS = np.round(np.arange(.80, 1.2001, .01), 2)
_o = raman_lines(T=240., even=False, odd=True)


class LineScan:
    def __init__(self, R, mask=None, rng=None, extra=()):
        self.D = Design(R, mask=mask) if rng is None else Design(R, rng, mask=mask); P = self.D.proj
        self.sm = [P(template(R, LS, 2.)), P(template(R, LA, 2.)), P(ONE)] + [P(x) for x in extra]
        self.K = [stack([P(template(R, raman_lines(B0 * q, 240. / q)))] + self.sm) for q in FS]; self.K0 = stack(self.sm); self.i1 = int(np.argmin(np.abs(FS - 1)))
        self.par = stack([P(template(R, raman_lines(T=240.))), P(template(R, _o))] + self.sm); self.sa = stack([P(template(R, LS)), P(template(R, LA))] + self.sm)

    def __call__(self, y):
        Y = self.D.proj(y); _, _, s, g, _, _ = gls(Y, self.K[self.i1]); q = [gls(Y, k, s, g) for k in self.K]; c = np.array([x[1] for x in q]); c0 = gls(Y, self.K0, s, g)[1]; j = int(c.argmin()); p = gls(Y, self.par, s, g); sa = gls(Y, self.sa, s, g)
        far = np.abs(FS - 1) > .035; f = c0 - c                                   # drop in chi squared against no lines at all
        x = float(FS[j]) if j in (0, len(FS) - 1) else float(FS[j] + .01 * .5 * (c[j - 1] - c[j + 1]) / (c[j - 1] - 2 * c[j] + c[j + 1]))
        return dict(best=x, gain=float(f[self.i1]), next_peak=float(f[far].max()), curve=[float(v) for v in f], amp=[float(v[0][0] * 100) for v in q], even=float(p[0][0] * 100), even_err=float(p[4][0] * 100), odd=float(p[0][1] * 100), odd_err=float(p[4][1] * 100), S=float(sa[0][0] * 100), A=float(sa[0][1] * 100), S_err=float(sa[4][0] * 100), A_err=float(sa[4][1] * 100))
