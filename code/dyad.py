"""CO2 vibrational Raman ghosts (Fermi dyad, Stokes shifts 1285.41 and 1388.18 cm-1) in the summed ESPRESSO Venus spectra.
The ghost of the solar spectrum moved by the shift is fitted next to the rotational terms. The same fit at 112 other shifts gives the error.
usage: dyad.py [workers] [outdir]"""
import sys, json
from dataset import *
from harps_test import LS, LA
import venus_rt as V
S1, S2 = 1285.41, 1388.18                       # cm-1 (Alvarez, Tejeda & Fernandez 2024, Molecules 29, 5103)
MOM = (5.56e-42, 6.87e-42)                      # C m2/V, mean polarizability transition moments of the two bands (same paper, measured)
TRIAL = np.round(np.r_[np.arange(700, 1240, 11.3), np.arange(1430, 2150, 11.3)], 2)
FW = 2.0                                        # cm-1, test case: ghost blurred by pressure and by further rotational scattering


def vib_cross_section(lnm):
    """cm2 per molecule, both bands, for light arriving at wavelength lnm: 8 pi/3 k^4 (alpha/4 pi eps0)^2, k of the scattered light"""
    return sum(8 * np.pi / 3 * (2 * np.pi * (1e7 / lnm - s) * 100) ** 4 * (m / 1.11265006e-10) ** 2 * 1e4 for s, m in zip((S1, S2), MOM))


def expected(share='once'):
    """percent of the light in the ghosts at 103 deg, mean over the fit range. A sharp ghost needs one vibrational event and no rotational one. To first
    order that is the model share of light with exactly one rotational event ('once') times the ratio of the cross sections. share='raman' (all light with
    at least one event) also counts ghosts smeared out by rotation. Fewer photons per cm-1 arrive at the bluer source wavelength: factor sun * albedo."""
    c = json.load(open(os.path.join(HERE, 'results', 'model_calib.json'))); L = [400, 440, 480, 520, 560, 600, 640]; r = [next(p[share] for p in c['nominal_%d' % l]['phases'] if p['phase'] == 103) for l in L]; x = np.linspace(420, 620, 41); src = 1e7 / (1e7 / x + 1340.)
    A = [c['nominal_%d' % l]['bond'] for l in L]; n = lambda l: (1e7 / l) ** 2 / np.expm1(1.438777 * 1e7 / l / 5772.) * np.interp(l, L, A)          # photons per cm-1, Sun as a black body, times albedo
    return float(np.mean([100 * np.interp(l, L, r) * vib_cross_section(l) / (V.rayleigh_cm2(l) * V.raman_share(l)) * n(l) / n(t) for l, t in zip(src, x)]))


def ghost(R, s, blur=0.):
    t = np.interp(np.arange(len(R)) + s / D, np.arange(len(R)), R, right=np.nan); t = np.where(np.isfinite(t), t, 1.); return gf(t, blur / D) if blur else t


class Dyad:
    def __init__(self, R, y, rng=(1e8 / 6200, 1e8 / 4180)):
        self.R = R; self.D = Design(R, rng); P = self.D.proj; self.base = [P(template(R, LS)), P(template(R, LA)), P(template(R, LS, 2.)), P(template(R, LA, 2.)), P(ONE)]; self.Y = P(y); q = gls(self.Y, stack(self.base)); self.s, self.g = q[2], q[3]

    def fit(self, shifts, blur=0.):
        """one common strength for all shifts, equal weights; percent of the light in all ghosts together"""
        t = sum(ghost(self.R, s, blur) for s in shifts) / len(shifts); q = gls(self.Y, stack(self.base + [self.D.proj(t)]), self.s, self.g); return float(q[0][-1] * 100), float(q[4][-1] * 100)


def job(a):
    st, name, b = a; E = Espresso(); K = [i for i in range(len(E.key)) if '58363.9812' not in E.key[i] and (st == 'all32' or E.key[i].startswith(st))]; y = np.mean([E.venus(i) for i in K], 0); sh = dict(upper=[S2], lower=[S1], both=[S1, S2])[name]
    T = Dyad(E.ref, y); a_, e = T.fit(sh, b); d = S2 - S1; null = np.array([T.fit([t] if len(sh) == 1 else [t, t + d], b)[0] for t in TRIAL if len(sh) == 1 or abs(t + d - S1) > 25]); m, s = float(null.mean()), float(null.std(ddof=1))
    put = .1; back = Dyad(E.ref, y + put / 100 * (sum(ghost(E.ref, x, b) for x in sh) / len(sh) - E.ref)).fit(sh, b)[0] - a_
    return '%s %s blur%g' % a, dict(share=a_, formal_error=e, null_mean=m, null_sd=s, null_fits=len(null), sigma=(a_ - m) / s, upper95=max(a_ - m, 0.) + 1.645 * s, null_values=[float(v) for v in null], put_in=put, got_back=back)


def main(W=4, out='results'):
    from multiprocessing import Pool
    J = [(s, n, b) for s in ('all32', '58363', '58364') for n in ('both', 'upper', 'lower') for b in (0., FW)]
    if W > 1:
        with Pool(W) as p:
            X = dict(p.map(job, J, chunksize=1))
    else:
        X = dict(map(job, J))
    O = dict(expected_percent=expected(), expected_percent_with_smeared=expected('raman'), limit_over_expected=X['all32 both blur0']['upper95'] / expected(), information_needed_for_5_sigma=(5 * X['all32 both blur0']['null_sd'] / expected()) ** 2, share_minus_null_mean=X['all32 both blur0']['share'] - X['all32 both blur0']['null_mean'], cross_section_500nm_cm2=float(vib_cross_section(500.)), fits=X); json.dump(O, open(os.path.join(out, 'dyad.json'), 'w'), indent=1); return O


if __name__ == '__main__':
    O = main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results')); print('expected %.4f percent, cross section at 500 nm %.3g cm2' % (O['expected_percent'], O['cross_section_500nm_cm2']))
    for k, r in O['fits'].items():
        print('%-22s' % k, ' '.join('%s %.4f' % x for x in r.items() if x[0] != 'null_values'))
