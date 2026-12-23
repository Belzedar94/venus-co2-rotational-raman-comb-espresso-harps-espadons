"""Line recovery without any CO2 template, and the light left in saturated oxygen lines of our own air. usage: free_kernel.py [workers] [outdir]
Free form: the share of light moved by each shift from -60 to +60 cm-1 (steps of 0.5) is a free number. No spacing, molecule or temperature goes in.
A weak curvature penalty keeps neighbouring steps from ringing; it is the same for Venus and for the mirrors."""
import sys, json
from line_scan import *
ST = .5; SH = np.arange(-60., 60.01, ST); SH = SH[np.abs(SH) > 2.6]
_J = np.arange(0, 60, 2); PRED = np.sort(np.r_[-B0 * (4 * _J + 6), B0 * (4 * _J[1:] - 2)]); PRED = PRED[(np.abs(PRED) > 8) & (np.abs(PRED) < 50)]
PER = np.arange(2.0, 5.001, .005)


def solve(y, R, mask=None, extra=(), pen=3e5):
    D_ = Design(R, mask=mask); P = D_.proj; tri = lambda s: .25 * np.interp(np.arange(len(R)) - (s - ST / 2) / D, np.arange(len(R)), R) + .5 * np.interp(np.arange(len(R)) - s / D, np.arange(len(R)), R) + .25 * np.interp(np.arange(len(R)) - (s + ST / 2) / D, np.arange(len(R)), R)
    K = stack([P(tri(s)) for s in SH] + [P(ONE), P(gf(R, 60. / D)), P(gf(R, 25. / D))] + [P(x) for x in extra]); Y = P(y); n = len(SH); N = K[0].shape[1]; p = np.zeros(N)
    Q = np.zeros((N, N)); w = np.where(np.diff(SH) < 1.5 * ST)[0]
    for i in w[:-1]:
        if SH[i + 2] - SH[i] < 2.5 * ST:
            v = np.zeros(N); v[i], v[i + 1], v[i + 2] = 1, -2, 1; Q += pen * np.einsum('i,j->ij', v, v)
    for it in range(3):
        A = Q.copy(); b = np.zeros(N)
        for j in range(len(Y)):
            r = Y[j] - np.einsum('ij,j->i', K[j], p); s = 1.4826 * np.median(np.abs(r)); g = np.abs(r) < 4 * s; k = K[j][g]; A += np.einsum('ij,ik->jk', k, k) / s ** 2; b += np.einsum('ij,i->j', k, Y[j][g]) / s ** 2
        p = np.linalg.solve(A, b)
    return p[:n] * 100 / ST, np.sqrt(np.diag(np.linalg.inv(A)))[:n] * 100 / ST          # percent of the light per cm-1


def judge(p):
    f = lambda x: np.interp(x, SH, p); on = f(PRED); left, right = f(PRED - 4 * B0), f(PRED + 4 * B0); q = p - np.convolve(np.pad(p, 3, 'edge'), np.ones(7) / 7, 'valid'); o = {}
    for n, k in (('stokes', (SH < -8) & (SH > -50)), ('anti', (SH > 8) & (SH < 45))):
        a = np.array([np.hypot(np.sum(q[k] * np.cos(2 * np.pi * SH[k] / x)), np.sum(q[k] * np.sin(2 * np.pi * SH[k] / x))) for x in PER]); o['period_' + n] = float(PER[a.argmax()]); o['height_' + n] = float(a.max() / np.median(a))
    o.update(lines=len(PRED), lines_above_gap=int(sum(a > .5 * (b + c) for a, b, c in zip(on, left, right))), mean_on=float(on.mean()), mean_gap=float(.5 * (left + right).mean())); return o


def job(a):
    kind, x = a
    if kind == 'ESPRESSO':
        E = Espresso(); y = np.mean([E.venus(i) for i in range(len(E.key)) if E.key[i].endswith(x) and '58363.9812' not in E.key[i]], 0); r = solve(y, E.ref); n = 'ESPRESSO fibre ' + x
    elif kind == 'HARPS':
        H = Harps('mask_lit'); d, f = x; k = [i for i in range(len(H.key)) if H.kind[i] == 'venus' and H.fibre[i] == f and int(H.mjd[i]) == d and H.snr[i] > 20 and H.peak[i] < 6e4]; r = solve(weighted_mean(H.S[k], H.snr[k]), H.ref(f), H.mask); n = 'HARPS %d %s' % (d, f)
    elif kind == 'vesta':
        E = Espresso(); k = E.iref; i = k[x]; o = [j for j in k if j != i]; r = solve(to_nu(E.S[i]), to_nu(weighted_mean(E.S[o], E.snr[o]))); n = 'mirror Vesta %.2f' % E.mjd[i]
    else:
        H = Harps('mask_lit'); k = [i for i in range(len(H.key)) if H.kind[i] == 'moon' and H.fibre[i] == x and H.snr[i] > 130]; o = [i for i in range(len(H.key)) if H.kind[i] == 'moon' and H.fibre[i] == x and i not in k[:2]]; r = solve(weighted_mean(H.S[k[:2]], H.snr[k[:2]]), weighted_mean(H.S[o], H.snr[o]), H.mask); n = 'mirror Moon ' + x
    return n, dict(kernel=[float(v) for v in r[0]], err=[float(v) for v in r[1]], **judge(r[0]))


def oxygen():
    """flux left in the darkest points of the terrestrial O2 A band, share of the local continuum, for every ESPRESSO Venus spectrum"""
    E = Espresso(); k = (E.wave > 7590) & (E.wave < 7705); F = E.flux[:, k].astype(float); F = F / np.percentile(F, 95, axis=1)[:, None]; dark = np.argsort(np.median(F, 0))[:40]; v = {E.key[i]: float(np.median(F[i, dark]) * 100) for i in range(len(E.key)) if '58363.9812' not in E.key[i]}
    return dict(percent=v, low=min(v.values()), high=max(v.values()), darkest_wavelengths_A=[float(round(x, 3)) for x in np.sort(E.wave[k][dark])])


def main(W=4, out='results'):
    from multiprocessing import Pool
    J = [('ESPRESSO', 'A'), ('ESPRESSO', 'B'), ('HARPS', (54984, 'L')), ('HARPS', (54984, 'R')), ('HARPS', (55599, 'L')), ('vesta', 0), ('vesta', -1), ('moon', 'L'), ('moon', 'R')]
    if W > 1:
        with Pool(W) as p:
            X = dict(p.map(job, J, chunksize=1))
    else:
        X = dict(map(job, J))
    O = dict(shift=[float(s) for s in SH], predicted=[float(s) for s in PRED], sets=X, oxygen=oxygen()); json.dump(O, open(os.path.join(out, 'free_kernel.json'), 'w'), indent=1); return O


if __name__ == '__main__':
    O = main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
    for n, r in O['sets'].items():
        print('%-24s' % n, ' '.join('%s %.4g' % (k, v) for k, v in r.items() if k not in ('kernel', 'err')))
    print('light left in O2 lines: %.2f to %.2f percent' % (O['oxygen']['low'], O['oxygen']['high']))
