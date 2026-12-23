"""Rotational temperature of the resolved comb, with the spread over analysis choices. usage: temperature.py [workers] [outdir]
Each choice: chi squared against temperature with three smooth terms free (blurred Stokes, blurred anti-Stokes, flat); error from 400 resamplings of the windows."""
import sys, json
from line_scan import *
from model_curve import spectrum
TT = np.arange(100., 421., 10.)
RANGES = {'4000-6200': (4000, 6200), '4000-5000': (4000, 5000), '4000-4500': (4000, 4500), '4500-5400': (4500, 5400)}


class Thermo:
    def __init__(self, R, rng=(4000, 6200), L=300., npoly=5, smooth=2., mask=None, extra=()):
        self.D = Design(R, (1e8 / rng[1], 1e8 / rng[0]), L, npoly, mask); P = self.D.proj; sm = [P(template(R, LS, smooth)), P(template(R, LA, smooth)), P(ONE)] + [P(x) for x in extra]; self.K = [stack([P(template(R, raman_lines(T=t)))] + sm) for t in TT]

    def __call__(self, y, seed=5, nb=400):
        Y = self.D.proj(y); _, _, s, g, _, _ = gls(Y, self.K[14]); nw = len(Y); n = self.K[0][0].shape[1]; A = np.zeros((len(TT), nw, n, n)); b = np.zeros((len(TT), nw, n)); c = np.zeros(nw)
        for j in range(nw):
            yy = Y[j][g[j]] / s[j]; c[j] = np.einsum('i,i->', yy, yy)
            for i, K in enumerate(self.K):
                k = K[j][g[j]] / s[j]; A[i, j] = np.einsum('ij,ik->jk', k, k); b[i, j] = np.einsum('ij,i->j', k, yy)

        def best(w):
            M = np.einsum('j,ijkl->ikl', w, A); v = np.einsum('j,ijk->ik', w, b); x = np.array([-np.einsum('k,k->', q, np.linalg.solve(m, q)) for m, q in zip(M, v)]); j = int(np.clip(x.argmin(), 1, len(x) - 2)); d = x[j - 1] - 2 * x[j] + x[j + 1]
            return TT[j] + (5. * (x[j - 1] - x[j + 1]) / d if d > 0 else 0.) if 0 < x.argmin() < len(x) - 1 else float(TT[x.argmin()])
        r = np.random.Generator(np.random.PCG64(seed)); B = np.array([best(np.bincount(r.integers(0, nw, nw), minlength=nw).astype(float)) for _ in range(nb)]); return dict(T=float(best(np.ones(nw))), lo=float(np.percentile(B, 16)), hi=float(np.percentile(B, 84)), windows=nw, draws=B)


def job(a):
    inst, rn, L, npoly, sm = a; kw = dict(rng=RANGES[rn], L=L, npoly=npoly, smooth=sm); lab = '%s | %s | window %g | order %d | blur %g' % (inst, rn, L, npoly - 1, sm)
    if inst.startswith('ESPRESSO') or inst.startswith('model'):
        E = Espresso(); T = Thermo(E.ref, **kw)
        if inst.startswith('model'):
            z = np.load(os.path.join(HERE, 'results', 'model_kernels.npz')); y = E.ref + spectrum(z, E.ref, 'nominal', 3)
        else:
            y = np.mean([E.venus(i) for i in range(len(E.key)) if E.key[i].startswith(inst.split()[1]) and '58363.9812' not in E.key[i]], 0)
        return lab, T(y)
    if inst.startswith('HARPS'):
        H = Harps('mask_lit'); _, d, f = inst.split(); k = [i for i in range(len(H.key)) if H.kind[i] == 'venus' and H.fibre[i] == f and int(H.mjd[i]) == int(d) and H.snr[i] > 20 and H.peak[i] < 6e4]; return lab, Thermo(H.ref(f), mask=H.mask, **kw)(weighted_mean(H.S[k], H.snr[k]))


def main(W=4, out='results'):
    from multiprocessing import Pool
    I = ['ESPRESSO 58363', 'ESPRESSO 58364', 'HARPS 54984 L', 'HARPS 54984 R', 'HARPS 55599 L']; J = [(i, r, 300., 5, 2.) for i in I for r in RANGES] + [(i, '4000-6200', *c) for i in I for c in ((200., 4, 2.), (450., 5, 2.), (300., 6, 2.), (300., 5, 1.5), (300., 5, 3.))] + [('model', r, 300., 5, 2.) for r in RANGES]
    if W > 1:
        with Pool(W) as p:
            X = dict(p.map(job, J, chunksize=1))
    else:
        X = dict(map(job, J))
    data = [k for k in X if not k.startswith('model')]; pool = np.concatenate([X[k]['draws'] for k in data]); base = [X[k]['T'] for k in data if k.endswith('4000-6200 | window 300 | order 4 | blur 2')]
    for r in X.values():
        r.pop('draws')
    X['score'] = dict(baseline=base, baseline_median=float(np.median(base)), baseline_sd=float(np.std(base, ddof=1)), choices=len(data), pooled_median=float(np.median(pool)), pooled_16=float(np.percentile(pool, 16)), pooled_84=float(np.percentile(pool, 84)), smallest=min(X[k]['T'] for k in data), largest=max(X[k]['T'] for k in data), handoff_setup=[X[k]['T'] for k in data if k.startswith('ESPRESSO') and '4000-4500' in k])
    json.dump(X, open(os.path.join(out, 'temperature.json'), 'w'), indent=1); return X


if __name__ == '__main__':
    X = main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
    print(json.dumps(X.pop('score')))
    for k, r in X.items():
        print('%-66s %.0f (%.0f to %.0f) K, %d windows' % (k, r['T'], r['lo'], r['hi'], r['windows']))
