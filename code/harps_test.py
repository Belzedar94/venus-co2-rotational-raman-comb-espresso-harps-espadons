"""The frozen HARPS replication (PREREG_HARPS.md). usage: harps_test.py [workers] [outdir]
Changes after the frozen run (the frozen copy is in prereg/frozen_code_harps): a stack without any spectrum is listed as 'no light' instead of
being fitted to zeros, and the whole test is repeated with the mask of the spectra that hold light (harps_later.json). The P4 ratios are now computed here. Scores of the frozen run are the same."""
import sys, json
from multiprocessing import Pool
from dataset import *
from ephem import info
MINSNR, MAXPEAK, NEED = 130., 60000., 25.
_L = raman_lines(T=240.); _n = lambda l: np.c_[l[:, 0], l[:, 1] / l[:, 1].sum()]
LS, LA = _n(_L[_L[:, 0] < 0]), _n(_L[_L[:, 0] > 0])


class ResolvedComb:
    """Stokes comb and anti-Stokes comb, each with its own free blurred envelope (2 cm-1), plus a free flat part.
    The two comb terms then count only light that still shows separate CO2 lines."""
    def __init__(self, R, mask=None, rng=None):
        self.D = Design(R, mask=mask) if rng is None else Design(R, rng, mask=mask); P = self.D.proj; self.K = stack([P(template(R, LS)), P(template(R, LA)), P(template(R, LS, 2.)), P(template(R, LA, 2.)), P(ONE)])

    def __call__(self, y):
        q = gls(self.D.proj(y), self.K); return dict(S=float(q[0][0] * 100), A=float(q[0][1] * 100), S_err=float(q[4][0] * 100), A_err=float(q[4][1] * 100))


def passes(r):
    return bool(r['best'] == 1. and min(r['env'], r['odd'], r['allJ']) > NEED)


def job(a):
    kind, key, y, R, M = a; r = CombTest(R, M).run(y); r.update(ResolvedComb(R, M)(y)); r['pass'] = passes(r); return kind, key, r


def main(W=4, out='results', H=None, name='harps.json'):
    H = Harps() if H is None else H; J = []; meta = {}; ref = {f: H.ref(f) for f in 'LR'}
    ok = [i for i in range(len(H.key)) if H.kind[i] == 'venus' and H.peak[i] < MAXPEAK and H.snr[i] > 20]
    for f in 'LR':
        for d in sorted({int(H.mjd[i]) for i in ok}):
            k = [i for i in ok if H.fibre[i] == f and int(H.mjd[i]) == d]; n = 'stack_%d_%s' % (d, f)
            if not k:
                meta[n] = None; continue
            J.append(('stack', n, weighted_mean(H.S[k], H.snr[k]), ref[f], H.mask))
            meta[n] = dict(frames=len(k), snr=float(np.sqrt((H.snr[k] ** 2).sum())), phase=info(float(np.mean(H.mjd[k])))['phase'])
    for i in range(len(H.key)):
        meta[H.key[i]] = dict(snr=float(H.snr[i]), peak=float(H.peak[i]), exptime=float(H.exptime[i]), phase=info(float(H.mjd[i]))['phase'] if H.kind[i] == 'venus' else None)
        if H.kind[i] == 'venus' and i in ok:
            J.append(('single', H.key[i], H.S[i], ref[H.fibre[i]], H.mask))
        if H.kind[i] == 'moon':
            J.append(('moon', H.key[i], H.S[i], H.ref(H.fibre[i], (i,)), H.mask))
    if W > 1:
        with Pool(W) as p:
            X = p.map(job, J, chunksize=1)
    else:
        X = [job(j) for j in J]
    R = dict(stack={}, single={}, moon={})
    for kind, key, r in X:
        R[kind][key] = dict(r, **meta[key])
    u = [r for r in R['single'].values() if r['snr'] >= MINSNR]; st = list(R['stack'].values()); mo = list(R['moon'].values())
    R['score'] = dict(P1_stacks_pass=sum(r['pass'] for r in st), P1_stacks_with_light=len(st), P1_stacks_planned=4, no_light=[k for k, v in meta.items() if v is None], P2_usable=len(u), P2_at_1=sum(r['best'] == 1. for r in u), P2_beats_all_rivals=sum(min(r['env'], r['odd'], r['allJ']) > NEED for r in u), P3_moon_pass=sum(r['pass'] for r in mo), P3_moon=len(mo))
    sa = lambda d: float(np.mean([r['S'] + r['A'] for k, r in R['stack'].items() if k.split('_')[1] == d])); pm = lambda ph: float(np.interp(ph, [72, 93], [3.17, 2.69]))          # P4, model values as written in the rule
    R['score'].update({'P4_ratio_' + d: sa(d) / pm(next(r['phase'] for k, r in R['stack'].items() if k.split('_')[1] == d)) for d in sorted({k.split('_')[1] for k in R['stack']})})
    json.dump(R, open(os.path.join(out, name), 'w'), indent=1); print(json.dumps(R['score'])); return R


if __name__ == '__main__':
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results')
    main(W, out); main(W, out, Harps('mask_lit'), 'harps_later.json')
