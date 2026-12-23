"""Stricter line scan (line_scan.py) on ESPRESSO, HARPS, the used ESPaDOnS spectra and all mirrors; measured rotational constant.
harps_stack_vesta: the HARPS sums against the ESPRESSO Vesta spectrum instead of the HARPS Moon spectrum. usage: lines_all.py [workers] [outdir]"""
import sys, json
from multiprocessing import Pool
import espadons_lines as EL
from line_scan import *
from rules import passes, strict
from ephem import info
X = {}


def job(a):
    kind, i = a
    if kind == 'espresso':
        if 'E' not in X:
            X['E'] = Espresso(); X['espresso scan'] = LineScan(X['E'].ref)
        E = X['E']; return kind, E.key[i], dict(X['espresso scan'](E.venus(i)), phase=info(float(E.key[i].split('_')[0]))['phase'])
    if kind == 'espresso_range':
        E = Espresso(); lo, hi = i; k = [j for j in range(34) if '58363.9812' not in E.key[j]]; return kind, '%d-%d' % i, LineScan(E.ref, rng=(1e8 / hi, 1e8 / lo))(np.mean([E.venus(j) for j in k], 0))
    if kind == 'mirrors':
        E = Espresso(); n, y, R = list(E.mirrors())[i]; return kind, n, LineScan(R)(y)
    if kind == 'espadons':
        k, q = EL.job(('espadons_norm.npz', i)); return kind, k, q
    if 'H' not in X:
        X['H'] = Harps('mask_lit')
    H = X['H']; f = str(H.fibre[i]) if not kind.startswith('harps_stack') else i[1]; key = 'harps scan ' + f + (' Vesta' if kind == 'harps_stack_vesta' else '')
    if kind == 'moon':
        return kind, H.key[i], dict(LineScan(H.ref(f, (i,)), H.mask)(H.S[i]), snr=float(H.snr[i]))
    if key not in X:
        X[key] = LineScan(Espresso().ref if kind == 'harps_stack_vesta' else H.ref(f), H.mask)
    if kind.startswith('harps_stack'):
        k = [j for j in range(len(H.key)) if H.kind[j] == 'venus' and H.fibre[j] == f and int(H.mjd[j]) == i[0] and H.snr[j] > 20 and H.peak[j] < 6e4]; return kind, 'stack_%d_%s' % i, dict(X[key](weighted_mean(H.S[k], H.snr[k])), phase=info(float(np.mean(H.mjd[k])))['phase'], frames=len(k))
    return kind, H.key[i], dict(X[key](H.S[i]), snr=float(H.snr[i]), phase=info(float(H.mjd[i]))['phase'])


def main(W=4, out='results'):
    H = Harps(); P = Espadons(); n = range(len(H.key))
    J = [('espresso', i) for i in range(34)] + [('espresso_range', r) for r in ((4000, 4500), (4500, 5200), (5200, 6200))] + [('mirrors', i) for i in range(11)] + [(k, s) for k in ('harps_stack', 'harps_stack_vesta') for s in ((54984, 'L'), (54984, 'R'), (55599, 'L'))] + [('harps', i) for i in n if H.kind[i] == 'venus' and H.fibre[i] == 'L' and H.snr[i] >= 130 and H.peak[i] < 6e4] + [('harps', i) for i in n if H.kind[i] == 'venus' and H.fibre[i] == 'R' and H.snr[i] >= 130 and H.peak[i] < 6e4] + [('moon', i) for i in n if H.kind[i] == 'moon' and H.snr[i] >= 60] + [('espadons', i) for i in range(len(P.key)) if P.kind[i] != 'vesta']
    if W > 1:
        with Pool(W) as p:
            Q = p.map(job, J, chunksize=2)
    else:
        Q = list(map(job, J))
    R = {}
    for k, nme, r in Q:
        r['pass'] = passes(r); r['strict'] = strict(r); R.setdefault(k, {})[nme] = r
    e = {k: r for k, r in R['espresso'].items() if '58363.9812' not in k}; u = [r for r in R['espadons'].values() if r['sky'] < 25 and r['snr'] >= 150]
    G_ = {'ESPRESSO A': [r['best'] for k, r in e.items() if k.endswith('A')], 'ESPRESSO B': [r['best'] for k, r in e.items() if k.endswith('B')], 'HARPS L': [r['best'] for k, r in R['harps'].items() if k.endswith('L')], 'HARPS R': [r['best'] for k, r in R['harps'].items() if k.endswith('R')], 'ESPaDOnS': [r['best'] for r in u]}
    m = {k: float(np.mean(v)) for k, v in G_.items()}; q = np.array(list(m.values())); s = lambda x: dict(n=len(x), passed=sum(r['pass'] for r in x), strict=sum(r['strict'] for r in x), spacing_min=min(r['best'] for r in x), spacing_max=max(r['best'] for r in x), min_gain=min(r['gain'] for r in x), odd_median=float(np.median([r['odd'] for r in x])), even_median=float(np.median([r['even'] for r in x])), odd_max_sigma=float(max(abs(r['odd']) / r['odd_err'] for r in x)))
    R['score'] = dict(espresso=s(list(e.values())), harps=s(list(R['harps'].values())), espadons=s(u), mirrors=len(R['mirrors']), mirrors_pass=sum(r['pass'] for r in R['mirrors'].values()), mirrors_max_gain=max(r['gain'] for r in R['mirrors'].values()), moon=len(R['moon']), moon_pass=sum(r['pass'] for r in R['moon'].values()), moon_max_gain=max(r['gain'] for r in R['moon'].values()), group_means=m, B=float(q.mean() * B0), B_err=float(q.std(ddof=1) * B0))
    json.dump(R, open(os.path.join(out, 'lines.json'), 'w'), indent=1); print(json.dumps(R['score'])); return R


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
