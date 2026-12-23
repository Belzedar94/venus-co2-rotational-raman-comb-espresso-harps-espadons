"""The spacing scan frozen before the ESPRESSO spectra were opened, run on ESPRESSO, on the mirrors and on ESPaDOnS. usage: frozen_test.py [workers] [outdir]"""
import sys, json
from multiprocessing import Pool
from dataset import *
from ephem import info
X = {}


def job(a):
    kind, i = a
    if kind == 'espresso':
        if 'E' not in X:
            X['E'] = Espresso(); X['T'] = CombTest(X['E'].ref)
        return kind, X['E'].key[i], dict(X['T'].run(X['E'].venus(i)), phase=info(float(X['E'].key[i].split('_')[0]))['phase'])
    if kind == 'mirrors':
        E = Espresso(); n, y, R = list(E.mirrors())[i]; return kind, n, CombTest(R).run(y)
    if 'P' not in X:
        X['P'] = Espadons(); X['S'] = SkyCombTest(X['P'].ref)
    P = X['P']; I = info(P.mjd[i]); y = P.S[i]; r = X['S'].run(y); fl = 0
    if np.sign(r['v']) != np.sign(I['delta']) and abs(r['v'] + I['delta']) < 4:
        y = shift_nu(y, -r['v']); r = X['S'].run(y); fl = 1
    r.update(phase=I['phase'], delta=I['delta'], flip=fl, snr=float(P.snr[i]), campaign=int(P.camp[i]), kind=str(P.kind[i]), mjd=float(P.mjd[i])); return kind, P.key[i], r


def main(W=4, out='results'):
    P = Espadons(); J = [('espresso', i) for i in range(34)] + [('mirrors', i) for i in range(11)] + [('espadons', i) for i in range(len(P.key)) if P.kind[i] != 'vesta']; R = dict(espresso={}, mirrors={}, espadons={})
    if W > 1:
        with Pool(W) as p:
            Q = p.map(job, J, chunksize=2)
    else:
        Q = list(map(job, J))
    for k, n, r in Q:
        R[k][n] = r
    e = [r for k, r in R['espresso'].items() if '58363.9812' not in k]; m = list(R['mirrors'].values()); med = lambda f: float(np.median([r[f] for r in e])); b = [r for r in R['espadons'].values() if r['kind'] == 'venus_B' and r['sky'] < 25 and r['snr'] >= 150]; a = [r for r in R['espadons'].values() if r['kind'] == 'venus_A']
    R['score'] = dict(espresso=len(e), espresso_at_1=sum(r['best'] == 1 for r in e), espresso_beats_envelope=sum(r['env'] > 25 for r in e), min_env=min(r['env'] for r in e), min_true_odd=min(r['odd'] for r in e), min_allJ=min(r['allJ'] for r in e), median_comb=med('comb'), median_smooth=med('smooth'), median_fill=med('fill'), fill_range=[min(r['fill'] for r in e), max(r['fill'] for r in e)],
                      mirrors=len(m), mirrors_pass=sum(r['best'] == 1 and r['env'] > 25 for r in m), mirrors_max_comb=max(abs(r['comb']) for r in m), espadons_B_usable=len(b), espadons_B_at_1=sum(r['best'] == 1 for r in b), espadons_B_allJ=sum(r['allJ'] > 25 for r in b), espadons_B_env=sum(r['env'] > 25 for r in b), espadons_B_odd=sum(r['odd'] > 25 for r in b))
    json.dump(R, open(os.path.join(out, 'frozen.json'), 'w'), indent=1); print(json.dumps(R['score'])); return R


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
