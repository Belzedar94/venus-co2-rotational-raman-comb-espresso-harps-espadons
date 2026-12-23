"""Blind test of the line scan on unseen ESPaDOnS spectra (PREREG_LINES.md). usage: fresh_test.py [workers] [outdir]"""
import sys, json
import espadons_lines as L
from line_scan import *
from rules import passes, strict            # 'passes' is the frozen rule, moved to rules.py unchanged; 'strict' was added later


def vesta(i):
    X = Espadons(); k = [j for j in range(len(X.key)) if X.kind[j] == 'vesta' and j != i and X.snr[j] >= 150]; r = LineScan(weighted_mean(X.S[k], X.snr[k]))(X.S[i]); return X.key[i], dict(r, snr=float(X.snr[i]))


def main(W=4, out='results', f='espadons_fresh.npz', name='fresh.json', model=None):
    R = L.run(f, W); M = {m['phase']: m['even'] for m in json.load(open(model or os.path.join(HERE, 'results', 'model_curve.json')))['nominal']}; ph = sorted(M); X = Espadons(); vi = [i for i in range(len(X.key)) if X.kind[i] == 'vesta' and X.snr[i] >= 150]
    if W > 1:
        from multiprocessing import Pool
        with Pool(W) as p:
            V = dict(p.map(vesta, vi, chunksize=1))
    else:
        V = dict(map(vesta, vi))
    for r in list(R.values()) + list(V.values()):
        r['pass'] = passes(r); r['strict'] = strict(r)
    for r in R.values():
        r['usable'] = bool(r['sky'] < 25 and r['snr'] >= 150); r['model_even'] = float(np.interp(r['phase'], ph, [M[p] for p in ph])); r['ratio'] = r['even'] / (1 - max(r['sky'], 0) / 100) / r['model_even']
    u = [r for r in R.values() if r['usable']]; n25 = [r for r in u if r['campaign'] == 60800]; C = sorted({r['campaign'] for r in u}); q = {str(c): float(np.median([r['ratio'] for r in u if r['campaign'] == c])) for c in C}
    score = dict(spectra=len(R), usable=len(u), L1_pass=sum(r['pass'] for r in u), later_strict=sum(r['strict'] for r in u), L1_2025_usable=len(n25), L1_2025_pass=sum(r['pass'] for r in n25), L2_odd_within_3sigma=sum(abs(r['odd']) <= 3 * r['odd_err'] for r in u), L2_median_abs_odd=float(np.median([abs(r['odd']) for r in u])) if u else None, L3_vesta=len(V), L3_vesta_pass=sum(r['pass'] for r in V.values()), L4_ratio=q, L4_inside=sum(.7 <= v <= 1.4 for v in q.values()), L4_campaigns=len(q))
    json.dump(dict(score=score, venus=R, vesta=V), open(os.path.join(out, name), 'w'), indent=1); print(json.dumps(score)); return score, R, V


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
