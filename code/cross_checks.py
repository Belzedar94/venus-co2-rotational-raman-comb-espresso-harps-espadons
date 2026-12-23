"""Counts and comparisons that join several results -> results/cross_checks.json. All of it was added after a review.
- how close in time the 'new' ESPaDOnS spectra are to spectra already used; the mirrors with the limit on signal to noise that Venus has
- colour rule R5 of the ESPRESSO test; share of the filling that light from below makes in the model
- total filling of the solar lines against phase angle in ESPaDOnS spectra (daylight, sky share up to 25 percent), next to the model. Data and model
  get the same fit with one flat term; the data also need the two sky terms.
usage: cross_checks.py [workers] [outdir]"""
import sys, json
from line_scan import *


def load(n):
    with open(os.path.join(HERE, 'results', n)) as f:
        return json.load(f)


def ok(r):
    return r['sky'] < 25 and r['snr'] >= 150


def fill(a):
    """flat filling of one daylight spectrum, percent of the light of Venus alone"""
    f, i, v, flip = a; X = Espadons(f); R = Espadons().ref; y = shift_nu(X.S[i], -v) if flip else X.S[i]; P = Design(R).proj; q = gls(P(y), stack([P(ONE), P(shift_nu(R, v)), P(shift_nu(template(R, n2_lines(280.)), v))]))[0]
    return X.key[i], float(100 * q[0] / (1 - max(q[1], 0)))


def main(W, out):
    L, F, M = load('lines.json'), load('fresh.json'), load('model_curve.json'); used, new = L['espadons'], {k: r for k, r in F['venus'].items() if ok(r)}
    t = np.array([r['mjd'] for r in used.values()]); gap = np.array([np.abs(t - r['mjd']).min() for r in new.values()]) * 1440; eq = [r for r in L['moon'].values() if r['snr'] >= 130]; v = F['score']['L3_vesta']; n = len(L['mirrors']) + v + len(eq)
    O = dict(new_spectra=dict(n=len(new), minutes_to_nearest_used_median=float(np.median(gap)), minutes_max=float(gap.max()), within_155_minutes=int((gap <= 155).sum())),
             mirrors_with_equal_cuts=dict(espresso=len(L['mirrors']), espadons_vesta=v, moon=len(eq), total=n, passed=sum(r['pass'] for r in eq) + L['score']['mirrors_pass'] + F['score']['L3_vesta_pass'], false_pass_rate_below_percent=float(100 * (1 - .05 ** (1 / n)))))
    c = [r['blue'][0] / r['red'][0] for k, r in load('frozen.json')['espresso'].items() if '58363.9812' not in k]; O['colour_rule_R5'] = dict(spectra=len(c), inside_1p5_to_3p5=sum(1.5 <= x <= 3.5 for x in c), median=float(np.median(c)), lowest=min(c), highest=max(c))
    P = [m['phase'] for m in M['nominal']]; g = lambda k, q, ph: float(np.interp(ph, P, [m[q] for m in M[k]])); B = load('budget.json'); a = [(o['flat only']['flat'], g('nominal', 'fill', o['phase']), g('black_below_clouds', 'fill', o['phase'])) for k, o in B.items() if k != 'score']
    O['light_from_below_in_the_model'] = dict(share_of_total_filling=[min((m - b) / f for f, m, b in a), max((m - b) / f for f, m, b in a)], share_of_what_is_not_made_above=[min((m - b) / (f - b) for f, m, b in a), max((m - b) / (f - b) for f, m, b in a)])
    J = []
    for f, T in (('espadons_norm.npz', used), ('espadons_fresh.npz', new)):
        J += [(f, i, T[k]['v'], T[k]['flip']) for i, k in enumerate(Espadons(f).key) if k in T and ok(T[k])]
    if W > 1:
        from multiprocessing import Pool
        with Pool(W) as p:
            Q = dict(p.map(fill, J, chunksize=2))
    else:
        Q = dict(map(fill, J))
    X = {k: dict({**used, **new}[k], fill=q) for k, q in Q.items()}; O['phase'] = []
    for c in sorted({r['campaign'] for r in X.values()}, key=lambda c: np.median([r['phase'] for r in X.values() if r['campaign'] == c])):
        R = [r for r in X.values() if r['campaign'] == c]; ph = float(np.median([r['phase'] for r in R])); y = np.array([r['fill'] for r in R])
        O['phase'].append(dict(campaign=c, spectra=len(R), phase=ph, sky=[min(r['sky'] for r in R), max(r['sky'] for r in R)], fill=float(np.median(y)), fill_sd=float(y.std(ddof=1)), model_fill=g('nominal', 'fill', ph), model_fill_nothing_below=g('black_below_clouds', 'fill', ph)))
    a, b = O['phase'][0], O['phase'][-1]; O['fall_from_first_to_last'] = {k: a[k] / b[k] for k in ('fill', 'model_fill', 'model_fill_nothing_below')}; q = [p['fill'] / p['model_fill'] for p in O['phase']]; O['fill_over_model'] = [min(q), max(q)]
    with open(os.path.join(out, 'cross_checks.json'), 'w') as f:
        json.dump(O, f, indent=1)
    return O


if __name__ == '__main__':
    print(json.dumps(main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results')), indent=1))
