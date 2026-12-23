"""Where does the 4 to 9 percent line filling come from? The measured spectra against the untuned model, with and without light from below the clouds,
and with an extra glow (any light without solar lines: fluorescence, wide instrument scatter). The glow has no colour in the first comparison.
Added after a review: the same with a coloured glow (cubic in wavelength) and with a free glow in every window. usage: budget.py [workers] [outdir]"""
import sys, json
from line_scan import *
from model_curve import spectrum
from ephem import info
XL = (lam - 5000.) / 1000.                       # wavelength variable of the coloured glow
CASES = ('nominal', 'cloud_top_74km', 'clouds_thin', 'clouds_thick', 'albedo_low', 'albedo_high', 'no_sulfur', 'black_below_clouds')


def glows(P):
    """fit terms for a glow: without colour, cubic in wavelength, free in every window"""
    one = P(ONE); return dict(constant=[one], cubic=[P(XL ** n) for n in range(4)], window=[[v if j == w else np.zeros_like(v) for j, v in enumerate(one)] for w in range(len(one))])


def interp_spec(z, R, case, ph):
    P = z['phases'].astype(float); ph = float(np.clip(ph, P[0], P[-1])); i = int(np.clip(np.searchsorted(P, ph) - 1, 0, len(P) - 2)); t = (ph - P[i]) / (P[i + 1] - P[i]); return (1 - t) * spectrum(z, R, case, i) + t * spectrum(z, R, case, i + 1)


def job(a):
    kind, x = a; z = np.load(os.path.join(HERE, 'results', 'model_kernels.npz'))
    if kind == 'ESPRESSO':
        E = Espresso(); i = [i for i in range(len(E.key)) if E.key[i].startswith(x[0]) and E.key[i].endswith(x[1]) and '58363.9812' not in E.key[i]]; y = np.mean([E.venus(j) for j in i], 0); R = E.ref; M = None; ph = info(float(E.key[i[0]].split('_')[0]))['phase']; n = 'ESPRESSO %s %s' % x
    else:
        H = Harps('mask_lit'); d, f = x; k = [i for i in range(len(H.key)) if H.kind[i] == 'venus' and H.fibre[i] == f and int(H.mjd[i]) == d and H.snr[i] > 20 and H.peak[i] < 6e4]; y = weighted_mean(H.S[k], H.snr[k]); R = H.ref(f); M = H.mask; ph = info(float(np.mean(H.mjd[k])))['phase']; n = 'HARPS %d %s' % (d, f)
    D_ = Design(R, mask=M); P = D_.proj; Y = P(y); one = P(ONE); m = {c: P(interp_spec(z, R, c, ph)) for c in CASES}
    rich = stack([P(template(R, LS)), P(template(R, LA)), P(template(R, LS, 2.)), P(template(R, LA, 2.)), one, P(gf(R, 60. / D))]); q0 = gls(Y, rich); s, g = q0[2], q0[3]; f = lambda T: gls(Y, stack(T) if T else None, s, g); O = dict(phase=ph, points=int(sum(v.sum() for v in g)), chi_rich=float(q0[1]), chi_nothing=float(f([])[1]))
    q = f([one]); O['flat only'] = dict(chi=float(q[1]), flat=float(q[0][0] * 100))
    for c in CASES:
        u = [v - w for v, w in zip(Y, m[c])]; q = gls(u, stack([one]), s, g); a_, b_, e_ = f([m[c]]), f([m[c], one]), None
        O[c] = dict(fixed_plus_flat=dict(chi=float(q[1]), flat=float(q[0][0] * 100)), fixed=float(gls(u, None, s, g)[1]), scaled=dict(chi=float(a_[1]), scale=float(a_[0][0])), scaled_plus_flat=dict(chi=float(b_[1]), scale=float(b_[0][0]), scale_err=float(b_[4][0]), flat=float(b_[0][1] * 100)))
    G = glows(P); O['glow'] = {}
    for g_, t in G.items():
        q = {c: f([m[c]] + t) for c in ('nominal', 'black_below_clouds')}; O['glow'][g_] = dict(chi_gain=float(q['black_below_clouds'][1] - q['nominal'][1]), scale={c: float(v[0][0]) for c, v in q.items()}, chi={c: float(v[1]) for c, v in q.items()})
        if g_ == 'cubic':                             # size of the glow (percent) at six wavelengths
            O['glow'][g_]['percent_at'] = {c: {str(l): float(100 * sum(v[0][1 + k] * ((l - 5000) / 1000) ** k for k in range(4))) for l in (4200, 4600, 5000, 5400, 5800, 6100)} for c, v in q.items()}
    return n, O


SHAPE = {'flat': lambda x: ONE, 'slope': lambda x: 1 + .8 * XL, 'hump': lambda x: np.exp(-.5 * ((lam - 5600.) / 600.) ** 2)}


def control(a):
    """a known truth put into a mirror spectrum: which of the two models does the comparison choose? positive = light from below the clouds"""
    i, truth, flat, scale, shape = a; from injection import mirror; y, R, M = mirror(i); z = np.load(os.path.join(HERE, 'results', 'model_kernels.npz')); src = Espresso().ref if M is not None else R
    y = y + scale * interp_spec(z, src, truth, 95.) + flat / 100 * SHAPE[shape](0) * (1 - src); D_ = Design(R, mask=M); P = D_.proj; Y = P(y); one = P(ONE); m = {c: P(interp_spec(z, R, c, 95.)) for c in ('nominal', 'black_below_clouds')}
    rich = stack([P(template(R, LS)), P(template(R, LA)), P(template(R, LS, 2.)), P(template(R, LA, 2.)), one, P(gf(R, 60. / D))]); q0 = gls(Y, rich); o = dict(mirror=i, truth=truth, flat=flat, scale=scale, shape=shape)
    for g_, t in glows(P).items():
        c = {k: gls(Y, stack([v] + t), q0[2], q0[3])[1] for k, v in m.items()}; o['chi_gain' if g_ == 'constant' else 'chi_gain_' + g_] = float(c['black_below_clouds'] - c['nominal'])
    return o


def reference(f):
    """does the choice of the mirror matter? flat filling of the HARPS Moon spectrum against the ESPRESSO Vesta spectrum (extended against pointlike target)"""
    H = Harps('mask_lit'); D_ = Design(Espresso().ref, mask=H.mask); q = gls(D_.proj(H.ref(f)), stack([D_.proj(ONE)])); return f, dict(moon_against_vesta=float(q[0][0] * 100), error=float(q[4][0] * 100))


def main(W=4, out='results'):
    from multiprocessing import Pool
    J = [('ESPRESSO', (d, f)) for d in ('58363', '58364') for f in 'AB'] + [('HARPS', x) for x in ((54984, 'L'), (54984, 'R'), (55599, 'L'))]
    JC = [(i, 'black_below_clouds', f, k, 'flat') for i in (0, 3, 5, 6, 7, 8) for f, k in ((4., 1.), (5., 1.), (4., 1.5))] + [(i, 'nominal', 1.5, 1., 'flat') for i in (0, 3, 5, 6, 7, 8)] + [(i, 'black_below_clouds', f, 1., s) for i in (0, 3, 5, 6, 7, 8) for f, s in ((4., 'slope'), (4.5, 'hump'))]
    if W > 1:
        with Pool(W) as p:
            X = dict(p.map(job, J, chunksize=1)); C = p.map(control, JC, chunksize=1); V = dict(p.map(reference, 'LR', chunksize=1))
    else:
        X = dict(map(job, J)); C = list(map(control, JC)); V = dict(map(reference, 'LR'))
    q = list(X.values()); d = [o['black_below_clouds']['scaled_plus_flat']['chi'] - o['nominal']['scaled_plus_flat']['chi'] for o in q]; best = [o['black_below_clouds']['scaled_plus_flat']['chi'] - max(o[c]['scaled_plus_flat']['chi'] for c in CASES[:-1]) for o in q]; g = lambda k, c='nominal', w='scaled_plus_flat': [o[c][w][k] for o in q]
    u = [c['chi_gain'] for c in C if c['truth'] == 'black_below_clouds' and c['shape'] == 'flat']; w = [c for c in C if c['shape'] != 'flat']; v = [c['chi_gain'] for c in C if c['truth'] == 'nominal']
    X['score'] = dict(stacks=len(q), mirror_choice=V, controls=C, control_truth_without=[len(u), sum(x < 0 for x in u), max(u)], control_truth_with=[len(v), sum(x > 0 for x in v), min(v)], chi_gain_min=min(d), chi_gain_max=max(d), chi_gain_min_worst_variant=min(best), fill_measured=[min(o['flat only']['flat'] for o in q), max(o['flat only']['flat'] for o in q)], scale=[min(g('scale')), max(g('scale'))], scale_espresso=[min(g('scale')[:4]), max(g('scale')[:4])], flat_left=[min(g('flat')), max(g('flat'))],
                      flat_left_all_variants=[min(o[c]['scaled_plus_flat']['flat'] for o in q for c in CASES[:-1]), max(o[c]['scaled_plus_flat']['flat'] for o in q for c in CASES[:-1])], flat_left_as_predicted=[min(g('flat', w='fixed_plus_flat')), max(g('flat', w='fixed_plus_flat'))])
    G = lambda k: [o['glow'][k]['chi_gain'] for o in q]; pc = [v for o in q for v in o['glow']['cubic']['percent_at']['black_below_clouds'].values()]
    X['score'].update(coloured_glow=dict(chi_gain_cubic=[min(G('cubic')), max(G('cubic'))], stacks_that_prefer_light_from_below=sum(x > 25 for x in G('cubic')), chi_gain_window=[min(G('window')), max(G('window'))], black_cubic_beats_nominal_constant=sum(o['glow']['cubic']['chi']['black_below_clouds'] < o['glow']['constant']['chi']['nominal'] for o in q), glow_percent_if_nothing_below=[min(pc), max(pc)]),
                      control_coloured_truth_without=dict(runs=len(w), wrong_with_constant_glow=sum(c['chi_gain'] > 0 for c in w), wrong_with_cubic_glow=sum(c['chi_gain_cubic'] > 0 for c in w), largest_wrong_gain=max(c['chi_gain'] for c in w)))
    k_ = lambda t, g_: [c['chi_gain_' + g_] for c in C if c['truth'] == t]; X['score']['control_ranges'] = {g_: dict(nothing_below=[min(k_('black_below_clouds', g_)), max(k_('black_below_clouds', g_))], light_from_below=[min(k_('nominal', g_)), max(k_('nominal', g_))]) for g_ in ('cubic', 'window')}
    fm = json.load(open(os.path.join(HERE, 'results', 'model_curve.json'))); mf = lambda c, ph: float(np.interp(ph, [r['phase'] for r in fm[c]], [r['fill'] for r in fm[c]])); sh = lambda c: [mf(c, o['phase']) / o['flat only']['flat'] for o in q]
    X['score']['model_over_measured_fill'] = {c: [min(sh(c)), max(sh(c))] for c in ('nominal', 'black_below_clouds')}
    json.dump(X, open(os.path.join(out, 'budget.json'), 'w'), indent=1); return X


if __name__ == '__main__':
    X = main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
    print(json.dumps(X.pop('score')))
    for n, o in X.items():
        print(n, 'phase %.0f points %d chi: nothing %.0f flat %.0f (%.2f%%) rich %.0f' % (o['phase'], o['points'], o['chi_nothing'], o['flat only']['chi'], o['flat only']['flat'], o['chi_rich']))
        for c in CASES:
            r = o[c]; print('   %-19s as predicted + flat: %.0f (flat %.2f%%) | scaled only: %.0f (x%.2f) | scaled + flat: %.0f (x%.2f+-%.2f, flat %.2f%%)' % (c, r['fixed_plus_flat']['chi'], r['fixed_plus_flat']['flat'], r['scaled']['chi'], r['scaled']['scale'], r['scaled_plus_flat']['chi'], r['scaled_plus_flat']['scale'], r['scaled_plus_flat']['scale_err'], r['scaled_plus_flat']['flat']))
