"""Positive and negative controls: known signals are put into spectra of lifeless mirrors and go through the same line scan and pass rule. usage: injection.py [workers] [outdir]"""
import sys, json
from multiprocessing import Pool
from line_scan import *
from rules import passes, strict
SIG = {'CO2 comb': raman_lines(T=240.), 'odd J only': raman_lines(T=240., even=False, odd=True), 'all J': raman_lines(T=240., even=True, odd=True), 'N2 lines': n2_lines(280.), 'smooth envelope': None, 'flat glow': None}


def mirror(i):
    """0-4: Vesta, Ceres and Ganymede (ESPRESSO, one against the others); 5-8: Moon (HARPS, one against the others)"""
    if i < 5:
        n, y, R = list(Espresso().mirrors())[i + 5]; return y, R, None
    H = Harps('mask_lit'); k = [x for x in range(len(H.key)) if H.kind[x] == 'moon' and H.snr[x] > 150][i - 5]; return H.S[k], H.ref(str(H.fibre[k]), (k,)), H.mask


def job(a):
    i, name, amp = a; y, R, M = mirror(i); src = Espresso().ref if M is not None else R          # HARPS mirrors get a signal built from another spectrograph
    if name == 'flat glow':
        t = ONE
    elif name == 'smooth envelope':
        t = template(src, raman_lines(T=240.), 2.)
    else:
        t = template(src, SIG[name])
    r = LineScan(R, M)(y + amp / 100 * (t - src)); return dict(mirror=i, signal=name, put_in=amp, spacing=r['best'], gain=r['gain'], next_peak=r['next_peak'], even=r['even'], even_err=r['even_err'], odd=r['odd'], odd_err=r['odd_err'], S=r['S'], A=r['A'], passed=passes(r), strict=strict(r))


def main(W=4, out='results'):
    r = np.random.Generator(np.random.PCG64(75)); J = [(i, 'CO2 comb', float(np.round(a, 3))) for i in range(9) for a in r.uniform(.3, 4., 3)] + [(i, n, 3.) for i in range(9) for n in ('odd J only', 'N2 lines', 'smooth envelope', 'flat glow', 'all J')] + [(i, 'CO2 comb', 0.) for i in range(9)]
    if W > 1:
        with Pool(W) as p:
            X = p.map(job, J, chunksize=2)
    else:
        X = list(map(job, J))
    c = [x for x in X if x['signal'] == 'CO2 comb' and x['put_in'] > 0]; n = lambda s: [x for x in X if x['signal'] == s]; big = [x for x in c if x['put_in'] >= 1.]; d = np.array([x['even'] - x['put_in'] for x in c]); sp = np.array([x['spacing'] - 1 for x in c if x['passed']]) * 100
    S = dict(positive=len(c), positive_pass=sum(x['passed'] for x in c), positive_strict=sum(x['strict'] for x in c), positive_from_1_percent=len(big), positive_from_1_percent_pass=sum(x['strict'] for x in big), strength_offset_mean=float(d.mean()), strength_offset_sd=float(d.std(ddof=1)), spacing_offset_percent_mean=float(sp.mean()), spacing_offset_percent_sd=float(sp.std(ddof=1)), smallest_passed=min([x['put_in'] for x in c if x['passed']], default=None), empty=9, empty_pass=sum(x['passed'] for x in X if x['put_in'] == 0),
             **{'negative ' + s: dict(runs=len(n(s)), frozen_rule_pass=sum(x['passed'] for x in n(s)), strict_pass=sum(x['strict'] for x in n(s))) for s in ('odd J only', 'N2 lines', 'smooth envelope', 'flat glow', 'all J')}, all_J_even_and_odd=[float(np.median([x['even'] for x in n('all J')])), float(np.median([x['odd'] for x in n('all J')]))])
    json.dump(dict(score=S, runs=X), open(os.path.join(out, 'injection.json'), 'w'), indent=1); print(json.dumps(S)); return S


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4, sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results'))
