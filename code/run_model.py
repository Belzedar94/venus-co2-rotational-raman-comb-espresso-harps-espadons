"""Run the atmosphere model on 7 wavelengths for the nominal case and its variants -> results/model_kernels.npz, results/model_calib.json
usage: run_model.py [workers] [photons] [outdir]"""
import sys, json, os, zlib
from multiprocessing import Pool
import venus_rt as V
import numpy as np
LAMS = [400, 440, 480, 520, 560, 600, 640]
PH = [51, 72, 93, 103, 113, 127]; DPH = 7.
EDGE = np.arange(-400.125, 400.2, .25)
CASES = {'nominal': {}, 'cloud_top_74km': dict(up=3.5), 'layered_1983': dict(layout='esposito'), 'albedo_low': dict(alb='low'), 'albedo_high': dict(alb='high'), 'clouds_thin': dict(upper=.75, lower=.75), 'clouds_thick': dict(upper=1.25, lower=1.25),
         'no_sulfur': dict(deep=0.), 'sulfur_x2': dict(deep=2.), 'line_width_half': dict(lw=.5), 'black_below_clouds': dict(floor=1)}


def kernel(r, k):
    """histogram of total shift for photons that met at least one Raman event, per unit escaping light"""
    s = r['w'][k].sum(dtype='f8'); q = k & (r['nr'] > 0)
    return np.histogram(r['shift'][q], EDGE, weights=r['w'][q].astype('f8'))[0] / s


def one(a):
    case, lam, N = a; kw = dict(CASES[case]); alb = kw.pop('alb', 'nominal'); target = float(V.bond_albedo(lam, alb)); seed = zlib.crc32(('%s %d' % (case, lam)).encode())
    # absorber depth in the upper cloud that gives the measured Bond albedo; the 'black below clouds' case keeps the nominal depth
    kc = dict(kw)
    if case == 'black_below_clouds':
        kc = {}
    x, y = [0.], [V.run(lam, 40000, [seed, 0], **kc)['bond']]
    if y[0] > target:
        hi = .1
        while True:
            b = V.run(lam, 40000, [seed, 1], uvabs=hi, **kc)['bond']; x.append(hi); y.append(b)
            if b < target or hi > 6:
                break
            hi *= 2
        for i in range(4):
            o = np.argsort(y); u = float(np.interp(target, np.array(y)[o], np.array(x)[o])); b = V.run(lam, 40000, [seed, 2 + i], uvabs=u, **kc)['bond']; x.append(u); y.append(b)
        o = np.argsort(y); u = float(np.interp(target, np.array(y)[o], np.array(x)[o]))
    else:
        u = 0.
    r = V.run(lam, N, [seed, 9], uvabs=u, **kw); K = []; inf = []
    for ph in PH:
        k = np.abs(r['phase'] - ph) < DPH; w = r['w'][k].astype('f8'); n = r['nr'][k]; s = w.sum(); q = n > 0
        K.append(kernel(r, k)); deep = q & (r['pfirst'][k] > 1.39)
        geo = []                                      # spread with position on the disk: thirds in exit cosine
        for a_, b_ in ((.15, .4), (.4, .65), (.65, 1.)):
            kk = k & (r['mu'] > a_) & (r['mu'] <= b_) & (r['mu0'] > .15); geo.append(float((r['w'][kk] * (r['nr'][kk] > 0)).sum() / max(r['w'][kk].sum(), 1e-9)))
        inf.append(dict(phase=ph, raman=float((w * q).sum() / s), once=float((w * (n == 1)).sum() / s), first_event_below_clouds=float((w * deep).sum() / s), photons=int(k.sum()), geo=geo, median_p_first=float(np.median(r['pfirst'][k][q])) if q.any() else None))
    return case, lam, u, r['bond'], target, r['tray'], K, inf, r['tcloud'], r['top']


if __name__ == '__main__':
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; N = int(sys.argv[2]) if len(sys.argv) > 2 else 400000; out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results')
    jobs = [(c, l, N if c == 'nominal' else N // 2) for c in CASES for l in LAMS]
    with Pool(W) as p:
        R = p.map(one, jobs, chunksize=1)
    np.savez_compressed(out + '/model_kernels.npz', edge=EDGE, lams=LAMS, phases=PH, **{'%s_%d' % (r[0], r[1]): np.array(r[6]).astype('f4') for r in R})
    json.dump({'%s_%d' % (r[0], r[1]): dict(absorber=r[2], bond=r[3], bond_target=r[4], tau_rayleigh=r[5], tau_cloud=r[8], cloud_top_km=r[9], phases=r[7]) for r in R}, open(out + '/model_calib.json', 'w'), indent=1)
    for r in R:
        if r[0] == 'nominal' or r[1] == 520:
            print('%-20s %d nm absorber %.3f bond %.3f (%.3f) | ' % (r[0], r[1], r[2], r[3], r[4]) + ' '.join('%d:%.2f/%.2f%%' % (i['phase'], i['raman'] * 100, i['first_event_below_clouds'] * 100) for i in r[7]))
