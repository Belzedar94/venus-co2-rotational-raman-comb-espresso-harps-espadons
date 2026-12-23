"""HARPS raw polarimetric frame -> normalised spectra of both fibres on the grid G (provenance code, needs the raw files).
Order positions and wavelength corrections (inputs/harps_traces.json, harps_wavecal.json) were measured on Moon frames only.
The brightness profile of every order (inputs/harps_blaze.json) is the summed Moon flux over the ESPRESSO Vesta spectrum, smoothed.
usage: reduce_harps.py out.npz kind=folder [kind=folder ...]      or      reduce_harps.py blaze moon_folder"""
import sys, glob, os, json
from numpy.polynomial import chebyshev as Ch
from scipy.ndimage import median_filter
from reduce_common import *
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J = lambda f: json.load(open(os.path.join(HERE, 'inputs', f)))
TRC, CAL, LL = J('harps_traces.json'), J('harps_wavecal.json'), np.array(J('harps_drs_coef.json'))
U = (np.arange(4096) - 2048) / 2048.


def read(fn):
    """list of (dimensions, data bytes, header cards) of every HDU"""
    b = open(fn, 'rb').read()
    if b[:2] == b'\x1f\x9d':
        import subprocess; b = subprocess.run(['gzip', '-dc'], input=b, stdout=subprocess.PIPE, check=True).stdout
    p = 0; out = []
    while p < len(b):
        H = []
        while True:
            bl = b[p:p + 2880].decode('latin1'); p += 2880; H += [bl[i:i + 80] for i in range(0, 2880, 80)]
            if any(h.startswith('END ') or h.strip() == 'END' for h in H[-36:]):
                break
            if p >= len(b):
                return out
        g = lambda k, d=0: next((int(h[10:30].split('/')[0]) for h in H if h.startswith(k.ljust(8) + '=')), d)
        dim = [g('NAXIS%d' % (i + 1)) for i in range(g('NAXIS'))]; n = int(np.prod(dim)) * abs(g('BITPIX', 8)) // 8 if dim else 0; n = (n + g('PCOUNT')) * max(1, g('GCOUNT', 1))
        out.append((dim, b[p:p + n], H)); p += (n + 2879) // 2880 * 2880
    return out


def frame(fn):
    R = read(fn); out = []; peak = []
    for D_, d, H in R[1:3]:
        im = np.frombuffer(d, '>i2').reshape(4096, 2148).astype('f4') + 32768; peak.append(float(np.percentile(im[:, 60:-60], 99.9)))
        ov = np.median(np.concatenate([im[:, 5:45], im[:, -45:-5]], 1), 1); out.append(im - gf(ov, 20)[:, None])
    H = dict((h[:h.index('=')].strip(), h[h.index('=') + 1:].split(' /')[0].strip(" '")) for h in R[0][2] if '=' in h)
    return out, H, peak


def extract(im, x, hw=4.5):
    n = np.arange(4096); i0 = np.floor(x).astype(int); off = np.arange(-14, 15); cols = np.clip(i0[:, None] + off, 0, 2147); v = im[n[:, None], cols]; d = off[None, :] - (x - i0)[:, None]
    w = np.clip(hw + .5 - np.abs(d), 0, 1); gl = (d < -6.8) & (d > -9.2); gr = (d > 6.8) & (d < 9.2)
    bk = median_filter(np.minimum(np.where(gl, v, 0).sum(1) / gl.sum(1), np.where(gr, v, 0).sum(1) / gr.sum(1)), 101); bk = gf(bk, 30)
    return (v * w).sum(1) - bk * w.sum(1), bk, w.sum(1)


def geometry():
    b = [t for t in TRC if t[0] == 0]; r = [t for t in TRC if t[0] == 1]
    g = [(i // 2, 'LR'[i % 2], 0, Ch.chebval(U, t[2])) for i, t in enumerate(b)] + [(46 + i // 2, 'LR'[i % 2], 1, Ch.chebval(U, t[2])) for i, t in enumerate(r)]
    cal = {(c[0], c[1]): c for c in CAL}; out = []; pix = np.arange(4096.)
    for o, f, ch, x in g:
        c = cal.get((o, f)); poly = c[3] if c else None
        if poly is None:                              # correction taken from the neighbouring orders of the same fibre
            nb = [cal[(q, f)][3] for q in (o - 1, o + 1) if (q, f) in cal and cal[(q, f)][3]]
            if o < 3 or not nb:
                continue
            poly = np.mean(nb, 0)
        l = np.polyval(LL[o][::-1], pix); l = l * air_index(l) * np.exp(np.polyval(poly, pix - 2048) / C_KMS)
        out.append((o, f, ch, x, l))
    return out


def spectra(fn, geo, ref):
    im, H, pk = frame(fn); res = {}
    for fb in 'LR':
        od = []
        for o, f, ch, x, l in geo:
            if f != fb:
                continue
            e, bk, w = extract(im[ch], x); e = e[::-1] * 1.4; er = np.sqrt(np.maximum(e, 0) + 1.4 * np.maximum(bk[::-1], 0) * w[::-1] + 25 * w[::-1])
            b = Ch.chebval(U, BLZ['%d%s' % (o, f)]); k = b > .12 * b.max(); k[:8] = k[-8:] = False; od.append((l[k], e[k] / b[k], er[k] / b[k]))
        n, den, v, sn = aligned(od, ref); res[fb] = (n, den > 1e-6, v, sn)
    return res, H, pk


def make_blaze(folder, geo, ref):
    T = None; out = {}
    for fn in sorted(glob.glob(os.path.join(folder, '*.Z'))):
        im, H, pk = frame(fn)
        if float(H['EXPTIME']) >= 10:
            T = im if T is None else [a + b for a, b in zip(T, im)]
    for o, f, ch, x, l in geo:
        e = extract(T[ch], x)[0][::-1]; r = np.interp(l, G, ref); q = e / np.maximum(r, .05); k = (r > .6) & (l > G[0]) & (l < G[-1]); k[:8] = k[-8:] = False
        for _ in range(6):
            c = Ch.chebfit(U[k], q[k], 12); d = q - Ch.chebval(U, c); s = 1.4826 * np.median(np.abs(d[k])); k = k & (np.abs(d) < 3.5 * s)
        out['%d%s' % (o, f)] = [float('%.8g' % v) for v in c / Ch.chebval(U, c).max()]
    json.dump(out, open(os.path.join(HERE, 'inputs', 'harps_blaze.json'), 'w')); print('blaze', len(out))


if __name__ == '__main__':
    geo = geometry(); z = np.load(os.path.join(HERE, 'inputs', 'espresso_mirrors_norm.npz')); k = (z['target'].astype(str) == 'vesta') & (z['mode'].astype(str) == 'SINGLEUHR'); ref = weighted_mean(z['S'][k].astype(float), z['snr'][k])
    if sys.argv[1] == 'blaze':
        make_blaze(sys.argv[2], geo, ref); sys.exit()
    BLZ = J('harps_blaze.json')
    A = dict(S=[], key=[], kind=[], fibre=[], mjd=[], snr=[], exptime=[], peak=[], vel=[]); M = np.ones(len(nu), bool); ML = M.copy()
    for a in sys.argv[2:]:
        kind, d = a.split('='); fl = sorted(glob.glob(os.path.join(d, '*.Z')) or glob.glob(os.path.join(d, '*.fits')))
        for fn in fl:
            r, H, pk = spectra(fn, geo, ref); mjd = float(H['MJD-OBS']); ex = float(H['EXPTIME'])
            for fb in 'LR':
                n, m, v, sn = r[fb]; mm = np.interp(lam, G, gf(m.astype(float), 3)) > .999; M &= mm; ML &= mm if sn > 20 else True; A['S'].append(to_nu(n).astype('f4')); A['key'].append('%.4f_%s' % (mjd, fb)); A['kind'].append(kind); A['fibre'].append(fb); A['mjd'].append(mjd); A['snr'].append(sn); A['exptime'].append(ex); A['peak'].append(max(pk)); A['vel'].append(v)
                print(kind, A['key'][-1], 'exp %.0f s' % ex, 'snr %.0f' % sn, 'v %.2f' % v, 'peak %.0f' % max(pk), H.get('OBJECT', ''), flush=True)
    np.savez_compressed(sys.argv[1], mask=M, mask_lit=ML,      # mask: as frozen; mask_lit: added later, spectra without light no longer count
                         **{k: np.array(v) for k, v in A.items()}); print('usable grid share', M.mean(), 'gaps (A):', [(round(float(lam[b]), 1), round(float(lam[a]), 1)) for a, b in zip(np.where(np.diff(M.astype(int)) == -1)[0], np.where(np.diff(M.astype(int)) == 1)[0][1 if M[0] == 0 else 0:])][:20])
