"""Provenance: CFHT/ESPaDOnS pipeline spectra (CADC, *i.fits) -> inputs/espadons_norm.npz.   usage: reduce_espadons.py RAWDIR LIST.json"""
import sys, json
from reduce_common import *


def load(fn):
    b = open(fn, 'rb').read(); H = {}; o = 0
    while True:
        c = b[o:o + 80].decode('latin1'); o += 80
        if c.startswith('END '):
            break
        if '=' in c:
            H[c[:8].strip()] = c[10:].split('/')[0].strip(" '")
    o = (o + 2879) // 2880 * 2880; n1, n2 = int(float(H['NAXIS1'])), int(float(H['NAXIS2']))
    d = np.frombuffer(b, '>f4', n1 * n2, o).reshape(n2, n1); w, f, e = [d[i].astype(float) for i in (3, 4, 5)]   # unnormalised order spectra
    w = w * air_index(w * 10) * 10; cut = np.where(np.diff(w) < 0)[0] + 1
    return [(w[a:c], f[a:c], e[a:c]) for a, c in zip(np.r_[0, cut], np.r_[cut, len(w)])]


if __name__ == '__main__':
    L = json.load(open(sys.argv[2])); R0 = np.load('inputs/espresso_mirrors_norm.npz')['S'][0].astype(float); S = []; key = []; kind = []; mjd = []; snr = []; vel = []
    camp = []
    ALL = [(p, 'vesta', 0, None) for p in L['vesta']] + [(p, 'venus_A' if i % 7 < 3 else 'venus_B', c, m) for i, (c, p, m) in enumerate(L['venus'])]
    for p, k, c, m in ALL:
        n, den, v, sn = aligned(load('%s/%s.fits' % (sys.argv[1], p)), R0)
        S.append(to_nu(n).astype('f4')); key.append(p); kind.append(k); camp.append(c); mjd.append(m if m else L.get('vesta_mjd', {}).get(p, 0.)); snr.append(sn); vel.append(v)
        print(p, k, c, '%.2f km/s snr %.0f' % (v, sn), flush=True)
    np.savez_compressed('inputs/espadons_norm.npz', S=np.array(S), key=key, kind=kind, campaign=camp, mjd=mjd, snr=snr, velocity=vel)
