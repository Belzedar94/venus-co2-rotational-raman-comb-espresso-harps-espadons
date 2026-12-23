"""Provenance: the unseen ESPaDOnS spectra of prereg/fresh_list.json -> inputs/espadons_fresh.npz, with the unchanged functions of reduce_espadons.py.
usage: reduce_fresh.py RAWDIR      Spectra that the archive did not deliver (not public yet) are listed."""
from reduce_espadons import *
import os
if __name__ == '__main__':
    R0 = np.load('inputs/espresso_mirrors_norm.npz')['S'][0].astype(float); A = dict(S=[], key=[], kind=[], campaign=[], mjd=[], snr=[], velocity=[]); miss = []
    for c, p, m in json.load(open('prereg/fresh_list.json')):
        f = '%s/%s.fits' % (sys.argv[1], p)
        if not os.path.exists(f):
            miss.append(p); continue
        n, den, v, sn = aligned(load(f), R0)
        for k, x in zip(A, (to_nu(n).astype('f4'), p, 'venus_C', c, m, sn, v)):
            A[k].append(x)
    np.savez_compressed('inputs/espadons_fresh.npz', missing=miss, **{k: np.array(v) for k, v in A.items()}); print(len(A['key']), 'reduced; not delivered:', miss)
