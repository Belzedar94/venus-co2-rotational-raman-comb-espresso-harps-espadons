"""Load the frozen inputs and build the mirror references."""
import os
from core import *
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
inp = lambda f: os.path.join(HERE, 'inputs', f)


class Espresso:
    def __init__(self):
        z = np.load(inp('espresso_mirrors_norm.npz')); self.S = z['S'].astype(float); self.t = z['target'].astype(str); self.mjd = z['mjd']; self.snr = z['snr']; self.mode = z['mode'].astype(str)
        self.uhr = self.mode == 'SINGLEUHR'; self.iref = np.where((self.t == 'vesta') & self.uhr)[0]; self.refG = weighted_mean(self.S[self.iref], self.snr[self.iref]); self.ref = to_nu(self.refG)
        v = np.load(inp('espresso_venus_flux.npz')); self.wave = v['wave']; self.flux = v['flux']; self.key = [str(k) for k in v['key']]

    def venus(self, i):
        n, v = normalise(self.wave, self.flux[i], self.S[self.iref[0]]); return to_nu(n)

    def mirrors(self):
        """each mirror with a reference built from the other mirrors of its resolution mode"""
        MI = [i for i in range(len(self.t)) if self.t[i] in ('vesta', 'ceres', 'ganymede')]
        for i in MI:
            o = [j for j in MI if j != i and self.uhr[j] == self.uhr[i]]
            yield '%s_%.3f' % (self.t[i], self.mjd[i]), to_nu(self.S[i]), to_nu(weighted_mean(self.S[o], self.snr[o]))


class Espadons:
    def __init__(self, f='espadons_norm.npz'):
        z = np.load(inp(f)); self.S = z['S'].astype(float); self.key = [str(k) for k in z['key']]; self.kind = z['kind'].astype(str); self.camp = z['campaign']; self.mjd = z['mjd']; self.snr = z['snr']
        k = self.kind == 'vesta'; self.ref = weighted_mean(self.S[k], self.snr[k]) if k.any() else None


class Harps:
    """mask='mask' is the frozen version; 'mask_lit' (added after the frozen run) ignores spectra that hold no light"""
    def __init__(self, mask='mask'):
        z = np.load(inp('harps_norm.npz')); self.S = z['S'].astype(float); self.key = [str(k) for k in z['key']]; self.kind = z['kind'].astype(str); self.fibre = z['fibre'].astype(str); self.mjd = z['mjd']; self.snr = z['snr']; self.mask = z[mask] & GOOD; self.exptime = z['exptime']; self.peak = z['peak']

    def ref(self, fibre, drop=()):
        k = np.array([i for i in range(len(self.key)) if self.kind[i] == 'moon' and self.fibre[i] == fibre and i not in drop])
        return weighted_mean(self.S[k], self.snr[k])
