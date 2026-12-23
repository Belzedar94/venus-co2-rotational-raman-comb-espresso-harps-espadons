"""What the untuned atmosphere model predicts for the resolved combs, measured with the same fit as the data -> results/model_curve.json
usage: model_curve.py [workers, not used] [outdir]"""
import sys, json, re
from line_scan import *


def spectrum(z, R, case, iph, amp=1.):
    """mirror spectrum -> predicted Venus spectrum: at every wavelength the Raman share of the light is moved by the model kernel"""
    sh = .5 * (z['edge'][1:] + z['edge'][:-1]); L = z['lams']; T = []
    for l in L:
        K = z['%s_%d' % (case, l)][iph].astype(float); T.append(amp * (convolve_kernel(R, sh, K) - K.sum() * R))
    T = np.array(T); out = np.zeros(len(nu))
    for j in range(len(L)):
        out += np.interp(lam / 10, L, np.eye(len(L))[j]) * T[j]
    return out


def main(out, zf=None):
    z = np.load(zf or os.path.join(HERE, 'results', 'model_kernels.npz')); E = Espresso(); R = E.ref; LS_ = LineScan(R); one = stack([LS_.D.proj(ONE)]); O = {}
    noise = np.random.Generator(np.random.PCG64(1)).normal(0, 1.5e-3, len(R))
    for c in sorted({k.rsplit('_', 1)[0] for k in z.files if re.search(r'_\d+$', k)}):
        O[c] = []
        for i, p in enumerate(z['phases']):
            y = R + spectrum(z, R, c, i) + noise; r = LS_(y); f = gls(LS_.D.proj(y), one)[0][0]; O[c].append(dict(phase=int(p), S=r['S'], A=r['A'], even=r['even'], odd=r['odd'], spacing=r['best'], fill=float(f * 100)))
    json.dump(O, open(os.path.join(out, 'model_curve.json'), 'w'), indent=1); return O


if __name__ == '__main__':
    for c, v in main(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'results')).items():
        print('%-20s' % c, ' '.join('%d: %.2f (fill %.1f)' % (r['phase'], r['even'], r['fill']) for r in v))
