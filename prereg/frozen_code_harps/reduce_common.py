"""Order merging shared by the ESPaDOnS and HARPS reductions (provenance code, needs the raw files)."""
from core import *


def air_index(l):
    return 1 + 2.735182e-4 + 131.4182 / l ** 2 + 2.76249e8 / l ** 4


def merge(orders):
    """orders: list of (vacuum wavelength A, flux, error). Each order is divided by its own running continuum and
    averaged with weights (signal/noise)^2, tapered over 600 pixels at both ends. Returns spectrum and summed weight."""
    lg = np.log(G); num = np.zeros(len(G)); den = np.zeros(len(G))
    for w, y, er in orders:
        if len(w) < 800:
            continue
        x = np.log(w); ok = np.isfinite(y) & (er > 0)
        if ok.sum() < 800:
            continue
        i0, i1 = np.searchsorted(lg, [x[ok][0], x[ok][-1]]); i0 += 30; i1 -= 30
        if i1 - i0 < 2500 or np.median(y[ok]) <= 0:
            continue
        g = gf(np.interp(lg[i0:i1], x[ok], y[ok]), 2.0 / DV); n = (i1 - i0) // 400
        p = np.percentile(g[:n * 400].reshape(n, 400), 95, axis=1); p = gf(percentile_filter(p, 70, 9), 3)
        c = np.interp(np.arange(i1 - i0), np.arange(n) * 400 + 200, p)
        if (c <= 0).any():
            continue
        sn2 = np.interp(lg[i0:i1], x[ok], gf(np.maximum(y[ok] / er[ok], 0), 50)) ** 2; L = i1 - i0
        tp = np.minimum(1, np.minimum(np.arange(L), L - 1 - np.arange(L)) / 600.); W = sn2 * tp ** 2 + 1e-9
        num[i0:i1] += W * g / c; den[i0:i1] += W
    return np.where(den > 0, num / np.maximum(den, 1e-12), 1.), den


def aligned(orders, ref):
    n, _ = merge(orders); s = slice(np.searchsorted(G, 5150), np.searchsorted(G, 5800)); v = velocity(n[s], ref[s])
    n, den = merge([(w / np.exp(v / C_KMS), f, e) for w, f, e in orders])
    k = (G > 5000) & (G < 5800)
    return n, den, v, float(np.sqrt(np.median(den[k])))
