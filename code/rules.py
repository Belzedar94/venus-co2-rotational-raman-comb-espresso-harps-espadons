"""Pass rules of the line scan. 'passes' is the frozen one (PREREG_LINES.md). 'strict' was added after the injection controls showed a gap in it:
the frozen rule does not ask for a positive comb, so a pure odd-J signal, fitted by a negative even-J comb, could pass."""


def passes(r):
    return bool(abs(r['best'] - 1) <= .003 and r['gain'] >= 20 and r['gain'] >= 2 * r['next_peak'])


def strict(r):
    return bool(passes(r) and r['even'] > 3 * r['even_err'] and abs(r['odd']) <= 3 * r['odd_err'])
