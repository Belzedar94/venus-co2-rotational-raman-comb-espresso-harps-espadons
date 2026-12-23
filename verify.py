"""Offline check of this bundle. Needs only Python 3 with numpy and scipy (no network).

  python verify.py --fast                 hashes, frozen rules, claims against the stored results (seconds)
  python verify.py                        the same, then recomputes every result from inputs/ and compares it
  python verify.py --stage lines,fresh    recompute only some stages     (--list shows them)
  python verify.py --workers 1            number of processes (default 4); results do not depend on it
  python verify.py --seal                 authors only: writes manifest.sha256

Exit code 0 only if everything agrees. A recomputed file must be identical byte for byte; if it is not (another
numpy version or processor), numbers must agree within 1 part in 10^4 or 1e-6 absolute, and this is reported."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__))
STAGES = [('model', 'run_model.py', ('model_kernels.npz', 'model_calib.json')), ('model_curve', 'model_curve.py', ('model_curve.json',)), ('frozen', 'frozen_test.py', ('frozen.json',)), ('harps', 'harps_test.py', ('harps.json', 'harps_later.json')),
          ('lines', 'lines_all.py', ('lines.json',)), ('fresh', 'fresh_test.py', ('fresh.json',)), ('injection', 'injection.py', ('injection.json',)), ('kernel', 'free_kernel.py', ('free_kernel.json',)),
          ('budget', 'budget.py', ('budget.json',)), ('temperature', 'temperature.py', ('temperature.json',)), ('dyad', 'dyad.py', ('dyad.json',)), ('cross_checks', 'cross_checks.py', ('cross_checks.json',)), ('second', 'second_method.py', ('second_method.json',))]
SKIP = ('manifest.sha256',)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def files(root):
    o = []
    for d, ds, fs in os.walk(root):
        ds[:] = sorted(ds)
        o += [os.path.relpath(os.path.join(d, f), root).replace(os.sep, '/') for f in fs]
    return sorted(f for f in o if f not in SKIP)


def check_manifest(root):
    p = os.path.join(root, 'manifest.sha256'); bad = []
    if not os.path.exists(p):
        return ['manifest.sha256 is missing']
    with open(p, encoding='utf8') as g:
        L = [l.rstrip('\n').split('  ', 1) for l in g if l.strip()]
    if any(len(l) != 2 or len(l[0]) != 64 for l in L):
        return ['manifest.sha256 has a damaged line']
    M = {f: h for h, f in L}; F = files(root)
    bad += ['compiled code is not allowed, delete it: ' + f for f in F if f.endswith('.pyc') or '__pycache__' in f]
    bad += ['missing file: ' + f for f in M if f not in F] + ['file not in manifest: ' + f for f in F if f not in M]
    return bad + ['changed file: ' + f for f in F if f in M and sha(os.path.join(root, f)) != M[f]]


def check_frozen(root):
    """the hash lists written before the data were opened must match the frozen copies of code, rules and calibration"""
    bad = []
    for name, d in (('PREREG_HARPS', 'frozen_code_harps'), ('PREREG_LINES', 'frozen_code_lines')):
        if not os.path.isfile(os.path.join(root, 'prereg', name + '.sha256')):
            bad.append('hash list is missing: ' + name); continue
        with open(os.path.join(root, 'prereg', name + '.sha256'), encoding='utf8') as g:
            L = [l.split() for l in g if l.strip()]
        if any(len(l) != 2 for l in L):
            bad.append('hash list changed: %s (a line is damaged)' % name); continue
        if FROZEN[name] != hashlib.sha256(''.join('%s %s\n' % (h, p.lstrip('*')) for h, p in L).encode()).hexdigest():
            bad.append('hash list changed: ' + name)
        for h, p in L:
            p = p.lstrip('*'); q = 'prereg/%s/%s' % (d, p[5:]) if p.startswith('code/') else p
            if not os.path.isfile(os.path.join(root, q)) or sha(os.path.join(root, q)) != h:
                bad.append('%s: %s differs from the frozen version' % (name, q))
    return bad


FROZEN = {'PREREG_HARPS': 'ce724a629cb19116959c1bf4d2a7764697ed0165e0016445a8df85a7d700d8e9', 'PREREG_LINES': '3f011df347447f0a7fe9640eb8f227165f31819bb3e17fa774c6b99f18bff214'}


def get(o, path):
    for k in path.split('/'):
        o = o[int(k)] if isinstance(o, list) else o[k]
    return o


def check_claims(root):
    """every number in VERDICT.json (claims and frozen tests) carries the result file and the path it comes from"""
    V = json.load(open(os.path.join(root, 'VERDICT.json'), encoding='utf8')); bad = []; n = 0; cache = {}
    for c in V['claims'] + V['frozen_tests']:            # a claim may not hide behind a coarse rounding
        for x in c['numbers']:
            if isinstance(x['value'], float) and (type(x.get('digits')) is not int or not 0 <= x['digits'] <= 6 or abs(x['value']) < 10 ** -x['digits']):
                bad.append('%s: rounding of "%s" is too coarse or missing' % (c.get('id', c.get('test')), x['what']))
    for c in V['claims'] + [dict(t, id=t['test']) for t in V['frozen_tests']]:
        for x in c['numbers']:
            f = x['file']; cache.setdefault(f, None)
            if cache[f] is None:
                cache[f] = json.load(open(os.path.join(root, 'results', f), encoding='utf8'))
            try:
                v = get(cache[f], x['path'])
            except (KeyError, IndexError, ValueError):
                bad.append('%s: no value at %s %s' % (c['id'], f, x['path'])); continue
            n += 1; ok = v == x['value'] and type(v) is type(x['value']) if isinstance(x['value'], (str, bool, int)) else abs(v - x['value']) <= .5000001 * 10 ** -x['digits']
            if not ok:
                bad.append('%s: %s says %s, VERDICT says %s' % (c['id'], x['path'], v, x['value']))
    return bad, n


def check_text(root):
    """strict JSON (no NaN or Infinity) and no long dashes in any text file"""
    def no(x):
        raise ValueError('not strict JSON: ' + x)
    bad = []
    for f in files(root):
        if f.endswith(('.npz', '.png', '.pyc')):
            continue
        with open(os.path.join(root, f), encoding='utf8') as g:
            t = g.read()
        if chr(0x2013) in t or chr(0x2014) in t:
            bad.append('long dash in ' + f)
        if f.endswith('.json'):
            try:
                json.loads(t, parse_constant=no)
            except ValueError as e:
                bad.append('%s: %s' % (f, e))
    return bad


def close(a, b):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        return abs(a - b) <= max(1e-6, 1e-4 * abs(a))
    return a == b


def compare(new, old):
    if sha(new) == sha(old):
        return 'identical'
    if new.endswith('.json'):
        return 'equal within tolerance' if close(json.load(open(old)), json.load(open(new))) else 'DIFFERENT'
    import numpy as np
    a, b = np.load(new), np.load(old); return 'equal within tolerance' if a.files == b.files and all(a[k].shape == b[k].shape and np.allclose(a[k], b[k], rtol=1e-4, atol=1e-6) for k in a.files) else 'DIFFERENT'


def recompute(root, stages, workers, keep=None):
    bad = []; tmp = keep or tempfile.mkdtemp(prefix='verify_'); os.makedirs(tmp, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0', PYTHONPYCACHEPREFIX=tempfile.mkdtemp(prefix='verify_empty_')); env.pop('PYTHONPATH', None)
    try:
        for name, script, outs in STAGES:
            if name not in stages:
                continue
            t = time.time(); arg = [str(workers)] + (['400000'] if name == 'model' else []) + [tmp]
            r = subprocess.run([sys.executable, '-B', '-W', 'error::RuntimeWarning', os.path.join(root, 'code', script)] + arg, cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            if r.returncode or r.stderr:
                bad.append('%s failed: %s' % (name, r.stderr.decode(errors='replace')[-400:])); print('  %-12s FAILED' % name); continue
            for o in outs:
                c = compare(os.path.join(tmp, o), os.path.join(root, 'results', o)); print('  %-12s %-20s %s (%.0f s)' % (name, o, c, time.time() - t), flush=True)
                if c == 'DIFFERENT':
                    bad.append('%s: recomputed %s differs' % (name, o))
    finally:
        shutil.rmtree(env['PYTHONPYCACHEPREFIX'], ignore_errors=True)
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)
    return bad


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument('--fast', action='store_true'); a.add_argument('--stage', default=''); a.add_argument('--workers', type=int, default=4); a.add_argument('--root', default=HERE); a.add_argument('--keep', default=None); a.add_argument('--list', action='store_true'); a.add_argument('--seal', action='store_true'); a = a.parse_args()
    if a.list:
        print(' '.join(s[0] for s in STAGES)); return 0
    if a.seal:
        for d, ds, fs in os.walk(a.root):
            if '__pycache__' in ds:
                print('delete first:', os.path.join(d, '__pycache__')); return 1
        with open(os.path.join(a.root, 'manifest.sha256'), 'w', encoding='utf8', newline='\n') as f:
            f.write(''.join('%s  %s\n' % (sha(os.path.join(a.root, x)), x) for x in files(a.root)))
        print('sealed', len(files(a.root)), 'files'); return 0
    S = [s[0] for s in STAGES]; pick = [s for s in a.stage.split(',') if s] or S
    if any(s not in S for s in pick):
        print('unknown stage; choose from', ' '.join(S)); return 2
    bad = check_manifest(a.root); print('manifest:', 'ok, %d files' % len(files(a.root)) if not bad else '%d problems' % len(bad))
    b = check_frozen(a.root); bad += b; print('rules frozen before the data:', 'ok' if not b else '%d problems' % len(b))
    b = check_text(a.root); bad += b; print('text and JSON:', 'ok' if not b else '%d problems' % len(b))
    if b or any('missing' in x for x in bad):                   # nothing below can be trusted or even read
        for x in bad:
            print('PROBLEM', x)
        print('NOT VERIFIED'); return 1
    b, n = check_claims(a.root); bad += b; print('claims:', 'ok, %d numbers' % n if not b else '%d problems' % len(b))
    if not a.fast:
        print('recomputing with %d processes' % a.workers); bad += recompute(a.root, pick, a.workers, a.keep)
    for x in bad:
        print('PROBLEM', x)
    print('NOT VERIFIED' if bad else 'VERIFIED (hashes, frozen rules and claims only; nothing recomputed)' if a.fast else 'VERIFIED (everything recomputed)' if pick == S else 'VERIFIED (recomputed: %s)' % ', '.join(pick)); return 0 if not bad else 1


if __name__ == '__main__':
    sys.exit(main())
