"""verify.py must reject a changed bundle. A copy is damaged in many ways; some tests also repair the manifest, as a careful forger would.
usage: python tests/test_tamper.py"""
import json, os, shutil, subprocess, sys, tempfile, unittest
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read(p):
    with open(p, 'rb') as f:
        return f.read()


def write(p, b):
    with open(p, 'wb') as f:
        f.write(b)


class Tamper(unittest.TestCase):
    @classmethod
    def setUpClass(c):
        c.tmp = tempfile.mkdtemp(prefix='tamper_'); c.B = os.path.join(c.tmp, 'b'); shutil.copytree(HERE, c.B, ignore=shutil.ignore_patterns('__pycache__'))

    @classmethod
    def tearDownClass(c):
        shutil.rmtree(c.tmp, ignore_errors=True)

    def run_verify(self, *a):
        r = subprocess.run([sys.executable, '-B', os.path.join(HERE, 'verify.py'), '--root', self.B] + list(a or ['--fast']), stdout=subprocess.PIPE, stderr=subprocess.STDOUT); return r.returncode, r.stdout.decode(errors='replace')

    def damaged(self, rel, change, *a, seal=False):
        p = os.path.join(self.B, rel); old = read(p); m = os.path.join(self.B, 'manifest.sha256'); om = read(m)
        try:
            new = change(old)
            if new is None:
                os.remove(p)
            else:
                write(p, new)
            if seal:
                self.assertEqual(self.run_verify('--seal')[0], 0)
            c, o = self.run_verify(*a); self.assertNotIn('Traceback', o); return c, o
        finally:
            write(p, old); write(m, om)

    def test_0_untouched_copy_passes(self):
        c, o = self.run_verify(); self.assertEqual(c, 0, o)

    def test_1_one_bit_in_the_input(self):
        c, o = self.damaged('inputs/espresso_venus_flux.npz', lambda b: b[:500000] + bytes([b[500000] ^ 1]) + b[500001:]); self.assertEqual(c, 1); self.assertIn('changed file: inputs/espresso_venus_flux.npz', o)

    def test_2_result_edited(self):
        c, o = self.damaged('results/lines.json', lambda b: b.replace(b'"passed": 32', b'"passed": 31', 1)); self.assertEqual(c, 1); self.assertIn('results/lines.json', o)

    def test_3_missing_file(self):
        c, o = self.damaged('results/dyad.json', lambda b: b' '); self.assertEqual(c, 1)

    def test_4_deleted_file(self):
        c, o = self.damaged('report.md', lambda b: None); self.assertEqual(c, 1); self.assertIn('missing file: report.md', o)

    def test_5_extra_file(self):
        p = os.path.join(self.B, 'results', 'extra.json'); write(p, b'{}'); c, o = self.run_verify(); os.remove(p); self.assertEqual(c, 1); self.assertIn('not in manifest', o)

    def test_6_code_edited(self):
        c, o = self.damaged('code/core.py', lambda b: b + b'\n'); self.assertEqual(c, 1)

    def test_6b_damaged_manifest(self):
        c, o = self.damaged('manifest.sha256', lambda b: b[:-90]); self.assertEqual(c, 1)

    def test_6c_deleted_files_that_the_checks_read(self):
        for f in ('VERDICT.json', 'results/lines.json', 'prereg/PREREG_LINES.sha256', 'manifest.sha256'):
            c, o = self.damaged(f, lambda b: None); self.assertEqual(c, 1, f); self.assertIn('missing', o)

    def test_6d_nan_or_long_dash_even_when_resealed(self):
        c, o = self.damaged('results/dyad.json', lambda b: b.replace(b'{', b'{"x": NaN, ', 1), seal=True); self.assertEqual(c, 1); self.assertIn('not strict JSON', o)
        c, o = self.damaged('report.md', lambda b: b + chr(0x2014).encode(), seal=True); self.assertEqual(c, 1); self.assertIn('long dash', o)

    def test_6e_forged_bytecode(self):
        d = os.path.join(self.B, 'code', '__pycache__'); os.makedirs(d); write(os.path.join(d, 'core.cpython-312.pyc'), b'x')
        try:
            c, o = self.run_verify(); self.assertEqual(c, 1); self.assertIn('compiled code is not allowed', o); self.assertEqual(self.run_verify('--seal')[0], 1)
        finally:
            shutil.rmtree(d)

    def test_7_claim_changed_and_manifest_repaired(self):
        def f(b):
            v = json.loads(b); x = next(n for q in v['claims'] for n in q['numbers'] if isinstance(n['value'], float)); x['value'] = x['value'] * 1.5 + 1; return json.dumps(v).encode()
        c, o = self.damaged('VERDICT.json', f, seal=True); self.assertEqual(c, 1); self.assertIn('VERDICT says', o)

    def test_7b_claim_hidden_by_coarse_rounding(self):
        def f(b):
            v = json.loads(b); x = next(n for q in v['claims'] for n in q['numbers'] if n['path'] == 'score/B'); x['value'] = .5; x['digits'] = 0; return json.dumps(v).encode()
        c, o = self.damaged('VERDICT.json', f, seal=True); self.assertEqual(c, 1); self.assertIn('too coarse', o)

    def test_8_frozen_rule_changed_and_manifest_repaired(self):
        c, o = self.damaged('prereg/PREREG_LINES.md', lambda b: b.replace(b'90 percent', b'50 percent'), seal=True); self.assertEqual(c, 1); self.assertIn('differs from the frozen version', o)

    def test_9_frozen_hash_list_changed_and_manifest_repaired(self):
        c, o = self.damaged('prereg/PREREG_LINES.sha256', lambda b: b[:-80], seal=True); self.assertEqual(c, 1); self.assertIn('hash list changed', o)

    def test_10_result_forged_and_manifest_repaired(self):
        def f(b):
            v = json.loads(b); k = sorted(v)[0]; v[k]['nominal']['scaled_plus_flat']['scale'] += .2; return json.dumps(v, indent=1).encode()
        c, o = self.damaged('results/budget.json', f, '--stage', 'budget', '--workers', '4', seal=True); self.assertEqual(c, 1); self.assertIn('recomputed budget.json differs', o)


if __name__ == '__main__':
    unittest.main()
