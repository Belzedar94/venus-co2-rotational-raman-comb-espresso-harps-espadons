"""Unit tests of the physics and of the fit. usage: python tests/test_physics.py"""
import os, sys, unittest
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'code')); sys.dont_write_bytecode = True
from core import *
import venus_rt as V
from ephem import info
from rules import passes, strict


class Physics(unittest.TestCase):
    def test_line_positions(self):
        l = raman_lines(T=240.); s = np.sort(l[l[:, 0] < 0][:, 0])[::-1]; self.assertAlmostEqual(s[0], -6 * B0, 9); self.assertTrue(np.allclose(np.diff(s), -8 * B0)); a = np.sort(l[l[:, 0] > 0][:, 0]); self.assertAlmostEqual(a[0], 6 * B0, 9); self.assertTrue(np.allclose(np.diff(a), 8 * B0)); self.assertAlmostEqual(l[:, 1].sum(), 1., 12)

    def test_odd_and_even_lines_do_not_overlap(self):
        e, o = raman_lines(T=240.), raman_lines(T=240., even=False, odd=True); s = e[e[:, 0] < 0][:, 0]; t = o[o[:, 0] < 0][:, 0]; self.assertTrue(np.allclose(np.abs(s[:, None] - t[None]).min(1), 4 * B0))

    def test_more_loss_than_gain(self):
        l = raman_lines(T=240.); S, A = l[l[:, 0] < 0][:, 1].sum(), l[l[:, 0] > 0][:, 1].sum(); self.assertTrue(.80 < A / S < .88)

    def test_template_keeps_a_flat_spectrum(self):
        self.assertTrue(np.allclose(template(np.ones(5000), raman_lines()), 1.)); self.assertTrue(np.allclose(convolve_kernel(np.ones(5000), np.array([-3.1, 0., 7.7]), np.array([.2, .5, .3])), 1.))

    def test_template_moves_light_the_right_way(self):
        R = np.ones(4001); R[2000] = 0.; t = template(R, [(-10., 1.)]); self.assertEqual(int(np.argmin(t)), 2000 - int(10 / D))             # energy lost: lower wavenumber

    def test_rayleigh_cross_section(self):
        self.assertAlmostEqual(V.rayleigh_cm2(532.) * 1e27, 13.4, delta=.5)                                                       # Sneep & Ubachs 2005: about 1.3e-26 cm2 near 532 nm

    def test_cloud_profile_against_published_values(self):
        A = V.atmosphere(550.); self.assertAlmostEqual(A['tcloud'], 34.72, delta=.5); self.assertAlmostEqual(A['top'], 70.45, delta=.2)          # Haus et al. 2016, Table 2

    def test_mie(self):
        mu = -np.cos(np.linspace(0, np.pi, 4001)); p, q = V.mie_phase(1e-2, 1.5, mu); self.assertAlmostEqual(q, 8 / 3 * 1e-8 * ((1.5 ** 2 - 1) / (1.5 ** 2 + 2)) ** 2, delta=1e-12); p, q = V.mie_phase(10., 1.5, mu); self.assertAlmostEqual(q, 2.8820, delta=2e-3)

    def test_hot_share(self):
        self.assertAlmostEqual(float(V.hot_share(np.array(250.))), 2 * np.exp(-1.438777 * 667.4 / 250), delta=2e-3)

    def test_monte_carlo_keeps_all_light_without_absorption(self):
        r = V.run(520., 4000, [1, 1], ground=1., deep=0.); self.assertAlmostEqual(r['bond'], 1., delta=.02)

    def test_phase_angle(self):
        self.assertAlmostEqual(info(56084.06)['phase'], 179.8, delta=.5)                    # transit of 6 June 2012

    def test_fit_returns_what_was_put_in(self):
        r = np.random.Generator(np.random.PCG64(3)); R = 1 - .5 * np.abs(np.convolve(r.normal(size=len(nu)) ** 6 / 60, np.exp(-np.linspace(-2, 2, 9) ** 2), 'same')).clip(0, 1); L = Design(R); t = template(R, raman_lines()); y = R + .03 * (t - R) + .02 * (1 - R) + r.normal(0, 1e-3, len(R)); p = gls(L.proj(y), stack([L.proj(t), L.proj(ONE)]))[0]; self.assertAlmostEqual(p[0], .03, delta=.001); self.assertAlmostEqual(p[1], .02, delta=.001)

    def test_rules(self):
        g = dict(best=1., gain=100., next_peak=10., even=2., even_err=.2, odd=0., odd_err=.2); self.assertTrue(strict(g)); self.assertFalse(passes(dict(g, best=1.01))); self.assertFalse(passes(dict(g, next_peak=60.))); self.assertFalse(strict(dict(g, even=-2.))); self.assertFalse(strict(dict(g, odd=2.)))

    def test_model_numbers_quoted_in_the_report(self):
        """cross section, Raman part, gas depth above / inside / below the clouds, cloud depth, absorber, single scattering albedo at 57 to 71 km"""
        import json
        with open(os.path.join(HERE, 'results', 'model_calib.json')) as f:
            C = json.load(f)
        T = {400: (4.35e-26, 4.31e-27, .023, .95, 59.9, 33.3, .188, .985), 520: (1.47e-26, 1.40e-27, .008, .32, 20.2, 34.1, .025, .998), 640: (6.26e-27, 5.86e-28, .003, .14, 8.6, 34.6, 0., 1.)}
        for l, q in T.items():
            u = C['nominal_%d' % l]['absorber']; A = V.atmosphere(l, uvabs=u); z = A['z']; t = np.diff(A['tau']); g = t * A['ray']; k = (z >= 57) & (z < 71); x = V.rayleigh_cm2(l)
            m = (x, x * V.raman_share(l), g[z > 70.4].sum(), g[(z >= 47.5) & (z <= 70.4)].sum(), g[z < 47.5].sum(), A['tcloud'], u, 1 - u / t[k].sum())
            for v, w, tol in zip(m, q, (.005e-26, .005e-27 if l < 640 else .005e-28, .0006, .006, .06, .06, .0006, .0006)):
                self.assertAlmostEqual(v, w, delta=tol)
        p = lambda h: float(np.exp(np.interp(h, V.Z, np.log(V.P)))); self.assertAlmostEqual(p(47.5), 1.45, delta=.006); self.assertAlmostEqual(p(70.4), .034, delta=.0006)


if __name__ == '__main__':
    unittest.main()
