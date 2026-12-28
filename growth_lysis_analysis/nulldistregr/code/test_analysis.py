import unittest

import jax
import jax.numpy as jnp
import numpy as np
from numpyro.infer.util import log_density

if __package__:
    from .model import (
        BayesLinearRegress,
        design,
        rates,
        regression,
        sample_nuts,
        transform,
    )
    from .analysis import association
    from .run import generate, reported_fit, summarize
else:
    from model import (
        BayesLinearRegress,
        design,
        rates,
        regression,
        sample_nuts,
        transform,
    )
    from analysis import association
    from run import generate, reported_fit, summarize


class PredictiveTests(unittest.TestCase):
    def setUp(self):
        """Prepare a small fixed design with known generating rates."""
        self.rng = np.random.default_rng(5)
        size = 16
        self.times = np.array([4.0, 5.0, 6.0, 8.0, 10.0])
        self.mask = np.arange(12) < self.rng.integers(8, 13, (size, 1))
        x = np.where(self.mask, self.rng.normal(size=(size, 12)), 0)
        self.ptr = self.rng.uniform(0.1, 1.0, (size, 3))
        self.data = (list(range(size)), self.times, x, None, self.mask, self.ptr, None)
        self.a = self.rng.uniform(0.05, 0.2, size)
        self.b = self.rng.uniform(0.3, 1, size)
        self.g = self.a[:, None] + self.b[:, None] * self.ptr
        self.cubic = self.rng.normal(size=(size, 3, 3)) * [0.05, 0.003, 0.0001]
        self.net = self.cubic @ np.array([1.0, 12.0, 108.0])
        self.posterior = tuple(
            a[None, None]
            for a in (
                self.a,
                self.b,
                np.zeros(size),
                np.ones_like(self.ptr),
                self.cubic,
                np.zeros_like(self.ptr),
            )
        )

    def test_association_across_strains(self):
        """Check sample moments across strains, separately for each posterior draw."""
        g = self.rng.normal(size=(5, 12))
        lysis = g - self.rng.normal(size=g.shape)
        for x, y, row in zip(g, lysis, association(g, lysis)):
            cov = np.cov(x, y)
            np.testing.assert_allclose(row, [cov[0, 1], cov[0, 0], cov[1, 1]])

    def test_shuffle_preserves_independently_sampled_lysis(self):
        """Check the plotted lysis arrays when growth varies across posterior draws."""
        posterior = [np.repeat(v, 6, axis=0) for v in self.posterior]
        posterior[0] += self.rng.normal(size=posterior[0].shape)
        _, _, g, after, before = generate(self.data, posterior, 10, self.rng)
        self.assertFalse(np.allclose(g - self.net, before))
        np.testing.assert_array_equal(np.sort(before, axis=1), np.sort(after, axis=1))

    def test_fixed_design_and_null_derivative(self):
        """Check the retained design and derivative of the tilted curve."""
        cal, y, g, l, before = generate(self.data, self.posterior, 30, self.rng)
        lc = np.broadcast_to(self.g - self.net, l.shape)
        expected = np.where(self.mask, self.a[:, None] + self.b[:, None] * self.data[2], 0)
        np.testing.assert_allclose(cal, np.broadcast_to(expected, cal.shape))
        np.testing.assert_allclose(g, np.broadcast_to(self.g, g.shape))
        np.testing.assert_allclose(before, lc)
        np.testing.assert_allclose(np.sort(l, axis=1), np.sort(lc, axis=1))
        np.testing.assert_allclose(
            y[..., 2], np.broadcast_to(1 + self.cubic @ [6, 36, 216], g.shape)
        )
        w = np.linalg.solve((self.times[:4] - 6)[None, :] ** np.arange(4)[:, None], [0, 1, 0, 0])
        np.testing.assert_allclose(y[..., :4] @ w, g - l, atol=1e-12)

    def test_null_is_unrelated_and_permuted_separately(self):
        """Check independence and separate permutations by replicate."""
        _, _, g, l, before = generate(self.data, self.posterior, 2500, self.rng)
        cov = association(g.swapaxes(1, 2), l.swapaxes(1, 2))[..., 0]
        self.assertTrue(np.all(np.abs(cov.mean(0)) < 4 * cov.std(0) / np.sqrt(len(cov))))
        idx = np.argsort(before, axis=1)
        sources = np.take_along_axis(idx, np.argsort(np.argsort(l, axis=1), axis=1), axis=1)
        self.assertFalse(np.array_equal(sources[..., 0], sources[..., 1]))

    def test_parameters_drawn_together_and_noise_is_generated(self):
        """Keep calibration coefficients together when sampling noise."""
        # Pair a and b so the predicted mean at log PTR = 1 must equal 2.
        p = [np.repeat(a, 2, axis=0) for a in self.posterior]
        p[0][0] = 0.25
        p[0][1] = 0.75
        p[1] = 2 - p[0]
        p[2][1] = 0.3
        p[5][:] = 0.1
        data = (*self.data[:5], np.ones_like(self.ptr), None)
        cal, y, g, _, _ = generate(data, p, 100, self.rng)
        np.testing.assert_allclose(g, 2)
        self.assertGreater(cal[:, 0, 0].std(), 0.01)
        self.assertGreater(y[:, 0, 0, 2].std(), 0.05)

    def test_score_after_averaging(self):
        """Keep all reported scores, including negative values."""
        g = np.broadcast_to(np.arange(-1.0, 5.0)[None, None, :, None], (2, 2, 6, 1))
        l = g + np.array([-1.0, 1.0])[None, :, None, None]
        samples = {"intercept": np.zeros((2, 2, 1)), "slope": np.ones((2, 2, 1))}
        keep = g.mean((0, 1)) > 0
        good, _ = reported_fit(g, g - l, keep, samples)
        self.assertAlmostEqual(good["r2"].item(), 1.0)
        samples["slope"][:] = -1
        samples["intercept"][:] = 5
        bad, _ = reported_fit(g, g - l, keep, samples)
        self.assertAlmostEqual(bad["r2"].item(), -3.0)
        summary = summarize(good, {k: np.stack([bad[k], good[k]]) for k in bad})
        self.assertEqual(summary.iloc[0].at_least_observed, 1)
        self.assertEqual(summary.iloc[0].below_zero, 1)

    def test_fixed_scores_for_observed_and_null(self):
        """Both colors use fixed strain means and matched line parameters."""
        g = self.rng.normal(size=(4, 30, 12, 3)) + 1
        n = self.rng.normal(size=g.shape) * 0.3
        samples = {
            "slope": self.rng.normal(size=(4, 30, 3)),
            "intercept": self.rng.normal(size=(4, 30, 3)),
        }
        keep = g.mean((0, 1)) > 0
        _, scores = reported_fit(g, n, keep, samples)
        for r in range(3):
            x = g[..., r].mean((0, 1))[keep[:, r]]
            y = (g - n)[..., r].mean((0, 1))[keep[:, r]]
            pred = samples["intercept"][1, 8, r] + samples["slope"][1, 8, r] * x
            self.assertAlmostEqual(
                scores[1, 8, r], 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
            )

    def test_src_model(self):
        """Compare the batch wrapper to run_single on the same standardized design."""
        x = self.rng.normal(size=(24, 1))
        y = 0.5 + x[:, 0] + self.rng.normal(size=24) * 0.2
        m = BayesLinearRegress(x, y)
        X, Y = regression(m, x.T, y[None])
        np.testing.assert_allclose(X[0], m.X_rescaled)
        np.testing.assert_allclose(Y[0], m.y_rescaled)
        # Vectorized NUTS trajectories can diverge numerically from a scalar
        # execution. Check posterior summaries of the identified parameters.
        samples, diag = sample_nuts(X, Y, 32, 1500, 4000, 1, target=0.95)
        from numpyro.infer import NUTS

        ref = m.run_single(
            NUTS(m.MCMC_model, target_accept_prob=0.95),
            x,
            y,
            jax.random.PRNGKey(99),
            num_warmup=1500,
            num_samples=4000,
        )
        for key in ("beta", "sigma", "tau"):
            self.assertTrue(np.isfinite(samples[key]).all())
            self.assertEqual(samples[key][0].shape, ref[key].shape)
        # The centered intercept column is zero. Its prior-only coefficient
        # does not enter predictions and can have extremely heavy tails.
        for new, old in [
            (samples["beta"][0, :, 1], ref["beta"][:, 1]),
            (samples["sigma"][0], ref["sigma"]),
        ]:
            np.testing.assert_allclose(
                np.quantile(new, [0.1, 0.5, 0.9]),
                np.quantile(old, [0.1, 0.5, 0.9]),
                atol=0.035,
                rtol=0,
            )
        self.assertEqual(diag["diverging"].shape, (1, 4000))

    def test_density_and_jacobian(self):
        """Compare source plus Jacobian with a separate Gaussian density identity."""
        t = self.times
        for m in [
            BayesLinearRegress(self.rng.normal(size=(18, 1)), self.rng.normal(size=18)),
            BayesLinearRegress(t[:, None] ** np.arange(1, 4), self.rng.normal(size=len(t))),
        ]:
            X = jnp.asarray(m.X_rescaled)
            Y = jnp.asarray(m.y_rescaled)
            n, p = X.shape
            basis = design(X, Y)

            def pack(q, basis=basis):
                """Return constrained parameters as a vector for differentiation."""
                v, _ = transform(q, basis)
                return jnp.r_[v["sigma"], v["tau"], v["beta"]]

            for h in (-4.0, 0.0, 4.0):
                q = jnp.linspace(-1, 1, p + 2).at[0].set(h)
                params, jac = transform(q, basis)
                actual = jnp.linalg.slogdet(jax.jacfwd(pack)(q))[1]
                np.testing.assert_allclose(jac, actual, atol=1e-9, rtol=1e-9)
                lp, _ = log_density(m.MCMC_model, (), {"X": X, "y": Y}, params)
                noise, tau = params["sigma"], params["tau"]
                cov = noise**2 * jnp.eye(n) + tau**2 * (X @ X.T)
                log_y = -0.5 * (
                    n * jnp.log(2 * jnp.pi)
                    + jnp.linalg.slogdet(cov)[1]
                    + Y @ jnp.linalg.solve(cov, Y)
                )
                log_z = -0.5 * (p * jnp.log(2 * jnp.pi) + jnp.sum(q[2:] ** 2))
                scales = sum(jnp.log(2 / jnp.pi) - jnp.log1p(a * a) for a in (noise, tau))
                expected = log_y + log_z + scales + jnp.log(noise * tau / jnp.sqrt(2 * n))
                np.testing.assert_allclose(lp + jac, expected, atol=1e-7, rtol=1e-8)

    def test_inclusion_per_replicate(self):
        """Apply the strict positive posterior mean rule once per strain and replicate."""
        g = np.array([[[-1, 1, 0], [1, 2, 1], [3, 0, 4], [4, -2, 2]]], float)[None]
        g = np.concatenate([g - 1.5, g + 1.5], axis=1)
        keep = np.array(
            [[False, True, False], [True, True, True], [True, False, True], [True, False, True]]
        )
        fit = {"slope": np.ones((1, 2, 3)), "intercept": np.zeros((1, 2, 3))}
        result, _ = reported_fit(g, g * 0, keep, fit)
        np.testing.assert_array_equal(result["included"], keep)
        with self.assertRaises(ValueError):
            reported_fit(g, g * 0, g.mean((0, 1)) >= 0, fit)

    def test_rates(self):
        """Check raw coefficients against the source prediction formula."""
        params = tuple(v[0, 0] for v in self.posterior)
        growth, net = rates(params, self.ptr, 6)
        np.testing.assert_allclose(growth, self.g)
        np.testing.assert_allclose(net, self.net)


if __name__ == "__main__":
    unittest.main()
