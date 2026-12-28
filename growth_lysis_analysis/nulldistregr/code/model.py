"""Standardized Bayesian linear models for the six-hour coupling analysis."""

import sys
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import pandas as pd
from numpyro.infer import MCMC, NUTS
from numpyro.infer.util import log_density

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from BayesLinearRegress import BayesLinearRegress

jax.config.update("jax_enable_x64", True)
CHAINS = 4
TARGET = 0.99


def load_data(hour):
    """Read and align the calibration and experimental input files.

    Args:
        hour: Time in hours at which experimental log PTR is evaluated.

    Returns:
        Strain names, sorted hours, padded calibration log PTR and growth
        matrices, valid-row mask, log PTR (strain, replicate) and log OD
        (strain, replicate, time). The mask excludes all padding from fits.
    """
    cal = pd.read_csv(ROOT / "data/first_data-lnPTR-growth_rate-plot_57strains.csv")
    od = pd.read_csv(ROOT / "data/OD_barcode_counts_3replicates.txt", sep="\t")
    names = sorted(cal.strain.unique(), key=lambda s: int(s[1:]))
    times = np.sort(od.time.unique())
    if set(od.name) != set(names) or hour not in times or set(od.rep) != {1, 2, 3}:
        raise ValueError("Check strain names, replicates and requested time")
    grid = pd.MultiIndex.from_product([names, [1, 2, 3], times])
    rows = od.set_index(["name", "rep", "time"]).reindex(grid)
    ptr = rows.ln_ptr.to_numpy().reshape(len(names), 3, -1)[:, :, times == hour].squeeze(-1)
    y = rows.ln_od_ind.to_numpy().reshape(len(names), 3, -1)
    # Pad the ragged growth calibration with zeros after centering.
    groups = [cal[cal.strain == name] for name in names]
    n = np.array([len(a) for a in groups])
    mask = np.arange(n.max()) < n[:, None]
    x, growth = [
        np.stack([np.pad(a[key].to_numpy(), (0, n.max() - len(a))) for a in groups])
        for key in ["ln_ptr", "growth_rate"]
    ]
    if not all(np.isfinite(a).all() for a in (x, growth, y, ptr)):
        raise ValueError("Nonfinite or missing data")
    return names, times, x, growth, mask, ptr, y


def design(x, y):
    """Decompose a standardized design once, before sampling.

    Args:
        x: Standardized design including the zero constant column.
        y: Corresponding standardized observations.

    Returns:
        Singular values, right singular vectors (rows), rotated responses,
        orthogonal residual sum of squares and observation count.
    """
    u, s, vt = jnp.linalg.svd(x, full_matrices=False)
    c = u.T @ y
    return s, vt, c, jnp.sum((y - u @ c) ** 2), len(y)


def transform(q, basis):
    """Map unconstrained NUTS coordinates back to the source parameters.

    Args:
        q: Log scale ratio, shifted log noise and standardized coefficients.
        basis: Output of design for this regression.

    Returns:
        Parameter dictionary in the source model's units and log absolute
        Jacobian determinant, including the change from logs to scales.
    """
    s, vt, c, rss, n = basis
    h, w, z = q[0], q[1], q[2:]
    r = jnp.exp(h)
    den = 1 + (r * s) ** 2
    noise = jnp.exp(w / jnp.sqrt(2 * n)) * jnp.sqrt((rss + jnp.sum(c**2 / den)) / n)
    tau = r * noise
    sd = tau / jnp.sqrt(den)
    beta = vt.T @ (s * c * r**2 / den + sd * z)
    log_j = jnp.log(noise) + jnp.log(tau) - 0.5 * jnp.log(2 * n) + jnp.log(sd).sum()
    return {"beta": beta, "sigma": noise, "tau": tau}, log_j


@lru_cache(maxsize=24)
def _runner(p, warmup, draws, target):
    """Compile independent source-model chains with a coordinate change.

    Args:
        p: Number of design columns including the centered constant.
        warmup: Adaptation iterations per chain.
        draws: Retained iterations per chain.
        target: Target acceptance probability.

    Returns:
        A vectorized function taking arrays of keys, designs and responses.
    """
    template = BayesLinearRegress(np.zeros((2, p - 1)), np.zeros(2))

    def single(key, x, y):
        """Run one chain for standardized x and y using an independent key.

        Returns:
            Source parameter draws and retained sampler diagnostics.
        """
        basis = design(x, y)

        def energy(q):
            """Return negative source log density in coordinates q."""
            params, log_j = transform(q, basis)
            joint, _ = log_density(template.MCMC_model, (), {"X": x, "y": y}, params)
            return -joint - log_j

        init, sample = jax.random.split(key)
        initial = jax.random.normal(init, (p + 2,))
        mcmc = MCMC(
            NUTS(potential_fn=energy, target_accept_prob=target),
            num_warmup=warmup,
            num_samples=draws,
            progress_bar=False,
        )
        mcmc.run(sample, init_params=initial, extra_fields=("num_steps", "accept_prob"))
        params, _ = jax.vmap(transform, in_axes=(0, None))(mcmc.get_samples(), basis)
        return params, mcmc.get_extra_fields()

    return jax.jit(jax.vmap(single))


def sample_nuts(x, y, seed, warmup, draws, workers, target=TARGET, batch_size=16):
    """Run NUTS on many independent regressions with equal input shapes.

    Args:
        x: Source-standardized designs (fit, observation, feature plus constant).
        y: Source-standardized responses (fit, observation).
        seed: Integer seed for the array of independent JAX keys.
        warmup: Adaptation iterations per fit.
        draws: Retained draws per fit.
        workers: Maximum concurrent CPU batches.
        target: NUTS target acceptance probability.
        batch_size: Maximum number of independent fits per vectorized call.

    Returns:
        Samples indexed by parameter and diagnostics indexed by field.
        Both start with (fit, draw). The final beta axis indexes coefficients.
    """
    count = len(x)
    size = min(batch_size, count)
    keys = np.asarray(jax.random.split(jax.random.PRNGKey(seed), count))
    runner = _runner(x.shape[2], warmup, draws, target)

    def block(start):
        """Evaluate a batch, discarding padding in the final partial batch.

        Args:
            start: First fit index in this batch.

        Returns:
            Pair of dictionaries, trimmed to the valid fit count.
        """
        stop = min(start + size, count)
        idx = np.arange(start, start + size).clip(max=count - 1)
        result = runner(keys[idx], x[idx], y[idx])
        return jax.tree.map(lambda v: np.asarray(v)[: stop - start], result)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        blocks = list(pool.map(block, range(0, count, size)))
    result = jax.tree.map(lambda *parts: np.concatenate(parts, axis=0), *blocks)
    if not all(np.isfinite(a).all() for a in jax.tree.leaves(result)):
        raise FloatingPointError("Nonfinite NUTS result")
    return result


def regression(model, raw_x, raw_y):
    """Apply run_single's normalization on a batch of raw input draws.

    Args:
        model: BayesLinearRegress initialized on the posterior mean points.
        raw_x: Array of growth draws (fit, strain).
        raw_y: Matching lysis draws (fit, strain).

    Returns:
        Design with a centered constant and response using fixed reference scales.
    """
    x = np.stack([np.ones_like(raw_x), raw_x], axis=-1)
    return (x - model.X_mean) / model.X_std, (raw_y - model.y_mean) / model.y_std


def transition_stats(experiment, stage, ids, info):
    """Summarize retained NUTS transitions without treating warm-up as data.

    Args:
        experiment: Zero-based simulation index, or -1 for observed data.
        stage: Name of the model stage.
        ids: Fit labels, one for each row in info.
        info: Arrays of retained transition diagnostics.

    Returns:
        DataFrame of diagnostic counts by fit label and chain.
    """
    return pd.DataFrame(
        {
            "experiment": experiment,
            "stage": stage,
            "fit": ids,
            "draws": info["diverging"].shape[1],
            "divergences": info["diverging"].sum(1),
            "depth_limit": (info["num_steps"] >= 1023).sum(1),
            "acceptance": info["accept_prob"].mean(1),
        }
    )


def upstream(data, cal, od, seed, draws, warmup, workers, experiment):
    """Fit Models 1 and 2 using independent chains for each strain or curve.

    Args:
        data: Design and identifiers from load_data.
        cal: Padded calibration response for one experiment.
        od: Log OD response (strain, replicate, time).
        seed: NumPy SeedSequence for independent NUTS fits.
        draws: Retained draws per chain.
        warmup: Adaptation steps per chain.
        workers: Maximum concurrent CPU batches.
        experiment: Simulation ID, or -1 for observed data.

    Returns:
        Posterior arrays in original units in the order calibration intercept,
        slope and noise, OD intercept, three cubic coefficients and noise,
        then the standardized prior scales. Axes start with chain, draw and
        strain. OD terms also index replicate. The second return value is
        a table of retained transition diagnostics.
    """
    names, times, x, _, mask, _, _ = data
    rng = np.random.default_rng(seed)
    dims = (CHAINS, draws, len(names))
    const, slope, sigma, tau = [np.empty(dims) for _ in range(4)]
    c0, omega, od_tau = [np.empty((*dims, 3)) for _ in range(3)]
    cubic = np.empty((*dims, 3, 3))
    stats = []
    counts = mask.sum(-1)
    poly = np.column_stack([times, times**2, times**3])
    groups = [("OD", [(i, r) for i in range(len(names)) for r in range(3)])]
    groups.extend(
        ("calibration", [(i, None) for i in np.flatnonzero(counts == length)])
        for length in np.unique(counts)
    )
    for stage, indices in groups:
        models = [
            BayesLinearRegress(poly, od[i, r])
            if r is not None
            else BayesLinearRegress(x[i, mask[i], None], cal[i, mask[i]])
            for i, r in indices
        ]
        xs = np.repeat(np.stack([m.X_rescaled for m in models]), CHAINS, axis=0)
        ys = np.repeat(np.stack([m.y_rescaled for m in models]), CHAINS, axis=0)
        result, info = sample_nuts(xs, ys, int(rng.integers(2**32)), warmup, draws, workers)
        labels = [
            f"{names[i]}.{0 if r is None else r + 1}.{c + 1}"
            for i, r in indices
            for c in range(CHAINS)
        ]
        stats.append(transition_stats(experiment, stage, labels, info))
        for k, ((i, r), m) in enumerate(zip(indices, models)):
            part = slice(k * CHAINS, (k + 1) * CHAINS)
            coeff = result["beta"][part, :, 1:] * m.y_std / m.X_std[1:]
            intercept = m.y_mean - np.sum(coeff * m.X_mean[1:], axis=-1)
            noise = result["sigma"][part] * m.y_std
            if r is None:
                const[:, :, i], slope[:, :, i] = intercept, coeff[..., 0]
                sigma[:, :, i], tau[:, :, i] = noise, result["tau"][part]
            else:
                c0[:, :, i, r], cubic[:, :, i, r] = intercept, coeff
                omega[:, :, i, r], od_tau[:, :, i, r] = noise, result["tau"][part]
    posterior = (const, slope, sigma, c0, cubic, omega, tau, od_tau)
    if not all(np.isfinite(v).all() for v in posterior):
        raise FloatingPointError("Nonfinite upstream draws")
    return posterior, pd.concat(stats, ignore_index=True)


def rates(params, ptr, hour):
    """Evaluate growth and the cubic time derivative in inverse hours.

    Args:
        params: Raw-scale upstream parameters or one simulated parameter set.
        ptr: Experimental log PTR indexed by strain and replicate.
        hour: Time at which to differentiate the log OD polynomial.

    Returns:
        Growth and net rates with matching trailing strain and replicate axes.
    """
    intercept, slope, _, _, cubic, _ = params[:6]
    return intercept[..., None] + slope[..., None] * ptr, np.einsum(
        "...j,j->...", cubic, [1.0, 2 * hour, 3 * hour**2]
    )


def model4(g, n, seed, warmup, workers, experiment):
    """Run the original composition sampler with one NUTS draw per rate draw.

    Args:
        g: Growth draws (chain, draw, strain, replicate).
        n: Matching net-rate draws.
        seed: NumPy SeedSequence for the conditional NUTS chains.
        warmup: Independent adaptation iterations per conditional fit.
        workers: Maximum concurrent vectorized batches.
        experiment: Simulation index, or -1 for observed data.

    Returns:
        Dictionary of intercept, slope and residual scale draws in raw units,
        positive-growth mask (strain, replicate) and transition diagnostics.
        Each sample array has shape (chain, draw, replicate).
    """
    rng = np.random.default_rng(seed)
    lysis = g - n
    keep = g.mean((0, 1)) > 0
    samples = {k: np.empty((*g.shape[:2], g.shape[-1])) for k in ("slope", "intercept", "sigma")}
    reports = []
    for r, mask in enumerate(keep.T):
        if mask.sum() < 3:
            raise ValueError("Fewer than three retained strains")
        gx = g[..., r][..., mask].reshape(-1, mask.sum())
        ly = lysis[..., r][..., mask].reshape(gx.shape)
        reference = BayesLinearRegress(gx.mean(0)[:, None], ly.mean(0))
        x, y = regression(reference, gx, ly)
        params, info = sample_nuts(
            x, y, int(rng.integers(2**32)), warmup, 1, workers, batch_size=64
        )
        print(
            f"Dataset {experiment}, replicate {r + 1}: {mask.sum()} of {len(mask)} strains, {info['diverging'].sum()} divergences.",
            flush=True,
        )
        slope = params["beta"][:, 0, 1].reshape(g.shape[:2]) * reference.y_std / reference.X_std[1]
        samples["slope"][..., r] = slope
        samples["intercept"][..., r] = reference.y_mean - slope * reference.X_mean[1]
        samples["sigma"][..., r] = params["sigma"].reshape(g.shape[:2]) * reference.y_std
        # Each conditional chain contributes one retained transition. Aggregate
        # counts by upstream chain rather than claiming per-fit R-hat.
        grouped = {k: v.reshape(g.shape[:2]) for k, v in info.items()}
        reports.append(
            transition_stats(
                experiment, "composition", [f"{r + 1}.{c + 1}" for c in range(len(g))], grouped
            )
        )
    return samples, keep, pd.concat(reports, ignore_index=True)
