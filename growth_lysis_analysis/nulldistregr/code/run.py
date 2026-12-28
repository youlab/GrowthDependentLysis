"""Posterior predictive simulation with a randomized lysis marginal at fixed PTR.

Run with python nulldistregr/code/run.py from the project root.
No rows or replicates are bootstrapped. See ../analysis/latex/Analysis.tex.
"""

import argparse
import hashlib
import json
from pathlib import Path

import jax
import numpy as np
import numpyro
import pandas as pd

if __package__:
    from .model import (
        CHAINS,
        ROOT,
        TARGET,
        BayesLinearRegress,
        _runner,
        load_data,
        model4,
        rates,
        transition_stats,
        upstream,
    )
else:
    from model import (
        CHAINS,
        ROOT,
        TARGET,
        BayesLinearRegress,
        _runner,
        load_data,
        model4,
        rates,
        transition_stats,
        upstream,
    )

DEST = Path(__file__).resolve().parents[1] / "results"
HOUR = 6
OBSERVED_SEED = 42
OD_STRIDE = 20
PARAMS = (
    "cal_intercept",
    "cal_slope",
    "cal_noise",
    "od_intercept",
    "od_cubic",
    "od_noise",
    "cal_scale",
    "od_scale",
)


def generate(data, posterior, count, rng):
    """Simulate fixed-design calibration and null log OD datasets.

    Sample coefficients and noise together. Break the pairing by independently
    drawing and permuting lysis within each replicate.

    Args:
        data: Observed design from load_data.
        posterior: Parameters with leading axes (pooled draw, 1, strain).
        count: Number of synthetic experiments.
        rng: NumPy generator for sampling and measurement noise.

    Returns:
        Synthetic calibration and log OD, growth, shuffled lysis and original lysis.
        Each array starts with experiment and strain.
    """
    names, times, x, _, mask, ptr, _ = data
    strains = np.arange(len(names))
    reps = np.arange(ptr.shape[1])
    n_draws = len(posterior[0])

    def sample():
        """Draw separate parameter vectors for each strain and OD series.

        Returns:
            Six arrays in the same order as the first six upstream outputs.
        """
        cal_idx = rng.integers(n_draws, size=(count, len(names)))
        od_idx = rng.integers(n_draws, size=(count, *ptr.shape))
        cal = [v[cal_idx, 0, strains] for v in posterior[:3]]
        od = [v[od_idx, 0, strains[:, None], reps] for v in posterior[3:6]]
        return (*cal, *od)

    params = sample()
    a, b, sigma, c0, cubic, omega = params
    g, n = rates(params, ptr, HOUR)
    other_g, other_n = rates(sample(), ptr, HOUR)
    original_l = other_g - other_n
    null_l = rng.permuted(original_l, axis=1)
    null_n = g - null_l
    # Keep the measured predictor values and every strain's original row count.
    cal_mean = a[..., None] + b[..., None] * x
    calibration = np.where(mask, cal_mean + sigma[..., None] * rng.normal(size=cal_mean.shape), 0.0)
    curve = c0[..., None] + np.einsum(
        "...j,jk->...k", cubic, times[None, :] ** np.arange(1, 4)[:, None]
    )
    noisy_od = curve + omega[..., None] * rng.normal(size=curve.shape)
    # Tilt the drawn curve so its derivative at 6 h is exactly G - shuffled L.
    null_od = noisy_od + (null_n - n)[..., None] * (times - HOUR)
    return calibration, null_od, g, null_l, original_l


def diagnostics(arrays, group, first=0):
    """Evaluate rank-normalized split R-hat and bulk and tail ESS.

    Args:
        arrays: Dictionary with chain and draw as the first two axes.
        group: Label for the fitted stage.
        first: Zero-based null dataset index, or -1 for observed.

    Returns:
        One diagnostic row per scalar. Remaining indices are one-based.
    """
    import arviz as az

    rows = []
    for key, values in arrays.items():
        v = values.reshape(*values.shape[:2], -1)
        ds = az.convert_to_dataset({key: v})
        checks = [az.rhat(ds, method="rank"), az.ess(ds, method="bulk"), az.ess(ds, method="tail")]
        for idx, (rh, bulk, tail) in zip(
            np.ndindex(values.shape[2:]), zip(*(d[key].values for d in checks))
        ):
            ok = np.isfinite([rh, bulk, tail]).all() and rh < 1.01 and min(bulk, tail) >= 400
            rows.append(
                (group, first, key, ".".join(str(k + 1) for k in idx), rh, bulk, tail, bool(ok))
            )
    return pd.DataFrame(
        rows, columns=["group", "experiment", "quantity", "index", "rhat", "bulk", "tail", "pass"]
    )


def reported_fit(g, n, keep, samples):
    """Evaluate one mean line and every sampled line on the same mean rates.

    Args:
        g: Growth samples (chain, draw, strain, replicate).
        n: Corresponding net-rate samples.
        keep: Positive mean growth mask (strain, replicate).
        samples: Slope and intercept arrays (chain, draw, replicate).

    Returns:
        Mean rates, mask, mean coefficients and reported Model 4 scores by
        replicate, followed by R² for each line conditional on mean rates.
    """
    x, y = g.mean((0, 1)), (g - n).mean((0, 1))
    if not np.array_equal(keep, x > 0):
        raise ValueError("Growth filter does not match posterior means")
    a, b = samples["intercept"], samples["slope"]
    center = np.mean(y, axis=0, where=keep)
    total = np.sum((y - center) ** 2, axis=0, where=keep)
    if not np.all(total > 0):
        raise ValueError("R² undefined for constant lysis")
    residual = y - a[..., None, :] - b[..., None, :] * x
    lines = 1 - np.sum(residual**2, axis=-2, where=keep) / total
    am, bm = a.mean((0, 1)), b.mean((0, 1))
    score = 1 - np.sum((y - am - bm * x) ** 2, axis=0, where=keep) / total
    return {
        "G_mean": x,
        "L_mean": y,
        "included": keep,
        "slope": bm,
        "intercept": am,
        "r2": score,
    }, lines


def input_checks(params, g, n, experiment):
    """Check posterior inputs and derived rates for a single dataset.

    Args:
        params: Eight arrays from upstream.
        g: Growth draws.
        n: Net-rate draws.
        experiment: Simulation index or -1 for observed data.

    Returns:
        Diagnostic table for every upstream scalar and rate.
    """
    return diagnostics(
        dict(zip(PARAMS, params)) | {"G": g, "N": n, "L": g - n}, "inputs", experiment
    )


def summarize(observed, null):
    """Summarize the distribution of one reported score per experiment.

    Args:
        observed: Observed reported_fit output dictionary.
        null: Same fields stacked along the leading experiment axis.

    Returns:
        DataFrame with observed values, null ranges and exceedance counts.
    """
    rows = []
    for key in ("r2", "slope", "intercept"):
        for j, values in enumerate(null[key].T):
            obs = observed[key][j]
            rows.append(
                [
                    key,
                    j + 1,
                    obs,
                    len(values),
                    np.min(values),
                    *np.quantile(values, [0.025, 0.5, 0.975]),
                    np.max(values),
                    int((values >= obs).sum()),
                    int((values < 0).sum()),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=[
            "quantity",
            "rep",
            "observed",
            "simulations",
            "null_min",
            "null_lo",
            "null_median",
            "null_hi",
            "null_max",
            "at_least_observed",
            "below_zero",
        ],
    )


def save_npz(path, **arrays):
    """Write one checkpoint atomically for interruption-safe restarts.

    Args:
        path: Destination NumPy archive.
        **arrays: Named numeric arrays for one complete stage.

    Returns:
        None. A partial temporary file is never read as a checkpoint.
    """
    tmp = path.with_suffix(".pending.npz")
    np.savez_compressed(tmp, **arrays)
    tmp.replace(path)


def finish_fit(params, data, seed, warmup, workers, experiment):
    """Run conditional regressions and score a dataset.

    Args:
        params: Posterior calibration and OD arrays for this dataset.
        data: Observed design from load_data.
        seed: Conditional regression SeedSequence.
        warmup: NUTS adaptation steps per rate draw.
        workers: Number of simultaneous vectorized batches.
        experiment: Null index, or -1 for observed.

    Returns:
        Observed-style archive of rates, coefficients and inclusion mask,
        followed by NUTS transition counts.
    """
    g, n = rates(params, data[5], HOUR)
    samples, keep, stats = model4(g, n, seed, warmup, workers, experiment)
    return dict(**samples, G=g, N=n, included=keep, strain=np.array(data[0], dtype=str)), stats


def assess(fit, experiment):
    """Compute the reported statistics and check the composition chains.

    Args:
        fit: Dictionary from finish_fit.
        experiment: Zero-based replicate simulation ID, or -1 for observed.

    Returns:
        Reported model statistics, individual line scores and chain diagnostics.
    """
    scores, lines = reported_fit(fit["G"], fit["N"], fit["included"], fit)
    vals = {k: fit[k] for k in ("slope", "intercept", "sigma")}
    checks = diagnostics(dict(**vals, line_score=lines), "composition", experiment)
    return scores, lines, checks


def extend_od(data, od, params, stats, seed, warmup, index, checks):
    """Extend low-ESS simulated OD chains with the same data and random keys.

    Args:
        data: Fixed experimental design.
        od: Simulated log OD responses.
        params: Upstream draws. Replace only flagged OD slots in place.
        stats: Per-chain transition counts, updated in place.
        seed: Original upstream SeedSequence.
        warmup: Original adaptation length.
        index: Zero-based simulated dataset ID.
        checks: First-pass diagnostic table.

    Returns:
        Checks of the full extended chains. Forward evenly spaced draws to
        keep the same number of conditional fits per chain in each dataset.
    """
    bad = checks.loc[
        ~checks["pass"] & (checks.quantity.str.startswith("od_") | (checks.quantity == "N"))
    ]
    slots = sorted({tuple(int(k) - 1 for k in loc.split(".")[:2]) for loc in bad["index"]})
    if not slots:
        return []
    names, times = data[:2]
    draws = params[0].shape[1]
    stride = OD_STRIDE
    # OD is the first upstream stage. Reuse the exact per-chain keys.
    key = jax.random.PRNGKey(int(np.random.default_rng(seed).integers(2**32)))
    keys = jax.random.split(key, len(names) * 3 * CHAINS)
    runner = _runner(4, warmup, draws * stride, TARGET)
    full = []
    for i, r in slots:
        label = f"{names[i]}.{r + 1}"
        start = (i * 3 + r) * CHAINS
        m = BayesLinearRegress(times[:, None] ** np.arange(1, 4), od[i, r])
        a, b = jax.tree.map(
            np.asarray,
            runner(
                keys[start : start + CHAINS],
                np.repeat(m.X_rescaled[None], CHAINS, axis=0),
                np.repeat(m.y_rescaled[None], CHAINS, axis=0),
            ),
        )
        coef = a["beta"][..., 1:] * m.y_std / m.X_std[1:]
        intercept = m.y_mean - np.sum(coef * m.X_mean[1:], axis=-1)
        net = np.sum(coef * [1, 2 * HOUR, 3 * HOUR**2], axis=-1)
        extra = diagnostics(dict(**a, N=net, intercept=intercept), "extended_OD", index)
        extra["index"] = label + "." + extra["index"]
        full.append(extra)
        for k, v in [(3, intercept), (4, coef), (5, a["sigma"] * m.y_std), (7, a["tau"])]:
            # Require literal continuity with the original chains.
            np.testing.assert_allclose(params[k][:, :, i, r], v[:, :draws], rtol=1e-10, atol=1e-10)
            params[k][:, :, i, r] = v[:, ::stride]
        ids = [f"{label}.{c + 1}" for c in range(CHAINS)]
        new = transition_stats(index, "OD", ids, b)
        stats.loc[stats.fit.isin(ids), new.columns] = new.to_numpy()
        print(
            "Extended",
            label,
            draws * stride,
            "per chain, min tail ESS",
            extra["tail"].min(),
            flush=True,
        )
    return full


def refit(data, posterior, index, seed, draws, warmup, workers, folder):
    """Generate and refit one simulated dataset or reuse a complete checkpoint.

    Args:
        data: Fixed experimental design.
        posterior: Observed posterior arrays pooled across chains.
        index: Null dataset ID.
        seed: Simulation seed shared by the run.
        draws: Retained draws per upstream chain.
        warmup: Adaptation steps per chain and conditional fit.
        workers: Number of concurrent CPU batches.
        folder: Checkpoint directory associated with this run.

    Returns:
        None. Write mean rates, sampled lines, diagnostics and simulation
        metadata. Keep every matched draw in chain-major order. Select dots
        independently of the box summaries when plotting.
    """
    path = folder / f"null_{index:04d}.npz"
    if path.exists():
        return
    sim_seed, up_seed, fit_seed = np.random.SeedSequence([seed, index]).spawn(3)
    cal, od, true_g, true_l, original_l = generate(
        data, posterior, 1, np.random.default_rng(sim_seed)
    )
    params, trans = upstream(data, cal[0], od[0], up_seed, draws, warmup, workers, index)
    print(
        "Null", index, "upstream", trans[["divergences", "depth_limit"]].sum().to_dict(), flush=True
    )
    inputs = input_checks(params, *rates(params, data[5], HOUR), index)
    extended = extend_od(data, od[0], params, trans, up_seed, warmup, index, inputs)
    if extended:
        inputs = input_checks(params, *rates(params, data[5], HOUR), index)
        print("Rechecked reduced inputs", (~inputs["pass"]).sum(), "warnings", flush=True)
    fit, conditional = finish_fit(params, data, fit_seed, warmup, workers, index)
    scores, lines, checks = assess(fit, index)
    checks = pd.concat([inputs, *extended, checks])
    checks.to_csv(path.with_suffix(".checks.csv"), index=False)
    pd.concat([trans, conditional]).to_csv(path.with_suffix(".transitions.csv"), index=False)
    chain = np.repeat(np.arange(CHAINS), draws)
    draw = np.tile(np.arange(draws), CHAINS)
    print(
        "Diagnostics",
        index,
        "failed",
        int((~checks["pass"]).sum()),
        "max Rhat",
        checks.rhat.max(),
        "min ESS",
        min(checks.bulk.min(), checks["tail"].min()),
        flush=True,
    )
    save_npz(
        path,
        **scores,
        line_chain=chain + 1,
        line_draw=draw,
        line_intercept=fit["intercept"][chain, draw],
        line_slope=fit["slope"][chain, draw],
        line_r2=lines[chain, draw],
        input_G=true_g[0],
        input_L_before=original_l[0],
        input_L_after=true_l[0],
        growth_rmse=np.sqrt(((scores["G_mean"] - true_g[0]) ** 2).mean(0)),
    )


def collect(out, observed, simulations):
    """Combine completed checkpoints without mixing incomplete runs.

    Args:
        out: Directory containing the observed fit and checkpoints.
        observed: Observed reported_fit dictionary.
        simulations: Number of completed simulation IDs starting at zero.

    Returns:
        None. Write null rates, per-dataset estimates, percentiles and diagnostics.
    """
    paths = [out / ".cache" / f"null_{i:04d}.npz" for i in range(simulations)]
    blocks = []
    for path in paths:
        with np.load(path) as archive:
            blocks.append(dict(archive))
    null = {k: np.stack([entry[k] for entry in blocks]) for k in blocks[0]}
    save_npz(out / ".cache" / "null.npz", **null)
    idx = pd.MultiIndex.from_product([range(simulations), [1, 2, 3]], names=["experiment", "rep"])
    frame = pd.DataFrame(
        {key: null[key].ravel() for key in ["intercept", "slope", "r2", "growth_rmse"]},
        index=idx,
    )
    frame["n"] = null["included"].sum(1).ravel()
    frame.to_csv(out / "experiments.csv")
    intervals = summarize(observed, null)
    intervals.to_csv(out / ".cache" / "intervals.csv", index=False)
    for suffix, output in [("checks", "convergence"), ("transitions", "transitions")]:
        files = [out / ".cache" / f"observed.{suffix}.csv"] + [
            p.with_suffix(f".{suffix}.csv") for p in paths
        ]
        pd.concat([pd.read_csv(f, dtype={"index": str, "fit": str}) for f in files]).to_csv(
            out / ".cache" / f"{output}.csv", index=False
        )
    checks = pd.read_csv(out / ".cache" / "convergence.csv")
    counts = pd.read_csv(out / ".cache" / "transitions.csv")
    for frame, key in [(checks, "group"), (counts, "stage")]:
        frame["stage"] = np.where(frame[key] == "composition", "regression", "inputs")
    groups = ["experiment", "stage"]
    summary = checks.groupby(groups).agg(
        monitored=("pass", "size"),
        passed=("pass", "sum"),
        max_rhat=("rhat", "max"),
        min_bulk_ess=("bulk", "min"),
        min_tail_ess=("tail", "min"),
    )
    summary = summary.join(counts.groupby(groups)[["draws", "divergences", "depth_limit"]].sum())
    summary["failed"] = summary.monitored - summary.passed
    summary.to_csv(out / "diagnostic_summary.csv")
    print(intervals.to_string(index=False), flush=True)


def run(
    out=DEST,
    workers=9,
    simulations=20,
    draws=5000,
    warmup=2000,
    seed=1761,
    observed_draws=5000,
    observed_warmup=2000,
):
    """Run or resume the NUTS-only shared-growth-error analysis.

    Args:
        out: Directory reserved for these settings and input files.
        workers: Maximum number of CPU batches executing at once.
        simulations: Requested null dataset count. Increase to extend a run.
        draws: Retained draws per simulated upstream chain.
        warmup: Adaptation iterations per simulated chain or conditional draw.
        seed: Base seed for simulation, fits and subsampling.
        observed_draws: Retained draws per observed upstream chain.
        observed_warmup: Adaptation iterations for each observed fit.

    Returns:
        None. Save separate chain, transition, score and plot inputs under out.
    """
    out = Path(out)
    folder = out / ".cache"
    folder.mkdir(parents=True, exist_ok=True)
    data = load_data(HOUR)
    sources = [
        ROOT / "src/BayesLinearRegress/model.py",
        Path(__file__).with_name("model.py"),
        Path(__file__),
        ROOT / "data/first_data-lnPTR-growth_rate-plot_57strains.csv",
        ROOT / "data/OD_barcode_counts_3replicates.txt",
    ]
    config = {
        "statistic": "posterior_mean_fit",
        "sampler": "NumPyro NUTS",
        "hour": HOUR,
        "numpyro": numpyro.__version__,
        "jax": jax.__version__,
        "chains": CHAINS,
        "target": TARGET,
        "null_od_extension_stride": OD_STRIDE,
        "coordinates": "conditional Gaussian standardization with log Jacobian",
        "observed_draws": observed_draws,
        "observed_warmup": observed_warmup,
        "observed_seed": OBSERVED_SEED,
        "refit_draws": draws,
        "refit_warmup": warmup,
        "simulation_seed": seed,
        "source_hash": hashlib.sha256(b"".join(p.read_bytes() for p in sources)).hexdigest(),
    }
    manifest = out / "settings.json"
    if manifest.exists():
        previous = json.loads(manifest.read_text())
        previous.pop("simulations", None)
        if previous != config:
            raise ValueError("Use a new output directory for changed inputs, sampler or settings.")
    manifest.write_text(json.dumps(dict(**config, simulations=simulations), indent=2) + "\n")
    up_seed, fit_seed = np.random.SeedSequence(OBSERVED_SEED).spawn(2)
    if not (folder / "upstream.npz").exists():
        params, stats = upstream(
            data, data[3], data[6], up_seed, observed_draws, observed_warmup, workers, -1
        )
        stats.to_csv(folder / "upstream.csv", index=False)
        print(
            "Observed upstream", stats[["divergences", "depth_limit"]].sum().to_dict(), flush=True
        )
        save_npz(folder / "upstream.npz", **dict(zip(PARAMS, params)))
    with np.load(folder / "upstream.npz") as archive:
        params = tuple(archive[k] for k in PARAMS)
    if not (folder / "observed.npz").exists():
        fit, stats = finish_fit(params, data, fit_seed, observed_warmup, workers, -1)
        stats.to_csv(folder / "composition.csv", index=False)
        save_npz(folder / "observed.npz", **fit)
    with np.load(folder / "observed.npz") as archive:
        fit = dict(archive)
    observed, _, checks = assess(fit, -1)
    if not (folder / "observed.checks.csv").exists():
        checks = pd.concat([input_checks(params, fit["G"], fit["N"], -1), checks])
        checks.to_csv(folder / "observed.checks.csv", index=False)
    stats = pd.concat(
        [pd.read_csv(folder / f"{k}.csv", dtype={"fit": str}) for k in ("upstream", "composition")]
    )
    stats.to_csv(folder / "observed.transitions.csv", index=False)
    posterior = tuple(v.reshape(-1, 1, *v.shape[2:]) for v in params[:6])
    for i in range(simulations):
        refit(data, posterior, i, seed, draws, warmup, workers, folder)
        print(f"Completed {i + 1}/{simulations} null datasets", flush=True)
    if simulations:
        collect(out, observed, simulations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, value in {
        "simulations": 20,
        "draws": 5000,
        "warmup": 2000,
        "seed": 1761,
        "workers": 9,
        "observed_draws": 5000,
        "observed_warmup": 2000,
    }.items():
        parser.add_argument("--" + name.replace("_", "-"), type=int, default=value)
    parser.add_argument("--out", type=Path, default=DEST)
    args = parser.parse_args()
    if (
        min(args.draws, args.observed_draws) < 5
        or min(args.warmup, args.observed_warmup, args.workers) < 1
        or min(args.seed, args.simulations) < 0
    ):
        parser.error(
            "Use at least five draws, positive warm-up and workers and nonnegative seed and count."
        )
    run(**vars(args))
