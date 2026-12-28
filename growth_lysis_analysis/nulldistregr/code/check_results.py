"""Independently reconstruct reported scores, boxes and diagnostic status."""

import json

import numpy as np
import pandas as pd

if __package__:
    from .run import DEST
else:
    from run import DEST


def same(a, b):
    """Check agreement up to floating-point roundoff in stored files.

    Args:
        a: Observed scalar or array.
        b: Independent reconstruction.

    Returns:
        None. Raises AssertionError on a mismatch.
    """
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)


def score(x, y, intercept, slope):
    """Evaluate the original residual score on fixed coordinates.

    Args:
        x: Posterior mean growth for retained strains.
        y: Corresponding lysis.
        intercept: Scalar or column of sampled intercepts.
        slope: Matching slope or column of slopes.

    Returns:
        One R² per supplied line.
    """
    fitted = intercept + slope * x
    return 1 - ((y - fitted) ** 2).sum(axis=-1) / ((y - y.mean()) ** 2).sum()


def check(out=DEST):
    """Verify reported summaries and plot data without assuming convergence.

    Args:
        out: Output directory from run.py and plot.py.

    Returns:
        True only if all monitored scalars pass and there are no divergences
        or depth-limit hits. Structural or numerical mismatches raise AssertionError.
    """
    cfg = json.loads((out / "settings.json").read_text())
    assert cfg["sampler"] == "NumPyro NUTS"
    with np.load(out / ".cache" / "observed.npz") as file:
        obs = dict(file)
    with np.load(out / ".cache" / "null.npz") as file:
        null = dict(file)
    count = cfg["simulations"]
    g, n, mask = obs["G"], obs["N"], obs["included"]
    assert g.shape == n.shape == (cfg["chains"], cfg["observed_draws"], 57, 3)
    assert np.array_equal(mask, g.mean((0, 1)) > 0)
    strains = pd.read_csv(out / "strains.csv")
    assert not strains.duplicated(["strain", "rep"]).any()
    assert len(strains) == 57 * 3
    for j in range(3):
        frame = strains[strains.rep == j + 1].set_index("strain").loc[obs["strain"]]
        assert np.array_equal(frame.included, mask[:, j])
        assert np.array_equal(frame.included, frame.G > 0)
        same(frame.G, g[..., j].mean((0, 1)))
    points = strains[strains.included]
    fits = pd.read_csv(out / "observed_fits.csv").set_index("rep")
    ex = pd.read_csv(out / "experiments.csv").set_index(["experiment", "rep"])
    table = pd.read_csv(out / ".cache" / "intervals.csv").set_index(["quantity", "rep"])
    dots = pd.read_csv(out / ".cache" / "sampled_lines.csv")
    boxes = pd.read_csv(out / ".cache" / "boxplots.csv").set_index(["rep", "source", "quantity"])
    assert len(boxes) == 18 and boxes.index.is_unique
    assert len(points) == mask.sum() and not points.duplicated(["rep", "strain"]).any()
    assert len(ex) == 3 * count and ex.index.is_unique
    assert not dots.duplicated(["rep", "experiment", "chain", "draw"]).any()
    assert np.array_equal(null["included"], null["G_mean"] > 0)
    assert null["G_mean"].shape == (count, 57, 3)
    null_draws = cfg["refit_draws"]
    assert null["line_slope"].shape == (count, cfg["chains"] * null_draws, 3)
    assert np.all(null["line_chain"] == np.repeat(np.arange(1, cfg["chains"] + 1), null_draws))
    assert np.all(null["line_draw"] == np.tile(np.arange(null_draws), cfg["chains"]))
    for k in ("intercept", "slope"):
        same(null["line_" + k].mean(axis=1), null[k])
    by_group = dots.groupby(["rep", "source"]).size()
    assert len(by_group) == 6 and by_group.nunique() == 1
    if count <= 60:
        blue = dots[dots.source == "null_lines"].groupby(["rep", "experiment", "chain"]).size()
        assert len(blue) == 3 * count * cfg["chains"] and blue.nunique() == 1

    assert np.isfinite(null["r2"]).all() and (null["r2"] <= 1).all()
    for j in range(3):
        rep = j + 1
        kept = mask[:, j]
        p = points[points.rep == rep].set_index("strain").loc[obs["strain"][kept]]
        f = fits.loc[rep]
        assert len(p) == kept.sum() == f.n
        assert f.screened == len(kept) == f.n + f.excluded
        for key, vals in [("G", g), ("N", n), ("L", g - n)]:
            vals = vals[..., j][..., kept].reshape(-1, len(p))
            same(p[key], vals.mean(0))
            same(p[[key + "_lo", key + "_hi"]], np.percentile(vals, [2.5, 97.5], axis=0).T)
        a = obs["intercept"][..., j].reshape(-1, 1)
        b = obs["slope"][..., j].reshape(-1, 1)
        same([f.slope, f.intercept], [b.mean(), a.mean()])
        same([f.slope_lo, f.slope_median, f.slope_hi], np.percentile(b, [2.5, 50, 97.5]))
        same(
            [f.intercept_lo, f.intercept_median, f.intercept_hi], np.percentile(a, [2.5, 50, 97.5])
        )
        x, y = p.G.to_numpy(), p.L.to_numpy()
        same(f.r2, score(x, y, a.mean(), b.mean()))
        line_scores = score(x, y, a, b)
        same(
            [f.line_score_lo, f.line_score_median, f.line_score_hi],
            np.percentile(line_scores, [2.5, 50, 97.5]),
        )
        for i in range(count):
            v = ex.loc[(i, rep), :]
            use = null["included"][i, :, j]
            x, y = null["G_mean"][i, use, j], null["L_mean"][i, use, j]
            assert v.n == use.sum()
            same(v.r2, score(x, y, v.intercept, v.slope))
            same(
                null["line_r2"][i, :, j],
                score(
                    x, y, null["line_intercept"][i, :, j, None], null["line_slope"][i, :, j, None]
                ),
            )
        for source, values in [
            ("observed_lines", {"r2": line_scores, "slope": b.ravel(), "intercept": a.ravel()}),
            (
                "null_lines",
                {
                    "r2": null["line_r2"][..., j].ravel(),
                    "slope": null["line_slope"][..., j].ravel(),
                    "intercept": null["line_intercept"][..., j].ravel(),
                },
            ),
        ]:
            sample = dots[(dots.rep == rep) & (dots.source == source)]
            if source == "observed_lines":
                ids = (sample.chain.to_numpy() - 1) * cfg["observed_draws"] + sample.draw.to_numpy()
                same(sample.intercept, a.ravel()[ids])
            else:
                ids = (
                    sample.experiment.to_numpy() * cfg["chains"] + sample.chain.to_numpy() - 1
                ) * null_draws + sample.draw.to_numpy()
                assert (ids >= 0).all()
                same(sample.intercept, null["line_intercept"][..., j].ravel()[ids])
            for key in ("r2", "slope", "intercept"):
                box = boxes.loc[(rep, source, key), :]
                assert box.total == len(values[key]) and box.displayed == len(sample)
                same(sample[key], values[key][ids])
                same(
                    box[["whislo", "q1", "med", "q3", "whishi"]].to_numpy(),
                    np.percentile(values[key], [2.5, 25, 50, 75, 97.5]),
                )
        for key in ["r2", "slope", "intercept"]:
            vals = ex.xs(rep, level="rep")[key].sort_index().to_numpy()
            same(vals, null[key][:, j])
            row = table.loc[(key, rep), :]
            same(row.observed, f[key])
            same(
                [row.null_min, row.null_lo, row.null_median, row.null_hi, row.null_max],
                np.percentile(vals, [0, 2.5, 50, 97.5, 100]),
            )
            assert row.at_least_observed == (vals >= f[key]).sum()
            assert row.simulations == count
    checks = pd.read_csv(out / ".cache" / "convergence.csv")
    stats = pd.read_csv(out / ".cache" / "transitions.csv")
    for k in range(-1, count):
        per_run = checks[checks.experiment == k]
        assert (per_run.group == "inputs").sum() == 1767
        assert (per_run.group == "composition").sum() == 12
        transitions = stats[stats.experiment == k]
        assert transitions.stage.value_counts().to_dict() == {
            "OD": 684,
            "calibration": 228,
            "composition": 12,
        }
        extended = (
            per_run.loc[per_run.group == "extended_OD", "index"]
            .str.rsplit(".", n=1)
            .str[0]
            .unique()
        )
        ids = transitions.fit.astype(str).str.rsplit(".", n=1).str[0]
        long = (transitions.stage == "OD") & ids.isin(extended)
        assert long.sum() == cfg["chains"] * len(extended)
        nominal = cfg["observed_draws" if k == -1 else "refit_draws"]
        assert (
            transitions.draws == nominal * np.where(long, cfg["null_od_extension_stride"], 1)
        ).all()
    assert np.isfinite(checks[["rhat", "bulk", "tail"]].values).all()
    assert set(stats.experiment) == set(range(-1, count))
    assert np.array_equal(
        checks["pass"], checks.rhat.lt(1.01) & checks.bulk.ge(400) & checks["tail"].ge(400)
    )
    print(
        f"Verified {len(points)} strain points, {3 * count} null fits and {len(dots)} plotted lines."
    )
    print(
        f"Failed diagnostics: {(~checks['pass']).sum()}, divergences: {stats.divergences.sum()}, depth limits: {stats.depth_limit.sum()}"
    )
    return bool(
        checks["pass"].all() and not stats.divergences.sum() and not stats.depth_limit.sum()
    )


if __name__ == "__main__":
    if not check():
        raise SystemExit("Numerical verification passed. NUTS convergence is unresolved.")
