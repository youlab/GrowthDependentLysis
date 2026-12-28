"""Plot the shuffle and the fitted regressions as an editable SVG and a PDF."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import chi2

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results"
FIGURES = ROOT / "figures"
NULL, FIT = "#0066AE", "#C7430D"
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 1.1,
        "xtick.major.width": 1.1,
        "ytick.major.width": 1.1,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "svg.hashsalt": "reviewer4",
        "legend.frameon": False,
        "legend.fontsize": 9.5,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    }
)


def observed(obs):
    """Summarize the observed rates and evaluate each regression draw.

    Args:
        obs: Observed NUTS archive with four chains of rates and coefficients.

    Returns:
        Arrays of matched R², slope and intercept indexed by chain, draw and
        replicate. Rates remain fixed at strain means when scoring each line.
    """
    g, n = obs["G"], obs["N"]
    frames, scores, fixed_scores = [], [], []
    if not np.array_equal(obs["included"], g.mean((0, 1)) > 0):
        raise ValueError("Inclusion must use the posterior mean within each replicate.")
    for j in range(g.shape[-1]):
        use = obs["included"][:, j]
        frame = pd.DataFrame({"strain": obs["strain"], "rep": j + 1, "included": use})
        for key, values in [("G", g), ("N", n), ("L", g - n)]:
            subset = values[..., j]
            frame[key] = subset.mean((0, 1))
            frame[key + "_lo"], frame[key + "_hi"] = np.quantile(
                subset, [0.025, 0.975], axis=(0, 1)
            )
        frames.append(frame)
        frame = frame[use]
        a = obs["intercept"][..., j].reshape(-1, 1)
        b = obs["slope"][..., j].reshape(-1, 1)
        r2 = (
            1
            - ((frame.L - a.mean() - b.mean() * frame.G) ** 2).sum()
            / ((frame.L - frame.L.mean()) ** 2).sum()
        )
        # Assess line uncertainty on the same fixed points as the reported R².
        # This is a sensitivity range, not a distribution of repeated experiments.
        gx, ly = frame.G.to_numpy(), frame.L.to_numpy()
        line_scores = 1 - ((ly - a - b * gx) ** 2).sum(1) / ((ly - ly.mean()) ** 2).sum()
        fixed_scores.append(line_scores.reshape(obs["slope"].shape[:2]))
        scores.append(
            {
                "rep": j + 1,
                "screened": len(use),
                "excluded": (~use).sum(),
                "n": use.sum(),
                "intercept_lo": np.quantile(a, 0.025),
                "intercept_hi": np.quantile(a, 0.975),
                "intercept_median": np.median(a),
                "slope_median": np.median(b),
                "line_score_median": np.median(line_scores),
                "intercept": a.mean(),
                "slope": b.mean(),
                "slope_lo": np.quantile(b, 0.025),
                "slope_hi": np.quantile(b, 0.975),
                "r2": r2,
                "line_score_lo": np.quantile(line_scores, 0.025),
                "line_score_hi": np.quantile(line_scores, 0.975),
            }
        )
    pd.concat(frames).to_csv(DATA / "strains.csv", index=False)
    pd.DataFrame(scores).to_csv(DATA / "observed_fits.csv", index=False)
    return {
        "r2": np.stack(fixed_scores, axis=-1),
        "slope": obs["slope"],
        "intercept": obs["intercept"],
    }


def distributions(lines, null, axes):
    """Compare matched posterior-line scores, conditional on fixed mean rates.

    Args:
        axes: Panels for the line score, slope and intercept.
        lines: Observed line scores and paired coefficients (chain, draw, replicate).
        null: Null archive, with equal numbers of sampled lines per dataset.

    Returns:
        None. Save the full box statistics, IDs of displayed points and figures.
    """
    rng = np.random.default_rng(21)
    chains, draws, reps = lines["slope"].shape
    count, per_dataset = null["line_draw"].shape
    # The boxes use every draw. Balance the displayed subset across chains
    # and datasets, keeping the same draw IDs across all three panels.
    if per_dataset % chains:
        raise ValueError("Null draws must include equally sized chains")
    per_chain = per_dataset // chains
    if not np.all(null["line_chain"] == np.repeat(np.arange(1, chains + 1), per_chain)):
        raise ValueError("Expected complete chains in chain-major order")
    # At most 240 points per color. For larger runs, sample a balanced subset
    # of datasets for display only. All datasets contribute to the quantiles.
    budget = min(60, draws)
    chosen = rng.choice(count, min(count, budget), replace=False)
    per_group = min(per_chain, budget // len(chosen))
    ids = np.concatenate(
        [
            (i * chains + c) * per_chain + rng.choice(per_chain, per_group, replace=False)
            for i in chosen
            for c in range(chains)
        ]
    )
    dots_per_chain = per_group * len(chosen)
    limit = chains * dots_per_chain
    chain = np.repeat(np.arange(chains), dots_per_chain)
    draw = np.concatenate([rng.choice(draws, dots_per_chain, replace=False) for _ in range(chains)])
    pts, boxes = [], []
    for j in range(reps):
        rep = j + 1
        for simulated, shift, source, color, marker in [
            (True, -0.19, "null_lines", NULL, "o"),
            (False, 0.19, "observed_lines", FIT, "s"),
        ]:
            center = rep + shift
            if simulated:
                sample = pd.DataFrame(
                    {
                        "experiment": ids // per_dataset,
                        "chain": null["line_chain"].ravel()[ids],
                        "draw": null["line_draw"].ravel()[ids],
                    }
                )
            else:
                sample = pd.DataFrame({"experiment": -1, "chain": chain + 1, "draw": draw})
            sample["rep"] = rep
            sample["source"] = source
            for key in ("intercept", "slope", "r2"):
                sample[key] = (
                    null["line_" + key][..., j].ravel()[ids]
                    if simulated
                    else lines[key][chain, draw, j]
                )
            pts.append(sample)
            jitter = rng.uniform(-0.155, 0.155, len(sample))
            for ax, key in zip(axes, ("r2", "slope", "intercept")):
                values = (null["line_" + key] if simulated else lines[key])[..., j].ravel()
                q = dict(
                    zip(
                        ("whislo", "q1", "med", "q3", "whishi"),
                        np.percentile(values, [2.5, 25, 50, 75, 97.5]),
                    )
                )
                boxes.append(
                    dict(
                        rep=rep,
                        source=source,
                        quantity=key,
                        total=len(values),
                        displayed=len(sample),
                        **q,
                    )
                )
                ax.scatter(
                    center + jitter,
                    sample[key],
                    s=8 if limit < 200 else 4.6,
                    c=color,
                    marker=marker,
                    alpha=0.5 if limit < 200 else 0.23,
                    linewidth=0,
                    zorder=1,
                )
                ax.bxp(
                    [q],
                    positions=[center],
                    widths=0.19,
                    manage_ticks=False,
                    showfliers=False,
                    patch_artist=True,
                    boxprops={"facecolor": "white", "edgecolor": color, "lw": 1.2},
                    medianprops={"color": color, "lw": 1.5},
                    whiskerprops={"color": color, "lw": 1.1},
                    capprops={"color": color, "lw": 1.1},
                    capwidths=0.105,
                    zorder=3,
                )
    for ax, label in zip(axes, ["R²", "Slope of L on G", "Intercept (h$^{-1}$)"]):
        ax.set_ylabel(label, fontsize=11.5)
        ax.axhline(0, lw=0.8, ls=(0, (3, 3)), color="#ABB4B9", zorder=0)
        ax.set(
            xlim=(0.52, 3.48),
            xticks=[1, 2, 3],
            xticklabels=["1", "2", "3"],
            xlabel="Replicate",
        )
        ax.tick_params(axis="x", pad=6)
        ax.margins(y=0.08)
    axes[0].set_ylim(top=1.03)
    pd.concat(pts, ignore_index=True).to_csv(DATA / ".cache" / "sampled_lines.csv", index=False)
    pd.DataFrame(boxes).to_csv(DATA / ".cache" / "boxplots.csv", index=False)


def joint_rates(axes, null):
    """Plot the exact simulation inputs before and after shuffling lysis.

    Args:
        axes: Two rows of axes, one column per replicate.
        null: Simulation archive with growth and both lysis arrays.

    Returns:
        None. Draw points and fitted Gaussian probability ellipses on the supplied axes.
    """
    x, before, after = null["input_G"], null["input_L_before"], null["input_L_after"]
    np.testing.assert_array_equal(np.sort(before, axis=1), np.sort(after, axis=1))
    rmse = np.sqrt(np.mean((null["G_mean"] - x) ** 2, axis=1))
    np.testing.assert_allclose(rmse, null["growth_rmse"], atol=1e-12, rtol=0)
    for j in range(x.shape[-1]):
        axes[0, j].set_title(f"Replicate {j + 1}", fontsize=12, pad=10)
        # The second and third replicates span similar, narrower rate ranges.
        group = slice(0, 1) if j == 0 else slice(1, None)
        for row, (values, color, mark) in enumerate([(before, FIT, "s"), (after, NULL, "o")]):
            ax = axes[row, j]
            gx, ly = x[:, :, j], values[:, :, j]
            ax.scatter(gx.ravel(), ly.ravel(), s=6, marker=mark, color=color, alpha=0.18, lw=0)
            # Fit a bivariate Gaussian by maximum likelihood to all pairs in this plot.
            pairs = np.stack([gx.ravel(), ly.ravel()])
            center = pairs.mean(axis=1)
            variances, directions = np.linalg.eigh(np.cov(pairs, ddof=0))
            angle = np.degrees(np.arctan2(directions[1, 0], directions[0, 0]))
            # Squared Mahalanobis distance follows a chi-square law with two degrees of freedom.
            for mass, lw in [(0.5, 1.65), (0.9, 1)]:
                diameters = 2 * np.sqrt(variances * chi2.ppf(mass, df=2))
                ax.add_patch(
                    Ellipse(center, *diameters, angle=angle, fill=False, ec=color, lw=lw, zorder=2)
                )
            for rates, limits in [(x, ax.set_xlim), (before, ax.set_ylim)]:
                block = rates[..., group]
                span = np.ptp(block)
                limits(block.min() - 0.06 * span, block.max() + 0.09 * span)
            if row:
                ax.set_xlabel("Growth, G (h$^{-1}$)")
            else:
                ax.tick_params(labelbottom=False)
            if j == 0:
                ax.set_ylabel("Lysis, L (h$^{-1}$)")


def make_figures(word_image=None):
    """Build the combined figure and tables after checking all chains.

    Args:
        word_image: Optional PNG path for the Word version with black labels.

    Returns:
        None. Save the two vector formats and source values used by the analysis.
    """
    checks = pd.read_csv(DATA / "diagnostic_summary.csv")
    if checks[["failed", "divergences", "depth_limit"]].to_numpy().any():
        raise ValueError("Resolve sampling warnings before generating the figure.")
    fig = plt.figure(figsize=(10, 8.7))
    upper = fig.add_gridspec(
        2, 3, left=0.114, right=0.98, top=0.936, bottom=0.487, hspace=0.15, wspace=0.33
    )
    lower = fig.add_gridspec(1, 3, left=0.114, right=0.98, top=0.345, bottom=0.117, wspace=0.38)
    with np.load(DATA / ".cache" / "observed.npz") as f:
        obs = dict(f)
    with np.load(DATA / ".cache" / "null.npz") as f:
        null = dict(f)
    joint_rates(upper.subplots(), null)
    distributions(observed(obs), null, lower.subplots())
    for letter, pos in [("A", 0.963), ("B", 0.365)]:
        fig.text(0.019, pos, letter, weight="bold", fontsize=17, ha="center", va="center")
    for text, pos, color in [("Before shuffling", 0.832, FIT), ("After shuffling", 0.592, NULL)]:
        fig.text(
            0.019, pos, text, rotation=90, va="center", ha="center",
            weight="bold", fontsize=11.5, color=color,
        )
    handles = [
        Line2D([], [], marker="o", ls="", color=NULL, label="Posterior draws from null datasets"),
        Line2D([], [], marker="s", ls="", color=FIT, label="Posterior draws from observed data"),
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.0),
        ncol=len(handles),
        columnspacing=2.2,
        handletextpad=0.4,
        fontsize=11,
    )
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / "Growth_lysis.svg", metadata={"Date": None})
    fig.savefig(FIGURES / "Growth_lysis.pdf", metadata={"CreationDate": None})
    if word_image is not None:
        for label in fig.texts:
            label.set_color("black")
        fig.savefig(word_image, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    make_figures()
