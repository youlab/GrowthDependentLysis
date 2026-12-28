"""Build matching PDF and Word documents from the same TeX and result tables."""

import json
import os
import re
import shutil
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA, ANALYSIS = ROOT / "results", ROOT / "analysis"
TEX = ANALYSIS / "latex"


def association(g, lysis):
    """Calculate the association across strains for one or more rate pairs.

    Args:
        g: Growth rates with included strains on the last axis.
        lysis: Matched lysis rates with the same shape as g.

    Returns:
        Sample covariance, growth variance and lysis variance along the last
        axis, each with divisor n - 1.
    """
    n = g.shape[-1]
    if g.shape != lysis.shape or n < 2:
        raise ValueError("Expected matched rates for at least two strains")
    x = g - g.mean(axis=-1, keepdims=True)
    y = lysis - lysis.mean(axis=-1, keepdims=True)
    cov = (x * y).sum(axis=-1) / (n - 1)
    vx = (x * x).sum(axis=-1) / (n - 1)
    vy = (y * y).sum(axis=-1) / (n - 1)
    return np.stack([cov, vx, vy], axis=-1)


def association_summary():
    """Compare strain means for strains with positive posterior mean growth in each fit.

    Returns:
        One row per replicate and statistic. The observed credible intervals
        use matched rate draws. Each null dataset contributes one statistic
        computed on its own posterior mean rates.
    """
    frames = []
    cache = DATA / ".cache"
    with np.load(cache / "observed.npz") as obs, np.load(cache / "null.npz") as null:
        g, n, keep = obs["G"], obs["N"], obs["included"]
        x, y, masks = null["G_mean"], null["L_mean"], null["included"]
        for j, mask in enumerate(keep.T):
            growth = g[..., j][..., mask].reshape(-1, mask.sum())
            lysis = growth - n[..., j][..., mask].reshape(growth.shape)
            draws = association(growth, lysis)
            means = association(growth.mean(0), lysis.mean(0))
            simulated = np.array(
                [association(x[i, m, j], y[i, m, j]) for i, m in enumerate(masks[:, :, j])]
            )
            lo, med, hi = np.percentile(draws, [2.5, 50, 97.5], axis=0)
            frames.append(
                pd.DataFrame(
                    {
                        "rep": j + 1,
                        "observed_n": mask.sum(),
                        "quantity": ["cov_G_L", "var_G", "var_L"],
                        "unit": "h^-2",
                        "observed_at_strain_means": means,
                        "null_datasets": len(simulated),
                        "null_median_at_strain_means": np.median(simulated, axis=0),
                        "null_min_at_strain_means": simulated.min(axis=0),
                        "null_max_at_strain_means": simulated.max(axis=0),
                        "observed_draw_median": med,
                        "observed_draw_p025": lo,
                        "observed_draw_p975": hi,
                    }
                )
            )
    return pd.concat(frames, ignore_index=True)


def update_text():
    """Insert simulation counts and distribution comparisons into the TeX source.

    Returns:
        None. The PDF and Word version use the same updated text.
    """
    cfg = json.loads((DATA / "settings.json").read_text())
    runs = cfg["simulations"]
    boxes = pd.read_csv(DATA / ".cache/boxplots.csv").set_index(["source", "quantity", "rep"])
    null, obs = boxes.loc["null_lines"], boxes.loc["observed_lines"]
    summary = association_summary()
    if not summary.null_datasets.eq(runs).all():
        raise ValueError("The null archive does not match the requested number of datasets")
    summary.to_csv(DATA / "associations.csv", index=False)
    cov = summary[summary.quantity == "cov_G_L"]
    simulation = (
        rf"For each of {runs} null datasets, we independently sampled \(G\) and \(L\) at 6 h from their "
        r"marginal posterior distributions. To simulate independence between \(G\) and \(L\), we shuffled "
        r"lysis rates across the 57 strains within each replicate (Figure 1A). "
        r"We added Gaussian noise to the simulated measurements used to estimate \(G\) and \(L\), "
        r"with error variances inferred from the observed data as described in Supplementary Note 4. "
        r"We then inferred the regression parameters for each null dataset using the same Bayesian MCMC procedure."
    )
    slopes = null.loc["slope", "med"]
    scores = null.loc["r2", "med"]
    result = ""
    if (cov.observed_at_strain_means > cov.null_median_at_strain_means).all() and (
        cov.observed_at_strain_means > 0
    ).all():
        decrease = 100 * (1 - cov.null_median_at_strain_means / cov.observed_at_strain_means)
        result = (
            r"Across replicates, the median covariance between posterior mean \(G\) and \(L\) was "
            rf"{decrease.min():.0f}--{decrease.max():.0f}\% lower under the null than in the observed data, "
            r"consistent with the weaker linear association expected when the underlying rates are independent. "
        )
    result += (
        rf"The null medians were {slopes.min():z.3f}--{slopes.max():z.3f} for slope "
        rf"and {scores.min():z.4f}--{scores.max():z.4f} for \(R^2\)"
    )
    above = obs.med > null.whishi
    if above.loc[["r2", "slope"]].all():
        result += (
            r", and in all three replicates the observed posterior medians for both measures exceeded "
            r"the 97.5th percentiles of their null distributions (Figure 1B). Under these assumptions, "
            r"shared errors alone are unlikely to explain the observed relationship between growth and lysis."
        )
    else:
        result += " (Figure 1B)."
    path = TEX / "Analysis.tex"
    source = path.read_text()
    before, rest = source.split("% begin simulation\n")
    _, after = rest.split("% end simulation")
    paragraph = f"% begin simulation\n{simulation} {result}\n% end simulation"
    path.write_text(before + paragraph + after)


def word_styles(data):
    """Match the typography of Supplementary Note 4.

    Args:
        data: Pandoc's Word style definitions as XML bytes.

    Returns:
        Word styles with black 11-point Arial text and double-spaced paragraphs.
    """
    ns = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    ET.register_namespace("w", ns)
    w = "{" + ns + "}"
    styles = ET.fromstring(data)
    for color in styles.iter(w + "color"):
        color.clear()
        color.set(w + "val", "000000")
    for fonts in styles.iter(w + "rFonts"):
        fonts.clear()
        fonts.attrib.update({w + key: "Arial" for key in ("ascii", "hAnsi", "cs", "eastAsia")})
    # Use explicit styles so changing the Word theme cannot recolor the heading.
    for name in ("Normal", "Heading1", "Heading1Char", "BodyText", "FirstParagraph"):
        style = styles.find(f"{w}style[@{w}styleId='{name}']")
        for tag in ("pPr", "rPr"):
            old = style.find(w + tag)
            if old is not None:
                style.remove(old)
        if name == "Normal":
            para = ET.SubElement(style, w + "pPr")
            ET.SubElement(para, w + "spacing", {
                w + "before": "0", w + "after": "0", w + "line": "480", w + "lineRule": "auto"
            })
            ET.SubElement(para, w + "jc", {w + "val": "both"})
        if name == "Heading1":
            para = ET.SubElement(style, w + "pPr")
            ET.SubElement(para, w + "keepNext")
            ET.SubElement(para, w + "outlineLvl", {w + "val": "0"})
        if name.startswith("Heading"):
            ET.SubElement(ET.SubElement(style, w + "rPr"), w + "b")
    defaults = styles.find(f"{w}docDefaults/{w}rPrDefault/{w}rPr")
    defaults.insert(1, ET.Element(w + "color", {w + "val": "000000"}))
    for tag in ("sz", "szCs"):
        defaults.find(w + tag).set(w + "val", "22")
    return ET.tostring(styles, encoding="utf-8", xml_declaration=True)


def word(tmp):
    """Convert the analysis to a Word document with editable equations.

    Args:
        tmp: Temporary working directory containing the Word figure PNG.

    Returns:
        None. Save Analysis.docx after verifying the section and math structure.
    """
    source = (
        (TEX / "Analysis.tex").read_text().split(r"\begin{document}")[1].split(r"\end{document}")[0]
    )
    source = source.replace(
        r"\includegraphics[width=\linewidth]{../../figures/Growth_lysis.pdf}",
        r"\includegraphics[width=6.1in]{Growth_lysis.png}",
    )
    source = source.replace(r"\newpage", "\n")
    (tmp / "body.tex").write_text(source)
    run(
        ["pandoc", "-f", "latex", "-t", "docx", "body.tex", "-o", "raw.docx", "--fail-if-warnings"],
        cwd=tmp,
        check=True,
    )
    with ZipFile(tmp / "raw.docx") as old, ZipFile(tmp / "Analysis.docx", "w", ZIP_DEFLATED) as new:
        for file in old.namelist():
            data = old.read(file)
            if file == "word/document.xml":
                xml = data.decode()
                section = (
                    '<w:pgSz w:w="12240" w:h="15840"/>'
                    '<w:pgMar w:top="1440" w:bottom="1440" w:left="1440" w:right="1440" '
                    'w:header="720" w:footer="720" w:gutter="0"/>'
                )
                xml = re.sub(r"<w:pg(?:Sz|Mar)\b[^>]*/>", "", xml)
                xml = xml.replace("</w:sectPr>", section + "</w:sectPr>")
                # Match the supplement’s half-inch indent only at paragraph starts.
                paragraphs = xml.split("<w:p>")
                for i in range(1, len(paragraphs)):
                    if "<w:drawing>" in paragraphs[i]:
                        paragraphs[i] = paragraphs[i].replace(
                            "</w:pPr>",
                            '<w:pageBreakBefore/><w:spacing w:line="240" w:lineRule="auto"/>'
                            '<w:jc w:val="center"/></w:pPr>',
                            1,
                        )
                    elif (
                        'w:val="FirstParagraph"' in paragraphs[i]
                        and "<m:oMathPara>" not in paragraphs[i - 1]
                    ):
                        paragraphs[i] = paragraphs[i].replace(
                            "</w:pPr>", '<w:ind w:firstLine="720"/></w:pPr>', 1
                        )
                xml = "<w:p>".join(paragraphs)
                if xml.count("<m:oMath>") < 16 or xml.count("<w:drawing>") != 1:
                    raise ValueError("Check math or figure conversion")
                ET.fromstring(xml)
                data = xml.encode()
            if file == "word/styles.xml":
                data = word_styles(data)
            elif file == "word/settings.xml":
                data = data.replace(
                    b"<w:themeFontLang",
                    b'<m:mathPr><m:mathFont m:val="Cambria Math"/></m:mathPr><w:themeFontLang',
                )
            new.writestr(file, data)
    shutil.copyfile(tmp / "Analysis.docx", ANALYSIS / "Analysis.docx")


if __name__ == "__main__":
    from check_results import check
    from plot import make_figures

    # Keep the build and the converters' scratch files beside the analysis documents.
    with TemporaryDirectory(dir=ANALYSIS, prefix=".build-") as directory:
        os.environ["TMPDIR"] = directory
        tmp = Path(directory)
        make_figures(tmp / "Growth_lysis.png")
        if not check():
            raise SystemExit("Convergence checks failed. Analysis not published.")
        update_text()
        run(
            [
                "pdflatex",
                "-halt-on-error",
                "-interaction=nonstopmode",
                "-output-directory=" + directory,
                "Analysis.tex",
            ],
            cwd=TEX,
            check=True,
            stdout=-1,
        )
        for line in (tmp / "Analysis.log").read_text(errors="replace").splitlines():
            if "Overfull" in line or "Output written" in line:
                print(line)
        word(tmp)
        shutil.copyfile(tmp / "Analysis.pdf", ANALYSIS / "Analysis.pdf")
