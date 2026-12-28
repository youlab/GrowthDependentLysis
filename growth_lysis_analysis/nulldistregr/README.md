# Growth and lysis at six hours

[Analysis (PDF)](analysis/Analysis.pdf) · [Word](analysis/Analysis.docx) · [LaTeX](analysis/latex/Analysis.tex) · [Figure (SVG)](figures/Growth_lysis.svg) · [Figure (PDF)](figures/Growth_lysis.pdf)

We asked whether reusing the growth estimate in both axes could explain the observed relationship. Lysis equals growth minus net rate, so overestimating growth moves a point both right and up. The analysis derives the resulting slope and R².

## Which strains entered each fit?

Each replicate started with the same 57 strains. We fitted one line across strains per replicate. **We included a strain if its posterior mean growth was positive in that replicate.** We kept all draws for each included strain and applied no cutoff to lysis.

| Replicate | Starting strains | Mean growth ≤ 0 | Strains fitted |
|---|---:|---:|---:|
| 1 | 57 | 28 | 29 |
| 2 | 57 | 1 | 56 |
| 3 | 57 | 2 | 55 |

[Strain eligibility and rates](results/strains.csv) lists all 171 decisions. [Observed fits](results/observed_fits.csv) gives the three regressions.

## Growth and lysis across strains

The [association table](results/associations.csv) gives the growth–lysis covariance and the variance of each rate. Within each replicate, we used one pair of posterior mean rates per included strain, dividing by \(n-1\) for sample variances and covariance. The null columns summarize one value per simulated dataset. These covariances describe variation across strains. They do not directly measure the variance of the growth error.

The final three columns give a separate uncertainty summary. We calculated each statistic across strains at each of the 20,000 matched observed posterior draws, then took the median and the 2.5th and 97.5th percentiles. Computing a statistic on posterior mean rates can give a different result from taking the median of its values across draws.

## How to read the figure

**Figure 1A** shows the sampled rates before we added measurement noise. Each plot contains 1,140 pairs from all 57 strains in 20 simulations. Each column uses the same axes before and after shuffling. We fitted a bivariate Gaussian to the pairs in each plot by maximum likelihood. The inner and outer ellipses enclose 50% and 90% of the fitted distribution. Their squared Mahalanobis radii are the corresponding quantiles of a chi-square distribution with two degrees of freedom. The simulation checkpoints store the growth and lysis values used for these plots.

To simulate independence between growth and lysis, we shuffle the sampled lysis rates across the 57 strains within each replicate. Each pair implies a net rate of growth minus lysis. We set the derivative of the strain’s log OD curve at six hours to that rate, keeping the measured PTR values and sampling times fixed. We then simulate calibration growth and log OD measurements with independent Gaussian errors using the residual scales from the observed fits. Estimating growth and lysis from these measurements with NUTS allows the same growth error to enter both axes. We include only strains with positive posterior mean growth in each regression.

**Figure 1B** shows R² on the left, slope in the middle, and intercept on the right. Each sampled line is scored on its own dataset’s strain means. Boxes show the middle 50% of draws, with a median bar and whiskers at the 2.5th and 97.5th percentiles.

| Per replicate | Datasets | Draws per dataset | Draws used for intervals | Dots shown per box |
|---|---:|---:|---:|---:|
| Observed (orange) | 1 | 20,000 | 20,000 | 240 |
| Null (blue) | 20 | 20,000 | 400,000 | 240 |

The blue intervals combine variation within and between datasets. For comparison with the original analysis, we also score the posterior mean line once per dataset. The [null fits](results/experiments.csv) give 20 such comparisons per replicate. This limits how precisely we can estimate rare outcomes. Experimental PTR is held fixed, so the check cannot rule out errors in those measurements.

## Reproduction

Use Python 3.12, the two [local inputs](../data/README.md) and the [dependencies](code/requirements.in) in an isolated environment. Building the analysis documents requires pdflatex and Pandoc. From the repository root run

~~~sh
python nulldistregr/code/test_analysis.py
python nulldistregr/code/run.py --simulations 20
python nulldistregr/code/analysis.py
~~~

The fit command resumes matching checkpoints in `results/.cache/`. Increasing the simulation count adds new datasets. The analysis command rebuilds the figure, verifies the plotted values, and writes the PDF and Word documents from the LaTeX source. Build files stay in a temporary subfolder of the analysis directory and are removed when the command finishes. It stops on failed sampling checks. [Run settings](results/settings.json) record the sampler settings and a fingerprint of the inputs and code. Experiment −1 denotes the observed data. Simulations start at 0.

<!-- Original fit source_hash 9bba92fcd8abf2bf52bb12b5e300f688f2051b6a5c0972318723508646b7592f. The checkpoint update stored the verified generating rates for Figure 1A. All 20 simulated inputs and all posterior draws were unchanged. -->

## Sampling checks

Longer runs in the original coordinates still produced divergences. The [sampler](code/model.py) uses the original [NumPyro likelihood and priors](../src/BayesLinearRegress/model.py) with an invertible change of coordinates and a Jacobian correction. For the eight simulated optical density curves flagged by the initial checks, we extended the four chains to 100,000 draws each and verified the original first 5,000 draws. We checked both the full chains and the 5,000 evenly spaced draws per chain passed to the regression.

Each fit used four chains with 2,000 warm-up steps and 5,000 retained draws per chain for the upstream models. We required rank-normalized split R̂ below 1.01, bulk and tail effective sample sizes of at least 400, and no divergences or tree-depth hits.

The [diagnostic summary](results/diagnostic_summary.csv) covers every dataset. Each conditional regression contributes one draw after warm-up. The checks assess the resulting sequences across draws. A single retained draw cannot establish convergence for an individual conditional regression.
