# multistrata <img src="man/figures/logo.png" align="right" height="139" alt="multistrata logo" />

<!-- badges: start -->
[![Status: submitted to CRAN](https://img.shields.io/badge/CRAN-submitted-orange.svg)](https://github.com/karunaredz/multistrata)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

**Strata boundaries and sample allocation for several variables, solved together.**

Stratified survey design asks two questions at once: where should the strata boundaries
fall, and how should the sample be spread across them? multistrata answers both in one
optimisation. It works with any number of stratification variables and study variables,
and it respects limits on sample size, cost and precision.

Solving the two questions together can only help. The joint search includes every design
a boundaries-first method could reach, plus designs it cannot. On the `pacific_agri`
example below, the usual sequential approach gives about 80% more variance than the joint
design for the same sample size.

## Installation

multistrata has been submitted to CRAN. Until it is published there, install it from
GitHub:

```r
# install.packages("remotes")
remotes::install_github("karunaredz/multistrata")
```

## Example

```r
library(multistrata)
data(pacific_agri)

set.seed(1)
res <- stratify_multi(
  data       = pacific_agri[, c("land_area", "labour_units")],
  study_vars = pacific_agri[, c("crop_yield", "livestock_value", "expenditure")],
  H_vec      = c(4, 3),            # 4 x 3 = 12 strata
  n_total    = 600,
  omega      = c(0.4, 0.4, 0.2),   # priority weights on the three study variables
  n_starts   = 25)
res
```

The result gives the boundaries on both stratification variables and the sample size for
each of the 12 strata. Large holdings, which vary most, are sampled most heavily.

<p align="center"><img src="man/figures/README-strata.png" width="80%" alt="Scatter plot of land area against labour units, split into 12 strata with their sample sizes" /></p>

`benchmark_designs()` compares the joint design with common alternatives on the same
population:

```r
benchmark_designs(
  pacific_agri[, c("land_area", "labour_units")],
  pacific_agri[, c("crop_yield", "livestock_value", "expenditure")],
  H_vec = c(4, 3), n_total = 600, omega = c(0.4, 0.4, 0.2),
  result_joint = res)
```

| Design | Variance relative to the joint design |
|---|---|
| Joint (multistrata) | 1.00 |
| Equal allocation | 1.37 |
| Proportional allocation | 1.57 |
| Sequential (quantile boundaries, then Neyman allocation) | 1.82 |

The search uses several random starts, so set a seed for a reproducible design. The last
digits can differ slightly between machines.

## What it does

**Design**

| Function | Purpose |
|---|---|
| `stratify_multi()` | Joint boundaries and allocation from data |
| `stratify_multi_density()` | A design from the marginal distributions alone, with no data |
| `neyman_alloc()` | Exact generalised Neyman allocation |
| `fit_distributions()` | Best-fitting family for each stratification variable, by AIC |

**Design questions**

| Function | Question it answers |
|---|---|
| `find_n()`, `find_n_density()` | What is the smallest sample that meets my CV targets? |
| `choose_H()`, `choose_H_density()` | How many strata are worth having? |
| `omega_sweep()`, `omega_sweep_density()` | What does protecting one variable cost the others? |
| `benchmark_designs()`, `benchmark_density_designs()` | How much does joint optimisation gain? |

**Diagnostics and use in the field**

| Function | Purpose |
|---|---|
| `design_cv()`, `composite_variance()`, `relative_efficiency()` | Precision of a design |
| `variance_lower_bound()` | A bound showing how close the allocation is to the best possible |
| `plot_strata()`, `plot_strata_rgl()` | Boundary diagrams from one to many dimensions, and an interactive 3-D view |
| `assign_strata()` | Place the units of any frame into the fitted strata |
| `as_svydesign()` | Export the design to the survey and srvyr packages, with weights |

**Other features:** empirical or parametric stratum weights; 13 parametric families with
automatic selection, optionally through [FitVerse](https://github.com/karunaredz/FitVerse);
derivative-free (COBYLA) or gradient-based (SLSQP) boundary updates; sample-size, cost
(with fixed overhead) and coefficient-of-variation constraints; and a reported optimality
gap and KKT residuals for every design.

## Shiny app

```r
run_app()
```

The app covers the whole workflow without code: design, plots, benchmarking, sample-size
search, the number of strata, priority weights, a downloadable report, and an R script
that reproduces what you built. It needs shiny, bslib, DT and jsonlite.

## Example populations

| Dataset | Size | Variables |
|---|---|---|
| `pacific_agri` | 8,000 x 5 | `land_area`, `labour_units`, `crop_yield`, `livestock_value`, `expenditure` |
| `health_survey` | 6,000 x 4 | `age`, `bmi`, `systolic_bp`, `cholesterol` |
| `business_survey` | 5,000 x 4 | `employees`, `assets`, `turnover`, `wage_bill` |

All three are simulated under a fixed seed, so every example in the package can be
reproduced.

## Learn more

* The vignette: `vignette("multistrata-intro", package = "multistrata")`
* A full walk-through on the blog:
  [multistrata: Multivariate Optimum Stratification and Sample Allocation for Surveys](https://karunaredz.github.io/blog/posts/multistrata-1.0-1/)
* multistrata extends the univariate method of Reddy, K. G. and Khan, M. G. M. (2020),
  *Australian & New Zealand Journal of Statistics*, 62(3), 383-405,
  [doi:10.1111/anzs.12301](https://doi.org/10.1111/anzs.12301). A methods paper on the
  multivariate case is in preparation.

## Part of strataVerse

| | Package | What it does |
|---|---|---|
| <img src="https://raw.githubusercontent.com/karunaredz/multistrata/main/man/figures/logo.png" height="60" alt="" /> | **multistrata** | Boundaries and allocation for several variables at once |
| <img src="https://raw.githubusercontent.com/karunaredz/stratifyR/main/man/figures/logo.png" height="60" alt="" /> | [stratifyR](https://github.com/karunaredz/stratifyR) | Optimum stratification of one variable |
| <img src="https://raw.githubusercontent.com/karunaredz/FitVerse/main/man/figures/logo.png" height="60" alt="" /> | [FitVerse](https://github.com/karunaredz/FitVerse) | Fitting and ranking 52 distribution families |
| <img src="https://raw.githubusercontent.com/karunaredz/clusta/main/man/figures/logo.png" height="60" alt="" /> | [clusta](https://github.com/karunaredz/clusta) | Dynamic-programming clustering, including S-MPDP |

See [strataVerse](https://github.com/karunaredz/strataVerse) for the collection.

## Citation

```r
citation("multistrata")
```

## Authors

Karuna G. Reddy ([ORCID](https://orcid.org/0000-0002-9467-4668)) and M. G. M. Khan.
Bug reports and suggestions are welcome on the
[issue tracker](https://github.com/karunaredz/multistrata/issues).

## Licence

GPL-3
