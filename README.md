# AdaptLGT

Fit a finite mixture model to one numeric variable in R. Combine Gaussian, log-normal and Student's t components in the same model. Use the Shiny interface to adjust a model, or fit it from an R script.

[Introduction](#1-introduction) · [Search strategies](#search-strategies) · [Installation](#2-installation) · [Additional resources](#3-additional-resources) · [References](#4-references) · [Citation](#5-citation)

## 1. Introduction

### Search strategies

The number of components and their distribution families define the structure of a mixture. We either select this structure from the data or specify it in advance and optimize the parameters.

For component selection, we use **Normalized Density Error and Overlap (NDO)**. The two terms have equal weight.

| Strategy | Role in our analyses | How it works |
| --- | --- | --- |
| `DE_NDO_withLocalSearch` | **Component selection** | Differential evolution (DE) selects the number and families of the components and estimates their parameters. A local search refines the most promising models. |
| `GAfitness` | **Parameter optimization** | A genetic algorithm (GA) fits the component weights and distribution parameters for a specified mixture structure. |
| `DE_GAfitness` | **Reference comparison** | We compare this DE search with `GAfitness` for the same fixed mixture structure. Both use the GA fitness function. |

Both DE strategies are options in [`SelectMixtureXega()`](man/SelectMixtureXega.Rd). We use `GAfitness` as a short name for the fit with [`GA4Mixture()`](man/GA4Mixture.Rd).

### A two-component example

Suppose we choose a Gaussian component for a narrow peak and a right-skewed log-normal component for a second peak with a long right tail. This choice fixes the mixture structure. The parameters to estimate are the component weights, locations and spreads.

In the Shiny example below, we supply these parameters directly. The vertical line marks the Bayes decision boundary where the two weighted component densities cross.

![AdaptLGT in Shiny with two components, a mixture density in red and a Bayes decision boundary near 3.23.](images/AdaptLGTShiny.png)

### Try the model in Shiny

[Install AdaptLGT](#2-installation) first. Then run the following code in an interactive R session. It generates 1,000 observations. The same parameters give the app a starting model, so you can inspect the mixture without waiting for an automatic fit.

```r
set.seed(42)
Start <- list(
  n    = c(Weight = 0.35, Location = 2.0, Spread = 0.7),
  lnrs = c(Weight = 0.65, Location = 5.5, Spread = 1.4)
)
Data <- AdaptLGT::RandomMixture(Start)

Fit <- AdaptLGT::AdaptLGT(Data, DistParams = Start)
Model <- Fit$DistParams
Boundaries <- Fit$BayesBoundaries
```

1. Select **Show Bayes Boundaries**. With the starting parameters, the boundary is approximately **3.226**.
2. To reproduce the plots below, leave the parameters unchanged. Select **Close** to return the model and its decision boundary to R.

To explore the model, run the example again. Select a component with the **Distribution No.** slider. Change its location, spread or weight and watch the boundary move. Select **Close** to pass the updated model to R.

For the log-normal component, enter the mean and standard deviation on the original data scale. For a Student's t component, `Spread` is the scale parameter. See `help("DistParams", package = "AdaptLGT")` for the fields of each family.

### Check the model

```r
Boundaries
invisible(AdaptLGT::PlotMixture(Data, Model))
title(main = "Mixture and estimated density", xlab = "Data")
set.seed(43)
AdaptLGT::QQplot4Mixture(Data, Model)
```

![Density comparison and quantile plot for the unchanged starting model.](images/AdaptLGTEvaluation.png)

The **left plot** compares the mixture density (red) with the Pareto density estimate of the observations (black). The model gives a higher first peak. The **right plot** compares the observed quantiles with those of a new sample from the model. The red line is a regression line. R displays the plots in sequence.

### Fit a model from R

| Task | Function |
| --- | --- |
| Fit a specified set of components with a genetic algorithm | [`GA4Mixture()`](man/GA4Mixture.Rd) |
| Fit a model with several interacting populations | [`GA4MixtureIslands()`](man/GA4MixtureIslands.Rd) |
| Select components and estimate their parameters | [`SelectMixtureXega()`](man/SelectMixtureXega.Rd) |
| Calculate Bayes decision boundaries for a model | [`BayesDecisionBoundaries4Mixture()`](man/BayesDecisionBoundaries4Mixture.Rd) |

## 2. Installation

To build the package from source, install the R build tools for your platform, including a C++17 compiler. Run these commands in R.

```r
install.packages("remotes")
remotes::install_github("Mthrun/AdaptLGT")
```

The optional `DE_NDO_withLocalSearch` mode in `SelectMixtureXega()` requires [FCPS 1.5.1 or later](https://github.com/Mthrun/FCPS) and **Ckmeans.1d.dp**. To use this search, install both packages. You can skip this step for the Shiny example.

```r
install.packages("Ckmeans.1d.dp")
remotes::install_github("Mthrun/FCPS")
```

## 3. Additional resources

- Run `help(package = "AdaptLGT")` in R to open the function index.
- See the [component parameters](man/DistParams.Rd) and the [version history](NEWS).
- To reuse a Gaussian mixture from [AdaptGauss](https://github.com/Mthrun/AdaptGauss), pass its model to [`FromAdaptGauss()`](man/FromAdaptGauss.Rd). This converts the parameters without fitting the model again.

<details>
<summary>Source code for the three strategies in AdaptLGT 1.6.2</summary>

- [Differential evolution](https://github.com/Mthrun/AdaptLGT/blob/8b270f4774d7225fbaf050a957b40626845012a6/R/SelectMixtureXega.R#L742-L1612) and [the genetic algorithm](https://github.com/Mthrun/AdaptLGT/blob/8b270f4774d7225fbaf050a957b40626845012a6/R/GA4Mixture.R#L1-L151)
- [Fitness function shared by `GAfitness` and `DE_GAfitness`](https://github.com/Mthrun/AdaptLGT/blob/8b270f4774d7225fbaf050a957b40626845012a6/R/fitnessMixture.R#L1-L75)
- [NDO score](https://github.com/Mthrun/AdaptLGT/blob/8b270f4774d7225fbaf050a957b40626845012a6/R/combinedSearch.R#L56-L76) and [local search](https://github.com/Mthrun/AdaptLGT/blob/8b270f4774d7225fbaf050a957b40626845012a6/R/combinedSearch.R#L452-L487)

</details>

## 4. References

For the interactive Gaussian mixture approach in AdaptGauss, see Ultsch A, Thrun MC, Hansen-Goos O, Lötsch J (2015). [Identification of Molecular Fingerprints in Human Heat Pain Thresholds by Use of an Interactive Mixture Model R Toolbox (AdaptGauss)](https://doi.org/10.3390/ijms161025897). *International Journal of Molecular Sciences*, 16(10), 25897–25911.

## 5. Citation

Brinkmann L, Thrun M (2026). *AdaptLGT: Interactive fitting of mixture models*. R package version 1.6.2. [Deep Bionics](https://www.deepbionics.org/).

Run `toBibtex(citation("AdaptLGT"))` in R to get the BibTeX entry for the installed version.

**License** · [GPL-3](DESCRIPTION)
