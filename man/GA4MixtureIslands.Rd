\name{GA4MixtureIslands}
\alias{GA4MixtureIslands}
\title{Genetic island algorithm for parallel calculation of finite mixture models}
\description{Genetic island algorithm for fitting mixture models composed of Gaussians, Log-normal or t distributions.}
\usage{
GA4MixtureIslands(Data, DisTypes=NULL, StartConfig=NULL, Monitor=0,
    SelectionMethod="UnbiasedTournament", MutationMethod="Uniform+Focused",
    CrossoverMethod="LocalArithmetic", PopulationSize=length(DisTypes)*100,
    NrIslands=4, nrCores=NULL, MutationRate=0.8, CrossoverRate=0.3, MigrationRate=0.1,
    MigrationIter=50, Elitism=0.1, Generations=length(DisTypes)*200,
    FitnessFunction="chisquare", BinningMethod="FD", ConcurrentInit=FALSE, Rho=0,
    LambdaStart=0, LambdaEnd=0, ParetoRadiusOrPDE=NULL, ModelSelectionFor=NULL,
    StartPopulation=NULL, Seed=NULL, Debugging=FALSE, MinComponents=1L, MaxComponents=Inf)
}
\arguments{
  \item{Data}{\code{[1:N]} Finite numeric vector of observations with at least two distinct values.}
  \item{DisTypes}{\code{[1:k]} Character vector of family codes, one per component. Repeat a code for each copy.
  If \code{DisTypes} is \code{NULL} (default), supply \code{StartConfig$DistParams}.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}). See \link{DistParams}.}
  \item{StartConfig}{\code{NULL} (default) or a list with \code{DistParams} \code{[1:k]}.
  Required if \code{DisTypes} is \code{NULL}.
  Each named numeric vector starts with \code{Weight}. Optional \code{LowerBounds} and \code{UpperBounds} \code{[1:k]}
  follow the same component order and field names, including \code{Weight}. See \link{CreateDefaultConfig}.}
  \item{Monitor}{(Optional) 0 (default): no console progress. 1: progress per migration epoch. 103: GUI progress.}
  \item{SelectionMethod}{(Optional) \code{"UnbiasedTournament"} (default) uses four candidates per tournament. \code{"LinearRank"} selects by rank.
  \code{"FitnessProportional"} uses linearly scaled fitness. \code{"FitnessSharingTournament"} shares fitness and uses four candidates per tournament.
  \code{"FitnessSharingTournamentRegularization"} requires this ordered pool of families:
  two \code{"lnls"}, two \code{"lnrs"}, two \code{"tn"}, three \code{"n"} and two \code{"t"}.}
  \item{MutationMethod}{(Optional) \code{"Uniform"} samples the full interval. \code{"NonUniform"} reduces the step size.
  \code{"Focused"} samples a shrinking interval around the current value.
  \code{"Uniform+Focused"} (default) uses uniform mutation for the first 80 percent of
  generations and focused mutation thereafter.}
  \item{CrossoverMethod}{(Optional) \code{"LocalArithmetic"} (default) mixes parents per coordinate.
  \code{"WholeArithmetic"} uses one mixing coefficient. \code{"SinglePoint"} uses one cut.
  \code{"Blend"} samples from an interval around the parents.}
  \item{PopulationSize}{(Optional) Total population (positive integer). The default is 100 individuals per component. Each island has max(10, floor(PopulationSize/NrIslands)) individuals.}
  \item{NrIslands}{(Optional) Number of islands. The default is 4.}
  \item{nrCores}{(Optional) Positive integer worker count, capped at \code{NrIslands}. \code{NULL} (default) selects one fewer than the detected cores, with a minimum of one.}
  \item{MutationRate}{(Optional) Initial mutation probability per individual in [0,1]. The default is 0.8.}
  \item{CrossoverRate}{(Optional) Crossover probability in [0,1]. The default is 0.3.}
  \item{MigrationRate}{(Optional) Fraction of each island population sent at each migration, in [0,1). The default is 0.1. Zero disables migration.}
  \item{MigrationIter}{(Optional) Generations per migration epoch. The default is 50.}
  \item{Elitism}{(Optional) Fraction of the best individuals carried into the next generation. The default is 0.1.}
  \item{Generations}{(Optional) Number of generations (positive integer). The default is 200 per component.}
  \item{FitnessFunction}{(Optional) \code{"chisquare"} (default) uses modified chi-square error per observation.
  \code{"mae"} uses mean absolute error on the Pareto density grid. \code{"rmse"} uses root mean squared error on that grid. See \link{fitnessMixture}.}
  \item{BinningMethod}{(Optional) \code{"FD"} (default) uses the Freedman-Diaconis rule.
  \code{"riskmin"} uses \code{riskMinCVforBinNr(Data)$mbest} for risk-minimization cross-validation.
  A positive integer sets the bin count. The maximum is 120 bins. Fewer than 15 occupied bins trigger PDE-based counts.}
  \item{ConcurrentInit}{(Optional) TRUE runs six initial searches of 30 generations per island. FALSE (default) uses direct initialization. \code{StartPopulation} takes precedence.}
  \item{Rho}{(Optional) Weight of maximum weighted overlap error in [0,1]. The default is 0. A positive Lambda takes precedence in that epoch.}
  \item{LambdaStart}{(Optional) Initial weight of the combined overlap error in [0,1]. The default is 0.}
  \item{LambdaEnd}{(Optional) Final weight of the combined overlap error in [0,1] (default 0). The weight varies linearly across epochs. A single epoch uses LambdaStart.}
  \item{ParetoRadiusOrPDE}{(Optional) NULL (default), a positive radius, or a list from \link[DataVisualizations]{ParetoDensityEstimation} with aligned vectors \code{kernels} and \code{paretoDensity}, each \code{[1:g]} for the same g grid points. MAE, RMSE, and sparse histograms use the PDE. The default radius estimation uses at most 5000 observations.}
  \item{ModelSelectionFor}{Leave at \code{NULL} (default). Other values cause an error. Use \link{GA4Mixture} for BIC-based structure selection.}
  \item{StartPopulation}{(Optional) \code{NULL} (default) or a numeric matrix \code{[1:P,1:d]}.
  Each row represents one individual with d genes. Put the weights first, then the physical parameters.
  Count three genes per n, lnls or lnrs component and four per t, tn or sn component.
  See \link{expressPhenotype_GA} for the gene order. P equals \code{NrIslands} times the actual island size. Consecutive row blocks initialize the islands in island order.}
  \item{Seed}{(Optional) Integer random seed for reproducibility (default \code{NULL}).}
  \item{Debugging}{(Optional) TRUE displays component plots and prints diagnostics. The default is FALSE.}
  \item{MinComponents}{(Optional) Minimum active count (default 1).}
  \item{MaxComponents}{(Optional) Maximum active count (default \code{Inf}). A candidate outside the limits has fitness \code{-Inf}. With a positive Lambda, the initial pool can exceed this maximum.}
}
\value{For r retained components, \code{DistParams}, each bounds list and \code{KeptComponentGeneblockIndices} have shape \code{[1:r]} in the same order. For a fixed structure without removal, \code{r = k}.
The result is a list containing mode-sorted \code{DistParams}, aligned \code{StartConfig}, \code{KeptComponentGeneblockIndices}, and the winning island index. Outside GUI monitor mode it also contains \code{Islands} \code{[1:NrIslands]} in island order. The final fitness selects the returned model.}
\details{All islands use one observation target prepared before the search.
This includes the histogram and, when necessary, the Pareto density estimate.
The seed determines the island tasks and migration.

The model representation is a plain list of named numeric vectors; repeated
list names identify repeated distribution families, not unique component IDs.
Weight is always the first field. Physical parameters are accessed by name,
never inferred from a vector position. See \link{DistParams} for family meanings.

Mixture-evaluation and fitted-model outputs use increasing individual component
mode. GetWeights and SetWeights preserve the current component order;
ValidateDistParams canonicalizes fields without sorting components. If mode evaluation fails, the component median is used. If both fail, the
operation reports an error instead of inventing a position. Equal keys retain
input order. This orders individual components, not modes of the combined mixture.

Optimizer genotypes retain fixed coordinate identities. Their bounds and ComponentGeneblock
metadata are permuted only when constructing an expressed/output model.
}
\author{Luca Brinkmann}
\keyword{models}
