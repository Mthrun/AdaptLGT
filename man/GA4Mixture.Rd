\name{GA4Mixture}
\alias{GA4Mixture}
\title{Genetic algorithm for mixture models}
\description{Genetic algorithm for fitting mixture models  composed of Gaussians, Log-normal or t distributions.}
\usage{
GA4Mixture(Data, DisTypes=NULL, StartConfig=NULL, Monitor=1,
    SelectionMethod="UnbiasedTournament", MutationMethod="Uniform+Focused",
    CrossoverMethod="LocalArithmetic", PopulationSize=length(DisTypes)*75,
    MutationRate=0.8, CrossoverRate=0.3, Elitism=0.1, Generations=length(DisTypes)*400,
    FitnessFunction="chisquare", BinningMethod="FD", ConcurrentInit=TRUE, Rho=0,
    Lambda=0, ParetoRadiusOrPDE=NULL, ModelSelectionFor=NULL, StartPopulation=NULL,
    Seed=NULL, MinComponents=1L, MaxComponents=Inf)
}
\arguments{
  \item{Data}{\code{[1:N]} Finite numeric vector of observations with at least two distinct values.}
  \item{DisTypes}{\code{[1:k]} Character vector of family codes, one per component. Repeat a code for each copy.
  If \code{DisTypes} is \code{NULL} (default), supply \code{StartConfig$DistParams} or \code{ModelSelectionFor}.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}). See \link{DistParams}.}
  \item{StartConfig}{\code{NULL} (default) or a list with \code{DistParams} \code{[1:k]}.
  Required for a fixed structure if \code{DisTypes} is \code{NULL}.
  Each named numeric vector starts with \code{Weight}. Optional \code{LowerBounds} and \code{UpperBounds} \code{[1:k]}
  follow the same component order and field names, including \code{Weight}. See \link{CreateDefaultConfig}.}
  \item{Monitor}{(Optional) 0 hides progress. 1 (default) prints generation progress. The GUI reserves 100 for fitting, 101 for selection and 102 for diagnostics.}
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
  \item{PopulationSize}{Number of individuals (positive integer). The default is 75 per component.
  Required when only \code{ModelSelectionFor} supplies the families.}
  \item{MutationRate}{(Optional) Initial mutation probability per individual in [0,1]. The default is 0.8.}
  \item{CrossoverRate}{(Optional) Crossover probability in [0,1]. The default is 0.3.}
  \item{Elitism}{(Optional) Fraction of the best individuals carried into the next generation. The default is 0.1.}
  \item{Generations}{Number of generations (positive integer). The default is 400 per component.
  Required when only \code{ModelSelectionFor} supplies the families.}
  \item{FitnessFunction}{(Optional) \code{"chisquare"} (default) uses modified chi-square error per observation.
  \code{"mae"} uses mean absolute error on the Pareto density grid. \code{"rmse"} uses root mean squared error on that grid. See \link{fitnessMixture}.}
  \item{BinningMethod}{(Optional) \code{"FD"} (default) uses the Freedman-Diaconis rule.
  \code{"riskmin"} uses \code{riskMinCVforBinNr(Data)$mbest} for risk-minimization cross-validation.
  A positive integer sets the bin count. The maximum is 120 bins. Fewer than 15 occupied bins trigger PDE-based counts.}
  \item{ConcurrentInit}{(Optional) \code{TRUE} (default) selects the best population from six runs of 30 generations. \code{FALSE} initializes directly. \code{StartPopulation} takes precedence.}
  \item{Rho}{(Optional) Weight of maximum weighted overlap error in [0,1]. The default is 0. Positive Lambda takes precedence.}
  \item{Lambda}{(Optional) Weight of the combined overlap error in [0,1]. The default is 0. Positive Lambda also enables removal of components with weights at or below 0.06.}
  \item{ParetoRadiusOrPDE}{(Optional) NULL (default), a positive radius, or a list from \link[DataVisualizations]{ParetoDensityEstimation} with aligned vectors \code{kernels} and \code{paretoDensity}, each \code{[1:g]} for the same g grid points. MAE, RMSE, and sparse histograms use the PDE. The default radius estimation uses at most 5000 observations.}
  \item{ModelSelectionFor}{Required for model selection. \code{NULL} (default) fits a fixed structure.
  Supply one family code or a list \code{[1:m]} of candidate family vectors, e.g. \code{list("n", c("n", "t"))}.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}).
  One family code tests one to five components within the active count limits.
  For data with both signs, a log-normal family starts at two components. For \code{DisTypes=NULL} without \code{StartConfig}, set positive \code{PopulationSize} and \code{Generations} explicitly.
  With zero Rho, BIC selects a candidate before the final fit. With positive Rho, minimize \eqn{(1-Rho) BIC/N + Rho O}. Here \eqn{N} is the number of training observations. \eqn{O} is the maximum weighted overlap error of the bin probabilities. Only finite training BIC values are eligible.}
  \item{StartPopulation}{(Optional) \code{NULL} (default) or a numeric matrix \code{[1:P,1:d]}.
  Each row represents one individual with d genes. Put the weights first, then the physical parameters.
  Count three genes per n, lnls or lnrs component and four per t, tn or sn component.
  See \link{expressPhenotype_GA} for the gene order. For a fixed structure, P equals \code{PopulationSize}.}
  \item{Seed}{(Optional) Integer random seed for reproducibility (default \code{NULL}).}
  \item{MinComponents}{(Optional) Minimum active count (default 1).}
  \item{MaxComponents}{(Optional) Maximum active count (default \code{Inf}). A candidate outside the limits has fitness \code{-Inf}. With a positive Lambda, the initial pool can exceed this maximum.}
}
\value{For r retained components, \code{DistParams}, each bounds list and \code{KeptComponentGeneblockIndices} have shape \code{[1:r]} in the same order. For a fixed structure without removal, \code{r = k}.
The result is a list containing the GA object, mode-sorted \code{DistParams}, aligned \code{StartConfig}, and \code{KeptComponentGeneblockIndices} mapping the returned components back to original chromosome ComponentGeneblocks.}
\details{
For a fixed composition, the GA prepares the weight and parameter indices once.
The GA and \code{\link{SelectMixtureXega}} with \code{Search="DE_GAfitness"}
use \code{fitnessMixture} after decoding their genotypes.
This function receives physical \code{DistParams}, the prepared target and the total number of chromosome blocks.
Positive \code{Lambda} takes precedence over \code{Rho}.
One active component in a larger pool has error 10000 when Lambda is positive.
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
