\name{SelectMixtureXega}
\alias{SelectMixtureXega}
\title{Joint real-valued differential evolution for a mixture start configuration}
\description{
Select a mixture structure and fit its parameters with real-valued island
differential evolution (DE). Choose the fitness function of the genetic
algorithm (GA) or Normalized Density Error and Overlap (NDO) with local search.
Both modes use DE to generate candidates.
}
\usage{
SelectMixtureXega(Data, DisTypes=NULL, Types=NULL, OptionalDisTypes=NULL,
    MinComponents=max(1L,length(DisTypes)), MaxComponents=max(3L,length(DisTypes)),
    MinWeight=0.06, NrIslands=4L, PopulationSize=NULL, Generations=NULL, Restarts=1L,
    MigrationIter=50L, MigrationRate=0.1, ScaleFactor=0.6, CrossoverSwap=0.5,
    Seed=NULL, MaxModels=1000L, Verbose=TRUE, nrCores=NULL, Elitism=0.1,
    FitnessFunction="chisquare", BinningMethod="FD", Rho=0, Lambda=0,
    ParetoRadiusOrPDE=NULL, LambdaStart=Lambda, LambdaEnd=Lambda, WeightFloor=0.01,
    Search=c("DE_GAfitness", "DE_NDO_withLocalSearch", "original", "combined"),
    LocalBudget=50000L, EarlyStop=FALSE)
}
\arguments{
  \item{Search}{(Optional) \code{"DE_GAfitness"} (default, GA fitness mode)
  uses \code{\link{fitnessMixture}} and can remove small optional components by BIC.
  \code{"DE_NDO_withLocalSearch"} (NDO mode) gives equal weight to normalized
  density error and weighted component overlap. It refines candidates locally.
  Earlier scripts can still use \code{"original"} for \code{"DE_GAfitness"}
  or \code{"combined"} for \code{"DE_NDO_withLocalSearch"}.
  In the source code, \code{.combinedScore} evaluates NDO.
  The function \code{.combinedLocalSearch} performs the local search.}
  \item{LocalBudget}{(Optional) Upper limit on additional candidate evaluations for NDO mode, an integer of at least 10 (default 50000 in total). The two best archived candidates with different component counts share this budget; a sole available count receives all of it. Within each candidate's share, ten percent refine the parent, forty percent are shared by admissible split proposals, and the remaining family budget is divided between passes before and after splitting. Integer remainders are retained. Invalid proposals count. Unavailable proposals allocate their budget to the parent. Unused calls are never transferred between proposals. Unused in GA fitness mode.}
  \item{EarlyStop}{(Optional) Logical scalar. \code{FALSE} (default) uses all generations.
  \code{TRUE} enables early stopping in NDO mode. It also enables 12 + 1 initialization
  for 400 individuals, component counts 2 to 9 and the default family pool
  (four \code{"n"} and two each of \code{"lnls"}, \code{"lnrs"} and \code{"t"}).
  Other populations retain balanced initialization with early stopping.}
  \item{Data}{\code{[1:N]} Finite numeric vector with at least two distinct values.}
  \item{DisTypes}{(Optional) \code{[1:r]} Character vector of r required components. Each copy remains active.
  Repeat codes for multiple copies. The default \code{NULL} requires none. GA fitness mode accepts
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t). NDO mode requires an empty \code{DisTypes} (\code{NULL} or \code{character()}).}
  \item{Types}{(Optional) \code{[1:f]} Character vector of f repeatable families.
  Use \code{"n"}, \code{"lnls"}, \code{"lnrs"}, \code{"t"} or, in GA fitness mode only, \code{"tn"} as defined under \code{DisTypes}.
  In GA fitness mode, omission gives the first four families for empty \code{DisTypes} and \code{character()} otherwise.
  Explicit \code{NULL} supplies no repeatable families. See \code{OptionalDisTypes} for the NDO default.}
  \item{OptionalDisTypes}{(Optional) \code{[1:q]} Character vector of q optional component copies. Each occurrence permits one copy.
  Use \code{"n"}, \code{"lnls"}, \code{"lnrs"}, \code{"t"} or, in GA fitness mode only, \code{"tn"} as defined under \code{DisTypes}.
  Omit \code{Types} when supplying a pool. GA fitness mode defaults to \code{NULL}.
  When both arguments are omitted, NDO mode offers four \code{"n"} and two each of \code{"lnls"}, \code{"lnrs"} and \code{"t"}.}
  \item{MinComponents}{(Optional) Minimum active count. The default is 2 in NDO mode and
  \code{max(1L,length(DisTypes))} in GA fitness mode. The single-family reference for normalization
  remains available for every minimum.}
  \item{MaxComponents}{(Optional) Maximum active count. The default is \code{max(3,length(DisTypes))} in GA fitness mode and 9 in NDO mode.}
  \item{MinWeight}{(Optional) Upper weight threshold in [0,1) for final optional-component removal in GA fitness mode (default 0.06). At each step, test each eligible removal and accept the largest decrease in training BIC only if it exceeds 1e-5 * max(1, abs(current BIC)). Renormalize retained weights; keep all distribution parameters fixed. Required components and MinComponents remain protected. Set below WeightFloor to disable removal.}
  \item{WeightFloor}{(Optional) Minimum active weight in (0,1] (default 0.01). This bound applies during initialization, evolution and output, independently of Lambda. The largest allowed structure must satisfy K * WeightFloor <= 1.}
  \item{NrIslands}{(Optional) Number of subpopulations (default 4). NDO mode accepts only 4.}
  \item{PopulationSize}{(Optional) Total population. NDO mode defaults to 400. In GA fitness mode, the default is 100 times the maximum active component count. The algorithm increases the GA fitness mode default if necessary to initialize every structure. Each island uses max(10,floor(PopulationSize/NrIslands)) individuals.}
  \item{Generations}{(Optional) Generations per start. \code{NULL} gives 200 times the maximum active count in GA fitness mode or 750 in NDO mode.}
  \item{Restarts}{(Optional) Independent searches with a new population each. GA fitness mode defaults to 1. NDO mode uses 2 when omitted and accepts only 2.}
  \item{MigrationIter}{(Optional) Generations per migration epoch. The default is 50 in GA fitness mode and 25 in NDO mode. The final epoch can be shorter.}
  \item{MigrationRate}{(Optional) Migrating island fraction [0,1), default 0.1; 0 disables it.}
  \item{ScaleFactor}{(Optional) DE mutation multiplier (0,2], default 0.6.}
  \item{CrossoverSwap}{(Optional) DE coordinate-swap probability (0,1), default 0.5.}
  \item{Seed}{(Optional) Nonnegative integer. With \code{NULL} (default), the current
  random number generator supplies the search seed in NDO mode or the task seeds
  in GA fitness mode. Use \code{Settings$Seed} to repeat an NDO search.}
  \item{MaxModels}{(Optional) Initialization structure-count limit, default 1000.}
  \item{Verbose}{(Optional) TRUE/1 (default): master epoch progress, fitness/error and current Lambda; 2 also prints worker generation progress. FALSE/0 suppresses progress, not errors/warnings.}
  \item{nrCores}{(Optional) Worker count, capped at \code{NrIslands}. \code{NULL} selects \code{max(1,detectCores()-1)} in GA fitness mode and one worker in NDO mode.}
  \item{Elitism}{(Optional) Fraction protected from immigration, default 0.1; within generations DE uses Best acceptance/single-best elitism.}
  \item{FitnessFunction}{(Optional) In GA fitness mode, \code{"chisquare"} (default) uses modified chi-square error.
  \code{"mae"} and \code{"rmse"} use mean absolute and root mean squared density error, respectively.
  NDO mode requires \code{"chisquare"} and uses normalized histogram error. See \link{fitnessMixture}.}
  \item{BinningMethod}{(Optional) "FD" (default, Freedman-Diaconis), "riskmin", or a positive bin count. "riskmin" uses \code{riskMinCVforBinNr(Data)$mbest} for risk-minimization cross-validation. With fewer than 15 occupied bins, GA fitness mode uses PDE-based counts. NDO mode uses 40 to 120 histogram bins.}
  \item{Rho}{(Optional) Overlap coefficient [0,1], default 0; ignored where Lambda>0.}
  \item{Lambda}{(Optional) Constant coefficient in [0,1] (default 0 in GA fitness mode). NDO mode fixes Lambda at 0.5 and Rho at 0. Use either Lambda OR LambdaStart/LambdaEnd, not both.}
  \item{ParetoRadiusOrPDE}{(Optional) In GA fitness mode, \code{NULL} (default), a positive radius or a list of aligned \code{kernels} and \code{paretoDensity} vectors \code{[1:g]} for g grid points. The master prepares one target for all islands. The default radius estimation uses at most 5000 observations.}
  \item{LambdaStart}{(Optional) First-epoch coefficient (defaults to Lambda).}
  \item{LambdaEnd}{(Optional) Last-epoch target coefficient (defaults to Lambda). As in GA4MixtureIslands: seq(LambdaStart,LambdaEnd, length.out=ceiling(Generations/MigrationIter)). A single epoch uses LambdaStart (R's seq behavior). Every island has the SAME Lambda within an epoch. GA fitness mode defaults to zero overlap regularization and retains the weight floor and BIC removal rule. NDO mode uses 0.5 throughout.}
}
\value{A list with the following fields and the search diagnostics.
\describe{
  \item{\code{DistParams}, \code{StartConfig}}{The k returned components and their aligned bounds, each \code{[1:k]}.}
  \item{\code{KeptComponentGeneblockIndices}}{\code{[1:k]} Chromosome block indices in model order.}
  \item{\code{Fitness}, \code{SimilarityError}}{Negative error and positive error of the returned model.}
  \item{\code{Genotype}, \code{GenotypeLayout}}{The genotype \code{[1:d]} of d genes and its layout for model replay.}
  \item{\code{RawWeights}}{\code{[1:NrComponentGeneblocks]} Weights of all blocks, including zeros for silent blocks.}
  \item{\code{InitialPopulation}, \code{FinalPopulation}}{Each contains a genotype matrix \code{[1:P,1:d]} for P stored individuals and d genes, with metadata in row order.}
  \item{\code{BestFitness}}{The returned model, genotype and fitness.}
  \item{\code{EvolutionWinner}}{The final evolutionary winner before BIC removal or local refinement.}
  \item{\code{Pruning}}{In GA fitness mode, BIC before and after removal, relative tolerance and accepted steps. The steps include the chromosome block IDs and removed weights.}
  \item{\code{ModelTable}}{Summary of the final evolutionary population.}
  \item{\code{Settings$Search}}{The current search name, even if the caller used an earlier name.}
  \item{\code{Settings$EarlyStop}}{The selected stopping option in NDO mode.
  \code{Settings$Generations} gives the limit. \code{AllEpochs$Generations} records actual progress per start.}
  \item{\code{AllEpochs}}{One row per start, epoch and island. \code{StartFitness} and
  \code{Fitness} give the best fitness before and after the evolutionary steps at the same Lambda.}
  \item{\code{PopulationHistory}}{Counts per structure and start at generation zero and each
  epoch boundary, before migration. See \code{\link{PlotXegaConvergence}}.}
  \item{\code{Timing}}{Named list of elapsed seconds on the master.
  \code{Preparation} includes the target and reference. \code{Initialization} includes all starts.
  \code{Evolution} includes communication and epoch records. \code{Migration} measures exchanges.
  \code{LocalSearch} measures local refinement in NDO mode. Unused phases have zero duration.
  \code{Total} also includes worker setup and shutdown, final selection and output assembly.
  The phase times need not sum to the total.}
  \item{\code{Components$WeightBeforePruning}}{Component weights of the evolutionary winner.}
}
}
\details{
\strong{Normalized Density Error and Overlap (NDO) with local search.}

For a feasible mixture with at least two components, the loss is \eqn{L = 0.5 D / D_0 + 0.5 A}.
Here \eqn{D} is the histogram density error. The best feasible single-family
reference fit gives \eqn{D_0}. The term \eqn{A} measures weighted component
overlap on the same histogram. Fitness is \eqn{-L}.

The following applies only to \code{Search="DE_NDO_withLocalSearch"}. Omitted budgets use two
starts of 750 generations, total population 400, four heterogeneous islands,
migration every 25 generations, and one worker. Omitted family controls use
n (four copies), t (two), lnls (two), lnrs (two), with two to nine active
components by default and a 1 percent weight floor. Required components are
currently unsupported in this mode; the allowed families are n/t/lnls/lnrs.
Two starts and four islands are required. Generation and local budgets can be
reduced explicitly for technical checks.

Each NDO start uses a separate L'Ecuyer-CMRG stream. Each island and migration
task uses its own substream. With a fixed \code{Seed}, changing only
\code{Generations} preserves both initial populations and the random draws
for shared complete epochs. The diagnostic columns \code{InitializationSeed},
\code{Seed} and \code{MigrationSeed} store each NDO state as a string of
seven comma-separated integers. GA fitness mode retains integer task seeds.

Histogram classes are bounded between 40 and 120 for every dataset, using
actual observation counts without the sparse-bin PDE replacement. Spread is at least two class widths or 0.001 times the data range, whichever is larger. Its upper bound is the maximum of one fifth of the data range, four
FD class widths (with at most 120 FD bins), and four actual class widths. Actual full width at half maximum must also meet the minimum-width
check. Every component must uniquely dominate at least one occupied class.
The mixture must have positive density at every training observation. Candidate
models with an uncovered observation are inadmissible throughout evolution and
local refinement, not assigned an additional weighted penalty. For the allowed
families, this is checked from component support boundaries and the training
extrema plus an observed zero, without evaluating every density per candidate.
The continuous count error has no two-observation dead zone and is divided
by the lowest error found when fitting a single allowed distribution under
the same bounds and training-support condition. The loss is one half this normalized error plus one half
the combined histogram overlap error. Both terms use the same matrix
of weighted component probabilities for the histogram bins. Lambda is fixed at 0.5, Rho at
zero. Only an explicit \code{MinComponents=1} permits a single surviving
component in NDO mode. Such a candidate retains loss 10000. This mode does not
perform the user's preceding normal-QQ-plot screening automatically.

The first start uses perturbed centers across the data range. The second uses
\code{FCPS::kmeansClustering} with \code{Type="Ckmeans.1d.dp"} for one exact
univariate k-means solution per component count above one. The one-component
center is the training mean. NDO mode requires \pkg{FCPS} 1.5.1 or later,
\pkg{Ckmeans.1d.dp} and at least as many distinct training values as the
maximum component count. Only the clustering step minimizes the within-cluster
sum of squares. Evolution continues to use the mixture loss.
Two islands retain ScaleFactor/CrossoverSwap; two use 0.4/0.3 and 0.9/0.8,
with seed-dependent assignment. Numerical final fitness ties within 1e-12
prefer fewer components when recording the final-population winner.
At every epoch boundary, including the final epochs, the master retains the
best already evaluated genotype for each component count across all islands
and both starts. Exact archive ties retain the first encountered candidate.
The master uses the same cached island results in serial and parallel execution. The unevaluated initial population contributes
no candidates.

With 12 + 1 initialization, each start assigns three individuals to each of 129
structures. For triples with more than one family, the search replaces duplicate
orders and uses 12 of the 13 remaining places to cover all 61 allowed orders by component mode.
The last place adds a second \code{lnls + n + lnrs} in that order.

With \code{EarlyStop=TRUE}, rank component counts at each epoch boundary by their best fitness so far
in the current start. Smaller counts win ties. Stop that start when the same
two counts keep their ranks and both fitness gains are strictly below
\eqn{10^{-7}} in each of three consecutive epochs. A change of rank or count
resets the counter. Otherwise the generation limit applies. The local search
still uses the joint archive and the same budget.

After evolution, the two archived candidates with lowest loss and different
component counts share the local evaluation budget. For each candidate,
bounded parameter refinement is followed by a pass of allowed single-component
family replacements. Each admissible component of the accepted parent is then
proposed for splitting into two normal components, initialized using its
training MAP-winner observations and the same exact two-center clustering. These alternative splits share one budget;
they are not successive splits of the same model. A second family pass follows.
Within each family pass, replacements originate from the same accepted parent
and do not cascade. Each branch retains its best feasible state under the same
training loss; the branch with lowest final loss is returned, with first-row
order resolving exact ties. NDO mode uses no BIC pruning. No test
observations select a candidate.

After bounded optimization the local search polls the coordinates, halving
the step size from 0.02 until it falls below \eqn{10^{-7}}. A new cycle starts
at 0.02 only if the best parameter vector or loss changed during the cycle.
Otherwise that refinement ends and the remaining proposals retain their limits.

\code{LocalSearch} records each proposal limit (\code{Budget}) and the number
of evaluations actually used (\code{Calls}), acceptance and best parameters;
its \code{Steps} include a candidate identifier, and \code{ChosenK},
\code{Branches} and \code{Winner} describe the two-candidate comparison.
\code{Calls}, \code{InvalidCalls} and \code{KMeansCalls} total both branches.
\code{InitialLoss}, \code{Accepted} and \code{SplitReason} refer to the winning
branch; the corresponding information for every branch remains in \code{Branches}.
\code{KArchive} contains aligned \code{Individuals}/\code{Genotypes} and
\code{Entries} with each candidate's restart, generation and island of origin.
\code{EvaluationCounts} separates evolution, local refinement, single-reference
and k-means work. \code{FitnessData$CombinedPrepared} retains the histogram,
bounds and fitted reference needed for fitness replay. \code{EvolutionWinner}
remains the pre-refinement model; top-level model, fitness and genotype fields
describe the final refined model. \code{ModelTable} continues to describe the
final evolutionary population, which may lack the refined composition.

\strong{DE_GAfitness.}

The following fitness and BIC details apply only to \code{Search="DE_GAfitness"}.
The genetic algorithm and this DE mode both use \code{fitnessMixture} after decoding their genotypes.
The function receives physical \code{DistParams}, the prepared target and the
total number of chromosome blocks. Positive \code{Lambda} takes precedence over
\code{Rho}. One active component in a larger pool has error 10000 when Lambda is positive.
The model representation is a plain list of named numeric vectors; repeated
list names identify repeated distribution families, not unique component IDs.
Weight is always the first field. Physical parameters are accessed by name,
never inferred from a vector position. See \link{DistParams} for family meanings.

Mixture-evaluation and fitted-model outputs use increasing individual component
mode. GetWeights and SetWeights preserve the current component order;
ValidateDistParams canonicalizes fields without sorting components. If mode evaluation fails, the component median is used. If both fail, the
operation reports an error instead of inventing a position. Equal keys retain
input order. This orders individual components, not modes of the combined mixture.

Optimizer genotypes retain fixed coordinate identities. Internal fitness calls
use the shared CDF/PDF/bin-probability functions with \code{Validate=FALSE};
full model validation and mode ordering are skipped only for canonical phenotypes
from the prepared layout. Genotype checks, reflection, component selection,
weight repair/pruning and rejection of nonfinite scores remain active.

The separate public decoder is \code{expressPhenotype_Xega(Genotype, Environment,
Validate=TRUE)}. For replay, pass this result's \code{Genotype} and
\code{GenotypeLayout}; the latter includes the final \code{Lambda}.
This normalized/expression encoding differs from the physical chromosome used
by \code{expressPhenotype_GA}. Both return \code{KeptComponentGeneblockIndices} aligned with
\code{DistParams}. \code{Components$ComponentGeneblockID} identifies the same chromosome blocks. 

Composition reports are computed at epoch boundaries for \code{Verbose=0} or
\code{1}, and at each reported generation for \code{Verbose=2}. Genotype
reflection still occurs every generation. The output includes population histories, cached evaluation counts and the winning genotype.
After this selection, small optional components are tested by the same
training BIC formula as \code{ICL4Mixture}. Only finite, strictly improved
scores are accepted. This is a plug-in score comparison at fixed distribution
parameters, not a comparison of refitted maximum-likelihood estimates. No local
parameter optimization is performed and no test observations are used.
}
\seealso{\code{\link{expressPhenotype_Xega}}, \code{\link{expressPhenotype_GA}}}
\author{AdaptLGT authors.}
\examples{
DistParams = list(
  n = c(Weight = 0.4, Location = -2, Spread = 1),
  n = c(Weight = 0.6, Location = 3, Spread = 2)
)
\dontrun{
x = RandomMixture(DistParams, 200)
Fit = SelectMixtureXega(x, Search="DE_GAfitness", OptionalDisTypes = c("n", "n", "t"),
  MaxComponents = 3, PopulationSize = 40, Generations = 4,
  NrIslands = 2, nrCores = 1, MigrationIter = 2,
  LambdaStart = 0.1, LambdaEnd = 0.05, Seed = 42)
Fit$DistParams
# Use Normalized Density Error and Overlap (NDO) with a small evaluation budget.
NDO = SelectMixtureXega(x, Search="DE_NDO_withLocalSearch", Generations=4,
  LocalBudget=500, Seed=42, Verbose=FALSE)
NDO$DistParams
NDO$Timing
PlotXegaConvergence(NDO)
}
}
\keyword{models}
