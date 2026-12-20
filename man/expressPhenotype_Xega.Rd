\name{expressPhenotype_Xega}
\alias{expressPhenotype_Xega}
\title{Decode Normalized Xega Coordinates and Expression Genes into a Mixture}
\description{
Construct a physical mixture phenotype from one genotype used by
\code{SelectMixtureXega}. The separate decoder is shared by initialization,
fitness, reporting and final model construction. It does not perform evolution
or calculate the fitness score.
}
\usage{
expressPhenotype_Xega(Genotype, Environment, Validate = TRUE)
}
\arguments{
  \item{Genotype}{\code{[1:d]} Finite real numeric vector of length
  \code{Environment$GenotypeLength}. Optional expression genes are followed by
  weight scores and normalized free-parameter coordinates. Values outside
  \code{[0,1]} are reflected into that interval before interpretation.
  This is not a physical-valued GA chromosome.}
  \item{Environment}{The matching prepared Xega layout plus the current
  \code{Lambda}. To reproduce a completed fit, use its returned
  \code{GenotypeLayout}, which includes the final \code{Lambda}. Internally the
  same layout is extended with the epoch's \code{Lambda}; other fitness-target
  fields are not used by this decoder. Treat the layout as read-only and do not
  substitute an unrelated model's bounds or ComponentGeneblock order.}
  \item{Validate}{(Optional) Logical; \code{TRUE} (default) validates and orders a valid
  expressed model by component mode, with the existing median fallback.
  \code{FALSE} skips those repeated operations for a trusted prepared layout and
  retains active original-ComponentGeneblock order. Genotype checks, reflection, expression,
  weight repair, pruning and component-count checks still occur. This argument
  does not infer or convert a different genotype encoding.}
}
\details{
When every permitted model activates every component block, the prepared
layout stores one parameter map and the decoder skips the expression ranking.
A fixed count with competing blocks still uses the expression genes.

\strong{This input encoding differs from \code{expressPhenotype_GA}.}
GA stores physical parameters directly, with all weights first. Xega uses
expression scores for optional ComponentGeneblocks, weight scores, and free-parameter
coordinates in \code{[0,1]}. A coordinate \eqn{g} maps to
\eqn{L+g(U-L)} for linearly encoded parameters. Spreads are interpolated between
log bounds and exponentiated. Fixed parameters have no free gene and retain
their prepared physical value. A vector must be decoded with its matching
layout; identical numbers need not describe the same model in GA and Xega.

Required ComponentGeneblocks form the first \code{NrRequiredComponentGeneblocks} positions. Optional expression
scores of at least \code{0.5} propose active ComponentGeneblocks; descending scores enforce
pre-pruning component-count limits. Weights are repaired jointly to sum to one,
with the same \code{WeightFloor} for all active components. Lambda does not
change expression or weight repair. This decoder does not remove small weights;
\code{SelectMixtureXega} tests optional removals by BIC after evolution
when \code{Search="DE_GAfitness"}.
% STANDARDIZE REPAIR: use one numerical weight kernel without sharing genotype interpretation.
Repair uses the same native numerical kernel as the GA chromosome/population
repairs. Only offered weight scores, active floors and upper bounds of one
are passed to the weights-only entry point. Xega coordinates are still reflected,
not clipped as physical GA parameters. Active-bound feasibility is checked at
the native boundary; a malformed layout raises an error rather than continuing
with invalid weights. No random numbers are drawn during repair.

The prepared layout supplies \code{DisTypes}, \code{NrRequiredComponentGeneblocks},
\code{MinComponents}, \code{MaxComponents}, \code{WeightFloor},
\code{GenotypeLength}, \code{ExpressionGenes}, \code{WeightGenes},
\code{ParameterGenes}, \code{FreeParameters}, \code{ParameterComponentGeneblockIndices},
\code{ParameterLowerBounds}, \code{ParameterUpperBounds},
\code{InterpolationLower}, \code{InterpolationUpper}, \code{SpreadGenes},
\code{Families} and \code{ModelIDs}. \code{Environment$Lambda} records the fitness coefficient but does not affect decoding. The public decoder does
not rebuild or fully validate this prepared layout on each call.

\code{KeptComponentGeneblockIndices} maps the returned, possibly pruned/sorted components to
original genotype ComponentGeneblocks. It has the same meaning as the field of that name in
\code{expressPhenotype_GA}. Raw genotype coordinates and \code{RawWeights} are never
sorted with the model. The previous private name \code{.expressPhenotype} is
retired; the implementation now lives in its own R source file.
}
\value{
A list containing:
\describe{
  \item{DistParams}{\code{[1:k]} List of k active physical components, ordered by mode when checked
  and valid, otherwise in active-ComponentGeneblock order. Consult \code{Valid} before use.}
  \item{KeptComponentGeneblockIndices}{\code{[1:k]} Original ComponentGeneblock indices aligned with \code{DistParams}.}
  \item{RawWeights}{\code{[1:NrComponentGeneblocks]} Weights of all blocks after repair. Silent ComponentGeneblocks have zero weight.}
  \item{PrunedComponentGeneblockIndices}{Empty for this decoder; final BIC removals are recorded in the fit's Pruning field.}
  \item{Valid}{Whether the expressed mixture passes the decoder's numerical and
  component-limit checks, and optional output validation/ordering.}
  \item{ModelID}{Diagnostic composition identifier, or zero for an invalid model.}
  \item{NrParameters}{Active free distribution parameters plus free weights;
  used for reporting, not a BIC selection step.}
}
Malformed genotypes raise an error. A numerically losing or over-pruned
phenotype can return \code{Valid=FALSE}; the fitness callback rejects it.
}
\seealso{\code{\link{ComponentGeneblock}}, \code{\link{expressPhenotype_GA}}, \code{\link{SelectMixtureXega}},
\code{\link{DistParams}}}
\examples{
\dontrun{
# Run once, then replay the winner without repeating optimization.
set.seed(42)
x = c(rnorm(60, -2, 1), rnorm(60, 2, 1))
Fit = SelectMixtureXega(x, OptionalDisTypes = c("n", "n"),
  MinComponents = 1, MaxComponents = 2, PopulationSize = 20,
  NrIslands = 1, nrCores = 1, Generations = 2, MigrationIter = 2,
  Verbose = 0, Seed = 42)
p = expressPhenotype_Xega(Fit$Genotype, Fit$GenotypeLayout)
p$DistParams
p$KeptComponentGeneblockIndices
if(!isTRUE(all.equal(p$DistParams, Fit$DistParams))) warning("Replay differs")
}
}
\keyword{models}
