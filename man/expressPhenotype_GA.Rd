\name{expressPhenotype_GA}
\alias{expressPhenotype_GA}
\title{Decode a Physical-Valued GA Chromosome into a Mixture Phenotype}
\description{
Convert one chromosome used by \code{GA4Mixture} or \code{GA4MixtureIslands}
into canonical, named \code{DistParams}. Optionally prune components, normalize
retained weights, and validate/order the resulting physical model.
This function does not optimize a model or calculate its fitness.
}
\usage{
expressPhenotype_GA(DisTypes, x, minWeight = NULL, Validate = TRUE)
}
\arguments{
  \item{DisTypes}{\code{[1:k]} Character vector of families in original chromosome block order.
  Repeated codes identify separate components.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}).}
  \item{x}{\code{[1:d]} Numeric chromosome containing all \code{k=length(DisTypes)} weights
  first, followed by one physical-parameter block per component.
  The length d includes three genes per n, lnls or lnrs and four per t, tn or sn, counting weights. These are physical
  values, not Xega's normalized coordinates or expression genes.}
  \item{minWeight}{(Optional) \code{NULL} (default) keeps every ComponentGeneblock. Otherwise keep components with
  their input weight strictly greater than this cutoff, then normalize the
  retained weights. No components are protected from this GA-specific cutoff.}
  \item{Validate}{(Optional) Logical; \code{TRUE} (default) validates and orders the decoded
  model by component mode, with the existing median fallback. \code{FALSE}
  skips full model validation and ordering for internally checked chromosomes;
  pruning and weight normalization still occur. This flag does not determine
  which optimizer's encoding was supplied.}
}
\details{
The physical parameter order in each chromosome block is:
\describe{
  \item{\code{n}, \code{lnls}, \code{lnrs}}{\code{Location, Spread}.}
  \item{\code{t}}{\code{DegreesOfFreedom, Location, Spread}.}
  \item{\code{tn}}{\code{DegreesOfFreedom, Noncentrality, Spread}.
  The decoded model has fixed \code{Location=0}, with no corresponding gene.}
  \item{\code{sn}}{\code{Location, Spread, Shape}.}
}
The field order in public \code{DistParams} is canonical and may differ from the
chromosome block order. The raw chromosome is never modified or permuted.

\strong{The two decoders have different input contracts.}
\code{expressPhenotype_GA} reads physical coordinates with weights first.
\code{expressPhenotype_Xega} reads expression scores, weight scores and normalized
free-parameter coordinates using an explicit layout. Their input vectors are
not interchangeable, even if they happen to have the same length.

The returned \code{KeptComponentGeneblockIndices} refers to original ComponentGeneblocks, not to a new
\code{1:k} numbering after pruning. It follows exactly the same order as
\code{DistParams}, so callers can apply it to the original component bounds.
Both decoders use \code{KeptComponentGeneblockIndices} to map the components to chromosome blocks.
The previous function name \code{extractSolFromVec} is retired.
}
\value{
A list containing:
\describe{
  \item{DistParams}{\code{[1:r]} Named list of r retained components, mode-ordered when
  \code{Validate=TRUE}; otherwise in retained original-ComponentGeneblock order.}
  \item{KeptComponentGeneblockIndices}{\code{[1:r]} Original ComponentGeneblock indices aligned with \code{DistParams}.}
}
With \code{minWeight=NULL}, \code{r = k}. If no weight passes \code{minWeight}, the component list and both index vectors
are empty. This represents an empty candidate, not a valid fitted mixture.
}
\seealso{\code{\link{ComponentGeneblock}}, \code{\link{expressPhenotype_Xega}}, \code{\link{DistParams}},
\code{\link{GA4Mixture}}, \code{\link{SelectMixtureXega}}}
\examples{
# Two physical component blocks; the weights always come first.
x = c(0.7, 0.3, 8, 1.2, 7, -3, 0.8)
p = expressPhenotype_GA(c("n", "t"), x, Validate = FALSE)
p$DistParams
p$KeptComponentGeneblockIndices # 1, 2

p = expressPhenotype_GA(c("n", "t"), x)
p$KeptComponentGeneblockIndices # 2, 1: t at -3 precedes the Gaussian at 8

p = expressPhenotype_GA(c("n", "t"), x, minWeight = 0.4)
p$KeptComponentGeneblockIndices # only original ComponentGeneblock 1 survives; its weight is now 1
}
\keyword{models}
