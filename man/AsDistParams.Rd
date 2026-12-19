\name{AsDistParams}
\alias{AsDistParams}
\title{Convert a legacy AdaptLGT model}
\description{Convert a legacy AdaptLGT model.}
\usage{
AsDistParams(DisTypes, Params, Weights, Sort=TRUE)
}
\arguments{
  \item{DisTypes}{Character vector of requested distribution types, including repeated copies. This is a type-only search/initialization specification, not a fitted model. Fixed optimizer ComponentGeneblock order is retained internally.}
  \item{Params}{Legacy positional physical-parameter vectors, accepted only by \code{AsDistParams}: n/lnls/lnrs use (mean, SD), t uses (df, location, scale), tn uses (df, noncentrality, scale).}
  \item{Weights}{Numeric vector with one weight per component. In \code{DensityOverlap4Mixture}, this is only used with an already supplied PDF matrix, not as a second model representation.}
  \item{Sort}{Logical. Sort by component mode with median fallback. Internal optimizer conversion may retain ComponentGeneblock order.}
}
\value{Canonical DistParams, sorted unless Sort is FALSE. tn receives fixed Location=0, not an additional fitted parameter.}
\details{The model representation is a plain list of named numeric vectors; repeated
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
\author{AdaptLGT authors; named-component interface implementation, 2026.}
\examples{
DistParams = list(
  n = c(Weight = 0.4, Location = -2, Spread = 1),
  n = c(Weight = 0.6, Location = 3, Spread = 2)
)
DistParams = AsDistParams(c("n", "t"),
  list(c(-2, 1), c(8, 3, 2)), c(0.4, 0.6))
}
\keyword{models}
