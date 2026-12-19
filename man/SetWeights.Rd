\name{SetWeights}
\alias{SetWeights}
\title{Replace mixture weights}
\description{Replace mixture weights.}
\usage{
SetWeights(DistParams, Weights, Normalize=FALSE)
}
\arguments{
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Weights}{Numeric vector with one weight per component. In \code{DensityOverlap4Mixture}, this is only used with an already supplied PDF matrix, not as a second model representation.}
  \item{Normalize}{Logical. Normalize a positive weight total when TRUE; otherwise keep the supplied weights.}
}
\value{Component list in unchanged order, with the replacement Weight first in every vector.}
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
DistParams = SetWeights(DistParams, c(0.3, 0.7))
}
\keyword{models}
