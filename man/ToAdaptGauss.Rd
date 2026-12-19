\name{ToAdaptGauss}
\alias{ToAdaptGauss}
\title{Convert an all-Gaussian model to AdaptGauss arguments}
\description{Convert an all-Gaussian model to AdaptGauss arguments.}
\usage{
ToAdaptGauss(DistParams)
}
\arguments{
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
}
\value{List with \code{Means}, \code{SDs}, and \code{Weights}, suitable for the corresponding AdaptGauss arguments. This is NOT a new fitted AdaptGauss object and does not invent RMS or boundaries.}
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
GMM = ToAdaptGauss(DistParams)
# Explicit optional GUI call:
\dontrun{
AdaptGauss::AdaptGauss(Data = rnorm(100), Means = GMM$Means,
                      SDs = GMM$SDs, Weights = GMM$Weights)
}
}
\keyword{models}
