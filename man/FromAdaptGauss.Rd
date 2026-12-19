\name{FromAdaptGauss}
\alias{FromAdaptGauss}
\title{Convert AdaptGauss parameters to named components}
\description{Convert AdaptGauss parameters to named components.}
\usage{
FromAdaptGauss(Model)
}
\arguments{
  \item{Model}{AdaptGauss-style list containing numeric vectors \code{Means}, \code{SDs}, and \code{Weights}.}
}
\value{Mode-sorted Gaussian DistParams. No fitting occurs.}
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
GMM = list(Means = c(-2, 3), SDs = c(1, 2), Weights = c(0.4, 0.6))
DistParams = FromAdaptGauss(GMM)
}
\keyword{models}
