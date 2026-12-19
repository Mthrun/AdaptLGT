\name{LogLikelihood4Mixture}
\alias{LogLikelihood4Mixture}
\title{Log likelihood for mixture model}
\description{Log likelihood value of a mixture model, composed of Log-normal, Gaussian or t distribution types.}
\usage{
LogLikelihood4Mixture(Data, DistParams)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
}
\value{Sum of the available log densities. See the limitation below.}
\details{This function computes ordinary densities before taking logarithms.
It omits missing and nonpositive densities from the sum. This also omits a
positive density that rounds to zero through numerical underflow. For example,
with observations 0 and 40 from a standard normal model, only the observation
at 0 contributes. The result is approximately -0.919 instead of -801.838.
The function can therefore report a finite value even when an observation
lies outside the support of the model.

The model representation is a plain list of named numeric vectors; repeated
list names identify repeated distribution families, not unique component IDs.
Weight is always the first field. Physical parameters are accessed by name,
never inferred from a vector position. See \link{DistParams} for family meanings.

Mixture-evaluation and fitted-model outputs use increasing individual component
mode. GetWeights and SetWeights preserve the current component order;
ValidateDistParams canonicalizes fields without sorting components. If mode evaluation fails, the component median is used. If both fail, the
operation reports an error instead of inventing a position. Equal keys retain
input order. This orders individual components, not modes of the combined mixture.

Optimizer genotypes retain fixed coordinate identities. Their bounds and slot
metadata are permuted only when constructing an expressed/output model.
}
\author{Luca Brinkmann}
\keyword{models}
