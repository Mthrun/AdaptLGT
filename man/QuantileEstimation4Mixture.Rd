\name{QuantileEstimation4Mixture}
\alias{QuantileEstimation4Mixture}
\title{Quantile estimation for mixture distributions}
\description{Approximates the quantile function of the mixture distribution for given probability values}
\usage{
QuantileEstimation4Mixture(p, DistParams, Data)
}
\arguments{
  \item{p}{Numeric probabilities in [0, 1].}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
}
\value{\item{quantiles }{Vector with length of m, containing the quantiles for the probabilities in p}}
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
\author{Luca Brinkmann}
\keyword{models}
