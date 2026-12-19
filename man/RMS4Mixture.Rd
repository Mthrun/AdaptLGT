\name{RMS4Mixture}
\alias{RMS4Mixture}
\title{Root mean square error for mixture models}
\description{Root mean square error for mixture models composed of Log-normal, Gaussian and t distribution types.}
\usage{
RMS4Mixture(Data, DistParams, Kernels, ParetoDensity, ParetoRadius)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Kernels}{(Optional) numeric vector of kernels, where the pdf is estimated}
  \item{ParetoDensity}{(Optional) pre calculated Pareto density estimation}
  \item{ParetoRadius}{(Optional) pre-calculated Pareto radius}
}
\value{Root mean square error across the evaluation positions in \code{Kernels}.
Each position has equal weight. For \eqn{n} positions this equals the
Euclidean norm of the density differences divided by \eqn{\sqrt{n}}.}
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
\examples{
Model = list(n = c(Weight = 1, Location = 0, Spread = 1))
Kernels = c(-2, -1, 1, 2)
Reference = stats::dnorm(Kernels) + c(1, 0, 0, 0)
# One unit of error at one of four positions gives RMSE 0.5.
RMS4Mixture(Kernels, Model, Kernels, Reference, 1)
}
\keyword{models}
