\name{CDF4Mixture}
\alias{CDF4Mixture}
\title{CDF of a mixture model}
\description{Calculates the cumulative distribution function for a mixture model composed of Gaussians, Log-normal or t distributions.}
\usage{
CDF4Mixture(Data, DistParams, Validate = TRUE)
}
\arguments{
  \item{Data}{\code{[1:N]} Numeric evaluation positions.}
  \item{DistParams}{\code{[1:k]} Named list of numeric component vectors. Use these family codes as list names. Codes may repeat.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Validate}{(Optional) Logical; default \code{TRUE} validates and orders components. \code{FALSE} skips both for an already valid canonical model and retains its input order. Numerical distribution checks remain active.}
}
\value{List: \code{CDFsComponents} (weighted component CDF matrix \code{[1:N,1:k]}),
\code{CDFmixture} \code{[1:N]}, sorted \code{DistParams} \code{[1:k]} and \code{ComponentOrder} \code{[1:k]}. With \code{Validate=FALSE}, the model and columns retain input order and \code{ComponentOrder} is the identity permutation.}
\details{CDF and bin-probability evaluation share a native accumulation kernel. The
weighted component-CDF matrix is still returned, with one column per component.
The common n/t/lnls/lnrs families use R's distribution routines directly;
noncentral t and optional sn use the existing component evaluator to preserve
its numerical and warning behavior. No distribution approximation or renormalization
is introduced. The native routine does not draw random numbers.

The model representation is a plain list of named numeric vectors; repeated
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
DistParams = list(
  n = c(Weight = 0.4, Location = -2, Spread = 1),
  n = c(Weight = 0.6, Location = 3, Spread = 2)
)
x = seq(-5, 8, length.out = 100)
V = CDF4Mixture(x, DistParams)
}
\keyword{models}
