\name{PDF4Mixture}
\alias{PDF4Mixture}
\title{PDF for mixture model}
\description{Calculates the probability density function of a mixture model composed of Gaussians, Log-normal or t distributions.}
\usage{
PDF4Mixture(Data, DistParams, PlotIt=FALSE, log=FALSE, Validate=TRUE)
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
  \item{PlotIt}{(Optional) if TRUE, mixture PDF is plotted. Default is FALSE}
  \item{log}{(Optional) \code{TRUE} returns natural log densities. The default is \code{FALSE}.}
  \item{Validate}{(Optional) Logical, default \code{TRUE}. Validate and mode-order the component model. \code{FALSE} skips both operations and preserves input component order. Use it only for already canonical, numerically valid \code{DistParams}, such as candidates from the checked GA layout and repair path; it does not repair invalid input or normalize weights. Underlying numerical distribution checks remain active.}
}
\value{List: \code{PDFsComponents} (unweighted component matrix \code{[1:N,1:k]}), \code{PDF} (weighted component matrix \code{[1:N,1:k]}), \code{PDFmixture} \code{[1:N]} (mixture density, or its natural logarithm via log-sum-exp in log mode), \code{DistParams} \code{[1:k]} (sorted when \code{Validate=TRUE}), and \code{ComponentOrder} \code{[1:k]} (permutation of the input). All density fields are logarithmic when log is TRUE.}
\details{The model representation is a plain list of named numeric vectors; repeated
list names identify repeated distribution families, not unique component IDs.
Weight is always the first field. Physical parameters are accessed by name,
never inferred from a vector position. See \link{DistParams} for family meanings.

By default, mixture-evaluation and fitted-model outputs use increasing individual component
mode. GetWeights and SetWeights preserve the current component order;
ValidateDistParams canonicalizes fields without sorting components. If mode evaluation fails, the component median is used. If both fail, the
operation reports an error instead of inventing a position. Equal keys retain
input order. This orders individual components, not modes of the combined mixture.

The fast path with Validate=FALSE never changes the mathematical mixture formula.
With \code{Validate=FALSE}, no \code{ValidateDistParams}, \code{OrderDistParams}, or
\code{SortDistParams} call is made. The caller must already supply every required named
field, including the fixed \code{Location=0} for \code{tn}. Invalid inputs are not
guaranteed to give the same diagnostics as with validation enabled.
All component matrices and returned \code{DistParams} stay in the same input order;
\code{ComponentOrder} is \code{seq_along(DistParams)}. Mixture values are
unchanged mathematically, with possible floating-point summation differences.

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
V = PDF4Mixture(x, DistParams)
}
\keyword{models}
