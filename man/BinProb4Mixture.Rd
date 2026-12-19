\name{BinProb4Mixture}
\alias{BinProb4Mixture}
\title{Bin probabilities for a mixture}
\description{Calculates the probabilities of bins according to the distribution function of the mixture model composed of Log-normal, Gaussians or t distributions}
\usage{
BinProb4Mixture(DistParams, Breaks, LimitsAreFinite=TRUE,
                  Validate=TRUE, ReturnComponents=FALSE)
}
\arguments{
  \item{DistParams}{\code{[1:k]} Named list of numeric component vectors. Use these family codes as list names. Codes may repeat.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Breaks}{\code{[1:p]} Numeric vector of p bin edges.}
  \item{LimitsAreFinite}{(Optional) Logical, default \code{TRUE}: use adjacent supplied breaks (at least two). \code{FALSE} adds lower and upper tails with mixture CDF endpoints 0 and 1.}
  \item{Validate}{(Optional) Logical; default \code{TRUE} validates and orders components. \code{FALSE} skips both for an already valid canonical model, retaining input ComponentGeneblock order.}
  \item{ReturnComponents}{(Optional) Logical, default \code{FALSE}: return the original numeric vector. \code{TRUE} additionally returns the weighted component-bin matrix and aligned model, as described below.}
}
\value{By default a numeric vector of bin probabilities \code{[1:(p-1)]} of length \code{length(Breaks)-1}, or
\code{[1:(p+1)]} of length \code{length(Breaks)+1} when \code{LimitsAreFinite=FALSE}. With
\code{ReturnComponents=TRUE}, a list with \code{BinProbabilities} (the same vector),
\code{BinProbComponents} (a weighted matrix \code{[1:b,1:k]} with one row per returned probability and one column per component, never simplified
for one component), and \code{DistParams} \code{[1:k]} (the model in matching column order).}
\details{The shared native CDF evaluator differences component values directly into
the requested bin matrix. It does not allocate a full component-CDF matrix first.
Mixture probabilities are differences of the accumulated mixture CDF, preserving
the existing arithmetic order, not sums of separately differenced columns.
Weights are applied before differencing, exactly as in \code{diff(CDFsComponents)}.
With implicit tails, component CDF endpoints are 0 and that component's weight;
the mixture endpoints retain the original 0/1 convention. Consequently, column
sums agree with the mixture for normalized weights (up to roundoff); the function
does not normalize weights itself. No clipping of bin probabilities is introduced.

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
BinProb4Mixture(DistParams, Breaks = c(-Inf, 0, Inf), LimitsAreFinite = TRUE)
}
\keyword{models}
