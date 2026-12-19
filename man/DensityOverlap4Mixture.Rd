\name{DensityOverlap4Mixture}
\alias{DensityOverlap4Mixture}
\title{Estimating the overlap of component densities in a mixture model}
\description{Calculate the overlap error of weighted mixture components.
Supply both \code{Data} and \code{DistParams}, or supply a weighted matrix as \code{PDFs}.}
\usage{
DensityOverlap4Mixture(Data, DistParams, PDFs = NULL, Total = FALSE, Weights = NULL)
}
\arguments{
  \item{Data}{\code{[1:N]} Numeric observations for the Pareto density grid.
  Required if \code{PDFs} is \code{NULL}.}
  \item{DistParams}{\code{[1:k]} Named list of numeric component vectors.
  Required if \code{PDFs} is \code{NULL}. Use these family codes as list names. Codes may repeat.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t),
  \code{"sn"} (skew-normal, requires package \pkg{sn}). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{PDFs}{\code{[1:g,1:k]} Alternative input. Supply a matrix of weighted component
  densities or bin probabilities for k components at g positions or bins.
  With \code{NULL} (default), the function calculates the matrix from \code{Data} and \code{DistParams}.}
  \item{Total}{(Optional) FALSE (default) returns the maximum component overlap error. TRUE returns the mean of the maximum and mean component overlap errors.}
  \item{Weights}{(Optional) \code{[1:k]} Numeric weights in column order for an external matrix.
  Only the vector length is used. With \code{NULL} (default), the column count gives the number of components.
  The columns of \code{PDFs} must already include the weights.}
}
\value{One numeric overlap error. Fewer than two components give zero. For each component, sum the smaller of its weighted density and the largest competing weighted density at each position. Divide this sum by the total weighted density of the component.}
\details{With \code{PDFs}, you can omit \code{Data} and \code{DistParams} or set them to \code{NULL}.
The function uses the supplied matrix directly. If you also supply \code{DistParams},
its weights take precedence over \code{Weights}.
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
\examples{
Data = qnorm(ppoints(100))
Model = list(n = c(Weight = 0.5, Location = -1, Spread = 0.5),
             n = c(Weight = 0.5, Location =  1, Spread = 0.5))
DensityOverlap4Mixture(Data, Model)

Grid = DataVisualizations::ParetoDensityEstimation(Data)$kernels
Parts = PDF4Mixture(Grid, Model)$PDF
DensityOverlap4Mixture(PDFs = Parts)
}
\author{Luca Brinkmann}
\keyword{models}
