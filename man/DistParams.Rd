\name{DistParams}
\alias{DistParams}
\title{Canonical distribution-component parameters}
\description{A single component-wise representation used throughout AdaptLGT model APIs.}
\details{
DistParams is a plain list. Its element names are distribution labels and may
repeat. Each component is a numeric vector with unique named fields. Canonical
field order is Weight, Location, Spread, then applicable extra fields.
\describe{
\item{n}{Weight, Location, Spread. Location is the mean; Spread is the SD.}
\item{lnls, lnrs}{Weight, Location, Spread. Original-scale mean and SD in the
package's existing reflected/shifted log-normal parameterization, NOT meanlog/sdlog.}
\item{t}{Weight, Location, Spread, DegreesOfFreedom. Spread is the t scale, not
in general its standard deviation.}
\item{tn}{Weight, Location, Spread, DegreesOfFreedom, Noncentrality. Location is
fixed at zero (filled if omitted), preserving the existing three-free-coordinate
parameterization. Noncentrality must not be relabeled Location.}
\item{sn}{Weight, Location, Spread, Shape. The pre-existing optional skew-normal
family uses package sn; it is not included in the DE search's supported pool.}
}
Component order is increasing MODE, with MEDIAN fallback on numerical failure.
An error is raised when both fail; equal keys retain their original relative order.
Use \code{DistParams[[i]][["Spread"]]} instead of positional physical-parameter
access. Use \code{names(DistParams)[i]} for the family, not \code{DistParams$n}:
family names are not unique identifiers.

Bounds use \code{LowerBounds} and \code{UpperBounds}, each with the same component
order and numeric field names. Bounds may include zero spreads or weights and
need not sum to one. NEVER independently mode-sort a bounds list. Obtain a
permutation from OrderDistParams on the model and apply it to every aligned list.

Validation permits temporary nonnormalized weights for GUI edits and weighted
density calculations. Quantile inversion and AdaptGauss export require sum one;
random generation normalizes the categorical probabilities. SetWeights with
Normalize=TRUE performs an explicit normalization.

The optimizer's fixed genotype ComponentGeneblocks are a separate encoding.
\code{KeptComponentGeneblockIndices} maps an expressed, sorted component back to its original
ComponentGeneblock in both \code{expressPhenotype_GA} and \code{expressPhenotype_Xega}.
The former mapping aliases are replaced by one ComponentGeneblock index field.
GA uses physical-valued chromosomes; Xega uses normalized coordinates and
expression genes. Their genotypes are not interchangeable.
Changing the display order does not change which required components are protected.
}
\seealso{\code{\link{ComponentGeneblock}}, \link{ValidateDistParams}, \link{SortDistParams}, \link{OrderDistParams},
\link{GetWeights}, \link{SetWeights}, \link{AsDistParams}, \link{ToAdaptGauss}.}
\examples{
DistParams = list(n = c(Weight=0.4, Location=-2, Spread=1),
                  t = c(Weight=0.6, Location=3, Spread=2, DegreesOfFreedom=8))
DistParams = SortDistParams(DistParams)
GetWeights(DistParams)
DistParams[[2]][["DegreesOfFreedom"]]
}
\keyword{models}
