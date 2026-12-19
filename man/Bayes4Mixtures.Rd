\name{Bayes4Mixtures}
\alias{Bayes4Mixtures}
\title{Bayes Theorem for mixture models}
\description{Calculates posteriori values for the given data and mixture model}
\usage{
Bayes4Mixtures(Data, DistParams, PlotIt=FALSE, CorrectBorders=FALSE, Color=NULL,
    xlab='Data', lwd=4)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{PlotIt}{(Optional) If \code{TRUE} the posteriori value will be plotted against the data. Default is \code{FALSE}}
  \item{CorrectBorders}{(Optional) If \code{TRUE}, the values left of the smallest mode, will be assigned to the distribution with the smallest mode. Similarly the values right of the biggest mode will be assigned to the distribution with the highest mode. Note: CorrectBorders is only implemented for mixture distributions containing gaussian and t-location-scale distributions. Default is \code{FALSE}}
  \item{Color}{(Optional) [1:k] vector of colors}
  \item{xlab}{(Optional) x-axis description if posterioris are plotted}
  \item{lwd}{(Optional) Integer, line thickness of posterioris if plotted}
}
\value{List with posterior matrix \code{Posteriors}, \code{Evidence}, unweighted \code{Likelihoods}, and \code{DistParams} defining the component-column order.}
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
