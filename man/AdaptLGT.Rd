\name{AdaptLGT}
\alias{AdaptLGT}
\title{AdaptLGT shiny application}
\description{Starts AdaptLGT shiny application, with an interactive GUI for fitting mixture models
composed of Log-normal, Gaussian and t distribution types.}
\usage{
AdaptLGT(Data, DistParams=NULL, ParetoRadius=NaN, LowerBoundData=NaN,
    UpperBoundData=NaN, Config=NULL, HotStart="Xega", DisTypes=NULL)
}
\arguments{
  \item{Data}{\code{[1:N]} Numeric observations. The GUI removes nonfinite values.}
  \item{DistParams}{(Optional) \code{NULL} (default) or \code{[1:k]} named list of numeric component vectors. Use these family codes as list names. Codes may repeat.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{ParetoRadius}{(Optional) Positive Pareto radius. \code{NaN} (default) estimates it from the data.}
  \item{LowerBoundData}{(Optional) Inclusive lower observation limit. \code{NaN} (default) uses the sample minimum.}
  \item{UpperBoundData}{(Optional) Inclusive upper observation limit. \code{NaN} (default) uses the sample maximum.}
  \item{Config}{(Optional) \code{NULL} (default) or a configuration containing \code{DistParams} and optional component-aligned \code{LowerBounds}/\code{UpperBounds} \code{[1:k]}. Use only one of \code{Config}, \code{DisTypes} or \code{DistParams}. Old triples must first be converted with \code{AsDistParams}.}
  \item{HotStart}{(Optional) \code{"Xega"} (default) calls \code{\link{SelectMixtureXega}}
  with \code{Search="DE_NDO_withLocalSearch"} and \code{EarlyStop=TRUE}.
  This start requires \pkg{FCPS} 1.5.1 or later, \pkg{Ckmeans.1d.dp} and at least nine distinct values.
  \code{"Island+Regularization"} fits a component pool on GA islands.
  \code{"Regularization"} fits one pool and removes low-weight components.
  \code{"BIC"} selects the lowest BIC. \code{"BIC+OverlapError"} minimizes weighted BIC per observation plus the weighted maximum overlap error of the bin probabilities.
  \code{"None"} skips the initial fit. A supplied model or type-only request overrides this setting.
  The optimization button uses \code{\link{GA4Mixture}} for the displayed model.}
  \item{DisTypes}{(Optional) \code{NULL} (default) or a character vector \code{[1:k]} of requested families.
  Repeat codes to select multiple components of one family. Use this type-only request without \code{Config} or \code{DistParams}.
  The optimizer retains the component block order internally.
  \code{"n"} (normal or Gaussian),
  \code{"lnls"} (mirrored left-skewed log-normal),
  \code{"lnrs"} (right-skewed log-normal),
  \code{"t"} (location-scale Student t),
  \code{"tn"} (noncentral t).}
}
\value{The GUI returns a list when you close it.
The r final components in \code{DistParams} and the matching \code{LowerBounds} and \code{UpperBounds} each have shape \code{[1:r]}.
The result includes \code{ParetoRadius}, \code{RMS} and \code{BayesBoundaries} \code{[1:b]} for b decision boundaries, possibly empty.}
\details{The GUI reports \code{RMS} as the ratio of two root mean square
errors on the same grid. The reference is a single Gaussian with the sample
mean and standard deviation. Both errors use the same Pareto density estimate.
Use \code{\link{RMS4Mixture}} for the absolute error.

The histogram uses Freedman-Diaconis binning by default.
Choose risk-minimization cross-validation in the advanced settings.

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
\dontrun{
AdaptLGT(RandomMixture(DistParams), DistParams = DistParams)
}
}
\keyword{models}
