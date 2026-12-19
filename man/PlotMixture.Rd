\name{PlotMixture}
\alias{PlotMixture}
\title{Plot mixture model}
\description{Plot of mixture model}
\usage{
PlotMixture(Data, DistParams, Plotter="native", SingleColor='blue', MixtureColor='red',
    DataColor='black', SingleComponents=FALSE, axes=TRUE, xlab="", ylab="PDE",
    xlim=NULL, ylim=NULL, Title="FMM", showHist=FALSE, ParetoRad=NULL, ...)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Plotter}{(Optional) plotting package, either "native" or "plotly"}
  \item{SingleColor}{(Optional) color for line plot of all the single gaussians, default magenta}
  \item{MixtureColor}{(Optional)color of line lot for the mixture default red}
  \item{DataColor}{Optional,Color of line plot for the data, default black}
  \item{SingleComponents}{Optional, If TRUE, single gaussians are shown, default FALSE}
  \item{axes}{(Optional) default:TRUE with axis, see argument \code{axis} of \code{\link{plot}}}
  \item{xlab}{(Optional) see \code{\link{plot}}}
  \item{ylab}{(Optional) see \code{\link{plot}}}
  \item{xlim}{(Optional) see \code{\link{plot}}}
  \item{ylim}{(Optional) see \code{\link{plot}}}
  \item{Title}{(Optional) title of the plot. Default is "FMM"}
  \item{showHist}{(Optional) boolean, indicating if a histogram should be overlayed over the plot. Default \code{FALSE}}
  \item{ParetoRad}{(Optional) Precalculated Pareto Radius for Pareto density estimation}
  \item{\dots}{other plot arguments}
}
\value{List with:
\item{MyPlot }{Plotting object if plotter "plotly" was used, else NULL}
\item{xlim}{xlim value used in plot}
\item{ylim}{ylim value used in plot}}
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
