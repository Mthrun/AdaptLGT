\name{QQplot4Mixture}
\alias{QQplot4Mixture}
\title{QQ plot for mixture model}
\description{Plots a QQ-plot of a mixture model against the data}
\usage{
QQplot4Mixture(Data, DistParams, Method=1, Line=TRUE, PlotSymbol=20, col="red",
    xug=NULL, xog=NULL, LineWidth=2, PointWidth=0.8, PositiveData=FALSE, Type=8,
    NoQuantiles=10000, ylabel='Data', main='QQ-plot Data vs FMM', lwd=3, pch=20,
    xlabel='Finite Mixture Model', ...)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{Method}{1 (default) and 2 use a simulated mixture sample. Method 2
uses the robust calculation. Method 3 uses the fitted CDF and empirical
quantiles. It samples 100000 observations without replacement only when
more than 100000 finite observations are available.}
  \item{Line}{(Optional) default: TRUE=Regression Line is drawn}
  \item{PlotSymbol}{(Optional) plot symbol. Default is 20.}
  \item{col}{(Optional) color of regression line (only for Method = 2)}
  \item{xug}{(Optional) lower limit of the interval [xug, xog], in which a line will be interpolated}
  \item{xog}{(Optional) upper limit of the interval [xug, xog], in which a line will be interpolated}
  \item{LineWidth}{(Optional) width of regression line, if Line==TRUE}
  \item{PointWidth}{(Optional) width of points}
  \item{PositiveData}{If TRUE, retain only nonnegative simulated values in methods 1 and 2. Default FALSE.}
  \item{Type}{(Optional) integer: number of method used for computing the quantiles, see \code{\link{quantile}}}
  \item{NoQuantiles}{(Optional)  Integer: Number of quantiles to compute (only for Method = 2)}
  \item{ylabel}{(Optional) see \code{\link{plot}}}
  \item{main}{(Optional) see \code{\link{plot}}}
  \item{lwd}{(Optional) integer: graphic parameter - line width option (only for Method = 2)}
  \item{pch}{(Optional) integer: graphic parameter for points (only for Method = 2)}
  \item{xlabel}{(Optional) see \code{\link{plot}}}
  \item{\dots}{Note: xlab cannot be changed, other parameters see \code{\link{qqplot}}}
}
\value{Method 3 draws the plot without returning the coordinates. The sample-based methods return a list with
\item{x}{The x coordinates of the points that were plotted}

\item{y}{The original data vector, i.e., the corresponding y coordinates}}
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
