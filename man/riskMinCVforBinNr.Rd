\name{riskMinCVforBinNr}
\alias{riskMinCVforBinNr}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Risk minimization cross validation for optimal bin number
}
\description{
Calculates the bin number which minimizes the risk for the optimal bin number for a given data set with crossvalidation
}
\usage{
riskMinCVforBinNr(Data)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Data}{
[1:n] numeric vector of data
}
}
\details{
Minimizes:

\deqn{\hat{J}(h) = \frac{2}{(n-1)h} - \frac{n+1}{(n-1)h} \sum_{i=1}^{m} \hat{p}_i^2}
(for more details, see Wassermann, All of statistics, pp. 309-310)
}
\value{
List with
\item{risk}{Vector of risk values for the crossvalidation}
\item{nbins}{Vector of the number of bins, the cross validation was done for}
\item{h}{Vector of the bin widths, the cross validation was done for}
\item{mbest}{Number of bins with minimal risk}
\item{hbest}{Bin width with minimal risk}

}
\references{
Larry Wasserman; All of statistics; Springer, 2004, pp. 309-310
}
\author{
Luca Brinkmann
}

\keyword{Bin}
\keyword{Binning}
