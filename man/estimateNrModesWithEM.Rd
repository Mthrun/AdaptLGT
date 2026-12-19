\name{estimateNrModesWithEM}
\alias{estimateNrModesWithEM}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Estimate number of modes with EM
}
\description{
Heuristic to estimate number of modes in data with a GMM using the KMeans, the EM algorithm and BIC for model selection.
}
\usage{
estimateNrModesWithEM(Data, maxNrComponents = 7)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Data}{
[1:n] numeric vector of data
}
  \item{maxNrComponents}{
(Optional) Maximum number of modes estimated with EM
}
}
\details{
Only for internal usage as a faster mode estimator on app start up, in comparison to the GA.
}
\value{
Number of Modes for the GMM with the lowest BIC
}

\author{
Luca Brinkmann
}

\seealso{
\code{\link{AdaptGauss}}
}
