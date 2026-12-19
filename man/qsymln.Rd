\name{qsymln}
\alias{qsymln}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Quantile of a special case of the Log-Normal distribution
}
\description{
Calculates the quantiles of a special case of the Log-Normal distribution, which can be mirrored on the y-axis
}
\usage{
qsymln(p, mean, sigma, leftSkewed = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{p}{
[1:n] numeric vector of probabilities
}
  \item{mean}{
Mean of the Log-Normal distribution. If mean < 0, then the Log-Normal is mirrored on the y axis
}
  \item{sigma}{
Sigma in normal scale of the Log-Normal distribution
}
  \item{leftSkewed}{
Boolean indicating if left skewed (mirrored) log-normal should be used
}
}

\value{
[1:n] numeric vector of quantiles
}

\author{
Luca Brinkmann
}
