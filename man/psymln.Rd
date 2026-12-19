\name{psymln}
\alias{psymln}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Cumulative distribution function of a special case of a Log-Normal distribution
}
\description{
Cumulative distribution function for a special case of the Log-Normal distribution, which can be mirrored on the y-axis.
}
\usage{
psymln(q, mean, sigma, leftSkewed = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{q}{
[1:n] numeric vector of data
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
[1:n] vector of probabilites according to the cumulative distribution function

}

\author{
Luca Brinkmann
}

