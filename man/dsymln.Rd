\name{dsymln}
\alias{dsymln}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
PDF of a special case of the Log-Normal Distribution
}
\description{
Calculates a special case of a Log-Normal distribution, allowing mirrored Log-Normal distributions
}
\usage{

dsymln(x, mean, sigma, leftSkewed = FALSE, log = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
[1:n] numeric Vector of data
}
  \item{mean}{
Mean on the original scale. Its sign does not determine skew direction: the implementation shifts and/or reflects an underlying positive log-normal according to this mean and leftSkewed. A zero mean is replaced internally by .Machine$double.eps, as in the existing implementation.
}
  \item{sigma}{
Sigma in normal scale of the Log-Normal distribution
}
  \item{leftSkewed}{
Boolean indicating if left skewed (mirrored) log-normal should be used
}

  \item{log}{
Logical; if TRUE, return natural-log densities calculated directly by dlnorm.
Values outside the distribution support have log density \code{-Inf}.
}
}

\value{

[1:n] numeric vector of density values, or natural-log densities if log is TRUE

}

\author{
Luca Brinkmann
}
