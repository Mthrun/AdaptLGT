\name{rsymln}
\alias{rsymln}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Generate random sample of a special case of the Log-Normal distribution
}
\description{
Generates a random sample of a special case of the Log-Normal distribution, which can be mirrored on the y-axis.
}
\usage{
rsymln(n, mean, sigma, leftSkewed = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{n}{
Number of points to gnerate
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
[1:n] numeric vector of random samples
}

\author{
Luca Brinkmann
}

