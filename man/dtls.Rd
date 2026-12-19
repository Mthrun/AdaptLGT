\name{dtls}
\alias{dtls}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Density function for t location-scale distribution
}
\description{
Density function for t location-scale distribution
}
\usage{

dtls(x, df, mu=0, sigma=1, np = 0, log = FALSE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
[1:n] numeric vector of values, where the density is calculated
}
  \item{df}{
Degrees of freedom
}
  \item{mu}{
Location parameter
}
  \item{sigma}{
Scale parameter
}
  \item{np}{
Noncentrality parameter
}

  \item{log}{
Logical; if TRUE, return the t log density minus log(sigma).
Default is FALSE.
}
}
\details{
\deqn{f_Y(y) = \frac{1}{\sigma} f_X\left(\frac{y - \mu}{\sigma}\right)}

with \eqn{f_X} being the probabilty density function of the t distribution, \eqn{f_Y(y)} the probabilty density function of the t location-scale distribution , \eqn{\mu} the location and \eqn{\sigma} the scale parameter.
}

\value{

[1:n] density values, or natural-log densities if log is TRUE
}

\author{
Luca Brinkmann
}
