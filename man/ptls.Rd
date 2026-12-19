\name{ptls}
\alias{ptls}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Cumulative distribution function for t location-scale distribution
}
\description{
Cumulative distribution function for t location-scale distribution
}
\usage{
ptls(q, df, mu=0, sigma=1, np = 0)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{q}{
  [1:k] vector of values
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
}

\value{
Vector of probabilites according to the cumulative distribution function
}

\details{
\deqn{F_Y(y) = F_X\left(\frac{y - \mu}{\sigma}\right)}

with \eqn{F_X} being the cumulative distribution function of the t distribution, \eqn{f_Y(y)} the cumulative distribution function of the t location-scale distribution , \eqn{\mu} the location and \eqn{\sigma} the scale parameter.
}
\author{
Luca Brinkmann
}
