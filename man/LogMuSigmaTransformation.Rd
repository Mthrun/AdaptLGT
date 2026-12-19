\name{LogMuSigmaTransformation}
\alias{LogMuSigmaTransformation}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Logarithmic scale Mu and Sigma transformation
}
\description{
Calculates mean und sigma on the normal scale from mean and sigma on the logarithmic scale.
}
\usage{
LogMuSigmaTransformation(M, S)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{M}{
Mu on logarithmic scale, similar to input for \code{\link{dlnorm}}
}
  \item{S}{
Sigma on logarithmic scale, smiliar to input for \code{\link{dlnorm}}
}
}

\value{
Vector [1:2] with first entry

Mean value of a LogNormal distribution

and second entry

Sigma (standardeviation) value on the normal scale
}

\author{
Luca Brinkmann
}

\examples{
  MeanSigma = LogMuSigmaTransformation(1.5, 2)
}

\keyword{Log-Normal}

