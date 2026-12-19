\name{MeanSigmaTransformation}
\alias{MeanSigmaTransformation}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Mean and Sigma transformation
}
\description{
Calculates mu und sigma on the logarithmic scale from mean and sigma on the normal scale.
}
\usage{
MeanSigmaTransformation(M, S)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{M}{
Mean value of a LogNormal distribution
}
  \item{S}{
Sigma (standardeviation) value on the normal scale
}
}

\value{
Vector [1:2] with first entry

Mu on logarithmic scale, similar to input for \code{\link{dlnorm}}

and second entry

Sigma on logarithmic scale, smiliar to input for \code{\link{dlnorm}}

}

\author{
Luca Brinkmnn
}

\examples{
muSigLog = MeanSigmaTransformation(1.5, 3)
}

\keyword{Log-Normal}
