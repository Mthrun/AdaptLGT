\name{InformationCriterion4Mixture}
\alias{InformationCriterion4Mixture}
\title{Information Criterion for mixture model}
\description{Calculates the AIC and BIC for a given mixture model}
\usage{
InformationCriterion4Mixture(Data, DistParams, NrParameters=NULL)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{NrParameters}{Optional total number of free parameters for a constrained fit, including free
mixture weights. Must be a finite non-negative integer. If NULL, all component
parameters and k-1 free weights are counted. A fitted value of 0 or 1 does not
by itself imply that a parameter was fixed.}
}
\value{List with
\item{K}{Number of parameters of the mixture model}
\item{AIC}{Value of the Akaike Information Criterion}
\item{BIC}{Value of the Bayesian Information Criterion}
\item{LogLikelihood}{LogLikelihood value}}
\details{The model representation is a plain list of named numeric vectors; repeated
list names identify repeated distribution families, not unique component IDs.
Weight is always the first field. Physical parameters are accessed by name,
never inferred from a vector position. See \link{DistParams} for family meanings.

Mixture-evaluation and fitted-model outputs use increasing individual component
mode. GetWeights and SetWeights preserve the current component order;
ValidateDistParams canonicalizes fields without sorting components. If mode evaluation fails, the component median is used. If both fail, the
operation reports an error instead of inventing a position. Equal keys retain
input order. This orders individual components, not modes of the combined mixture.

Optimizer genotypes retain fixed coordinate identities. Their bounds and ComponentGeneblock
metadata are permuted only when constructing an expressed/output model.
}
\author{Luca Brinkmann}
\keyword{models}
