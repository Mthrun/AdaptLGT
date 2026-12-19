\name{CreateDefaultConfig}
\alias{CreateDefaultConfig}
\title{Create default configuration}
\description{Creates a default configuration for a mixture model, composed of Log-normal, Gaussian or t location-sclae distribution types. The configuration contains a default parametrization and parameter bounds partially estimated from the data.}
\usage{
CreateDefaultConfig(Data, DisTypes=NULL, DistParams=NULL)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DisTypes}{Character vector of requested distribution types, including repeated copies. This is a type-only search/initialization specification, not a fitted model. Fixed optimizer ComponentGeneblock order is retained internally.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
}
\value{List with \code{DistParams}, \code{LowerBounds}, and \code{UpperBounds}. All three use the same component order. Weight is the first named field in each numeric vector.}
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
\examples{
DistParams = list(
  n = c(Weight = 0.4, Location = -2, Spread = 1),
  n = c(Weight = 0.6, Location = 3, Spread = 2)
)
x = seq(-5, 8, length.out = 100)
Config = CreateDefaultConfig(x, DistParams = DistParams)
}
\keyword{models}
