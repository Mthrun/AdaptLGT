\name{paramBounds}
\alias{paramBounds}
\title{Parameter Bounds}
\description{Calculate default parameter bounds from the data for Gaussian, Log-normal and t distribution}
\usage{
paramBounds(Data, DisTypes, StartConfig=NULL)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DisTypes}{Character vector of requested distribution types, including repeated copies. This is a type-only search/initialization specification, not a fitted model. Fixed optimizer ComponentGeneblock order is retained internally.}
  \item{StartConfig}{Optional list with \code{DistParams}, \code{LowerBounds}, and \code{UpperBounds}. Bounds have the same component order and named fields as the model, including Weight. See \link{CreateDefaultConfig}.}
}
\value{Named bound lists \code{LowerBounds}/\code{UpperBounds} in fixed ComponentGeneblock order, plus temporary \code{lowerBounds}/\code{upperBounds} numeric arrays in optimizer encoding order. Bounds are not probability distributions and must not be independently mode-sorted.}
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
