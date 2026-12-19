\name{checkStartConfig}
\alias{checkStartConfig}
\title{Check start config for validity}
\description{Checks if values given in start config are valid}
\usage{
checkStartConfig(Config, Data, Sort=TRUE)
}
\arguments{
  \item{Config}{Configuration containing \code{DistParams} and optional component-aligned \code{LowerBounds}/\code{UpperBounds}. Old triples must first be converted with \code{AsDistParams}.}
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{Sort}{Logical. Sort by component mode with median fallback. Internal optimizer conversion may retain ComponentGeneblock order.}
}
\value{Validated configuration. Missing bounds are filled. When Sort is TRUE, model, bounds, and supplied KeptComponentGeneblockIndices/IsRequiredComponentGeneblock/ComponentGeneblockIDs are reordered together.}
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
