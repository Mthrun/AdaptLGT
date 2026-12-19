\name{ClassifyByDecisionBoundaries}
\alias{ClassifyByDecisionBoundaries}
\title{Classify data by decision boundaries}
\description{Classifies a the points of a dataset according to the decision boundaries given by a mixture model, composed of Log-normal, Gaussian or t distribution types}
\usage{
ClassifyByDecisionBoundaries(Data, DecisionBoundaries=NULL, PlotIt=FALSE,
    DistParams=NULL)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DecisionBoundaries}{Increasing numeric decision boundaries. If NULL, derive them from DistParams.}
  \item{PlotIt}{(Optional) boolean indicating if a plot should be created. Default is FALSE.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
}
\value{[1:n] vector of class labels}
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
