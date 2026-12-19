\name{ChiSquareTest4Mixture}
\alias{ChiSquareTest4Mixture}
\title{Chi-square test of goodness of fit for mixture models}
\description{Calculates and visualizes the Chi-square goodness of fit test for mixture models, composed of Log-normal, Gaussian and t distribution types.}
\usage{
ChiSquareTest4Mixture(Data, DistParams, PlotIt=0, UpperLimit=max(Data,na.rm=TRUE),
    VarName='Data', MonteCarlo=TRUE, BinningMethod, NoRepetitions)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{PlotIt}{(Optional) boolean, indicating if details of the test should be plotted}
  \item{UpperLimit}{(Optional) upper limit of data, which should be used}
  \item{VarName}{(Optional) variable name used in plot, if PlotIt=TRUE}
  \item{MonteCarlo}{(Optional) boolean, indicating if the theoretical Chi-Square distribution should be used (FALSE), or if the distribution of the test statistic should be estimated through a Monte-Carlo simulation (TRUE)}
  \item{BinningMethod}{(Optional) the type of binning method used to bin the data for the test, options are:

1 - Equal sized binning

2 - Equal expected counts binning}
  \item{NoRepetitions}{(Optional) Number of iterations used for Monte-Carlo simulation, if MonteCarlo=TRUE}
}
\value{List with
\item{Pvalue }{P-value of the test}
\item{BinCenters }{Vector of the bin centers}
\item{ObsNrInBin }{Vector of the observed data samples per bin}
\item{ExpectedNrInBin }{Vector of the expected data per bin}
\item{Chi2Value }{Chi-square value of the test}}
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
