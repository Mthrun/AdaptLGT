\name{fitnessMixture}
\alias{fitnessMixture}
\title{Internal shared fitness of an already decoded mixture}
\description{Calculate the fitness of a decoded mixture for GA and Xega.
Use histogram inputs for \code{"chisquare"} and density inputs for \code{"mae"} or \code{"rmse"}.}
\usage{
fitnessMixture(DistParams, FitnessFunction, Rho, Lambda, NrComponentGeneblocks,
    breaks, observedBins, N, kernels, paretoDensity)
}
\arguments{
  \item{DistParams}{\code{[1:k]} List of k decoded physical components in active chromosome block order.}
  \item{FitnessFunction}{\code{"chisquare"} uses modified chi-square error on b bins.
  \code{"mae"} and \code{"rmse"} use mean absolute and root mean squared density error, respectively.}
  \item{Rho}{Weight of the maximum overlap error in [0,1].}
  \item{Lambda}{Weight of the combined overlap error in [0,1]. Positive Lambda takes precedence.}
  \item{NrComponentGeneblocks}{Number of chromosome blocks before expression or component removal.}
  \item{breaks}{Required for \code{"chisquare"}. \code{[1:(b+1)]} Prepared bin edges.}
  \item{observedBins}{Required for \code{"chisquare"}. \code{[1:b]} Prepared counts in bin order.}
  \item{N}{Required for \code{"chisquare"}. Effective sample size including any PDE count offset.}
  \item{kernels}{Required for \code{"mae"} and \code{"rmse"}. \code{[1:g]} Prepared grid points.}
  \item{paretoDensity}{Required for \code{"mae"} and \code{"rmse"}. \code{[1:g]} Density at the same grid points.}
}
\details{
Supply the inputs for the selected error. Omit the other group.
For \code{"mae"} and \code{"rmse"}, pass \code{kernels} and \code{paretoDensity} by name
when you omit the histogram inputs. A missing, empty or \code{NULL} input in the selected group causes an error.
This private helper does not interpret a genotype, repair parameters, prune,
normalize weights or sort components. Those operations belong to the caller.
The PDF and bin functions use \code{Validate=FALSE} on valid
canonical input; their numerical checks remain active. The column order and
weights must remain aligned. Public numerical evaluators retain their safe defaults.

For a full pool larger than one ComponentGeneblock, positive Rho or Lambda enables overlap.
Rho weights the maximum component overlap error.
Lambda weights the mean of the maximum and mean component overlap errors.
Positive Lambda with exactly one surviving component in a multi-ComponentGeneblock pool
retains error 10000. A genuine one-ComponentGeneblock pool bypasses the overlap branch.
The modified chi-square error uses the squared difference of observed and expected
counts. Differences smaller than two contribute zero. Divide each squared
difference by the expected count or one, whichever is larger. Divide the sum
by the effective sample size.
MAE is the mean absolute density difference. RMSE is the square root of the
mean squared density difference.
Invalid method/configuration errors propagate. No random numbers are drawn.
}
\value{One scalar fitness (negative error) for maximization. Empty/nonfinite weights
or a nonfinite final error give \code{-Inf}.}
\seealso{\code{\link{expressPhenotype_GA}}, \code{\link{expressPhenotype_Xega}}}
\keyword{internal}
