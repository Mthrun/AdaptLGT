\name{PlotXegaConvergence}
\alias{PlotXegaConvergence}
\title{Plot the convergence of a Xega mixture search}
\description{
Plot four diagnostics from a completed \code{\link{SelectMixtureXega}} search.
The function uses stored populations and fitness records. It does not fit a model.
}
\usage{
PlotXegaConvergence(Fit)
}
\arguments{
  \item{Fit}{Result of \code{\link{SelectMixtureXega}} in either search mode.
  Supply the full result with \code{AllEpochs}, \code{PopulationHistory} and
  \code{GenotypeLayout$CandidateStructures}.}
}
\details{
Each start has its own generation axis. Panel A shows the best fitness on
each island. Open points show incoming fitness. Filled points show fitness
at the end of the epoch. A larger value indicates a better fit for the same
objective. Compare fitness only at the same value of Lambda.

Panel B counts distinct active family compositions across all islands.
Panel C counts individuals by their number of components. Both panels
include the initial population and each epoch boundary before migration.
They exclude individuals without a valid structure identifier.

Panel D subtracts the best incoming fitness across all islands from the
best final fitness in the same epoch. It excludes the effect of changing
Lambda, BIC removal and local refinement. It does not estimate a causal
effect of migration. For older results without \code{StartFitness}, the
function uses the preceding epoch in the same start if Lambda is unchanged.
Missing comparisons have value \code{NA} and no point.
}
\value{
The function draws four panels on the current graphics device and restores
the graphical parameters. It invisibly returns a list.
\describe{
  \item{\code{Islands}}{Fitness records with one row per start, epoch and island.}
  \item{\code{Population}}{Structure counts for m snapshots in start and generation order.}
  \item{\code{ByK}}{Table \code{[1:m,1:q]} of individual counts for the same m snapshots
  and q component counts. Column names give the component counts.}
  \item{\code{Improvement}}{One row per epoch and start with the best final
  fitness and the fitness change \code{Gain}.}
}
}
\seealso{\code{\link{SelectMixtureXega}}}
\examples{
\dontrun{
Data = c(qnorm(seq(.01, .99, length.out = 50), -2, .55),
         qnorm(seq(.01, .99, length.out = 50), 2, .55))
# Fit the model with Normalized Density Error and Overlap (NDO) and local search.
Fit = SelectMixtureXega(Data, Search = "DE_NDO_withLocalSearch",
  OptionalDisTypes = c("n", "n", "t"), MaxComponents = 3,
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  LocalBudget = 500, Seed = 3101, Verbose = FALSE, nrCores = 1)
Summary = PlotXegaConvergence(Fit)
Summary$Improvement
}
}
\keyword{hplot}
