\name{repair_weights_cpp}
\alias{repair_weights_cpp}
\title{Internal weights-only interface to the shared native repair kernel}
\description{Repair offered component weights without interpreting or modifying genotype coordinates.}
\usage{repair_weights_cpp(weights, lower, upper)}
\arguments{
  \item{weights}{Finite real numeric vector. Negative proposed values are clipped to zero.}
  \item{lower, upper}{Finite bounds of equal positive length: \code{0 <= lower <= upper <= 1},
  with \code{sum(lower) <= 1 <= sum(upper)} within the existing \code{1e-12} tolerance.}
}
\details{
Used internally by \code{expressPhenotype_Xega} after selecting offered ComponentGeneblocks
and before Lambda pruning. Silent ComponentGeneblocks are excluded; required floors are
supplied by that decoder. The GA vector/matrix repairs use the same C++ core.
The weights-only call retains Xega's previous multiplication-before-division
order for residual redistribution. The existing GA interfaces retain their
previous division-before-multiplication order. This distinction avoids moving
exact pruning-threshold ties merely through algebraic rearrangement.

Positive scores are scaled by their maximum, normalized and clipped to bounds.
Any residual is redistributed proportionally to remaining capacity. There is
no renormalization after the last clipping. All-zero proposals use the same
capacity rule. Infeasible bounds or nonfinite inputs raise errors. The result
is a private copy; the inputs and R random-number state are not modified.
This helper is not a complete Xega genotype or population repair.
}
\value{Repaired weights satisfying the supplied bounds and summing to one within \code{1e-12}.}
\seealso{\code{\link{expressPhenotype_Xega}}}
\keyword{internal}
