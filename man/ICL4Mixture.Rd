\name{ICL4Mixture}
\alias{ICL4Mixture}
\title{ICL, BIC, and responsibilities for a 1D mixture model with mixed component distributions}
\description{Computes the log-likelihood, posterior responsibilities, classification entropy,
BIC, and the ICL-BIC approximation after [Biernacki et al., 2000] for a 1D mixture model whose components may
have different distribution types (e.g., Gaussian, log-normal variants, t, non-central t).}
\usage{
ICL4Mixture(Data, DistParams, eps=1e-12)
}
\arguments{
  \item{Data}{Numeric observations or evaluation positions, as required by this operation.}
  \item{DistParams}{Named list of numeric component vectors. Each list name is a distribution type (duplicates are allowed). Each vector starts with \code{Weight}, then \code{Location}, \code{Spread}, and applicable extra parameters. See \link{DistParams}.}
  \item{eps}{Retained for compatibility; no positive density floor is imposed.}
}
\value{A list with elements:
\itemize{
  \item \code{ICL}: ICL on deviance scale (\code{BIC + 2 * entropy}).
  \item \code{BIC}: BIC on deviance scale (\code{-2 * logLik + m_params * log(n)}).
  \item \code{LogLikelihood}: Total log-likelihood \eqn{\sum_i \log p(x_i)}.
  \item \code{entropy}: Classification entropy of responsibilities.
  \item \code{responsibilities}: \eqn{n \times K} matrix of responsibilities \eqn{\tau_{ik}}.
  \item \code{m_params}: Number of free parameters used in BIC/ICL.
  \item \code{K}: Number of components.
  \item \code{n}: Number of observations.
  \item \code{BIC_log}: Log-scale BIC (\code{logLik - 0.5*m_params*log(n)}).
  \item \code{ICL_log}: Log-scale ICL (\code{BIC_log - entropy}).
}
The returned DistParams defines the column order of responsibilities.}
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
\author{AdaptLGT authors; named-component interface implementation, 2026.}
\examples{
DistParams = list(
  n = c(Weight = 0.4, Location = -2, Spread = 1),
  n = c(Weight = 0.6, Location = 3, Spread = 2)
)
ICL4Mixture(c(-3, -2, 0, 3, 4), DistParams)
}
\keyword{models}
