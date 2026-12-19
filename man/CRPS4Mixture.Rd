\name{CRPS4Mixture}
\alias{CRPS4Mixture}
\alias{CRPS_1D_GMM}
\title{Mean Continuous Ranked Probability Score for a Univariate Mixture}
\description{Evaluate a fixed predictive mixture on numeric observations. Smaller
scores are better. No parameters are estimated or changed.}
\usage{
CRPS4Mixture(Data, DistParams, rel.tol = 1e-7, subdivisions = 500L)
CRPS_1D_GMM(Data, DistParams, rel.tol = 1e-7, subdivisions = 500L)
}
\arguments{
  \item{Data}{A nonempty finite numeric vector of observations. Use held-out
  observations to assess prediction. Observations are not removed or imputed.}
  \item{DistParams}{A named component list; see \link{DistParams}. Repeated family
  names are allowed. Weights must sum to one within \eqn{10^{-6}}. The Gaussian
  wrapper requires all component names to be \code{n}.}
  \item{rel.tol}{Relative tolerance for numerical integration. The absolute
  tolerance per interval is scaled by the number of intervals.}
  \item{subdivisions}{Maximum subdivisions per integration interval.}
}
\value{A list with \code{CRPS} (the arithmetic mean score, not the sum),
\code{n}, \code{K} (the supplied component count), \code{IntegrationError}
(sum of quadrature error estimates on the original data scale; zero for the
Gaussian closed form; floating-point rounding is not included), and the supplied
\code{DistParams}. Invalid input or failed integration gives a warning and
\code{NA} for the score. An active t or noncentral-t component with degrees of
freedom at most one half gives a warning and \code{Inf}. Zero-weight components
do not contribute. The input order and model parameters are preserved.}
\details{
For a predictive cumulative distribution function \eqn{F} and observation
\eqn{y}, the score is
\deqn{\mathrm{CRPS}(F,y)=\int_{-\infty}^{\infty}
  [F(z)-\mathbf{1}\{y\leq z\}]^2\,dz.}
The function returns the mean over \code{Data}. It evaluates the whole mixture,
including interactions between components. It does not average component CRPS
values, use bins, draw random samples, or truncate the integration tails.

Pure Gaussian mixtures use the closed expression
\deqn{\frac{1}{n}\sum_i\sum_j w_j A(y_i-\mu_j,\sigma_j)
  -\frac{1}{2}\sum_j\sum_k w_jw_k A(\mu_j-\mu_k,\sqrt{\sigma_j^2+\sigma_k^2}),}
where \eqn{A(x,s)=2s\phi(x/s)+x[2\Phi(x/s)-1]} and \eqn{\phi,\Phi} are the
standard normal density and CDF. Mixed-family models use an anchor \eqn{a} and the bounded identity
\deqn{\mathrm{CRPS}(F,y)-\mathrm{CRPS}(F,a)
  = E_F[|X-y|-|X-a|].}
Sorted observations and cumulative sums give the mean difference without one
integration per observation. Integration coordinates are standardized and split
at component quantiles. The bounded expectation is integrated in component
probability coordinates, so extremely narrow components are retained. Failed
intervals in the difference term are retried with breaks at observation
probabilities. A finite interval that still fails is bisected once and accepted
only if both half-interval integrations converge; their error estimates are added.
Intervals whose contribution is below the absolute tolerance, or
at floating-point resolution, use a midpoint value and an error bound from the
bounded integrand. The anchor uses the CDF integral, so Cauchy components
are supported even though they have no first moment. The score has the same
units as the observations. Do not pool raw scores from different scales.

All component families accepted by \link{ValidateDistParams} are supported.
The optional \pkg{sn} package is needed for skew-normal components. Numerical
convergence warnings are retained; a failed interval is not reported as a valid
finite score. \code{IntegrationError} is a numerical estimate, not a statistical
confidence interval.}
\references{Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
prediction, and estimation. Journal of the American Statistical Association,
102, 359--378. \doi{10.1198/016214506000001437}.}
\seealso{\link{ICL4Mixture}, \link{CDF4Mixture}}
\examples{
Model = list(n = c(Weight = 0.4, Location = -2, Spread = 1),
             n = c(Weight = 0.6, Location = 3, Spread = 2))
CRPS4Mixture(c(-3, -1, 0, 4), Model)$CRPS
CRPS_1D_GMM(c(-3, -1, 0, 4), Model)$CRPS
}
\keyword{models}
