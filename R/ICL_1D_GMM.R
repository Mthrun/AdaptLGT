ICL_1D_GMM = function(Data, DistParams, eps = 1e-12) {
  # V=ICL_1D_GMM(Data, DistParams);
  # DESCRIPTION
  # Gaussian-only responsibilities, likelihood, BIC and ICL diagnostics. This
  # diagnostic does not select the outcome of SelectMixtureXega's fitness search.
  # INPUT
  # Data Numeric observation vector.
  # DistParams Mode-sorted Gaussian component list: Weight, Location, Spread.
  # eps Retained for call compatibility; no artificial density floor is applied.
  # OUTPUT
  # ICL, BIC, log-scale variants, likelihood, entropy, parameter count and
  # responsibility matrix. Columns follow the returned DistParams component order.
  # DETAILS
  # ICL4Mixture owns the shared stable log-density and entropy calculation.
  # Non-Gaussian components are rejected by ToAdaptGauss.
  # Author: MCT, 12/2025; named-component interface adapted in 2026.
  DistParams = SortDistParams(DistParams)
  # Retain the Gaussian-only validation, including its stricter weight-sum check.
  ToAdaptGauss(DistParams)
  Result = ICL4Mixture(Data, DistParams, eps)
  # Public field order remains compatible with existing positional callers.
  Result[c("ICL", "K", "n", "LogLikelihood", "entropy", "m_params", "BIC",
           "BIC_log", "ICL_log", "responsibilities", "DistParams")]
}
