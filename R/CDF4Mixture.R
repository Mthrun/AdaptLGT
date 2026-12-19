CDF4Mixture = function(Data, DistParams, Validate = TRUE) {
  # V=CDF4Mixture(Data, DistParams, Validate=TRUE);
  # DESCRIPTION
  # Evaluate the weighted CDF of each component and their sum; mode-sorted by default.
  # INPUT
  # Data        [1:N] Numeric evaluation positions.
  # DistParams  [1:k] Named list of k components. Each numeric vector starts with Weight,
  #             Location and Spread, followed by family-specific parameters.
  #             Codes: "n" (normal), "lnls" (mirrored log-normal), "lnrs" (right-skewed
  #             log-normal), "t" (location-scale t), "tn" (noncentral t) and "sn"
  #             (skew-normal, requires the sn package).
  # Validate    (Optional) TRUE (default) validates and orders the components by mode.
  #             FALSE keeps the supplied order for a valid canonical model.
  #             Numerical distribution checks remain active.
  #
  # OUTPUT
  # CDFsComponents  [1:N,1:k] Weighted CDFs at each position for each component.
  # CDFmixture      [1:N] Mixture CDF at each position.
  # DistParams      [1:k] Components in column order.
  # ComponentOrder  [1:k] Input indices in column order. With Validate=FALSE,
  #                 columns retain input order and the permutation is the identity.
  # DETAILS
  # CDFsComponents contains weighted component probabilities.
  # Validate and order the model when Validate is TRUE.
  ComponentOrder = seq_along(DistParams)
  if (Validate) {
    DistParams = ValidateDistParams(DistParams, AllowEmpty = TRUE)
    ComponentOrder = OrderDistParams(DistParams)
    DistParams = DistParams[ComponentOrder]
  }
  # Calculate the weighted component probabilities and their sum in one pass.
  res = mixture_cdf_cpp(Data, DistParams, TRUE, FALSE, TRUE, .componentDistribution)
  res$DistParams = DistParams
  res$ComponentOrder = ComponentOrder
  return(res)
}
