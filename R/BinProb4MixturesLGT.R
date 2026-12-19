BinProb4Mixture = function(DistParams, Breaks, LimitsAreFinite=TRUE, Validate=TRUE, ReturnComponents=FALSE){
  # Validate and order the model when Validate is TRUE.
  if (Validate) DistParams = SortDistParams(DistParams)

  # V=BinProb4Mixture(DistParams, Breaks, LimitsAreFinite=TRUE, Validate=TRUE, ReturnComponents=FALSE);
  #
  # DESCRIPTION
  # Calculate bin probabilities for a mixture model.
  #
  # INPUT
  # DistParams        [1:k] Named component list. Each numeric vector starts with Weight.
  #                   Use names for Location, Spread and family-specific fields.
  #                   Codes: "n" (normal), "lnls" (mirrored log-normal), "lnrs" (right-skewed
  #                   log-normal), "t" (location-scale t), "tn" (noncentral t) and "sn"
  #                   (skew-normal, requires the sn package).
  # Breaks            [1:p] Numeric vector of p bin edges.
  # LimitsAreFinite   (Optional) TRUE (default) uses adjacent edges. FALSE adds both tails.
  # Validate          (Optional) TRUE (default) validates and orders the model once.
  #                   FALSE keeps the supplied order for valid canonical GA input.
  #                   Both settings use the same CDF formulas.
  # ReturnComponents  (Optional) FALSE (default) returns a vector. TRUE also returns
  #                   weighted bin probabilities by component for regularization.
  #
  # OUTPUT
  # BinProbabilities  [1:(p-1)] Mixture probabilities, or [1:(p+1)] with both tails.
  # With ReturnComponents=TRUE, the list also contains BinProbComponents [1:b,1:k]
  # and DistParams [1:k]. The b rows correspond to the returned probabilities.
  # Columns follow the returned model (input block order with Validate=FALSE).
  # Tail endpoints are 0 and Weight for each component, 0 and 1 for the mixture.
  #
  # Author: Luca Brinkmann 04/2024

  # Calculate bin probabilities without an intermediate CDF matrix.
  if (!is.logical(ReturnComponents) || length(ReturnComponents) != 1L || is.na(ReturnComponents))
    stop("ReturnComponents must be TRUE or FALSE.", call. = FALSE)
  res = mixture_cdf_cpp(Breaks, DistParams, ReturnComponents, TRUE,
    LimitsAreFinite, .componentDistribution)
  if (ReturnComponents) {
    res$DistParams = DistParams
    return(res)
  }
  return(res$BinProbabilities)

}
