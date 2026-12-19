RandomMixture = function(DistParams, TotalNoPoints = 1000) {
  # Data=RandomMixture(DistParams, TotalNoPoints=1000);
  # DESCRIPTION
  # Draw independent observations by first sampling component labels, then fresh
  # values from each selected component. No rounded per-component quotas are used.
  # INPUT
  # DistParams Canonical mixture; TotalNoPoints nonnegative integer sample size.
  # OUTPUT
  # Numeric sample vector in random observation order, not component order.
  DistParams = SortDistParams(ValidateDistParams(DistParams))
  Weights = GetWeights(DistParams)
  if (!any(Weights > 0)) stop("At least one component weight must be positive.")
  if (!is.numeric(TotalNoPoints) || length(TotalNoPoints) != 1L ||
      !is.finite(TotalNoPoints) || TotalNoPoints < 0 || TotalNoPoints != floor(TotalNoPoints))
    stop("TotalNoPoints must be a nonnegative integer.")
  Labels = sample.int(length(DistParams), TotalNoPoints, replace = TRUE, prob = Weights / max(Weights))
  Data = numeric(TotalNoPoints)
  for (i in seq_along(DistParams)) {
    Positions = which(Labels == i)
    if (length(Positions)) {
      Data[Positions] = .componentDistribution(length(Positions), DistParams[[i]], names(DistParams)[i], "r")
    }
  }
  return(Data)
}
