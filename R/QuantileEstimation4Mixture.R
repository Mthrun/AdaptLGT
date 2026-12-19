QuantileEstimation4Mixture = function(p, DistParams, Data) {
  # Quantiles=QuantileEstimation4Mixture(p, DistParams, Data);
  # DESCRIPTION
  # Invert the mixture CDF, including component-derived endpoint supports.
  # INPUT
  # p Finite probabilities in [0,1]; DistParams canonical probability mixture;
  # Data finite observations supplying the initial numerical search bracket.
  # OUTPUT
  # Quantiles in the input probability order. True infinite supports are retained.
  DistParams = SortDistParams(ValidateDistParams(DistParams))
  Weights = GetWeights(DistParams)
  if (abs(sum(Weights) - 1) > 1e-12) stop("Quantiles require weights summing to one.")
  if (!is.numeric(p) || any(!is.finite(p)) || any(p < 0 | p > 1)) stop("p must be in [0,1].")
  Result = rep(NaN, length(p))
  if (!length(p)) return(Result)
  if (any(p %in% c(0, 1))) {
    Active = which(Weights > 0)
    Endpoints = vapply(Active, function(i) {
      return(.componentDistribution(c(0, 1), DistParams[[i]], names(DistParams)[i], "q"))
    }, numeric(2))
    if (anyNA(Endpoints)) stop("Undefined component support.")
    Result[p == 0] = min(Endpoints[1, ])
    Result[p == 1] = max(Endpoints[2, ])
  }
  Interior = which(p > 0 & p < 1)
  if (!length(Interior)) return(Result)
  if (!is.numeric(Data)) stop("Data must be numeric.")
  Data = Data[is.finite(Data)]
  if (!length(Data)) stop("A finite initial search interval is required.")
  Interval = range(Data)
  if (diff(Interval) == 0) Interval = Interval + c(-1, 1) * max(1, abs(Interval[1]) * sqrt(.Machine$double.eps))
  # The search varies x only. The component order was fixed at entry.
  Difference = function(x, Probability) {
    return(CDF4Mixture(x, DistParams, Validate = FALSE)$CDFmixture - Probability)
  }
  for (j in Interior) {
    Result[j] = stats::uniroot(Difference, interval = Interval, Probability = p[j],
      extendInt = "upX", check.conv = TRUE, maxiter = 1000L)$root
  }
  return(Result)
}
