BayesDecisionBoundaries4Mixture = function(DistParams) {
  # Boundaries=BayesDecisionBoundaries4Mixture(DistParams);
  # DESCRIPTION
  # Locate changes in the maximum weighted component density on the existing
  # 20,000-position grid. Components follow mode/median order.
  # INPUT
  # DistParams Canonical nonempty component list.
  # OUTPUT
  # Increasing decision-boundary positions. Components can win multiple disjoint
  # regions; these positions are not necessarily one boundary per adjacent pair.
  DistParams = SortDistParams(ValidateDistParams(DistParams))
  if (length(DistParams) == 1L) return(numeric())
  Limits = matrix(NA_real_, 2L, length(DistParams))
  for (i in seq_along(DistParams)) {
    # Heavy-tailed noncentral quantiles can be nonfinite numerically. Retreat
    # toward the median a bounded number of times instead of an unbounded loop.
    for (Tail in seq(0.01, 0.49, by = 0.01)) {
      Pair = suppressWarnings(.componentDistribution(c(Tail, 1 - Tail), DistParams[[i]], names(DistParams)[i], "q"))
      if (all(is.finite(Pair))) break
    }
    if (!all(is.finite(Pair))) stop("No finite quantile interval for component ", i, ".")
    Limits[, i] = Pair
  }
  X = seq(min(Limits[1, ]), max(Limits[2, ]), length.out = 20000L)
  # Use the same validated component order as for the quantile limits.
  Densities = PDF4Mixture(X, DistParams, Validate = FALSE)$PDF
  Winner = max.col(Densities, ties.method = "first")
  return(X[which(diff(Winner) != 0L) + 1L])
}
