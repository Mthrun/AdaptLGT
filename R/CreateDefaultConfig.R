CreateDefaultConfig = function(Data, DisTypes = NULL, DistParams = NULL) {
  # Config=CreateDefaultConfig(Data, DisTypes=c("n","t"));
  # DESCRIPTION
  # Build a canonical starting mixture and component-aligned lower/upper bounds.
  # INPUT
  # Data Finite observations; DisTypes optional family choices when no starts exist.
  # DistParams Optional existing model. Supply this OR DisTypes, not both.
  # OUTPUT
  # list(DistParams, LowerBounds, UpperBounds). All three share one mode-based order;
  # bound vectors use the same named fields and Weight-first layout as components.
  if (!is.numeric(Data) || length(Data) < 2L || any(!is.finite(Data)) || stats::sd(Data) <= 0)
    stop("Default configuration requires nonconstant finite numeric data.")
  if (!is.null(DistParams)) {
    if (!is.null(DisTypes)) stop("Supply DistParams or DisTypes, not both.")
    DistParams = ValidateDistParams(DistParams, NormalizeWeights = TRUE)
    DisTypes = names(DistParams)
  } else {
    if (is.null(DisTypes) || !length(DisTypes)) stop("Provide distribution types or DistParams.")
    DistParams = stats::setNames(vector("list", length(DisTypes)), DisTypes)
    for (i in seq_along(DisTypes)) {
      Component = c(Weight = 1 / length(DisTypes), Location = mean(Data), Spread = stats::sd(Data))
      if (DisTypes[i] %in% c("t", "tn")) Component["DegreesOfFreedom"] = 1
      if (DisTypes[i] == "tn") {
        Component["Location"] = 0
        Component["Noncentrality"] = mean(Data)
      }
      if (DisTypes[i] == "sn") Component["Shape"] = 0
      DistParams[[i]] = Component[.distParameterNames(DisTypes[i])]
    }
  }
  LowerBounds = UpperBounds = DistParams
  for (i in seq_along(DistParams)) {
    LowerBounds[[i]][c("Weight", "Location", "Spread")] = c(0, min(Data), 0)
    UpperBounds[[i]][c("Weight", "Location", "Spread")] = c(1, max(Data), diff(range(Data)))
    if (DisTypes[i] %in% c("t", "tn")) {
      LowerBounds[[i]]["DegreesOfFreedom"] = 1
      UpperBounds[[i]]["DegreesOfFreedom"] = 50
    }
    if (DisTypes[i] == "tn") {
      LowerBounds[[i]][c("Location", "Noncentrality")] = c(0, min(Data))
      UpperBounds[[i]][c("Location", "Noncentrality")] = c(0, max(Data))
    }
    if (DisTypes[i] == "sn") {
      LowerBounds[[i]]["Shape"] = -50
      UpperBounds[[i]]["Shape"] = 50
    }
  }
  Order = OrderDistParams(DistParams)
  return(list(DistParams = DistParams[Order], LowerBounds = LowerBounds[Order], UpperBounds = UpperBounds[Order]))
}
