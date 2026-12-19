checkStartConfig = function(Config, Data, Sort = TRUE) {
  # Config=checkStartConfig(Config, Data, Sort=TRUE);
  # DESCRIPTION
  # Validate named start values and fill missing named bounds from data defaults.
  # INPUT
  # Config NULL or list(DistParams, LowerBounds, UpperBounds). Bounds are optional.
  # Data Finite observations; Sort=FALSE retains fixed optimizer ComponentGeneblock alignment.
  # OUTPUT
  # Config with complete bounds. A single permutation is applied to the model,
  # bounds, and any KeptComponentGeneblockIndices/IsRequiredComponentGeneblock/ComponentGeneblockIDs metadata.
  # DETAILS
  # Bounds are never sorted using their own numerical values. They belong to the
  # component being bounded, not to a separate probability distribution.
  if (is.null(Config)) return(NULL)
  if (!is.list(Config) || is.null(Config$DistParams))
    stop("Config must contain DistParams; convert old triples with AsDistParams().")
  Types = names(Config$DistParams)
  for (BoundName in c("LowerBounds", "UpperBounds")) {
    Given = Config[[BoundName]]
    if (!is.null(Given) && !is.null(names(Given)) && !identical(names(Given), Types))
      stop(BoundName, " must have the same distribution names and order as DistParams.")
  }
  Defaults = CreateDefaultConfig(Data, Types)
  # Default components may be ordered differently (e.g. a reflected log-normal).
  # Match each occurrence of a family once, then restore the requested ComponentGeneblock order.
  Used = rep(FALSE, length(Types))
  DefaultOrder = integer(length(Types))
  for (i in seq_along(Types)) {
    Available = which(names(Defaults$DistParams) == Types[i] & !Used)
    DefaultOrder[i] = Available[1L]
    Used[DefaultOrder[i]] = TRUE
  }
  Defaults = lapply(Defaults, `[`, DefaultOrder)
  for (i in seq_along(Types)) {
    Fields = .distParameterNames(Types[i])
    Component = Config$DistParams[[i]]
    if (!is.numeric(Component) || is.complex(Component) || is.null(names(Component)) || anyDuplicated(names(Component)))
      stop("Start component ", i, " must be a named numeric vector.")
    if (Types[i] == "tn" && !"Location" %in% names(Component)) Component["Location"] = 0
    if (!setequal(names(Component), Fields)) stop("Wrong named fields in start component ", i, ".")
    for (Field in setdiff(Fields, "Weight")) {
      Value = Component[[Field]]
      Invalid = !is.finite(Value)
      if (Field %in% c("Spread", "DegreesOfFreedom") && is.finite(Value)) Invalid = Value <= 0
      if (Invalid) {
        message("Replacing invalid ", Field, " in component ", i, " with its data default.")
        Component[Field] = Defaults$DistParams[[i]][[Field]]
      }
    }
    Config$DistParams[[i]] = Component[Fields]
    for (BoundName in c("LowerBounds", "UpperBounds")) {
      if (is.null(Config[[BoundName]])) Config[[BoundName]] = vector("list", length(Types))
      if (length(Config[[BoundName]]) != length(Types)) stop(BoundName, " must match DistParams.")
      Given = Config[[BoundName]][[i]]
      Bound = Defaults[[BoundName]][[i]]
      if (!is.null(Given)) {
        if (!is.numeric(Given) || is.complex(Given) || is.null(names(Given)) ||
            anyDuplicated(names(Given)) || any(!names(Given) %in% Fields))
          stop("Bounds must be named numeric fields matching their component.")
        Finite = is.finite(Given)
        Bound[names(Given)[Finite]] = Given[Finite]
      }
      Config[[BoundName]][[i]] = Bound[Fields]
    }
    Lower = Config$LowerBounds[[i]]
    Upper = Config$UpperBounds[[i]]
    if (any(!is.finite(c(Lower, Upper))) || any(Lower > Upper) ||
        Lower[["Weight"]] < 0 || Upper[["Weight"]] > 1 ||
        Lower[["Spread"]] < 0 || Upper[["Spread"]] <= 0)
      stop("Invalid component bounds at position ", i, ".")
    if (Types[i] %in% c("t", "tn") && Lower[["DegreesOfFreedom"]] <= 0)
      stop("DegreesOfFreedom bounds must be strictly positive.")
    if (Types[i] == "tn" && any(c(Lower[["Location"]], Upper[["Location"]]) != 0))
      stop("tn Location is fixed at zero, including its bounds.")
  }
  names(Config$LowerBounds) = names(Config$UpperBounds) = Types
  Config$DistParams = ValidateDistParams(Config$DistParams, NormalizeWeights = TRUE)
  if (sum(GetWeights(Config$LowerBounds)) > 1 + 1e-12 || sum(GetWeights(Config$UpperBounds)) < 1 - 1e-12)
    stop("Weight bounds cannot contain weights summing to one.")
  if (Sort) {
    Order = OrderDistParams(Config$DistParams)
    # STANDARDIZE GENEBLOCK: Reorder every component-aligned mapping/flag with model/bounds.
    for (Field in c("DistParams", "LowerBounds", "UpperBounds", "KeptComponentGeneblockIndices", "IsRequiredComponentGeneblock", "ComponentGeneblockIDs")) {
      if (!is.null(Config[[Field]])) Config[[Field]] = Config[[Field]][Order]
    }
  }
  return(Config)
}
