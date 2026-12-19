paramBounds = function(Data, DisTypes, StartConfig = NULL) {
  # Bounds=paramBounds(Data, DisTypes, StartConfig=NULL);
  # DESCRIPTION
  # Construct named per-ComponentGeneblock bounds, then derive flat arrays for GA/DE engines.
  # INPUT
  # Data Nonconstant finite data; DisTypes FIXED optimizer ComponentGeneblock order.
  # StartConfig Optional canonical LowerBounds/UpperBounds lists; partial named
  # fields are allowed. The caller must align these lists with DisTypes.
  # OUTPUT
  # LowerBounds/UpperBounds named component lists, Weight first (ComponentGeneblock order).
  # lowerBounds/upperBounds temporary numeric encoding arrays: weights first,
  # then .distParameterNames(type, Encoding=TRUE) per ComponentGeneblock. Do not expose these
  # arrays as a physical mixture or sort the optimizer's ComponentGeneblocks by their bounds.
  if (!is.numeric(Data) || length(Data) < 2L || any(!is.finite(Data)) || diff(range(Data)) <= 0)
    stop("Parameter bounds require nonconstant finite observations.")
  for (BoundName in c("LowerBounds", "UpperBounds")) {
    Given = StartConfig[[BoundName]]
    if (!is.null(Given) && !is.null(names(Given)) && !identical(names(Given), as.character(DisTypes)))
      stop(BoundName, " must follow the fixed optimizer distribution-ComponentGeneblock order.")
  }
  Range = diff(range(Data))
  DataSD = stats::sd(Data)
  LowerBounds = UpperBounds = stats::setNames(vector("list", length(DisTypes)), DisTypes)
  for (i in seq_along(DisTypes)) {
    Type = DisTypes[i]
    Lower = c(Weight = 0.1, Location = min(Data), Spread = Range * 0.001)
    Upper = c(Weight = 1, Location = max(Data), Spread = Range * 0.2)
    if (Type %in% c("t", "tn")) {
      Lower["DegreesOfFreedom"] = 1
      Upper["DegreesOfFreedom"] = 50
    }
    if (Type == "tn") {
      FixedSpread = 1
      if (DataSD < 1) FixedSpread = DataSD / 2
      Lower[c("Location", "Spread")] = c(0, FixedSpread)
      Upper[c("Location", "Spread")] = c(0, FixedSpread)
      Lower["Noncentrality"] = min(Data) / DataSD
      Upper["Noncentrality"] = max(Data) / DataSD
    }
    if (Type == "sn") {
      Lower["Shape"] = -50
      Upper["Shape"] = 50
    }
    Fields = .distParameterNames(Type)
    for (BoundName in c("LowerBounds", "UpperBounds")) {
      Given = NULL
      if (!is.null(StartConfig[[BoundName]])) {
        if (length(StartConfig[[BoundName]]) != length(DisTypes)) stop("Bounds must match fixed optimizer ComponentGeneblocks.")
        Given = StartConfig[[BoundName]][[i]]
      }
      if (!is.null(Given)) {
        if (!is.numeric(Given) || is.null(names(Given)) || anyDuplicated(names(Given)) ||
            any(!names(Given) %in% Fields)) stop("Use named bounds matching the component parameters.")
        if (BoundName == "LowerBounds") {
          Lower[names(Given)] = Given
        } else {
          Upper[names(Given)] = Given
        }
      }
    }
    # An open zero spread boundary is replaced by the existing positive data-relative
    # search limit, not by a new model parameter or by zero in log encoding.
    if (Lower[["Spread"]] == 0) Lower["Spread"] = max(.Machine$double.xmin, min(Upper[["Spread"]], Range * 0.001))
    LowerBounds[[i]] = Lower[Fields]
    UpperBounds[[i]] = Upper[Fields]
    if (any(!is.finite(c(Lower, Upper))) || any(Lower[Fields] > Upper[Fields]) || Lower[["Spread"]] <= 0)
      stop("Invalid physical bounds in ComponentGeneblock ", i, ".")
    if (Type %in% c("t", "tn") && Lower[["DegreesOfFreedom"]] <= 0) stop("df bounds must be positive.")
    if (Type == "tn" && any(c(Lower[["Location"]], Upper[["Location"]]) != 0)) stop("tn Location must remain fixed at zero.")
  }
  lowerBounds = c(GetWeights(LowerBounds), unlist(.distParamsToEncoding(LowerBounds), use.names = FALSE))
  upperBounds = c(GetWeights(UpperBounds), unlist(.distParamsToEncoding(UpperBounds), use.names = FALSE))
  return(list(LowerBounds = LowerBounds, UpperBounds = UpperBounds,
    lowerBounds = lowerBounds, upperBounds = upperBounds))
}
