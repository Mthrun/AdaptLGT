.distParameterNames = function(DistType, Encoding = FALSE) {
  # Names=.distParameterNames(DistType, Encoding=FALSE);
  # DESCRIPTION
  # Define the parameter vocabulary once. Encoding order preserves the numerical
  # GA/DE chromosome layout; public vectors always start with Weight.
  # INPUT
  # DistType Single family label: n, lnls, lnrs, t, tn, or sn.
  # Encoding TRUE returns the physical-parameter order used by the optimizers.
  # OUTPUT
  # Character vector of unique parameter names.
  if (length(DistType) != 1L || is.na(DistType)) stop("Expected one distribution type.")
  if (DistType %in% c("n", "lnls", "lnrs")) {
    Fields = c("Location", "Spread")
  } else if (DistType == "t") {
    Fields = c("Location", "Spread", "DegreesOfFreedom")
  } else if (DistType == "tn") {
    Fields = c("Location", "Spread", "DegreesOfFreedom", "Noncentrality")
  } else if (DistType == "sn") {
    Fields = c("Location", "Spread", "Shape")
  } else {
    stop("Unsupported distribution type: ", DistType, call. = FALSE)
  }
  if (Encoding) {
    if (DistType == "t") Fields = c("DegreesOfFreedom", "Location", "Spread")
    if (DistType == "tn") Fields = c("DegreesOfFreedom", "Noncentrality", "Spread")
    return(Fields)
  }
  return(c("Weight", Fields))
}

ValidateDistParams = function(DistParams, NormalizeWeights = FALSE, AllowEmpty = FALSE) {
  # DistParams=ValidateDistParams(DistParams);
  # DESCRIPTION
  # Validate a list of named numeric component vectors and put fields into the
  # canonical order. Component names are family labels and may be duplicated.
  # INPUT
  # DistParams List such as list(n=c(Weight=1,Location=0,Spread=1)).
  # NormalizeWeights Normalize a positive weight total; default FALSE.
  # AllowEmpty Accept list() for an empty GUI/invalid evolutionary phenotype.
  # OUTPUT
  # Validated list. This function does not reorder components; use SortDistParams.
  # DETAILS
  # Spread is the existing SD for n/lnls/lnrs and the existing scale for t/tn/sn.
  # For tn, Location is fixed at zero; Noncentrality is NOT an additive location.
  # Weight is nonnegative but its sum need not be one for intermediate GUI edits
  # or individual weighted-density calculations. Sampling and quantile APIs
  # require probability weights; ToAdaptGauss checks rather than changes the sum.
  if (!is.list(DistParams) || is.data.frame(DistParams)) stop("DistParams must be a list.")
  if (!length(DistParams)) {
    if (AllowEmpty) return(list())
    stop("DistParams must contain at least one component.")
  }
  Types = names(DistParams)
  if (length(Types) != length(DistParams) || anyNA(Types) || any(!nzchar(Types)))
    stop("Every DistParams list element needs a distribution-type name.")
  for (i in seq_along(DistParams)) {
    Component = DistParams[[i]]
    Fields = .distParameterNames(Types[i])
    if (!is.numeric(Component) || is.complex(Component) || !is.null(dim(Component)) ||
        is.null(names(Component)) || anyNA(names(Component)) || anyDuplicated(names(Component)))
      stop("Component ", i, " must be a uniquely named real numeric vector.")
    if (Types[i] == "tn" && !"Location" %in% names(Component)) Component["Location"] = 0
    if (!setequal(names(Component), Fields))
      stop("Component ", i, " (", Types[i], ") needs exactly: ", paste(Fields, collapse = ", "))
    # Only df may be infinite (the well-defined normal limit of a t family).
    FiniteFields = setdiff(Fields, "DegreesOfFreedom")
    if (any(!is.finite(Component[FiniteFields])) || Component[["Weight"]] < 0 ||
        Component[["Spread"]] <= 0) stop("Invalid finite values, weight, or spread in component ", i, ".")
    if ("DegreesOfFreedom" %in% Fields &&
        (is.na(Component[["DegreesOfFreedom"]]) || Component[["DegreesOfFreedom"]] <= 0))
      stop("DegreesOfFreedom must be positive in component ", i, ".")
    if (Types[i] == "tn" && Component[["Location"]] != 0)
      stop("tn uses Location=0; use Noncentrality for its noncentral parameter.")
    DistParams[[i]] = Component[Fields]
  }
  if (NormalizeWeights) {
    DistParams = SetWeights(DistParams, GetWeights(DistParams), Normalize = TRUE)
  }
  return(DistParams)
}

GetWeights = function(DistParams) {
  # Weights=GetWeights(DistParams);
  # DESCRIPTION
  # Read one Weight per component without interpreting the distribution family.
  # INPUT
  # DistParams Component list; also accepts matching LowerBounds/UpperBounds lists.
  # OUTPUT
  # Unnamed numeric vector in the current component order; numeric(0) for list().
  if (!is.list(DistParams)) stop("DistParams must be a list.")
  if (!length(DistParams)) return(numeric())
  return(vapply(DistParams, function(Component) {
    Weight = Component[["Weight"]]
    if (!is.numeric(Weight) || length(Weight) != 1L) stop("Every component needs a numeric Weight.")
    return(unname(Weight))
  }, numeric(1), USE.NAMES = FALSE))
}

SetWeights = function(DistParams, Weights, Normalize = FALSE) {
  # DistParams=SetWeights(DistParams, Weights, Normalize=FALSE);
  # DESCRIPTION
  # Replace only the named Weight fields. Parameter names and component order stay
  # intact. Reused by GUI edits, normalization, and optimizer decoding.
  # INPUT
  # DistParams Component list. Weights: one finite nonnegative number per component.
  # Normalize TRUE normalizes a strictly positive sum; FALSE keeps the given values.
  # OUTPUT
  # Component list with Weight first in each vector.
  if (!is.list(DistParams) || !is.numeric(Weights) || is.complex(Weights) ||
      length(Weights) != length(DistParams) || any(!is.finite(Weights)) || any(Weights < 0))
    stop("Weights must be finite, nonnegative, and match the component count.")
  if (Normalize && length(Weights)) {
    if (!any(Weights > 0)) stop("Cannot normalize all-zero weights.")
    Weights = Weights / max(Weights)
    Weights = Weights / sum(Weights)
  }
  for (i in seq_along(DistParams)) {
    Component = DistParams[[i]]
    DistParams[[i]] = c(Weight = unname(Weights[i]), Component[names(Component) != "Weight"])
  }
  return(DistParams)
}

.componentDistribution = function(x, Component, DistType, Kind = "d", Log = FALSE) {
  # Values=.componentDistribution(x, Component, DistType, Kind="d", Log=FALSE);
  # DESCRIPTION
  # Central named-parameter dispatch to the existing distribution implementations.
  # INPUT
  # x Evaluation points/probabilities, or the sample size for Kind="r".
  # Component Named numeric parameter vector including Weight (not applied here).
  # DistType Family label; Kind is d, p, q, or r; Log affects densities only.
  # OUTPUT
  # Unweighted density/CDF/quantile/sample values.
  Location = Component[["Location"]]
  Spread = Component[["Spread"]]
  if (DistType == "n") {
    if (Kind == "d") return(stats::dnorm(x, Location, Spread, log = Log))
    if (Kind == "p") return(stats::pnorm(x, Location, Spread))
    if (Kind == "q") return(stats::qnorm(x, Location, Spread))
    if (Kind == "r") return(stats::rnorm(x, Location, Spread))
  } else if (DistType %in% c("lnls", "lnrs")) {
    Left = DistType == "lnls"
    # Preserve AdaptLGT's original-scale mean/SD parameterization, including its
    # special zero-mean convention and reflected/shifted log-normal support.
    if (Location == 0) Location = .Machine$double.eps
    if (Kind == "d") return(dsymln(x, Location, Spread, leftSkewed = Left, log = Log))
    if (Kind == "p") return(psymln(x, Location, Spread, leftSkewed = Left))
    if (Kind == "q") return(qsymln(x, Location, Spread, leftSkewed = Left))
    if (Kind == "r") return(rsymln(x, Location, Spread, leftSkewed = Left))
  } else if (DistType %in% c("t", "tn")) {
    DoF = Component[["DegreesOfFreedom"]]
    Noncentrality = 0
    if (DistType == "tn") Noncentrality = Component[["Noncentrality"]]
    if (Kind == "d") return(dtls(x, df = DoF, mu = Location, sigma = Spread, np = Noncentrality, log = Log))
    if (Kind == "p") return(ptls(x, df = DoF, mu = Location, sigma = Spread, np = Noncentrality))
    if (Kind == "q") return(qtls(x, df = DoF, mu = Location, sigma = Spread, np = Noncentrality))
    if (Kind == "r") return(rtls(x, df = DoF, mu = Location, sigma = Spread, np = Noncentrality))
  } else if (DistType == "sn") {
    if (!requireNamespace("sn", quietly = TRUE)) stop("The sn family requires the optional package 'sn'.")
    Shape = Component[["Shape"]]
    if (Kind == "d") return(sn::dsn(x, xi = Location, omega = Spread, alpha = Shape, log = Log))
    if (Kind == "p") return(sn::psn(x, xi = Location, omega = Spread, alpha = Shape))
    if (Kind == "q") return(sn::qsn(x, xi = Location, omega = Spread, alpha = Shape))
    if (Kind == "r") return(sn::rsn(x, xi = Location, omega = Spread, alpha = Shape))
  }
  stop("Unsupported component operation: ", DistType, "/", Kind)
}

.componentMode = function(Component, DistType) {
  # Mode=.componentMode(Component, DistType);
  # DESCRIPTION
  # Compute an unweighted component mode on the original data axis. n/t and the
  # two shifted/reflected log-normal families use analytic formulas. tn/sn use
  # bounded numerical maximization after locating an interior density maximum.
  # INPUT
  # Component Named numeric parameter vector; DistType is its family label.
  # OUTPUT
  # One finite mode, or NA_real_ on numerical failure. The caller tries the median.
  Location = Component[["Location"]]
  Spread = Component[["Spread"]]
  if (DistType %in% c("n", "t")) return(Location)
  if (DistType %in% c("lnls", "lnrs")) {
    if (Location == 0) Location = .Machine$double.eps
    # log(1+(Spread/Location)^2), evaluated without squaring an enormous ratio.
    LogRatio = 2 * (log(Spread) - log(abs(Location)))
    LogVariance = max(0, LogRatio) + log1p(exp(-abs(LogRatio)))
    PositiveMode = exp(log(abs(Location)) - 1.5 * LogVariance)
    if (Location > 0 && DistType == "lnrs") return(PositiveMode)
    if (Location > 0 && DistType == "lnls") return(2 * Location - PositiveMode)
    if (Location < 0 && DistType == "lnls") return(-PositiveMode)
    return(2 * Location + PositiveMode)
  }
  # Search in standardized coordinates so tiny/large physical spreads do not
  # impair optimize()'s stopping tolerance. Never move or re-fit the component.
  Standard = Component
  Standard["Location"] = 0
  Standard["Spread"] = 1
  Radius = 8
  if (DistType == "tn") Radius = max(Radius, 2 * abs(Component[["Noncentrality"]]) + 8)
  for (Attempt in seq_len(8L)) {
    Grid = seq(-Radius, Radius, length.out = 257L)
    LogDensity = .componentDistribution(Grid, Standard, DistType, "d", TRUE)
    if (!any(is.finite(LogDensity))) return(NA_real_)
    Best = which.max(LogDensity)
    if (Best > 1L && Best < length(Grid)) break
    Radius = Radius * 2
  }
  if (Best == 1L || Best == length(Grid)) return(NA_real_)
  Optimum = stats::optimize(.componentDistribution,
    interval = Grid[c(Best - 1L, Best + 1L)], maximum = TRUE,
    Component = Standard, DistType = DistType, Kind = "d", Log = TRUE,
    tol = 1e-9)
  if (!is.finite(Optimum$objective) || !is.finite(Optimum$maximum) ||
      Optimum$objective + 1e-8 < LogDensity[Best]) return(NA_real_)
  return(Location + Spread * Optimum$maximum)
}

OrderDistParams = function(DistParams) {
  # Order=OrderDistParams(DistParams);
  # DESCRIPTION
  # Return a stable left-to-right permutation: component mode, or its median when
  # mode evaluation fails. The original position breaks equal sort keys.
  # INPUT
  # DistParams Valid component list; weights do not affect component mode order.
  # OUTPUT
  # Integer permutation. Apply it to parameters AND every component-aligned record.
  # DETAILS
  # A failing mode never silently falls back to Location. If the median also fails,
  # stop: there is no defined left-to-right coordinate for that component.
  DistParams = ValidateDistParams(DistParams, AllowEmpty = TRUE)
  Positions = numeric(length(DistParams))
  for (i in seq_along(DistParams)) {
    Mode = tryCatch(.componentMode(DistParams[[i]], names(DistParams)[i]),
      error = function(e) NA_real_, warning = function(w) NA_real_)
    if (length(Mode) != 1L || !is.finite(Mode)) {
      Mode = tryCatch(.componentDistribution(0.5, DistParams[[i]], names(DistParams)[i], "q"),
        error = function(e) NA_real_, warning = function(w) NA_real_)
      if (length(Mode) != 1L || !is.finite(Mode))
        stop("Mode and median failed for component ", i, " (", names(DistParams)[i], ").")
    }
    Positions[i] = Mode
  }
  return(order(Positions, seq_along(Positions)))
}

SortDistParams = function(DistParams) {
  # DistParams=SortDistParams(DistParams);
  # DESCRIPTION
  # Validate parameter names, place Weight first, and sort whole components by
  # mode with median fallback. No parameters or weights are re-estimated.
  # INPUT / OUTPUT
  # DistParams Plain list of named numeric component vectors; duplicates allowed.
  DistParams = ValidateDistParams(DistParams, AllowEmpty = TRUE)
  return(DistParams[OrderDistParams(DistParams)])
}

AsDistParams = function(DisTypes, Params, Weights, Sort = TRUE) {
  # DistParams=AsDistParams(DisTypes, Params, Weights);
  # DESCRIPTION
  # Explicit migration adapter for old AdaptLGT triples. This is the ONLY public
  # entry point that interprets legacy positional parameter vectors.
  # INPUT
  # DisTypes Family labels. Params: n/ln=(mean,sd), t=(df,location,scale),
  # tn=(df,noncentrality,scale), sn=(location,scale,shape). Weights: matching vector.
  # Sort Default TRUE; FALSE is reserved for optimizer ComponentGeneblock-layout conversion.
  # OUTPUT
  # Canonical DistParams. tn receives a fixed Location=0, not an extra free gene.
  DistParams = .distParamsFromEncoding(DisTypes, Params, Weights)
  DistParams = ValidateDistParams(DistParams, AllowEmpty = TRUE)
  if (Sort) DistParams = SortDistParams(DistParams)
  return(DistParams)
}

.distParamsFromEncoding = function(DisTypes, ParameterValues, Weights) {
  # DistParams=.distParamsFromEncoding(DisTypes, ParameterValues, Weights);
  # DESCRIPTION
  # Convert optimizer physical coordinates to named component vectors. Unlike
  # validation, this also supports bound vectors and numerically invalid trial
  # phenotypes. It NEVER sorts: ComponentGeneblock mappings are reordered explicitly by callers.
  # INPUT
  # DisTypes ComponentGeneblock types; ParameterValues one encoding-ordered vector per ComponentGeneblock;
  # Weights matching values. Used for bounds, GA chromosomes and DE phenotypes.
  # OUTPUT
  # Named list; Weight first; tn Location fixed at zero.
  if (length(ParameterValues) != length(DisTypes) || length(Weights) != length(DisTypes))
    stop("Type, physical-parameter, and weight counts must match.")
  DistParams = stats::setNames(vector("list", length(DisTypes)), DisTypes)
  for (i in seq_along(DisTypes)) {
    Fields = .distParameterNames(DisTypes[i], Encoding = TRUE)
    Values = ParameterValues[[i]]
    if (length(Values) != length(Fields)) stop("Wrong parameter count for component ", i, ".")
    # Encoding buffers have a documented positional layout; all distribution code
    # consumes the named representation built at this boundary instead.
    Component = c(Weight = unname(Weights[i]), stats::setNames(as.numeric(Values), Fields))
    if (DisTypes[i] == "tn") Component["Location"] = 0
    DistParams[[i]] = Component[.distParameterNames(DisTypes[i])]
  }
  return(DistParams)
}

.fixedParameterMap = function(DisTypes) {
  # Apply the canonical decoder once to coordinate indices instead of values.
  # Index zero denotes the fixed tn location. Shift by one for the leading
  # zero in .fixedDistParams. All other fields reference physical coordinates.
  K = length(DisTypes)
  Counts = lengths(lapply(DisTypes, .distParameterNames, Encoding = TRUE))
  Positions = split(K + seq_len(sum(Counts)), rep(seq_len(K), Counts))
  lapply(.distParamsFromEncoding(DisTypes, Positions, seq_len(K)), function(I) I + 1L)
}

.fixedDistParams = function(Chromosome, Map) {
  Values = c(0, as.numeric(Chromosome))
  lapply(Map, function(I) stats::setNames(Values[I], names(I)))
}

.distParamsToEncoding = function(DistParams) {
  # Parameters=.distParamsToEncoding(DistParams);
  # DESCRIPTION
  # Extract physical parameters in the optimizer's stable gene order, by NAME.
  # INPUT / OUTPUT
  # DistParams list -> list of numeric vectors; Weight/tn's fixed Location omitted.
  Values = vector("list", length(DistParams))
  for (i in seq_along(DistParams)) {
    Fields = .distParameterNames(names(DistParams)[i], Encoding = TRUE)
    Values[[i]] = DistParams[[i]][Fields]
  }
  return(Values)
}

ToAdaptGauss = function(DistParams) {
  # GaussianModel=ToAdaptGauss(DistParams);
  # DESCRIPTION
  # Convert an exclusively Gaussian model to AdaptGauss's Means/SDs/Weights
  # argument/result format. This is a conversion, not an AdaptGauss GUI call or fit.
  # INPUT
  # DistParams Nonempty canonical list containing only family n, weights summing to 1.
  # OUTPUT
  # list(Means=numeric, SDs=numeric, Weights=numeric), ordered by Gaussian mode/mean.
  # DETAILS
  # Use do.call(AdaptGauss::AdaptGauss, c(list(Data=Data), ToAdaptGauss(DistParams))).
  # Other families are rejected rather than approximated or silently discarded.
  DistParams = SortDistParams(ValidateDistParams(DistParams))
  if (any(names(DistParams) != "n")) stop("ToAdaptGauss requires only Gaussian ('n') components.")
  Weights = GetWeights(DistParams)
  if (abs(sum(Weights) - 1) > 1e-12) stop("Mixture weights must sum to one.")
  return(list(
    Means = vapply(DistParams, `[[`, numeric(1), "Location", USE.NAMES = FALSE),
    SDs = vapply(DistParams, `[[`, numeric(1), "Spread", USE.NAMES = FALSE),
    Weights = Weights))
}

FromAdaptGauss = function(Model) {
  # DistParams=FromAdaptGauss(Model);
  # DESCRIPTION
  # Convert AdaptGauss/EMGauss's Means, SDs, Weights to canonical Gaussian components.
  # INPUT / OUTPUT
  # Model named list -> mode-sorted DistParams. No parameter estimation occurs.
  if (!is.list(Model) || !all(c("Means", "SDs", "Weights") %in% names(Model)))
    stop("Model must contain Means, SDs, and Weights.")
  for (Field in c("Means", "SDs", "Weights")) {
    Value = Model[[Field]]
    if (!is.numeric(Value) || is.complex(Value) || !is.null(dim(Value)) ||
        !length(Value) || any(!is.finite(Value)))
      stop(Field, " must be a nonempty finite numeric vector.")
  }
  if (length(Model$Means) != length(Model$SDs)) stop("Means and SDs must have equal lengths.")
  DistParams = vector("list", length(Model$Means))
  for (i in seq_along(DistParams))
    DistParams[[i]] = c(Weight = unname(Model$Weights[i]), Location = unname(Model$Means[i]), Spread = unname(Model$SDs[i]))
  names(DistParams) = rep("n", length(DistParams))
  if (length(Model$Weights) != length(DistParams)) stop("Weights must match Means and SDs.")
  return(SortDistParams(ValidateDistParams(DistParams)))
}
