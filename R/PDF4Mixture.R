PDF4Mixture = function(Data, DistParams, PlotIt = FALSE, log = FALSE, Validate = TRUE) {
  # V=PDF4Mixture(Data, DistParams, PlotIt=FALSE, log=FALSE, Validate=TRUE);
  # DESCRIPTION
  # Evaluate a mixture using named component parameters. Component columns follow
  # increasing mode (median fallback) by default, or input order with Validate=FALSE.
  # INPUT
  # Data        [1:N] Numeric evaluation positions.
  # DistParams  [1:k] Named list of k components. Each numeric vector starts with Weight,
  #             Location and Spread, followed by family-specific parameters.
  #             Codes: "n" (normal), "lnls" (mirrored log-normal), "lnrs" (right-skewed
  #             log-normal), "t" (location-scale t), "tn" (noncentral t) and "sn"
  #             (skew-normal, requires the sn package).
  # PlotIt      (Optional) TRUE plots the mixture density. Default FALSE.
  # log         (Optional) TRUE returns natural log densities. Default FALSE.
  # Validate    (Optional) TRUE (default) validates and orders the components by mode.
  #             FALSE keeps the supplied order for a valid canonical model.
  #             Numerical distribution checks remain active.
  #
  # OUTPUT
  # PDFsComponents  [1:N,1:k] Unweighted densities at each position for each component.
  # PDF             [1:N,1:k] Weighted component densities.
  # PDFmixture      [1:N] Mixture density at each position.
  #                 With log=TRUE all three fields contain natural logarithms.
  # DistParams      [1:k] Components in column order.
  # ComponentOrder  [1:k] Input indices in column order. With Validate=FALSE,
  #                 columns retain input order and the permutation is the identity.
  # DETAILS
  # Weight is read by name. Zero weights contribute zero, also in log mode.
  # Direct log densities and pairwise log-sum-exp avoid premature underflow.
  # Validate and order the model when Validate is TRUE.
  ComponentOrder = seq_along(DistParams)
  if (Validate) {
    DistParams = ValidateDistParams(DistParams, AllowEmpty = TRUE)
    ComponentOrder = OrderDistParams(DistParams)
    DistParams = DistParams[ComponentOrder]
  }
  Weights = GetWeights(DistParams)
  NrComponents = length(DistParams)
  PDFsComponents = matrix(0, length(Data), NrComponents)
  PDF = PDFsComponents
  PDFmixture = rep(0, length(Data))
  if (log) PDFmixture = rep(-Inf, length(Data))
  for (i in seq_len(NrComponents)) {
    PDFsComponents[, i] = .componentDistribution(Data, DistParams[[i]], names(DistParams)[i], "d", log)
    if (log) {
      if (Weights[i] == 0) {
        PDF[, i] = -Inf
      } else {
        PDF[, i] = PDFsComponents[, i] + base::log(Weights[i])
      }
      Maximum = pmax(PDFmixture, PDF[, i])
      Finite = is.finite(Maximum)
      Maximum[Finite] = Maximum[Finite] + log1p(exp(-abs(PDFmixture[Finite] - PDF[Finite, i])))
      PDFmixture = Maximum
    } else {
      if (Weights[i] == 0) {
        PDF[, i] = 0
      } else {
        PDF[, i] = PDFsComponents[, i] * Weights[i]
      }
      PDFmixture = PDFmixture + PDF[, i]
    }
  }
  # Diagnose true zero-density observations in log mode without changing their values.
  if (log && any(PDFmixture == -Inf, na.rm = TRUE))
    .warnLogLikelihoodSupport(Data, DistParams, Weights, PDFmixture)
  if (PlotIt) {
    Index = order(Data)
    Label = "pdf (Superposition of components)"
    if (log) Label = "log pdf (Superposition of components)"
    graphics::plot(Data[Index], PDFmixture[Index], type = "l", xlab = "Data", ylab = Label)
  }
  return(list(PDFsComponents = PDFsComponents, PDF = PDF, PDFmixture = PDFmixture,
    DistParams = DistParams, ComponentOrder = ComponentOrder))
}


# Return the warned observation indices so ICL need not repeat its generic warning.
# This helper is diagnostic only: it never changes data, parameters or computed densities.
.warnLogLikelihoodSupport = function(Data, DistParams, Weights, LogDensity) {
  Unsupported = which(is.finite(Data) & LogDensity == -Inf)
  if (!length(Unsupported)) return(integer())

  Active = which(Weights > 0)
  Types = names(DistParams)[Active]
  if (!length(Active) || length(Types) != length(Active) || anyNA(Types) ||
      !(all(Types == "lnrs") || all(Types == "lnls"))) return(integer())

  # Calculate the support boundary from the physical location of each component.
  Location = vapply(DistParams[Active], function(Component) Component[["Location"]], numeric(1))
  if (any(!is.finite(Location))) return(integer())
  # Use the same zero-location convention as dsymln.
  Location[Location == 0] = .Machine$double.eps
  if (all(Types == "lnrs")) {
    Boundary = min(ifelse(Location < 0, 2 * Location, 0))
    Unsupported = Unsupported[Data[Unsupported] <= Boundary]
    Family = "right-skewed log-normal ('lnrs')"
    Relation = " <= "
  } else {
    Boundary = max(ifelse(Location < 0, 0, 2 * Location))
    Unsupported = Unsupported[Data[Unsupported] >= Boundary]
    Family = "left-skewed log-normal ('lnls')"
    Relation = " >= "
  }
  # A numerical -Inf inside the support is not mislabeled as a support mismatch.
  if (!length(Unsupported)) return(integer())

  warning(
    "A finite log-likelihood cannot be computed for these data: all positive-weight components are ",
    Family, ", and ", length(Unsupported), " observation(s) satisfy x", Relation,
    format(Boundary, digits = 17, trim = TRUE), ", outside the region of positive mixture density. ",
    "Their log mixture density is -Inf; corresponding posterior responsibilities, entropy and ICL ",
    "are undefined (NA). The user must resolve this data/model support mismatch explicitly; ",
    "Affected observation indices (first 10): ",
    paste(Unsupported[seq_len(min(10L, length(Unsupported)))], collapse = ", "), ".",
    call. = FALSE)
  return(invisible(Unsupported))
}
