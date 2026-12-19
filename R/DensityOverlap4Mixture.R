DensityOverlap4Mixture = function(Data, DistParams, PDFs = NULL,
                                  Total = FALSE, Weights = NULL) {
  # Error = DensityOverlap4Mixture(Data, DistParams)
  # Error = DensityOverlap4Mixture(PDFs = PDFs)
  # DESCRIPTION
  # Calculate the overlap error of weighted mixture components.
  # INPUT
  # Supply Data and DistParams together, or supply PDFs.
  # Data        [1:N] Numeric observations for the Pareto density grid.
  # DistParams  [1:k] Named list of component parameters. Each vector starts with Weight.
  #             Codes: "n" (normal), "lnls" (mirrored log-normal), "lnrs" (right-skewed
  #             log-normal), "t" (location-scale t), "tn" (noncentral t) and "sn"
  #             (skew-normal, requires the sn package).
  # PDFs        [1:g,1:k] Alternative input. Supply weighted densities or bin probabilities
  #             for k components at g positions or bins. NULL (default) uses Data and DistParams.
  # Total       (Optional) FALSE (default) selects the maximum. TRUE combines maximum and mean.
  # Weights     (Optional) [1:k] Component weights in column order for an external matrix.
  #             NULL (default) uses the column count. Only the vector length is used.
  #
  # OUTPUT
  # Scalar overlap error. Fewer than two components give zero.
  # DETAILS
  # Total=FALSE returns the maximum component overlap error.
  # Total=TRUE returns the mean of the maximum and mean component overlap errors.
  # At each position, compare each component with its strongest competitor.
  # The columns of PDFs already include the weights. DistParams takes precedence over Weights.
  HasDistParams = !missing(DistParams) && !is.null(DistParams)
  if (is.null(PDFs) && (missing(Data) || is.null(Data) || !HasDistParams))
    stop("Supply both Data and DistParams, or supply PDFs.", call. = FALSE)
  if (HasDistParams) {
    DistParams = SortDistParams(DistParams)
    Weights = GetWeights(DistParams)
  }
  if (is.null(PDFs)) {
    if (length(DistParams) < 2L) return(0)
    PDE = DataVisualizations::ParetoDensityEstimation(Data)
    PDFs = PDF4Mixture(PDE$kernels, DistParams)$PDF
  }
  if (is.vector(PDFs) || ncol(PDFs) < 2L) return(0)
  if (is.null(Weights)) Weights = rep(0, ncol(PDFs))
  if (length(Weights) != ncol(PDFs)) stop("Weights must align with the supplied PDF columns.")
  return(overlap_error(PDFs, Total, Weights))
}
