fitnessMixture = function(DistParams, FitnessFunction, Rho, Lambda, NrComponentGeneblocks,
                           breaks, observedBins, N, kernels, paretoDensity) {
  # DESCRIPTION
  # Calculate the fitness of a decoded mixture model.
  # INPUT
  # DistParams             [1:k] Canonical physical components in active genotype order.
  # FitnessFunction        "chisquare" uses modified chi-square error on b bins.
  #                        "mae" and "rmse" use mean absolute and root mean squared
  #                        density error on the same g grid points.
  # Rho                    Weight of maximum overlap error in [0,1].
  # Lambda                 Weight of combined overlap error in [0,1]. Positive Lambda takes precedence.
  # NrComponentGeneblocks  Number of component blocks before expression or removal.
  ## REQUIRED FOR "chisquare"
  # breaks                 [1:(b+1)] Numeric edges of b bins.
  # observedBins           [1:b] Numeric counts in bin order.
  # N                      Effective sample size including any PDE count offset.
  ## REQUIRED FOR "mae" AND "rmse"
  # kernels                [1:g] Numeric grid points.
  # paretoDensity          [1:g] Numeric Pareto density at the same grid points.
  #
  # OUTPUT
  # Negative error for maximization. Invalid numerical candidates have fitness -Inf.
  # DETAILS
  # The modified chi-square error ignores count differences smaller than two.
  # It uses a minimum expected count of one and divides the result by N.
  # MAE is the mean absolute density difference.
  # RMSE is the square root of the mean squared density difference.
  # Rho weights the maximum weighted overlap error.
  # Lambda weights the mean of the maximum and mean component overlap errors.
  # With positive Lambda, one active component in a larger pool has error 10000.
  # The caller prepares valid model parameters and aligned component columns.
  Weights = GetWeights(DistParams)
  if(length(Weights) == 0 || any(!is.finite(Weights))) return(-Inf)

  Penalized = (Rho > 0 || Lambda > 0) && NrComponentGeneblocks > 1
  if(FitnessFunction == "chisquare") {
    if (missing(breaks) || !length(breaks))
      stop("'chisquare' requires breaks.", call. = FALSE)
    if (missing(observedBins) || !length(observedBins))
      stop("'chisquare' requires observedBins.", call. = FALSE)
    if (missing(N) || !length(N))
      stop("'chisquare' requires N.", call. = FALSE)
    res = BinProb4Mixture(DistParams, breaks, TRUE,
      Validate = FALSE, ReturnComponents = Penalized)
    if(Penalized) {
      binProbs = res$BinProbabilities
      Parts = res$BinProbComponents
    } else binProbs = res
    SimilarityError = chi_square_coefficient(binProbs, observedBins, N)
  } else if(FitnessFunction == "mae" || FitnessFunction == "rmse") {
    if (missing(kernels) || !length(kernels))
      stop("'", FitnessFunction, "' requires kernels.", call. = FALSE)
    if (missing(paretoDensity) || !length(paretoDensity))
      stop("'", FitnessFunction, "' requires paretoDensity.", call. = FALSE)
    V = PDF4Mixture(kernels, DistParams, Validate = FALSE)
    Parts = V$PDF
    if(FitnessFunction == "mae") SimilarityError = mae(V$PDFmixture,paretoDensity)
    else SimilarityError = rmse(V$PDFmixture,paretoDensity)
  } else {
    stop("FitnessFunction must be 'chisquare', 'mae', or 'rmse'.", call. = FALSE)
  }
  if(Penalized) {
    # Positive Lambda selects total overlap and takes precedence over Rho.
    if(Lambda > 0) overlapError = DensityOverlap4Mixture(PDFs = Parts, Total=TRUE, Weights = Weights)
    else overlapError = DensityOverlap4Mixture(PDFs = Parts, Total=FALSE)
    if(Lambda > 0) {
      if(length(Weights) == 1) SimilarityError = 10000
      else SimilarityError = (1-Lambda)*SimilarityError + Lambda*overlapError
    } else SimilarityError = (1-Rho)*SimilarityError + Rho*overlapError
  }

  # A nonfinite error has the lowest fitness.
  if(!is.finite(SimilarityError)) return(-Inf)
  return(-SimilarityError)
}
