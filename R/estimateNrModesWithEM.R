estimateNrModesWithEM = function(Data, maxNrComponents = 7) {

  # V=estimateNrModesWithEM(Data);
  #
  # DESCRIPTION
  # Estimate number of modes through the BIC of several GMM fitted with the EM
  #
  # INPUT
  # Data          [1:n] non-empty numeric vector of finite data
  # maxNrComponents    Positive integer upper bound for candidate components
  #
  # OUTPUT
  # nrModes    Number of Modes
  #
  # Author: Luca Brinkmann 04/2024

  if (!is.numeric(Data) || is.complex(Data) || !is.null(dim(Data)) ||
      length(Data) == 0L || any(!is.finite(Data))) {
    warning("Data must be a non-empty numeric vector of finite values.", call. = FALSE)
  }
  if (!is.numeric(maxNrComponents) || is.complex(maxNrComponents) ||
      length(maxNrComponents) != 1L || !is.finite(maxNrComponents) ||
      maxNrComponents < 1 || maxNrComponents != floor(maxNrComponents)) {
    warning("maxNrComponents must be a single positive integer.", call. = FALSE)
  }

  nrDistinct = length(unique(Data))
  # Constant data (including a single observation) have only one possible mode.
  # Avoid fitting a degenerate Gaussian with zero standard deviation.
  if (nrDistinct == 1L) return(1L)

  # Numeric k-means centers are sampled from distinct data values. Also keep
  # k < n for the default Hartigan-Wong algorithm (k = 1 is supported).
  maxNrComponents = min(maxNrComponents, nrDistinct, length(Data) - 1L)

  BICs = rep(0, maxNrComponents)
  nrComponents = rep(0, maxNrComponents)
  for(i in seq_len(maxNrComponents)) {
    Means = rep(0, i)
    SDs = rep(0, i)
    Weights = rep(0, i)
    KMeansFit = kmeans(Data,i,iter.max=100,nstart = 3)
    Cls = KMeansFit$cluster
    for (j in seq_len(i)){
      Means[j] = mean(Data[Cls==j])
      SDs[j] = sd(Data[Cls==j])
      Weights[j] = sum(Cls==j)
      if (is.na(SDs[j])) {SDs[j] = 0}
    }
    Weights = Weights/length(Cls)
    Var=suppressWarnings(AdaptGauss::EMGauss(Data,K=length(Means), Means, SDs,Weights, 20, fast=TRUE))
    Means = Var$Means
    SDs = Var$SDs
    Weights = Var$Weights
    BICs[i] = AdaptGauss::InformationCriteria4GMM(Data, Means, SDs, Weights)$BIC
    nrComponents[i] = length(which(Weights >= 0.1))
  }

  return(nrComponents[which.min(BICs)])
}
