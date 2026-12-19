InformationCriterion4Mixture=function(Data,DistParams,NrParameters=NULL){
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)
  DisTypes = names(DistParams)


  # V=InformationCriterion4Mixture(Data, DistParams);
  #
  # DESCRIPTION
  # Calculate information criteria for the supplied mixture; do not re-fit it.
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # NrParameters   (Optional) actual number of free parameters in a constrained fit.
  #                NULL counts all component parameters and k-1 free weights; fitted
  #                values of 0 or 1 do not imply that a parameter was fixed.
  #
  # OUTPUT
  # K               Number of parameters
  # AIC             Akaike Informations criterium
  # BIC             Bayes Information criterium
  # LogLikelihood   LogLikelihood of mixture model
  #
  # Author: Luca Brinkmann 04/2024

  nrDistr = length(DisTypes)
  if(is.null(NrParameters)) {
    #  Count each component once; t/tn/sn have 3 parameters, the others 2.
    # A fitted value of 0 or 1 is not a fixed parameter; k weights have k-1 free values.
    nrParams = sum(lengths(lapply(DisTypes, .distParameterNames, Encoding = TRUE))) + max(0, nrDistr-1)
  } else {
    # Only the fitting procedure knows which parameters were actually fixed.
    if(length(NrParameters) != 1 || !is.numeric(NrParameters) || !is.finite(NrParameters) ||
       NrParameters < 0 || NrParameters != floor(NrParameters))
      warning("NrParameters must be a finite non-negative integer")
    nrParams = NrParameters
  }

  #  Use the shared log-density calculation directly; no separate likelihood wrapper.
  PdfForMix = PDF4Mixture(Data, DistParams, log = TRUE)
  # Sum already-logged mixture densities; retain -Inf and undefined contributions.
  LogLikelihood = sum(PdfForMix$PDFmixture)
  N=length(Data)
  AIC=2*nrParams-2*LogLikelihood
  if(N<40)
    AIC = AIC + (2*nrParams*(nrParams+1))/(N-nrParams-1)

  BIC= nrParams*log(N)-2*LogLikelihood

  return(list(K = nrParams, AIC = AIC, BIC = BIC,LogLikelihood = LogLikelihood))
}
