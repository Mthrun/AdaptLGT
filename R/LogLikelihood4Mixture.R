LogLikelihood4Mixture = function(Data, DistParams){
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)

  # V=LogLikelihood4Mixture(Data, DistParams);
  #
  # DESCRIPTION
  # Calculate the log likelihood of a mixture model
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  #
  # OUTPUT
  # Loglikelihood value
  #
  # Author: Luca Brinkmann 04/2024


  PdfForMix = PDF4Mixture(Data,DistParams)
  PDFmixture = PdfForMix$PDFmixture
  PDFmixture[PDFmixture<=0] = NaN
  LogPDF = log(PDFmixture)
  LogLikelihood = sum(LogPDF, na.rm=TRUE)
  return(LogLikelihood)
}
