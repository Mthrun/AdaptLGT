
RMS4Mixture = function(Data, DistParams, Kernels, ParetoDensity, ParetoRadius) {
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)

  # V=RMS4Mixture(Data, DistParams);
  #
  # DESCRIPTION
  # Calculate the RMSE of a mixture model, between the PDF and the PDE
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # Kernels        (Optional) numeric vector of kernels, where the pdf is estimated
  # ParetoDensity  (Optional) pre calculated Pareto density estimation
  # ParetoRadius   (Optional) pre-calculated Pareto radius
  #
  # OUTPUT
  # Root mean square error across the evaluation positions.
  #
  # Author: Luca Brinkmann 04/2024

  if(missing(ParetoRadius)) {
    ParetoRadius = DataVisualizations::ParetoRadius(Data)
  }

  if(missing(Kernels) || missing(ParetoDensity)){
    ParetoDensEst = DataVisualizations::ParetoDensityEstimation(Data,paretoRadius=ParetoRadius);
    ParetoDensity = ParetoDensEst$paretoDensity;
    Kernels = ParetoDensEst$kernels
  }
  PDF = PDF4Mixture(Kernels, DistParams)$PDFmixture
  return(sqrt(mean((PDF - ParetoDensity)^2)))
}
