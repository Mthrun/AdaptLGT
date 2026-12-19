GA4Mixture = function(Data,
                      DisTypes = NULL,
                      StartConfig = NULL,
                      Monitor = 1,
                      SelectionMethod="UnbiasedTournament",
                      MutationMethod="Uniform+Focused",
                      CrossoverMethod="LocalArithmetic",
                      PopulationSize=length(DisTypes)*75,
                      MutationRate=0.8,
                      CrossoverRate=0.3,
                      Elitism=0.1,
                      Generations=length(DisTypes)*400,
                      FitnessFunction = "chisquare",
                      BinningMethod = "FD",
                      ConcurrentInit = TRUE,
                      Rho = 0,
                      Lambda = 0,
                      ParetoRadiusOrPDE = NULL,
                      ModelSelectionFor = NULL,
                      StartPopulation = NULL,
                      Seed = NULL, MinComponents = 1L, MaxComponents = Inf){

  # V=GA4Mixture(Data, DisTypes);
  #
  # DESCRIPTION
  # Fit a mixture model with the genetic algorithm in ga4MixtureInternal.
  #
  # INPUT
  # Data                [1:N] Finite numeric observations with at least two distinct values.
  # For a fixed structure, supply DisTypes or StartConfig$DistParams.
  # For model selection, supply ModelSelectionFor.
  # DisTypes            [1:k] Character vector of family codes. Use one code per component.
  #                     NULL (default) uses StartConfig$DistParams or ModelSelectionFor.
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #                     "sn" - skew-normal (requires the sn package)
  # StartConfig         NULL (default) or a list with DistParams [1:k].
  #                     Required for a fixed structure if DisTypes is NULL.
  #                     Each named numeric vector starts with Weight. Optional LowerBounds
  #                     and UpperBounds [1:k] follow the same component and field order.
  # Monitor             (Optional) 0 hides progress. 1 (default) prints each generation.
  #                     The GUI reserves 100 for fitting, 101 for selection and 102 for diagnostics.
  # SelectionMethod     (Optional) "UnbiasedTournament" (default) uses four candidates per tournament.
  #                     "LinearRank" selects by rank. "FitnessProportional" uses linearly scaled fitness.
  #                     "FitnessSharingTournament" shares fitness and uses four candidates.
  #                     "FitnessSharingTournamentRegularization" requires this ordered pool:
  #                     two "lnls", two "lnrs", two "tn", three "n", then two "t".
  # MutationMethod      (Optional) "Uniform" samples the full interval. "NonUniform" reduces the step size.
  #                     "Focused" narrows the interval around the current value.
  #                     "Uniform+Focused" (default) uses uniform mutation for the first 80 percent of
  #                     generations and focused mutation thereafter.
  # CrossoverMethod     (Optional) "LocalArithmetic" (default) mixes parents per coordinate.
  #                     "WholeArithmetic" uses one mixing coefficient. "SinglePoint" uses
  #                     one cut. "Blend" samples from an interval around the parents.
  # PopulationSize      Positive integer. Default 75 individuals per component.
  #                     Required when only ModelSelectionFor supplies the families.
  # MutationRate        (Optional) Initial mutation probability per individual in [0,1] (default 0.8).
  # CrossoverRate       (Optional) Crossover probability in [0,1] (default 0.3).
  # Elitism             (Optional) Fraction of top individuals retained (default 0.1).
  # Generations         Positive integer. Default 400 generations per component.
  #                     Required when only ModelSelectionFor supplies the families.
  # FitnessFunction     (Optional) "chisquare" (default) uses modified chi-square error per observation.
  #                     "mae" uses mean absolute density error on the Pareto density grid.
  #                     "rmse" uses root mean squared density error on the same grid.
  # BinningMethod       (Optional) "FD" (default) uses the Freedman-Diaconis rule. "riskmin" uses
  #                     risk-minimization cross-validation. A positive integer sets the bin count.
  #                     The limit is 120 bins. Fewer than 15 occupied bins trigger PDE-based counts.
  # ConcurrentInit      (Optional) TRUE (default) uses the best of six 30-generation searches.
  #                     FALSE initializes the population directly.
  #                     A supplied StartPopulation takes precedence.
  # Rho                 (Optional) Weight of the maximum weighted overlap error in [0,1] (default 0).
  #                     Positive Lambda takes precedence for a fixed pool.
  # Lambda              (Optional) Weight of the combined overlap error in [0,1] (default 0).
  #                     A positive value removes components with weights at or below 0.06.
  # ParetoRadiusOrPDE   (Optional) NULL (default), a positive radius or a ParetoDensityEstimation list
  #                     with kernels [1:g] and paretoDensity [1:g] at the same g grid points.
  #                     MAE, RMSE and sparse histograms use this estimate. Automatic radius
  #                     estimation uses at most 5000 observations.
  # ModelSelectionFor   Required for model selection. NULL (default) fits a fixed structure.
  #                     Supply one family code or a list [1:m] of candidate vectors,
  #                     e.g. list("n", c("n", "t")).
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #                     "sn" - skew-normal (requires the sn package)
  #                     One code tests one to five components within the specified limits.
  #                     For mixed-sign data, a log-normal family starts at two components.
  #                     With Rho = 0, select the lowest finite BIC. For positive Rho, minimize
  #                     (1-Rho)*BIC/N + Rho*OverlapError using the binned component masses.
  #                     If DisTypes is NULL and no StartConfig supplies it, set positive
  #                     PopulationSize and Generations explicitly for model selection.
  # StartPopulation     (Optional) NULL (default) or a numeric matrix [1:P,1:d]. Each row holds one
  #                     individual with d genes (weights first, then physical parameters).
  #                     Count three genes per n, lnls or lnrs and four per t, tn or sn.
  #                     For a fixed structure, P equals PopulationSize.
  # Seed                (Optional) Integer random seed for reproducibility (default NULL).
  # MinComponents       (Optional) Minimum active component count after decoding (default 1).
  # MaxComponents       (Optional) Maximum active component count after decoding (default Inf).
  #
  # OUTPUT
  # GA                  Object returned by ga() in the GA package.
  # DistParams          [1:r] Named numeric vectors for the r retained components,
  #                     ordered by mode. Each vector starts with Weight.
  #                     For a fixed structure without removal, r = k.
  # StartConfig         DistParams and aligned LowerBounds and UpperBounds [1:r].
  # KeptComponentGeneblockIndices
  #                     [1:r] Original chromosome block indices in DistParams order.
  #
  # Source: DistributionOptimization package.
  #
  # Author: Luca Brinkmann 04/2024
  

  if (is.null(DisTypes) && !is.null(StartConfig$DistParams))
    DisTypes = names(StartConfig$DistParams)

  if(Lambda > 0 & Rho > 0) {
    message("Lambda and Rho are both > 0. If regularization through Lambda is used, Rho is ignored")
  }
  return(
    ga4MixtureInternal(Data,
                        DisTypes,
                        StartConfig,
                        Monitor,
                        SelectionMethod,
                        MutationMethod,
                        CrossoverMethod,
                        PopulationSize,
                        MutationRate,
                        CrossoverRate,
                        Elitism,
                        Generations,
                        FitnessFunction,
                        BinningMethod,
                        ConcurrentInit,
                        Rho,
                        Lambda,
                        ParetoRadiusOrPDE,
                        ModelSelectionFor,
                        StartPopulation,
                        NULL,
                        NULL,
                        Seed, MinComponents = MinComponents, MaxComponents = MaxComponents)
         )

}
