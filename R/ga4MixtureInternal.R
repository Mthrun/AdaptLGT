# Freedman-Diaconis bin count for the GUI and classical histogram fits.
.fdBinCount = function(Data) {
  BinWidth = 2 * stats::IQR(Data) / length(Data)^(1/3)
  if(BinWidth == 0) return(120)
  min(120, ceiling(diff(range(Data)) / BinWidth))
}


.prepareGAFitnessData = function(Data, BinningMethod, FitnessFunction, ParetoRadiusOrPDE) {
  # DESCRIPTION
  # Prepare one histogram and, if necessary, one Pareto density estimate.
  # INPUT
  # Data                [1:N] Finite numeric observations with at least two distinct values.
  # BinningMethod       "FD" (Freedman-Diaconis), "riskmin" (risk cross-validation)
  #                     or a positive bin count.
  # FitnessFunction     "chisquare" (modified chi-square), "mae" (mean absolute error)
  #                     or "rmse" (root mean squared error).
  # ParetoRadiusOrPDE   NULL, a positive radius or a prepared density estimate.
  # OUTPUT
  # Breaks [1:(b+1)] enclose b bins with ObservedBins [1:b] and offset RequiredOffset.
  # Kernels and ParetoDensity are aligned vectors [1:g] for g grid points, or NULL.
  if (!is.numeric(Data) || is.complex(Data) || !is.null(dim(Data)) ||
      length(Data) < 2L || any(!is.finite(Data)) ||
      !is.finite(diff(range(Data))) || diff(range(Data)) <= 0 ||
      !is.finite(stats::sd(Data))) {
    stop("Data must be a finite numeric vector with at least two distinct values.")
  }
  if (!is.character(FitnessFunction) || length(FitnessFunction) != 1L ||
      is.na(FitnessFunction) || !FitnessFunction %in% c("chisquare", "mae", "rmse")) {
    stop("FitnessFunction must be 'chisquare', 'mae', or 'rmse'.")
  }
  if (isTRUE(BinningMethod == "riskmin")) {
    NoBins = riskMinCVforBinNr(Data)$mbest
  } else if (isTRUE(BinningMethod == "FD")) {
    NoBins = .fdBinCount(Data)
  } else if (is.numeric(BinningMethod) && !is.complex(BinningMethod) &&
             length(BinningMethod) == 1L && is.finite(BinningMethod) && BinningMethod >= 1) {
    NoBins = round(BinningMethod)
  } else {
    stop("BinningMethod must be 'FD', 'riskmin', or a bin count >= 1.")
  }
  NoBins = min(NoBins, 120)
  if (length(NoBins) != 1L || !is.finite(NoBins) || NoBins < 1)
    stop("Binning did not produce a positive bin count.")
  Breaks = seq(min(Data), max(Data), length.out = NoBins + 1)
  ObservedBins = hist(Data, breaks = Breaks, plot = FALSE)$counts
  if (length(ObservedBins) != NoBins)
    warning("The histogram returned a different number of bins.")
  LowBinCount = sum(ObservedBins > 0) < 15L

  Kernels = ParetoDensity = NULL
  if (FitnessFunction %in% c("mae", "rmse") || LowBinCount) {
    if (is.null(ParetoRadiusOrPDE)) {
      # Limit the sample for the Pareto radius to 5000 observations.
      Radius = DataVisualizations::ParetoRadius(Data, maximumNrSamples = 5000)
      ParetoRadiusOrPDE = DataVisualizations::ParetoDensityEstimation(Data, paretoRadius = Radius)
    } else if (is.numeric(ParetoRadiusOrPDE) && !is.complex(ParetoRadiusOrPDE) &&
               length(ParetoRadiusOrPDE) == 1L && is.finite(ParetoRadiusOrPDE) &&
               ParetoRadiusOrPDE > 0) {
      ParetoRadiusOrPDE = DataVisualizations::ParetoDensityEstimation(Data,
        paretoRadius = ParetoRadiusOrPDE)
    } else if (!is.list(ParetoRadiusOrPDE)) {
      stop("ParetoRadiusOrPDE must be NULL, a positive radius, or a kernels/paretoDensity list.")
    }
    Kernels = ParetoRadiusOrPDE$kernels
    ParetoDensity = ParetoRadiusOrPDE$paretoDensity
    if (!is.numeric(Kernels) || is.complex(Kernels) || !is.null(dim(Kernels)) ||
        !is.numeric(ParetoDensity) || is.complex(ParetoDensity) || !is.null(dim(ParetoDensity)) ||
        length(Kernels) < 3L || length(Kernels) != length(ParetoDensity) ||
        any(!is.finite(c(Kernels, ParetoDensity))) || any(diff(Kernels) <= 0) ||
        any(ParetoDensity < 0) || !any(ParetoDensity > 0)) {
      stop("PDE needs equally long finite numeric vectors: strictly increasing kernels and nonnegative paretoDensity.")
    }
  }

  RequiredOffset = 0
  if (LowBinCount) {
    # Convert interior density values into pseudo-counts.
    Interior = ParetoDensity[2:(length(ParetoDensity) - 1)]
    if (length(Interior) < 2L || !is.finite(sum(Interior)) || sum(Interior) <= 0)
      stop("PDE binning requires at least two interior kernels and positive finite interior density mass.")
    Probabilities = Interior / sum(Interior)
    # Adjust the effective sample size until each positive pseudo-count is at least one.
    RequiredOffset = ceiling(1 / min(Probabilities[Probabilities > 0]) - length(Data))
    ObservedBins = Probabilities * (length(Data) + RequiredOffset)
    Breaks = seq(Kernels[2], Kernels[length(Kernels) - 1], length.out = length(Interior) + 1)
    NoBins = length(Breaks)
    message("Fewer than 15 occupied bins. Use PDE-based bin counts.")
  }
  if (!is.finite(length(Data) + RequiredOffset) || length(Data) + RequiredOffset <= 0 ||
      any(!is.finite(ObservedBins))) {
    stop("The bin/PDE target produced invalid effective counts.")
  }
  return(list(NoBins = NoBins, Breaks = Breaks, ObservedBins = ObservedBins,
    Kernels = Kernels, ParetoDensity = ParetoDensity, ParetoRadiusOrPDE = ParetoRadiusOrPDE,
    RequiredOffset = RequiredOffset))
}

ga4MixtureInternal = function(Data,
                      DisTypes,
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
                      InternalMaxIter = NULL,
                      InternalIterCounter = NULL,
                      Seed = NULL, MinComponents = 1L, MaxComponents = Inf, FitnessData = NULL){



  # V=ga4MixtureInternal(Data, DisTypes);
  #
  # DESCRIPTION
  # Fit a mixture model using the genetic algorithm.
  #
  # INPUT
  # Data                [1:N] Finite numeric observations with at least two distinct values.
  # DisTypes            [1:k] Character vector of family codes. Use one code per component.
  #                     Use NULL only when ModelSelectionFor supplies the families.
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #                     "sn" - skew-normal (requires the sn package)
  # StartConfig         (Optional) NULL (default) or a list with DistParams [1:k].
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
  # PopulationSize      (Optional) Positive integer. Default 75 per component for a fixed structure.
  # MutationRate        (Optional) Initial mutation probability per individual in [0,1] (default 0.8).
  # CrossoverRate       (Optional) Crossover probability in [0,1] (default 0.3).
  # Elitism             (Optional) Fraction of top individuals retained (default 0.1).
  # Generations         (Optional) Positive integer number of generations. Default 400 per component.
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
  # ModelSelectionFor   Required if DisTypes is NULL. NULL (default) fits a fixed structure.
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
  # StartPopulation     (Optional) NULL (default) or a numeric matrix [1:P,1:d]. Each row holds one
  #                     individual with d genes (weights first, then physical parameters).
  #                     Count three genes per n, lnls or lnrs and four per t, tn or sn.
  #                     For a fixed structure, P equals PopulationSize.
  # InternalMaxIter     (Optional) Total generations over all island epochs (default NULL).
  # InternalIterCounter (Optional) Generations completed before this epoch (default NULL).
  # Seed                (Optional) Integer random seed for reproducibility (default NULL).
  # MinComponents       (Optional) Minimum active component count after decoding (default 1).
  # MaxComponents       (Optional) Maximum active component count after decoding (default Inf).
  # FitnessData         (Optional) Prepared observation target shared by the islands (default NULL).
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

  ########################### ARGUMENT CHECKING ###############################

  minWeight = 0.06

  if(is.null(DisTypes)&&!is.null(ModelSelectionFor)) {
    if(is.list(ModelSelectionFor)) DisTypes = ModelSelectionFor[[1]]
    else DisTypes = ModelSelectionFor
  }

 # Seed the outer run once; nested sequential fits continue its RNG state.
  if(!is.null(Seed)) set.seed(Seed)

  for (Coefficient in list(Rho, Lambda)) {
    if (!is.numeric(Coefficient) || is.complex(Coefficient) || length(Coefficient) != 1L ||
        !is.finite(Coefficient) || Coefficient < 0 || Coefficient > 1)
      stop("Rho and Lambda must be in [0,1].")
  }
  if (!isTRUE(SelectionMethod %in% c("LinearRank", "UnbiasedTournament",
      "FitnessProportional", "FitnessSharingTournament", "FitnessSharingTournamentRegularization")))
    stop("Unknown SelectionMethod.")
  if (!isTRUE(MutationMethod %in% c("Uniform", "NonUniform", "Focused", "Uniform+Focused")))
    stop("Unknown MutationMethod.")
  if (!isTRUE(CrossoverMethod %in% c("SinglePoint", "WholeArithmetic", "LocalArithmetic", "Blend")))
    stop("Unknown CrossoverMethod.")
  if (SelectionMethod == "FitnessSharingTournamentRegularization" &&
      !identical(as.character(DisTypes), c("lnls", "lnls", "lnrs", "lnrs", "tn", "tn", "n", "n", "n", "t", "t")))
    stop("FitnessSharingTournamentRegularization requires the 11-component family pool.")

  nrDistr = length(DisTypes)
  # Check active component limits before starting a search.
  if(!is.numeric(MinComponents) || is.complex(MinComponents) || length(MinComponents) != 1L ||
     !is.finite(MinComponents) || MinComponents < 1 || MinComponents != floor(MinComponents) ||
     !is.numeric(MaxComponents) || is.complex(MaxComponents) || length(MaxComponents) != 1L || is.na(MaxComponents) ||
     MaxComponents < MinComponents || (is.finite(MaxComponents) && MaxComponents != floor(MaxComponents))) {
    warning("Require integer component limits with 1 <= MinComponents <= MaxComponents; the maximum can be Inf.")
    return(NULL)
  }
  if(is.null(ModelSelectionFor) && (nrDistr < MinComponents || (Lambda <= 0 && nrDistr > MaxComponents))) {
    warning("The supplied structure cannot satisfy the active component limits.")
    return(NULL)
  }
  StartWeights = NULL
  StartDistParams = NULL

  if(!is.null(StartConfig)) {
    StartConfig = checkStartConfig(StartConfig, Data, Sort = FALSE)
    if (!identical(names(StartConfig$DistParams), as.character(DisTypes)))
      stop("StartConfig$DistParams must match the fixed DisTypes ComponentGeneblock order.")
  }

  if(!is.null(StartConfig)) {
    StartWeights = GetWeights(StartConfig$DistParams)
    StartDistParams = StartConfig$DistParams
  }

  # All islands use the same observation target when the caller provides it.
  SharedFitnessData = FitnessData
  if (is.null(FitnessData)) {
    FitnessData = .prepareGAFitnessData(Data, BinningMethod,
      FitnessFunction, ParetoRadiusOrPDE)
  }
  NoBins = FitnessData$NoBins
  breaks = FitnessData$Breaks
  observedBins = FitnessData$ObservedBins
  kernels = FitnessData$Kernels
  paretoDensity = FitnessData$ParetoDensity
  ParetoRadiusOrPDE = FitnessData$ParetoRadiusOrPDE
  requiredOffset = FitnessData$RequiredOffset

  MonitorFun <- function(x){
    if(!is.null(InternalMaxIter) & Monitor != 0) {
      warning("GAIslands only allowed for monitoring, with Monitor = 0")

    }
    if(Monitor==0) return("")
    else if(Monitor==1) gaMonitor(x)
    else if(Monitor==102) { # For testing purposes
      gaMonitor(x)

      session = getDefaultReactiveDomain()
      update_busy_bar(session, value = x@iter/x@maxiter*100)

      if(!(x@iter %% 50)){ # Plot model every x iterations


        weightsMat = x@population[,1:length(DisTypes)]

        weightsMat = ifelse(weightsMat < minWeight, 0, 1)

        weightsMat2 = matrix(NA, nrow(weightsMat),5)

        weightsMat2[,1] = rowSums(weightsMat[,1:2])
        weightsMat2[,2] = rowSums(weightsMat[,3:4])
        weightsMat2[,3] = rowSums(weightsMat[,5:6])
        weightsMat2[,4] = rowSums(weightsMat[,7:9])
        weightsMat2[,5] = rowSums(weightsMat[,10:11])


        row_patterns = apply(weightsMat2, 1, paste, collapse="")
        row_counts = table(row_patterns)

        print("lnls, lnrs, tn, n, t")
        print(row_counts)

        message("Plotting the five best Models of different compositions")
        df = data.frame(row_patterns)
        df$fitness = x@fitness
        df$index = 1:length(x@fitness)

        # Keep only the highest Score for each unique Value
        pattern_order <- order(df$row_patterns, -df$fitness, method = "radix", na.last = TRUE)
        best_rows <- pattern_order[!duplicated(df$row_patterns[pattern_order])]
        if (anyNA(df$fitness)) {
          # Retain missing fitness in groups with one individual.
          repeated <- duplicated(df$row_patterns) | duplicated(df$row_patterns, fromLast = TRUE)
          invalid_patterns <- df$row_patterns[repeated & is.na(df$fitness)]
          best_rows <- best_rows[!(df$row_patterns[best_rows] %in% invalid_patterns)]
        }
        df_filtered <- df[best_rows, , drop = FALSE]


        df_filtered = df_filtered[order(df_filtered$fitness, decreasing = T), ]


        for(ind in df_filtered$index[1:min(nrow(df_filtered),5)]) {

          bestSol = x@population[ind,]

          DisplayModel = expressPhenotype_GA(DisTypes, bestSol, minWeight)$DistParams
          if (length(DisplayModel)) PlotMixture(Data, DisplayModel, SingleComponents = TRUE)

        }
      }
    }
    else if(Monitor == 100) { # Only internal use for Shiny
      session = getDefaultReactiveDomain()
      update_busy_bar(session, value = x@iter/x@maxiter*100)
      gaMonitor(x)
    }
    else if(Monitor == 101) { # Only internal use for Shiny
      session = getDefaultReactiveDomain()
      update_busy_bar(session, value = (x@iter/x@maxiter*50)+50)
      gaMonitor(x)
    }
    else warning("Monitore value has to be 0 or 1")

  }



  ########################### FITNESS FUNCTION ################################
  # With no pruning, the weight and physical parameter positions never change.
  if (Lambda <= 0 && is.null(ModelSelectionFor)) FixedMap = .fixedParameterMap(DisTypes)
  fitnessFunction = function(x) {
    # Never pass a malformed/out-of-bounds chromosome into pt()/dt().
    if(length(x) != length(minimums) || any(!is.finite(x)) || any(x < minimums | x > maximums))
      return(-Inf)

    # The validated chromosome bounds permit decoding in genotype order.
    if(Lambda > 0) {
      Params = expressPhenotype_GA(DisTypes, x, minWeight, Validate = FALSE)$DistParams
    } else {
      Params = SetWeights(.fixedDistParams(x, FixedMap), x[seq_len(nrDistr)], Normalize = TRUE)
    }

    # Reject counts outside the requested range before calculating fitness.
    if(length(Params) < MinComponents || length(Params) > MaxComponents)
      return(-Inf)
    # Calculate fitness with the full component count before removal.
    return(fitnessMixture(Params, FitnessFunction, Rho, Lambda,
      NrComponentGeneblocks = length(DisTypes), breaks = breaks, observedBins = observedBins,
      N = length(Data) + requiredOffset, kernels = kernels, paretoDensity = paretoDensity))
  }

  ########################### MUTATION OPERATORS ##############################
  dampendUniform <- function(obj, parent){

    mutate <- parent <- as.vector(obj@population[parent, ])
    if(is.null(InternalMaxIter)) {
      dempeningFactor <- 1 - obj@iter/obj@maxiter
    } else {
      dempeningFactor <- 1 - (obj@iter+InternalIterCounter)/InternalMaxIter
    }

    mutateParameter <- sample(length(parent),1)

    min <- obj@lower[mutateParameter]
    max <- obj@upper[mutateParameter]

    range <- (max-min)*dempeningFactor


    min = mutate[mutateParameter]-range
    max = mutate[mutateParameter]+range

    #  Clamp both interval ends, including for an out-of-bounds parent or a fixed parameter.
    min = pmin(obj@upper[mutateParameter], pmax(obj@lower[mutateParameter], min))
    max = pmin(obj@upper[mutateParameter], pmax(obj@lower[mutateParameter], max))
    if(max < min) max = min

    mutate[mutateParameter] <- runif(1, min, max)
    return(mutate)

  }

  UniformMutation <- function(object, parent, ...){
    mutate = parent = as.vector(object@population[parent, ])
    n = length(parent)

    for(i in 1:sample(1:3,1)){
      j = sample(1:n, size = 1)

      min = object@lower[j]
      max = object@upper[j]

      mutate[j] = runif(1, min, max)
    }
    return(mutate)
  }


  TwoPhaseMutation <- function(obj, parent){
    if(is.null(InternalMaxIter)) {
      switchCondition = obj@iter <= (obj@maxiter*0.8)
    } else {
      switchCondition = obj@iter+InternalIterCounter <= (InternalMaxIter*0.8)
    }

    if(switchCondition){
      res = gareal_raMutation(obj,parent)
    }
    else{
      res = dampendUniform(obj,parent)
    }

    if(any(is.nan(res))){
      message("error in result after two phase mutation")
    }

    return(res)
  }

  # Repair the mutated chromosome to enforce the parameter bounds.
  # Normalize the component weights to a sum of one.
  MutationCorrection = function(MutationMethod, object, parents, ...) {
    res = MutationMethodByNr(MutationMethod, object,parents, ...)

    res = repair_chromosome_cpp(res, minimums, maximums, nrDistr)
    return(res)
  }

  # Enforce the parameter bounds and normalize the weights after crossover.
  CrossoverCorrection = function(CrossoverMethod, object, parents,...) {
    res = CrossoverMethodByNr(CrossoverMethod, object, parents, ...)

    # Repair both crossover children and invalidate their fitness.
    oldChildren = res$children
    res$children = repair_population_cpp(oldChildren, minimums, maximums, nrDistr)
    res$fitness[rowSums(res$children != oldChildren) > 0] = NA_real_
    return(res)
  }




  ########################### SELECTION OPERATORS ##############################

  # Both sharing variants use the same tournament and random-draw order.
  sharingTournament = function(object, distances, q, tournamentSize, winners, alpha) {
    sigma = quantile(as.vector(distances), q)

    popDist = as.matrix(distances)

    selected = rep(NA, object@popSize)

    i = 1
    while(i <= object@popSize){
      s = sample(1:object@popSize, size = tournamentSize)
      fitnessVals = c()
      k = 1
      for(j in s) {
        ind = which(popDist[j,]<=sigma)

        if(sigma > 0) sh = sum(1-(popDist[j,ind]/sigma)^alpha)
        else sh = 1
        fitnessVals[k] = object@fitness[j] * sh
        k = k+1
      }

      winner = s[which.max(fitnessVals)]
      selected[i] = winner
      i = i + winners
    }
    selected = selected[1:object@popSize]

    out <- list(population = object@population[selected, , drop = FALSE],
                fitness = object@fitness[selected])
    return(out)
  }

  # Share fitness among nearby candidates with the fixed eleven-component family pool.
  # Group active weights by family and calculate Euclidean distances.
  # The sharing neighborhood decreases to zero as the optimization progresses.
  fitnessSharingTournamentSelectionRegularization = function(object, tournamentSize=4, winners = 1, alpha = 2, ...) {

    if(is.null(InternalMaxIter)) {
      q = 0.05*(1-object@iter/(object@maxiter-object@maxiter/2.5))
    } else {
      q = 0.05*(1-(object@iter + InternalIterCounter)/(InternalMaxIter-InternalMaxIter/2.5))
    }

    if(q<=0) {
      return(gareal_tourSelection(object,k=4))
    }

    weightsMat = object@population[,1:length(DisTypes)]

    weightsMat[weightsMat < minWeight] = 0

    column_groups <- list(1:2, 3:4, 5:6, 7:9, 10:11)

    weightsMat = sapply(column_groups, function(cols) rowSums(weightsMat[, cols, drop = FALSE]))

    distances = dist(weightsMat)

    sharingTournament(object, distances, q, tournamentSize, winners, alpha)
  }

  # Share fitness among nearby candidates in a variable family pool.
  # Use four candidates per tournament during and after fitness sharing.
  # Sum square-root weights for each family and for the complete model.
  # Use Euclidean distances between the averaged family and total weight sums.
  fitnessSharingTournamentSelection = function(object, tournamentSize=4, winners = 1, alpha = 2, ...) {

    if(is.null(InternalMaxIter)) {
      q = 0.05*(1-object@iter/(object@maxiter-object@maxiter/2.5))
    } else {
      q = 0.05*(1-(object@iter + InternalIterCounter)/(InternalMaxIter-InternalMaxIter/2.5))
    }

    if(q<=0) {
      return(gareal_tourSelection(object,k=4))
    }
    popCompsToKeep = object@population[,1:nrDistr]
    popCompsToKeep[popCompsToKeep <= minWeight] = 0
    squaredWeightSumGrouped = t(rowsum(t(sqrt(popCompsToKeep)), group = DisTypes)) # object@population[,1:nrDistr], nrDistr
    squaredWeightSum = rowSums(sqrt(popCompsToKeep)) # object@population[,1:nrDistr], nrDistr
    distances = dist(0.5*(squaredWeightSum + squaredWeightSumGrouped))

    sharingTournament(object, distances, q, tournamentSize, winners, alpha)
  }

  ########################### GA-OPERATORS SELECTION ############################
  SelectionMethodByNr <- function(object, x, ...){
    if(x == "LinearRank") r <- gareal_lrSelection(object,...)                          # linear rank selection
    else if(x == "UnbiasedTournament") r <- gareal_tourSelection(object,k=4,...)       # unbiased tournament
    else if(x == "FitnessProportional") r <- gareal_lsSelection(object,...)            # fitness proportional selection
    else if(x == "FitnessSharingTournament") r <- fitnessSharingTournamentSelection(object, tournamentSize = 4, ...)
    else if(x == "FitnessSharingTournamentRegularization") {
      if(is.null(InternalMaxIter)) {
        r = fitnessSharingTournamentSelectionRegularization(object,tournamentSize=ceiling(4 + (16) * (object@iter/ object@maxiter)), ...) # unbiased Tournament with fitness sharing, special for HotStart model selection
      } else {
        r = fitnessSharingTournamentSelectionRegularization(object,tournamentSize=ceiling(4 + (16) * ((object@iter+InternalIterCounter)/ InternalMaxIter)), ...) # unbiased Tournament with fitness sharing, special for HotStart model selection
      }
    }
    else warning(paste("Selectionmethod",x,"was not recognized"))

    return(r)
  }
  CrossoverMethodByNr <- function(x, object, parents,...){
    if(x == "SinglePoint") r <- gareal_spCrossover(object,parents,...)          # single point crossover
    else if(x == "WholeArithmetic") r <- gareal_waCrossover(object,parents,...) # whole arithmetic crossover
    else if(x == "LocalArithmetic") r <- gareal_laCrossover(object,parents,...) # local arithmetic crossover
    else if(x == "Blend") r <- gareal_blxCrossover(object,parents,...)          # blend crossover
    else warning(paste("Crossovermethod",x,"was not recognized"))

    return(r)
  }
  MutationMethodByNr <- function(x, o, p, ...){
    if(x == "Uniform") r <- UniformMutation(o,p)                                # uniform random mutation
    else if(x == "NonUniform") {
      # GA's nonuniform mutation uses iter/maxiter; keep its step-size cooling global across epochs.
      # Focused mutations use the full iteration count.
      if(!is.null(InternalMaxIter)) {
        o@iter = o@iter + InternalIterCounter
        o@maxiter = InternalMaxIter
      }
      r <- gareal_nraMutation(o,p)
    }
    else if(x == "Focused") r <- dampendUniform(o,p)                            # restricted uniform mutation
    else if(x == "Uniform+Focused") r <- TwoPhaseMutation(o,p)
    else warning(paste("Mutationmethod",x,"was not recognized"))

    return(r)
  }


  ############################# START POPULATION ##############################
  # heuristical semi random start population
  sortedCustomPopulation <- function(object, ...){
    r = gareal_Population(object,...)

    minData = min(Data)
    maxData = max(Data)
    sdData = sd(Data)
    # Head and tail to remove break at the beginning and the end
    breaks = tail(head(seq(minData,maxData,length.out=nrDistr + 2),-1),-1)

    h = 1
    for(i in 1:nrow(r)){

      for(l in 1:nrDistr) {
        if(!is.null(StartWeights) && length(StartWeights) == nrDistr && h == 1) {
          r[i,l] = StartWeights[l]
        } else {
          r[i,l] = runif(1,object@lower[l],object@upper[l])
        }
      }
      # Repair the weights after all parameter draws.
      # Permute the centers to avoid a dependence on the order of distribution types.
      if(length(breaks) > 1) breaks = sample(breaks, length(breaks))
      k = 1
      j = 1
      for(dis in DisTypes) {
        Fields = .distParameterNames(dis, Encoding = TRUE)
        min1 = object@lower[nrDistr+j]
        min2 = object@lower[nrDistr+j+1]
        max1 = object@upper[nrDistr+j]
        max2 = object@upper[nrDistr+j+1]

        if(dis == "n" || dis == "lnls"  || dis == "lnrs"  || dis == "sn") {
          if(!is.null(StartDistParams[[k]]) && length(StartDistParams[[k]]) >= 3 && h == 1) {
            r[i,(nrDistr+j)] = StartDistParams[[k]][[Fields[1L]]]
            r[i,(nrDistr+j+1)] = StartDistParams[[k]][[Fields[2L]]]

            if(dis == "sn" && all(Fields %in% names(StartDistParams[[k]]))) {
              r[i,(nrDistr+j+2)] = StartDistParams[[k]][[Fields[3L]]]
            }
          } else {
            tmpMean = rnorm(1,breaks[k],(maxData-minData)/(nrDistr*5))
            if(tmpMean < min1 || tmpMean > max1) {
              tmpMean = runif(1, min1,max1)
            }
            r[i,(nrDistr+j)] = tmpMean
            tmpSD = runif(1, 0,(maxData-minData)/(nrDistr*2))
            if(tmpSD < min2 || tmpSD > max2) {
              tmpSD = runif(1, min2,max2)
            }
            r[i,(nrDistr+j+1)] = tmpSD

            if(dis == "sn") {
              # Shape is the third physical coordinate; do not overwrite Location.
              ShapePosition = nrDistr + j + match("Shape", Fields) - 1L
              r[i,ShapePosition] = runif(1, object@lower[ShapePosition], object@upper[ShapePosition])
            }
          }
        }
        if(dis == "t" || dis == "tn") {
          # Both t families copy all three named physical coordinates.
          if(!is.null(StartDistParams[[k]]) && all(Fields %in% names(StartDistParams[[k]])) && h == 1) {
            r[i,(nrDistr+j)] = StartDistParams[[k]][[Fields[1L]]]
            r[i,(nrDistr+j+1)] = StartDistParams[[k]][[Fields[2L]]]
            r[i,(nrDistr+j+2)] = StartDistParams[[k]][[Fields[3L]]]
          } else {
            #  sample(10, 1) draws from 1:10; floor() can turn a valid df < 1 into 0.
            # Preserve integer starts where available; respect fixed and fractional-only intervals.
            if(min1 == max1) df = min1
            else if(ceiling(min1) <= floor(max1))
              df = ceiling(min1) + sample.int(floor(max1) - ceiling(min1) + 1, 1) - 1
            else df = runif(1, min1, max1)
            r[i,(nrDistr+j)] = df
            if(dis == "t" || sdData > 1) {
              tmpLocation = rnorm(1,breaks[k],(maxData-minData)/(nrDistr*5))
            } else {
              tmpLocation = rnorm(1,breaks[k]*(1/sdData),(maxData-minData)/(nrDistr*5))
            }
            if(tmpLocation < min2 || tmpLocation > max2) {
              tmpLocation = runif(1, min2,max2)
            }
            r[i,(nrDistr+j+1)] = tmpLocation

            min3 =  object@lower[nrDistr+j+2]
            max3 = object@upper[nrDistr+j+2]
            #r[i,(nrDistr+j+2)] = rnorm(1, 0,(max(Data)-min(Data))/(nrDistr*3))
            tmpScale = runif(1, 0,(maxData-minData)/(nrDistr*3))
            if(tmpScale < min3 || tmpScale > max3) {
              tmpScale = runif(1, min3,max3)
            }
            r[i,(nrDistr+j+2)] = tmpScale
          }
        }
        k = k + 1
        # Advance by the authoritative family layout, including optional sn.
        j = j + length(Fields)
      }
      h = h + 1
    }

    # Repair the complete initial population.
    return(repair_population_cpp(r, minimums, maximums, nrDistr))
  }


  # Start population optimization
  concurrentPopulation <- function(object, ...){
    populations = list()
    fitness = c()


    iterations = 6

    for(i in 1:iterations){
      V <- ga4MixtureInternal(Data,
                      DisTypes,
                      StartConfig = StartConfig,
                      Monitor = 0,
                      SelectionMethod=SelectionMethod,
                      MutationMethod=MutationMethod,
                      CrossoverMethod=CrossoverMethod,
                      PopulationSize=PopulationSize,
                      MutationRate=MutationRate,
                      Elitism=Elitism,
                      CrossoverRate=CrossoverRate,
                      Generations=30,
                      FitnessFunction = FitnessFunction,
                      BinningMethod = NoBins,
                      ConcurrentInit = F,
                      Rho = Rho,
                      Lambda = Lambda,
                      ParetoRadiusOrPDE = ParetoRadiusOrPDE,
                      ModelSelectionFor = NULL,
                      StartPopulation = NULL,
                      #  Reusing the parent's seed would restart all six fits identically.
                      Seed = NULL, MinComponents = MinComponents, MaxComponents = MaxComponents,
                      FitnessData = SharedFitnessData)

      populations[[i]] = V$GA@population
      fitness[i] = V$GA@fitnessValue

    }

    bestPopulationIndex = which.max(fitness)
    return(populations[[bestPopulationIndex]])
  }

  # Calculate parameter bounds
  bounds = paramBounds(Data, DisTypes, StartConfig)
  # The outer BIC configuration uses a minimum weight of 0.06.
  if(!is.null(ModelSelectionFor)) bounds$lowerBounds[1:length(DisTypes)] = rep(minWeight, length(DisTypes))
  # For Regularization, allow weights to go to zero
  else if(Lambda>0) bounds$lowerBounds[1:length(DisTypes)] = rep(0, length(DisTypes))
  # For normal optimization min weight will take the value it has in start config, or 0.05 as default
  minimums = bounds$lowerBounds
  maximums = bounds$upperBounds
  # Check all bounds after the weight adjustments.
  if(is.null(ModelSelectionFor)) {
    if(nrDistr < 1L || !is.numeric(minimums) || !is.numeric(maximums) ||
       length(minimums) <= nrDistr || length(maximums) != length(minimums) ||
       any(!is.finite(c(minimums, maximums))) || any(minimums > maximums))
      stop("Chromosome bounds must be finite numeric vectors of equal length with lower <= upper.", call. = FALSE)
    lowerWeights = minimums[seq_len(nrDistr)]
    upperWeights = maximums[seq_len(nrDistr)]
    if(any(lowerWeights < 0 | upperWeights > 1) ||
       sum(lowerWeights) - 1 > 1e-12 || 1 - sum(upperWeights) > 1e-12)
      stop("Infeasible weight bounds: require 0 <= lower <= upper <= 1 and sum(lower) <= 1 <= sum(upper).", call. = FALSE)
  }

  if(Monitor==0) ActiveMonitor = NULL
  else ActiveMonitor = MonitorFun

  # Find suitable number of components
  findStartModel = function() {

    populations = list()
    fitness = c()
    maxNrOfComps = 5
    minNrOfComps = 1
    maxNrModels = maxNrOfComps

    models = list()

    gens = 150

    if(is.list(ModelSelectionFor)) {
      bic = rep(Inf, length(ModelSelectionFor))
      models = ModelSelectionFor
      maxNrModels = length(models)
      gens = 200
    } else {
      # For mixed-sign observations, the log-normal family starts at two components.
      if((ModelSelectionFor == "lnls" || ModelSelectionFor == "lnrs")  && min(Data) < 0 && max(Data) > 0) minNrOfComps = 2
      bic = rep(Inf, maxNrOfComps-minNrOfComps+1)
      for(i in minNrOfComps:maxNrOfComps) {
        if(minNrOfComps==2) models[[i-1]] = rep(ModelSelectionFor, i)
        else models[[i]] = rep(ModelSelectionFor, i)
      }
    }

    models = models[lengths(models) >= MinComponents & lengths(models) <= MaxComponents]
    if(!length(models)) {
      warning("No candidate structure satisfies the active component limits.")
      return(NULL)
    }
    bic = rep(Inf, length(models))
    message("Searching suitable model")

    i = 1
    for(types in models){
      V = GA4Mixture(Data,
                     types,
                     Monitor = 0,
                     SelectionMethod=SelectionMethod,
                     MutationMethod="NonUniform", #"Uniform+Focused",
                     CrossoverMethod=CrossoverMethod,
                     PopulationSize=PopulationSize*length(types),
                     MutationRate=MutationRate,
                     Elitism=Elitism,
                     CrossoverRate=CrossoverRate,
                     Generations=gens*length(types),
                     FitnessFunction = FitnessFunction,
                     BinningMethod = NoBins,
                     ConcurrentInit = T,
                     Rho = Rho,
                     Lambda = 0,
                     ParetoRadiusOrPDE = ParetoRadiusOrPDE,
                     ModelSelectionFor = NULL,
                     StartPopulation = NULL,
                     Seed = NULL, MinComponents = MinComponents, MaxComponents = MaxComponents)

      populations[[i]] = V$GA@population
      x = V$GA@solution[1,]
      names(x) = NULL

      #  Decode this candidate with its own types, not the outer model's types.
      extractedSol = expressPhenotype_GA(types, x, NULL)

      # The shared decoder already normalized Weight fields.

      # Equal GA bounds identify fixed parameters (including the default tn scale).
      # Among the unfixed weights, normalization removes one degree of freedom.
      freeParams = V$GA@lower != V$GA@upper
      weightIndices = seq_along(types)
      nrParams = sum(freeParams[-weightIndices]) + max(0, sum(freeParams[weightIndices])-1)
      ic = InformationCriterion4Mixture(Data, extractedSol$DistParams, NrParameters = nrParams)

      # Display the candidate model.
      if(Monitor == 102) PlotMixture(Data, extractedSol$DistParams, SingleComponents = T)

      if (is.finite(ic$BIC)) {
        if (Rho > 0) {
          CDF = CDF4Mixture(breaks, extractedSol$DistParams)
          ComponentProbabilities = diff(CDF$CDFsComponents)
          OverlapError = DensityOverlap4Mixture(PDFs = ComponentProbabilities)
          # Per-observation BIC gives the same ranking after a change of data units.
          if (is.finite(OverlapError))
            bic[i] = (1 - Rho) * ic$BIC / length(Data) + Rho * OverlapError
        } else {
          bic[i] = ic$BIC
        }
      }


      if(Monitor == 101) {
        session = getDefaultReactiveDomain()
        update_busy_bar(session, value = i/maxNrModels * 50)
      }

      message(paste0(round((i/maxNrModels) * 100, 2), "% done"))


      i = i+1
    }

    if (!any(is.finite(bic))) stop("No candidate structure has a finite training selection error.")
    bestPopulationIndex = which.min(bic)

    return(list(Types = models[[bestPopulationIndex]], Pop = populations[[bestPopulationIndex]]))



  }


  ##################################### RUN GA ################################
  # Fit the model, without a component number given or else with the nr of components given, depending on ModelSelectionFor
  if(!is.null(ModelSelectionFor)) {
    resTmp = findStartModel()
    if(is.null(resTmp)) return(NULL)
    types = resTmp$Types
    startPop = resTmp$Pop

    message("Fitting Model")
    V = GA4Mixture(Data,
                   types,
                   Monitor = Monitor,
                   SelectionMethod=SelectionMethod,
                   MutationMethod="Uniform+Focused", # "NonUniform"
                   CrossoverMethod=CrossoverMethod,
                   PopulationSize=PopulationSize*length(types),
                   MutationRate=MutationRate,
                   Elitism=Elitism,
                   CrossoverRate=CrossoverRate,
                   Generations=Generations,
                   FitnessFunction = FitnessFunction,
                   BinningMethod = NoBins,
                   ConcurrentInit = T,
                   Rho = Rho,
                   Lambda = 0,
                   ParetoRadiusOrPDE = ParetoRadiusOrPDE,
                   ModelSelectionFor = NULL,
                   StartPopulation = startPop, MinComponents = MinComponents, MaxComponents = MaxComponents)
    return(V)
  } else {
    tryCatch({
      if(is.null(InternalMaxIter)) {
        mutationCooling = round(Generations/1.2)
      } else {
        mutationCooling = round(InternalMaxIter/1.2)
      }
      sol = ga(type = "real-valued",
               fitness = fitnessFunction,
               lower = minimums, upper = maximums, popSize = PopulationSize, maxiter = Generations,
               monitor = ActiveMonitor,
               pmutation = function(object,...){
                 # ga() restarts iter each epoch; offset this local copy so mutation probability does not restart.
                 if(!is.null(InternalIterCounter)) object@iter = object@iter + InternalIterCounter
                 ga_pmutation(object, p0 = MutationRate,p=0.3, T = mutationCooling)
               },
               mutation = function(object,parents,...) MutationCorrection(MutationMethod,object,parents,...),
               crossover = function(object,parents,...) CrossoverCorrection(CrossoverMethod,object,parents,...),
               selection = function(object,...) SelectionMethodByNr(object,SelectionMethod,...),
               population = function(object, ...){
                 if(!is.null(StartPopulation)) {
                   #  Validate layout and repair every gene before the first fitness evaluation.
                   population = StartPopulation
                   if(!is.matrix(population) || !is.numeric(population) ||
                      nrow(population) != object@popSize || ncol(population) != length(object@lower))
                     stop("StartPopulation must be a numeric matrix with PopulationSize rows and one column per gene.", call. = FALSE)
                   # Repair all initial chromosomes.
                   repair_population_cpp(population, minimums, maximums, nrDistr)
                 } else if(ConcurrentInit) concurrentPopulation(object, ...)
                 else sortedCustomPopulation(object, ...)},
               elitism = base::max(1, round(PopulationSize*Elitism)),
               pcrossover = CrossoverRate)
    },

    interrupt = function(x) message("interrupted"),
    finally = {})

    ############################# PARSE RESULTS ###############################

    #  Do not return an invalid best model when every candidate failed numerically.
    if(!any(is.finite(sol@fitness))) stop("No candidate has a finite fitness; check the parameter bounds and data.", call. = FALSE)
    x = sol@solution[1,]
    names(x) = NULL

    if (Lambda > 0) {
      extractedSol = expressPhenotype_GA(DisTypes, x, minWeight)
    } else {
      extractedSol = expressPhenotype_GA(DisTypes, x, NULL)
    }
    Kept = extractedSol$KeptComponentGeneblockIndices
    # The model is mode-sorted, but the GA population remains in fixed ComponentGeneblock order.
    # Reorder the parameter bounds with the winning chromosome blocks.
    LowerBounds = SetWeights(bounds$LowerBounds, minimums[seq_len(nrDistr)])
    UpperBounds = SetWeights(bounds$UpperBounds, maximums[seq_len(nrDistr)])
    Configuration = list(DistParams = extractedSol$DistParams,
      LowerBounds = LowerBounds[Kept], UpperBounds = UpperBounds[Kept],
      KeptComponentGeneblockIndices = Kept)
    return(list(GA = sol, DistParams = extractedSol$DistParams,
      KeptComponentGeneblockIndices = Kept, StartConfig = Configuration))
  }
}
