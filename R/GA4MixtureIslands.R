GA4MixtureIslands = function(Data,
                            DisTypes = NULL,
                            StartConfig = NULL,
                            Monitor = 0,
                            SelectionMethod="UnbiasedTournament",
                            MutationMethod="Uniform+Focused",
                            CrossoverMethod="LocalArithmetic",
                            PopulationSize=length(DisTypes)*100,
                            NrIslands = 4,
                            nrCores = NULL,
                            MutationRate=0.8,
                            CrossoverRate=0.3,
                            MigrationRate = 0.1,
                            MigrationIter = 50,
                            Elitism=0.1,
                            Generations=length(DisTypes)*200,
                            FitnessFunction = "chisquare",
                            BinningMethod = "FD",
                            ConcurrentInit = FALSE,
                            Rho = 0,
                            LambdaStart = 0,
                            LambdaEnd = 0,
                            ParetoRadiusOrPDE = NULL,
                            ModelSelectionFor = NULL,
                            StartPopulation = NULL,
                            Seed = NULL,
                            Debugging = FALSE, MinComponents = 1L, MaxComponents = Inf) {

  # V=GA4MixtureIslands(Data, DisTypes);
  #
  # DESCRIPTION
  # Fit a mixture model with a genetic algorithm on multiple islands.
  #
  # INPUT
  # Data                [1:N] Finite numeric observations with at least two distinct values.
  # Supply DisTypes or StartConfig$DistParams.
  # DisTypes            [1:k] Character vector of family codes. Use one code per component.
  #                     NULL (default) requires StartConfig$DistParams.
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #                     "sn" - skew-normal (requires the sn package)
  # StartConfig         NULL (default) or a list with DistParams [1:k].
  #                     Required if DisTypes is NULL.
  #                     Each named numeric vector starts with Weight. Optional LowerBounds
  #                     and UpperBounds [1:k] follow the same component and field order.
  # Monitor             (Optional) 0 (default) hides progress. 1 prints each epoch.
  #                     103 updates the GUI.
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
  # PopulationSize      (Optional) Positive integer. Default 100 per component across all islands.
  #                     Each island has max(10, floor(PopulationSize/NrIslands)) members.
  # NrIslands           (Optional) Positive integer number of islands (default 4).
  # nrCores             (Optional) Positive integer worker count, capped at NrIslands.
  #                     NULL (default) uses one fewer than the detected cores, at least one.
  # MutationRate        (Optional) Initial mutation probability per individual in [0,1] (default 0.8).
  # CrossoverRate       (Optional) Crossover probability in [0,1] (default 0.3).
  # MigrationRate       (Optional) Fraction sent per island in [0,1) (default 0.1). Zero disables migration.
  # MigrationIter       (Optional) Positive integer generations per epoch (default 50).
  # Elitism             (Optional) Fraction of top individuals retained (default 0.1).
  # Generations         (Optional) Positive integer number of generations. Default 200 per component.
  # FitnessFunction     (Optional) "chisquare" (default) uses modified chi-square error per observation.
  #                     "mae" uses mean absolute density error on the Pareto density grid.
  #                     "rmse" uses root mean squared density error on the same grid.
  # BinningMethod       (Optional) "FD" (default) uses the Freedman-Diaconis rule. "riskmin" uses
  #                     risk-minimization cross-validation. A positive integer sets the bin count.
  #                     The limit is 120 bins. Fewer than 15 occupied bins trigger PDE-based counts.
  # ConcurrentInit      (Optional) FALSE (default) initializes each island directly. TRUE runs six
  #                     30-generation searches per island before the first epoch.
  #                     A supplied StartPopulation takes precedence.
  # Rho                 (Optional) Weight of the maximum weighted overlap error in [0,1] (default 0).
  #                     A positive overlap coefficient takes precedence in that epoch.
  # LambdaStart         (Optional) Initial weight of the combined overlap error in [0,1] (default 0).
  # LambdaEnd           (Optional) Final weight in [0,1] (default 0). Interpolate across epochs.
  #                     A single epoch uses LambdaStart.
  # ParetoRadiusOrPDE   (Optional) NULL (default), a positive radius or a ParetoDensityEstimation list
  #                     with kernels [1:g] and paretoDensity [1:g] at the same g grid points.
  #                     MAE, RMSE and sparse histograms use this estimate. Automatic radius
  #                     estimation uses at most 5000 observations.
  # ModelSelectionFor   Leave at NULL (default). Use GA4Mixture for BIC selection.
  # StartPopulation     (Optional) NULL (default) or a numeric matrix [1:P,1:d]. Each row holds one
  #                     individual with d genes (weights first, then physical parameters).
  #                     Count three genes per n, lnls or lnrs and four per t, tn or sn.
  #                     P is the actual island size times NrIslands. Consecutive row blocks
  #                     initialize the islands in island order.
  # Seed                (Optional) Integer random seed for reproducibility (default NULL).
  # Debugging           (Optional) TRUE draws component plots and prints diagnostics. Default FALSE.
  # MinComponents       (Optional) Minimum active component count after decoding (default 1).
  # MaxComponents       (Optional) Maximum active component count after decoding (default Inf).
  #
  # OUTPUT
  # Islands             [1:NrIslands] Final results by island, except in GUI mode.
  # DistParams          [1:r] Named numeric vectors for the r retained components,
  #                     ordered by mode. Each vector starts with Weight.
  #                     For a fixed structure without removal, r = k.
  # StartConfig         DistParams and aligned LowerBounds and UpperBounds [1:r].
  # KeptComponentGeneblockIndices
  #                     [1:r] Original chromosome block indices in DistParams order.
  # BestIslandIndex     Index of the island with the highest final fitness.
  #
  # Author: Luca Brinkmann 2026

  if (is.null(DisTypes) && !is.null(StartConfig$DistParams))
    DisTypes = names(StartConfig$DistParams)

  if (!is.null(ModelSelectionFor))
    stop("ModelSelectionFor is not supported by GA4MixtureIslands. Use GA4Mixture.")
  if (!is.logical(ConcurrentInit) || length(ConcurrentInit) != 1L || is.na(ConcurrentInit))
    stop("ConcurrentInit must be TRUE or FALSE.")
  for (Value in list(NrIslands, PopulationSize, Generations, MigrationIter)) {
    if (!is.numeric(Value) || is.complex(Value) || length(Value) != 1L ||
        !is.finite(Value) || Value < 1 || Value != floor(Value))
      stop("NrIslands, PopulationSize, Generations and MigrationIter must be positive integers.")
  }
  if (!is.numeric(MigrationRate) || is.complex(MigrationRate) || length(MigrationRate) != 1L ||
      !is.finite(MigrationRate) || MigrationRate < 0 || MigrationRate >= 1)
    stop("MigrationRate must be in [0,1).")

  iterCounter = 0
  if(MigrationIter >= Generations)
    warning("MigrationIter has to be smaller than Generations")

  # Keep a final partial epoch instead of discarding remaining generations.
  epochIterations = ceiling(Generations/MigrationIter)
  islandSize = max(10, floor(PopulationSize/NrIslands))
  migrants = if (MigrationRate > 0 && NrIslands > 1L) max(1, floor(MigrationRate * islandSize)) else 0L
  if (!is.null(StartPopulation)) {
    Bounds = paramBounds(Data, DisTypes, StartConfig)
    if (!is.matrix(StartPopulation) || !is.numeric(StartPopulation) ||
        is.complex(StartPopulation) || any(!is.finite(StartPopulation)) ||
        nrow(StartPopulation) != islandSize * NrIslands ||
        ncol(StartPopulation) != length(Bounds$lowerBounds))
      stop("StartPopulation must have one row per actual population member and one column per gene.")
  }

  if((LambdaStart > 0 | LambdaEnd > 0) & Rho > 0) {
    message("Lambda and Rho are both > 0. If regularization through Lambda is used, Rho is ignored")
  }

  # Seed migration on the master and preassign a distinct seed to each island/epoch.
  islandSeeds = NULL
  TaskRNGKind = RNGkind()
  if (!is.null(Seed)) set.seed(Seed)
  FitnessData = .prepareGAFitnessData(Data, BinningMethod, FitnessFunction, ParetoRadiusOrPDE)
  if (!is.null(Seed)) {
    islandSeeds = matrix(sample.int(.Machine$integer.max, NrIslands * epochIterations,
                                    replace = FALSE), nrow = NrIslands)
  }
  newPops = list()

  if(!all(requireNamespace("parallel", quietly = TRUE), requireNamespace("doParallel", quietly = TRUE))) {
    warning("packages 'parallel' and 'doParallel' required for parallelization!")
  }

  if (is.null(nrCores)) {
    DetectedCores = parallel::detectCores()
    nrCores = if (is.na(DetectedCores)) 1L else max(1L, DetectedCores - 1L)
  }
  if (!is.numeric(nrCores) || is.complex(nrCores) || length(nrCores) != 1L ||
      !is.finite(nrCores) || nrCores < 1 || nrCores != floor(nrCores))
    stop("nrCores must be a positive integer.")
  nrCores = min(NrIslands, nrCores)
  if (nrCores > 1L) {
    cl = parallel::makeCluster(nrCores)
    on.exit({
      parallel::stopCluster(cl)
      foreach::registerDoSEQ()
    }, add = TRUE)
    doParallel::registerDoParallel(cl)
    RunIslands = foreach::`%dopar%`
  } else {
    RunIslands = foreach::`%do%`
  }

  # Interpolate the overlap coefficient from LambdaStart to LambdaEnd over the epochs.
  islandLambdas = seq(LambdaStart, LambdaEnd, length.out = epochIterations)
  for(i in 1:epochIterations) {
    # Shorten only the last epoch so the total stays at Generations.
    epochGenerations = min(MigrationIter, Generations - iterCounter)
    MasterSeed = if (nrCores == 1L && !is.null(Seed)) get(".Random.seed", envir = .GlobalEnv) else NULL
    islandResults = tryCatch(RunIslands(foreach::foreach(j = seq_len(NrIslands), .errorhandling = "stop"), {
      IslandStart = NULL
      if (i == 1L && !is.null(StartPopulation)) {
        Rows = (j - 1L) * islandSize + seq_len(islandSize)
        IslandStart = StartPopulation[Rows, , drop = FALSE]
      } else if (i > 1L) {
        IslandStart = newPops[[j]]
      }
      TaskSeed = NULL
      if (!is.null(islandSeeds)) {
        TaskSeed = islandSeeds[j, i]
        do.call(RNGkind, as.list(TaskRNGKind))
      }
      ga4MixtureInternal(Data,
                 DisTypes,
                 StartConfig = StartConfig,
                 Monitor = 0,
                 SelectionMethod=SelectionMethod,
                 MutationMethod=MutationMethod,
                 CrossoverMethod=CrossoverMethod,
                 PopulationSize=islandSize,
                 MutationRate=MutationRate,
                 Elitism=Elitism,
                 CrossoverRate=CrossoverRate,
                 Generations=epochGenerations, #Include, but do not overrun, the remainder.
                 FitnessFunction = FitnessFunction,
                 BinningMethod = BinningMethod,
                 ConcurrentInit = ConcurrentInit && i == 1L,
                 Rho = Rho,
                 Lambda = islandLambdas[i], # Lambda
                 ParetoRadiusOrPDE = ParetoRadiusOrPDE,
                 ModelSelectionFor = NULL,
                 StartPopulation = IslandStart,
                 InternalMaxIter = Generations,
                 InternalIterCounter = iterCounter,
                  #  Task-indexed seeds do not depend on which worker executes the island.
                 Seed = TaskSeed, MinComponents = MinComponents, MaxComponents = MaxComponents,
                 FitnessData = FitnessData)
    }), finally = {
      if (!is.null(MasterSeed)) assign(".Random.seed", MasterSeed, envir = .GlobalEnv)
    })

    if (migrants > 0L) {
      pdfs = list()
      # Get the pdf of the top solutions of each island
      for(j in 1:NrIslands) {
        pdfs[[j]] = PDF4Mixture(Data, islandResults[[j]]$DistParams)$PDF
      }
      dists = matrix(Inf, nrow = NrIslands, ncol = NrIslands)
      for(j in 1:NrIslands) {
        for(k in j:NrIslands) {
          if(k != j) {
            D = matrix(Inf, nrow = ncol(pdfs[[j]]), ncol = ncol(pdfs[[k]]))
            for (l in 1:ncol(pdfs[[j]])) {
              for (m in 1:ncol(pdfs[[k]])) {
                D[l, m] = sum(abs(pdfs[[j]][, l] - pdfs[[k]][, m]))
              }
            }
            minCompOverlap = apply(1/length(Data)*D, 1, min)
            # Nearest-component averages are directed; reverse the reduction, not just the indices.
            dists[j, k] = mean(minCompOverlap)
            dists[k, j] = mean(apply(1/length(Data)*D, 2, min))
          }
        }
      }
      nearestIsland = apply(dists, 1, which.min)

      # Distribute migrants
      # Pool all incoming migrants before replacing residents; later senders must not erase earlier ones.
      incoming = vector("list", NrIslands)
      for(j in 1:NrIslands) {
        sender = j
        receiver = nearestIsland[sender]
        migrantIndices = order(islandResults[[sender]]$GA@fitness, decreasing = TRUE)[seq(migrants)]
        migrationPop = islandResults[[sender]]$GA@population[migrantIndices,,drop=FALSE]
        incoming[[receiver]] = rbind(incoming[[receiver]], migrationPop)
      }
      # Start from this epoch's populations, including islands with no incoming migrants.
      newPops = lapply(islandResults, function(result) result$GA@population)
      for(receiver in seq_len(NrIslands)) {
        migrationPop = incoming[[receiver]]
        if(is.null(migrationPop)) next
        # Elitism is a fraction; protect the actual count used by the receiving GA.
        replaceable = setdiff(seq_len(islandResults[[receiver]]$GA@popSize),
                             order(islandResults[[receiver]]$GA@fitness, decreasing = TRUE)[seq_len(islandResults[[receiver]]$GA@elitism)])
        #  Cap pooled immigration at non-elite capacity; sample overflow without privileging the last sender.
        nReplace = min(nrow(migrationPop), length(replaceable))
        if(nReplace == 0) next
        if(nrow(migrationPop) > nReplace) {
          migrationPop = migrationPop[sample.int(nrow(migrationPop), nReplace),,drop=FALSE]
        }
        #  Sample positions, since sample(single_index, ...) can draw protected indices in R.
        replaceIndices = replaceable[sample.int(length(replaceable), nReplace)]
        newPops[[receiver]] = rbind(newPops[[receiver]][-replaceIndices,,drop=FALSE], migrationPop)
      }

    } else {
      newPops = lapply(islandResults, function(result) result$GA@population)
    }

    iterCounter = iterCounter + epochGenerations

    if(Monitor == 103) {
      session = getDefaultReactiveDomain()
      update_busy_bar(session, value = (i/epochIterations)*100)
    }

    if (isTRUE(Debugging)) {
      # Preserve the caller's random state during diagnostic plots and calculations.
      SeedBefore = get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      tryCatch({
        for (k in seq_len(NrIslands)) {
          PlotMixture(Data, islandResults[[k]]$DistParams, SingleComponents = TRUE, main = k)
          print(paste("Island:", k))
          print(DensityOverlap4Mixture(Data, islandResults[[k]]$DistParams, Total = TRUE))
          print(islandResults[[k]]$GA@fitnessValue)
        }
      }, finally = {
        if (!is.null(SeedBefore)) {
          assign(".Random.seed", SeedBefore, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      })
    }

    if (Monitor == 1) message(iterCounter)
  }


  fitnessVals = numeric(NrIslands)
  for(i in 1:NrIslands) {
    fitnessVals[i] = islandResults[[i]]$GA@fitnessValue
  }
  ind = which.max(fitnessVals)
  bestIsland = islandResults[[ind]]

  # ga4MixtureInternal already decoded the winning chromosome under this epoch's
  # Lambda. Do not reconstruct/reorder fields independently or apply another cutoff.
  Result = list(DistParams = bestIsland$DistParams,
    StartConfig = bestIsland$StartConfig,
    KeptComponentGeneblockIndices = bestIsland$KeptComponentGeneblockIndices, BestIslandIndex = ind)
  if (Monitor != 103) Result$Islands = islandResults
  return(Result)
}
