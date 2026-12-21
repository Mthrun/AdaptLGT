# Genotype decoding lives in R/expressPhenotype_Xega.R and is
# passed explicitly to workers; fitness/evolution remain separate responsibilities.
.evaluateFitness = function(parm, gene = 0, lF) {
  # Fitness=.evaluateFitness(Genotype, lF=list(penv=list(
  #   Environment=Environment, ExpressPhenotype=expressPhenotype_Xega)));
  #
  # DESCRIPTION
  # Score one expressed mixture with the selected density or histogram error and
  # optional overlap penalty. Reused by xega and to verify the best individual.
  # This is a separate function, not a closure inside the population evolution.
  #
  # INPUT
  # parm                 [1:d] real genotype (xega callback argument name).
  # gene                 (Optional) xega individual. This callback ignores it (default 0).
  # lF                   xega local configuration. lF$penv must contain:
  #                      ExpressPhenotype: the genotype-to-mixture function;
  #                      Environment: expression fields from expressPhenotype_Xega,
  #                      FitnessFunction ("chisquare", "mae" or "rmse"), Rho,
  #                      Lambda, breaks, observedBins, N, kernels, paretoDensity.
  #                      N includes the sample-size offset for PDE-based counts.
  #
  # OUTPUT
  # Fitness              Scalar -SimilarityError: higher is better. Nonfinite
  #                      numerical results or malformed genotypes return -Inf.
  #
  # DETAILS
  # fitnessMixture owns the loss branches. Lambda > 0 uses
  # Total=TRUE overlap and takes precedence over Rho. Otherwise Rho uses
  # Total=FALSE. The error is 10000 when Lambda is positive and only one
  # component of a larger pool is active.
  # The decoder applies the weight floor and normalization before fitness.
  # Lambda affects overlap only. BIC removal occurs after the search.

  # Use one shared prepared environment: all islands in an epoch see the same
  # data target, decoder layout, Rho and Lambda. Do not rebuild a PDE per evaluation.
  Environment = lF$penv$Environment
  # An invalid numerical proposal is a losing individual (-Inf), not a valid
  # score. Configuration/programming errors still propagate as ordinary errors.
  if (!is.numeric(parm) || is.complex(parm) ||
      length(parm) != Environment$GenotypeLength || any(!is.finite(parm)))
    return(-Inf)

  # Decode BEFORE scoring, including required protection, weight repair and
  # the weight floor. Fitness therefore scores the expressed phenotype.
  # Decode the physical parameters in genotype order.
  extSol = lF$penv$ExpressPhenotype(parm, Environment, Validate = FALSE)

  # Pruning can remove too many ComponentGeneblocks. Reject an empty/invalid mixture before
  # passing its types or parameters into the AdaptLGT density routines.
  if (!isTRUE(extSol$Valid)) return(-Inf)
  if (!is.null(Environment$CombinedPrepared))
    return(-.combinedScore(extSol$DistParams, Environment$CombinedPrepared)$Loss)
  # Only genotype interpretation is Xega-specific. Reuse the
  # same fitness function, prepared targets and full-ComponentGeneblock count as the physical GA path.
  return(fitnessMixture(extSol$DistParams, Environment$FitnessFunction,
    Environment$Rho, Environment$Lambda, NrComponentGeneblocks = length(Environment$DisTypes),
    breaks = Environment$breaks, observedBins = Environment$observedBins,
    N = Environment$N, kernels = Environment$kernels, paretoDensity = Environment$paretoDensity))
}

.evolvePopulation = function(Task, Environment, Evolution,
                              ExpressPhenotype, EvaluateFitness) {

  # V=.evolvePopulation(Task, Environment, Evolution,
  #                     expressPhenotype_Xega, .evaluateFitness);
  #
  # DESCRIPTION
  # Continue ONE mixed-structure island population for one migration epoch.
  # Reused across islands, epochs and optional independent restarts.
  #
  # INPUT
  # Task                 Island, Seed, GenerationStart, EpochGenerations and
  #                      Population (list of xega individuals; NEVER NULL), and
  #                      Reevaluate (TRUE after a change in Lambda).
  #                      Seed is an integer or an NDO random state [1:7].
  # Environment          Shared layout/target and CURRENT epoch Lambda.
  # Evolution            ScaleFactor, CrossoverSwap, Verbose.
  # ExpressPhenotype     Repeated genotype decoder, passed explicitly to workers.
  # EvaluateFitness      Separate user-supplied fitness callback, also passed.
  #
  # OUTPUT
  # Population           [1:P] Surviving xega individuals for the next epoch.
  # PopulationFitness    [1:P] Cached fitness for P survivors. Higher fitness is better.
  # PopulationModelIDs   Current expressed structure ID per surviving individual.
  # Genotype, Phenotype  Best current individual (including its active structure).
  # StartFitness         Best incoming fitness under the current epoch objective.
  # Fitness              Verified -SimilarityError of that best individual.
  # Island, Seed         Task identifiers.
  #
  # DETAILS
  # All genotypes have the SAME ComponentGeneblock layout, including dormant parameters.
  # xega DE may select targets/donors from ANY structure within this island.
  # Survivor selection uses the supplied fitness; no per-structure quota exists.
  # A changed Lambda invalidates ALL stored scores before selection, including
  # elite and migrant scores. Genotypes are retained, NOT reinitialized.
  # The function returns the final population, not an all-time archive winner.
  # Library paths are an execution-environment responsibility, not an operator.
  # AdaptLGT and its dependencies must be discoverable in every worker session.
  #

  # Seed this island/epoch task explicitly. Its result does not depend on which
  # worker executes it; the master preassigns distinct seeds before dispatch.
  RNGkind("L'Ecuyer-CMRG")
  if (length(Task$Seed) == 1L) {
    set.seed(Task$Seed)
  } else {
    assign(".Random.seed", Task$Seed, envir = .GlobalEnv)
  }
  # Choose the worker report level before constructing the operator list.
  # Master-only progress (Verbose=1) does not enable per-generation worker output.
  if (Evolution$Verbose == 2L) {
    WorkerVerbose = 2L
  } else {
    WorkerVerbose = 0L
  }
  if (!is.null(Evolution$IslandParameters)) {
    Evolution$ScaleFactor = Evolution$IslandParameters$ScaleFactor[Task$Island]
    Evolution$CrossoverSwap = Evolution$IslandParameters$CrossoverSwap[Task$Island]
  }
  # Count actual callbacks locally, including rejected proposals, also on workers.
  EvaluationCounter = new.env(parent=emptyenv()); EvaluationCounter$Calls = 0L
  BaseEvaluate = EvaluateFitness
  EvaluateFitness = function(...) {
    EvaluationCounter$Calls = EvaluationCounter$Calls + 1L
    BaseEvaluate(...)
  }
  # Build xega's local operator configuration (lF). The penv list carries the
  # problem-specific decoder/fitness; all other entries choose evolution operators.
  # Most xega settings must be functions, so parm(value) supplies a constant callback.
  lF = list(penv = list(f = EvaluateFitness, Environment = Environment,
      ExpressPhenotype = ExpressPhenotype),
    # Use constant differential-mutation strength F and coordinate-swap probability.
    # These control genotype variation, not the mixture weights or fitness coefficients.
    ScaleFactor1 = xegaSelectGene::parm(Evolution$ScaleFactor),
    ScaleFactor = xegaDfGene::xegaDfScaleFactorFactory("Const"),
    UCrossSwap = xegaSelectGene::parm(Evolution$CrossoverSwap),
    # Differential mutation forms a base genotype plus F times a donor difference.
    # Uniform crossover exchanges coordinates; DE replication constructs a trial.
    # Trial coordinates may overshoot [0,1]; the decoder reflects them before scoring.
    MutateGene = xegaDfGene::xegaDfMutateGeneDE,
    CrossGene = xegaDfGene::xegaDfUPCrossGene,
    ReplicateGene = xegaDfGene::xegaDfReplicateGeneDE,
    # Draw donors/targets uniformly from the WHOLE mixed island population.
    # There is no per-distribution-composition mating group.
    SelectGene = xegaSelectGene::SelectGeneFactory("UniformP"),
    SelectMate = xegaSelectGene::SelectGeneFactory("UniformP"),
    SelectionContinuation = xegaSelectGene::parm(TRUE),
    # Accept by fitness, disable pipeline replication, and preserve the best
    # individual through xega's population-level elitism.
    Accept = xegaPopulation::AcceptFactory("Best"),
    Pipeline = xegaSelectGene::parm("NoPipe"),
    Elitist = xegaSelectGene::parm(TRUE),
    # Identity mapping preserves real coordinates. Deterministic evaluation caches
    # fitness for unchanged individuals; all scores must be invalidated if Lambda changes.
    GeneMap = xegaDfGene::xegaDfGeneMapFactory("Identity"),
    DecodeGene = xegaDfGene::xegaDfDecodeGene,
    EvalGene = xegaSelectGene::EvalGeneFactory("Deterministic"),
    # Max=1 requests maximization. Invalid numerical fitness is -Inf, while
    # actual evaluation errors are reported rather than hidden as successful fits.
    Max = xegaSelectGene::parm(1),
    ReportEvalErrors = xegaSelectGene::parm(TRUE),
    CWorstFitness = xegaSelectGene::parm(-Inf),
    # Detailed worker output is optional. pid is zero-based for xega; island IDs
    # in our diagnostics are one-based. Within-island lapply stays sequential to avoid
    # nested process pools; the master parallelizes complete islands.
    Verbose = xegaSelectGene::parm(WorkerVerbose),
    pid = xegaSelectGene::parm(Task$Island - 1L), lapply = base::lapply)

  # Continuation requires a real population, even for the first task.
  # The caller supplies an already initialized population for every task.
  if (is.null(Task$Population)) stop("Population must be initialized before evolution.")
  if (isTRUE(Task$Reevaluate)) {
    # xega's deterministic evaluator skips an individual with evaluated=TRUE.
    # Clear the flag when the objective changes, not after selecting survivors.
    for (IndividualID in seq_along(Task$Population)) {
      Task$Population[[IndividualID]]$evaluated = FALSE
      Task$Population[[IndividualID]]$evalFail = FALSE
    }
  }
  # Evaluate new or invalidated individuals; unchanged cached scores are reused.
  PopulationState = xegaPopulation::xegaEvalPopulation(Task$Population, lF)
  StartFitness = max(PopulationState$fit)
  # Generation zero checks the incoming population without an evolutionary step.
  # Then perform exactly EpochGenerations updates, retaining the same population.
  for (Generation in seq.int(0L, Task$EpochGenerations)) {
    if (Generation > 0L) {
      # ONE call for the WHOLE island, never one call per distribution structure.
      Population = xegaPopulation::xegaNextPopulation(PopulationState$pop,
        PopulationState$fit, lF)
      PopulationState = xegaPopulation::xegaEvalPopulation(Population, lF)
    }
    # Distinguish an evaluation exception from a numerical proposal scoring -Inf.
    # The former stops the run so package/programming failures cannot masquerade as fits.
    if (PopulationState$evalFail > 0)
      stop("An individual caused a fitness evaluation error; see the xega message.")
    # Count the structures for each requested report and at the end of the epoch.
    ReportModels = (Evolution$Verbose == 2L && Generation > 0L) ||
      Generation == Task$EpochGenerations
    if (ReportModels) PopulationModelIDs = integer(length(PopulationState$pop))
    for (IndividualID in seq_along(PopulationState$pop)) {
      Genotype = PopulationState$pop[[IndividualID]]$gene1
      if (any(!is.finite(Genotype))) next
      # Store the bounded representative of the same expressed phenotype.
      # This prevents drift of neutral, out-of-box genes. Fitness is unchanged.
      # Reflection is identical to the decoder's map, so caching remains valid:
      # we change only the stored representation, not its expressed phenotype.
      Outside = Genotype < 0 | Genotype > 1
      Genotype[Outside] = 1 - abs((Genotype[Outside] %% 2) - 1)
      PopulationState$pop[[IndividualID]]$gene1 = Genotype
      if (ReportModels) {
        # Identify the structure in genotype order.
        Phenotype = ExpressPhenotype(Genotype, Environment, Validate = FALSE)
        ModelID = Phenotype$ModelID
        # Every valid expressed structure must have been enumerated for diagnostics.
        # An unknown ID signals a layout/programming error, not a poor fit.
        if (isTRUE(Phenotype$Valid) && (length(ModelID) != 1L || is.na(ModelID)))
          stop("Expressed structure is outside the configured search space.")
        if (isTRUE(Phenotype$Valid)) {
          PopulationModelIDs[IndividualID] = ModelID
        } else {
          PopulationModelIDs[IndividualID] = 0L
        }
      }
    }
    # Verbose=2 prints inside each worker; lines from different workers may interleave.
    # The master also prints epoch summaries, independently of worker console support.
    if (Evolution$Verbose == 2L && Generation > 0L) {
      cat(sprintf("    Island %d | generation %d | %d structures alive | fitness %.8g\n",
        Task$Island, Task$GenerationStart + Generation,
        length(unique(PopulationModelIDs[PopulationModelIDs > 0L])), max(PopulationState$fit)))
      flush.console()
    }
  }
  # Do not return an arbitrary winner from a wholly invalid island population.
  if (!any(is.finite(PopulationState$fit)))
    stop("Island ", Task$Island, " has no finite fitness at Lambda=", Environment$Lambda,
      "; inspect data, parameter bounds, component limits and initialization.")
  # Take the best survivor of this epoch and re-score its expressed genotype.
  # Return the full population as well, so the next epoch continues these individuals.
  Genotype = PopulationState$pop[[which.max(PopulationState$fit)]]$gene1
  Phenotype = ExpressPhenotype(Genotype, Environment)
  # Validate the winning model and put the components in mode order.
  if (!isTRUE(Phenotype$Valid)) stop("Island winner failed phenotype validation or ordering.")
  Fitness = EvaluateFitness(Genotype, lF = lF)
  Direct = 0L
  if (!is.null(Environment$CombinedPrepared)) {
    Score = .combinedScore(Phenotype$DistParams, Environment$CombinedPrepared)
    if (!isTRUE(all.equal(-Score$Loss,Fitness,tolerance=1e-12))) stop("NDO epoch replay differs.")
    Direct = 1L
  }
  out=list(Population = PopulationState$pop, PopulationFitness = PopulationState$fit,
    PopulationModelIDs = PopulationModelIDs, StartFitness = StartFitness,
    Genotype = Genotype, Phenotype = Phenotype, Fitness = Fitness,
    Seed = Task$Seed, Island = Task$Island, Evaluations = EvaluationCounter$Calls,
    DirectEvaluations = Direct, ScaleFactor = Evolution$ScaleFactor, CrossoverSwap = Evolution$CrossoverSwap)
  return(out)
}

.prepareGenotypeLayout = function(Data, DisTypes, Types, OptionalDisTypes,
                                   MinComponents, MaxComponents, MinWeight,
                                   MaxModels, WeightFloor = 0.01) {
  # Layout=.prepareGenotypeLayout(Data, DisTypes, Types, OptionalDisTypes,
  #   MinComponents, MaxComponents, MinWeight, MaxModels, WeightFloor);
  #
  # DESCRIPTION
  # Build the authoritative, fixed genotype layout for one joint mixture search.
  # The same layout is used for initialization, expression, fitness and reporting.
  # No population is created and no random numbers are drawn here.
  #
  # INPUT
  # Data                 [1:N] Finite numeric observations, validated by the caller.
  # DisTypes             [1:r] Character vector of r required components.
  #                      Codes are "n" (normal), "lnls" (mirrored log-normal),
  #                      "lnrs" (right-skewed log-normal), "t" (location-scale t)
  #                      and "tn" (noncentral t, GA fitness mode only).
  # Types                [1:f] Repeatable families from the same codes.
  # OptionalDisTypes     NULL or [1:q] finite pool of those codes, including copies.
  # MinComponents,       Lower and upper ACTIVE component counts.
  # MaxComponents
  # MinWeight            Upper weight threshold for final BIC removal.
  # WeightFloor          (Optional) Lower bound per active weight at any Lambda (default 0.01).
  # MaxModels            Maximum number of allowed initial compositions.
  #
  # OUTPUT
  # GenotypeLayout       One ordinary list containing:
  #   DisTypes, NrRequiredComponentGeneblocks, NrComponentGeneblocks, NrOptionalComponentGeneblocks: fixed ComponentGeneblock allocation;
  #   ExpressionGenes, WeightGenes, ParameterGenes: coordinate positions;
  #   GenotypeLength: length of every individual's real-valued encoding;
  #   ParameterLowerBounds, ParameterUpperBounds, ParameterComponentGeneblockIndices: physical bounds;
  #   FreeParameters, InterpolationLower/Upper, SpreadGenes: encoding information;
  #   Families, ModelIDs, CandidateStructures, ModelLabels: composition identifiers;
  #   OptionalFamilies, OptionalCopies: optional-pool capacities;
  #   MinComponents, MaxComponents, MinWeight: expression constraints;
  #   NrStructures, DataRange, DataSD: counts and initialization summaries.
  #
  # DETAILS
  # Required ComponentGeneblocks form a prefix. Every individual retains every ComponentGeneblock, including
  # currently dormant ones, so the same DE coordinate always has the same meaning.
  # The returned MaxComponents is the largest actually allowed composition.
  # Treat the list as read-only. Environment extends it with data, fitness targets
  # and current Lambda; neither initialization nor evolution rewrites the layout.
  #
  # Enumerate structures ONCE for generation-zero coverage, not for separate
  # optimization runs. The required prefix is present in every structure.
  # Enumerate counts per OPTIONAL family; repeated pool entries specify capacities.
  # Without a finite pool, each family may fill the remaining component budget.
  if (is.null(OptionalDisTypes)) {
    OptionalFamilies = unique(Types)
    OptionalCopies = rep(MaxComponents - length(DisTypes), length(OptionalFamilies))
  } else {
    OptionalFamilies = unique(OptionalDisTypes)
    OptionalCopies = tabulate(match(OptionalDisTypes, OptionalFamilies),
      nbins = length(OptionalFamilies))
  }
  # Start every partial structure with all required copies. Expand only by
  # adding optional copies; required components are never candidates for deletion.
  CandidateStructures = list(DisTypes)
  for (FamilyIndex in seq_along(OptionalFamilies)) {
    ExpandedStructures = list()
    # RemainingCopies is an optimistic count of ComponentGeneblocks still available in later
    # families. It lets us discard partial structures that cannot reach MinComponents.
    RemainingCopies = sum(OptionalCopies[seq_along(OptionalFamilies) > FamilyIndex])
    for (Structure in CandidateStructures) {
      # Limit this family's additions by both its capacity and the remaining budget.
      # Also force enough copies now when later families cannot meet the minimum.
      MaximumCopies = min(OptionalCopies[FamilyIndex], MaxComponents - length(Structure))
      MinimumCopies = max(0L, MinComponents - length(Structure) - RemainingCopies)
      if (MinimumCopies > MaximumCopies) next
      # Each distinct family-count vector is generated once. Permuting identical
      # type copies does not create an additional candidate composition.
      for (NrCopies in seq.int(MinimumCopies, MaximumCopies)) {
        ExpandedStructures[[length(ExpandedStructures) + 1L]] =
          c(Structure, rep(OptionalFamilies[FamilyIndex], NrCopies))
        # Impossible partial structures are pruned above. Each retained partial
        # structure has a completion, so this guard does not reject a small final set.
        if (length(ExpandedStructures) > MaxModels)
          stop("Too many candidate structures; reduce the pool or increase MaxModels.")
      }
    }
    CandidateStructures = ExpandedStructures
  }
  # Keep nonempty allowed structures and order them by component count for
  # stable IDs/reporting. Ordering here does NOT order separate fitting runs.
  CandidateStructures = CandidateStructures[lengths(CandidateStructures) >= MinComponents]
  if (!length(CandidateStructures)) stop("The component limits allow no candidate structure.")
  CandidateStructures = CandidateStructures[order(lengths(CandidateStructures))]
  NrStructures = length(CandidateStructures)
  # Each allowed structure must have room for all active weight floors.
  if (max(lengths(CandidateStructures)) * WeightFloor > 1) {
    warning("The component count and WeightFloor require more than total weight one.")
    return(NULL)
  }

  # Allocate one fixed ComponentGeneblock layout shared by EVERY individual and island.
  # Required ComponentGeneblocks come first, followed by enough optional copies of each family.
  # Unused ComponentGeneblocks remain in the genotype even when the active phenotype is smaller.
  ComponentGeneblockCopies = pmin(OptionalCopies, MaxComponents - length(DisTypes))
  ComponentGeneblockTypes = c(DisTypes, rep(OptionalFamilies, ComponentGeneblockCopies))
  NrComponentGeneblocks = length(ComponentGeneblockTypes)
  NrRequiredComponentGeneblocks = length(DisTypes)
  NrOptionalComponentGeneblocks = NrComponentGeneblocks - NrRequiredComponentGeneblocks
  MaximumActive = max(lengths(CandidateStructures))
  # The supported t families have three parameters per ComponentGeneblock; other families have
  # two. Flattening all ComponentGeneblocks gives one aligned parameter vector for every genotype.
  ParameterNames = lapply(ComponentGeneblockTypes, .distParameterNames, Encoding = TRUE)
  ParameterCounts = lengths(ParameterNames)
  ParameterNames = unlist(ParameterNames, use.names = FALSE)
  # Use AdaptLGT's existing physical parameter bounds. The zero weight bounds
  # passed here do not remove lower/upper bounds for location, scale or DoF.
  Bounds = utils::getFromNamespace("paramBounds", "AdaptLGT")(
    Data, ComponentGeneblockTypes, list(LowerBounds = rep(list(c(Weight = 0)), NrComponentGeneblocks),
             UpperBounds = rep(list(c(Weight = 1)), NrComponentGeneblocks)))
  # paramBounds places weights first; remove that block to isolate physical
  # parameter bounds. ParameterComponentGeneblockIndices maps every remaining parameter back to its ComponentGeneblock.
  Lower = Bounds$lowerBounds[-seq_len(NrComponentGeneblocks)]
  Upper = Bounds$upperBounds[-seq_len(NrComponentGeneblocks)]
  ParameterComponentGeneblockIndices = rep(seq_len(NrComponentGeneblocks), ParameterCounts)
  # Select spreads by their role, independently of their encoding position.
  # Its bounds must be positive to permit the logarithmic encoding below.
  SpreadParameters = which(ParameterNames == "Spread")
  if (any(!is.finite(c(Lower, Upper))) || any(Lower > Upper) || any(Lower[SpreadParameters] <= 0))
    stop("Invalid parameter bounds or nonpositive scale bounds; inspect/rescale Data.")
  # Fixed parameters need no genotype coordinate. Store only indices with
  # upper>lower; the decoder retains all other parameters at their fixed bounds.
  FreeParameters = which(Upper > Lower)
  InterpolationLower = Lower[FreeParameters]
  InterpolationUpper = Upper[FreeParameters]
  # Identify scale coordinates WITHIN the reduced free-parameter vector, then
  # use log bounds. Uniform changes of the gene give multiplicative scale changes.
  SpreadGenes = which(FreeParameters %in% SpreadParameters)
  InterpolationLower[SpreadGenes] = log(InterpolationLower[SpreadGenes])
  InterpolationUpper[SpreadGenes] = log(InterpolationUpper[SpreadGenes])
  # Fix one family ordering, then map each composition to a count-based key.
  # Equivalent ComponentGeneblock permutations share a diagnostic ID without sharing a population quota.
  Families = unique(ComponentGeneblockTypes)
  ModelKeys = character(NrStructures)
  for (ModelID in seq_len(NrStructures)) ModelKeys[ModelID] = paste(
    tabulate(match(CandidateStructures[[ModelID]], Families), nbins = length(Families)), collapse = ":")
  # Construct the coordinate map ONCE. Environment and returned diagnostics use
  # this list directly rather than maintaining separate field-by-field layouts.
  # Required ComponentGeneblocks have weights and parameters but no expression coordinate.
  GenotypeLayout = list(
    NrRequiredComponentGeneblocks = NrRequiredComponentGeneblocks,
    ExpressionGenes = seq_len(NrOptionalComponentGeneblocks),
    WeightGenes = NrOptionalComponentGeneblocks + seq_len(NrComponentGeneblocks),
    ParameterGenes = NrOptionalComponentGeneblocks + NrComponentGeneblocks + seq_along(FreeParameters),
    FreeParameters = FreeParameters, ParameterComponentGeneblockIndices = ParameterComponentGeneblockIndices,
    ParameterLowerBounds = Lower, ParameterUpperBounds = Upper,
    ParameterNames = ParameterNames,
    InterpolationLower = InterpolationLower, InterpolationUpper = InterpolationUpper,
    SpreadGenes = SpreadGenes, Families = Families,
    ModelIDs = stats::setNames(seq_len(NrStructures), ModelKeys),
    MinComponents = MinComponents, MaxComponents = MaximumActive, MinWeight = MinWeight,
    WeightFloor = WeightFloor,
    GenotypeLength = NrOptionalComponentGeneblocks + NrComponentGeneblocks + length(FreeParameters), DisTypes = ComponentGeneblockTypes,
    CandidateStructures = CandidateStructures,
    ModelLabels = vapply(CandidateStructures, paste, character(1), collapse = " + "),
    OptionalFamilies = OptionalFamilies, OptionalCopies = OptionalCopies,
    NrStructures = NrStructures, NrComponentGeneblocks = NrComponentGeneblocks, NrOptionalComponentGeneblocks = NrOptionalComponentGeneblocks,
    DataRange = diff(range(Data)), DataSD = stats::sd(Data))
  # Fixed K alone is insufficient if different component blocks can compete.
  if (NrStructures == 1L && MaximumActive == NrComponentGeneblocks)
    GenotypeLayout$FixedMap = .fixedParameterMap(ComponentGeneblockTypes)
  return(GenotypeLayout)
}

.initializePopulation = function(Data, GenotypeLayout, PopulationSize, Lambda, Seed, CentersByK = NULL,
                                SeedTriples = FALSE) {
  # Initial=.initializePopulation(Data, GenotypeLayout, PopulationSize, Lambda, Seed);
  #
  # DESCRIPTION
  # Initialize one complete mixed-structure population, once per requested restart.
  # Seed every allowed composition with the existing AdaptLGT parameter heuristics.
  # The caller splits the shuffled population across islands; no DE runs occur here.
  #
  # INPUT
  # Data                 [1:N] The same observations used to prepare GenotypeLayout.
  # GenotypeLayout       Read-only output of .prepareGenotypeLayout().
  # PopulationSize       Actual total across all islands, not per composition.
  #                      The caller ensures it can represent every allowed structure.
  # Lambda               Initial fitness coefficient; it does not affect weights.
  # Seed                 Initialization seed or NDO random state [1:7].
  #                      SelectMixtureXega uses L'Ecuyer-CMRG.
  # CentersByK           (Optional) Training centers [1:k] for each count k in the second
  #                      start of the Normalized Density Error and Overlap (NDO) search
  #                      (default NULL).
  # SeedTriples          (Optional) FALSE (default) balances compositions. TRUE seeds all 61
  #                      three-component orders and one extra lnls + n + lnrs in the default NDO pool.
  #
  # OUTPUT
  # Population           [1:PopulationSize] List of xega individuals with evaluated=FALSE.
  # Genotypes            [1:PopulationSize,1:GenotypeLength] Starting real coordinates.
  # ModelIDs             Assigned structure ID for each individual/matrix row.
  #
  # DETAILS
  # With SeedTriples=FALSE, structure counts differ by at most one. A random permutation
  # distributes these representatives across the subsequently created islands.
  # Dormant coordinates are initialized too, so DE may reactivate optional ComponentGeneblocks.
  # Initial and evolved weights use the same WeightFloor.
  # Sampling order is intentional: the same seed must produce the same genotypes.
  # The function reads the layout but never modifies it or the fitness target.
  #

  # Local read-only names keep the numerical steps readable. All definitions
  # come from the authoritative layout; bounds and coordinate maps are not rebuilt.
  CandidateStructures = GenotypeLayout$CandidateStructures
  NrStructures = GenotypeLayout$NrStructures
  NrRequiredComponentGeneblocks = GenotypeLayout$NrRequiredComponentGeneblocks
  NrComponentGeneblocks = GenotypeLayout$NrComponentGeneblocks
  NrOptionalComponentGeneblocks = GenotypeLayout$NrOptionalComponentGeneblocks
  ComponentGeneblockTypes = GenotypeLayout$DisTypes
  OptionalFamilies = GenotypeLayout$OptionalFamilies
  Lower = GenotypeLayout$ParameterLowerBounds
  Upper = GenotypeLayout$ParameterUpperBounds
  ParameterComponentGeneblockIndices = GenotypeLayout$ParameterComponentGeneblockIndices
  ParameterNames = GenotypeLayout$ParameterNames
  FreeParameters = GenotypeLayout$FreeParameters
  SpreadGenes = GenotypeLayout$SpreadGenes
  InterpolationLower = GenotypeLayout$InterpolationLower
  InterpolationUpper = GenotypeLayout$InterpolationUpper
  # Expression needs the fixed layout and current Lambda, not a prepared PDE.
  Environment = c(GenotypeLayout, list(Lambda = Lambda))

  if (length(Seed) == 1L) {
    set.seed(Seed)
  } else {
    assign(".Random.seed", Seed, envir = .GlobalEnv)
  }
  # Give compositions nearly equal initial representation (counts differ by at
  # most one), then shuffle individuals across islands. No fixed quota survives DE.
  ModelOrder = sample.int(NrStructures)
  InitialModelIDs = rep(ModelOrder, length.out = PopulationSize)
  Shuffle = sample.int(PopulationSize)
  InitialModelIDs = InitialModelIDs[Shuffle]
  if (SeedTriples) ModeOrder = character(PopulationSize)
  Population = vector("list", PopulationSize)
  Genotypes = matrix(0, PopulationSize, Environment$GenotypeLength)
  for (IndividualID in seq_len(PopulationSize)) {
    # Choose the seeded composition for this individual and locate its required
    # prefix. For repeated optional families, randomly choose which equivalent ComponentGeneblocks
    # represent the requested copies so ComponentGeneblock order is not always favored.
    Structure = CandidateStructures[[InitialModelIDs[IndividualID]]]
    NrComponents = length(Structure)
    ActiveComponentGeneblockIndices = seq_len(NrRequiredComponentGeneblocks)
    OptionalTypes = Structure[seq_along(Structure) > NrRequiredComponentGeneblocks]
    for (Family in OptionalFamilies) {
      ComponentGeneblockIndices = which(ComponentGeneblockTypes == Family & seq_along(ComponentGeneblockTypes) > NrRequiredComponentGeneblocks)
      NrCopies = sum(OptionalTypes == Family)
      if (NrCopies > 0L)
        ActiveComponentGeneblockIndices = c(ActiveComponentGeneblockIndices, ComponentGeneblockIndices[sample.int(length(ComponentGeneblockIndices), NrCopies)])
    }
    ActiveComponentGeneblockIndices = sort(ActiveComponentGeneblockIndices)
    # Initialize EVERY coordinate, including silent ComponentGeneblock weights/parameters.
    # Dormant genes must be available if mutation reactivates the ComponentGeneblock later.
    Genotype = stats::runif(Environment$GenotypeLength)
    # Nonbinary continuous scores on either side of 0.5 encode the chosen
    # initial structure. DE can cross this boundary in BOTH directions.
    # Place dormant optional scores below 0.5 and selected scores above 0.5.
    # The nonbinary ranges only seed the phenotype; later genes may use all of [0,1].
    Genotype[Environment$ExpressionGenes] = stats::runif(NrOptionalComponentGeneblocks, 0.1, 0.4)
    ExpressedOptional = ActiveComponentGeneblockIndices[ActiveComponentGeneblockIndices > NrRequiredComponentGeneblocks] - NrRequiredComponentGeneblocks
    Genotype[ExpressedOptional] = stats::runif(length(ExpressedOptional), 0.6, 0.9)
    # Seed each active component above the same Lambda-independent floor.
    WeightLower = rep(Environment$WeightFloor, NrComponents)
    InitialWeights = stats::runif(NrComponents, 0.1, 1)
    # Share remaining probability mass using normalized positive random draws.
    # This construction sums to one and respects the active weight floors.
    InitialWeights = WeightLower + (1 - sum(WeightLower)) * InitialWeights / sum(InitialWeights)
    Genotype[Environment$WeightGenes[ActiveComponentGeneblockIndices]] = InitialWeights
    # Assign every dormant ComponentGeneblock a possible center. Active ComponentGeneblocks instead use
    # permuted equally spaced interior data points, following the initialization heuristic.
    Centers = stats::runif(NrComponentGeneblocks, min(Data), max(Data))
    Breaks = seq(min(Data), max(Data), length.out = NrComponents + 2L)[-c(1L, NrComponents + 2L)]
    if (!is.null(CentersByK)) Breaks = CentersByK[[as.character(NrComponents)]]
    Centers[ActiveComponentGeneblockIndices] = Breaks[sample.int(NrComponents)]
    ParameterValues = Lower
    # Initialize each ComponentGeneblock's physical parameters in the existing AdaptLGT order:
    # normal/log-normal use two parameters; t/tn use DoF plus location and scale.
    for (ComponentGeneblockIndex in seq_len(NrComponentGeneblocks)) {
      Positions = which(ParameterComponentGeneblockIndices == ComponentGeneblockIndex)
      Distribution = ComponentGeneblockTypes[ComponentGeneblockIndex]
      IsT = Distribution %in% c("t", "tn")
      # Resolve the physical role by its authoritative name, not by its position.
      # tn has a free noncentrality coordinate; its additive Location stays zero.
      CenterField = "Location"
      if (Distribution == "tn") CenterField = "Noncentrality"
      LocationPosition = Positions[ParameterNames[Positions] == CenterField]
      SpreadPosition = Positions[ParameterNames[Positions] == "Spread"]
      Center = Centers[ComponentGeneblockIndex]
      # Adjust tn noncentrality when the sample standard deviation is below one.
      if (Distribution == "tn" && Environment$DataSD <= 1) Center = Center / Environment$DataSD
      # Perturb the ComponentGeneblock center, then replace any out-of-bounds location draw with
      # a bounded uniform draw. This prevents invalid starting physical parameters.
      Location = stats::rnorm(1, Center, Environment$DataRange / (NrComponents * 5))
      if (Location < Lower[LocationPosition] || Location > Upper[LocationPosition])
        Location = stats::runif(1, Lower[LocationPosition], Upper[LocationPosition])
      # Draw a scale relative to the data range and active component count; t families
      # use a smaller scale. Draw a new value when it is outside the physical bounds.
      if (IsT) {
        SpreadDivisor = 3
      } else {
        SpreadDivisor = 2
      }
      Spread = stats::runif(1, 0, Environment$DataRange / (NrComponents * SpreadDivisor))
      if (Spread < Lower[SpreadPosition] || Spread > Upper[SpreadPosition])
        Spread = stats::runif(1, Lower[SpreadPosition], Upper[SpreadPosition])
      ParameterValues[c(LocationPosition, SpreadPosition)] = c(Location, Spread)
      # Use fixed DoF when bounds coincide; otherwise prefer valid integer starts.
      # If no integer lies inside the interval, draw a real value within it.
      # Only INITIALIZATION prefers integers: DE never rounds evolving DoF parameters.
      if (IsT) {
        Position = Positions[ParameterNames[Positions] == "DegreesOfFreedom"]
        if (Lower[Position] == Upper[Position]) {
          DoF = Lower[Position]
        } else if (ceiling(Lower[Position]) <= floor(Upper[Position])) {
          DoF = ceiling(Lower[Position]) + sample.int(floor(Upper[Position]) - ceiling(Lower[Position]) + 1L, 1L) - 1L
        } else {
          DoF = stats::runif(1, Lower[Position], Upper[Position])
        }
          ParameterValues[Position] = DoF
      }
    }
    # Encode physical starts back into the common real genotype. Log-transform
    # free scales, then invert the decoder's linear interpolation; fixed parameters
    # have no coordinate and are therefore omitted.
    Values = ParameterValues[FreeParameters]
    Values[SpreadGenes] = log(Values[SpreadGenes])
    Genotype[Environment$ParameterGenes] =
      (Values - InterpolationLower) / (InterpolationUpper - InterpolationLower)
    # Clip only possible rounding at [0,1] during encoding, then verify that
    # pruning/decoding still expresses the exact assigned generation-zero composition.
    Genotype = pmin(1, pmax(0, Genotype))
    Decoded = expressPhenotype_Xega(Genotype, Environment)
    if (Decoded$ModelID != InitialModelIDs[IndividualID])
      stop("Initial genotype did not express its assigned structure.")
    if (SeedTriples && NrComponents == 3L)
      ModeOrder[IndividualID] = paste(names(Decoded$DistParams), collapse = "+")
    # Record the actual starting genotype, not just its intended composition.
    # Set evaluated=FALSE so xega computes its first score under the initial Lambda.
    Genotypes[IndividualID, ] = Genotype
    Population[[IndividualID]] = list(evaluated = FALSE, evalFail = FALSE, fit = 0, gene1 = Genotype)
  }
  if (SeedTriples) {
    # Keep one of each observed order in the three complete rounds of 129 structures.
    TripleIDs = which(lengths(CandidateStructures) == 3L)
    Extra = order(Shuffle)[3L * NrStructures + seq_len(13L)]
    Target = rep(NA_character_, PopulationSize)
    Target[Extra[13L]] = "lnls+n+lnrs"
    Permutations = rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
    for (ID in ModelOrder[ModelOrder %in% TripleIDs]) {
      Families = CandidateStructures[[ID]]
      Orders = unique(apply(matrix(Families[Permutations], ncol = 3L), 1, paste, collapse = "+"))
      if (length(Orders) == 1L) next
      Base = which(Shuffle <= 3L * NrStructures & InitialModelIDs == ID)
      Slots = Base[duplicated(ModeOrder[Base])]
      if (length(Orders) == 6L) {
        Slots = c(Slots, Extra[1:3])
        Extra = Extra[-(1:3)]
      }
      Target[Slots] = setdiff(Orders, ModeOrder[Base])
    }
    # Draw triples on streams 3 and 4. Keep the first match for each requested order.
    Triples = GenotypeLayout
    Triples$CandidateStructures = CandidateStructures[TripleIDs]
    Triples$NrStructures = length(TripleIDs)
    Triples$ModelIDs = GenotypeLayout$ModelIDs[TripleIDs]
    Triples$ModelIDs[] = seq_along(TripleIDs)
    DrawSeed = parallel::nextRNGStream(parallel::nextRNGStream(Seed))
    for (Batch in seq_len(20L)) {
      Draw = .initializePopulation(Data, Triples, PopulationSize, Lambda, DrawSeed, CentersByK)
      for (j in seq_len(PopulationSize)) {
        Decoded = expressPhenotype_Xega(Draw$Genotypes[j, ], GenotypeLayout)
        Slot = match(paste(names(Decoded$DistParams), collapse = "+"), Target)
        if (is.na(Slot)) next
        Genotypes[Slot, ] = Draw$Genotypes[j, ]
        Population[[Slot]] = Draw$Population[[j]]
        InitialModelIDs[Slot] = Decoded$ModelID
        Target[Slot] = NA_character_
        if (all(is.na(Target))) break
      }
      if (all(is.na(Target))) break
      DrawSeed = parallel::nextRNGSubStream(DrawSeed)
    }
    if (any(!is.na(Target))) stop("Could not initialize all required three-component orders.")
  }
  # These are raw initialization records, not a formatted result table.
  return(list(Population = Population, Genotypes = Genotypes, ModelIDs = InitialModelIDs))
}

.migratePopulation = function(Data, IslandResults, NrMigrants, NrElite, Seed) {
  # Populations=.migratePopulation(Data, IslandResults, NrMigrants, NrElite, Seed);
  #
  # DESCRIPTION
  # Copy fit individuals between islands using directed component-density similarity.
  # Return the populations that will become parents in the next migration epoch.
  #
  # INPUT
  # Data                 [1:N] Positions at which component PDFs are compared.
  # IslandResults        [1:NrIslands] Results of .evolvePopulation() in island order. Each holds
  #                      Population, PopulationFitness and the best Phenotype.
  #                      All islands must share one layout, target and current Lambda.
  # NrMigrants           Number copied from each sender; resolved by the caller.
  # NrElite              Number of receiving-island residents protected from replacement.
  # Seed                 Integer seed or NDO random state [1:7] for migration.
  #
  # OUTPUT
  # IslandPopulations    [1:NrIslands] Complete populations named by island number.
  #                      Sizes are unchanged; cached scores and dormant genes survive.
  #
  # DETAILS
  # The nearest receiving island is determined by average nearest-component PDF
  # differences. Distances can be asymmetric when component sets differ.
  # Pool all arrivals before replacing any residents; preserve receiving elites.
  # Migration does not change the layout or fitness definition. If Lambda changes
  # next epoch, .evolvePopulation() invalidates all parent and migrant scores.
  # The caller skips migration after the final epoch. No reporting tables are built.
  #

  # Derive populations from their matching fitness/phenotype records rather than
  # accept a second population argument that could be out of sync with those scores.
  NrIslands = length(IslandResults)
  IslandPopulations = stats::setNames(lapply(IslandResults, `[[`, "Population"),
    as.character(seq_len(NrIslands)))
  if (NrIslands < 2L || NrMigrants == 0L) return(IslandPopulations)
  # SelectMixtureXega uses equally sized island subpopulations.
  IslandPopulationSize = length(IslandPopulations[[1L]])
  if (length(Seed) == 1L) {
    set.seed(Seed)
  } else {
    assign(".Random.seed", Seed, envir = .GlobalEnv)
  }
  # Represent each island by the component density curves of its current best
  # phenotype. Different islands may have different numbers and types of components.
  Densities = vector("list", NrIslands)
  for (Island in seq_len(NrIslands)) {
    Phenotype = IslandResults[[Island]]$Phenotype
    Densities[[Island]] = suppressWarnings(AdaptLGT::PDF4Mixture(Data,
      Phenotype$DistParams)$PDF)
  }
  # Infinite diagonal entries exclude self-migration. Nonfinite density pairs
  # are also left at infinity so they cannot accidentally become nearest neighbors.
  IslandDistances = matrix(Inf, NrIslands, NrIslands)
  for (Sender in seq_len(NrIslands - 1L)) {
    for (Receiver in seq.int(Sender + 1L, NrIslands)) {
      if (any(!is.finite(c(Densities[[Sender]], Densities[[Receiver]])))) next
      # Islands may have best phenotypes with DIFFERENT component counts.
      # Build a rectangular distance matrix when active component counts differ.
      # Each entry is the mean absolute difference of two component density curves
      # at the same observed data positions.
      ComponentDistances = matrix(0, ncol(Densities[[Sender]]), ncol(Densities[[Receiver]]))
      for (First in seq_len(nrow(ComponentDistances))) for (Second in seq_len(ncol(ComponentDistances)))
        ComponentDistances[First, Second] = mean(abs(
          Densities[[Sender]][, First] - Densities[[Receiver]][, Second]))
      # Directed nearest-component averages, as in the reference.
      # For sender->receiver, average each sender component's nearest distance.
      # Reverse the reduction for receiver->sender; unequal component sets make this
      # directed distance asymmetric, even though pairwise component distances are symmetric.
      IslandDistances[Sender, Receiver] = mean(apply(ComponentDistances, 1, min))
      IslandDistances[Receiver, Sender] = mean(apply(ComponentDistances, 2, min))
    }
  }
  # Transfer complete genotypes, including expression scores and dormant
  # parameters. No type/structure filter restricts immigration.
  Incoming = vector("list", NrIslands)
  # Each sender copies its fittest migrants to its nearest valid receiver.
  # A sender without a finite neighbor sends none; it still keeps its population.
  for (Sender in seq_len(NrIslands)) {
    if (!any(is.finite(IslandDistances[Sender, ]))) next
    Receiver = which.min(IslandDistances[Sender, ])
    MigrantIndices = order(IslandResults[[Sender]]$PopulationFitness,
                            decreasing = TRUE)[seq_len(NrMigrants)]
    # Append arrivals before any receiver replacements, so multiple senders cannot
    # overwrite each other's incoming migrants.
    Incoming[[Receiver]] = c(Incoming[[Receiver]], IslandPopulations[[Sender]][MigrantIndices])
  }
  # Pool ALL arrivals before replacing residents. A later sender must
  # not overwrite earlier arrivals, and the protected elite survives.
  for (Receiver in seq_len(NrIslands)) {
    Migrants = Incoming[[Receiver]]
    if (!length(Migrants)) next
    # Exclude receiver elites from replacement. Cap the number of arrivals at the
    # remaining capacity, and randomly subsample excess migrants without sender-order bias.
    Protected = order(IslandResults[[Receiver]]$PopulationFitness,
                       decreasing = TRUE)[seq_len(NrElite)]
    Replaceable = setdiff(seq_len(IslandPopulationSize), Protected)
    NrReplace = min(length(Migrants), length(Replaceable))
    if (NrReplace == 0L) next
    if (length(Migrants) > NrReplace) Migrants = Migrants[sample.int(length(Migrants), NrReplace)]
    # Sample POSITIONS in Replaceable, then index it. This avoids R's sample(x,1)
    # special case when a length-one numeric x would be treated as the range 1:x.
    Positions = Replaceable[sample.int(length(Replaceable), NrReplace)]
    # Copy whole xega individuals, including dormant genes and cached scores.
    # All islands share the current target/Lambda; a later Lambda change invalidates
    # these migrant scores together with the receiving parents.
    IslandPopulations[[Receiver]][Positions] = Migrants
  }
  return(IslandPopulations)
}

.pruneXegaBIC = function(Data, Genotype, Environment, RelativeTolerance = 1e-5) {
  # Remove one optional component at a time. Keep all distribution parameters fixed.
  # INPUT
  # Data                 [1:N] Training observations for the BIC comparison.
  # Genotype             [1:d] Encoded candidate with d genes.
  # Environment          Matching genotype layout and fitness settings.
  # RelativeTolerance    (Optional) Minimum relative BIC improvement (default 1e-5).
  # OUTPUT
  # Retained genotype [1:d], phenotype, BIC values and accepted removal steps.
  Phenotype = expressPhenotype_Xega(Genotype, Environment)
  BIC = ICL4Mixture(Data, Phenotype$DistParams)$BIC
  BeforeBIC = BIC
  Steps = data.frame(ComponentGeneblockID = integer(), Weight = numeric(),
    BICBefore = numeric(), BICAfter = numeric())
  while(is.finite(BIC) && length(Phenotype$DistParams) > Environment$MinComponents) {
    IDs = Phenotype$KeptComponentGeneblockIndices
    Weights = GetWeights(Phenotype$DistParams)
    Candidates = which(IDs > Environment$NrRequiredComponentGeneblocks &
      Weights >= Environment$WeightFloor - 1e-12 & Weights <= Environment$MinWeight + 1e-12)
    Best = NULL
    BestBIC = BIC
    for(j in Candidates) {
      Keep = seq_along(IDs) != j
      Trial = Genotype
      # Encode the retained structure so the returned genotype can replay it.
      Trial[Environment$ExpressionGenes] = 0
      Optional = IDs[Keep & IDs > Environment$NrRequiredComponentGeneblocks] -
        Environment$NrRequiredComponentGeneblocks
      Trial[Environment$ExpressionGenes[Optional]] = 1
      Trial[Environment$WeightGenes[IDs[Keep]]] = Weights[Keep] / sum(Weights[Keep])
      P = expressPhenotype_Xega(Trial, Environment)
      if(!isTRUE(P$Valid)) next
      CandidateBIC = ICL4Mixture(Data, P$DistParams)$BIC
      if(is.finite(CandidateBIC) && CandidateBIC < BestBIC) {
        Best = list(Genotype = Trial, Phenotype = P, Removed = IDs[j], Weight = Weights[j])
        BestBIC = CandidateBIC
      }
    }
    # Compare the best removal with the current model, not with another trial.
    if(is.null(Best) || BIC - BestBIC <= RelativeTolerance * max(1, abs(BIC))) break
    Steps[nrow(Steps) + 1L, ] = list(Best$Removed, Best$Weight, BIC, BestBIC)
    Genotype = Best$Genotype
    Phenotype = Best$Phenotype
    BIC = BestBIC
  }
  list(Genotype = Genotype, Phenotype = Phenotype, BICBefore = BeforeBIC,
    BICAfter = BIC, RelativeTolerance = RelativeTolerance, Steps = Steps)
}

SelectMixtureXega = function(
    Data, DisTypes = NULL,
    Types = NULL,
    OptionalDisTypes = NULL,
    MinComponents = max(1L, length(DisTypes)),
    MaxComponents = max(3L, length(DisTypes)), MinWeight = 0.06,
    NrIslands = 4L, PopulationSize = NULL, Generations = NULL, Restarts = 1L,
    MigrationIter = 50L, MigrationRate = 0.1,
    ScaleFactor = 0.6, CrossoverSwap = 0.5,
    Seed = NULL, MaxModels = 1000L, Verbose = TRUE,
    nrCores = NULL, Elitism = 0.1,
    FitnessFunction = "chisquare", BinningMethod = "FD",
    Rho = 0, Lambda = 0, ParetoRadiusOrPDE = NULL,
    LambdaStart = Lambda, LambdaEnd = Lambda, WeightFloor = 0.01,
    Search = c("DE_GAfitness", "DE_NDO_withLocalSearch", "original", "combined"),
    LocalBudget = 50000L, EarlyStop = FALSE) {
  # V=SelectMixtureXega(Data, OptionalDisTypes=c("n", "n", "t"),
  #                    LambdaStart=0.1, LambdaEnd=0.05);
  #
  # DESCRIPTION
  # Find a mixture with differential evolution across mixed island populations.
  # Both modes use island differential evolution (DE).
  # DE_GAfitness uses the fitness function of the genetic algorithm (GA).
  # It can remove small optional components by BIC after evolution.
  # The Normalized Density Error and Overlap (NDO) score weights both terms equally.
  # DE_NDO_withLocalSearch uses this score and refines candidates locally.
  #
  # INPUT
  # Data                 [1:N] Finite numeric observations with at least two distinct values.
  # DisTypes             (Optional) [1:r] Character codes for r components that must stay active.
  #                      Repeat codes for multiple copies. NULL (default) requires none.
  #                      NDO mode requires NULL or character().
  #                      "n" - normal (Gaussian)
  #                      "lnls" - left-skewed (mirrored) log-normal
  #                      "lnrs" - right-skewed log-normal
  #                      "t" - location-scale Student t
  #                      "tn" - noncentral t (GA fitness mode only)
  # Types                (Optional) [1:f] Character vector of f repeatable families from the codes above.
  #                      Use "n", "lnls", "lnrs", "t" or, in GA fitness mode only, "tn".
  #                      Omit for "n", "lnls", "lnrs", "t" in GA fitness mode with empty DisTypes.
  #                      With required components, omission gives character().
  #                      Explicit NULL supplies no repeatable families.
  # OptionalDisTypes     (Optional) [1:q] Character vector of q optional copies.
  #                      Use "n", "lnls", "lnrs", "t" or, in GA fitness mode only, "tn".
  #                      Each occurrence permits one copy. Omit Types when supplying this vector.
  #                      GA fitness mode defaults to NULL. When both pools are omitted,
  #                      NDO mode offers four "n" and two each of "lnls", "lnrs", "t".
  # MinComponents        (Optional) Minimum active count. The default is 2 in NDO mode
  #                      and max(1,length(DisTypes)) in GA fitness mode. The single-family
  #                      reference for normalization is independent of this limit.
  # MaxComponents        (Optional) Maximum active count. Default max(3,length(DisTypes)) in GA fitness mode,
  #                      9 in NDO mode.
  # MinWeight            (Optional) Weight threshold in [0,1) for BIC removal in GA fitness mode
  #                      (default 0.06).
  #                      Remove only if training BIC decreases. Required copies remain.
  # WeightFloor          (Optional) Minimum active weight in (0,1] at any Lambda (default 0.01).
  # NrIslands            (Optional) Number of subpopulations (default 4). NDO mode accepts only 4.
  # PopulationSize       (Optional) Total population. NULL selects 400 in NDO mode.
  #                      In GA fitness mode, NULL gives 100*K, increased as needed to seed all structures.
  #                      K is the maximum active count. Each island uses
  #                      max(10,floor(PopulationSize/NrIslands)) individuals.
  # Generations          (Optional) Generations per start. NULL gives 200*K in GA fitness mode
  #                      or 750 in NDO mode.
  # Restarts             (Optional) Independent searches with fresh populations. Default 1 in GA fitness mode.
  #                      NDO mode uses 2 when omitted and accepts only 2.
  # MigrationIter        (Optional) Generations per epoch (default 50 for GA fitness, 25 for NDO).
  #                      Keep the last partial epoch.
  # MigrationRate        (Optional) Migrating island fraction [0,1), default 0.1; 0 disables it.
  # ScaleFactor          (Optional) DE mutation multiplier (0,2], default 0.6.
  # CrossoverSwap        (Optional) DE coordinate-swap probability (0,1), default 0.5.
  # Seed                 (Optional) Nonnegative integer. NULL (default) uses the current RNG
  #                      to draw the seed in NDO mode or the task seeds in GA fitness mode.
  #                      Each NDO start has its own stream, independent of Generations.
  # MaxModels            (Optional) Initialization structure-count limit, default 1000.
  # Verbose              (Optional) TRUE/1 (default): master epoch progress, fitness/error and
  #                      current Lambda; 2 also prints worker generation progress.
  #                      FALSE/0 suppresses progress, not errors/warnings.
  # nrCores              (Optional) NULL uses max(1,detectCores()-1) in GA fitness mode or 1 in NDO mode.
  #                      NrIslands limits the worker count.
  # Elitism              (Optional) Fraction protected from immigration, default 0.1;
  #                      within generations DE uses Best acceptance/single-best elitism.
  # FitnessFunction      (Optional) "chisquare" (default) uses modified chi-square error in GA fitness mode.
  #                      "mae" and "rmse" use mean absolute and root mean squared density error.
  #                      NDO mode requires "chisquare" and normalizes histogram error.
  # BinningMethod        (Optional) "FD" (default, Freedman-Diaconis), "riskmin" (risk cross-validation)
  #                      or a positive bin count.
  #                      With fewer than 15 occupied bins, GA fitness mode uses PDE-based counts.
  #                      NDO mode uses 40 to 120 histogram bins.
  # Rho                  (Optional) Overlap coefficient [0,1], default 0; ignored where Lambda>0.
  # Lambda               (Optional) Constant coefficient in [0,1] (default 0 in GA fitness mode).
  #                      Use either Lambda OR LambdaStart/LambdaEnd, not both.
  # LambdaStart          (Optional) First-epoch coefficient (defaults to Lambda).
  # LambdaEnd            (Optional) Last-epoch coefficient (defaults to Lambda).
  #                      As in GA4MixtureIslands: seq(LambdaStart,LambdaEnd,
  #                      length.out=ceiling(Generations/MigrationIter)). A single
  #                      epoch uses LambdaStart (R's seq behavior). Every island
  #                      uses the same Lambda within an epoch. GA fitness mode defaults to 0
  #                      and still enforces the weight floor and BIC removal rule.
  #                      NDO mode fixes Lambda at 0.5 and Rho at 0.
  # Search               (Optional) "DE_GAfitness" (default) uses fitnessMixture.
  #                      "DE_NDO_withLocalSearch" uses NDO and local refinement.
  #                      Earlier names "original" and "combined" still select these modes,
  #                      respectively. Settings$Search records the current name.
  # LocalBudget          (Optional) Maximum local evaluations in NDO mode (integer >= 10, default 50000).
  # EarlyStop            (Optional) FALSE (default) uses all generations. TRUE stops each NDO
  #                      start after three consecutive epochs with the same two leading K in
  #                      the same order and both archived fitness gains below 1e-7 per epoch.
  #                      TRUE also seeds 12 + 1 with the default pool, K = 2 to 9 and 400
  #                      individuals. Other populations keep the balanced initialization.
  # ParetoRadiusOrPDE    (Optional) NULL (default), a positive radius or a list with kernels [1:g] and
  #                      paretoDensity [1:g] at the same g grid points in GA fitness mode.
  #                      The master prepares one target. Radius estimation uses up to 5000 observations.
  #
  # OUTPUT
  # StartConfig          Bounds and block indices [1:k] for the k returned components.
  # DistParams           [1:k] Same mixture in mode order (median fallback).
  # Fitness,            Negative loss and positive loss of the returned model.
  # SimilarityError
  # Genotype            [1:d] Real vector of d genes that replays the returned model.
  # RawWeights          [1:NrComponentGeneblocks] Weights for all blocks, including silent blocks.
  # BestFitness         Same returned model, genotype and fitness as the top-level fields.
  # EvolutionWinner     Winner before BIC removal or local refinement.
  # Pruning             GA fitness mode records BIC before and after removal and accepted steps.
  # SelectedModelID     Composition ID after BIC removal or local refinement.
  # Components          One row per returned component with block ID, family, required status,
  #                     raw and final weights.
  # ModelTable          FITNESS-sorted summaries of FINAL individuals only, with
  #                      initial/final counts; extinct structures have fitness -Inf.
  #                      No BIC, DeltaBIC, likelihood or archived alternative winner.
  # InitialPopulation,  Genotype matrix [1:P,1:d] for P stored individuals and d genes,
  #                      with individual, island and restart metadata.
  # FinalPopulation
  # PopulationHistory   Structure counts at initialization and epoch boundaries;
  #                      Lambda labels identify the objective used in each row.
  # AllEpochs, AllRuns   Task seeds, Lambda and fitness. AllEpochs also gives completed
  #                      generations and StartFitness for each island and epoch.
  #                      NDO seed columns store each state as seven comma-separated integers.
  #                      Settings$Seed stores the single seed for the search.
  # Timing               List of elapsed seconds on the master. Preparation includes the
  #                      target and reference. Initialization includes both starts if used.
  #                      Evolution includes worker communication. Migration and LocalSearch
  #                      are zero when unused. Total includes setup, cleanup and reporting.
  # FitnessData          Shared bins/PDE target; Lambda is the final ACTUAL value.
  # GenotypeLayout       Authoritative layout plus final Lambda for phenotype replay.
  #                      Includes composition metadata used during initialization.
  # OptionalPoolSummary  Offered/selected/removed copies for a finite optional pool.
  # Settings             Shared budgets, LambdaSchedule and the two selection steps.
  #                      Selection/Initialization are output-only descriptions,
  #                      not input parameters or operator switches.
  # SearchComplete       Each start reached its generation limit or met the stopping rule.
  # LocalSearch          NDO mode proposals, acceptance and exact evaluation counts.
  # KArchive             NDO mode best cached candidate per K at epoch boundaries,
  #                      including final epochs; genotype, fitness and origin for replay.
  # EvaluationCounts     NDO mode evolution/local/reference counts, separately.
  # Stage                "start_configuration"; no later GUI-parameter fit.
  #
  # DETAILS
  # A structure is a mixture composition defined by the number of active
  # components from each distribution family, ignoring parameters and weights.
  # Component order does not distinguish structures: n+n+t and t+n+n are the
  # same structure. Individuals with that structure can have different parameters.
  #
  # With balanced initialization, each allowed structure in a start
  # receives approximately the same number of individuals: counts differ by at
  # most one. These are counts of INDIVIDUALS per structure, not component counts.
  # For P individuals and S structures, each has floor(P/S) or ceiling(P/S) members.
  # Example: 400 individuals and 134 structures give 132 structures with three
  # representatives and two structures with two representatives.
  #
  # Shuffle the structure assignments before splitting the population into islands.
  # This balances representation globally, NOT separately within each island;
  # an individual island need not contain every structure. The initial balance is
  # not enforced during evolution: structures can gain or lose representatives.
  #
  # Keeps the common real expression/weight/parameter genotype. Expression scores
  # let different structures compete simultaneously, even at Lambda=0.
  # A single fitness determines survival, migration and the evolutionary winner.
  # START-configuration search only; no later optimization of GUI start parameters.
  # xega's exported real-coded DE/population operators are used directly.
  #
  # All encoded coordinates have bounds [0,1] after reflection.
  # The shared repair applies WeightFloor to each expressed weight at every Lambda.
  # Optional expression genes can remove components during evolution.
  # Final BIC removal changes only expression genes and normalized weights.
  # Physical distribution parameters still obey their separate lower/upper bounds.
  # All fitness formulas, Lambda precedence, and the single-component penalty are
  # retained in .evaluateFitness. The decoder is reused for scoring and output.
  # After each Lambda change, reevaluate parents/elites/migrants before selection.
  # Start BIC removal from the highest final-population fitness across islands/restarts.

  # NDO mode has a fixed overlap coefficient and separate local budget.
  StartTime = proc.time()[["elapsed"]]
  Timing = list(Preparation = 0, Initialization = 0, Evolution = 0, Migration = 0, LocalSearch = 0)
  # Map each earlier name to its current name. The .combined* functions implement NDO.
  Search = match.arg(Search)
  if (Search == "original") Search = "DE_GAfitness"
  if (Search == "combined") Search = "DE_NDO_withLocalSearch"
  Combined = Search == "DE_NDO_withLocalSearch"
  if (!is.logical(EarlyStop) || length(EarlyStop) != 1L || is.na(EarlyStop))
    stop("EarlyStop must be TRUE or FALSE.")
  if (EarlyStop && !Combined) stop('EarlyStop=TRUE requires Search="DE_NDO_withLocalSearch".')
  if (Combined) {
    if (!requireNamespace("FCPS", quietly=TRUE) || numeric_version(getNamespaceVersion("FCPS")) < "1.5.1" ||
        !requireNamespace("Ckmeans.1d.dp", quietly=TRUE))
      stop('Search="DE_NDO_withLocalSearch" requires FCPS >= 1.5.1 and Ckmeans.1d.dp.')
    if (length(DisTypes)) stop('DE_NDO_withLocalSearch supports optional n/t/lnls/lnrs components only.')
    NDOPool = c('lnls','lnls','lnrs','lnrs','n','n','n','n','t','t')
    if (missing(OptionalDisTypes) && missing(Types)) OptionalDisTypes = NDOPool
    if (missing(MinComponents)) MinComponents = 2L
    if (missing(MaxComponents)) MaxComponents = 9L
    if (is.null(PopulationSize)) PopulationSize = 400L
    if (is.null(Generations)) Generations = 750L
    if (missing(Restarts)) Restarts = 2L
    if (missing(MigrationIter)) MigrationIter = 25L
    if (is.null(nrCores)) nrCores = 1L
    if (is.null(Seed)) Seed = sample.int(.Machine$integer.max-1L,1L)
    if (NrIslands != 4L || Restarts != 2L) stop('DE_NDO_withLocalSearch requires four islands and two starts.')
    if (FitnessFunction != 'chisquare' || Rho != 0 ||
        (!missing(Lambda) && Lambda != .5) ||
        (!missing(LambdaStart) && LambdaStart != .5) || (!missing(LambdaEnd) && LambdaEnd != .5))
      stop('DE_NDO_withLocalSearch requires histogram fitness, Lambda=0.5 and Rho=0.')
    Lambda = LambdaStart = LambdaEnd = .5
    if (length(LocalBudget)!=1L || !is.finite(LocalBudget) || LocalBudget<10L || LocalBudget!=floor(LocalBudget))
      stop('LocalBudget must be an integer >=10.')
  }
  # Validate assumptions that affect the mathematics or execution budget.
  if (!is.numeric(Data) || is.complex(Data) || !is.null(dim(Data)) ||
      length(Data) < 2L || any(!is.finite(Data)) || diff(range(Data)) <= 0 ||
      !is.finite(diff(range(Data))) || !is.finite(stats::sd(Data)))
    stop("Data must be a finite numeric vector with at least two distinct values.")
  # Collect all integer-valued budgets/counts, including optional overrides.
  # Reject fractional or nonfinite values before using them to size vectors and loops.
  IntegerArguments = list(MinComponents = MinComponents, MaxComponents = MaxComponents,
    NrIslands = NrIslands, Restarts = Restarts, MigrationIter = MigrationIter, MaxModels = MaxModels)
  # NULL means one shared search budget, not a separate budget per structure.
  for (ArgumentName in c("PopulationSize", "Generations", "nrCores"))
    if (!is.null(get(ArgumentName))) IntegerArguments[[ArgumentName]] = get(ArgumentName)
  for (ArgumentName in names(IntegerArguments)) {
    Value = IntegerArguments[[ArgumentName]]
    if (!is.numeric(Value) || is.complex(Value) || length(Value) != 1L ||
        !is.finite(Value) || Value < 1 || Value != floor(Value) || Value >= .Machine$integer.max)
      stop(ArgumentName, " must be a positive integer smaller than .Machine$integer.max.")
  }
  # An explicit seed must be representable by R's integer seed interface.
  if (!is.null(Seed) && (!is.numeric(Seed) || is.complex(Seed) || length(Seed) != 1L ||
      !is.finite(Seed) || Seed < 0 || Seed != floor(Seed) || Seed >= .Machine$integer.max))
    stop("Seed must be NULL or a nonnegative integer smaller than .Machine$integer.max.")
  # Check scalar numerical controls separately from integer budgets.
  NumericArguments = list(MinWeight = MinWeight, MigrationRate = MigrationRate,
                          ScaleFactor = ScaleFactor, CrossoverSwap = CrossoverSwap, Elitism = Elitism,
                          Rho = Rho, Lambda = Lambda, LambdaStart = LambdaStart, LambdaEnd = LambdaEnd)
  for (ArgumentName in names(NumericArguments)) {
    Value = NumericArguments[[ArgumentName]]
    if (!is.numeric(Value) || is.complex(Value) || length(Value) != 1L || !is.finite(Value))
      stop(ArgumentName, " must be one finite number.")
  }
  # Separate the hard weight floor from the optional BIC-removal threshold.
  if (!is.numeric(WeightFloor) || is.complex(WeightFloor) || length(WeightFloor) != 1L ||
      !is.finite(WeightFloor) || WeightFloor <= 0 || WeightFloor > 1 ||
      MinWeight < 0 || MinWeight >= 1) {
    warning("Require 0 < WeightFloor <= 1 and 0 <= MinWeight < 1.")
    return(NULL)
  }
  # Constrain DE controls and migration/elitism fractions to supported ranges.
  if (MigrationRate < 0 || MigrationRate >= 1 || ScaleFactor <= 0 || ScaleFactor > 2 ||
      CrossoverSwap <= 0 || CrossoverSwap >= 1 || Elitism < 0 || Elitism >= 1)
    stop("Require MigrationRate in [0,1), ScaleFactor in (0,2], CrossoverSwap in (0,1), Elitism in [0,1).")
  # Rho and Lambda interpolate errors and must lie between zero and one.
  # Do not ambiguously combine the constant-Lambda and scheduled-Lambda interfaces.
  if (any(c(Rho, Lambda, LambdaStart, LambdaEnd) < 0) ||
      any(c(Rho, Lambda, LambdaStart, LambdaEnd) > 1))
    stop("Rho, Lambda, LambdaStart and LambdaEnd must be in [0,1].")
  if (!Combined && !missing(Lambda) && (!missing(LambdaStart) || !missing(LambdaEnd)))
    stop("Use Lambda for a constant coefficient OR LambdaStart/LambdaEnd for a schedule.")
  # Reject unknown fitness/bin labels at setup instead of repeatedly failing
  # inside the numerical evaluation of thousands of individuals.
  if (!is.character(FitnessFunction) || length(FitnessFunction) != 1L ||
      is.na(FitnessFunction) || !FitnessFunction %in% c("chisquare", "mae", "rmse"))
    stop("FitnessFunction must be 'chisquare', 'mae', or 'rmse'.")
  if (!(is.character(BinningMethod) && length(BinningMethod) == 1L &&
        !is.na(BinningMethod) && BinningMethod %in% c("FD", "riskmin")) &&
      !(is.numeric(BinningMethod) && !is.complex(BinningMethod) &&
        length(BinningMethod) == 1L && is.finite(BinningMethod) && BinningMethod >= 1))
    stop("BinningMethod must be 'FD', 'riskmin', or a bin count >=1.")
  # Map FALSE/TRUE to 0/1 and retain 2 for detailed generation output.
  if (!(is.logical(Verbose) || is.numeric(Verbose)) || is.complex(Verbose) ||
      length(Verbose) != 1L || is.na(Verbose) || !Verbose %in% 0:2)
    stop("Verbose must be FALSE/0, TRUE/1, or 2.")
  Verbose = as.integer(Verbose)
  # The mandatory prefix must fit inside the requested total component limit.
  if (MinComponents > MaxComponents || length(DisTypes) > MaxComponents)
    stop("Component limits cannot accommodate the required components.")
  # Logical islands and physical workers are separate: one worker may process
  # several islands. Migration needs multiple islands and a positive rate.
  MigrationEnabled = NrIslands > 1L && MigrationRate > 0
  if (is.null(nrCores)) {
    DetectedCores = parallel::detectCores()
    if (is.na(DetectedCores)) {
      nrCores = 1L
    } else {
      nrCores = max(1L, DetectedCores - 1L)
    }
  }
  nrCores = min(nrCores, NrIslands)
  # Types supplies repeatable families; OptionalDisTypes supplies a finite pool.
  # Using both would leave the allowed copy counts ambiguous.
  if (!is.null(OptionalDisTypes) && !missing(Types)) {
    stop("Use either Types or OptionalDisTypes, not both.")
  }
  # Resolve the conditional default only after checking whether Types was supplied.
  # Explicit Types=NULL is not an omitted argument and must remain unchanged.
  if (missing(Types)) {
    if (length(DisTypes)) {
      Types = character()
    } else {
      Types = c("n", "lnls", "lnrs", "t")
    }
  }
  for (DistributionTypes in list(DisTypes, Types, OptionalDisTypes))
    if (!is.null(DistributionTypes) && (!is.character(DistributionTypes) ||
        !is.null(dim(DistributionTypes)) || anyNA(DistributionTypes) ||
        !all(DistributionTypes %in% c("n", "lnls", "lnrs", "t", "tn"))))
      stop("Supported distribution types: n, lnls, lnrs, t, tn.")
  DisTypes = as.character(DisTypes)
  SeedTriples = EarlyStop && PopulationSize == 400L && MinComponents == 2L &&
    MaxComponents == 9L && identical(sort(OptionalDisTypes), sort(NDOPool))

  # Verify the required xega API before creating workers or populations.
  # Package dependencies must be installed consistently; this is not an installer.
  invisible(loadNamespace("xegaGaGene"))
  if (!"newPipelineG" %in% getNamespaceExports("xegaGaGene"))
    stop("Incompatible xega installation: loaded xegaGaGene ",
      getNamespaceVersion("xegaGaGene"), " does not export newPipelineG. ",
      "Reinstall compatible xega packages, then restart R.", call. = FALSE)
  invisible(loadNamespace("xega"))
  if (utils::packageVersion("xega") < "0.9.1.0") stop("Use xega >= 0.9.1.0.")
  invisible(loadNamespace("AdaptLGT"))

  # ---- Fixed genotype layout and shared search budgets -----------------------
  # Build the only authoritative layout. Local counts below are read-only
  # shorthand for budgets; no independent coordinate/bound definition is kept.
  GenotypeLayout = .prepareGenotypeLayout(Data, DisTypes, Types, OptionalDisTypes,
    MinComponents, MaxComponents, MinWeight, MaxModels, WeightFloor)
  if(is.null(GenotypeLayout)) return(NULL)
  CombinedPrepared = NULL
  if (Combined) {
    if (any(!GenotypeLayout$DisTypes %in% c('n','t','lnls','lnrs')))
      stop('DE_NDO_withLocalSearch supports n/t/lnls/lnrs only.')
    if (GenotypeLayout$MaxComponents > length(unique(Data)))
      stop("NDO k-means initialization needs at least one distinct observation per component.")
    CombinedPrepared = .combinedPrepare(Data,BinningMethod)
    GenotypeLayout = .combinedBounds(GenotypeLayout,CombinedPrepared)
    Reference = .combinedReference(Data,CombinedPrepared,GenotypeLayout)
    if (!is.finite(Reference$DensityScale) || Reference$DensityScale<=0)
      stop('No positive finite single-family reference error was found.')
    CombinedPrepared = c(CombinedPrepared,Reference)
  }
  NrStructures = GenotypeLayout$NrStructures
  NrComponentGeneblocks = GenotypeLayout$NrComponentGeneblocks
  NrRequiredComponentGeneblocks = GenotypeLayout$NrRequiredComponentGeneblocks
  MaximumActive = GenotypeLayout$MaxComponents
  # Choose ONE population budget. Enlarge the automatic budget only to give each
  # composition at least one initial representative across all islands combined.
  if (is.null(PopulationSize)) {
    RequestedPopulationSize = max(100L * MaximumActive,
      NrIslands * ceiling(NrStructures / NrIslands))
  } else {
    RequestedPopulationSize = PopulationSize
  }
  # Round down to equal island sizes, with at least ten individuals per island.
  # ActualPopulationSize, not the requested total, is the number initialized.
  IslandPopulationSize = max(10L, floor(RequestedPopulationSize / NrIslands))
  ActualPopulationSize = NrIslands * IslandPopulationSize
  # An explicit insufficient budget is an input error. Do not silently omit
  # structures or launch extra per-structure optimization runs.
  if (ActualPopulationSize < NrStructures)
    stop("The joint population has ", ActualPopulationSize, " individuals but needs at least ",
      NrStructures, " to seed every structure. Use PopulationSize >= ",
      NrIslands * max(10L, ceiling(NrStructures / NrIslands)), ".")
  # Apply the heuristic generation budget once to the joint search, not per model.
  # Ceiling keeps a partial final epoch. All islands share the same Lambda schedule.
  if (is.null(Generations)) {
    EffectiveGenerations = 200L * MaximumActive
  } else {
    EffectiveGenerations = Generations
  }
  NrEpochs = ceiling(EffectiveGenerations / MigrationIter)
  LambdaSchedule = seq(LambdaStart, LambdaEnd, length.out = NrEpochs)
  # For a single epoch, seq() uses LambdaStart; report that actual final value.
  # Final scores must all be interpreted under this final objective.
  FinalLambda = tail(LambdaSchedule, 1L)
  # Convert fractions to counts. Keep at least one migrant when enabled and at
  # least one protected resident, matching the existing population policy.
  if (MigrationEnabled) {
    NrMigrants = max(1L, floor(MigrationRate * IslandPopulationSize))
  } else {
    NrMigrants = 0L
  }
  NrElite = max(1L, round(IslandPopulationSize * Elitism))
  # Reserve one initialization seed per restart and one seed per island plus
  # one migration seed per epoch. Unique task seeds make worker assignment irrelevant.
  NrTasks = as.double(Restarts) * (1 + NrEpochs * (NrIslands + 1L))
  if (NrTasks >= .Machine$integer.max) stop("Too many epochs for distinct task seeds.")

  # Set the seed BEFORE a potentially stochastic Pareto-density calculation.
  # Fitness preparation is shared, never redone with different island seeds.
  RNGkind("L'Ecuyer-CMRG")
  if (!is.null(Seed)) set.seed(Seed)
  if (Combined) StartStream = get(".Random.seed", envir = .GlobalEnv)

  # Prepare one histogram or PDE target on the master for all islands.
  if (Combined) {
    NoBins=length(CombinedPrepared$Counts)
    breaks=CombinedPrepared$Breaks;observedBins=CombinedPrepared$Counts
    lowBinCount=FALSE;kernels=paretoDensity=NULL;requiredOffset=0
  } else {
  if (BinningMethod == "riskmin") {
    NoBins = riskMinCVforBinNr(Data)$mbest
  } else if (BinningMethod == "FD") {
    NoBins = .fdBinCount(Data)
  } else {
    NoBins = round(BinningMethod)
  }
  NoBins = min(NoBins, 120)
  if (length(NoBins) != 1L || !is.finite(NoBins) || NoBins < 1)
    stop("Binning did not produce a usable positive bin count.")
  # Create equally spaced edges and count observations per bin without plotting.
  # Use a Pareto density estimate when fewer than 15 bins contain observations.
  breaks = seq(min(Data), max(Data), length.out = NoBins + 1L)
  observedBins = graphics::hist(Data, breaks = breaks, plot = FALSE)$counts
  lowBinCount = sum(observedBins > 0) < 15L
  kernels = paretoDensity = NULL
  requiredOffset = 0
  # A PDE is needed for mae/rmse, or to replace an inadequately populated histogram.
  # Accept a supplied radius or a fully prepared PDE to avoid recomputing it.
  if (FitnessFunction %in% c("mae", "rmse") || lowBinCount) {
    if (is.null(ParetoRadiusOrPDE)) {
      # Limit the sample for the Pareto radius to 5000 observations.
      ParetoRadius = DataVisualizations::ParetoRadius(Data, maximumNrSamples = 5000)
      PDE = DataVisualizations::ParetoDensityEstimation(Data, paretoRadius = ParetoRadius)
    } else if (is.numeric(ParetoRadiusOrPDE) && !is.complex(ParetoRadiusOrPDE) &&
               length(ParetoRadiusOrPDE) == 1L && is.finite(ParetoRadiusOrPDE) &&
               ParetoRadiusOrPDE > 0) {
      PDE = DataVisualizations::ParetoDensityEstimation(Data, paretoRadius = ParetoRadiusOrPDE)
    } else if (is.list(ParetoRadiusOrPDE)) {
      PDE = ParetoRadiusOrPDE
    } else {
      stop("ParetoRadiusOrPDE must be NULL, a positive radius, or a kernels/paretoDensity list.")
    }
    # Keep PDE positions and density values aligned and ordered before passing
    # these arrays to compiled AdaptLGT helpers.
    kernels = PDE$kernels
    paretoDensity = PDE$paretoDensity
    # Malformed targets are input/setup errors, not bad evolutionary proposals.
    # In particular, the C++ error helpers assume equally long numeric vectors.
    if (!is.numeric(kernels) || is.complex(kernels) || !is.null(dim(kernels)) ||
        !is.numeric(paretoDensity) || is.complex(paretoDensity) || !is.null(dim(paretoDensity)) ||
        length(kernels) < 3L || length(kernels) != length(paretoDensity) ||
        any(!is.finite(c(kernels, paretoDensity))) || any(diff(kernels) <= 0) ||
        any(paretoDensity < 0) || !any(paretoDensity > 0))
      stop("PDE needs equally long finite numeric vectors: strictly increasing kernels and nonnegative paretoDensity.")
  }
  if (lowBinCount) {
    # Calculate pseudo-counts and the effective sample-size offset.
    pdeTmp = paretoDensity[-c(1L, length(paretoDensity))]
    if (length(pdeTmp) < 2L || !is.finite(sum(pdeTmp)) || sum(pdeTmp) <= 0)
      stop("PDE binning requires at least two interior kernels and positive finite interior density mass.")
    # Divide the interior density values by their sum to get relative bin masses.
    pdeProbs = pdeTmp / sum(pdeTmp)
    # Choose effective sample size so the smallest positive pseudo-count is at
    # least one. requiredOffset can be negative: it is an adjustment, not always an addition.
    requiredOffset = ceiling(1 / min(pdeProbs[pdeProbs > 0]) - length(Data))
    # Scale relative masses into pseudo-counts and construct matching bin edges.
    # The effective N below must use the same adjustment as these counts.
    observedBins = pdeProbs * (length(Data) + requiredOffset)
    breaks = seq(kernels[2L], kernels[length(kernels) - 1L], length.out = length(pdeTmp) + 1L)
    if (Verbose > 0L) cat("Binning gave fewer than 15 occupied bins; using PDE kernels for binning.\n")
  }
  }
  N = length(Data) + requiredOffset
  if (!is.finite(N) || N <= 0 || any(!is.finite(observedBins)))
    stop("The supplied bin/PDE heuristic produced invalid effective counts.")
  # Store exactly one prepared target. Only Lambda changes between epochs;
  # the observed data, bins and PDE do not change between competing islands.
  FitnessData = list(FitnessFunction = FitnessFunction, BinningMethod = BinningMethod,
    Rho = Rho, Lambda = LambdaSchedule[1L], breaks = breaks, observedBins = observedBins,
    N = N, requiredOffset = requiredOffset, lowBinCount = lowBinCount,
    kernels = kernels, paretoDensity = paretoDensity)
  if (Combined) FitnessData$CombinedPrepared = CombinedPrepared
  if (Verbose > 0L && any(LambdaSchedule > 0) && Rho > 0)
    cat("In epochs with Lambda > 0, the fitness uses total overlap and ignores Rho.\n")

  # Send only the layout and prepared target to each island. Keep Data on the master.
  Environment = c(GenotypeLayout, FitnessData)
  if (!Combined) TaskSeeds = sample.int(.Machine$integer.max, NrTasks, replace = FALSE)
  SeedIndex = 0L
  # With only one epoch there is no later generation that could use migrants.
  if (MigrationEnabled && MigrationIter >= EffectiveGenerations)
    warning("MigrationIter >= Generations: no migration before the final epoch.")
  # Print the actual shared population/budget and scoring policy before starting.
  # Verbose=1 relies on master output, so progress does not require worker stdout.
  if (Verbose > 0L) {
    cat(sprintf("Joint start-configuration search: %d structures, %d individuals, %d mixed islands (%d/island).\n",
      NrStructures, ActualPopulationSize, NrIslands, IslandPopulationSize))
    cat(sprintf("One shared budget: %d generations/restart; %d restart(s); %d worker(s).\n",
      EffectiveGenerations, Restarts, nrCores))
    if (Combined) {
      cat(Search, "uses equal weights for normalized density error and overlap.\n")
      cat("Local search follows evolution. No BIC pruning.\n")
    } else {
      cat(sprintf("%s uses %s error. Rho=%g, Lambda %g -> %g, optional pruning threshold=%g.\n",
        Search, FitnessFunction, Rho, LambdaSchedule[1L], FinalLambda, MinWeight))
      cat(sprintf("Active weight floor=%g at every Lambda. Optional removal uses training BIC without refitting.\n", WeightFloor))
    }
    flush.console()
  }
  Timing$Preparation = proc.time()[["elapsed"]] - StartTime
  # Create workers once, reuse them for every epoch/restart, and stop them on
  # success or error. One-core execution uses the same logic without a cluster.
  # Workers are separate R sessions: AdaptLGT and the xega dependencies must be
  # installed in libraries visible at worker startup. This function does NOT
  # change library paths, either on the master or inside the worker.
  IslandCluster = NULL
  on.exit({
    if (!is.null(IslandCluster)) {
      parallel::stopCluster(IslandCluster)
    }
  }, add = TRUE)
  # Only Verbose=2 forwards worker stdout/stderr. Epoch reports always come from
  # the master; the workers otherwise write to the platform's null device.
  if (nrCores > 1L) {
    if (Verbose == 2L) {
      WorkerOutput = ""
    } else if (.Platform$OS.type == "windows") {
      WorkerOutput = "nul:"
    } else {
      WorkerOutput = "/dev/null"
    }
    IslandCluster = parallel::makePSOCKcluster(nrCores, outfile = WorkerOutput)
  }
  Evolution = list(ScaleFactor = ScaleFactor, CrossoverSwap = CrossoverSwap, Verbose = Verbose)
  if (Combined) {
    Portfolio = data.frame(ScaleFactor=c(ScaleFactor,ScaleFactor,.4,.9),
      CrossoverSwap=c(CrossoverSwap,CrossoverSwap,.3,.8))
    ProfileIndex = ((seq_len(NrIslands)-1L+Seed%%NrIslands)%%NrIslands)+1L
    Evolution$IslandParameters = Portfolio[ProfileIndex,,drop=FALSE]
  }
  KMeansCalls = 0L
  # ---- Population evolution and raw observations -----------------------------
  # Store raw records during evolution. They are formatted into data frames only
  # after the search; no reporting object participates in survival or migration.
  AllEpochs = AllRuns = InitialRows = FinalRows = HistoryRows = list()
  KArchive = list()
  CompletedGenerations = rep(EffectiveGenerations, Restarts)
  InitialGenotypes = FinalGenotypes = vector("list", Restarts)
  ModelLabels = GenotypeLayout$ModelLabels

  # A restart is an explicitly requested independent JOINT search. Initialization
  # occurs once here; migration epochs below only continue existing populations.
  for (Restart in seq_len(Restarts)) {
    PhaseStart = proc.time()[["elapsed"]]
    Environment$Lambda = LambdaSchedule[1L]
    if (Combined) {
      # Advance from the start state, independent of the number of epochs.
      StartStream = parallel::nextRNGStream(StartStream)
      TaskSeeds = vector("list", NrTasks / Restarts)
      TaskSeeds[[1L]] = StartStream
      # Reserve one substream per island and one for migration in each epoch.
      for (J in seq_len(length(TaskSeeds) - 1L))
        TaskSeeds[[J + 1L]] = parallel::nextRNGSubStream(TaskSeeds[[J]])
      SeedIndex = 0L
    }
    # Initialize the ENTIRE mixed population ONCE, before any DE updates.
    # Balanced structure IDs fill the population, then random assignment mixes
    # them across islands. This seed balance is NOT preserved by selection.
    SeedIndex = SeedIndex + 1L
    InitializationSeed = TaskSeeds[[SeedIndex]]
    CentersByK = NULL
    if (Combined && Restart == 2L) {
      CentersByK = list()
      for (K in sort(unique(lengths(GenotypeLayout$CandidateStructures)))) {
        if (K==1L) CentersByK[[as.character(K)]] = mean(Data) else {
          CentersByK[[as.character(K)]]=.combinedCenters(Data,K)
          KMeansCalls=KMeansCalls+1L
        }
      }
    }
    Initial = .initializePopulation(Data, GenotypeLayout, ActualPopulationSize,
      Environment$Lambda, InitializationSeed, CentersByK, SeedTriples = SeedTriples)
    InitialGenotypes[[Restart]] = Initial$Genotypes
    InitialModelIDs = Initial$ModelIDs
    Population = Initial$Population
    # Use contiguous blocks of shuffled individuals as islands. Metadata and
    # genotype rows share this order, which is reused when selecting the final winner.
    InitialRows[[Restart]] = list(Restart = Restart,
      InitializationSeed = if (Combined) paste(InitializationSeed, collapse = ",") else InitializationSeed,
      Island = rep(seq_len(NrIslands), each = IslandPopulationSize),
      IndividualID = rep(seq_len(IslandPopulationSize), NrIslands),
      ModelID = InitialModelIDs, Model = ModelLabels[InitialModelIDs])
    IslandPopulations = split(Population, rep(seq_len(NrIslands), each = IslandPopulationSize))
    # Generation-zero history counts the initialized structures across all islands.
    # It is a population diagnostic, not a list of pending independent fits.
    InitialCounts = tabulate(InitialModelIDs, nbins = NrStructures)
    HistoryRows[[length(HistoryRows) + 1L]] = list(Restart = Restart,
      Generation = 0L, Lambda = Environment$Lambda, ModelID = seq_len(NrStructures), Individuals = InitialCounts)
    if (Verbose > 0L) {
      cat(sprintf("Restart %d/%d: initialized %d/%d structures across all islands; %d total individuals.\n",
        Restart, Restarts, sum(InitialCounts > 0L), NrStructures, ActualPopulationSize))
      flush.console()
    }
    Timing$Initialization = Timing$Initialization + (proc.time()[["elapsed"]] - PhaseStart)
    GenerationCounter = 0L
    if (EarlyStop) {
      StartArchive = list()
      Previous = numeric()
      Low = 0L
    }
    for (Epoch in seq_len(NrEpochs)) {
      PhaseStart = proc.time()[["elapsed"]]
      # Changing Lambda changes both the objective and possibly the active phenotype.
      # Mark cached scores stale BEFORE any selection under the new objective.
      LambdaChanged = Environment$Lambda != LambdaSchedule[Epoch]
      Environment$Lambda = LambdaSchedule[Epoch]
      # Shorten the final epoch instead of exceeding the shared generation budget.
      EpochGenerations = min(MigrationIter, EffectiveGenerations - GenerationCounter)
      # Reserve one seed per island plus one for master-side migration. This avoids
      # using whichever RNG state a particular worker happened to have at completion.
      EpochSeeds = TaskSeeds[SeedIndex + seq_len(NrIslands + 1L)]
      SeedIndex = SeedIndex + NrIslands + 1L
      Tasks = vector("list", NrIslands)
      # Pass the EXISTING population to each task, with its global generation offset.
      # The Reevaluate flag applies to every parent, elite and migrant on that island.
      for (Island in seq_len(NrIslands)) Tasks[[Island]] = list(Island = Island,
        Seed = EpochSeeds[[Island]], GenerationStart = GenerationCounter,
        EpochGenerations = EpochGenerations, Population = IslandPopulations[[Island]],
        Reevaluate = LambdaChanged)
      # Sequential and PSOCK paths call the same repeated island function.
      # Pass callbacks explicitly; do not change package search paths for each task.
      if (is.null(IslandCluster)) {
        IslandResults = lapply(Tasks, .evolvePopulation,
          Environment = Environment, Evolution = Evolution,
          ExpressPhenotype = expressPhenotype_Xega, EvaluateFitness = .evaluateFitness)
      } else {
        IslandResults = parallel::parLapply(IslandCluster, Tasks, .evolvePopulation,
          Environment = Environment, Evolution = Evolution,
          ExpressPhenotype = expressPhenotype_Xega, EvaluateFitness = .evaluateFitness)
      }
      # Advance one shared epoch clock only after all islands return, then collect
      # survivors to be continued in the next epoch. Islands do not restart here.
      GenerationCounter = GenerationCounter + EpochGenerations
      PopulationCounts = integer(NrStructures)
      BestEpochFitness = -Inf
      MigrationLabel = EpochSeeds[[NrIslands + 1L]]
      if (Combined) MigrationLabel = paste(MigrationLabel, collapse = ",")
      for (Individual in IslandResults) {
        if (Combined) KArchive = .combinedArchive(KArchive,Individual,GenotypeLayout,Restart,GenerationCounter)
        if (EarlyStop) StartArchive = .combinedArchive(StartArchive,Individual,GenotypeLayout,Restart,GenerationCounter)
        IslandPopulations[[Individual$Island]] = Individual$Population
        PopulationCounts = PopulationCounts + tabulate(Individual$PopulationModelIDs, nbins = NrStructures)
        BestEpochFitness = max(BestEpochFitness, Individual$Fitness)
        # Store the current Lambda with every reported score: scores from epochs with
        # different Lambda values need not be comparable or monotone.
        AllEpochs[[length(AllEpochs) + 1L]] = list(Restart = Restart,
          Epoch = Epoch, Lambda = Environment$Lambda, Reevaluated = LambdaChanged,
          Evaluations=Individual$Evaluations, DirectEvaluations=Individual$DirectEvaluations,
          ScaleFactor=Individual$ScaleFactor, CrossoverSwap=Individual$CrossoverSwap,
          Island = Individual$Island,
          Seed = if (Combined) paste(Individual$Seed, collapse = ",") else Individual$Seed,
          MigrationSeed = MigrationLabel, Generations = GenerationCounter,
          Structures = length(unique(Individual$PopulationModelIDs[Individual$PopulationModelIDs > 0L])),
          StartFitness = Individual$StartFitness,
          Fitness = Individual$Fitness, SimilarityError = -Individual$Fitness)
        if (Verbose > 0L) cat(sprintf("  Island %d | %d structures alive | best fitness %.8g | error %.8g\n",
          Individual$Island, length(unique(Individual$PopulationModelIDs[Individual$PopulationModelIDs > 0L])),
          Individual$Fitness, -Individual$Fitness))
      }
      # Record counts BEFORE migration. Extinct structures get zero, not a protected
      # archive member that could later replace the evolutionary winner.
      HistoryRows[[length(HistoryRows) + 1L]] = list(Restart = Restart,
        Generation = GenerationCounter, Lambda = Environment$Lambda,
        ModelID = seq_len(NrStructures), Individuals = PopulationCounts)
      if (Verbose > 0L) {
        cat(sprintf("Restart %d/%d | generation %d/%d (%.1f%%) | Lambda=%g | %d/%d structures alive | best fitness %.8g\n",
          Restart, Restarts, GenerationCounter, EffectiveGenerations,
          100 * ((Restart - 1L) * EffectiveGenerations + GenerationCounter) / (Restarts * EffectiveGenerations),
          Environment$Lambda, sum(PopulationCounts > 0L), NrStructures, BestEpochFitness))
        flush.console()
      }
      if (EarlyStop) {
        # Compare the same two counts in rank order within this start. Break ties by smaller K.
        Best = vapply(StartArchive, function(E) E$Fitness, numeric(1))
        Top = head(Best[order(-Best, as.integer(names(Best)))], 2L)
        Stable = length(Top) == 2L && identical(names(Top), names(Previous))
        Low = if (Stable && all(Top - Previous < 1e-7)) Low + 1L else 0L
        Previous = Top
      }
      Timing$Evolution = Timing$Evolution + (proc.time()[["elapsed"]] - PhaseStart)
      if (EarlyStop && Low >= 3L) break
      # Migration changes the next parents, not the score already reported for this
      # epoch. Skip it after the last update because there is no next epoch.
      if (MigrationEnabled && GenerationCounter < EffectiveGenerations) {
        PhaseStart = proc.time()[["elapsed"]]
        IslandPopulations = .migratePopulation(Data, IslandResults,
          NrMigrants, NrElite, EpochSeeds[[NrIslands + 1L]])
        Timing$Migration = Timing$Migration + (proc.time()[["elapsed"]] - PhaseStart)
      }

    }
    # Save the actual final population of this restart. Every restart reaches the
    # same final Lambda, so these final scores can be compared across restarts.
    if (EarlyStop) CompletedGenerations[Restart] = GenerationCounter
    FinalGenotypes[[Restart]] = matrix(0, ActualPopulationSize, Environment$GenotypeLength)
    FinalModelIDs = integer(ActualPopulationSize)
    FinalFitness = numeric(ActualPopulationSize)
    for (Individual in IslandResults) {
      # Map the island-local rows into the full joint matrix, keeping fitness and
      # ModelID metadata aligned with the corresponding genotype.
      Rows = (Individual$Island - 1L) * IslandPopulationSize + seq_len(IslandPopulationSize)
      FinalGenotypes[[Restart]][Rows, ] = do.call(rbind, lapply(Individual$Population, `[[`, "gene1"))
      FinalModelIDs[Rows] = Individual$PopulationModelIDs
      FinalFitness[Rows] = Individual$PopulationFitness
      AllRuns[[length(AllRuns) + 1L]] = list(Restart = Restart,
        Island = Individual$Island,
        Seed = if (Combined) paste(Individual$Seed, collapse = ",") else Individual$Seed,
        Lambda = Environment$Lambda, Fitness = Individual$Fitness, Loss = -Individual$Fitness)
    }
    # Label invalid phenotypes with NA in the model-name column, retaining their
    # rows and -Inf scores instead of silently replacing or dropping individuals.
    FinalRows[[Restart]] = list(Restart = Restart,
      Island = rep(seq_len(NrIslands), each = IslandPopulationSize),
      IndividualID = rep(seq_len(IslandPopulationSize), NrIslands),
      ModelID = FinalModelIDs,
      Model = ModelLabels[replace(FinalModelIDs, FinalModelIDs == 0L, NA_integer_)],
      Lambda = FinalLambda, Fitness = FinalFitness)
  }

  # Keep the on.exit handler for errors. Include normal worker shutdown in Total.
  if (!is.null(IslandCluster)) {
    parallel::stopCluster(IslandCluster)
    IslandCluster = NULL
  }
  # ---- Final fitness selection ----------------------------------------------
  # The evolutionary loops are finished. Assemble the two final arrays needed
  # for selection, keeping record rows and genotype rows in the same order.
  # Same final decision as GA4MixtureIslands: which.max of FINAL scores.
  # Earlier scores can belong to a different Lambda and are never candidates here.
  # Combine matching metadata/genotype blocks across restarts in identical order.
  # Select the final fitness winner before the separate BIC-removal step.
  FinalMetadata = do.call(rbind, lapply(FinalRows, as.data.frame))
  FinalGenotypeMatrix = do.call(rbind, FinalGenotypes)
  if (!any(is.finite(FinalMetadata$Fitness)))
    stop("No final individual has finite fitness; inspect the data, bounds and budget.")
  # Return the largest FINAL fitness. which.max resolves equal scores by the
  # first encountered row; no component-count or complexity preference is added.
  WinnerRow = which.max(FinalMetadata$Fitness)
  if (Combined) {
    TieRows=which(is.finite(FinalMetadata$Fitness) & abs(FinalMetadata$Fitness-FinalMetadata$Fitness[WinnerRow])<=1e-12)
    if (length(TieRows)>1L) WinnerRow=TieRows[which.min(lengths(GenotypeLayout$CandidateStructures[FinalMetadata$ModelID[TieRows]]))]
  }
  Genotype = FinalGenotypeMatrix[WinnerRow, ]
  # Verify the evolutionary winner before the separate BIC-removal step.
  Environment$Lambda = FinalLambda
  Phenotype = expressPhenotype_Xega(Genotype, Environment)
  # Validate the final model in mode order.
  if (!isTRUE(Phenotype$Valid)) stop("Final winner failed phenotype validation or ordering.")
  Fitness = .evaluateFitness(Genotype, lF = list(penv = list(
    Environment = Environment, ExpressPhenotype = expressPhenotype_Xega)))
  # Recheck the winner against its cached score to detect stale-fitness errors.
  if (!is.finite(Fitness) ||
      !isTRUE(all.equal(Fitness, FinalMetadata$Fitness[WinnerRow], tolerance = 1e-12)))
    stop("Final fitness does not match the cached score; inspect epoch reevaluation.")
  BestIndividual = list(Genotype = Genotype, Phenotype = Phenotype, Fitness = Fitness,
    Island = FinalMetadata$Island[WinnerRow], Restart = FinalMetadata$Restart[WinnerRow],
    Generation = CompletedGenerations[FinalMetadata$Restart[WinnerRow]], Lambda = FinalLambda)
  # Check small optional components on training data. Do not refit parameters.
  LocalSearch = NULL
  if (Combined) {
    Entries=KArchive[order(as.integer(names(KArchive)))]
    KArchive=list(Individuals=data.frame(
      ModelID=vapply(Entries,function(E)E$ModelID,numeric(1)),
      Fitness=vapply(Entries,function(E)E$Fitness,numeric(1))),
      Genotypes=do.call(rbind,lapply(Entries,function(E)E$Genotype)),Entries=Entries)
    PhaseStart = proc.time()[["elapsed"]]
    LocalSearch = .combinedLocalSearch(KArchive,GenotypeLayout,Data,CombinedPrepared,LocalBudget)
    Timing$LocalSearch = proc.time()[["elapsed"]] - PhaseStart
    Genotype = LocalSearch$Genotype
    Pruning = list(Genotype=Genotype,Phenotype=expressPhenotype_Xega(Genotype,Environment),
      BICBefore=NA_real_,BICAfter=NA_real_,RelativeTolerance=NA_real_,Steps=data.frame())
  } else Pruning = .pruneXegaBIC(Data, Genotype, Environment)
  Genotype = Pruning$Genotype
  Phenotype = Pruning$Phenotype
  Fitness = .evaluateFitness(Genotype, lF = list(penv = list(
    Environment = Environment, ExpressPhenotype = expressPhenotype_Xega)))
  # ---- Output construction --------------------------------------------------
  # Convert raw records here, outside all evolutionary loops. This section may
  # format diagnostics but must not replace or modify BestIndividual.
  InitialMetadata = do.call(rbind, lapply(InitialRows, as.data.frame))
  NrComponents = length(names(Phenotype$DistParams))
  # Build StartConfig from active physical parameters and normalized weights.
  # The bounds include the same floor for each active component.
  # Return the winning chromosome block indices in model order.
  SelectedConfiguration = list(DistParams = Phenotype$DistParams,
    KeptComponentGeneblockIndices = Phenotype$KeptComponentGeneblockIndices)
  SelectedWeightLower = rep(WeightFloor, NrComponents)
  # The BIC-removal threshold is not a lower weight bound.
  # Read physical bounds and their ComponentGeneblock mapping from the authoritative layout.
  # Use the phenotype's KeptComponentGeneblockIndices for BOTH bounds, preserving its mode order.
  # Bounds are not distributions and must not be sorted independently.
  SelectedLowerBounds = .distParamsFromEncoding(
    names(Phenotype$DistParams),
    unname(split(GenotypeLayout$ParameterLowerBounds,
      GenotypeLayout$ParameterComponentGeneblockIndices))[Phenotype$KeptComponentGeneblockIndices],
    SelectedWeightLower)
  SelectedUpperBounds = .distParamsFromEncoding(
    names(Phenotype$DistParams),
    unname(split(GenotypeLayout$ParameterUpperBounds,
      GenotypeLayout$ParameterComponentGeneblockIndices))[Phenotype$KeptComponentGeneblockIndices],
    1 - sum(SelectedWeightLower) + SelectedWeightLower)
  SelectedConfiguration$StartConfig = list(DistParams = Phenotype$DistParams,
    LowerBounds = SelectedLowerBounds, UpperBounds = SelectedUpperBounds,
    # Configuration and phenotype use the same original-block mapping.
    KeptComponentGeneblockIndices = Phenotype$KeptComponentGeneblockIndices,
    IsRequiredComponentGeneblock = Phenotype$KeptComponentGeneblockIndices <= NrRequiredComponentGeneblocks)
  SelectedConfiguration$Fitness = Fitness
  SelectedConfiguration$SimilarityError = -Fitness
  SelectedConfiguration$NrParameters = Phenotype$NrParameters
  SelectedConfiguration$Genotype = Genotype
  SelectedConfiguration$RawWeights = Phenotype$RawWeights
  SelectedConfiguration$SelectedModelID = Phenotype$ModelID
  # Result fields describe one model. Keep the search winner in provenance only.
  ReturnedIndividual = BestIndividual
  ReturnedIndividual[c("Genotype", "Phenotype", "Fitness")] = list(Genotype, Phenotype, Fitness)
  SelectedConfiguration$BestFitness = ReturnedIndividual
  SelectedConfiguration$EvolutionWinner = BestIndividual
  SelectedConfiguration$Pruning = Pruning[c("BICBefore", "BICAfter", "RelativeTolerance", "Steps")]
  SelectedConfiguration$BestIslandIndex = BestIndividual$Island
  if (Combined) SelectedConfiguration$LocalSearch = LocalSearch

  # Diagnostic table only. It summarizes the FINAL population, not an archive,
  # and cannot substitute another structure for the already selected winner.
  # Summarize structures for diagnostics only, including compositions no longer
  # represented in the final population. Counts never alter the selected genotype.
  InitialCounts = tabulate(InitialMetadata$ModelID, nbins = NrStructures)
  FinalCounts = tabulate(FinalMetadata$ModelID, nbins = NrStructures)
  ModelRows = vector("list", NrStructures)
  for (ModelID in seq_len(NrStructures)) {
    Rows = which(FinalMetadata$ModelID == ModelID)
    # Within a represented structure, report its best final fitness. Absent
    # structures receive -Inf and cannot become output via this table.
    if (length(Rows)) {
      Representative = Rows[which.max(FinalMetadata$Fitness[Rows])]
    } else {
      Representative = NA_integer_
    }
    if (is.na(Representative)) {
      ModelFitness = -Inf
      BestRestart = NA_integer_
      BestIsland = NA_integer_
    } else {
      ModelFitness = FinalMetadata$Fitness[Representative]
      BestRestart = FinalMetadata$Restart[Representative]
      BestIsland = FinalMetadata$Island[Representative]
    }
    if (!length(Rows)) {
      ModelStatus = "absent_from_final_population"
    } else if (!is.finite(ModelFitness)) {
      ModelStatus = "no_finite_fit"
    } else {
      ModelStatus = "ok"
    }
    ModelRows[[ModelID]] = data.frame(CandidateID = ModelID, Model = ModelLabels[ModelID],
      Components = length(GenotypeLayout$CandidateStructures[[ModelID]]),
      Fitness = ModelFitness, SimilarityError = -ModelFitness, Lambda = FinalLambda,
      InitialIndividuals = InitialCounts[ModelID], FinalIndividuals = FinalCounts[ModelID],
      BestRestart = BestRestart, BestIsland = BestIsland,
      Selected = ModelID == Phenotype$ModelID, Status = ModelStatus)
  }
  ModelTable = do.call(rbind, ModelRows)
  # No complexity tie-break. Selection happened above on individual fitness only.
  # Sort for display by decreasing fitness, showing the already selected model
  # first on ties. This display ordering does not repeat the winner selection.
  ModelTable = ModelTable[order(-ModelTable$Fitness, !ModelTable$Selected), ]
  rownames(ModelTable) = NULL
  SelectedConfiguration$ModelTable = ModelTable
  # Expose the final target, population history and actual genotypes so the
  # reported phenotype and fitness can be reconstructed independently.
  FitnessData$Lambda = FinalLambda
  SelectedConfiguration$FitnessData = FitnessData
  SelectedConfiguration$AllRuns = do.call(rbind, lapply(AllRuns, as.data.frame))
  SelectedConfiguration$AllEpochs = do.call(rbind, lapply(AllEpochs, as.data.frame))
  SelectedConfiguration$PopulationHistory = do.call(rbind, lapply(HistoryRows, as.data.frame))
  SelectedConfiguration$InitialPopulation = list(Individuals = InitialMetadata,
    Genotypes = do.call(rbind, InitialGenotypes))
  SelectedConfiguration$FinalPopulation = list(Individuals = FinalMetadata,
    Genotypes = FinalGenotypeMatrix)
  # Return the SAME authoritative layout, extended only with the final Lambda
  # snapshot for replay. No field-by-field layout reconstruction is needed here.
  # c() creates an output list; it does not modify the fixed layout used by the run.
  SelectedConfiguration$GenotypeLayout = c(GenotypeLayout, list(Lambda = FinalLambda))
  # Selection and Initialization below describe the fixed policy; they do not
  # configure operators. Report effective budgets, not only requested settings; equal
  # island sizing and a one-epoch Lambda schedule can change effective values.
  SelectedConfiguration$Settings = list(NrIslands = NrIslands, nrCores = nrCores,
    RequestedPopulationSize = RequestedPopulationSize, PopulationSize = ActualPopulationSize,
    IslandPopulationSize = IslandPopulationSize, Generations = EffectiveGenerations,
    Restarts = Restarts, NrStructures = NrStructures, NrComponentGeneblocks = NrComponentGeneblocks,
    Initializations = Restarts, MigrationIter = MigrationIter, MigrationRate = MigrationRate,
    NrMigrants = NrMigrants, MigrationTopology = "nearest_component_density", Elitism = Elitism,
    ScaleFactor = ScaleFactor, CrossoverSwap = CrossoverSwap, Seed = Seed,
    FitnessFunction = FitnessFunction, BinningMethod = BinningMethod, Rho = Rho,
    MinWeight = MinWeight, WeightFloor = WeightFloor, LambdaStart = LambdaStart, LambdaEnd = LambdaEnd,
    Lambda = FinalLambda, LambdaSchedule = LambdaSchedule,
    Selection = "highest_final_fitness_then_training_BIC_pruning_without_refit",
    Initialization = "one mixed population per restart; all allowed structures seeded")
  SelectedConfiguration$Settings$Search = Search
  if (Combined) {
    SelectedConfiguration$KArchive=KArchive
    SelectedConfiguration$Settings$LocalBudget=LocalBudget
    SelectedConfiguration$Settings$EarlyStop=EarlyStop
    SelectedConfiguration$Settings$IslandParameters=Evolution$IslandParameters
    SelectedConfiguration$Settings$Selection='lowest_normalized_histogram_area_loss_after_combined_local_search'
    SelectedConfiguration$Settings$Initialization='two starts; FCPS Ckmeans.1d.dp centers only in second start'
    if (SeedTriples) SelectedConfiguration$Settings$Initialization = paste(
      SelectedConfiguration$Settings$Initialization, "with 12 + 1 triple seeding in both starts")
    SelectedConfiguration$EvaluationCounts=list(
      Evolution=sum(SelectedConfiguration$AllEpochs$Evaluations)+2L+sum(SelectedConfiguration$AllEpochs$DirectEvaluations),
      Local=LocalSearch$Calls,Reference=CombinedPrepared$ReferenceCalls,
      KMeans=KMeansCalls+LocalSearch$KMeansCalls)
  }
  # Completion means the requested run finished, NOT that a global optimum or
  # the statistically true mixture composition has been established.
  SelectedConfiguration$SearchComplete = TRUE
  # Show both pre-pruning and final weights for each surviving component.
  # Use RawWeights plus the full layout to inspect removed/silent ComponentGeneblocks.
  SelectedConfiguration$Components = data.frame(PhenotypeComponentID = seq_len(NrComponents),
    ComponentGeneblockID = Phenotype$KeptComponentGeneblockIndices, DistType = names(Phenotype$DistParams),
    IsRequiredComponentGeneblock = Phenotype$KeptComponentGeneblockIndices <= NrRequiredComponentGeneblocks,
    WeightBeforePruning = BestIndividual$Phenotype$RawWeights[Phenotype$KeptComponentGeneblockIndices], Weight = GetWeights(Phenotype$DistParams))
  # For a finite optional pool, count selected copies excluding the required
  # prefix, then report how many offered optional copies are absent from the result.
  if (!is.null(OptionalDisTypes)) {
    SelectedOptional = names(Phenotype$DistParams)[Phenotype$KeptComponentGeneblockIndices > NrRequiredComponentGeneblocks]
    SelectedCopies = tabulate(match(SelectedOptional, GenotypeLayout$OptionalFamilies),
      nbins = length(GenotypeLayout$OptionalFamilies))
    SelectedConfiguration$OptionalPoolSummary = data.frame(DisType = GenotypeLayout$OptionalFamilies,
      Offered = GenotypeLayout$OptionalCopies, Selected = SelectedCopies,
      Removed = GenotypeLayout$OptionalCopies - SelectedCopies)
  }
  # Mark the scope explicitly: this is the START-configuration result.
  # No extra fixed-structure optimization of GUI start parameters occurs here.
  SelectedConfiguration$Stage = "start_configuration"
  if (Verbose > 0L) {
    cat(sprintf("Selected start configuration: %s | fitness %.8g | error %.8g | Lambda=%g\n",
      paste(names(Phenotype$DistParams), collapse = " + "), Fitness, -Fitness, FinalLambda))
    flush.console()
  }
  Timing$Total = proc.time()[["elapsed"]] - StartTime
  SelectedConfiguration$Timing = Timing
  return(SelectedConfiguration)
}
