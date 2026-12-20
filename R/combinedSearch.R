# Normalized Density Error and Overlap (NDO) for DE_NDO_withLocalSearch (alias "combined").
.combinedPrepare = function(Data, BinningMethod) {
  # Prepare bin counts, density support points and spread bounds for the training data.
  # Data [1:N] contains finite observations. BinningMethod accepts "FD"
  # (Freedman-Diaconis), "riskmin" (risk cross-validation) or a positive bin count.
  # Return a list shared by the reference and candidate models.
  Range = diff(range(Data))
  N = length(Data)
  FDWidth = 2 * stats::IQR(Data) / N^(1 / 3)
  FDBins = if (FDWidth > 0) min(120L, max(1L, ceiling(Range / FDWidth))) else 20L
  Requested = if (is.numeric(BinningMethod)) round(BinningMethod) else switch(BinningMethod,
    FD = FDBins, riskmin = riskMinCVforBinNr(Data)$mbest)
  NoBins = min(120L, max(40L, Requested))
  Breaks = seq(min(Data), max(Data), length.out = NoBins+1L)
  H = diff(Breaks)[1]
  Hist = graphics::hist(Data, breaks = Breaks, plot = FALSE)
  Counts = Hist$counts
  list(Breaks = Breaks, Counts = Counts, N = N, SupportPoints = unique(c(range(Data), if (any(Data == 0))0)),
    MinimumSpread = max(2 * H, 0.001 * Range),
    MaximumSpreadOverride = max(Range / 5, 4 * Range / FDBins, 4 * H), FDBins = FDBins)
}
.combinedBounds = function(Layout, Prepared) {
  # Set spread limits in the physical bounds and logarithmic encoding.
  # Return the updated genotype layout.
  Lower = Layout$ParameterLowerBounds
  Upper = Layout$ParameterUpperBounds
  Spread = which(Layout$ParameterNames == 'Spread')
  Free = Layout$FreeParameters
  Lower[Spread] = pmax(Lower[Spread], Prepared$MinimumSpread)
  Upper[Spread] = Prepared$MaximumSpreadOverride
  if (any(Lower[Spread] >= Upper[Spread])) stop('Combined spread bounds leave no search interval.')
  IL = Lower[Free]
  IU = Upper[Free]
  IL[Layout$SpreadGenes] = log(IL[Layout$SpreadGenes])
  IU[Layout$SpreadGenes] = log(IU[Layout$SpreadGenes])
  Layout$ParameterLowerBounds = Lower
  Layout$ParameterUpperBounds = Upper
  Layout$InterpolationLower = IL
  Layout$InterpolationUpper = IU
  Layout
}
.combinedSupport = function(Params, Prepared) {
  # n/t are positive everywhere. The log-normal families cover half-lines;
  # with both directions present their only possible interior gap is {0}.
  # Training extrema plus observed zero therefore suffice, independent of N.
  Active = GetWeights(Params) > 0
  Types = names(Params)[Active]
  if (any(Types %in% c('n', 't'))) return(TRUE)
  if (is.null(Prepared$SupportPoints)) stop('Recreate combined prepared data for the training support check.')
  Location = vapply(Params[Active], function(P) P[['Location']], numeric(1))
  Location[Location == 0] = .Machine$double.eps
  Left = max(c(-Inf, 2 * pmax(0, Location[Types == 'lnls'])))
  Right = min(c(Inf, 2 * pmin(0, Location[Types == 'lnrs'])))
  all(Prepared$SupportPoints < Left | Prepared$SupportPoints > Right)
}
.combinedScore = function(Params, Prepared) {
  # Calculate the normalized histogram error and combined overlap error.
  # Params [1:k] contains the active components. Prepared contains the target and limits.
  # Return the loss and the feasibility checks.
  S = combined_histogram_cpp(Params, Prepared$Breaks, Prepared$Counts, Prepared$N,
    details = length(Params) > 1L)
  D = S$DensityError
  AllOwn = S$AllOwn
  Widths = S$FWHM
  AllWidth = all(is.finite(Widths)&Widths >= Prepared$MinimumSpread * (1-1e-12))
  Area = 0
  if (length(Params) == 1L) Loss = 10000 else {
    # The histogram already contains weighted component masses in the same order.
    Area = DensityOverlap4Mixture(PDFs = S$BinProbComponents, Total = TRUE, Weights = GetWeights(Params))
    Loss = .5 * D / Prepared$DensityScale+.5 * Area
  }
  AllSupport = .combinedSupport(Params, Prepared)
  if (!AllOwn || !AllWidth || !AllSupport) Loss = Inf
  list(Loss = Loss, DensityError = D, GridArea = Area, AllOwn = AllOwn, AllWidth = AllWidth,
    AllSupport = AllSupport, FWHM = Widths)
}

.combinedRefine = function(Genotype, Layout, Score, Budget = 5000L) {
  # Refine active weights and physical parameters at fixed expression and families.
  # INPUT
  # Genotype   [1:d] Candidate with d genes.
  # Layout     Matching genotype layout.
  # Score      Function that evaluates the decoded parameters.
  # Budget     (Optional) Maximum number of evaluations (default 5000).
  # DETAILS
  # Use bounded stats::nlminb, followed by shrinking coordinate polls with a
  # joint pattern move. Every score counts, including invalid proposals.
  # Preserve the best evaluated feasible candidate and use at most Budget
  # calls, independently of wall time or nlminb's convergence/gradient counts.
  # No test data, pruning or change of objective/parameter bounds is involved.
  P = expressPhenotype_Xega(Genotype, Layout, Validate = FALSE)
  Active = P$KeptComponentGeneblockIndices
  FreeActive = which(Layout$ParameterComponentGeneblockIndices[Layout$FreeParameters] %in% Active)
  Coordinates = c(Layout$WeightGenes[Active], Layout$ParameterGenes[FreeActive])
  Initial = Genotype[Coordinates]
  State = new.env(parent = emptyenv())
  State$Calls = 0L
  State$Invalid = 0L
  State$Best = Inf
  State$X = Initial
  State$First = NA_real_
  State$Trace = list()
  State$NLStatus = 'not run'
  State$NLMessage = ''
  Evaluate = function(X) {
    if (State$Calls >= Budget) stop(structure(list(message = 'local evaluation budget reached', call = NULL),
      class = c('local_budget', 'error', 'condition')))
    G = Genotype
    G[Coordinates] = X
    D = expressPhenotype_Xega(G, Layout, Validate = FALSE)
    Params = D$DistParams
    Valid = D$Valid
    Value = Inf
    if (Valid) {
      S = Score(Params)
      Value = S$Loss
    }
    State$Calls = State$Calls+1L
    if (State$Calls == 1L) State$First = Value
    if (!is.finite(Value)) State$Invalid = State$Invalid+1L
    if (is.finite(Value) && Value < State$Best) {
      State$Best = Value
      State$X = X
      State$Trace[[length(State$Trace)+1L]] = data.frame(Call = State$Calls, Loss = Value)
    }
    if (is.finite(Value)) Value else 1e8
  }
  Start = proc.time()
  tryCatch({
    invisible(Evaluate(Initial))
    NLO = stats::nlminb(Initial, Evaluate, lower = rep(0, length(Initial)), upper = rep(1, length(Initial)),
      control = list(eval.max = Budget, iter.max = Budget, rel.tol = 1e-10, x.tol = 1e-9))
    State$NLStatus = as.character(NLO$convergence)
    State$NLMessage = NLO$message
    Step = .02
    CycleX = State$X
    CycleLoss = State$Best
    while (State$Calls < Budget) {
      Before = State$X
      BeforeLoss = State$Best
      for (J in seq_along(Coordinates)) {
        Anchor = State$X
        for (Direction in c(-1, 1)) {
          Trial = Anchor
          Trial[J] = max(0, min(1, Anchor[J]+Direction * Step))
          invisible(Evaluate(Trial))
        }
      }
      if (State$Best < BeforeLoss-1e-13) {
        Pattern = pmin(1, pmax(0, 2 * State$X-Before))
        invisible(Evaluate(Pattern))
      } else {
        Step = Step / 2
        if (Step < 1e-7) {
          # From the same point and loss the next complete cycle repeats exactly.
          if (identical(State$X, CycleX) && identical(State$Best, CycleLoss)) break
          Step = .02
          CycleX = State$X
          CycleLoss = State$Best
        }
      }
    }
  }, local_budget = function(e) NULL)
  Time = proc.time()-Start
  G = Genotype
  G[Coordinates] = State$X
  D = expressPhenotype_Xega(G, Layout, Validate = FALSE)
  Params = D$DistParams
  list(Genotype = G, DistParams = Params, InitialLoss = State$First, Loss = State$Best,
    Calls = State$Calls, InvalidCalls = State$Invalid, CPU = sum(Time[1:2]), Wall = Time[['elapsed']],
    NLStatus = State$NLStatus, NLMessage = State$NLMessage, Trace = do.call(rbind, State$Trace), Coordinates = Coordinates)
}
.combinedEncode = function(Params, Layout) {
  # Canonical Xega encoding of a fixed proposed structure; return NULL if its
  # family counts exceed the allowed component pool.
  Types = names(Params)
  Used = integer()
  Active = integer()
  G = rep(.5, Layout$GenotypeLength)
  G[Layout$ExpressionGenes] = .1
  Values = Layout$ParameterLowerBounds
  for (J in seq_along(Params)) {
    Available = setdiff(which(Layout$DisTypes == Types[J]), Used)
    if (!length(Available)) return(NULL)
    Block = Available[1]
    Used = c(Used, Block)
    Active = c(Active, Block)
    Positions = which(Layout$ParameterComponentGeneblockIndices == Block)
    Names = Layout$ParameterNames[Positions]
    Values[Positions] = pmin(Layout$ParameterUpperBounds[Positions],
      pmax(Layout$ParameterLowerBounds[Positions], Params[[J]][Names]))
    G[Layout$WeightGenes[Block]] = Params[[J]][['Weight']]
  }
  G[Layout$ExpressionGenes[Active-Layout$NrRequiredComponentGeneblocks]] = .9
  Free = Values[Layout$FreeParameters]
  Free[Layout$SpreadGenes] = log(Free[Layout$SpreadGenes])
  G[Layout$ParameterGenes] = pmin(1, pmax(0, (Free-Layout$InterpolationLower) / (Layout$InterpolationUpper-Layout$InterpolationLower)))
  G
}

.combinedReference = function(Train, Prepared, Layout) {
  # Fit each allowed single-family reference to the training histogram.
  # Apply the same spread and full width at half maximum limits.
  Breaks = Prepared$Breaks
  Counts = Prepared$Counts
  N = Prepared$N
  Floor = Prepared$MinimumSpread
  LowerPhysical = Layout$ParameterLowerBounds
  UpperPhysical = Layout$ParameterUpperBounds
  ParameterNames = Layout$ParameterNames
  ComponentIndices = Layout$ParameterComponentGeneblockIndices
  Types = Layout$DisTypes
  Best = Inf
  Reference = NULL
  Evaluations = 0L
  Rows = list()
  Start = proc.time()
  for (Family in intersect(c('n', 't', 'lnls', 'lnrs'), Types)) {
    Block = which(Types == Family)[1]
    Indices = which(ComponentIndices == Block)
    Names = ParameterNames[Indices]
    Lower = LowerPhysical[Indices]
    Upper = UpperPhysical[Indices]
    Spread = which(Names == 'Spread')
    Free = which(Upper > Lower)
    Lower[Spread] = log(Lower[Spread])
    Upper[Spread] = log(Upper[Spread])
    Decode = function(Z) {
      P = Lower
      P[Free] = Lower[Free]+Z * (Upper[Free]-Lower[Free])
      P[Spread] = exp(P[Spread])
      stats::setNames(list(c(Weight = 1, stats::setNames(P, Names))), Family)
    }
    Counter = new.env(parent = emptyenv())
    Counter$Calls = 0L
    Objective = function(Z) {
      Counter$Calls = Counter$Calls+1L
      Params = Decode(Z)
      S = combined_histogram_cpp(Params, Breaks, Counts, N)
      D = S$DensityError
      Width = S$FWHM
      if (any(Width < Floor * (1-1e-12)) || !.combinedSupport(Params, Prepared)) return(1e6)
      D
    }
    Grid = expand.grid(Location = as.numeric(quantile(Train, c(.25, .5, .75))), Scale = c(.5, 1, 2),
      DF = if (Family == 't') c(3, 10, 25) else 10)
    for (i in seq_len(nrow(Grid))) {
      P = Lower
      P[Names == 'Location'] = Grid$Location[i]
      P[Spread] = log(max(Floor, sd(Train) * Grid$Scale[i]))
      P[Names == 'DegreesOfFreedom'] = Grid$DF[i]
      Z = pmin(1, pmax(0, (P[Free]-Lower[Free]) / (Upper[Free]-Lower[Free])))
      O = stats::optim(Z, Objective, method = 'L-BFGS-B', lower = 0, upper = 1, control = list(maxit = 1500, factr = 1e7, pgtol = 1e-9))
      Value = O$value
      Convergence = O$convergence
      Parameters = O$par
      Rows[[length(Rows)+1L]] = data.frame(Family, Start = i, Error = Value, Convergence)
      Candidate = Decode(Parameters)
      if (is.finite(Value) && Value < Best && .combinedSupport(Candidate, Prepared)) {
        Best = Value
        Reference = Candidate
      }
    }
    Evaluations = Evaluations+Counter$Calls
  }
  Timing = proc.time()-Start
  list(Reference = Reference, DensityScale = Best, ReferenceCalls = Evaluations,
    ReferenceCPU = sum(Timing[1:2]), ReferenceFits = do.call(rbind, Rows))
}

.combinedCenters = function(Data, ClusterNo) {
  # One deterministic minimum-SSE partition for the specified K.
  Centers = FCPS::kmeansClustering(Data, ClusterNo, Type = "Ckmeans.1d.dp")$Centroids
  if (length(Centers) != ClusterNo || any(!is.finite(Centers)))
    stop("FCPS did not return the requested Ckmeans.1d.dp centers.")
  as.numeric(Centers)
}

.combinedSplit = function(Params, Layout, Train, Prepared, Split) {
  # Split the specified component into two normals.
  # Use training observations assigned to the component to calculate two centers.
  # Respect the family pool and component-count limit.
  if (length(Params) >= Layout$MaxComponents) return(list(Genotype = NULL, Reason = 'maximum component count', KMeansCalls = 0L))
  Types = names(Params)
  NormalCount = sum(Types == 'n')-as.integer(Types[Split] == 'n')+2L
  if (NormalCount > sum(Layout$DisTypes == 'n')) return(list(Genotype = NULL, Reason = 'normal family pool full', KMeansCalls = 0L))
  D = PDF4Mixture(Train, Params, Validate = FALSE)
  Parts = D$PDF
  Winners = max.col(Parts, ties.method = 'first')
  Data = Train[Winners == Split]
  if (length(unique(Data)) < 2L || length(Data) < 4L) return(list(Genotype = NULL, Reason = 'insufficient distinct own observations', KMeansCalls = 0L))
  Centers = .combinedCenters(Data, 2L)
  Calls = 1L
  Labels = max.col(-abs(outer(Data, Centers, '-')), ties.method = 'first')
  if (any(tabulate(Labels, nbins = 2L) < 2L)) return(list(Genotype = NULL, Reason = 'child has fewer than two observations', KMeansCalls = Calls))
  Parent = Params[[Split]]
  Children = list()
  for (J in 1:2) {
    Subset = Data[Labels == J]
    Spread = min(Prepared$MaximumSpreadOverride, max(Prepared$MinimumSpread, sd(Subset)))
    Children[[J]] = c(Weight = Parent[['Weight']] * length(Subset) / length(Data), Location = mean(Subset), Spread = Spread)
  }
  names(Children) = c('n', 'n')
  Candidate = append(Params[-Split], Children)
  G = .combinedEncode(Candidate, Layout)
  list(Genotype = G, Reason = 'proposed', Split = Split, Centers = Centers, KMeansCalls = Calls, OwnObservations = length(Data))
}
.combinedFamilies = function(Params, Layout) {
  # One pass only; replace one family, preserve its weight/location and a
  # comparable standard deviation. Newly proposed t has df=10.
  Neighbors = list()
  for (J in seq_along(Params)) for (Family in setdiff(Layout$Families, names(Params)[J])) {
    Old = Params[[J]]
    SD = Old[['Spread']]
    if (names(Params)[J] == 't' && Old[['DegreesOfFreedom']] > 2) SD = SD * sqrt(Old[['DegreesOfFreedom']] / (Old[['DegreesOfFreedom']]-2))
    Spread = if (Family == 't') SD * sqrt(8 / 10) else SD
    Component = c(Weight = Old[['Weight']], Location = Old[['Location']], Spread = Spread)
    if (Family == 't') Component = c(Component, DegreesOfFreedom = 10)
    Candidate = Params
    Candidate[[J]] = Component
    names(Candidate)[J] = Family
    G = .combinedEncode(Candidate, Layout)
    if (!is.null(G)) Neighbors[[paste(J, Family, sep = '_')]] = G
  }
  Neighbors
}
.combinedBranch = function(Genotype, Layout, InitialLoss, Train, Prepared, Budget = 50000L) {
  # INPUT
  # Genotype     [1:d] Candidate with d genes.
  # Layout       Matching genotype layout.
  # InitialLoss  Initial candidate loss.
  # Train        [1:N] Training observations.
  # Prepared     Histogram, fitted reference and parameter limits.
  # Budget       (Optional) Maximum number of evaluations (default 50000).
  # DETAILS
  # Per-candidate limits: 10% parent, 25% families,
  # 40% shared among all admissible splits,
  # then 25% families; each pass uses one common parent, not a cascade.
  # Allocate unused proposal evaluations to the parent model.
  # Always keep the best feasible state under the SAME training objective.
  Score = function(Params).combinedScore(Params, Prepared)
  S = new.env(parent = emptyenv())
  S$Calls = 0L
  S$Invalid = 0L
  S$Rows = list()
  S$Genotype = Genotype
  S$Loss = InitialLoss
  S$Accepted = character()
  S$SplitReason = 'not requested'
  S$KMeansCalls = 0L
  Refine = function(G, Calls, Name) {
    Before = S$Loss
    O = .combinedRefine(G, Layout, Score, as.integer(Calls))
    NewG = O$Genotype
    Loss = O$Loss
    Used = O$Calls
    Invalid = O$InvalidCalls
    First = O$InitialLoss
    CPU = O$CPU
    Wall = O$Wall
    NLStatus = O$NLStatus
    NLMessage = O$NLMessage
    S$Calls = S$Calls+Used
    S$Invalid = S$Invalid+Invalid
    Accepted = is.finite(Loss) && Loss < S$Loss
    if (Accepted) {
      S$Genotype = NewG
      S$Loss = Loss
      S$Accepted = c(S$Accepted, Name)
    }
    S$Rows[[length(S$Rows)+1L]] = data.frame(Step = Name, Budget = Calls, Calls = Used, Invalid, Initial = First,
      CandidateLoss = Loss, PreviousBest = Before, BestLoss = S$Loss, Accepted, CPU, Wall, NLStatus, NLMessage)
    invisible(NULL)
  }
  Split = function(Calls) {
    D = expressPhenotype_Xega(S$Genotype, Layout, Validate = FALSE)
    Params = D$DistParams
    Proposals = list()
    Reasons = character()
    for (J in seq_along(Params)) {
      P = .combinedSplit(Params, Layout, Train, Prepared, Split = J)
      G = P$Genotype
      KCalls = P$KMeansCalls
      Reasons = c(Reasons, P$Reason)
      S$KMeansCalls = S$KMeansCalls+KCalls
      if (!is.null(G)) Proposals[[as.character(J)]] = G
    }
    S$SplitReason = paste(Reasons, collapse = '; ')
    Number = length(Proposals)
    if (!Number) {
      Refine(S$Genotype, Calls, 'splits unavailable: parent')
      return(invisible(NULL))
    }
    Each = rep(as.integer(Calls%/%Number), Number)
    if (Calls%%Number) Each[seq_len(Calls%%Number)] = Each[seq_len(Calls%%Number)]+1L
    for (i in seq_along(Proposals)) Refine(Proposals[[i]], Each[i], paste('split component', names(Proposals)[i]))
  }
  Families = function(Calls, Name = 'family') {
    D = expressPhenotype_Xega(S$Genotype, Layout, Validate = FALSE)
    Params = D$DistParams
    Neighbors = .combinedFamilies(Params, Layout)
    Number = length(Neighbors)
    if (!Number) {
      Refine(S$Genotype, Calls, 'families unavailable: parent')
      return(invisible(NULL))
    }
    Each = rep(as.integer(Calls%/%Number), Number)
    if (Calls%%Number) Each[seq_len(Calls%%Number)] = Each[seq_len(Calls%%Number)]+1L
    # Generate every neighbor from the same pre-family parent; no cascade.
    for (i in seq_along(Neighbors)) Refine(Neighbors[[i]], Each[i], paste0(Name, ' ', names(Neighbors)[i]))
  }
  Start = proc.time()
  ParentBudget = as.integer(Budget / 10L)
  Refine(Genotype, ParentBudget, 'parent')
  SplitBudget = as.integer(Budget * 2 / 5)
  FamilyBudget = Budget-ParentBudget-SplitBudget
  BeforeBudget = as.integer(FamilyBudget%/%2)
  Families(BeforeBudget, 'family before split')
  Split(SplitBudget)
  Families(FamilyBudget-BeforeBudget, 'family after split')
  Timing = proc.time()-Start
  D = expressPhenotype_Xega(S$Genotype, Layout, Validate = FALSE)
  Params = D$DistParams
  list(Genotype = S$Genotype, DistParams = Params, Loss = S$Loss, InitialLoss = InitialLoss,
    Calls = S$Calls, InvalidCalls = S$Invalid, CPU = sum(Timing[1:2]), Wall = Timing[['elapsed']],
    Steps = do.call(rbind, S$Rows), Accepted = paste(S$Accepted, collapse = '; '),
    SplitReason = S$SplitReason, KMeansCalls = S$KMeansCalls)
}

.combinedArchive = function(Archive, Individual, Layout, Restart, Generation) {
  # Master-side observation of cached epoch results, in fixed island order.
  # Keep one best genotype per K without new evaluations, decoding or RNG.
  IDs = Individual$PopulationModelIDs
  Fitness = Individual$PopulationFitness
  Valid = which(IDs > 0 & is.finite(Fitness))
  Sizes = lengths(Layout$CandidateStructures)
  Counts = Sizes[IDs[Valid]]
  for (K in sort(unique(Counts))) {
    At = Valid[Counts == K]
    Best = At[which.max(Fitness[At])]
    Key = as.character(K)
    Previous = Archive[[Key]]
    if (is.null(Previous) || Fitness[Best] > Previous$Fitness) {
      Archive[[Key]] = list(ModelID = IDs[Best], Fitness = Fitness[Best],
        Genotype = Individual$Population[[Best]]$gene1,
        Origin = list(Restart = Restart, Generation = Generation, Island = Individual$Island))
    }
  }
  Archive
}

.combinedLocalSearch = function(Archive, Layout, Train, Prepared, Budget) {
  # At most two different K share ONE local budget. The archive is already
  # scored; selection uses training fitness only, with first-row tie order.
  Individuals = Archive$Individuals
  Genes = Archive$Genotypes
  Sizes = lengths(Layout$CandidateStructures)
  Rows = which(is.finite(Individuals$Fitness) & Individuals$ModelID > 0)
  Rows = Rows[order(-Individuals$Fitness[Rows], seq_along(Rows))]
  Chosen = head(Rows[!duplicated(Sizes[Individuals$ModelID[Rows]])], 2L)
  if (!length(Chosen)) stop('Combined archive has no finite candidate.')
  Budgets = rep(as.integer(Budget%/%length(Chosen)), length(Chosen))
  Budgets[1] = Budgets[1]+Budget-sum(Budgets)
  Branches = Steps = list()
  Start = proc.time()
  for (I in seq_along(Chosen)) {
    Row = Chosen[I]
    Branch = .combinedBranch(Genes[Row, ], Layout,
      -Individuals$Fitness[Row], Train, Prepared, Budgets[I])
    Branches[[I]] = Branch
    Steps[[I]] = cbind(Candidate = I, Branch$Steps)
  }
  Losses = vapply(Branches, function(B) B$Loss, numeric(1))
  Winner = which.min(Losses)
  Selected = Branches[[Winner]]
  Timing = proc.time()-Start
  for (Field in c('Calls', 'InvalidCalls', 'KMeansCalls'))
    Selected[[Field]] = sum(vapply(Branches, function(B) B[[Field]], integer(1)))
  Selected$Steps = do.call(rbind, Steps)
  Selected$CPU = sum(Timing[1:2])
  Selected$Wall = Timing[['elapsed']]
  Selected$ChosenRows = Chosen
  Selected$ChosenK = Sizes[Individuals$ModelID[Chosen]]
  Selected$Branches = Branches
  Selected$Winner = Winner
  Selected
}
