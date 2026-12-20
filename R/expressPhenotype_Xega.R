expressPhenotype_Xega = function(Genotype, Environment, Validate = TRUE) {
  # V=expressPhenotype_Xega(Genotype, Environment, Validate=TRUE);
  #
  #	Public Xega decoder; kept separate from physical GA decoding.
  #
  # INPUT
  # Genotype             [1:d] Finite real vector with d = Environment$GenotypeLength.
  #                      Reflect coordinates into [0,1].
  # Environment          Shared ComponentGeneblock/parameter layout and current Lambda.
  #                      Use the GenotypeLayout returned by SelectMixtureXega;
  #                      it includes the final Lambda needed to replay its Genotype.
  #                      WeightFloor applies to each active component, independent of Lambda.
  #                      MinComponents/MaxComponents constrain the phenotype.
  # Validate             (Optional) TRUE (default) validates and orders the physical model.
  #                      FALSE skips both for a trusted prepared layout;
  #                      genotype checks, reflection and weight repair still run.
  #
  # OUTPUT
  # DistParams           [1:k] List of k active components, ordered by mode. Weight comes first.
  #                      Read active weights with GetWeights(DistParams).
  # KeptComponentGeneblockIndices     [1:k] Original blocks aligned with DistParams, as in expressPhenotype_GA.
  #                      With Validate=FALSE, retain active ComponentGeneblock order rather than mode order.
  # RawWeights           [1:NrComponentGeneblocks] repaired weights; zero for silent components.
  # PrunedComponentGeneblockIndices          Empty; this decoder does not remove components.
  # Valid                FALSE for an empty model or a violated component limit.
  # ModelID              Allowed structure identifier; zero for an invalid model.
  # NrParameters         Active free distribution parameters plus free weights.
  # 
  # DESCRIPTION
  # Decode normalized Xega coordinates, expression genes and physical parameters.
  # Apply the weight floor BEFORE scoring; do not pass a GA vector.
  # Reused by fitness, initialization checks, population reports and final output.
  #
  # DETAILS
  # An expression gene of at least 0.5 enables an optional
  # ComponentGeneblock; the highest scores enforce the pre-pruning component-count limits.
  # These scores let different structures compete even when Lambda=0.
  # Repair all active weights with the same lower bound. Lambda controls only fitness.
  # Optional expression genes select components. This decoder does not remove small weights.
  # With DE_GAfitness, SelectMixtureXega checks small optional components by BIC after evolution.
  #
  # Source: GA weight repair method.

  # Reject malformed inputs before indexing the genotype or calling density code.
  # Each position must contain one finite real number; NA/Inf cannot be reflected.
  if (!is.numeric(Genotype) || is.complex(Genotype) ||
      length(Genotype) != Environment$GenotypeLength || any(!is.finite(Genotype)))
    stop("Expected a finite real-valued genotype of the configured length.", call. = TRUE)

  # DE mutation adds a scaled difference to a base vector and can overshoot.
  # Mark only coordinates outside the encoding interval; this is NOT a check
  # against the physical bounds of means, scales or degrees of freedom.
  Outside = Genotype < 0 | Genotype > 1

  # Fold the marked values back into [0,1], including repeated overshoots.
  # Modulo 2 produces [0,2); 1-abs(r-1) reflects its upper half into [0,1].
  # Examples: -0.2 -> 0.2, 1.2 -> 0.8, 2.3 -> 0.3. In-range values are unchanged.
  # These are real-valued coordinates, not binary genes.
  Genotype[Outside] = 1 - abs((Genotype[Outside] %% 2) - 1)

  Fixed = !is.null(Environment$FixedMap)
  if (Fixed) {
    OfferedComponentGeneblockIndices = seq_along(Environment$DisTypes)
  } else {
    # Required components occupy the first NrRequiredComponentGeneblocks ComponentGeneblocks in the common layout.
    # They have no optional expression score and must be offered in every phenotype.
    NrRequiredComponentGeneblocks = Environment$NrRequiredComponentGeneblocks
    # Extract optional expression scores by their genotype positions.
    # A score controls whether a ComponentGeneblock is offered; it is NOT its mixture weight.
    Scores = Genotype[Environment$ExpressionGenes]
    # Count scores >=0.5, then respect the total component limits after accounting
    # for the required prefix. If too many/few optional ComponentGeneblocks pass the threshold,
    # use the highest-scoring ComponentGeneblocks to enforce the pre-pruning count.
    NrOfferedOptionalComponentGeneblocks = min(Environment$MaxComponents - NrRequiredComponentGeneblocks,
      max(Environment$MinComponents - NrRequiredComponentGeneblocks, sum(Scores >= 0.5)))
    # Deterministic ties avoid a stochastic fitness for an unchanged genotype.
    # order() returns positions in the OPTIONAL score vector. Add NrRequiredComponentGeneblocks to
    # convert them to full ComponentGeneblock indices, append the required prefix, then sort.
    # seq_len(0) is empty, so no accidental 1:0 indices arise for zero optional ComponentGeneblocks.
    OfferedComponentGeneblockIndices = sort(c(seq_len(NrRequiredComponentGeneblocks),
      NrRequiredComponentGeneblocks + order(Scores, decreasing = TRUE)[seq_len(NrOfferedOptionalComponentGeneblocks)]))
  }
  # Apply the same weight floor to required and optional active components.
  WeightLower = rep(Environment$WeightFloor, length(OfferedComponentGeneblockIndices))
  # Read the weight scores for offered ComponentGeneblocks only. Silent ComponentGeneblocks are not included
  # in normalization and therefore consume no probability mass.
  Weights = Genotype[Environment$WeightGenes[OfferedComponentGeneblockIndices]]
  # Repair the weights of the offered components.
  Weights = repair_weights_cpp(Weights, WeightLower, rep(1, length(Weights)))
  # Keep a full-ComponentGeneblock diagnostic vector. Zero entries include silent ComponentGeneblocks;
  # RawWeights means AFTER repair, in original component order.
  RawWeights = numeric(length(Environment$DisTypes))
  # Copy the repaired weights into their original positions in the full pool.
  RawWeights[OfferedComponentGeneblockIndices] = Weights
  # Keep all expressed components. BIC removal occurs after the search.
  ActiveComponentGeneblockIndices = OfferedComponentGeneblockIndices
  # Normalize residual floating-point error after repair.
  if (length(Weights) && sum(Weights) > 0)
    Weights = Weights / sum(Weights)

  # Check component limits and weights before fitness evaluation.
  NrComponents = length(ActiveComponentGeneblockIndices)
  # Allow numerical rounding at the weight floor.
  Valid = NrComponents >= Environment$MinComponents &&
    NrComponents <= Environment$MaxComponents &&
    length(Weights) > 0L && all(is.finite(Weights)) &&
    abs(sum(Weights) - 1) <= 1e-12 &&
    all(Weights >= Environment$WeightFloor - 1e-12)

  # Start with every physical lower bound, including fixed parameters whose
  # lower and upper bounds coincide. Only free parameters will be overwritten.
  Values = Environment$ParameterLowerBounds
  # Map each free parameter coordinate g in [0,1] to its interpolation interval:
  # value = lower + g*(upper-lower). Non-scale parameters use their physical units.
  FreeValues = Environment$InterpolationLower + Genotype[Environment$ParameterGenes] *
    (Environment$InterpolationUpper - Environment$InterpolationLower)
  # Scale parameters were encoded between LOG bounds. Exponentiation maps them
  # back to positive physical scales: scale = lower*(upper/lower)^g.
  FreeValues[Environment$SpreadGenes] = exp(FreeValues[Environment$SpreadGenes])
  # Free contains indices in the FULL flattened physical-parameter vector;
  # SpreadGenes instead indexes the smaller FreeValues vector.
  Free = Environment$FreeParameters
  # Insert free values and guard against rounding outside physical bounds.
  # Fixed parameters remain unchanged at their common lower/upper bound.
  Values[Free] = pmin(Environment$ParameterUpperBounds[Free],
    pmax(Environment$ParameterLowerBounds[Free], FreeValues))
  # Report weight degrees of freedom only. Normally k active weights with
  # sum=1 have k-1 free parameters. If required floors already exhaust the unit
  # mass, all weights are fixed and the count is zero. No BIC selection uses it.
  if (NrComponents * Environment$WeightFloor >= 1 - 1e-12) {
    NrWeightParameters = 0L
  } else {
    NrWeightParameters = max(0L, NrComponents - 1L)
  }

  # Retain active types even when the candidate fails a validity check.
  if (!Fixed) ActiveTypes = Environment$DisTypes[ActiveComponentGeneblockIndices]
  # Translate a valid composition key to its predefined diagnostic model ID.
  # Invalid phenotypes use ID zero and are assigned -Inf by the fitness callback.
  if (isTRUE(Valid)) {
    if (Fixed) ModelID = 1L else {
      # Build an order-independent composition key: match each active type to the
      # family list, count copies per family, then join the counts with colons.
      # For Families=c("n","t"), two normals and one t produce the key "2:1".
      # This key identifies a structure; it is not a gene or an evolutionary objective.
      Key = paste(tabulate(match(ActiveTypes, Environment$Families),
                            nbins = length(Environment$Families)), collapse = ":")
      ModelID = unname(Environment$ModelIDs[Key])
    }
  } else {
    ModelID = 0L
  }

  # Assemble the expressed mixture plus diagnostics; dormant genes stay in the
  # original genotype so mutation can reactivate their ComponentGeneblocks in later generations.
  # Physical component values have one authoritative named representation.
  # Sorting the phenotype does NOT permute genotype ComponentGeneblocks: reorder KeptComponentGeneblockIndices
  # with the same permutation so required flags and bounds remain attached.
  if (Fixed) {
    DistParams = .fixedDistParams(c(Weights, Values), Environment$FixedMap)
  } else {
    DistParams = .distParamsFromEncoding(ActiveTypes,
      unname(split(Values, Environment$ParameterComponentGeneblockIndices))[ActiveComponentGeneblockIndices], Weights)
  }
  # Validate and order the model when Validate is TRUE.
  if (Valid && Validate) {
    ComponentOrder = tryCatch(OrderDistParams(DistParams), error = function(e) NULL)
    if (is.null(ComponentOrder)) {
      Valid = FALSE
      ModelID = 0L
    } else {
      DistParams = DistParams[ComponentOrder]
      ActiveComponentGeneblockIndices = ActiveComponentGeneblockIndices[ComponentOrder]
    }
  }
  out = list(DistParams = DistParams, KeptComponentGeneblockIndices = ActiveComponentGeneblockIndices,
    RawWeights = RawWeights, PrunedComponentGeneblockIndices = integer(), Valid = Valid,
    ModelID = ModelID,
    NrParameters = sum(Environment$ParameterComponentGeneblockIndices[Free] %in% ActiveComponentGeneblockIndices) + NrWeightParameters)

  return(out)
}
