expressPhenotype_GA = function(DisTypes, x, minWeight = NULL, Validate = TRUE) {
  # Result=expressPhenotype_GA(DisTypes, x, minWeight=NULL, Validate=TRUE);
  # Names identify logical genotype components, not phenotype row numbers.
  # Named separately from the normalized-coordinate Xega decoder.
  # DESCRIPTION
  # Decode the GA chromosome into a list of physical components.
  # INPUT
  # DisTypes            [1:k] Family codes in chromosome block order. Repeated codes
  #                     identify separate components.
  #                     "n" - normal (Gaussian)
  #                     "lnls" - left-skewed (mirrored) log-normal
  #                     "lnrs" - right-skewed log-normal
  #                     "t" - location-scale Student t
  #                     "tn" - noncentral t
  #                     "sn" - skew-normal (requires the sn package)
  # x                   [1:d] Physical chromosome. The first k genes are weights.
  #                     The remaining genes follow .distParameterNames(type, Encoding=TRUE).
  #                     Count three genes per n, lnls or lnrs and four per t, tn or sn,
  #                     including each weight. Use expressPhenotype_Xega for normalized genes.
  # minWeight           (Optional) NULL (default) keeps all blocks. Otherwise keep only weights
  #                     strictly greater than this cutoff and normalize the retained weights.
  # Validate            (Optional) TRUE (default) validates and orders by mode. FALSE preserves
  #                     block order for a checked GA chromosome and layout.
  #
  # OUTPUT
  # DistParams          [1:r] List of r retained components in mode order (block order with Validate=FALSE).
  # KeptComponentGeneblockIndices [1:r] Original block indices in component order.
  # With minWeight=NULL, r = k. The decoder normalizes the retained weights.
  NrComponentGeneblocks = length(DisTypes)
  Weights = x[seq_len(NrComponentGeneblocks)]
  ParameterValues = vector("list", NrComponentGeneblocks)
  Position = NrComponentGeneblocks
  for (i in seq_len(NrComponentGeneblocks)) {
    Fields = .distParameterNames(DisTypes[i], Encoding = TRUE)
    ParameterValues[[i]] = x[Position + seq_along(Fields)]
    Position = Position + length(Fields)
  }
  if (Position != length(x)) stop("Chromosome length does not match the component layout.")
  Keep = seq_len(NrComponentGeneblocks)
  if (!is.null(minWeight)) Keep = which(Weights > minWeight)
  if (!length(Keep)) return(list(DistParams = list(), KeptComponentGeneblockIndices = integer()))
  DistParams = .distParamsFromEncoding(DisTypes[Keep], ParameterValues[Keep], Weights[Keep])
  DistParams = SetWeights(DistParams, GetWeights(DistParams), Normalize = TRUE)
  # Validate and order the model when Validate is TRUE.
  Order = seq_along(DistParams)
  if (Validate) Order = OrderDistParams(DistParams)
  # Return chromosome block indices in model order.
  return(list(DistParams = DistParams[Order], KeptComponentGeneblockIndices = Keep[Order]))
}
