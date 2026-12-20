PlotXegaConvergence = function(Fit) {
  # Result = PlotXegaConvergence(Fit)
  #
  # DESCRIPTION
  # Plot the evolution of a fitted Xega population. Use one time axis per start.
  # Use only stored results. Do not fit the model again.
  #
  # INPUT
  # Fit          Result of SelectMixtureXega with AllEpochs, PopulationHistory
  #              and GenotypeLayout$CandidateStructures. Both search modes are valid.
  #
  # OUTPUT
  # Draw four panels on the current graphics device. Return a list invisibly.
  # Islands      One row per island and epoch with the recorded fitness.
  # Population   One row per start and generation snapshot with the structure count.
  # ByK          [1:m,1:q] Counts of individuals for m snapshots in Population order
  #              and q component counts. Column names give the component counts.
  # Improvement  One row per epoch with the change in the best fitness across islands.
  #
  # DETAILS
  # Generation zero describes the initial population. Subsequent counts precede
  # migration. A structure is one composition of distribution families.
  # Compare fitness at the start and end of an epoch under the same Lambda.
  # For older results use the preceding epoch only within a start at equal Lambda.
  # Exclude BIC removal and local refinement from all panels.
  # Use signed log scales for fitness and gain. Keep the original axis values.
  # Each row below the curves shows one island's gap to the best final fitness
  # in the same start and epoch. A zero gap includes all ties.

  E = Fit$AllEpochs
  H = Fit$PopulationHistory
  Sizes = lengths(Fit$GenotypeLayout$CandidateStructures)
  if (!length(Sizes) || !NROW(E) || !NROW(H) ||
      !all(c("Restart","Epoch","Generations","Island","Lambda","Fitness") %in% names(E)) ||
      !all(c("Restart","Generation","ModelID","Individuals") %in% names(H)) ||
      !all(H$ModelID %in% seq_along(Sizes)))
    stop("Supply a SelectMixtureXega result with epoch and population records.")

  # Count each structure once across all islands. ModelTable is sorted by fitness.
  E = E[order(E$Restart, E$Epoch, E$Island), ]
  H = H[order(H$Restart, H$Generation), ]
  Snapshots = H[c("Restart", "Generation")]
  First = !duplicated(Snapshots)
  Population = Snapshots[First, ]
  Group = cumsum(First)
  Population$Structures = as.vector(rowsum(as.integer(H$Individuals > 0), Group))
  ByK = stats::xtabs(Individuals ~ Group + K,
    data = data.frame(Individuals = H$Individuals, Group = Group, K = Sizes[H$ModelID]))

  # Compare global best values. A different island can lead at each boundary.
  Improvement = stats::aggregate(Fitness ~ Restart + Generations + Lambda, E, max)
  Improvement = Improvement[order(Improvement$Restart, Improvement$Generations), ]
  if ("StartFitness" %in% names(E)) {
    Starts = stats::aggregate(StartFitness ~ Restart + Generations + Lambda, E, max)
    Before = Starts$StartFitness[order(Starts$Restart, Starts$Generations)]
  } else {
    Before = c(NA_real_, head(Improvement$Fitness, -1L))
    Before[c(TRUE, diff(Improvement$Restart) != 0 | diff(Improvement$Lambda) != 0)] = NA_real_
  }
  Improvement$Gain = Improvement$Fitness - Before
  Improvement$Gain[!is.finite(Improvement$Gain)] = NA_real_

  # Keep the generation numbers of each start. Leave a space between starts.
  R = unique(E$Restart)
  Islands = sort(unique(E$Island))
  Last = max(E$Generations)
  Ticks = sort(unique(c(0, E$Generations)))
  Step = max(diff(Ticks))
  MarkerWidth = min(.8 * min(diff(Ticks)), .04 * Last)
  Width = Last + max(1.6 * Step, .21 * Last)
  Offset = (seq_along(R) - 1) * Width
  X = Population$Generation + Offset[match(Population$Restart, R)]
  BarWidth = pmin(.42 * Step, .45 * c(Inf, diff(X)), .45 * c(diff(X), Inf))
  XE = E$Generations + Offset[match(E$Restart, R)]
  XG = Improvement$Generations + Offset[match(Improvement$Restart, R)]
  if (length(Ticks) > 5L) Ticks = Ticks[round(seq(1, length(Ticks), length.out = 4))]

  # Use original fitness values as labels on the signed log scale.
  End = DataVisualizations::SignedLog(E$Fitness)
  Incoming = if ("StartFitness" %in% names(E)) DataVisualizations::SignedLog(E$StartFitness)
  FitRange = range(End, Incoming, finite = TRUE)
  RawRange = range(E$Fitness, E$StartFitness, finite = TRUE)
  FitLabels = if (RawRange[2] < 0 && RawRange[1] < 2 * RawRange[2]) {
    -rev(grDevices::axisTicks(log10(-rev(RawRange)), log = TRUE, nint = 5))
  } else pretty(RawRange, n = 4)
  FitLabels = FitLabels[FitLabels >= RawRange[1] & FitLabels <= RawRange[2]]
  if (!length(FitLabels)) FitLabels = RawRange[1]
  FitTicks = DataVisualizations::SignedLog(FitLabels)

  # Compare islands at the same epoch boundary. Keep exact ties visible.
  Leaders = stats::ave(E$Fitness, E$Restart, E$Epoch, FUN = max)
  Gap = Leaders - E$Fitness
  GapColors = c("#154863", "#198c9b", "#63bfc1", "#abdeda", "#e7eeed")
  GapClass = cut(Gap, c(-Inf, 0, 1e-9, 1e-6, 1e-3, Inf), labels = FALSE)

  # Scale gains before SignedLog so that zero and very small gains remain distinct.
  Gain = Improvement$Gain
  Magnitudes = abs(Gain[is.finite(Gain) & Gain != 0])
  Unit = 1
  GainLabels = 0
  if (length(Magnitudes)) {
    Small = floor(log10(min(Magnitudes)))
    Large = ceiling(log10(max(Magnitudes)))
    Unit = 10^(Small - 1)
    Every = max(1, ceiling((Large - Small + 1) / 7))
    Marks = 10^rev(seq(Large, Small, by = -Every))
    GainLabels = c(-rev(Marks[Marks < -10 * min(Gain, na.rm = TRUE)]), 0,
                   Marks[Marks < 10 * max(Gain, na.rm = TRUE)])
  }
  GainY = DataVisualizations::SignedLog(Gain / Unit)
  GainTicks = DataVisualizations::SignedLog(GainLabels / Unit)
  GainRange = range(GainY, GainTicks, finite = TRUE)

  # Give adjacent component counts distinct hues.
  IslandColors = c("#3166AC", "#D77310", "#008679", "#9553A2")
  if (length(Islands) > 4L) IslandColors = grDevices::hcl.colors(length(Islands), "Dark 3")
  IslandColors = IslandColors[seq_along(Islands)]
  KColors = c("#2866AA", "#EE9225", "#159688", "#AC5F9D", "#E0C442", "#B53F40", "#63BCE1", "#36425B")
  if (ncol(ByK) > length(KColors)) KColors = grDevices::hcl.colors(ncol(ByK), "Dynamic")
  KColors = KColors[seq_len(ncol(ByK))]
  Ink = "#203746"
  Teal = "#087F80"
  Grid = "#DFE7EB"
  Old = graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(Old))
  graphics::par(mfrow = c(2, 2), mar = c(3.9, 5, 4.65, 1.05), mgp = c(3, .65, 0),
    las = 1, cex.axis = .82, col.axis = Ink, col.lab = Ink, col.main = Ink,
    bty = "n", tcl = -.22)
  KeySize = min(.86, graphics::par("pin")[1] / 4.7, graphics::par("pin")[2] / 1.62)
  KeyOffset = 2.45 * graphics::par("csi") / graphics::par("pin")[2]
  Titles = c("A   Best fitness by island", "B   Active structures",
    "C   Individuals by K", "D   Fitness gain per epoch")
  Labels = c("Fitness quality measure", "No. of structures", "No. of individuals", "Fitness gain")
  Limits = list(FitRange, c(0, max(Population$Structures)), c(0, max(rowSums(ByK))), GainRange)
  # Reserve space below the fitness curves for one row per island.
  FitHeight = diff(FitRange)
  if (FitHeight == 0) FitHeight = 1
  Track = FitRange[1] - FitHeight * (.25 + (seq_along(Islands) - .5) * .085)
  Limits[[1]] = c(min(Track) - .055 * FitHeight, FitRange[2] + .05 * FitHeight)
  for (Panel in 1:4) {
    graphics::plot(range(X) + c(-.55, .55)*Step, Limits[[Panel]], type = "n", axes = FALSE,
      xlab = "", ylab = "", xaxs = "i", yaxs = if (Panel == 1) "i" else "r")
    graphics::title(main = Titles[Panel], line = 2.85, adj = 0, cex.main = min(1.2, graphics::par("pin")[1] / 2.5))
    if (Panel %in% c(1L, 4L))
      graphics::mtext("Signed log scale", side = 3, line = 2.98, adj = 1, cex = min(.68, KeySize), col = "#526B77")
    graphics::mtext("No. of generations", side = 1, line = 2.05, cex = .80, col = Ink)
    graphics::mtext(Labels[Panel], side = 2, line = 3.2, las = 0, cex = .79, col = Ink,
      at = if (Panel == 1) mean(FitRange) else mean(Limits[[Panel]]))
    YTicks = switch(Panel, FitTicks, graphics::axTicks(2), graphics::axTicks(2), GainTicks)
    YLabels = switch(Panel, FitLabels, YTicks, YTicks, GainLabels)
    if (Panel == 4 && length(GainLabels) > 1) {
      YLabels = as.expression(lapply(GainLabels, function(y) {
        if (y == 0) return(0)
        if (y < 0) bquote(-10^.(round(log10(-y)))) else bquote(10^.(round(log10(y))))
      }))
    }
    graphics::axis(2, at = YTicks, labels = YLabels, lwd = 0, line = -.2)
    for (i in seq_along(R)) {
      graphics::segments(Offset[i] - .5 * Step, YTicks, Offset[i] + Last + .5 * Step,
        YTicks, col = Grid, lwd = 1)
      graphics::axis(1, at = Offset[i] + Ticks, labels = Ticks, col = "#84939C")
      graphics::mtext(paste("Start", R[i]), side = 3, at = Offset[i] + Last/2, cex = .70, col = Ink)
    }
    if (Panel == 1) {
      for (j in seq_along(Islands)) for (r in R) {
        At = which(E$Island == Islands[j] & E$Restart == r)
        # Preserve the incoming fitness after migration or a change of Lambda.
        if ("StartFitness" %in% names(E)) {
          X0 = c(Offset[match(r, R)], head(XE[At], -1L))
          Y0 = Incoming[At]
          Y0[!is.finite(Y0)] = NA_real_
          graphics::segments(X0, Y0, XE[At], End[At], col = IslandColors[j], lwd = 1.4)
          graphics::points(X0, Y0, col = IslandColors[j], pch = 1, cex = .6)
        } else {
          Pairs = which(diff(E$Lambda[At]) == 0)
          A = At[Pairs]
          B = At[Pairs + 1L]
          if (length(A)) graphics::segments(XE[A], End[A], XE[B], End[B], col = IslandColors[j])
        }
      }
      # Offset symbols horizontally within each epoch. Lines use the exact generations.
      Shift = (match(E$Island, Islands) - (length(Islands) + 1)/2) * MarkerWidth / length(Islands)
      graphics::segments(XE + Shift, End - .017 * FitHeight, XE + Shift, End + .017 * FitHeight,
        col = IslandColors[match(E$Island, Islands)], lwd = 1.5, lend = "butt")
      graphics::legend("topleft", paste("Island", Islands), col = IslandColors, lwd = 2,
        ncol = min(length(Islands), 6L), bty = "n", cex = KeySize, x.intersp = .6,
        seg.len = 1.5, xpd = NA, inset = c(0, -KeyOffset))
      # Show each island separately even when fitness values coincide.
      Center = Track[match(E$Island, Islands)]
      HalfWidth = BarWidth[match(XE, X)]
      graphics::rect(XE - HalfWidth, Center - FitHeight * .038,
                     XE + HalfWidth, Center + FitHeight * .038, col = GapColors[GapClass], border = NA)
      graphics::text(min(X) - Step, Track, labels = Islands, col = IslandColors, cex = KeySize * .95, font = 2, xpd = TRUE)
      graphics::legend(mean(range(X)), FitRange[1] - .12 * FitHeight, horiz = TRUE, xjust = .5, yjust = .5,
        legend = expression("Gap to leader", "0", {} <= 10^-9, {} <= 10^-6, {} <= 10^-3, {} > 10^-3), text.width = NA,
        fill = c(NA, GapColors), border = NA, cex = KeySize, bty = "n", text.col = Ink, x.intersp = .42)
    } else if (Panel == 2) {
      for (r in R) {
        At = Population$Restart == r
        graphics::lines(X[At], Population$Structures[At], type = "o", pch = 16, cex = .7, col = Teal, lwd = 2)
      }
    } else if (Panel == 3) {
      Bottom = numeric(nrow(ByK))
      for (j in seq_len(ncol(ByK))) {
        Top = Bottom + ByK[, j]
        graphics::rect(X - BarWidth, Bottom, X + BarWidth, Top, col = KColors[j], border = NA)
        Bottom = Top
      }
      graphics::legend("topleft", paste0("K=", colnames(ByK)), fill = KColors, border = NA,
        ncol = ncol(ByK), bty = "n", cex = KeySize * min(1, 8/ncol(ByK)),
        x.intersp = .46, xpd = NA, inset = c(0, -KeyOffset))
    } else {
      # Draw each start separately. Zero is a measured gain and NA is a missing comparison.
      for (r in R) {
        At = Improvement$Restart == r
        graphics::lines(XG[At], GainY[At], type = "o", pch = 16, cex = .75, col = Teal, lwd = 1.7)
      }
      if (all(is.na(Gain))) graphics::text(mean(range(X)), 0, "No comparable epochs", pos = 3)
    }
  }
  invisible(list(Islands = E, Population = Population, ByK = ByK, Improvement = Improvement))
}
