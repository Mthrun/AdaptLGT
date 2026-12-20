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

  # Leave a gap between starts. Label the actual generation within each start.
  R = unique(E$Restart)
  Islands = unique(E$Island)
  Last = max(E$Generations)
  Step = max(diff(c(0, unique(E$Generations))))
  Width = Last + max(1.6 * Step, .26 * Last)
  Offset = (seq_along(R) - 1) * Width
  X = Population$Generation + Offset[match(Population$Restart, R)]
  BarWidth = pmin(.4 * Step, .45 * c(Inf, diff(X)), .45 * c(diff(X), Inf))
  XE = E$Generations + Offset[match(E$Restart, R)]
  XG = Improvement$Generations + Offset[match(Improvement$Restart, R)]
  Ticks = unique(c(0, E$Generations))
  if (length(Ticks) > 5L) Ticks = Ticks[unique(round(seq(1, length(Ticks), length.out = 4)))]
  IslandColors = grDevices::hcl.colors(length(Islands), "Dark 3")
  KColors = grDevices::hcl.colors(ncol(ByK) + 1L, "BluGrn", rev = TRUE)[-1L]
  Ink = "#203746"
  Teal = "#087F80"
  Old = graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(Old))
  graphics::par(mfrow = c(2, 2), mar = c(4.5, 4.7, 4.6, 1), mgp = c(3, .65, 0), las = 1, cex.axis = .85,
    col.axis = Ink, col.lab = Ink, col.main = Ink, bty = "l")
  Titles = c("A   Best fitness by island", "B   Active structures",
    "C   Individuals by K", "D   Fitness gain per epoch")
  Labels = c("Fitness quality measure", "No. of structures", "No. of individuals", "Fitness gain")
  Limits = list(range(E$Fitness, E$StartFitness, finite = TRUE), c(0, max(Population$Structures)),
    c(0, max(rowSums(ByK))), range(0, Improvement$Gain, finite = TRUE))
  for (Panel in 1:4) {
    graphics::plot(range(X) + c(-.5, .5)*Step, Limits[[Panel]], type = "n", xaxt = "n",
      xlab = "No. of generations", ylab = Labels[Panel], xaxs = "i")
    graphics::title(main = Titles[Panel], line = 2.8, adj = 0)
    graphics::abline(h = graphics::axTicks(2), col = "#E6EBEE")
    for (i in seq_along(R)) {
      graphics::axis(1, at = Offset[i] + Ticks, labels = Ticks)
      graphics::mtext(paste("Start", R[i]), side = 3, at = Offset[i] + Last/2, cex = .72, col = Ink)
    }
    if (Panel == 1) {
      for (j in seq_along(Islands)) for (r in R) {
        At = which(E$Island == Islands[j] & E$Restart == r)
        # Show the true incoming fitness after migration or a change of Lambda.
        if ("StartFitness" %in% names(E)) {
          X0 = c(Offset[match(r, R)], head(XE[At], -1L))
          Y0 = E$StartFitness[At]
          Y0[!is.finite(Y0)] = NA_real_
          graphics::segments(X0, Y0, XE[At], E$Fitness[At], col = IslandColors[j], lwd = 1.5)
          graphics::points(X0, Y0, col = IslandColors[j], pch = 1, cex = .7)
        } else {
          Pairs = which(diff(E$Lambda[At]) == 0)
          A = At[Pairs]
          B = At[Pairs + 1L]
          if (length(A)) graphics::segments(XE[A], E$Fitness[A], XE[B], E$Fitness[B], col = IslandColors[j])
        }
        graphics::points(XE[At], E$Fitness[At], col = IslandColors[j], pch = 16, cex = .75)
      }
      graphics::legend("topleft", paste("Island", Islands), col = IslandColors, lwd = 2,
        ncol = min(length(Islands), 6L), bty = "n", cex = .70, x.intersp = .48, seg.len = 1.5, xpd = NA, inset = c(0, -.18))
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
        ncol = min(ncol(ByK), 8L), bty = "n", cex = .62, x.intersp = .35, xpd = NA, inset = c(0, -.18))
    } else {
      graphics::abline(h = 0, col = Ink)
      graphics::segments(XG, 0, XG, Improvement$Gain, lwd = 2, col = Teal)
      graphics::points(XG, Improvement$Gain, col = Teal, pch = 16)
      if (all(is.na(Improvement$Gain))) graphics::text(mean(range(X)), 0, "No comparable epochs", pos = 3)
    }
  }
  invisible(list(Islands = E, Population = Population, ByK = ByK, Improvement = Improvement))
}
