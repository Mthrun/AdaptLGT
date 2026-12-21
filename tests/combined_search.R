# Check the NDO histogram target, component constraints and fitness replay.
library(AdaptLGT)
Prepare = getFromNamespace(".combinedPrepare", "AdaptLGT")
Score = getFromNamespace(".combinedScore", "AdaptLGT")
Histogram = getFromNamespace("combined_histogram_cpp", "AdaptLGT")
Data = c(qnorm(seq(.01, .99, length.out = 50), -2, .55),
         qnorm(seq(.01, .99, length.out = 50), 2, .55))
Prepared = Prepare(Data, "FD")
Reference = list(n = c(Weight = 1, Location = mean(Data), Spread = sd(Data)))
Target = Histogram(Reference, Prepared$Breaks, Prepared$Counts, Prepared$N)
Prepared$DensityScale = Target$DensityError
stopifnot(identical(names(Target), c("FWHM", "DensityError", "OwnObservations",
  "AllOwn", "BinProbabilities", "BinProbComponents")))
Model = list(n = c(Weight = .5, Location = -2, Spread = .55),
             n = c(Weight = .5, Location = 2, Spread = .55))
Result = Score(Model, Prepared)
stopifnot(Result$AllOwn, Result$AllWidth, Result$AllSupport, is.finite(Result$Loss),
          isTRUE(all.equal(Result$Loss, .5 * Result$DensityError / Prepared$DensityScale + .5 * Result$GridArea)))
Tied = list(n = c(Weight = .5, Location = 0, Spread = 1),
            n = c(Weight = .5, Location = 0, Spread = 1))
stopifnot(!Score(Tied, Prepared)$AllOwn, is.infinite(Score(Tied, Prepared)$Loss))

# Short technical searches check both modes.
Original = SelectMixtureXega(Data, DisTypes = c("n", "n"),
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  Seed = 3101, Verbose = FALSE, nrCores = 1)
stopifnot(length(Original$DistParams) == 2, is.finite(Original$Fitness),
          identical(Original$Settings$Search, "DE_GAfitness"))

# Each earlier name must select the same model and follow the same search path.
Short = list(Data = Data, OptionalDisTypes = c("n", "n", "t"), MaxComponents = 3,
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  LocalBudget = 500, Seed = 3101, Verbose = FALSE, nrCores = 1)
GAfitness = do.call(SelectMixtureXega, c(Short, list(Search = "DE_GAfitness")))
EarlierGA = do.call(SelectMixtureXega, c(Short, list(Search = "original")))
Combined = do.call(SelectMixtureXega, c(Short, list(Search = "DE_NDO_withLocalSearch")))
EarlierNDO = do.call(SelectMixtureXega, c(Short, list(Search = "combined")))
Fields = c("DistParams", "Fitness", "Genotype", "AllEpochs")
stopifnot(identical(GAfitness$Settings$Search, "DE_GAfitness"),
          identical(EarlierGA$Settings$Search, GAfitness$Settings$Search),
          identical(Combined$Settings$Search, "DE_NDO_withLocalSearch"),
          identical(EarlierNDO$Settings$Search, Combined$Settings$Search),
          identical(GAfitness[Fields], EarlierGA[Fields]),
          identical(Combined[Fields], EarlierNDO[Fields]))

# A custom pool keeps its initial population. Two epochs cannot trigger the stop.
ShortStop = do.call(SelectMixtureXega, c(Short, list(Search = "DE_NDO_withLocalSearch", EarlyStop = TRUE)))
stopifnot(!Combined$Settings$EarlyStop, ShortStop$Settings$EarlyStop,
          identical(ShortStop$InitialPopulation, Combined$InitialPopulation),
          identical(ShortStop[Fields], Combined[Fields]))

# The second NDO start must follow the first stream, regardless of the epoch count.
RNGkind("L'Ecuyer-CMRG")
set.seed(Short$Seed)
Stream = .Random.seed
Initial = Combined$InitialPopulation$Individuals
for (Start in 1:2) {
  Stream = parallel::nextRNGStream(Stream)
  E = Combined$AllEpochs[Combined$AllEpochs$Restart == Start, ]
  stopifnot(all(Initial$InitializationSeed[Initial$Restart == Start] == paste(Stream, collapse = ",")),
            E$Seed[1L] == paste(parallel::nextRNGSubStream(Stream), collapse = ","))
}

Final = Score(Combined$DistParams, Combined$FitnessData$CombinedPrepared)
stopifnot(isTRUE(all.equal(-Final$Loss, Combined$Fitness, tolerance = 1e-12)),
          is.finite(Combined$Fitness), Combined$EvaluationCounts$Local <= 500)

# Keep the single-family reference outside the candidate population.
stopifnot(all(lengths(Combined$GenotypeLayout$CandidateStructures) >= 2L),
          length(Combined$DistParams) >= 2L, Combined$EvaluationCounts$Reference > 0L)
Seconds = unlist(Combined$Timing)
stopifnot(identical(names(Seconds), c("Preparation", "Initialization", "Evolution",
  "Migration", "LocalSearch", "Total")), all(is.finite(Seconds)), all(Seconds >= 0),
  sum(Seconds[1:5]) <= Seconds["Total"] + 1e-8)

# Plot the stored search without consuming random numbers.
Before = .Random.seed
grDevices::pdf(NULL)
Panels = PlotXegaConvergence(Combined)
grDevices::dev.off()
E = Combined$AllEpochs
First = E$Restart == 1L & E$Epoch == 1L
stopifnot(identical(Before, .Random.seed), all(rowSums(Panels$ByK) == 40L),
          all(Panels$Population$Structures <= 3L), nrow(Panels$Improvement) == 4L,
          Panels$Improvement$Gain[1] == max(E$Fitness[First]) - max(E$StartFitness[First]))
