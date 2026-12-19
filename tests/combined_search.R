# Check the combined histogram target, component constraints and fitness replay.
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
stopifnot(length(Original$DistParams) == 2, is.finite(Original$Fitness))
Combined = SelectMixtureXega(Data, Search = "combined",
  OptionalDisTypes = c("n", "n", "t"), MaxComponents = 3,
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  LocalBudget = 500, Seed = 3101, Verbose = FALSE, nrCores = 1)
Final = Score(Combined$DistParams, Combined$FitnessData$CombinedPrepared)
stopifnot(isTRUE(all.equal(-Final$Loss, Combined$Fitness, tolerance = 1e-12)),
          is.finite(Combined$Fitness), Combined$EvaluationCounts$Local <= 500)
