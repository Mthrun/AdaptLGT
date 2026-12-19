# Check the numerical fitness contracts and the island GA interface.
library(AdaptLGT)
NativeMAE = getFromNamespace("mae", "AdaptLGT")
NativeRMSE = getFromNamespace("rmse", "AdaptLGT")
NativeChi = getFromNamespace("chi_square_coefficient", "AdaptLGT")
NativeOverlap = getFromNamespace("overlap_error", "AdaptLGT")
Fitness = getFromNamespace("fitnessMixture", "AdaptLGT")
Prepare = getFromNamespace(".prepareGAFitnessData", "AdaptLGT")

# One unit of density error at one of four positions.
PDF = c(0, 0, 0, 1)
PDE = rep(0, 4)
stopifnot(NativeMAE(PDF, PDE) == .25, NativeRMSE(PDF, PDE) == .5)
for (Measure in list(NativeMAE, NativeRMSE)) {
  stopifnot(inherits(tryCatch(Measure(PDF, PDE[-1]), error = identity), "error"))
  stopifnot(inherits(tryCatch(Measure(numeric(), numeric()), error = identity), "error"))
}
stopifnot(NativeChi(.5, 6.5, 10) == 0,
          isTRUE(all.equal(NativeChi(.5, 7, 10), .08)))

Model = list(n = c(Weight = .5, Location = -1, Spread = .5),
             n = c(Weight = .5, Location = 1, Spread = .5))
Single = list(n = c(Weight = 1, Location = -1, Spread = .5))
Breaks = seq(-3, 3, length.out = 7)
N = 100
Counts = c(2, 20, 28, 28, 20, 2)
CDF = CDF4Mixture(Breaks, Model)
Parts = diff(CDF$CDFsComponents)
Mass = diff(CDF$CDFmixture)
D = NativeChi(Mass, Counts, N)
R = NativeOverlap(Parts, FALSE, c(.5, .5))
L = NativeOverlap(Parts, TRUE, c(.5, .5))
stopifnot(isTRUE(all.equal(Fitness(Model, "chisquare", .2, 0, 2,
  breaks = Breaks, observedBins = Counts, N = N), -(1 - .2) * D - .2 * R)),
  isTRUE(all.equal(Fitness(Model, "chisquare", .2, .3, 2,
  breaks = Breaks, observedBins = Counts, N = N), -(1 - .3) * D - .3 * L)),
  Fitness(Single, "chisquare", 0, .3, 2,
  breaks = Breaks, observedBins = Counts, N = N) == -10000)

Data = c(qnorm(seq(.01, .99, length.out = 50), -2, .55),
         qnorm(seq(.01, .99, length.out = 50), 2, .55))
# Each fitness function needs only its own inputs.
Target = PDF4Mixture(Breaks, Model)$PDFmixture
for (Method in c("mae", "rmse")) {
  stopifnot(Fitness(Model, Method, 0, 0, 2, kernels = Breaks, paretoDensity = Target) == 0)
}
for (Method in c("chisquare", "mae", "rmse")) {
  Inputs = if (Method == "chisquare") list(breaks = Breaks, observedBins = Counts, N = N) else
    list(kernels = Breaks, paretoDensity = Target)
  for (Field in names(Inputs)) {
    Args = c(list(Model, Method, 0, 0, 2), Inputs[names(Inputs) != Field])
    Failure = tryCatch(do.call(Fitness, Args), error = conditionMessage)
    stopifnot(identical(Failure, paste0("'", Method, "' requires ", Field, ".")))
  }
}

# Both input forms must give the same overlap error on the same grid.
Grid = DataVisualizations::ParetoDensityEstimation(Data)$kernels
Weighted = PDF4Mixture(Grid, Model)$PDF
Overlap = DensityOverlap4Mixture(Data, Model)
stopifnot(identical(Overlap, DensityOverlap4Mixture(PDFs = Weighted)),
          identical(Overlap, DensityOverlap4Mixture(NULL, NULL, Weighted)),
          DensityOverlap4Mixture(Data, Single) == 0)
for (Inputs in list(list(), list(Data), list(DistParams = Model), list(NULL, Model), list(Data, NULL))) {
  Failure = tryCatch(do.call(DensityOverlap4Mixture, Inputs), error = conditionMessage)
  stopifnot(identical(Failure, "Supply both Data and DistParams, or supply PDFs."))
}

BadPDE = list(kernels = c(-1, 0, 1), paretoDensity = c(.2, .3))
stopifnot(inherits(tryCatch(Prepare(Data, "FD", "mae", BadPDE), error = identity), "error"))

# The requested small technical search has four generations and four islands.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
Serial = GA4MixtureIslands(Data, DisTypes = c("n", "n"),
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  nrCores = 1, Seed = 3101)
SeedAfterSerial = .Random.seed
Parallel = GA4MixtureIslands(Data, DisTypes = c("n", "n"),
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  nrCores = 2, Seed = 3101)
stopifnot(identical(Serial$DistParams, Parallel$DistParams),
          identical(SeedAfterSerial, .Random.seed))

# One generation evaluates the supplied population before creating offspring.
Initial = matrix(rep(c(.5, .5, -2, .55, 2, .55), 40), nrow = 40, byrow = TRUE)
Started = suppressWarnings(GA4MixtureIslands(Data, DisTypes = c("n", "n"),
  StartPopulation = Initial, ConcurrentInit = TRUE,
  PopulationSize = 40, Generations = 1, nrCores = 1, Seed = 3101))
for (Island in Started$Islands) {
  stopifnot(isTRUE(all.equal(unname(Island$GA@population), Initial[1:10, ], tolerance = 0)))
}
stopifnot(inherits(tryCatch(GA4MixtureIslands(Data, DisTypes = "n", ModelSelectionFor = "n"),
  error = identity), "error"))

Concurrent = GA4MixtureIslands(Data, DisTypes = c("n", "n"),
  ConcurrentInit = TRUE, PopulationSize = 40, Generations = 4,
  MigrationIter = 2, nrCores = 1, Seed = 3101)
stopifnot(length(Concurrent$DistParams) == 2,
          is.finite(Concurrent$Islands[[Concurrent$BestIslandIndex]]$GA@fitnessValue))

# BIC-based model selection uses only the training observations.
Selected = GA4Mixture(Data, ModelSelectionFor = list("n", c("n", "n")),
  Monitor = 0, Rho = .05, PopulationSize = 40, Generations = 4, Seed = 3101)
stopifnot(length(Selected$DistParams) %in% 1:2, is.finite(Selected$GA@fitnessValue))

# A diagnostic plot must not change the result or the next random draw.
grDevices::pdf(NULL)
Debug = tryCatch(GA4MixtureIslands(Data, DisTypes = c("n", "n"),
  PopulationSize = 40, Generations = 4, MigrationIter = 2,
  nrCores = 1, Seed = 3101, Debugging = TRUE), finally = grDevices::dev.off())
stopifnot(identical(Serial$DistParams, Debug$DistParams),
          identical(SeedAfterSerial, .Random.seed))
