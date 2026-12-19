CRPS4Mixture = function(Data, DistParams, rel.tol = 1e-7, subdivisions = 500L) {
  # V = CRPS4Mixture(Data, DistParams, rel.tol = 1e-7, subdivisions = 500L)
  #
  # DESCRIPTION
  # Calculate the mean continuous ranked probability score (CRPS) for a mixture.
  # Smaller scores indicate better predictions. Use test observations to assess prediction.
  # The function evaluates the supplied model. It does not fit model parameters.
  #
  # INPUT
  # Data           Numeric vector with at least one observation. All values must be finite.
  # DistParams     Named list of component parameter vectors. Names identify the distribution families.
  #                Each vector contains Weight and the named parameters for its family.
  #                See ValidateDistParams for the required fields. Repeated family names are permitted.
  #                Weights must be nonnegative. Their sum must differ from one by at most 1e-6.
  # rel.tol        Relative tolerance for numerical integration. Default: 1e-7.
  #                Supply one finite number from 1e-12 up to, but not including, one.
  # subdivisions   Maximum number of subdivisions for each integration interval. Default: 500L.
  #                Supply one finite integer of at least 20.
  #
  # OUTPUT (list)
  # CRPS               Arithmetic mean of the observation scores. This is not their sum.
  #                    The score has the same units as Data. Smaller values are better.
  # n                  Number of observations in Data.
  # K                  Number of supplied components, including components with zero weight.
  # IntegrationError   Sum of numerical integration error estimates on the original data scale.
  #                    Zero for the Gaussian formula. This value excludes floating-point rounding errors.
  #                    This value is not a statistical confidence interval.
  # DistParams         Supplied component list. Parameter values and component order remain unchanged.
  #
  # DETAILS
  # Let F be the mixture cumulative distribution function (CDF), and let y be an observation.
  #   CRPS(F, y) = integral from -Inf to Inf of (F(z) - I(y <= z))^2 dz
  # I(y <= z) equals one when y <= z. Otherwise, it equals zero.
  # The function uses the full mixture CDF. It does not average the component scores.
  # Gaussian mixtures use an exact formula. Other mixtures use numerical integration over the full support.
  # A failed finite interval is bisected once after the existing observation-kink refinement.
  # The retry is accepted only when both half-interval integrations converge.
  # Components with zero weight do not contribute to the score.
  # Do not combine raw CRPS values from datasets with different scales.
  #
  # NOTES
  # Invalid input or a calculation failure gives a warning and returns NA for CRPS.
  # An active t or tn component with degrees of freedom <= 0.5 gives a warning and returns Inf.
  # An active component has a positive weight.
  Result = list(CRPS = NA_real_, n = length(Data), K = length(DistParams),
                IntegrationError = NA_real_, DistParams = DistParams)
  Fail = function(Message) {warning(Message, call. = FALSE); Result}
  if(!is.numeric(Data) || is.complex(Data) || !length(Data) || any(!is.finite(Data)))
    return(Fail("CRPS needs nonempty, finite numeric observations."))
  if(!is.numeric(rel.tol) || is.complex(rel.tol) || length(rel.tol) != 1L ||
     !is.finite(rel.tol) || rel.tol < 1e-12 || rel.tol >= 1 ||
     !is.numeric(subdivisions) || is.complex(subdivisions) ||
     length(subdivisions) != 1L || !is.finite(subdivisions) || subdivisions < 20 ||
     subdivisions != as.integer(subdivisions)) return(Fail("Invalid CRPS integration controls."))
  Model = tryCatch(ValidateDistParams(DistParams), error = function(e) {
    warning(conditionMessage(e), call. = FALSE); NULL
  })
  if(is.null(Model)) return(Result)
  Weights = GetWeights(Model)
  if(abs(sum(Weights) - 1) > 1e-6) return(Fail("CRPS mixture weights must sum to one."))
  Model = Model[Weights > 0]
  Weights = GetWeights(Model); Weights = Weights / sum(Weights)
  Types = names(Model)
  # Squared t tails are integrable only when df exceeds one half.
  Heavy = vapply(seq_along(Model), function(k) {
    Types[k] %in% c("t", "tn") && Model[[k]][["DegreesOfFreedom"]] <= 0.5
  }, logical(1))
  if(any(Heavy)) {
    Result$CRPS = Inf
    return(Fail("CRPS is infinite for an active t component with df <= 0.5."))
  }
  # Use the exact Gaussian-mixture expression when all components are normal.
  if(all(Types == "n")) {
    AbsoluteMean = function(x, s) 2 * s * stats::dnorm(x / s) + x * (2 * stats::pnorm(x / s) - 1)
    First = Second = 0
    for(j in seq_along(Model)) {
      Mu = Model[[j]][["Location"]]; SD = Model[[j]][["Spread"]]
      First = First + Weights[j] * mean(AbsoluteMean(as.numeric(Data) - Mu, SD))
      for(k in seq_along(Model)) {
        OtherSD = Model[[k]][["Spread"]]
        Largest = max(SD, OtherSD)
        PairSD = Largest * sqrt((SD / Largest)^2 + (OtherSD / Largest)^2)
        Second = Second + Weights[j] * Weights[k] * AbsoluteMean(Mu - Model[[k]][["Location"]], PairSD)
      }
    }
    Value = First - Second / 2
    if(!is.finite(Value) || Value < -1e-12 * max(1, First, Second))
      return(Fail("Gaussian CRPS calculation failed."))
    Result$CRPS = max(0, Value)
    Result$IntegrationError = 0
    return(Result)
  }
  tryCatch({
    Quantiles = vapply(seq_along(Model), function(k) {
      .componentDistribution(c(.01, .25, .5, .75, .99), Model[[k]], Types[k], "q")
    }, numeric(5))
    Center = stats::median(Quantiles[3, ])
    Scale = max(Quantiles[4, ] - Quantiles[2, ], diff(range(Quantiles[3, ])))
    if(!is.finite(Center) || !is.finite(Scale) || Scale <= 0 || any(!is.finite(Quantiles)))
      return(Fail("Cannot obtain finite CRPS integration bounds."))
    # Standardize integration coordinates, but keep the supplied model unchanged.
    CDF = function(z, Lower = TRUE) {
      x = Center + Scale * z
      Values = lapply(seq_along(Model), function(k) {
        C = Model[[k]]; Type = Types[k]
        if(Type == "n") P = stats::pnorm(x, C[["Location"]], C[["Spread"]], lower.tail = Lower)
        else if(Type %in% c("t", "tn")) {
          u = (x - C[["Location"]]) / C[["Spread"]]
          if(Type == "t" || C[["Noncentrality"]] == 0)
            P = stats::pt(u, C[["DegreesOfFreedom"]], lower.tail = Lower)
          else P = stats::pt(u, C[["DegreesOfFreedom"]], ncp = C[["Noncentrality"]], lower.tail = Lower)
        } else {
          P = .componentDistribution(x, C, Type, "p")
          if(!Lower) P = 1 - P
        }
        Weights[k] * P
      })
      Reduce(`+`, Values)
    }
    Error = 0
    Integrate = function(Fun, Breaks, Refine = numeric(), Bound = 1) {
      Breaks = sort(unique(Breaks))
      if(length(Breaks) < 2L) return(0)
      sum(vapply(seq_len(length(Breaks) - 1L), function(i) {
        Width = Breaks[i + 1L] - Breaks[i]
        # Bound the error for intervals at floating-point resolution.
        if(is.finite(Width) && (2 * Bound * Width <= rel.tol / length(Breaks) ||
           Width <= 64 * .Machine$double.eps * max(1, abs(Breaks[c(i, i + 1L)])))) {
          Error <<- Error + 2 * Bound * Width
          return(Width * Fun(Breaks[i] + Width / 2))
        }
        V = stats::integrate(Fun, Breaks[i], Breaks[i + 1L], rel.tol = rel.tol,
          abs.tol = rel.tol / length(Breaks), subdivisions = subdivisions, stop.on.error = FALSE)
        # Split at observation kinks if the first integration fails.
        Cuts = Refine[Refine > Breaks[i] & Refine < Breaks[i + 1L]]
        if(V$message != "OK" && length(Cuts))
          return(Integrate(Fun, c(Breaks[i], Cuts, Breaks[i + 1L]), Bound = Bound))
        # Cancellation can falsely flag a bounded signed integral as divergent.
        # Retry once; preserve the original failure unless both halves converge.
        if(V$message != "OK" && is.finite(Width)) {
          Mid = Breaks[i] + Width / 2
          Left = stats::integrate(Fun, Breaks[i], Mid, rel.tol = rel.tol,
            abs.tol = rel.tol / (2 * length(Breaks)), subdivisions = subdivisions, stop.on.error = FALSE)
          Right = stats::integrate(Fun, Mid, Breaks[i + 1L], rel.tol = rel.tol,
            abs.tol = rel.tol / (2 * length(Breaks)), subdivisions = subdivisions, stop.on.error = FALSE)
          if(Left$message == "OK" && Right$message == "OK") {
            V$value = Left$value + Right$value
            V$abs.error = Left$abs.error + Right$abs.error
            V$message = "OK"
          }
        }
        if(V$message != "OK") warning(paste("CRPS integration:", V$message), call. = FALSE)
        Error <<- Error + V$abs.error
        if(V$message != "OK") return(NA_real_)
        V$value
      }, numeric(1)))
    }
    Knots = sort(unique(c(0, (as.numeric(Quantiles) - Center) / Scale)))
    Anchor = Integrate(function(z) CDF(z)^2, c(-Inf, Knots[Knots <= 0])) +
             Integrate(function(z) CDF(z, FALSE)^2, c(Knots[Knots >= 0], Inf))
    # CRPS(F,y)-CRPS(F,a) = E[abs(X-y)-abs(X-a)].
    # The bounded difference also works for Cauchy components.
    Y = sort((as.numeric(Data) - Center) / Scale)
    N = length(Y); MeanY = mean(Y)
    Lower = min(0, Y[1]); Upper = max(0, Y[N])
    Prefix = c(0, cumsum(Y / N))
    Suffix = c(rev(cumsum(rev(Y / N))), 0)
    Difference = function(z) {
      # The difference is constant outside the data and anchor range.
      z = pmax(Lower, pmin(Upper, z))
      J = findInterval(z, Y)
      ifelse(z < 0, 2 * (z * (J / N) - Prefix[J + 1L]) + MeanY,
             2 * (Suffix[J + 1L] - z * ((N - J) / N)) - MeanY)
    }
    # Integrate each bounded expectation in probability space.
    # This retains components much narrower than the observation range.
    Correction = sum(vapply(seq_along(Model), function(k) {
      Probabilities = .componentDistribution(c(as.numeric(Data), Center), Model[[k]], Types[k], "p")
      Bounds = c(0, .01, .25, .5, .75, .99, 1,
                 stats::quantile(Probabilities, c(.25, .5, .75), names = FALSE))
      Fun = function(p) {
        z = (.componentDistribution(p, Model[[k]], Types[k], "q") - Center) / Scale
        Weights[k] * Difference(z)
      }
      Integrate(Fun, Bounds, unique(Probabilities), Bound = Weights[k] * mean(abs(Y)))
    }, numeric(1)))
    Value = (Anchor + Correction) * Scale
    if(!is.finite(Value) || Value < -10 * Error * Scale)
      return(Fail("CRPS integration did not produce a valid finite score."))
    Result$CRPS = max(0, Value)
    Result$IntegrationError = Error * Scale
    Result
  }, error = function(e) Fail(paste("CRPS calculation failed:", conditionMessage(e))))
}

CRPS_1D_GMM = function(Data, DistParams, rel.tol = 1e-7, subdivisions = 500L) {
  # Use the same score for Gaussian and mixed-family models.
  if(any(!names(DistParams) %in% "n")) {
    warning("CRPS_1D_GMM requires Gaussian components.", call. = FALSE)
    return(list(CRPS = NA_real_, n = length(Data), K = length(DistParams),
                IntegrationError = NA_real_, DistParams = DistParams))
  }
  CRPS4Mixture(Data, DistParams, rel.tol, subdivisions)
}
