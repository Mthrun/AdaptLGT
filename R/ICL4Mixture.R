ICL4Mixture = function(Data, DistParams, eps = 1e-12) {
  # DistParams is authoritative; arrays below are local read-only numerical views.
  DistParams = SortDistParams(DistParams)
  DisTypes = names(DistParams)
  Weights = GetWeights(DistParams)

  # V = ICL4Mixture(Data, DistParams)
  #
  # DESCRIPTION
  # Computes log-likelihood, responsibilities, entropy, BIC and ICL (ICL-BIC approximation)
  # for a 1D mixture model with potentially different component distribution types.
  #
  # ICL is computed using the common ICL-BIC approximation:
  #   BIC = -2 * logLik + m * log(n)
  #   entropy = - sum_i sum_k tau_ik * log(tau_ik)
  #   ICL = BIC + 2 * entropy
  #
  # INPUT
  # Data      [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # eps        Nur fuer Aufrufkompatibilitaet; wird nicht mehr verwendet.
  #
  # OUTPUT (list)
  # ICL              ICL value on deviance scale (lower is better)
  # BIC              BIC value on deviance scale (lower is better)
  # LogLikelihood    total log-likelihood sum_i log p(x_i)
  # entropy          classification entropy of responsibilities
  # responsibilities [n x K] matrix tau_ik = P(z_i = k | x_i)
  # m_params         number of free parameters used in BIC/ICL (sum component params + (K-1))
  # K                number of components
  # n                number of observations
  #
  # NOTES
  # - Requires the density helpers used in PDF4Mixture: dsymln(), dtls()
  # - ICL is most meaningful when interpreting components as clusters (penalizes overlap).
  #
  # Author: (extension based on PDF4Mixture) MCT 12/2025

  Data = as.numeric(Data)
  DisTypes = as.character(DisTypes)
  Weights = as.numeric(Weights)

  K = length(DisTypes)
  stopifnot(length(DistParams) == K, length(Weights) == K)
  stopifnot(all(Weights >= 0))
  stopifnot(abs(sum(Weights) - 1) < 1e-6)

  n = length(Data)

  #  Dichten direkt im Log-Raum auswerten, damit kleine Dichten
  # nicht schon vor der Likelihood-Berechnung auf null unterlaufen.
  logPDFsComponents = matrix(0, nrow = n, ncol = K)

  for (k in seq_len(K)) {
    logPDFsComponents[, k] = .componentDistribution(Data, DistParams[[k]], DisTypes[k], "d", TRUE)
  }

  # Nullgewichte bleiben exakt inaktiv, auch bei nicht-endlichen
  # Log-Dichten der betreffenden Komponente; kein "weight + eps".
  logPDFsComponents[, Weights == 0] = -Inf
  if (anyNA(logPDFsComponents) || any(logPDFsComponents == Inf))
    warning("Component log densities must be finite or -Inf.")

  # Vor dem Addieren der Log-Gewichte zentrieren, damit deren
  # Verhaeltnisse auch bei sehr grossen negativen Log-Dichten erhalten bleiben.
  density_max = apply(logPDFsComponents, 1, max)
  defined = is.finite(density_max)
  log_px = rep(-Inf, n)
  tau = matrix(NA_real_, nrow = n, ncol = K)

  if (any(defined)) {
    centred = sweep(logPDFsComponents[defined, , drop = FALSE], 1,
                    density_max[defined], `-`)
    centred = sweep(centred, 2, log(Weights), `+`)

    # Zweite Verschiebung fuer stabiles Log-Sum-Exp auch bei winzigen
    # positiven Gewichten. Keine kuenstliche Untergrenze fuer die Mischdichte.
    joint_max = apply(centred, 1, max)
    num = exp(sweep(centred, 1, joint_max, `-`))
    denom = rowSums(num)
    log_px[defined] = density_max[defined] + (joint_max + log(denom))

    # Zeilen direkt normalisieren, statt grosse Log-Werte zu subtrahieren.
    tau[defined, ] = num / denom
  }
  logLik = sum(log_px)

  # Sind alle aktiven Log-Dichten -Inf, bleibt log p(x) = -Inf.
  # Die Zuordnung ist dann 0/0 und bleibt NA; keine Ersatzwahrscheinlichkeit.
  if (any(!defined)) {
    # Explain one-sided log-normal support failures without repairing or discarding data.
    Unsupported = .warnLogLikelihoodSupport(Data, DistParams, Weights, density_max)
    # Keep the existing diagnostic for any additional, unrelated undefined rows.
    if (length(Unsupported) < sum(!defined))
      warning("Mixture log density is -Inf; corresponding responsibilities, entropy and ICL are undefined.",
              call. = FALSE)
  }

  # Entropy = - sum_i sum_k tau_ik log(tau_ik)
  #  0 * log(0) = 0 durch Auslassen der Nullterme, ohne positive tau
  # anzuheben. Undefinierte Zuordnungen bleiben auch in der Entropie NA.
  positive = tau > 0
  entropy = -sum(tau[positive] * log(tau[positive]))

  # --- Parameter counting for BIC/ICL ---
  # Per-component parameter counts:
  # n:2, lnls:2, lnrs:2, t:3, tn:3
  p_per_comp = lengths(lapply(DisTypes, .distParameterNames, Encoding = TRUE))

  # total free params = sum component params + (K-1) free weights
  m = sum(p_per_comp) + (K - 1)

  # BIC on deviance scale
  BIC = -2 * logLik + m * log(n)

  # ICL-BIC approximation
  ICL = BIC + 2 * entropy

  # log-scale variants (optional convenience)
  BIC_log = logLik - 0.5 * m * log(n)
  ICL_log = BIC_log - entropy

  list(
    ICL = ICL,
    BIC = BIC,
    LogLikelihood = logLik,
    entropy = entropy,
    responsibilities = tau,
    m_params = m,
    K = K,
    n = n,
    DistParams = DistParams,
    BIC_log = BIC_log,
    ICL_log = ICL_log
  )
}
