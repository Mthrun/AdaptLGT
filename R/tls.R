
.checkTlsParameters = function(df, mu, sigma, np) {
  if(!is.numeric(df) || length(df) == 0 || anyNA(df) || any(df <= 0))
    stop("Invalid t degrees of freedom: df must be > 0 (received ",
         paste(head(df, 3), collapse = ", "), ").", call. = FALSE)
  if(!is.numeric(sigma) || length(sigma) == 0 || any(!is.finite(sigma)) || any(sigma <= 0))
    stop("Invalid t scale: sigma must be finite and > 0 (received ",
         paste(head(sigma, 3), collapse = ", "), ").", call. = FALSE)
  if(!is.numeric(mu) || length(mu) == 0 || any(!is.finite(mu)) ||
     !is.numeric(np) || length(np) != 1 || !is.finite(np))
    stop("Invalid t location/noncentrality: mu and np must be finite; np must be scalar.", call. = FALSE)
  invisible(NULL)
}

# density for t location-scale family

dtls = function(x, df, mu = 0, sigma = 1, np = 0, log = FALSE) {
  # Invalid parameters are errors, not values to pass on after a warning.
  .checkTlsParameters(df, mu, sigma, np)
  # The location-scale Jacobian is -log(sigma); retain the central/noncentral dispatch.
  if(log) {
    if(np == 0) return(dt((x - mu)/sigma, df, log = TRUE) - base::log(sigma))
    else return(suppressWarnings(dt((x - mu)/sigma, df, np, log = TRUE)) - base::log(sigma))
  }
  if(np == 0) return((1/sigma)*dt((x - mu)/sigma, df))
  else return((1/sigma)*suppressWarnings(dt((x - mu)/sigma, df, np)))
}

# cdf for t location-scale family
ptls = function(q, df, mu = 0, sigma = 1, np = 0) {
  # Invalid parameters are errors, not values to pass on after a warning.
  .checkTlsParameters(df, mu, sigma, np)
  if(np == 0) return(pt((q - mu)/sigma, df))
  else return(suppressWarnings(pt((q - mu)/sigma, df, np)))

}

# quantiles for t location-scale family
qtls = function(p, df, mu = 0, sigma = 1, np = 0) {
  #  Invalid parameters are errors, not values to pass on after a warning.
  .checkTlsParameters(df, mu, sigma, np)
  if(np == 0) return(qt(p, df) * sigma + mu)
  else return(suppressWarnings(qt(p, df, np) * sigma + mu))
}

# random sampling for t location-scale family
rtls = function(n, df, mu = 0, sigma = 1, np = 0) {
  # Invalid parameters are errors, not values to pass on after a warning.
  .checkTlsParameters(df, mu, sigma, np)
  if(np == 0) return(rt(n,df) * sigma + mu)
  else return(rt(n,df, np) * sigma + mu)
}

