MeanSigmaTransformation = function(M, S) {
  variance = log(1+S^2/M^2)
  sig = sqrt(variance)
  mu = log(abs(M))-0.5*variance
  return(c(mu,sig))
}

LogMuSigmaTransformation = function(M, S) {
  var = (exp(S^2)-1)*exp(2*M+S^2)
  sig = sqrt(var)
  mu = exp(M+S^2/2)
  return(c(mu,sig))
}
