
dsymln = function(x, mean, sigma, leftSkewed = FALSE, log = FALSE) {
  if(mean == 0) mean = .Machine$double.eps  # mean 0 is not defined, will create problems with GA
  res = MeanSigmaTransformation(mean, sigma)
  muLog = res[1]
  sigmaLog = res[2]
  if(mean < 0) {
    if(leftSkewed){
      # dlnorm handles out-of-support values as -Inf in log mode, retaining NA/NaN.
      if(log) y = dlnorm(-x, muLog, sigmaLog, log = TRUE)
      else {
        ind=which(x<0)
        y=x*0
        y[ind] = dlnorm(-x[ind], muLog, sigmaLog)
      }
    }else{
      # Shifting Z by 2*mean permits a negative mean without changing right skew.
      y = dlnorm(-2*mean+x, muLog, sigmaLog, log = log)
    }
  } else {
    if(leftSkewed){
      # X = 2*mean - Z is left-skewed with positive mean; no sign warning is needed.
      y = dlnorm(2*mean-x, muLog, sigmaLog, log = log)
    }
    else{
      y = dlnorm(x, muLog, sigmaLog, log = log)
    }
  }
  return(y)
}

psymln = function(q, mean, sigma, leftSkewed = FALSE) {
  if(mean == 0) mean = .Machine$double.eps  # mean 0 is not defined, will create problems with GA
  res = MeanSigmaTransformation(mean, sigma)
  muLog = res[1]
  sigmaLog = res[2]
  if(mean < 0) {
    if(leftSkewed) y = 1-plnorm(-q, muLog, sigmaLog)
    else y = plnorm(-2*mean+q, muLog, sigmaLog)
  } else {
    if(leftSkewed) y = 1-plnorm(2*mean-q, muLog, sigmaLog)
    else y = plnorm(q, muLog, sigmaLog)
  }
  return(y)
}

qsymln = function(p, mean, sigma, leftSkewed = FALSE) {
  res = MeanSigmaTransformation(mean, sigma)
  muLog = res[1]
  sigmaLog = res[2]
  if(mean < 0) {
    #  Q(-X, p) = -Q(X, 1-p); upper-tail inversion preserves tiny p and input order.
    if(leftSkewed) y = -qlnorm(p,muLog,sigmaLog,lower.tail=FALSE)
    else {
      y = qlnorm(p,muLog,sigmaLog) + 2*mean  # since the mean is negative +- is -
    }
  } else {
    # the shifted reflection uses the same upper-tail inversion, without sorting.
    if(leftSkewed) y = 2*mean - qlnorm(p,muLog,sigmaLog,lower.tail=FALSE)
    else y = qlnorm(p, muLog, sigmaLog)
  }
  return(y)
}

rsymln = function(n, mean, sigma, leftSkewed = FALSE) {
  res = MeanSigmaTransformation(mean, sigma)
  muLog = res[1]
  sigmaLog = res[2]
  if(mean < 0) {
    if(leftSkewed) y = -rlnorm(n,muLog,sigmaLog)
    else y = rlnorm(n,muLog,sigmaLog) + 2*mean # since the mean is negative +- is -
  } else {
    if(leftSkewed) y = 2*mean - rlnorm(n,muLog,sigmaLog)
    else y = rlnorm(n, muLog, sigmaLog)
  }
  return(y)
}
