Bayes4Mixtures = function(Data, DistParams, PlotIt = FALSE, CorrectBorders = FALSE,Color=NULL,xlab='Data',lwd=4){
  # DistParams is authoritative; arrays below are local read-only numerical views.
  DistParams = SortDistParams(DistParams)
  DisTypes = names(DistParams)
  Weights = GetWeights(DistParams)

  # V=Bayes4Mixtures(Data, DistParams);
  # DESCRIPTION
  # Compute component posteriors under the package's existing Bayes calculation.
  # INPUT
  # Data Observation vector; DistParams named numeric components, Weight first.
  # PlotIt Draw posteriors. CorrectBorders extends the extreme n/t classifications.
  # Color Optional component colors in the sorted model order; xlab and lwd plot controls.
  # OUTPUT
  # Posteriors, Evidence, unweighted Likelihoods and the DistParams defining the
  # component-column order. Whole components are ordered by mode, median fallback.
  # DETAILS
  # Local weight/type arrays are read-only views of DistParams. The original
  # evidence-underflow policy is retained; this change is not a posterior rewrite.
  # Source: AdaptGauss-derived AdaptLGT routine, Luca Brinkmann 01/2025.

  nrDistr = length(DisTypes)
  Kernels = unique(Data)
  UNsortInd = match(Data, Kernels)
  nrKernels = length(Kernels)

  # p(x|c_i)
  likelhoods = PDF4Mixture(Kernels, DistParams)$PDFsComponents

  # p(x) = f(x|DistParams)
  evidence = likelhoods %*% Weights

  # to prevent division error:
  ZeroInd = which(evidence==0);
  if(length(ZeroInd) > 0){
    evidence[ZeroInd] =10^(-7)
  }

  PClassGivenData = matrix(0, nrKernels, nrDistr);
  for(i in c(1:nrDistr)){
    # p(c_i|x) = p(x|c_i)*p(c_i)/p(x)
    PClassGivenData[,i] = likelhoods[,i]*Weights[i] / evidence
  }

  if(CorrectBorders) {
    if(any(!DisTypes %in% c("n", "t"))) {
      message("Correct borders is only implemented for gaussian and t-location-scale mixture distributions")
    } else {
      # n and central t have their component mode at the named Location.
      modes = vapply(DistParams, `[[`, numeric(1), "Location", USE.NAMES = FALSE)
      minMode = min(modes)
      minModInd <- which.min(modes)
      LowerInd = which(Kernels<minMode)
      for(i in c(1:nrDistr)){
        PClassGivenData[LowerInd,i] = 0
      }
      PClassGivenData[LowerInd,minModInd] = 1
      maxMode = max(modes)
      maxModInd = which.max(modes)
      HigherInd = which(Kernels>maxMode)
      for(i in c(1:nrDistr)){
        PClassGivenData[HigherInd,i] = 0
      }
      PClassGivenData[HigherInd,maxModInd] = 1
    }
  }

  Posteriors = matrix(0, length(Data), nrDistr)
  for(i in c(1:nrDistr)){
    Posteriors[,i] = PClassGivenData[UNsortInd,i]
  }

  evidence = evidence[UNsortInd];

  if(PlotIt==TRUE){
    def.par = par(no.readonly = TRUE) # save default, for resetting...
    on.exit(par(def.par))
    if(is.null(Color))
      color = rainbow(nrDistr)
    else
      color=Color
    xlim=c(min(Data,na.rm=T),max(Data,na.rm=T))
    ylim=c(0,1.05)
    plot.new()
    par(xaxs='i')
    par(yaxs='i')
    par(usr=c(xlim,ylim))
    ind=order(Data)
    if(CorrectBorders){

    for(i in 1:nrDistr){
      points(Data[ind], Posteriors[ind,i], col = color[i],type='l',lwd=lwd)
    }
    }else{
      for(i in 1:nrDistr){
        points(Data[ind], Posteriors[ind,i], col = color[i],type='l',lwd=lwd)
      }
    }
    axis(1,xlim=xlim,col="black",las=1) #x-Achse
    axis(2,ylim=ylim,col="black",las=1) #y-Achse
    title(ylab='Posteriori',xlab=xlab)
  }

  res = list(Posteriors = Posteriors, Evidence=evidence, Likelihoods = likelhoods, DistParams = DistParams)
  return (res)
}
