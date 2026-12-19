ClassifyByDecisionBoundaries=function(Data,DecisionBoundaries=NULL,PlotIt=FALSE,DistParams=NULL){
  # DistParams is authoritative; arrays below are local read-only numerical views.
  if (!is.null(DistParams)) DistParams = SortDistParams(DistParams)

  # V=ClassifyByDecisionBoundaries(Data,DecisionBoundaries)
  #
  # DESCRIPTION
  # Classify data according to decision boundaries
  #
  # INPUT
  # Data                [1:n] numeric vector of data
  # DecisionBoundaries  Vector of Bayesian decision boundaries
  # PlotIt              (Optional) boolean, indicating if details should be plotted. Default is FALSE

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.
  #                     Default is NULL.

  #
  # OUTPUT
  # Cls                 [1:n] Class labels for data
  #
  # NOTE: Code is revised version of code of the AdaptGauss package
  #
  # Author: Luca Brinkmann

  if(!is.vector(Data)){
    warning('Data converted to vector')
    Data=as.vector(Data)
  }

  if(is.null(DecisionBoundaries)) {
    if(is.null(DistParams)) {
      message("Either DecisionBoundaries or DistParams is needed")
      return(NULL)
    }
    DecisionBoundaries = BayesDecisionBoundaries4Mixture(DistParams)
  }
  nrBoundaries= length(DecisionBoundaries)

  ClassLabels=seq(from=1,by=1,to=(nrBoundaries+1))

  Cls=rep(1,length(Data))

  nonan=which(is.finite(Data))

  if(length(nonan)!=length(Data)){
    warning('Datavector contains NaN. These values cannot be classified.')
    names(Cls)=1:length(Data)
    ClsTmp=Cls[nonan]
    DataTmp=Data[nonan]
    # With no boundaries, keep class 1 for finite data instead of iterating over 1:0.
    for(b in seq_len(nrBoundaries)){
      ind=DataTmp>DecisionBoundaries[b]
      ClsTmp[ind] = rep(ClassLabels[b+1],sum(ind))
    }
    Cls[as.numeric(names(ClsTmp))]=ClsTmp
    Cls[setdiff(1:length(Cls),as.numeric(names(ClsTmp)))]=NaN
  }else{
    #  With no boundaries, keep class 1 for finite data instead of iterating over 1:0.
    for(b in seq_len(nrBoundaries)){
      ind=Data>DecisionBoundaries[b]
      Cls[ind] = rep(ClassLabels[b]+1,sum(ind))
    }
  }


  if(isTRUE(PlotIt)) {
    palette = colorRampPalette(c("blue", "green", "yellow", "red"))
    numColors = length(unique(Cls))
    colors = palette(numColors)
    PlotMixture(Data, DistParams, SingleComponents = T)
    for(i in 1:(nrBoundaries+1)) {
      if(i<=nrBoundaries)
        abline(v = DecisionBoundaries[i])

      classInd = which(Cls == i)
      if(length(classInd != 0))
        points(Data[classInd], rep(0, length(classInd)), col=colors[i], cex=0.7)
    }

  }

  return(Cls)
}
