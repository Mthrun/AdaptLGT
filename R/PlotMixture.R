PlotMixture <- function(Data,
                         DistParams,
                         Plotter = "native",
                         SingleColor = 'blue',
                         MixtureColor = 'red',
                         DataColor = 'black',
                         SingleComponents = FALSE, axes = TRUE,
                         xlab = "", ylab = "PDE",
                         xlim = NULL, ylim = NULL,
                         Title = "FMM",
                         showHist = FALSE,
                         ParetoRad = NULL,
                         ...){
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)
  DisTypes = names(DistParams)

  # V=PlotMixture(Data, DistParams);
  #
  # DESCRIPTION
  # Plot mixture model
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # Plotter        (Optional) plotting package, either "native" (default) or "plotly"
  # SingleColor    (Optional) color for line plot of all the single gaussians, default magenta
  # MixtureColor   (Optional) color of line lot for the mixture default red
  # DataColor      (Optional) color of line plot for the data, default black
  # SingleComponents (Optional) if TRUE, single gaussians are shown, default FALSE
  # axes           (Optional) default:TRUE with axis, see argument, see plot function
  # xlab           (Optional) see plot function
  # ylab           (Optional) see plot function
  # xlim           (Optional) see plot function
  # ylim           (Optional) see plot function
  # Title          (Optional) title of the plot. Default is "FMM"
  # showHist       (Optional) boolean, indicating if a histogram should be overlayed over the plot. Default FALSE
  # ParetoRad      (Optional) Precalculated Pareto Radius for Pareto density estimation
  # ...            other plot arguments
  #
  # OUTPUT
  # MyPlot         Plot object, for plotter "plotly", else NULL
  # xlim           x-axis limits of plot
  # ylim           y-axis limits of plot
  #
  # NOTE: Code is revised version of code of the AdaptGauss package
  #
  # Author: Luca Brinkmann 04/2024

  if(missing(Data)) warning('Data is missing.')

  if(!(Plotter %in% c("native", "plotly"))){
    warning("PlotMixture: Incorrect plotter selected. Doing nothing.")
  }

  if(!inherits(Data,'numeric')){
    warning('Data is not a numerical vector. calling as.vector')
    Data=as.vector(Data)
  }

  if(length(Data)==length(DisTypes)){
    warning('Data length equals the component count; check the supplied observations ')
  }

  if(!is.null(ParetoRad)){
    pareto_radius = ParetoRad
  }else{
    pareto_radius<-DataVisualizations::ParetoRadius(Data)
  }
  pdeVal        <- DataVisualizations::ParetoDensityEstimation(Data,pareto_radius)

  X = sort(na.last=T,unique(Data))
  nrDistr = length(DisTypes)
  MyPlot = NULL


  pdfV=PDF4Mixture(X, DistParams)
  componentPdfs=pdfV$PDF
  mixture=pdfV$PDFmixture

  mixtureInd=which(mixture>0.00001)
  if(is.null(xlim)){
    xl = max(X[mixtureInd],na.rm=T)
    xa = min(X[mixtureInd], 0,na.rm=T)
    xlim = c(xa,xl)
  }

  if(is.null(ylim)){
    yl <- max(mixture,pdeVal$paretoDensity,na.rm=T)
    ya <- min(mixture, 0,na.rm=T)
    ylim <- c(ya,yl+0.1*yl)
  }

  if(Plotter=="plotly"){
    MyPlot = plotly::plot_ly(type = "scatter", mode = "markers")
    if(SingleColor != 0){
      MyPlot = plotly::add_lines(p = MyPlot,
                                 x = X,
                                 y = pdfV$PDFmixture,
                                 line = list(color = MixtureColor), name = "FMM")
      for(i in 1:nrDistr){
        MyPlot = plotly::add_lines(p = MyPlot,
                                   x = X,
                                   y = pdfV$PDF[,i],
                                   line = list(color = SingleColor), name = paste0("FMM Comp.", i))
      }
      MyPlot = plotly::add_lines(p = MyPlot,
                                 x = pdeVal$kernels,
                                 y = pdeVal$paretoDensity,
                                 line = list(color = DataColor), name = "Empirical Density Est.")
      MyPlot = plotly::layout(p = MyPlot, title = Title,
                              xaxis = list(title = xlab, range = xlim))
      MyPlot
    }else{
      MyPlot = plotly::add_lines(p = MyPlot,
                                 x = X,
                                 y = pdfV$PDFmixture,
                                 line = list(color = MixtureColor), name = "FMM")
      MyPlot
    }
  }else if(Plotter=="native"){
    if(SingleColor  != 0){
      plot.new()
      par(xaxs='i')
      par(yaxs='i')
      par(usr=c(xlim,ylim))

      if(SingleComponents){
        for(g in c(1:nrDistr)){
          points(X, componentPdfs[,g], col = SingleColor, type = 'l', xlim = xlim, ylim = ylim, ylab="PDE",lty = 4, ...)
        }
      }
      points(X, mixture, col = MixtureColor, type = 'l',xlim = xlim,...)
    } else{
      points(X, mixture, col = MixtureColor, type = 'l', xlim, ylim,axes=FALSE, ...)
    }
    if(axes){
      axis(1,xlim=xlim,col="black",las=1)
      axis(2,ylim=ylim,col="black",las=1)
      title(xlab=xlab,ylab=ylab,...)
    }

    points(pdeVal$kernels,pdeVal$paretoDensity,type='l', xlim = xlim, ylim = ylim,col=DataColor,...)
    if(showHist) {
      #optBinNr = optBinNo(Data)$mbest
      optBinNr = DataVisualizations::OptimalNoBins(Data)
      breaks = seq(min(Data), max(Data), length.out=optBinNr)
      hist(Data, add=TRUE, col=rgb(1,0,0,0.2), freq=FALSE, breaks = breaks)
    }

  }
  return(list("MyPlot" = MyPlot,
              "xlim"   = xlim,
              "ylim"   = ylim))
}
