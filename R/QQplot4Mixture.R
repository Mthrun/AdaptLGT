QQplot4Mixture=function(Data, DistParams,
                   Method = 1,
                   Line = TRUE, PlotSymbol = 20, col = "red",
                   xug = NULL, xog = NULL, LineWidth = 2, PointWidth = 0.8,
                   PositiveData = FALSE, Type = 8, NoQuantiles = 10000,
                   ylabel = 'Data', main = 'QQ-plot Data vs FMM',
                   lwd = 3, pch = 20, xlabel='Finite Mixture Model',
                   ...){
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)
  Weights = GetWeights(DistParams)


  # V=QQplot4Mixture(Data, DistParams);
  #
  # DESCRIPTION
  # Plot QQ plot for mixture model
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # Method         (Optional) 1 default. 2 for robust calculation. 3 uses the fitted CDF.
  # Line           (Optional) default: TRUE=Regression Line is drawn
  # col            (Optional) color of regression line (only for Method = 2). Default "red"
  # xug            (Optional) lower limit of the interval [xug, xog], in which a line will be interpolated
  # xog            (Optional) upper limit of the interval [xug, xog], in which a line will be interpolated
  # PlotSymbol     (Optional) plot symbol. Default is 20.
  # LineWidth      (Optional) width of regression line, if Line==TRUE
  # PointWidth     (Optional) width of points. Default 0.8
  # PositiveData   (Optional) boolean: If true only positive values of FMM sampling are used. Default FALSE
  # Type           (Optional) integer: number of method used for computing the quantiles, see quantile function
  # NoQuantiles    (Optional)  Integer: Number of quantiles to compute (only for Method = 2)
  # ylabel         (Optional) see plot function. Default "Data"
  # main           (Optional) see plot function. Default "QQ-plot Data vs FMM"
  # lwd            (Optional) integer: graphic parameter - line width option (only for Method = 2)
  # pch            (Optional) integer: graphic parameter for points (only for Method = 2)
  # xlabel         (Optional) see plot function
  # ...            (Optional) further arguments for plot function
  #
  # OUTPUT
  # See return of DataVisualizations::QQplot
  #
  # NOTE: Code is revised version of code of the AdaptGauss package
  #
  # Author: Luca Brinkmann 04/2024



  # Normalize the canonical weight fields, not an independent local vector.
  if (abs(sum(Weights) - 1) > 1e-12) {
    message("Normalizing Weights to one for QQPlot")
    DistParams = SetWeights(DistParams, Weights, Normalize = TRUE)
  }

  # Only the two sample-based plots need simulated mixture values.
  if (Method %in% c(1, 2)) {
    FMM = RandomMixture(DistParams)
    if (PositiveData) FMM = FMM[FMM >= 0]
  }

  if(Method == 1){
    quants = qqplot(FMM, Data, pch=PlotSymbol, col="blue", cex=PointWidth, xlab=xlabel, ylab=ylabel, main=main,...)
    if(Line){
      fit = lm(quants$y~quants$x)
      summary(fit)
      abline(fit, col="red", lwd=LineWidth)
    }
    return(invisible(quants))
  }else if (Method == 2) {
    Res = DataVisualizations::QQplot(X = FMM, Y = Data, Type = Type,
                               NoQuantiles = NoQuantiles,
                               xlab = xlabel, ylab = ylabel, col = col,
                               main = main, lwd = lwd, pch = pch, ...)
    return(Res)
  } else {


    # Method 3 uses all finite observations up to the original sampling limit.
    Data = Data[is.finite(Data)]
    if(length(Data) > 100000) Data = sample(Data, 100000)
    probs = CDF4Mixture(Data, DistParams)$CDFmixture

    # Find interval boundary:
    lower = min(Data)
    upper = max(Data)
    range = upper - lower

    lower = lower - (range / 100)
    upper = upper + (range / 100)

    CDF_inv = function(p, DistParams, br=c(lower,upper)) {
      G = function(x) CDF4Mixture(x, DistParams)$CDFmixture - p # This corresponds to the value q(p) = x, when CDF - p = 0
      return(uniroot(G,br)$root)
    }
    theoretical_quants = c()
    j = 1
    #probs = seq(0.01,0.99, length.out = 99)
    for(p in probs) {
      theoretical_quants[j] = CDF_inv(p, DistParams)
      j = j + 1
    }

    sample_quants = quantile(Data, probs)

    plot(theoretical_quants, sample_quants,
         main = main,
         xlab = xlabel,
         ylab = ylabel,
         pch = PlotSymbol,
         col = "blue",
         cex = PointWidth)

    if(Line) {
      fit = lm(sample_quants~theoretical_quants)
      abline(fit, col = col, lty = 2, lwd = LineWidth)
    }
  }
}
