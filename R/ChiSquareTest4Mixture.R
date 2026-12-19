ChiSquareTest4Mixture <- function(Data,DistParams,PlotIt = 0,UpperLimit=max(Data,na.rm=TRUE),VarName='Data',MonteCarlo=TRUE,BinningMethod,NoRepetitions){
  # Validate the canonical model and establish the component-column order.
  DistParams = SortDistParams(DistParams)
  DisTypes = names(DistParams)

  # V=ChiSquareTest4Mixture(Data, DistParams);
  #
  # DESCRIPTION
  # Run chisqaure goodness of fit analysis and test
  #
  # INPUT
  # Data          [1:n] numeric vector of data

  # DistParams Named component list; numeric vectors start with Weight.
  #            Location/Spread and family-specific fields are accessed by name.

  # PlotIt         (Optional) boolean, indicating if details of the test should be plotted. Default is 0 (FALSE)
  # UpperLimit     (Optional) selects bins with centers < UpperLimit; omitted: use all bins.
  # VarName        (Optional) variable name used in plot, if PlotIt=TRUE. Default is 'Data'
  # MonteCarlo     (Optional) boolean, indicating if the theoretical Chi-Square distribution should be used (FALSE),
  #                or if the distribution of the test statistic should be estimated through a Monte-Carlo simulation (TRUE).
  #                Default is TRUE
  # BinningMethod  (Optional) the type of binning method used to bin the data for the test, options are:
  #                1 - Equal sized binning
  #                2 - Equal expected counts binning
  # NoRepetitions  (Optional) Number of iterations used for Monte-Carlo simulation, if MonteCarlo=TRUE
  #
  # OUTPUT
  # Pvalue         P-value of the test
  # BinCenters     Vector of the bin centers
  # ObsNrInBin     Vector of the observed data samples per bin
  # ExpectedNrInBin Vector of the expected data per bin
  # Chi2Value       Chi-square value of the test
  #
  # NOTE: Code is revised version of code of the AdaptGauss package
  #
  # Author: Luca Brinkmann 04/2024


  session = getDefaultReactiveDomain()

  if(!is.null(session)) {
    update_busy_bar(session, value = 10)
    show_modal_spinner()
    #  Auch bei einer ungueltigen Klassenauswahl den Spinner entfernen.
    on.exit(remove_modal_spinner(), add = TRUE)
  }


  nrDistr = length(DisTypes)
  # Fuer die theoretische Referenz freie Modellparameter zaehlen:
  # n/ln: 2, t/tn/sn: 3 je Komponente, dazu nrDistr-1 freie Gewichte.
  # Geschaetzte Werte 0 oder 1 bedeuten nicht, dass ein Parameter fest ist.
  nrParams = sum(lengths(lapply(DisTypes, .distParameterNames, Encoding = TRUE))) + nrDistr - 1

  par.defaults <- par(no.readonly=TRUE)

  if(missing(BinningMethod)) {
    BinningMethod=-1
  }

  # Zaehler und Erwartungswerte muessen dieselbe Stichprobengroesse nutzen.
  Data = Data[is.finite(Data)]
  if(length(Data) == 0) warning("Data must contain finite observations")
  NumberOfData=length(Data)
  DataSmall=80
  # If the theroetic chi square distribution is used, we need at least 2+nrParams bins for the test to work
  if(!MonteCarlo) optNrOfBins = max(min(50, DataVisualizations::OptimalNoBins(Data)), 2+nrParams)
  else optNrOfBins = min(50, DataVisualizations::OptimalNoBins(Data))

  temp = hist(Data,breaks=optNrOfBins, plot=FALSE)
  # hist() darf weniger Klassen als angefordert liefern; fuer die
  # theoretische Referenz die tatsaechliche Mindestanzahl sicherstellen.
  if(!MonteCarlo && length(temp$counts)<2+nrParams) {
    temp = hist(Data,breaks=seq(min(temp$breaks),max(temp$breaks),
                               length.out=optNrOfBins+1),plot=FALSE)
  }
  # Nur innere Grenzen uebergeben; beide vollstaendigen Tails gehoeren
  # zur ersten/letzten Klasse, auch bei der Auswahl des Binning-Verfahrens.
  expectedBinProbs = BinProb4Mixture(DistParams,
                                    temp$breaks[-c(1,length(temp$breaks))], LimitsAreFinite=FALSE)
  if((sum(expectedBinProbs*NumberOfData<5)&&MonteCarlo==FALSE)||BinningMethod==2) {
    #  Modellquantile deterministisch bestimmen statt 50000 Zufallswerte
    # zu ziehen. MonteCarlo=FALSE darf auch beim Binning keinen RNG verwenden.
    quantileInterval = range(temp$breaks)
    mixtureQuantile = function(p) {
      stats::uniroot(function(x) CDF4Mixture(x,DistParams)$CDFmixture-p,
                     interval=quantileInterval, extendInt="upX", check.conv=TRUE,
                     tol=.Machine$double.eps^0.75)$root
    }
    temp$breaks = c(-Inf, vapply(seq_len(optNrOfBins-1)/optNrOfBins,
                                 mixtureQuantile, numeric(1)), Inf)
    # Endliche Klassenrepraesentanten auch fuer die beiden offenen Tails.
    temp$mids = vapply((seq_len(optNrOfBins)-0.5)/optNrOfBins,
                        mixtureQuantile, numeric(1))
  }


  #####################################################
  Breaks = temp$breaks
  OptimalNrOfBins = length(Breaks)-1
  BinCenters = temp$mids
  # Grenzen nicht aus Klassenmitten rekonstruieren. Beobachtungen,
  # Erwartungen und Simulation verwenden exakt dieselben Klassen.
  BinLimits = Breaks
  BinLimits[c(1,length(BinLimits))] = c(-Inf,Inf)
  ObsNrInBin = tabulate(cut(Data,breaks=BinLimits,labels=FALSE,
                           include.lowest=TRUE,right=TRUE), nbins=OptimalNrOfBins)
  CDFmixture = c(0, CDF4Mixture(BinLimits[-c(1,length(BinLimits))],
                                DistParams)$CDFmixture, 1)

  AnzData =length(Data)
  ExpectedNrInBinCDF = CDFmixture*AnzData
  ExpectedNrInBin = diff(ExpectedNrInBinCDF)

  # jetzt den Vergleich Anstellen
  AnzDiff = ObsNrInBin-ExpectedNrInBin
  Chi2Diffs = AnzDiff*0 # init

  if(NumberOfData<DataSmall){
    warning(paste('Chi2testMixtures(): Datasize',NumberOfData,'is too small. Pvalue could be misleading'))
  }
  # Alle positiven Erwartungen gehoeren zur Pearson-Summe; kleine
  # Erwartungen nicht stillschweigend entfernen. 0/0 traegt 0 bei,
  # eine Beobachtung bei Erwartung 0 dagegen einen unendlichen Beitrag.
  Ind = which(ExpectedNrInBin>0, arr.ind=TRUE)
  Chi2Diffs[Ind] =((ObsNrInBin[Ind]-ExpectedNrInBin[Ind])^2)/ExpectedNrInBin[Ind]
  Chi2Diffs[ExpectedNrInBin==0 & ObsNrInBin>0] = Inf

  # UpperLimit VOR der Referenzsimulation festlegen und dieselbe
  # Klassenauswahl fuer Beobachtung und jede Referenzstatistik verwenden.
  # Ohne explizites UpperLimit bleiben auch Klassenmitten jenseits max(Data)
  # erhalten. Die Auswahl konditioniert/renormiert die Verteilung nicht.
  if (missing(UpperLimit)) {
    ClipInd = seq_along(BinCenters)
  } else {
    ClipInd = which(BinCenters < UpperLimit, arr.ind = TRUE)
  }
  if(length(ClipInd)==0) warning("UpperLimit excludes all bins")
  Chi2Value = sum(Chi2Diffs[ClipInd])


  # Nur der Schalter waehlt die Referenzmethode, nicht NoRepetitions.
  MonteCarloSampling=MonteCarlo
  AnzBins = length(BinCenters);
  if(MonteCarloSampling){
    if(missing(NoRepetitions)){
      NoRepetitions = 1000;
      if(AnzBins<100)  NoRepetitions = 2000
      if(AnzBins<10)   NoRepetitions = 5000
    }else{
      # Wiederholungszahl und Nenner des Monte-Carlo-p-Werts muessen
      # uebereinstimmen; auch genau eine Wiederholung ist Monte Carlo.
      if(length(NoRepetitions)!=1 || !is.numeric(NoRepetitions) ||
         !is.finite(NoRepetitions) || NoRepetitions<1 ||
         NoRepetitions!=floor(NoRepetitions) || NoRepetitions>.Machine$integer.max)
        warning("NoRepetitions must be a positive integer when MonteCarlo = TRUE")
    }

    simIter = function(i, RandNrInBini, ExpectedNrInBin) {
      RandNrInBin=as.vector(RandNrInBini[,i])
      AnzDiffRand =  RandNrInBin-ExpectedNrInBin
      RandChi2Diffs = AnzDiffRand*0; # init
      RandChi2Diffs[Ind] = ((RandNrInBin[Ind]-ExpectedNrInBin[Ind])^2)/ExpectedNrInBin[Ind]
      RandChi2Diffs[ExpectedNrInBin==0 & RandNrInBin>0] = Inf
      return(sum(RandChi2Diffs[ClipInd]))
    }

    #Multinomiale Zaehler verwenden dieselben Wahrscheinlichkeiten
    # wie die Erwartungen, einschliesslich beider Tails. Kein nachtraegliches
    # Tail-Falten und keine stichprobenabhaengigen Histogrammgrenzen mehr.
    # Modellparameter und Klassen bleiben in den Wiederholungen fest.
    RandNrInBini = stats::rmultinom(NoRepetitions,AnzData,ExpectedNrInBin/AnzData)
    # vapply liefert auch bei genau einer Wiederholung eine Referenzstatistik.
    AllDiff = vapply(seq_len(NoRepetitions),simIter,numeric(1),RandNrInBini,ExpectedNrInBin)
    dummy <- ecdf(AllDiff)
    AllDiffCDF <- c(0,get("y", envir = environment(dummy)))
    AllDiffKernels <- c(knots(dummy)[1],knots(dummy))
    Ch2cdfValue = dummy(Chi2Value)
    # Oberen Tail direkt zaehlen, inklusive numerischer Gleichstaende.
    # (1+b)/(B+1) ersetzt die interpolierte/gerundete empirische CDF.
    Pvalue = (1+sum(AllDiff>=Chi2Value*(1-64*.Machine$double.eps)))/(NoRepetitions+1)
  }
  else{
    # Eine abgeschnittene Pearson-Summe hat nicht die uebliche
    # Chi-Quadrat-Referenz. Dafuer ist die gemeinsame Simulation erforderlich.
    if(any(ExpectedNrInBin[-ClipInd]>0))
      warning("MonteCarlo = FALSE requires all positive-probability bins; use MonteCarlo = TRUE when UpperLimit excludes bins")
    Chi2df = length(Ind)-1-nrParams
    if(Chi2df<=0) warning("Not enough bins for positive chi-square degrees of freedom")
    if(any(ExpectedNrInBin[Ind]<5))
      warning("Some expected bin counts are below 5; the chi-square approximation may be inaccurate")
    # Theoretische CDF direkt auswerten, nicht rchisq() simulieren.
    Pvalue = stats::pchisq(Chi2Value,Chi2df,lower.tail=FALSE)
    Ch2cdfValue = stats::pchisq(Chi2Value,Chi2df)
    if(PlotIt == 1){
      PlotChi2Value = 0
      if (is.finite(Chi2Value)) PlotChi2Value = Chi2Value
      AllDiffKernels = seq(0, max(stats::qchisq(0.999, Chi2df), PlotChi2Value), length.out = 2000)
      AllDiffCDF = stats::pchisq(AllDiffKernels,Chi2df)
    }
  }

  BinCenters = BinCenters[ClipInd]
  ExpectedNrInBin = ExpectedNrInBin[ClipInd]
  ObsNrInBin = ObsNrInBin[ClipInd]
  Chi2Diffs = Chi2Diffs[ClipInd]


  if(!is.null(session)) {
    if(PlotIt == 1) {
      update_busy_bar(session, value = 50)
    } else {
      update_busy_bar(session, value = 100)
    }
  }

  if(PlotIt == 1){
    def.par <-
      par(no.readonly = TRUE)
    on.exit(par(def.par), add = TRUE)
    par(mfrow = c(2,2))
    par(mar = c(5, 5, 4, 2) + 0.1)
    xlim=c(min(Data,na.rm = TRUE),max(Data,na.rm = TRUE))
    ylim=c(min(min(ObsNrInBin,na.rm = TRUE),min(ExpectedNrInBin,na.rm = TRUE)),max(max(ObsNrInBin,na.rm = TRUE),max(ExpectedNrInBin,na.rm = TRUE)))
    plot(BinCenters,ObsNrInBin,type='h',xlim=xlim,ylim=ylim,xlab="",ylab="",axes=FALSE)
    axis(1,xlim=xlim,col="black",las=1)
    axis(2,ylim=ylim,col="black",las=1)
    par(new = TRUE)

    #  Unendliche Tail-Grenzen nicht als Linien zeichnen.
    for (i in which(is.finite(BinLimits))){
      points(c(BinLimits[i],BinLimits[i]),ylim,type='l',lwd=1,col='magenta');
      par(new = TRUE);
    }
    par(new=TRUE)
    plot(BinCenters,ExpectedNrInBin,col='red',xlab="",ylab="",xlim=xlim,ylim=ylim,axes=FALSE)
    title(ylab=paste0('No. ',VarName,' in bin'))
    title(xlab=paste0(VarName,' and bins'))
    title('bar = observed, red = expected(FMM)')

    #  Unendliche Beitraege im Ergebnis beibehalten, im Plot am oberen
    # Rand markieren; sonst kann die neue Behandlung von Erwartung 0 scheitern.
    maxChi2Diffs = max(c(1,Chi2Diffs[is.finite(Chi2Diffs)]))
    plot(BinCenters,pmin(Chi2Diffs,maxChi2Diffs),col='red',xlab="",ylab="",type='b',xlim=xlim,ylim=c(0,maxChi2Diffs))
    if(any(!is.finite(Chi2Diffs)))
      graphics::mtext("Infinite contributions shown at panel maximum",side=3,cex=0.7)
    grid()

    for (i in which(is.finite(BinLimits))){
      points(c(BinLimits[i],BinLimits[i]),c(0,maxChi2Diffs),type='l',lwd=1,col='magenta')
      par(new = TRUE);
    }
    title(xlab=paste0(VarName,', differences in bins'))
    title('Squared bin differences : ')
    title(ylab = expression((E - O)^2 / E))
    Ylimits=c(0,1)
    plot(AllDiffKernels,AllDiffCDF,ylim=Ylimits,xlab="",ylab="")
    abline(v=Chi2Value,col='green')
    grid()
    abline(h=Ch2cdfValue,col='green');
    title(ylab=expression(paste('CDF(', chi^2, ')')))
    chi2squareTmp = as.character(Chi2Value)
    title(xlab=  bquote(paste('bl =', chi^2, '; gn=', sum(((E - O)^2 / E)), ' = ',  .(Chi2Value))))

    if (Pvalue==0){
      title(expression(bold(paste('CDF(', chi^2, '), Pvalue < 10^{-4}'))))
    }else{
      title(bquote(bold(paste('CDF(', chi^2, '), Pvalue = ', .(Pvalue)))))
    }

    Xlimits = c(min(Data,na.rm=TRUE),max(Data,na.rm=TRUE))

    paretoRadius<-DataVisualizations::ParetoRadius(Data)
    pdeVal        <- DataVisualizations::ParetoDensityEstimation(Data,paretoRadius,NULL)
    paretoDensity <- pdeVal$paretoDensity
    Ylimits = c(min(paretoDensity,na.rm=TRUE),max(paretoDensity,na.rm=TRUE))
    plot(pdeVal$kernels,paretoDensity,typ='l',col="blue",xlim = Xlimits, ylim = Ylimits, xlab = VarName, ylab = '',axes=FALSE,xaxs='i',yaxs='i')
    title(ylab='PDE')

    par(new=TRUE)
    PlotMixture(Data,DistParams,xlim=Xlimits,ylim=Ylimits,
                 axes=T,xlab="",ylab="",SingleComponents=T,xaxs='i',yaxs='i',MixtureColor='black', SingleColor = 'green')

    maxDens = max(paretoDensity,na.rm = TRUE)
    for (i in which(is.finite(BinLimits))){
      points(c(BinLimits[i],BinLimits[i]),c(0,maxDens),type='l',lwd=1,col='magenta');
      par(new = TRUE);
    }
    title(paste0('black = pdf(FMM),green = pdf(',VarName,')'))
    axis(1,xlim=c(0,ceiling(max(Data,na.rm=TRUE))),col="black",las=1) #x-Achse

    axis(2,ylim=c(0,2),col="black",las=1) #y-Achse

    if(!is.null(session)) {
        update_busy_bar(session, value = 100)
    }
  }

  par(par.defaults)
  # Small Pvalue: bad
  # High Pvalue: good
  return(list(Pvalue=Pvalue,BinCenters=BinCenters,ObsNrInBin=ObsNrInBin,ExpectedNrInBin=ExpectedNrInBin,Chi2Value=Chi2Value))
}
