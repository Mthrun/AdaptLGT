riskMinCVforBinNr = function(Data){
  # V=riskMinCVforBinNr(Data);
  #
  # DESCRIPTION
  # Calculates risk minimization cross validation binning
  #
  # INPUT
  # Data          [1:n] numeric vector of data
  #
  # OUTPUT
  # risk          Vector of risk values for the crossvalidation
  # nbins         Vector of the number of bins, the cross validation was done for
  # h             Vector of the bin widths, the cross validation was done for
  # mbest         Number of bins with minimal risk
  # hbest         Bin width with minimal risk
  #
  # Author: Luca Brinkmann 04/2024


  n = length(Data)
  a = min(Data)
  b = max(Data)
  k = 100
  maxBins = 350 # allow maximum 350 bins
  nbins = seq(1,maxBins,length=k)
  nbins = round(nbins)
  h = (b-a)/nbins
  risk = rep(0,k)
  for(i in 1:k){
    br = seq(a,b,length=nbins[i]+1)
    N = hist(Data,breaks=br,plot=F)$counts
    risk[i] = sum(N^2)/(n^2*h[i])  - (2/(h[i]*n*(n-1)))*sum(N*(N-1))
  }
  hbest = h[risk==min(risk)]
  hbest = hbest[1]
  mbest = (b-a)/hbest
  list(risk=risk,nbins=nbins,h=h,mbest=mbest,hbest=hbest)
}
