#   ____________________________________________________________________________
#   LIKELIHOOD INFERENCES FOR INTERVAL CENSORED DATA    ####
#   The following 7 distributions are considered here:
#   Exponential, Gamma, Normal, Lognormal, 2 parameter Weibull of minima,
#   Gumbel of minima, and Inverse GAussian.
#------------------------------- --
#  INPUT: Exact data vector X of n observations and
#   matrix XMAT of (nX2) corresponding to the censoring interval for 
#  each observation is required.
#  OUTPUT: The MLES for exact data and for interval censored data 
#          are calculated with their corresponding AICs and WAVD statistics
#         (as proposed by Díaz Francés)

#----------------- --
## Cleaning workplace area:                                                 ####
rm(list=ls(all=TRUE))
#----------------- --
#Libraries to be used ####
library(statmod)
library(actuar)
library(readr)
# #install.packages(readxl)
# library(readxl)
# _________________________ ####    
# #Example of how to read a csv file contained in the same working folder: ####
# -------------------------- --   
# # Maximum length of hole per loaf of bread "Pan Cruapan Bimbo" in millimeters:   
#maximum size of a hole in a slice of a loaf (each with 13 slices)
#  out of n=113 loaves 


# _________________________ #### 

##  ............................................................................
##  Required functions in main program:                                     ####
# 
# Normal loglikelihood for interval censored data in matrix DATMAT (nx2)
# (to be maximized wiht OPTIM)

lvnorCEN=function(vec2,DATMAT){
  epsi=0.000001
  mu=vec2[1]
  sigma=vec2[2]
  if (sigma >0){
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pnorm(DATMAT[,2],mu,sigma)-pnorm(DATMAT[,1],mu,sigma)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 
#---------------------- --
# Lognormal loglikelihood for interval censored data in matrix DATMAT (nx2)
lvLognorCEN=function(vec2,DATMAT){
  epsi=0.000001
  muLN=vec2[1]
  sigmaLN=vec2[2]
  if (sigmaLN >0){
    # Prob. of each obs. of falling in its corresponding interval:
    difi = plnorm(DATMAT[,2],meanlog=muLN,sdlog=sigmaLN) - 
      plnorm(DATMAT[,1],meanlog=muLN,sdlog=sigmaLN)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 
#----------------------- --
# Gamma loglikelihood for interval censored data in matrix DATMAT (nx2)
lvGamCEN=function(vec2,DATMAT){
  epsi=0.000001
  alfa=vec2[1]
  mugam=vec2[2]
  betagam=mugam/alfa
  if ((alfa>0) & (mugam>0)) {
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pgamma(DATMAT[,2],shape=alfa,scale=betagam) - 
      pgamma(DATMAT[,1],shape=alfa,scale=betagam)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 

#----------------------- --
# Inverse GAussian loglikelihood for interval censored data 
lvIGCEN=function(vec2,DATMAT){
  epsi=0.000001
  MU=vec2[1]
  LAMBDA=vec2[2]
  if ((MU>0) & (LAMBDA>0)) {
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pinvgauss(DATMAT[,2],mean=MU,shape=LAMBDA) - 
      pinvgauss(DATMAT[,1],mean=MU,shape=LAMBDA)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 



#---------------------- --
# Exponential loglikelihood for interval censored data in matrix DATMAT (nx2)
# This distribution is parametrized in terms of its mean theta
lvExpCEN=function(vec1,DATMAT){
  epsi=0.000001
  theta=vec1
  if (theta>0) {
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pexp(DATMAT[,2],rate=1/theta) - pexp(DATMAT[,1],rate=1/theta)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 
#---------------------- --
lvWeiCEN=function(vec2,DATMAT){
  epsi=0.000001
  betaWei=vec2[1] #shape parameter
  sigWei=vec2[2]  #scale parameter
  if ((betaWei>0) & (sigWei>0)) {
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pweibull(DATMAT[,2],shape=betaWei,scale=sigWei) - 
      pweibull(DATMAT[,1],shape=betaWei,scale=sigWei)
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 
#---------------------- --
# Gumbel distribution of minima parametrized with (a,b)
pGumin=function(XX,vec2){
  Agum=vec2[1] #location parameter
  Bgum=vec2[2] #scale parameter
  Fx=1-exp(-exp((XX-Agum)/Bgum))
  return(Fx)
} 
# Gumbel density of minima parametrized with (a,b)
dGumin=function(XX,vec2){
  Agum=vec2[1] #location parameter
  Bgum=vec2[2] #scale parameter
  aux=(XX-Agum)/Bgum
  fx=(1/Bgum)*exp(aux-exp(aux))
  return(fx)
} 


#  ----------------------- --
# Gumbel for minima interval censored loglikelihood is computed here:
lvGumCEN=function(vec2,DATMAT){
  epsi=0.0000001
  aGum=vec2[1] #shape parameter
  bGum=vec2[2]  #scale parameter
  if (bGum>0) {
    # Prob. of each obs. of falling in its corresponding interval:
    difi = pGumin(DATMAT[,2],c(aGum,bGum)) - 
      pGumin(DATMAT[,1],c(aGum,bGum))
    # very small values are replaced before taking logarithm:
    difnew = (difi<epsi)*epsi + (difi>=epsi)*difi
    lv = sum(log(difnew))
  }else{
    lv=-99999999999999999 # discouraging impossible values for parameters
  }
  return(lv)
} 

#  ----------------------- -- 
#  This function is used to find the mle of Weibull shape parameter beta,
#   as the root of the first derivative of the log profile like. lp(beta)
#   Its arguments are beta, logdata XX, their sum TT, and sample size NN.
# Weibetmle=function(BETA,XX,TT,NN){
#   if (BETA>0){
#     k1=K1bet(BETA,XX)
#     k2=K2bet(BETA,XX)
#     sali=(NN/BETA)+TT-(NN*k2/k1)
#   }else {
#     sali=5555}
#   return(sali)}

#Esta es la SUPER REVISADA:
Weibetamle = function(BETA, X, T, N) {
  if (BETA > 0) {
    k1 = sum(exp(BETA * X))
    k2 = sum(X * exp(BETA * X))
    sali = (N / BETA) + T - (N * k2 / k1)
  } else {
    sali = 5555
  }
  return(sali)
}



#------------------------------- --
# This function is used to find the root of the first derivative of lp(alpha)=0:
Lgampsi=function(ALPHA,T1,T3,N){
  if (ALPHA>0)
  { sali=log(ALPHA*N/T1)-digamma(ALPHA) +(T3/N)
  } else  {
    sali=55555
  }
  return(sali)
}

#----------------------------- --

# Weibull distribution of parameters (a,beta) is evaluated at point YY:

pWeibullmin = function(Y, vec2) {
  X = log(Y)
  agum = vec2[1] # Gumbel location of logdata
  betawei = vec2[2] # Weibull shape parameter
  if (betawei > 0) {
    Fwei = 1 - exp(-exp((X - agum) * betawei))
  } else {
    Fwei = 999
  }
  return(Fwei)
}

# ---------------------- --
## Total Variation Distance between 2 distributions: ####    
#TVD:
TVD=function(Gx,Fx){
  Difi=Gx-Fx
  TVDFG=max(abs(Difi))
  return(TVDFG)
}
##____________________ ####
## Functions for exact inferences ####
## Computing MLEs with Usual Likelihoods for 7 distributions: ####     
# The usual likelihood is the product of marginal densities
#Usual mles are computed based on exact data 
#        (assumed to be measured exactly)
ExactMles=function(Xvec){
  X=Xvec
  n=length(Xvec)
  t1=sum(X)  
  t2=sum(X**2) 
  Z=log(X)
  t3=sum(Z) 
  zbar=t3/n
  t4=sum(1/X)  
  t2LN=sum(Z^2)
  #------------------------ --
  #Mean Mu exact mle of Exponential, Normal, Inverse Gaussian, and Gamma:
  mumle=t1/n
  ExpMu=round(mumle,digits=3)
  NorMu=round(mumle,digits=3)
  #Inverse Gaussian (IG) mean:
  IGMu=round(mumle,digits=3)
  GamMu=round(mumle,digits=3)
  #---------------- --
  # Method of moments estimator of Gamma shape parameter:
  alphamom = (t1**2)/((n*t2)-(t1**2))
  #mles of Gamma shape and scale (alpha,betagam) parameters:
  alphamle=uniroot(Lgampsi,c(alphamom/10,alphamom*10),t1,t3,n,
                   lower=alphamom/10,upper=alphamom*10,tol=0.000001)$root
  betagamle=mumle/alphamle
  # Gamma exact Mles of scale Beta and shape Alpha parameters:
  GamBeta=round(betagamle,digits=3)
  GamAlpha=round(alphamle,digits=3)
  #------------------ --
  #Normal scale  exact mle: 
  NorSigma=round(sqrt((t2/n)-((t1/n)^2)),digits=3)
  #------------------ --
  #Lognormal mles:
  LNMu=zbar
  LNSigma=round(sqrt((t2LN/n)-(zbar^2)),digits=3)
  #Inverse  Gaussian mle of shape parameter:
  IGLam=round(1/((t4/n)-(n/t1)),digits=3)
  #--------------------- --
  # Weibull Exact mles for X data: (Z=ln(X)) are logdata
  #  The Gumbel method of moments estimate of Weibull shape beta is:
  betaWeimom=pi*sqrt(n)/sqrt(6*sum((Z-zbar)**2))
  # The mle of beta Weibull is calculated here:
  #vecweini=c(betaWeimom/10,betaWeimom*10)
  vecweini=c(betaWeimom/10,60)
  #Weibull mle of shape parameter beta:
  WeiBeta=uniroot(Weibetamle,vecweini,Z,t3,n,
                  lower=vecweini[1],upper=vecweini[2],tol=0.000001)$root
  #  Calculating the mle of "a", Gumbel location parameter for Xvec:
  k1 = sum(exp(WeiBeta * Z))  
  amle=log(k1/n)/WeiBeta
  WeiBeta=round(WeiBeta,digits=3)
  #Weibull mle of scale parameter sigma (also Q632)
  WeiSigma=round(exp(amle),digits=3)
  #------------------------------ --
  # Gumbel mles  for observed data X 
  # This implies that Y=exp(X) are Weibull:
  # so the actual data X play the role of logdata.
  # Computing first Gumbel method of moments for beta with data X:
  betaGmom=pi*sqrt(n)/sqrt(6*sum((X-mumle)**2))
  # The mle of Gumbel beta is calculated here:
  betaGum=uniroot(Weibetamle,c(betaGmom/10,betaGmom*10),X,t1,n,
                  lower=betaGmom/10,upper=betaGmom*10,tol=0.000001)$root
  #  Calculating the mle of a location Gumbel:
  K1G=sum(exp(betaGum*X))
  GumA=log(K1G/n)/betaGum
  GumB=1/betaGum
  GumA=round(GumA,digits=3)
  GumB=round(GumB,digits=3)
  #------------------------------- --
  Emles=c(ExpMu,NorMu,NorSigma,GamMu,GamBeta,GamAlpha,LNMu,LNSigma,
          IGMu,IGLam,WeiBeta,WeiSigma,GumA,GumB)
  names(Emles)=c("ExpMu","NorMu","NorSigma","GamMu",
                 "GamBeta","GamAlpha","LNMu",
                 "LNSigma","IGMu","IGLam","WeiBeta",
                 "WeiSigma","GumA","GumB")
  
  return(Emles)
}  
#-------------------------- --
## Computing Akaike's Info Criterion for 7 distributions: ####  
AICsExact=function(Xvec){
  X=Xvec
  n=length(X)
  #------- useful statistics:
  t1=sum(X)  
  t2=sum(X**2) 
  Z=log(X)
  t3=sum(Z) 
  #Computing exact mles:
  A=ExactMles(Xvec)
  ExpMu=A[1]
  NorMu=A[2]
  NorSigma=A[3]
  GamMu=A[4]
  GamBeta=A[5]
  GamAlpha=A[6]
  LNMu=A[7]
  LNSigma=A[8]
  IGMu=A[9]
  IGLam=A[10]
  WeiBeta=A[11]
  WeiSigma=A[12]
  GumA=A[13]
  GumB=A[14]
  #-------------------- --
  # Conmputing AICs with exact loglikelihoods and mles:
  ##   AIC Exponential  
  AICExp = (2*n*log(ExpMu)) + 2*n+2
  names(AICExp)="AICExp"
  ##   AIC Normal    
  NorSig2=NorSigma^2
  AICNor=n*log(2*pi*NorSig2) + n + 4
  names(AICNor)="AICNor"
  ##   AIC Gamma                                                          
  LnfgamY = -n*lgamma(GamAlpha) - (n*GamAlpha*log(GamBeta)) +
    (GamAlpha-1)*t3 - (t1/GamBeta);
  AICGam=-2*LnfgamY + 4
  names(AICGam)="AICGam"
  ##   AIC Lognormal:
  LNSig2=LNSigma^2
  AICLN = 2*(t3) + n*log(2*pi*LNSig2) + n + 4 
  names(AICLN)="AICLN"
  ##   AIC Inverse Gaussian:   
  AICIG= -2*sum(log(dinvgauss(X,mean=IGMu,shape=IGLam)))+4
  names(AICIG)="AICIG"
  ##   AIC Weibull                          
  K1=sum(exp(WeiBeta*Z))
  Weiamle=log(WeiSigma)
  AICWei= 2*t3*(1-WeiBeta) -2*n*log(WeiBeta) +
    2*n*Weiamle*WeiBeta + 2*exp(-Weiamle*WeiBeta)*K1 +4
  names(AICWei)="AICWei"
  ## AIC Gumbel of minima:
  aux=(X-GumA)/GumB
  AICGum= 2*n*log(GumB) + (2*n*GumA/GumB) - 2*t1/GumB +
    2*sum(exp(aux)) + 4
  names(AICGum)="AICGum"
  #------------------------- --
  AICvec=cbind(sort(c(AICExp,AICNor,AICGam,AICLN,AICIG,AICWei,AICGum)))
  sali=AICvec
  return(sali)
}

#  -------------------------- --
## Computing WAVD statistics for exact data & 7 distributions: ####    

#The WAVD statsitics are computed with the Exact mles 

WAVD_Exact=function(Xvec) {
  xsort=sort(Xvec)
  n=length(X)
  #Computing exact mles:
  A=ExactMles(Xvec)
  ExpMu=A[1]
  NorMu=A[2]
  NorSigma=A[3]
  GamMu=A[4]
  GamBeta=A[5]
  GamAlpha=A[6]
  LNMu=A[7]
  LNSigma=A[8]
  IGMu=A[9]
  IGLam=A[10]
  WeiBeta=A[11]
  WeiSigma=A[12]
  GumA=A[13]
  GumB=A[14]
  #------------------------ --
  enes=(1:n)
  Ebetas=enes/(n+1)
  #Variances of Beta distributions of uniform order statistics:
  varian=(enes*(n+1-enes))/(((n+1)^2)*(n+2))
  #Transformed data with 7 estimated distributions:
  unorX=pnorm(xsort,mean=NorMu,sd=NorSigma)
  uLNX=pnorm(log(xsort),mean=LNMu,sd=LNSigma)
  uexpX=pexp(xsort,rate=1/ExpMu)
  ugamX=pgamma(xsort,shape=GamAlpha,scale=GamBeta )
  uWeiX=pweibull(xsort,shape=WeiBeta,scale=WeiSigma)
  uIGX=pinvgauss(xsort,mean=IGMu,shape=IGLam)
  uGumX=pGumin(xsort,c(GumA,GumB))
  #-------------------------------- --
  ## Computing WAVD statistic: 
  WAVDNor=sum(abs(unorX-Ebetas)/sqrt(varian))/n
  WAVDLN=sum(abs(uLNX-Ebetas)/sqrt(varian))/n
  WAVDExp=sum(abs(uexpX-Ebetas)/sqrt(varian))/n
  WAVDGam=sum(abs(ugamX-Ebetas)/sqrt(varian))/n
  WAVDWei=sum(abs(uWeiX-Ebetas)/sqrt(varian))/n
  WAVDIG=sum(abs(uIGX-Ebetas)/sqrt(varian))/n
  WAVDGum=sum(abs(uGumX-Ebetas)/sqrt(varian))/n
  # ---------------------- ---
  names(WAVDNor)="WAVDNor"
  names(WAVDLN)="WAVDLN"
  names(WAVDExp)="WAVDExp"
  names(WAVDGam)="WAVDGam"
  names(WAVDWei)="WAVDWei"
  names(WAVDIG)="WAVDIG"
  names(WAVDGum)="WAVDGum"
  WAVDvec=c(WAVDExp,WAVDNor,WAVDGam,WAVDLN,
            WAVDIG,WAVDWei,WAVDGum)
  WAVDvec=round(WAVDvec,digits=4)
  Wvector=WAVDvec 
  #---------------------- --
  WW=cbind(sort(WAVDvec))
  
  #----------------------------- --
  #Alternative way to sort Wavd results in a matrix:
  Wmat=matrix(0,nrow=7,ncol=2)
  Wmat[,1]=c("WAVDExp","WAVDNor","WAVDGam","WAVDLN","WAVDIG","WAVDWei",
             "WAVDGum")
  Aux=WAVDvec
  Wmat[,2]=Aux
  Wmatsort=Wmat[order(Wmat[,2],decreasing=FALSE),]
  #--------------------- --
  sali=list("WAVDvec"=Wvector,"WAVDMatSort"=Wmatsort,"WAVDSort"=WW)
  return(sali)
}


# Esto parece servir para ordenar guardando nombres del vector
##AAvec=cbind(sort(AICenvec))

#--------------------------------------- --
## Probability Plots for exact data w 7 estimated distribs & exact mles ####
#Xvec is the data vector, MLES is a list with 14 mles, WAVDvec is
# a vector with 7 values of WAVD for each distribution & exact data
ExactPPlots=function(Xvec,MLES,WAVDvec){
  xsort=sort(Xvec)
  n=length(xsort)
  ExpMu=MLES[[1]]
  NorMu=MLES[[2]]
  NorSigma=MLES[[3]]
  GamBeta=MLES[[5]]
  GamAlpha=MLES[[6]]
  LNMu=MLES[[7]]
  LNSigma=MLES[[8]]
  IGMu=MLES[[9]]
  IGLam=MLES[[10]]
  WeiBeta=MLES[[11]]
  WeiSigma=MLES[[12]]
  GumA=MLES[[13]]
  GumB=MLES[[14]]
  #----------------------- --
  ## Joint 95% confidence band for N prediction intervals of 
  # uniform quantiles:
  enes=(1:n)
  tau=1-(.05/n)
  tau1=(1-tau)/2
  tau2=(1+tau)/2
  aenes=n+1-enes
  Ban1=qbeta(tau1,enes,aenes);
  Ban2=qbeta(tau2,enes,aenes);
  # Expected value of Beta distribs of uniform(0,1) order statistics:
  Ebetas=enes/(n+1)
  #Variances of Beta distributions of uniform order statistics:
  varian=(enes*(n+1-enes))/(((n+1)^2)*(n+2))
  #Transformed data with 7 estimated distributions:
  uNor=pnorm(xsort,mean=NorMu,sd=NorSigma)
  uLN=pnorm(log(xsort),mean=LNMu,sd=LNSigma)
  uExp=pexp(xsort,rate=1/ExpMu)
  uGam=pgamma(xsort,shape=GamAlpha,scale=GamBeta )
  uWei=pweibull(xsort,shape=WeiBeta,scale=WeiSigma)
  uIG=pinvgauss(xsort,mean=IGMu,shape=IGLam)
  uGum=pGumin(xsort,c(GumA,GumB))
  #--------------------------- --
  X11()
  plot(Ebetas,uGam,pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform(0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Gráfica de Probabilidad Gamma, WAVD= ",WAVDvec[3]),pty="m")
  lines(Ebetas,uGam,lty=1,col=1)
  lines(c(0,1),c(0,1),lty=1,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  #--------------------------- --
  X11()
  plot(Ebetas,uWei,pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform(0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Gráfica de Probabilidad Weibull, WAVD= ",WAVDvec[6]),pty="m")
  lines(Ebetas,uWei,lty=1,col=1)
  lines(c(0,1),c(0,1),lty=1,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  #--------------------------- --
  X11()
  plot(Ebetas,uNor,pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform(0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Gráfica de Probabilidad Normal, WAVD= ",WAVDvec[2]),pty="m")
  lines(Ebetas,uNor,lty=1,col=1)
  lines(c(0,1),c(0,1),lty=1,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  #--------------------------- --
  X11()
  plot(Ebetas,uIG,pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform(0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Gráfica de Probabilidad Gaussiana Inv., WAVD= ",
                  WAVDvec[5]),pty="m")
  lines(Ebetas,uIG,lty=1,col=1)
  lines(c(0,1),c(0,1),lty=1,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
}

##____________________ ####
## Functions for inferences for  interval censored data  ####
IntCensMlesAIC=function(Xvec,XMAT){
  X=Xvec
  n=length(X)
  Xmatlog=log(XMAT)
  #Computing exact mles:
  A=ExactMles(X)
  ExpMu=A[1]
  NorMu=A[2]
  NorSigma=A[3]
  GamMu=A[4]
  GamBeta=A[5]
  GamAlpha=A[6]
  LNMu=A[7]
  LNSigma=A[8]
  IGMu=A[9]
  IGLam=A[10]
  WeiBeta=A[11]
  WeiSigma=A[12]
  GumA=A[13]
  GumB=A[14]
  #--------------------------- --
  #Exponential: mles with censoring:
  SALIS=optimize(lvExpCEN,c(ExpMu/10,ExpMu*10),XMAT,
                 lower=ExpMu/10,upper=ExpMu*10,tol=0.000001,
                 maximum=TRUE)
  ExpMuC=SALIS$maximum
  LVmExpC=lvExpCEN(ExpMuC,XMAT)
  #----------------- --
  #Normal: mles with censoring:
  vecini=c(NorMu,NorSigma) #initial values for mu and sigma
  maxversali=optim(vecini,lvnorCEN,gr="Null",XMAT,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  #if fnscale<0 optim maximizes lvnorCEN
  emvs=maxversali$par
  NorMuC=emvs[1]
  NorSigmaC=emvs[2]
  #Loglikelihood at the mle:
  LVmNorC=maxversali$value
  #----------------- --
  #Gamma: mles with censoring:
  vecini=c(GamAlpha,GamMu) #initial values of Gamma shape and mean 
  maxversali=optim(vecini,lvGamCEN,gr="Null",XMAT,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  emvs=maxversali$par
  GamAlphaC=emvs[1]
  GamMuC=emvs[2]
  GamBetaC=GamMuC/GamAlphaC
  #loglikelihood at the mle:
  LVmGamC=maxversali$value
  #-------------------- --
  # Lognormal mles with censoring:
  vecini=c(LNMu,LNSigma) #initial values
  maxversali=optim(vecini,lvnorCEN,gr="Null", Xmatlog,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  emvs=maxversali$par
  LNMuC=emvs[1]
  LNSigmaC=emvs[2]
  #loglikelihood at the mle:
  LVmLNC=maxversali$value
  #------------------------------------- --
  #Inverse Gaussian mles with censoring:
  vecini=c(IGMu,IGLam) 
  maxversali=optim(vecini,lvIGCEN,gr="Null",XMAT,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  emvs=maxversali$par
  IGMuC=emvs[1]
  IGLamC=emvs[2]
  LVmIGC=maxversali$value
  #----------------- --
  #Weibull: mles with censoring:
  #convenient initial values for Weibull parameters
  #(beta shape and sigma scale):
  vecini=c(WeiBeta,WeiSigma)
  maxversali=optim(vecini,lvWeiCEN,gr="Null",XMAT,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  # if fnscale is negative, optim MAXIMIZES
  #mles:
  emvs=maxversali$par
  WeiBetaC=emvs[1]
  WeiSigmaC=emvs[2]
  #loglikelihood at the mle:
  LVmWeiC=maxversali$value
  #----------------- --
  ## Gumbel Minima Cens. 
  # for data XMAT:
  vecini=c(GumA,GumB) #initial values Gumbel loc and scale parameters 
  maxversali=optim(vecini,lvGumCEN,gr="Null",XMAT,method="Nelder-Mead",
                   control=list(fnscale=-2) )
  # if fnscale is negative, optim MAXIMIZES
  #mles:
  emvs=maxversali$par
  GumAC=emvs[1]
  GumBC=emvs[2]
  #loglikelihood at the mle:
  LVmGumC=maxversali$value
  #-------------------------------------- --
  #   AIC WITH CENSORING 
  #Computing AIC with interval Censored likelihoods and cens. data matrix.
  ##  Exponential: 
  AICExpC=-2*(LVmExpC)+2
  ## Normal: 
  AICNorC=-2*(LVmNorC)+4
  ##  Gamma: 
  AICGamC=-2*(LVmGamC)+4
  ##  Lognormal: 
  AICLNC=-2*(LVmLNC)+4
  ## Inv. Gaussian: 
  AICIGC=-2*(LVmIGC)+4
  ## Weibull: 
  AICWeiC=-2*(LVmWeiC)+4
  ## Gumbel: 
  AICGumC=-2*(LVmGumC)+4
  
  AICenvec=c(AICExpC,AICNorC,AICGamC,AICLNC,AICIGC,AICWeiC,AICGumC) 
  names(AICenvec)=c("AICExpC","AICNorC","AICGamC","AICLNC","AICIGC",
                    "AICWeiC","AICGumC")
  
  AAvec=cbind(sort(AICenvec))
  
  #-------------------------- --
  CenMLES=c(ExpMuC,NorMuC,NorSigmaC,GamMuC,GamBetaC,GamAlphaC,
            LNMuC,LNSigmaC,IGMuC,IGLamC,WeiBetaC,WeiSigmaC,
            GumAC,GumBC)
  names(CenMLES)=c("ExpMuC","NorMuC","NorSigmaC",
                   "GamMuC","GamBetaC","GamAlphaC",
                   "LNMuC","LNSigmaC","IGMuC",
                   "IGLamC","WeiBetaC",
                   "WeiSigmaC","GumAC","GumBC")
  
  sali=list("CenMLES"=CenMLES,"AICenvec"=AAvec)
  
  return(sali)
}

#-------------------------------- --
### Probability plots and WAVD statistics for interval censored data ####
CensPPlots=function(XMAT,CMLES){
  n=length(XMAT[,1])
  XMATLN=log(XMAT) #all entries of XMAT must be strictly positive
  ExpMuC=CMLES[1]
  NorMuC=CMLES[2]
  NorSigmaC=CMLES[3]
  GamBetaC=CMLES[5]
  GamAlphaC=CMLES[6]
  LNMuC=CMLES[7]
  LNSigmaC=CMLES[8]
  IGMuC=CMLES[9]
  IGLamC=CMLES[10]
  WeiBetaC=CMLES[11]
  WeiSigmaC=CMLES[12]
  GumAC=CMLES[13]
  GumBC=CMLES[14]
  #----------------------- --
  ## Joint 95% confidence band for N prediction intervals of 
  # uniform quantiles:
  enes=(1:n)
  tau=1-(.05/n)
  tau1=(1-tau)/2
  tau2=(1+tau)/2
  aenes=n+1-enes
  Ban1=qbeta(tau1,enes,aenes);
  Ban2=qbeta(tau2,enes,aenes);
  # Expected value of Beta distribs of uniform(0,1) order statistics:
  Ebetas=enes/(n+1)
  #Variances of Beta distributions of uniform order statistics:
  varian=(enes*aenes)/(((n+1)^2)*(n+2))
  #----------------------------- --
  #Normal Censored PPlot
  #Transforming the censoring intervals matrix with the estimated distribution:
  unormat=pnorm(XMAT,mean=NorMuC,sd=NorSigmaC)
  anchos=unormat[,2]-unormat[,1]
  # Three simulated uniform samples within these intervals:
  uis=unormat[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=unormat[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=unormat[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDNorC=(WAVD1+WAVD2+WAVD3)/3
  WAVDNorC=round(WAVDNorC,digits=4)
  # Normal Prob Plot for 3 simulated ordered exact samples u1,u2,u3:
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Normal Prob. Plot, WAVD= ",WAVDNorC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  #Exponential Censored PPlot
  uExp=pexp(XMAT,rate=1/ExpMuC)
  anchos=uExp[,2]-uExp[,1]
  # Three simulated uniform samples within these intervals:
  uis=uExp[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uExp[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uExp[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDExpC=(WAVD1+WAVD2+WAVD3)/3
  WAVDExpC=round(WAVDExpC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Exponential Prob. Plot, WAVD= ",WAVDExpC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  #Gamma Censored PPLot:
  uGam=pgamma(XMAT,shape=GamAlphaC,scale=GamBetaC )
  anchos=uGam[,2]-uGam[,1]
  # Three simulated uniform samples within these intervals:
  uis=uGam[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uGam[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uGam[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDGamC=(WAVD1+WAVD2+WAVD3)/3
  WAVDGamC=round(WAVDGamC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Gamma Prob. Plot, WAVD= ",WAVDGamC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  # Lognormal Censored PPLot:
  uLN=pnorm(XMATLN,mean=LNMuC,sd=LNSigmaC)
  #uLN=plnorm(log(XMAT),meanlog=LNMuC,sdlog=LNSigmaC)
  anchos=uLN[,2]-uLN[,1]
  # Three simulated uniform samples within these intervals:
  uis=uLN[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uLN[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uLN[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDLNC=(WAVD1+WAVD2+WAVD3)/3
  WAVDLNC=round(WAVDLNC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Lognormal Prob. Plot, WAVD= ",WAVDLNC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  # Inverse Gaussian Censored PPLot:
  uIG=pinvgauss(XMAT,mean=IGMuC,shape=IGLamC)
  anchos=uIG[,2]-uIG[,1]
  # Three simulated uniform samples within these intervals:
  uis=uIG[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uIG[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uIG[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDIGC=(WAVD1+WAVD2+WAVD3)/3
  WAVDIGC=round(WAVDIGC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Inverse Gaussian Prob. Plot, WAVD= ",WAVDIGC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  # Weibull Censored PPLot:
  uWei=pweibull(XMAT,shape=WeiBetaC,scale=WeiSigmaC)
  anchos=uWei[,2]-uWei[,1]
  # Three simulated uniform samples within these intervals:
  uis=uWei[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uWei[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uWei[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDWeiC=(WAVD1+WAVD2+WAVD3)/3
  WAVDWeiC=round(WAVDWeiC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Weibull Prob. Plot, WAVD= ",WAVDWeiC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  # Gumbel of minima Censored PPLot:
  uGum=pGumin(XMAT,c(GumAC,GumBC))
  anchos=uGum[,2]-uIG[,1]
  # Three simulated uniform samples within these intervals:
  uis=uGum[,1]+anchos*runif(n)
  u1=sort(uis)
  uis=uGum[,1]+anchos*runif(n)
  u2=sort(uis)
  uis=uGum[,1]+anchos*runif(n)
  u3=sort(uis)
  #WAVD stats are calculated for the 3 samples:
  WAVD1=sum(abs(u1-Ebetas)/sqrt(varian))/n
  WAVD2=sum(abs(u2-Ebetas)/sqrt(varian))/n
  WAVD3=sum(abs(u3-Ebetas)/sqrt(varian))/n
  WAVDGumC=(WAVD1+WAVD2+WAVD3)/3
  WAVDGumC=round(WAVDGumC,digits=4)
  X11()
  plot(Ebetas,u1,type="l",pch=19,cex=.5,ylab="Transformed Data F(x)",
       xlab="Uniform (0,1) Quantiles", xlim=c(0,1),ylim=c(0,1),
       main=paste("Cens. Gumbel of Min. Prob. Plot, WAVD= ",WAVDGumC),
       pty="m")
  lines(c(0,1),c(0,1),lty=2,col=2)
  lines(Ebetas,Ban1,lty=2,col=2)
  lines(Ebetas,Ban2,lty=2,col=2)
  lines(Ebetas,u2,lty=1,col=3)
  lines(Ebetas,u3,lty=1,col=4)
  #----------------------------- --
  names(WAVDNorC)="WAVDNorC"
  names(WAVDLNC)="WAVDLNC"
  names(WAVDExpC)="WAVDExpC"
  names(WAVDGamC)="WAVDGamC"
  names(WAVDWeiC)="WAVDWeiC"
  names(WAVDIGC)="WAVDIGC"
  names(WAVDGumC)="WAVDGumC"
  WAVDCvec=c(WAVDExpC,WAVDNorC,WAVDGamC,WAVDLNC,
             WAVDIGC,WAVDWeiC,WAVDGumC)
  
  WW=cbind(sort(WAVDCvec))
  return("WAVDCvec"=WW)
}


##______________________________________________________________ ####
#   SOME DATA SETS:                                                         ####
#   Either simulate or input Gamma Data as Y here:


# A) Tiempos sin respirar en segundos 1er tiempo ####
X=c(69.96, 63.92, 50.63, 36.94, 34.01, 40.1, 36.89, 29.08, 33.8, 50.28,
    74.17, 67.58, 26.37, 41.07, 64.18, 22.05, 30.84, 49.84, 43.23, 67.9,
    74.98, 68.79, 39.25, 53.34, 75.79, 69.03, 49.58, 28.25, 45.38, 65.1,
    59.51)

n=length(X)
xsort=sort(X)
epsi=0.005
XMAT=cbind((X-epsi),(X+epsi))
Xlogmat=log(XMAT)    
t1=sum(X)

##  ............................................................................
# B) Tiempos sin respirar en segundos 2do tiempo ####

X=c(91.9, 28.96, 52.24, 47.31, 27.42, 51.5, 35.79, 36.59, 32.11,
    51.04, 92.43, 66.16, 48.1, 54.4, 82.52, 29.64, 32.91, 74.63,
    48.88, 87.63, 90.87, 58.12, 45.82, 83, 78.31, 70.64, 74.81,
    51.88, 61.41, 69.23, 53.21)

n=length(X)
xsort=sort(X)
epsi=0.005
XMAT=cbind((X-epsi),(X+epsi))
Xlogmat=log(XMAT)    
t1=sum(X) 
#_______________________________________________________ ####
#                 MAIN PROGRAM                         ####
# Likelihood Inferences Start Here ####
#_____________________________ ####
#INFERENCES FOR EXACT DATA: ####

sink(file="ResultsOutput.txt")

ExaMLES=ExactMles(X)
ExaAICS=AICsExact(X)
AAA=WAVD_Exact(X)
WAVDsorted=AAA$WAVDSort
WAVDvec=AAA$WAVDvec



## Reporting Exact MLES for data vector X: ####
"The Mles based on exact data X for 7 distributions were:"
cbind(ExaMLES)
## Reporting Exact AICs and WAVD statistics for 7 distributions: ####  
"The AICs for the estimated 7 likelihoods with exact data were:"
ExaAICS
"The WAVD statistics for 7 estimated distribs w exact data were:"
WAVDsorted

##Presenting Prob. Plots with EXACT DATA ####
ExactPPlots(X,ExaMLES,WAVDvec)


#_______________________________________ ####  
#INFERENCES FOR INTERVAL CENSORED DATA: ####

##Computing Cens MLES and AICs :

BBB=IntCensMlesAIC(X,XMAT)
CenMLES=BBB$CenMLES
AICens=BBB$AICenvec
#----------------- --
## Reporting Censored MLES for interval censored data: ####
"The Mles based on interval censored data XMAT for 7 distribs. were:"
cbind(CenMLES)


## Reporting Akaike Info Criteria for interval censored data: ####  
"The AICs for 7 distributions with interval censored data were:"
AICens

## Proposed censored probab. plots and WAVDCens. statistics #### 
WAVDCen=CensPPlots(XMAT,CenMLES)
"The WAVD statistics for 7 estimated distribs w interv cens data were:"
WAVDCen

#___________________________ ####
# Comparing Exact and Censored MLES: ####
"For comparison, Censored data mles vs mles with exact data:"
cbind(CenMLES,ExaMLES)
"Comparing the order of best selected models with exact and censored AICs:"
"WARNING: DO NOT COMPARE THE MAGNITUDES of EXACT vs CENSORED AICs"
ExaAICS
AICens

#____________________________ ####
## Provide name of data set here as a string: ####
#dataname="Hirose failure data"
dataname="Service Times at Gas Pump 2, 2019"
# dataname="Airconditioning failure times Proschan Plane 7912"
dataname="Iris Setosa Petal Width"
#____________________________ ####
##Generating output results ####
sink(file="ResultsOutput.txt")
cat("For data set:")
print(dataname)
print(xsort)
cat('The sample size n was:')
print(n)
"The Mles based on exact data X for 7 distributions were:"
cbind(ExaMLES)
## Reporting Exact AICs and WAVD statistics for 7 distributions:
"The AICs for the estimated 7 likelihoods with exact data were:"
ExaAICS
"The WAVD statistics for 7 estimated distribs w exact data were:"
WAVDsorted
##Presenting Prob. Plots with EXACT DATA
ExactPPlots(X,ExaMLES,WAVDvec)

print("______________________________")
# Comparing Exact and Censored MLES:
"For comparison, Censored data mles vs mles with exact data:"
round(cbind(CenMLES,ExaMLES),digits=4)
"Check the order of the best selected models with censored AICs and exact:"
"WARNING: DO NOT COMPARE THE MAGNITUDES but the assigned order"
AICens
ExaAICS
## Proposed censored probab. plots and WAVDCens. statistics
WAVDCen=CensPPlots(XMAT,CenMLES)
"The WAVD statistics for 7 estimated distribs w interv cens data were:"
WAVDCen
"Don't forget to check the exact and censored PPlots"

"Esperanza"

sink()




# INCISO G ####

# A) Tiempos sin respirar en segundos 1er tiempo ####
X=c(69.96, 63.92, 50.63, 36.94, 34.01, 40.1, 36.89, 29.08, 33.8, 50.28,
    74.17, 67.58, 26.37, 41.07, 64.18, 22.05, 30.84, 49.84, 43.23, 67.9,
    74.98, 68.79, 39.25, 53.34, 75.79, 69.03, 49.58, 28.25, 45.38, 65.1,
    59.51)

n=length(X)
xsort=sort(X)

##  ............................................................................
# B) Tiempos sin respirar en segundos 2do tiempo ####

X=c(69.96, 63.92, 50.63, 36.94, 34.01, 40.1, 36.89, 29.08, 33.8, 50.28,
    74.17, 67.58, 26.37, 41.07, 64.18, 22.05, 30.84, 49.84, 43.23, 67.9,
    74.98, 68.79, 39.25, 53.34, 75.79, 69.03, 49.58, 28.25, 45.38, 65.1,
    59.51)

n=length(X)
xsort= sort(X)

# Tus valores EMV
beta_hat <- 3.521  # ejemplo, ajusta con tu valor real
sigma_hat <- 56.184   # ejemplo, ajusta con tu valor real

X=c(69.96, 63.92, 50.63, 36.94, 34.01, 40.1, 36.89, 29.08, 33.8, 50.28,
    74.17, 67.58, 26.37, 41.07, 64.18, 22.05, 30.84, 49.84, 43.23, 67.9,
    74.98, 68.79, 39.25, 53.34, 75.79, 69.03, 49.58, 28.25, 45.38, 65.1,
    59.51)

# Log-verosimilitud de Weibull
logLik_weibull <- function(beta, sigma, data) {
  if (beta <= 0 || sigma <= 0) return(-Inf)
  sum(dweibull(data, shape = beta, scale = sigma, log = TRUE))
}

# Crear grillas centradas en los EMVs
beta_seq <- seq(beta_hat * 0.5, beta_hat * 1.6, length.out = 200)
sigma_seq <- seq(sigma_hat * 0.7, sigma_hat * 1.3, length.out = 200)

# Calcular la matriz de verosimilitud relativa
rel_likelihood <- outer(beta_seq, sigma_seq, Vectorize(function(b, s) {
  ll <- logLik_weibull(b, s, X)
  exp(ll - logLik_weibull(beta_hat, sigma_hat, X))
}))

# Opcional: ver el rango
print(range(rel_likelihood))
# Abrir ventana gráfica externa
X11()

# (Tu código de gráfica aquí)
contour(beta_seq, sigma_seq, rel_likelihood,
        levels = c(0.01, 0.05, 0.1),
        xlab = expression(beta), ylab = expression(sigma),
        main = "Contornos de Verosimilitud Relativa",
        lwd = 2, col = "blue", labcex = 1.2)
points(beta_hat, sigma_hat, pch = 8, col = "red", cex = 1.5)

#___________________________________________ ####  
# Comparing Best densities: Exact and Censored : ####

#-------------------------------------------- --
## Bomba 2. Diff models with cens vs exact: NormalC,WeibullC, LNEXact####
xs=seq(0.1,650,length.out=150)

#Best models for Censored data: Weibull (AICen 436.638) NOrmal(AIcen 436.647)
WeiBetaC=CenMLES[11]
WeiSigmaC=CenMLES[12]
NorMuC=CenMLES[2]
NorSigmaC=CenMLES[3]
#Calculating TVD distance between these 2 distributions:
FWeiC=pWeibullmin(xs,c(log(WeiSigmaC),WeiBetaC)) 
FNorC=pnorm(xs,mean=NorMuC,sd=NorSigmaC)
distWeiC_NorC=TVD(FWeiC,FNorC)
"The Total variation distance between WeibullC and NormalC was:"
distWeiC_NorC


#Best models for exact data: LN(Aic=439.4), Gamma(AIC 440.35)
LNMu=ExaMLES[7]
LNSigma=ExaMLES[8]
GamAlpha=ExaMLES[6]
GamBeta=ExaMLES[5]  
#Calculating TVD distance between these 2 distributions:
FLN=plnorm(xs,meanlog=LNMu,sdlog=LNSigma) 
FGam=pgamma(xs,shape=GamAlpha,scale=GamBeta)
distLN_Gam=TVD(FLN,FGam)
"The Total variation distance between Exact Lognormal and Exact Gamma was:"
distLN_Gam


distLN_WeiC=TVD(FLN,FWeiC)
"The  TV Distance between best Exact LN and best Cens Weibull was:"
distLN_WeiC


yWeiC=dweibull(xs,shape=WeiBetaC,scale=WeiSigmaC) #censored Weibull
yNorC=dnorm(xs,mean=NorMuC,sd=NorSigmaC) #censored normal

yLNexa=dlnorm(xs,meanlog=LNMu,sdlog=LNSigma) #exact lognormal
yGamexa=dgamma(xs,shape=GamAlpha,scale=GamBeta) #exact Gamma
maxi=max(c(yNorC,yLNexa,yWeiC,yGamexa))

X11()
plot(xs,yWeiC,type="l", col=1,lwd=2,ylim=c(0,maxi),
     main="GasPump2: f(x), LNexa red, WeiC black",
     ylab="Best Fitting densities f(x)",xlab="x")
lines(xs,yLNexa,lty=2,col=2,lwd=2)
#lines(xs,ynorC,lty=1,col=4,lwd=2)
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)


X11()
plot(xs,yWeiC,type="l", col=1,lwd=2,ylim=c(0,maxi),
     main="GasPump2: Best Fitting Cens f(x),WeiC black, NorC red",
     ylab="Best Fitting densities f(x)",xlab="x")
lines(xs,yNorC,lty=2,col=2,lwd=2)
#lines(xs,ynorC,lty=1,col=4,lwd=2)
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)


X11()
plot(xs,yLNexa,type="l", col=1,lwd=2,ylim=c(0,maxi),
     main="GasP2: Best Fit.Exact f(x),LN black, Gamma red",
     ylab="Best Fitting densities f(x)",xlab="x")
lines(xs,yGamexa,lty=2,col=2,lwd=2)
#lines(xs,ynorC,lty=1,col=4,lwd=2)
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)
#------------------------------------ --
### Cuantiles grandes Bomba 2 
#se checa qué cuantil es la obs máxima de 620segs:
P=0.99
WeiCQ99=qweibull(P,shape=WeiBetaC,scale=WeiSigmaC)
LNQ99=qlnorm(P,meanlog=LNMu,sdlog=LNSigma)

"The estimated Q99 Weibull Cens  & Lognormal Exact were"
c(WeiCQ99,LNQ99)
"The maximum observation 620segs corresponds to quantile:"
WeiCFxmax=pweibull(620,shape=WeiBetaC,scale=WeiSigmaC)
LNFxmax=plnorm(620,meanlog=LNMu,sdlog=LNSigma)  
c(WeiCFxmax,LNFxmax)



#------------------------ --
## Hirose data: (no difference between cens and exact) ####
xs=seq(.1,6,length.out=250)
GumA=ExaMLES[13]
GumB=ExaMLES[14]
GumAC=CenMLES[13]
GumBC=CenMLES[14]
GumCend=dGumin(xs,c(GumAC,GumBC))
Gumexad=dGumin(xs,c(GumA,GumB))
maxi=max(c(GumCend,Gumexad))
X11()
plot(xs,GumCend,ylab="f(x)",yaxs="i",lwd=2,
     xlab="x",type="l",ylim=c(0,maxi),
     main="Densities GumbelCen (black), Gumbel Exact (red)")
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)
lines(xs,Gumexad,lty=2,col=2,lwd=2)
# The two densities are indistinguishable.

#-------------------------------------------- --
## Proschan Airplane 7912 Comparing Best densities Exact vs Censored : ####
#The Lognormal Censored seems to be the best model:
xs=seq(1,280,length.out=150)


yexpC=dexp(xs,rate=1/CenMLES[1]) #censored exponential
yWeiC=dweibull(xs,shape=CenMLES[11],scale=CenMLES[12]) #censored Weibull
yLNC=dlnorm(xs,meanlog=CenMLES[7],sdlog=CenMLES[8]) #censored Lognormal ***
yLNexa=dlnorm(xs,meanlog=ExaMLES[7],sdlog=ExaMLES[8]) #exact lognormal
maxi=max(c(yexpC,yLNexa,yWeiC,yLNC))

X11()
plot(xs,yLNC,type="l", col=1,lwd=2,ylim=c(0,maxi),yaxs="i",xaxs="i",
     main="Plane 7912 f(x): LNC black, WeiC red, LNexa blue")
#lines(xs,yWeiC,lty=2,col=2,lwd=2)
lines(xs,yLNexa,lty=2,col=4,lwd=2)
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)


#--------------------------- --
##Hurricane data in the Pacific Ocean. ####
#Distance between exact and censored IG
xs=seq(10,200,length.out=150)
FIGC=pinvgauss(xs,mean=CenMLES[9],shape=CenMLES[10])
FIG=pinvgauss(xs,mean=ExaMLES[9],shape=ExaMLES[10])
TVD(FIGC,FIG)
# TVD=0.01337
yIGC=dinvgauss(xs,mean=CenMLES[9],shape=CenMLES[10])
yIG=dinvgauss(xs,mean=ExaMLES[9],shape=ExaMLES[10])
X11()
plot(xs,yIGC,type="l", col=1,lwd=2,ylim=c(0,maxi),yaxs="i",xaxs="i",
     main="Pacific Hurricane Data f(x): IGC black, IGexa red")
#lines(xs,yWeiC,lty=2,col=2,lwd=2)
lines(xs,yIG,lty=2,col=2,lwd=2)
points(xsort,rep(0,n),type="p",col="6",pch=19,cex=1)
