 ###################################
 ## Artur J. Lemonte - UFRN			
 ## DATA: July 27, 2026					
 ## LAST MODIFICATION: Nov 14, 2026
 ## TIME: 09:12								
 ###################################
 
 rm(list=ls(all=T))
 
 ## required package
 require(betareg)		  
 
 ## R function to estimate the simplex regression parameters 
 ## logit(mu) = x*beta and logit(sigma^2) = s*gamma 
 simplex.reg <- function(formula, data){
  cl <- match.call()
  if (missing(data)) 
      data <- environment(formula)
  mf <- match.call(expand.dots = FALSE)
  m <- match(c("formula", "data", "subset", "na.action"), names(mf), 
      0)
  mf <- mf[c(1, m)]
  mf$drop.unused.levels <- TRUE
  oformula <- as.formula(formula)
  formula <- Formula::as.Formula(formula)
  if (length(formula)[2] < 2) {
      formula <- Formula::as.Formula(formula(formula), ~1)
      simple_formula <- TRUE
  }
  else {
      if (length(formula)[2] > 2) {
          formula <- Formula::Formula(formula(formula, rhs = 1:2))
          warning("formula must not have more than two RHS parts.", 
              call. = FALSE)
      }
      simple_formula <- FALSE
  }
  mf$formula <- formula
  mf[[1]] <- as.name("model.frame")
  mf <- eval(mf, parent.frame())
  mt <- terms(formula, data = data)
  mtX <- terms(formula, data = data, rhs = 1)
  mtS <- delete.response(terms(formula, data = data, rhs = 2))
  Y <- model.response(mf, "numeric")
  X <- model.matrix(mtX, mf)
  S <- model.matrix(mtS, mf)
  if (length(Y) < 1) 
      stop("Empty model", call. = FALSE)
  if (!(min(Y) > 0 & max(Y) < 1)) 
      stop("Invalid dependent variable, all observations must be in (0, 1).", 
               call. = FALSE)
  n <- length(Y)
  ip <- NCOL(X)
  iq <- NCOL(S)
  floglik <- function(vpar){	
   veta <- X%*%vpar[1:ip]
   vtau <- S%*%vpar[(ip+1):(ip+iq)]
   vmu <- exp(veta)/(1+exp(veta))	 ## logit link
   vsigma2 <- exp(vtau)			 ## log link
   vd <- ((Y-vmu)^2) / ( Y*(1-Y)*(vmu^2)*((1-vmu)^2) )
   adFunc <- sum( -(1/2)*log(2*pi) - (1/2)*log(vsigma2) - (3/2)*log(Y*(1-Y)) 
                  - (1/2)*vd/vsigma2 )
   return(adFunc)
  } 
  fscore <- function(vpar){	 
   veta <- X%*%vpar[1:ip]
   vtau <- S%*%vpar[(ip+1):(ip+iq)]
   vmu <- exp(veta)/(1+exp(veta))	 ## logit link
   vsigma2 <- exp(vtau)			 ## log link
   vd <- ( (Y-vmu)^2 ) / ( Y*(1-Y)*(vmu^2)*((1-vmu)^2) )
   vdline <- -2*vd*( 1/(Y - vmu) + (1 - 2*vmu)/(vmu*(1 - vmu)) )
   vg1line <- 1/(vmu*(1-vmu))             
   vg2line <- 1/vsigma2                   
   vu <- - (1/2)*vdline/vg1line       
   vh <- (1/2)*(vd - vsigma2)/vg2line 
   mSigma <- diag( as.vector(1/vsigma2) )
   mSigma2 <- mSigma^2  
   avScore <- rbind(t(X)%*%mSigma%*%vu, t(S)%*%mSigma2%*%vh)
   return(avScore)
  }
  fCov1 <- function(vpar){
   veta <- X%*%vpar[1:ip]
   vtau <- S%*%vpar[(ip+1):(ip+iq)]
   vmu <- exp(veta)/(1+exp(veta))	 ## logit link
   vsigma2 <- exp(vtau)			 ## log link
   vdelta1 <- 6*vsigma2/(vmu*(1-vmu)) + 2/((vmu*(1-vmu))^3)
   vg1line <- 1/(vmu*(1-vmu))             
   vw <- vdelta1/(2*(vg1line^2))
   mW <- diag( as.vector(vw) )
   vg2line <- 1/vsigma2                   
   vv <- 1/(2*(vg2line^2))
   mV <- diag( as.vector(vv) )
   mSigma <- diag( as.vector(1/vsigma2) )
   mSigma2 <- mSigma^2    
   mFisher <- rbind( cbind(t(X)%*%mW%*%mSigma%*%X, matrix(0,ip,iq)), 
                     cbind(matrix(0,iq,ip), t(S)%*%mV%*%mSigma2%*%S) )
   return(solve(mFisher)) 
  }  
  fCov2 <- function(vpar){
   itau1 <- itau2 <- 1
   veta <- X%*%vpar[1:ip]
   vtau <- S%*%vpar[(ip+1):(ip+iq)]
   vmu <- exp(veta)/(1+exp(veta))	 ## logit link
   vsigma2 <- exp(vtau)			 ## log link
   vg1line <- 1/(vmu*(1-vmu))
   vg2line <- 1/vsigma2                   
   mSigma <- diag( as.vector(1/vsigma2) )
   mSigma2 <- mSigma^2  
   mSigma3 <- mSigma^3
   mSigma4 <- mSigma^4
   vdelta1 <- 6*vsigma2/(vmu*(1-vmu)) + 2/((vmu*(1-vmu))^3)
   vw <- vdelta1/(2*(vg1line^2))
   mW <- diag( as.vector(vw) )
   vv <- 1/(2*(vg2line^2))
   mV <- diag( as.vector(vv) )
   mKbb <- t(X)%*%mW%*%mSigma%*%X
   mKgg <- t(S)%*%mV%*%mSigma2%*%S
   mZbeta <- X%*%solve(mKbb)%*%t(X)
   mZbeta.diag <- diag(diag(mZbeta))
   mZgama <- S%*%solve(mKgg)%*%t(S)
   mZgama.diag <- diag(diag(mZgama))
   vv1 <- vmu*(1-vmu)
   vv2 <- vv1*(1 - 2*vmu)
   vv3 <- vv1*(1 - 6*vmu + 6*(vmu^2))
   vvartheta1 <- vvartheta2 <- vvartheta3 <- vsigma2
   vdelta2 <- -12*(1 - 2*vmu)*( 2*vsigma2 + 1/((vmu*(1-vmu))^2) )/((vmu*(1-vmu))^2)
   vdelta3 <- -24*( 15*vsigma2 - 5*vsigma2/(vmu*(1-vmu)) + 10/((vmu*(1-vmu))^2) -
                       3/((vmu*(1-vmu))^3) )/((vmu*(1-vmu))^2)
   vdelta4 <- 12*(vsigma2^2)/(vmu*(1-vmu)) + 4*vsigma2/((vmu*(1-vmu))^3)
   vdelta5 <- 18*(vsigma2^2)/(vmu*(1-vmu)) + 2*vsigma2/((vmu*(1-vmu))^3)
   vdelta6 <- -12*(1 - 2*vmu)*( vsigma2/((vmu*(1-vmu))^2) + 3*(vsigma2^2) )/((vmu*(1-vmu))^2)
   vdelta7 <- 4*( 1/((vmu*(1-vmu))^6) + 9*vsigma2/((vmu*(1-vmu))^5) - 30*vsigma2/((vmu*(1-vmu))^4) +
                       27*(vsigma2^2)/((vmu*(1-vmu))^3) - 81*(vsigma2^2)/((vmu*(1-vmu))^2) )
   vrho1 <- -6*(1 - 2*vmu)*( vsigma2 + 1/((vmu*(1-vmu))^2) )/((vmu*(1-vmu))^2)
   vrho2 <- 6/(vmu*(1-vmu))
   vrho3 <- -12*( 3*vsigma2 - vsigma2/(vmu*(1-vmu)) + 7/((vmu*(1-vmu))^2) - 
                       2/((vmu*(1-vmu))^3) )/((vmu*(1-vmu))^2)
   vrho4 <- -24*( 6*vsigma2 - 2*vsigma2/(vmu*(1-vmu)) + 7/((vmu*(1-vmu))^2) - 
                       2/((vmu*(1-vmu))^3) )/((vmu*(1-vmu))^2)
   vrho5 <- -24*(1 - 2*vmu)/((vmu*(1-vmu))^2)
   vrho6 <- 6 * (2*vmu - 1) / ((vmu*(1 - vmu))^2)
   vm1bb <- -(1/2)*( vrho3*(vv1^4) + 5*vrho1*(vv1^2)*vv2 + 2*vdelta1*(vv1*vv3 + vv2^2) )
   mM1bb <- diag( as.vector(vm1bb) )
   vm2bb <- -(1/2)*( vrho4*(vv1^4) + 3*(vdelta2 + vrho1)*(vv1^2)*vv2 + 3*vdelta1*(vv1*vv3 + vv2^2) )
   mM2bb <- diag( as.vector(vm2bb) )
   vm3bb <- -(1/2)*( vrho1*(vv1^3) + 2*vdelta1*vv1*vv2 )
   mM3bb <- diag( as.vector(vm3bb) )
   vm4bb <- -(1/2)*( vdelta2*(vv1^3) + 3*vdelta1*vv1*vv2 )
   mM4bb <- diag( as.vector(vm4bb) )
   vm5bb <- (1/2)*( (vdelta2 - vrho1)*(vv1^3) + vdelta1*vv1*vv2 )
   mM5bb <- diag( as.vector(vm5bb) )
   vm6bb <- (1/4)*( vdelta7*(vv1^4) + 2*vdelta6*(vv1^2)*vv2 + vdelta4*(vv2^2) )
   mM6bb <- diag( as.vector(vm6bb) )
   vm1bg <- (1/2)*( (vrho1 - vsigma2*vrho6)*(vv1^3) + 2*(vdelta1 - vsigma2*vrho2)*vv1*vv2 )*vvartheta1
   mM1bg <- diag( as.vector(vm1bg) )
   vm2bg <- (1/2)*( (vdelta2 - vsigma2*vrho5)*(vv1^3) + 3*(vdelta1 - vsigma2*vrho2)*vv1*vv2 )*vvartheta1
   mM2bg <- diag( as.vector(vm2bg) )
   vm3bg <- (1/2)*( vdelta1 - vsigma2*vrho2 )*(vv1^2)*vvartheta1
   mM3bg <- diag( as.vector(vm3bg) )
   vm4bg <- (1/2)*( (vsigma2*vrho2 - 2*vdelta1)*(vvartheta1^2) + vsigma2*vdelta1*vvartheta2 )*(vv1^2)
   mM4bg <- diag( as.vector(vm4bg) )
   vm5bg <- (1/2)*( vrho1*(vv1^3) + 2*vdelta1*vv1*vv2 )*vvartheta1
   mM5bg <- diag( as.vector(vm5bg) )
   vm6bg <- (1/4)*vdelta4*(vv1^2)*(vvartheta1^2)
   mM6bg <- diag( as.vector(vm6bg) )
   vm7bg <- -(1/4)*( (vv1^2)*vdelta6 + vv2*vdelta4 )*vv1*vvartheta1
   mM7bg <- diag( as.vector(vm7bg) )
   vm8bg <- (1/2)*vdelta1*(vv1^2)*vvartheta1
   mM8bg <- diag( as.vector(vm8bg) )
   vm9bg <- -(1/2)*vrho2*(vv1^2)*vvartheta1
   mM9bg <- diag( as.vector(vm9bg) )
   vm1gg <- -( 3*(vvartheta1^4) - vsigma2*( 5*(vvartheta1^2)*vvartheta2 - vsigma2*vvartheta1*vvartheta3 - 
                  vsigma2*(vvartheta2^2) ) )
   mM1gg <- diag( as.vector(vm1gg) )
   vm2gg <- -(3/2)*( 4*(vvartheta1^4) + (vsigma2^2)*(vvartheta1*vvartheta3 + vvartheta2^2) -
                  6*vsigma2*(vvartheta1^2)*vvartheta2 )
   mM2gg <- diag( as.vector(vm2gg) )
   vm3gg <- vvartheta1^3 - vsigma2*vvartheta2*vvartheta1 
   mM3gg <- diag( as.vector(vm3gg) )
   vm4gg <- (1/2)*( 4*(vvartheta1^3) - 3*vsigma2*vvartheta1*vvartheta2 ) 
   mM4gg <- diag( as.vector(vm4gg) )
   vm5gg <- -(vvartheta1^3) + (1/2)*vsigma2*vvartheta1*vvartheta2  
   mM5gg <- diag( as.vector(vm5gg) )
   vm6gg <- (1/4)*( 9*(vvartheta1^4) - 8*vsigma2*(vvartheta1^2)*vvartheta2 + 2*(vsigma2^2)*(vvartheta2^2) )
   mM6gg <- diag( as.vector(vm6gg) )
   mOmega1bb <- t(X)%*%mSigma%*%( itau1*(2*mM1bb - mM2bb) + mM6bb%*%mSigma )%*%mZbeta.diag%*%X +
                  t(X)%*%mSigma4%*%mM6bg%*%mZgama.diag%*%X
   mOmega2bb <- t(X)%*%mSigma%*%( mM4bb%*%(mZbeta*mZbeta)%*%(3*mM4bb + 10*mM5bb) + 
                                    6*mM5bb%*%(mZbeta*mZbeta)%*%mM5bb )%*%mSigma%*%X +
	          t(X)%*%mSigma%*%( - 2 * mSigma%*%mM8bg%*%(mZbeta*mZgama)%*%(mM8bg%*%mSigma - 3*mM9bg) - 
                 6 * mM9bg%*%(mZbeta*mZgama)%*%mM8bg%*%mSigma )%*%mSigma%*%X
   mOmega3bb <- t(X)%*%mSigma%*%mM3bb%*%diag(c(mZbeta%*%mZbeta.diag%*%mM3bb%*%mSigma%*%matrix(1,n,1)))%*%X + 
                t(X)%*%mSigma%*%mM3bb%*%diag(c(mZbeta%*%mZbeta.diag%*%mM5bb%*%mSigma%*%matrix(1,n,1)))%*%X
   mOmegabb <- (1/2)*mOmega1bb + (1/4)*mOmega2bb + (itau2/2)*mOmega3bb 
   mOmega1bg <- t(X)%*%mSigma2%*%( (-itau1*mM5bg + mM7bg%*%mSigma)%*%mZbeta.diag )%*%S
   mOmega2bg <- t(X)%*%mSigma%*%( mM4bb%*%(mZbeta*mZbeta)%*%(-5 * mM8bg%*%mSigma + 2 * mM9bg) + 
                mM5bb%*%(mZbeta*mZbeta)%*%(-2 * mM8bg%*%mSigma + 4 * mM9bg) )%*%mSigma%*%S
   mOmega3bg <- matrix(0,ip,iq)
   mOmegabg <- (1/2)*mOmega1bg + (1/4)*mOmega2bg + (itau2/2)*mOmega3bg
   mOmega1gb <- t(S)%*%( mSigma2%*%(2*itau1*mM1bg - itau1*mM2bg + mSigma%*%mM7bg) )%*%mZbeta.diag%*%X
   mOmega2gb <- t(S)%*%mSigma2%*%mM8bg%*%(mZbeta*mZbeta)%*%(3*mM4bb + 4*mM5bb)%*%mSigma%*%X
   mOmega3gb <-  t(S)%*%mSigma2%*%mM3bg%*%diag(c(mZbeta%*%mZbeta.diag%*%mM3bb%*%mSigma%*%matrix(1,n,1)))%*%X + 
                 t(S)%*%mSigma2%*%mM3bg%*%diag(c(mZbeta%*%mZbeta.diag%*%mM5bb%*%mSigma%*%matrix(1,n,1)))%*%X
   mOmegagb <- (1/2)*mOmega1gb + (1/4)*mOmega2gb + (itau2/2)*mOmega3gb
   mOmega1gg <- t(S)%*%mSigma3%*%( (-itau1*mM4bg + mSigma%*%mM6bg)%*%mZbeta.diag +
                  mSigma%*%mZgama.diag%*%(2*itau1*mM1gg - itau1*mM2gg + mM3gg) )%*%S
   mOmega2gg <- -t(S)%*%mSigma2%*%mM8bg%*%(mZbeta*mZbeta)%*%(3 * mSigma%*%mM8bg + 2 * mM9bg)%*%mSigma%*%S + 
                 t(S)%*%mSigma3%*%( mM4gg%*%(mZgama*mZgama)%*%(3 * mM4gg + 10 * mM5gg) + 
                 6 * mM5gg%*%(mZgama*mZgama)%*%mM5gg )%*%mSigma3%*%S
   mOmega3gg <- -t(S)%*%mSigma3%*%mM3gg%*%diag(c(mZgama%*%mZbeta.diag%*%mM8bg%*%mSigma2%*%matrix(1,n,1)))%*%S + 
                 t(S)%*%mSigma3%*%mM3gg%*%diag(c(mZgama%*%mZgama.diag%*%mM3gg%*%mSigma3%*%matrix(1,n,1)))%*%S + 
                 t(S)%*%mSigma3%*%mM3gg%*%diag(c(mZgama%*%mZgama.diag%*%mM5gg%*%mSigma3%*%matrix(1,n,1)))%*%S
   mOmegagg <- (1/2)*mOmega1gg + (1/4)*mOmega2gg + (itau2/2)*mOmega3gg
   mOmega <- rbind( cbind(mOmegabb, mOmegabg), 
                    cbind(mOmegagb, mOmegagg) )
   mCov1 <- fCov1(vpar)
   mCov2 <- mCov1 + mCov1%*%(mOmega + t(mOmega))%*%mCov1
   return(mCov2)
  }
  fit.beta <- summary(betareg(formula))
  guess <- c( coef(betareg(formula))[1:ip],-coef(betareg(formula))[(ip+1):(ip+iq)] )
  fit.simplex <- optim(guess, floglik, gr = fscore, 
                       method="BFGS", control=list(fnscale=-1), 
                       hessian = FALSE)
  simplex.MLE <- fit.simplex$par
  simplex.se1 <- sqrt(diag(fCov1(simplex.MLE)))
  simplex.se2 <- sqrt(diag(fCov2(simplex.MLE)))
  z.value1 <- simplex.MLE/simplex.se1
  z.value2 <- simplex.MLE/simplex.se2  
  p.value1 <- 2*pnorm(-abs(z.value1))  
  p.value2 <- 2*pnorm(-abs(z.value2))  
  IC1.95 <- cbind(simplex.MLE - qnorm(0.975)*simplex.se1,simplex.MLE + qnorm(0.975)*simplex.se1)
  IC2.95 <- cbind(simplex.MLE - qnorm(0.975)*simplex.se2,simplex.MLE + qnorm(0.975)*simplex.se2)
  names(simplex.MLE[1:ip]) <- colnames(X)
  names(simplex.MLE[(ip+1):(ip+iq)]) <- colnames(S)
  rval <- round(cbind(simplex.MLE, simplex.se1, simplex.se2, z.value1, z.value2, p.value1, p.value2), 6)
  colnames(rval) <- c("Estimate", "SE1", "SE2", "z1-value", "z2-value", "p-value1", "p-value2")
  cat("Simplex Regression Model\n", paste("mean submodel: logit link\n"), 
 	    paste("dispersion submodel (phi)_: log link\n"), sep = "")
  cat("\n")
  print(rval)
  cat("\nFirst-order variance-covariance matrix (and correlation matrix)\n")
  print(round(fCov1(simplex.MLE),7))
  print(round(diag(diag(fCov1(simplex.MLE)^(-1/2)))%*%fCov1(simplex.MLE)%*%diag(diag(fCov1(simplex.MLE)^(-1/2))),6))
  cat("\nSecond-order variance-covariance matrix (and correlation matrix)\n")
  print(round(fCov2(simplex.MLE),7))
  print(round(diag(diag(fCov2(simplex.MLE)^(-1/2)))%*%fCov2(simplex.MLE)%*%diag(diag(fCov2(simplex.MLE)^(-1/2))),6))
  cat("\nFirst- and second-order confidence intervals: 95%\n")
  colnames(IC1.95) <- c("Lower limit", "Upper limite")
  colnames(IC2.95) <- c("Lower limit", "Upper limite")
  print(round(cbind(IC1.95, IC2.95),6))
 }
   
 ###################
 #### REAL DATA
 data("crime2009", package = "api2lm")  
 dados <- crime2009
 attach(dados)
 head(dados) 
 Y <- poverty/100  
 simplex.reg(Y ~ hs_grad + urban + white + violent | hs_grad + urban + white + violent)
 
 