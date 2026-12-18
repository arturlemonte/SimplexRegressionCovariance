 /*************************************************
   Artur J. Lemonte - UFRN <artur.lemonte@ufrn.br>         
   DATA: July 27, 2026                 
   LAST MODIFICATION: Dec 18, 2026
   TIME: 09:53                         
 *************************************************/
 /*----------------------------------------------*/
 /* HELP ON LINE Ox: https://oxlang.dev/doc/ox/  */
 /*----------------------------------------------*/

 /* files */  
 #include <oxstd.h>
 #include <oxprob.h>
 #include <oxfloat.h>				
 #import <maximize>	 

// global variables
 const decl c_vn = <21;35;50;90;150;190>; // vector of sample size
 const decl REP = 15000; // Monte Carlo replications
 const decl ip = 3; // dim(beta)
 const decl iq = 3; // dim(gama)
 decl in; // sample size
 decl Y; // Y ~ Simplex(mu, sigma2) 
 decl X; // model matrix
 decl S; // model matrix

 /* log-likelihood function */
 floglik(const vP, const adFunc, const avScore, const amHess)
 {
   decl p = rows(vP[0:(ip-1)]);  
   decl q = rows(vP[ip:(ip+iq-1)]);
   decl veta = X * vP[0:(p-1)];
   decl vtau = S * vP[p:(p+q-1)];
   decl vmu = exp(veta) ./ (1.0 + exp(veta));        // logit link
   decl vsigma2 = exp(vtau);                         // log link
   decl vd = ((Y - vmu).^2) ./ ( Y .* (1.0 - Y) .* (vmu.^2) .* ((1.0 - vmu).^2) );
   decl vdline = -2.0 * vd .* ( 1.0 ./ (Y - vmu) + (1.0 - 2.0 * vmu) ./ (vmu .* (1.0 - vmu)) );
   decl vg1line = 1.0 ./ (vmu .* (1.0 - vmu));               
   decl vg2line = 1.0 ./ vsigma2;                                 
   decl vu = -0.5 * vdline ./ vg1line;       
   decl vh = 0.5 * (vd - vsigma2) ./ vg2line;    
   decl mSigma = diag(1.0 ./ vsigma2);
   decl mSigma2 = mSigma .* mSigma;
   adFunc[0] = sumc( -0.5 * log(2.0 * M_PI) - 0.5 * log(vsigma2) - 1.5 * log(Y .* (1.0 - Y)) 
                 - 0.5 * vd ./ vsigma2 );
   if(avScore)
   {  
      (avScore[0])[0:(p-1)] = X' * mSigma * vu;
 	  (avScore[0])[p:(p+q-1)] = S' * mSigma2 * vh; 
   }	     	  
   if( isnan(adFunc[0]) || isdotinf(adFunc[0]) ) 
    return 0; 
   else
      return 1; // 1 means success
 }

  /* covariance matrix (first-order) */
 fCov1(const vpar)
 {
   decl veta, vtau, vmu, vsigma2, vdelta1, vg1line, vw, mW;
   decl vg2line, vv, mV, mSigma, mSigma2, mFisher;
   veta = X * vpar[0:(ip-1)];
   vtau = S * vpar[ip:(ip+iq-1)];
   vmu = exp(veta) ./ (1.0 + exp(veta));        // logit link
   vsigma2 = exp(vtau);                         // log link
   vdelta1 = 6.0 * vsigma2 ./ (vmu .* (1.0 - vmu)) + 2.0 ./ ((vmu .* (1.0 - vmu)).^3);
   vg1line = 1.0 ./ (vmu .* (1.0 - vmu));               
   vw = vdelta1 ./ (2.0 * (vg1line.^2));
   mW = diag(vw);
   vg2line = 1.0 ./ vsigma2;                                 
   vv = 1.0 ./ (2.0 * (vg2line.^2));
   mV = diag(vv);
   mSigma = diag(1.0 ./ vsigma2);
   mSigma2 = mSigma .* mSigma;    
   mFisher = zeros(ip + iq, ip + iq);
   mFisher[0:(ip-1)][0:(ip-1)] = X' * mW * mSigma * X;
   mFisher[ip:(ip+iq-1)][ip:(ip+iq-1)] = S' * mV * mSigma2 * S;   
   return( invertsym(mFisher) );
 }

  /* covariance matrix (second-order) */
 fCov2(const vpar)
 {
   decl veta, vtau, vmu, vsigma2, vg1line, vg2line;
   decl mSigma, mSigma2, mSigma3, mSigma4;
   decl vdelta1, vw, mW, vv, mV, mKbb, mKgg, mZbeta, mZbeta_diag, mZgama, mZgama_diag;
   decl vv1, vv2, vv3, vvartheta1, vvartheta2, vvartheta3;
   decl vdelta2, vdelta3, vdelta4, vdelta5, vdelta6, vdelta7;
   decl vrho1, vrho2, vrho3, vrho4, vrho5, vrho6;
   decl vm1bb, mM1bb, vm2bb, mM2bb, vm3bb, mM3bb, vm4bb, mM4bb, vm5bb, mM5bb, vm6bb, mM6bb;
   decl vm1bg, mM1bg, vm2bg, mM2bg, vm3bg, mM3bg, vm4bg, mM4bg, vm5bg, mM5bg, vm6bg, mM6bg;
   decl vm7bg, mM7bg, vm8bg, mM8bg, vm9bg, mM9bg;
   decl vm1gg, mM1gg, vm2gg, mM2gg, vm3gg, mM3gg, vm4gg, mM4gg, vm5gg, mM5gg, vm6gg, mM6gg;
   decl mOmega1bb, mOmega2bb, mOmega3bb, mOmegabb;
   decl mOmega1bg, mOmega2bg, mOmega3bg, mOmegabg;
   decl mOmega1gb, mOmega2gb, mOmega3gb, mOmegagb;
   decl mOmega1gg, mOmega2gg, mOmega3gg, mOmegagg;
   decl mOmega, mCov1, mCov2;

   veta = X * vpar[0 : (ip-1)];
   vtau = S * vpar[ip : (ip+iq-1)];
   vmu = exp(veta) ./ (1.0 + exp(veta));        // logit link
   vsigma2 = exp(vtau);                         // log link
   
   vg1line = 1.0 ./ (vmu .* (1.0 - vmu));
   vg2line = 1.0 ./ vsigma2;                                 

   mSigma = diag(1.0 ./ vsigma2);
   mSigma2 = mSigma .* mSigma;  
   mSigma3 = mSigma2 .* mSigma;
   mSigma4 = mSigma3 .* mSigma;

   vdelta1 = 6.0 * vsigma2 ./ (vmu .* (1.0 - vmu)) + 2.0 ./ ((vmu .* (1.0 - vmu)).^3);
   vw = vdelta1 ./ (2.0 * (vg1line.^2));
   mW = diag(vw);
   
   vv = 1.0 ./ (2.0 * (vg2line.^2));
   mV = diag(vv);
   
   mKbb = X' * mW * mSigma * X;
   mKgg = S' * mV * mSigma2 * S;
   
   mZbeta = X * invert(mKbb) * X';
   mZbeta_diag = diag(diagonal(mZbeta));
   
   mZgama = S * invert(mKgg) * S';
   mZgama_diag = diag(diagonal(mZgama));
   
   vv1 = vmu .* (1.0 - vmu);
   vv2 = vv1 .* (1.0 - 2.0 * vmu);
   vv3 = vv1 .* (1.0 - 6.0 * vmu + 6.0 * (vmu.^2));
   
   vvartheta1 = vvartheta2 = vvartheta3 = vsigma2;
   
   vdelta2 = -12.0 * (1.0 - 2.0 * vmu) .* ( 2.0 * vsigma2 + 1.0 ./ ((vmu .* (1.0 - vmu)).^2) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vdelta3 = -24.0 * ( 15.0 * vsigma2 - 5.0 * vsigma2 ./ (vmu .* (1.0 - vmu)) + 10.0 ./ ((vmu .* (1.0 - vmu)).^2)
             - 3.0 ./ ((vmu .* (1.0 - vmu)).^3) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vdelta4 = 12.0 * (vsigma2.^2) ./ (vmu .* (1.0 - vmu)) + 4.0 * vsigma2 ./ ((vmu .* (1.0 - vmu)).^3);
   vdelta5 = 18.0 * (vsigma2.^2) ./ (vmu .* (1.0 - vmu)) + 2.0 * vsigma2 ./ ((vmu .* (1.0 - vmu)).^3);
   vdelta6 = -12.0 * (1.0 - 2.0 * vmu) .* ( vsigma2 ./ ((vmu .* (1.0 - vmu)).^2) + 3.0 * (vsigma2.^2) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vdelta7 = 4.0 * ( 1.0 ./ ((vmu .* (1.0 - vmu)).^6) + 9.0 * vsigma2 ./ ((vmu .* (1.0 - vmu)).^5) - 30.0 * vsigma2 ./ ((vmu .* (1.0 - vmu)).^4)
             + 27.0 * (vsigma2.^2) ./ ((vmu .* (1.0 - vmu)).^3) - 81.0 * (vsigma2.^2) ./ ((vmu .* (1.0 - vmu)).^2) );
   
   vrho1 = -6.0 * (1.0 - 2.0 * vmu) .* ( vsigma2 + 1.0 ./ ((vmu .* (1.0 - vmu)).^2) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vrho2 = 6.0 ./ (vmu .* (1.0 - vmu));
   vrho3 = -12.0 * ( 3.0 * vsigma2 - vsigma2 ./ (vmu .* (1.0 - vmu)) + 7.0 ./ ((vmu .* (1.0 - vmu)).^2)
           - 2.0 ./ ((vmu .* (1.0 - vmu)).^3) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vrho4 = -24.0 * ( 6.0 * vsigma2 - 2.0 * vsigma2 ./ (vmu .* (1.0 - vmu)) + 7.0 ./ ((vmu .* (1.0 - vmu)).^2)
           - 2.0 ./ ((vmu .* (1.0 - vmu)).^3) ) ./ ((vmu .* (1.0 - vmu)).^2);
   vrho5 = -24.0 * (1.0 - 2.0 * vmu) ./ ((vmu .* (1.0 - vmu)).^2);
   vrho6 = 6 * (2.0 * vmu - 1) ./ ((vmu .* (1.0 - vmu)).^2);
   
   vm1bb = -0.5 * ( vrho3 .* (vv1.^4) + 5.0 * vrho1 .* (vv1.^2) .* vv2 + 2.0 * vdelta1 .* (vv1 .* vv3 + (vv2.^2)) );
   mM1bb = diag(vm1bb);
   vm2bb = -0.5 * ( vrho4 .* (vv1.^4) + 3.0 * (vdelta2 + vrho1) .* (vv1.^2) .* vv2 + 3.0 * vdelta1 .* (vv1 .* vv3 + (vv2.^2)) );
   mM2bb = diag(vm2bb);
   vm3bb = -0.5 * ( vrho1 .* (vv1.^3) + 2.0 * vdelta1 .* vv1 .* vv2 );
   mM3bb = diag(vm3bb);
   vm4bb = -0.5 * ( vdelta2 .* (vv1.^3) + 3.0 * vdelta1 .* vv1 .* vv2 );
   mM4bb = diag(vm4bb);
   vm5bb = 0.5 * ( (vdelta2 - vrho1) .* (vv1.^3) + vdelta1 .* vv1 .* vv2 );
   mM5bb = diag(vm5bb);
   vm6bb = 0.25 * ( vdelta7 .* (vv1.^4) + 2.0 * vdelta6 .* (vv1.^2) .* vv2 + vdelta4 .* (vv2.^2) );
   mM6bb = diag(vm6bb);
   
   vm1bg = 0.5 * ( (vrho1 - vsigma2 .* vrho6) .* (vv1.^3) + 2.0 * (vdelta1 - vsigma2 .* vrho2) .* vv1 .* vv2 ) .* vvartheta1;
   mM1bg = diag(vm1bg);
   vm2bg = 0.5 * ( (vdelta2 - vsigma2 .* vrho5) .* (vv1.^3) + 3.0 * (vdelta1 - vsigma2 .* vrho2) .* vv1 .* vv2 ) .* vvartheta1;
   mM2bg = diag(vm2bg);
   vm3bg = 0.5 * ( vdelta1 - vsigma2 .* vrho2 ) .* (vv1.^2) .* vvartheta1;
   mM3bg = diag(vm3bg);
   vm4bg = 0.5 * ( (vsigma2 .* vrho2 - 2.0 * vdelta1) .* (vvartheta1.^2) + vsigma2 .* vdelta1 .* vvartheta2 ) .* (vv1.^2);
   mM4bg = diag(vm4bg);
   vm5bg = 0.5 * ( vrho1 .* (vv1.^3) + 2.0 * vdelta1 .* vv1 .* vv2 ) .* vvartheta1;
   mM5bg = diag(vm5bg);
   vm6bg = 0.25 * vdelta4 .* (vv1.^2) .* (vvartheta1.^2);
   mM6bg = diag(vm6bg);
   vm7bg = -0.25 * ( (vv1.^2) .* vdelta6 + vv2 .* vdelta4 ) .* vv1 .* vvartheta1;
   mM7bg = diag(vm7bg);
   vm8bg = 0.5 * vdelta1 .* (vv1.^2) .* vvartheta1;
   mM8bg = diag(vm8bg);
   vm9bg = -0.5 * vrho2 .* (vv1.^2) .* vvartheta1;
   mM9bg = diag(vm9bg);
   
   vm1gg = -( 3.0 * (vvartheta1.^4) - vsigma2 .* ( 5.0 * (vvartheta1.^2) .* vvartheta2
             - vsigma2 .* vvartheta1 .* vvartheta3 - vsigma2 .* (vvartheta2.^2) ) );
   mM1gg = diag(vm1gg);
   vm2gg = -1.5 * ( 4.0 * (vvartheta1.^4) + (vsigma2.^2) .* (vvartheta1 .* vvartheta3 + (vvartheta2.^2))
                   - 6.0 * vsigma2 .* (vvartheta1.^2) .* vvartheta2 );
   mM2gg = diag(vm2gg);
   vm3gg = (vvartheta1.^3) - vsigma2 .* vvartheta2 .* vvartheta1; 
   mM3gg = diag(vm3gg);
   vm4gg = 0.5 * ( 4.0 * (vvartheta1.^3) - 3.0 * vsigma2 .* vvartheta1 .* vvartheta2 ); 
   mM4gg = diag(vm4gg);
   vm5gg = -(vvartheta1.^3) + 0.5 * vsigma2 .* vvartheta1 .* vvartheta2;  
   mM5gg = diag(vm5gg);
   vm6gg = 0.25 * ( 9.0 * (vvartheta1.^4) - 8.0 * vsigma2 .* (vvartheta1.^2) .* vvartheta2
                   + 2.0 * (vsigma2.^2) .* (vvartheta2.^2) );
   mM6gg = diag(vm6gg);
   
   mOmega1bb = X' * mSigma * ( (2.0 * mM1bb - mM2bb) + mM6bb * mSigma ) * mZbeta_diag * X
               + X' * mSigma4 * mM6bg * mZgama_diag * X;
               
   mOmega2bb = X' * mSigma * ( mM4bb * (mZbeta .* mZbeta) * (3.0 * mM4bb + 10.0 * mM5bb)					   
               + 6.0 * mM5bb * (mZbeta .* mZbeta) * mM5bb ) * mSigma * X
			   + X' * mSigma * ( - 2 * mSigma * mM8bg * (mZbeta .* mZgama) * (mM8bg * mSigma - 3 * mM9bg)
			   - 6 * mM9bg * (mZbeta .* mZgama) * mM8bg * mSigma ) * mSigma * X;

   mOmega3bb = X' * mSigma * mM3bb * diag(mZbeta * mZbeta_diag * mM3bb * mSigma * ones(in,1)) * X
               + X' * mSigma * mM3bb * diag(mZbeta * mZbeta_diag * mM5bb * mSigma * ones(in,1)) * X;
   mOmegabb = 0.5 * mOmega1bb + 0.25 * mOmega2bb + (1 / 2.0) * mOmega3bb; 
   
   mOmega1bg = X' * mSigma2 * ( (-mM5bg + mM7bg * mSigma) * mZbeta_diag ) * S;
   mOmega2bg = X' * mSigma * ( mM4bb * (mZbeta .* mZbeta) * (-5.0 * mM8bg * mSigma + 2.0 * mM9bg)
               + mM5bb * (mZbeta .* mZbeta) * (-2.0 * mM8bg * mSigma + 4.0 * mM9bg) ) * mSigma * S;
   mOmega3bg = zeros(ip, iq);
   mOmegabg = 0.5 * mOmega1bg + 0.25 * mOmega2bg + (1 / 2.0) * mOmega3bg;
   
   mOmega1gb = S' * ( mSigma2 * (2.0 * mM1bg - mM2bg + mSigma * mM7bg) ) * mZbeta_diag * X;
   mOmega2gb = S' * mSigma2 * mM8bg * (mZbeta .* mZbeta) * (3.0 * mM4bb + 4.0 * mM5bb) * mSigma * X;
   mOmega3gb = S' * mSigma2 * mM3bg * diag(mZbeta * mZbeta_diag * mM3bb * mSigma * ones(in,1)) * X
               + S' * mSigma2 * mM3bg * diag(mZbeta * mZbeta_diag * mM5bb * mSigma * ones(in,1)) * X;
   mOmegagb = 0.5 * mOmega1gb + 0.25 * mOmega2gb + (1 / 2.0) * mOmega3gb;
   
   mOmega1gg = S' * mSigma3 * ( (-mM4bg + mSigma * mM6bg) * mZbeta_diag
               + mSigma * mZgama_diag * (2.0 * mM1gg - mM2gg + mM6gg) ) * S;
   mOmega2gg = -S' * mSigma2 * mM8bg * (mZbeta .* mZbeta) * (3.0 * mSigma * mM8bg + 2.0 * mM9bg) * mSigma * S  
               + S' * mSigma3 * ( mM4gg * (mZgama .* mZgama) * (3.0 * mM4gg + 10.0 * mM5gg)  
               + 6.0 * mM5gg * (mZgama .* mZgama) * mM5gg ) * mSigma3 * S;
   mOmega3gg = -S' * mSigma3 * mM3gg * diag(mZgama * mZbeta_diag * mM8bg * mSigma2 * ones(in,1)) * S
               + S' * mSigma3 * mM3gg * diag(mZgama * mZgama_diag * mM3gg * mSigma3 * ones(in,1)) * S  
               + S' * mSigma3 * mM3gg * diag(mZgama * mZgama_diag * mM5gg * mSigma3 * ones(in,1)) * S;  
   mOmegagg = 0.5 * mOmega1gg + 0.25 * mOmega2gg + (1 / 2.0) * mOmega3gg;
   
   mOmega = zeros(ip + iq, ip + iq);
   mOmega[0:(ip-1)][0:(ip-1)] = mOmegabb;
   mOmega[0:(ip-1)][ip:(ip+iq-1)] = mOmegabg;
   mOmega[ip:(ip+iq-1)][0:(ip-1)] = mOmegagb;
   mOmega[ip:(ip+iq-1)][ip:(ip+iq-1)] = mOmegagg;

   mCov1 = fCov1(vpar);
   mCov2 = mCov1 + mCov1 * (mOmega + mOmega') * mCov1;
   return( mCov2 );
}

 /* function to generate simplex random variables */
 // OBS: This Ox function was taken from the Online Supplementary Material of the paper
 //      "Espinheira et al. (2026). Prediction in the nonlinear simplex model.
 //       International Journal of Data Science and Analytics, 22, 161.
 //       https://doi.org/10.1007/s41060-026-01114-9" 
 ransimplex(const vmu, const vsigma2)				 
 {															 
   decl i, epsilon, tau;												 
   decl in = rows(vmu);										 
   decl vX1 = zeros(in,1);								 
   decl vX2 = zeros(in,1);								 
   decl vX3 = zeros(in,1);								 
   decl vu2 = zeros(in,1);								 
   decl vxx = zeros(in,1);
   decl vY = zeros(in,1);									 
   for (i = 0; i < in; i++)				 
   {														 
	 epsilon = vmu[i]/(1-vmu[i]);
	 tau = vsigma2[i]*((1-vmu[i])^2);					 
	 vX1[i] = raninvgaussian(1,1,epsilon,1/tau);
	 vX2[i] = ranchi(1,1,1);
	 vX3[i] = vX2[i]*tau*(epsilon^2);
	 vu2[i] = ranu(1,1);
	 if (vu2[i] < vmu[i])
	 {
	  vxx[i] = vX1[i]+vX3[i];
	 }	
	 else
	 {
      vxx[i] = vX1[i]; 
	 }
	 vY[i] = vxx[i]/(1+vxx[i]);
	}
	return( vY );											      
 }


 /*===== ...BEGIN... =====*/													 
 main()
 {
   // local variables															 
   decl dExecTime, ir1, vp1, dfunc1;						 
   decl vbeta, vgama, irep, isample;
   decl vmu, vsigma2, veta, vtau, estML, vVar1MLE, vVar2MLE, mCov1MLE, mCov2MLE;
   decl LI1_90, LS1_90, LI1_95, LS1_95, c1_90_b1, c1_90_b2, c1_90_b3, c1_95_b1, c1_95_b2, c1_95_b3,
        c1_90_g1, c1_90_g2, c1_90_g3, c1_95_g1, c1_95_g2, c1_95_g3;
   decl LI2_90, LS2_90, LI2_95, LS2_95, c2_90_b1, c2_90_b2, c2_90_b3, c2_95_b1, c2_95_b2, c2_95_b3,
        c2_90_g1, c2_90_g2, c2_90_g3, c2_95_g1, c2_95_g2, c2_95_g3, vSE1, vSE2;		  
 
   // beginning the time
   dExecTime = timer();															  
 
   // MC settings
   print("\nREPLICATIONS: ", REP);
   print("\nDIMENSION OF BETA: ", ip);
   print("\nDIMENSION OF GAMA: ", iq,"\n");
 
   //--- loop sample size
   for (isample = 0; isample < sizerc(c_vn); ++isample)
   {
    // sample size
    in = c_vn[isample][0];
  
    // seed of sample loop
    ranseed({543210980 + 21*in, 109876093 + 23*in});
 
    // model matrix
    X = 1 ~ ranu(in, ip - 1);	// uniform covariates on (0, 1)
    S = 1 ~ (-1.5 + 3*ranu(in, iq - 1));	// uniform covariates on (-1.5, 1.5)
 
    // parameter values
    vbeta = <-1.0; -0.5;  1.0>;   
    vgama = <-0.5;  1.0; -1.5>;
    veta = X * vbeta;
    vtau = S * vgama;
    vmu = exp(veta) ./ (1.0 + exp(veta));
    vsigma2 = exp(vtau);
        
    // beginning the variables
    estML = zeros(REP, ip + iq);
    vVar1MLE = zeros(REP, ip + iq);
    vVar2MLE = zeros(REP, ip + iq);
    vSE1 = zeros(REP, ip + iq);
    vSE2 = zeros(REP, ip + iq);
    mCov1MLE = zeros(ip + iq, ip + iq);
    mCov2MLE = zeros(ip + iq, ip + iq);
 	LI1_90 = LI2_90 = zeros(REP, ip + iq);
 	LS1_90 = LS2_90 = zeros(REP, ip + iq);
 	c1_90_b1 = c1_90_b2 = c1_90_b3 = 0;
 	c1_90_g1 = c1_90_g2 = c1_90_g3 = 0;
	c2_90_b1 = c2_90_b2 = c2_90_b3 = 0;
 	c2_90_g1 = c2_90_g2 = c2_90_g3 = 0;
 	LI1_95 = LI2_95 = zeros(REP, ip + iq);
 	LS1_95 = LS2_95 = zeros(REP, ip + iq); 
  	c1_95_b1 = c1_95_b2 = c1_95_b3 = 0;
 	c1_95_g1 = c1_95_g2 = c1_95_g3 = 0; 
 	c2_95_b1 = c2_95_b2 = c2_95_b3 = 0;
 	c2_95_g1 = c2_95_g2 = c2_95_g3 = 0;
	
    //--- loop Monte Carlo
    for (irep = 0; irep < REP; ++irep)
    {
  	 // seed Monte Carlo
     ranseed( {10*irep + 700 + 2006001981, 13*irep + 400 + 1981002006} );
  
     // generating the response: Y ~ Simplex(mu, sigma2)
     Y = ransimplex(vmu, vsigma2);				 
  
  	 // initial values
     vp1 = vbeta | vgama;
  
  	 //	maximization
  	 ir1 = MaxBFGS(floglik, &vp1, &dfunc1, 0, FALSE);
  	 if (ir1 == MAX_CONV || ir1 == MAX_WEAK_CONV)
     {
  	 // ML estimates
  	 estML[irep][] = vp1';
 
 	 // Cov1 and Cov2
 	 vVar1MLE[irep][] = diagonal(fCov1(estML[irep][]'));
     mCov1MLE += fCov1(estML[irep][]'); 
     vVar2MLE[irep][] = diagonal(fCov2(estML[irep][]'));
     mCov2MLE += fCov2(estML[irep][]');
																									
	 // Confidence Intervals 
	 vSE1[irep][] = sqrt(vVar1MLE[irep][]);
     LI1_90[irep][] = estML[irep][] - quann(0.95)*vSE1[irep][];
     LS1_90[irep][] = estML[irep][] + quann(0.95)*vSE1[irep][];
     LI1_95[irep][] = estML[irep][] - quann(0.975)*vSE1[irep][];
     LS1_95[irep][] = estML[irep][] + quann(0.975)*vSE1[irep][];
     if (LI1_90[irep][0] < vbeta[0] && LS1_90[irep][0] > vbeta[0]) ++c1_90_b1;
     if (LI1_90[irep][1] < vbeta[1] && LS1_90[irep][1] > vbeta[1]) ++c1_90_b2;
     if (LI1_90[irep][2] < vbeta[2] && LS1_90[irep][2] > vbeta[2]) ++c1_90_b3;
     if (LI1_90[irep][3] < vgama[0] && LS1_90[irep][3] > vgama[0]) ++c1_90_g1;
     if (LI1_90[irep][4] < vgama[1] && LS1_90[irep][4] > vgama[1]) ++c1_90_g2;
     if (LI1_90[irep][5] < vgama[2] && LS1_90[irep][5] > vgama[2]) ++c1_90_g3;
     if (LI1_95[irep][0] < vbeta[0] && LS1_95[irep][0] > vbeta[0]) ++c1_95_b1;
     if (LI1_95[irep][1] < vbeta[1] && LS1_95[irep][1] > vbeta[1]) ++c1_95_b2;
     if (LI1_95[irep][2] < vbeta[2] && LS1_95[irep][2] > vbeta[2]) ++c1_95_b3;
     if (LI1_95[irep][3] < vgama[0] && LS1_95[irep][3] > vgama[0]) ++c1_95_g1;
     if (LI1_95[irep][4] < vgama[1] && LS1_95[irep][4] > vgama[1]) ++c1_95_g2;
     if (LI1_95[irep][5] < vgama[2] && LS1_95[irep][5] > vgama[2]) ++c1_95_g3;
	 vSE2[irep][] = sqrt(vVar2MLE[irep][]);
     LI2_90[irep][] = estML[irep][] - quann(0.95)*vSE2[irep][];
     LS2_90[irep][] = estML[irep][] + quann(0.95)*vSE2[irep][];
     LI2_95[irep][] = estML[irep][] - quann(0.975)*vSE2[irep][];
     LS2_95[irep][] = estML[irep][] + quann(0.975)*vSE2[irep][];
     if (LI2_90[irep][0] < vbeta[0] && LS2_90[irep][0] > vbeta[0]) ++c2_90_b1;
     if (LI2_90[irep][1] < vbeta[1] && LS2_90[irep][1] > vbeta[1]) ++c2_90_b2;
     if (LI2_90[irep][2] < vbeta[2] && LS2_90[irep][2] > vbeta[2]) ++c2_90_b3;
     if (LI2_90[irep][3] < vgama[0] && LS2_90[irep][3] > vgama[0]) ++c2_90_g1;
     if (LI2_90[irep][4] < vgama[1] && LS2_90[irep][4] > vgama[1]) ++c2_90_g2;
     if (LI2_90[irep][5] < vgama[2] && LS2_90[irep][5] > vgama[2]) ++c2_90_g3;
     if (LI2_95[irep][0] < vbeta[0] && LS2_95[irep][0] > vbeta[0]) ++c2_95_b1;
     if (LI2_95[irep][1] < vbeta[1] && LS2_95[irep][1] > vbeta[1]) ++c2_95_b2;
     if (LI2_95[irep][2] < vbeta[2] && LS2_95[irep][2] > vbeta[2]) ++c2_95_b3;
     if (LI2_95[irep][3] < vgama[0] && LS2_95[irep][3] > vgama[0]) ++c2_95_g1;
     if (LI2_95[irep][4] < vgama[1] && LS2_95[irep][4] > vgama[1]) ++c2_95_g2;
     if (LI2_95[irep][5] < vgama[2] && LS2_95[irep][5] > vgama[2]) ++c2_95_g3;
  	 }								
  	 else println("\n REP = ", irep, " DID NOT CONVERGE...\n");  
    } // end loop Monte Carlo
  
    print("\nSAMPLE SIZE: ", in);
	
    println("\n==================== MLE's AND eSE's ");
    println("%10.4f", meanc(estML)|sqrt(varc(estML)));
	
    println("==================== VAR1, VAR2 AND EMPIRICAL OF ML ESTIMATES");
    print("%10.4f", meanc(vVar1MLE) | meanc(vVar2MLE) | varc(estML));
	
    println("\n==================== COV1, COV2 AND EMPIRICAL OF ML ESTIMATES");
    print("%10.4f", mCov1MLE / REP );
    print("%10.4f", mCov2MLE / REP);
    print("%10.4f", variance(estML));
	
    println("\n==================== COR1, COR2 AND EMPIRICAL OF ML ESTIMATES");
    print("%10.4f", diag(diagonal(mCov1MLE/REP).^(-1/2))*(mCov1MLE/REP)*diag(diagonal(mCov1MLE/REP).^(-1/2)) );
    print("%10.4f", diag(diagonal(mCov2MLE/REP).^(-1/2))*(mCov2MLE/REP)*diag(diagonal(mCov2MLE/REP).^(-1/2)) );
    print("%10.4f", diag(diagonal(variance(estML)).^(-1/2))*variance(estML)*diag(diagonal(variance(estML)).^(-1/2)) ); 

	println("\n==================== CONFIDENCE INTERVAL ");
    print( "%10.3f", (meanc(LS1_90) - meanc(LI1_90)) ~ (meanc(LS2_90) - meanc(LI2_90)) );
    print( "%10.2f", 100*(c1_90_b1 ~ c1_90_b2 ~ c1_90_b3)/REP ~ 100*(c1_90_g1 ~ c1_90_g2 ~ c1_90_g3)/REP ~
	                 100*(c2_90_b1 ~ c2_90_b2 ~ c2_90_b3)/REP ~ 100*(c2_90_g1 ~ c2_90_g2 ~ c2_90_g3)/REP);
    print( "%10.3f", (meanc(LS1_95) - meanc(LI1_95)) ~ (meanc(LS2_95) - meanc(LI2_95)) );
    print( "%10.2f", 100*(c1_95_b1 ~ c1_95_b2 ~ c1_95_b3)/REP ~ 100*(c1_95_g1 ~ c1_95_g2 ~ c1_95_g3)/REP ~
	                 100*(c2_95_b1 ~ c2_95_b2 ~ c2_95_b3)/REP ~ 100*(c2_95_g1 ~ c2_95_g2 ~ c2_95_g3)/REP);
   } // end loop sample size
  
   println("\n====================");
   print("\n DATE: ", date() );
   print("\n TIME: ", time(), "\n" );
   print(" TOTAL TIME: ", timespan(dExecTime), " seconds.");
   print("\n\n----------------------------------------------------------------------\n");
  
 } // end program 
 