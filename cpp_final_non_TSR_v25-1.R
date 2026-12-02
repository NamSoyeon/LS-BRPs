#NAA not random effects
#M by lengths (Charnov et al.)
#N1
#Estimate sigO
#Schunute It
#no f_total
#no growth in plus group downward calculation
#mat param by year
#pred_cpue/1000 (MT)
#mat params free parameters
#reference points, different mat
#using h, but from ICES draft
#Cholensky decomposition for LW
#constant selectivity
#not L50 and gamma, L05 and L95 -> not logit, log_L05 and log_L95
#CV_yield, sig_CPUE with inverse gamma prior
#prior for kappa

#v2: log(R_t) = log(R_{t-1})+ error_t = log(f(alpha, beta, SSB_{t-2})) + error_t;
#v3: sig_logRec = sig_logNAA;
#v4: penalized likelihood or prior with the other uncertainty being treated as free parameters
#v5: (1) the uncertainty in both yield and cpue data are externally given;
#    (2) using fishing effort data from the large purse seine fishery;
#        Fully selected F = q * Effort;
#
#the Dirichlet-Multinomial likelihood for the length composition data; #as of 8 Feb 2024;
#xx0: the traditional multinomial for the length composition data,
#     where the uncertainty of cpue is NOT estimated;
#xx1: the dirichlet-multinomial for the length composition data,
#     where an additional parameter, say theta is estimated;
#
#sc1: scenario 1 = estimate M, which is constant by both length and year;
#sc2_1: scenario 2.1 = M varies by length class alone;
#sc2_2: scenario 2.2 = M varies by year alone;

#
library(TMB);

#
sbmack <- '
 //A size-based (sb) model for the Korean mackerel (mack) stock assessment;
 //Adding R_T, SPR, YPR, and MSY, etc.
 //Authors: Gim and Hyun as of 10 Feb 2024;

 #include <TMB.hpp>

 // pass missing values
 template <class Type>
 bool isNA(Type x){
    return R_IsNA(asDouble(x));
 }

 // square
 template <class Type>
 Type square(Type i) {
    return i*i;
 }

 // dlnorm
 template<class Type>
 Type dlnorm(Type x, Type meanlog, Type sdlog, int give_log=0) {
   Type logres = dnorm( log(x), meanlog, sdlog, true) - log(x);
   if(give_log)
       return logres;
   else
       return exp(logres);
 }

 //dome shape selectivity by age, where parameter estimates are from Gim study.
 template <class Type>
 vector<Type> dome_shape_sel_by_age_f(int nages, vector<Type> select_dome_estimates) {
 Type one = Type(1.0);
 Type inf1=select_dome_estimates(0); //inf1
 Type inf2=select_dome_estimates(1); //inf2
 Type g1=select_dome_estimates(2); //g1
 Type g2=select_dome_estimates(3); //g2
 //
 vector<Type> age(nages);
 vector<Type> selectivity(nages);
 for(int a_index=0;a_index<nages;a_index++) {
    age(a_index)=a_index+1;
    selectivity(a_index)=(one/(one+exp(( Type(-1.0)*age(a_index)+inf1 )/g1 )) )*(one/( one+exp( (age(a_index)-inf2 )/g2 )) );
 };
 return selectivity;
 };

 //dome shape selectivity by length;
 template <class Type>
 Type dome_shape_sel_by_length_f(Type length, vector<Type> select_dome_pars) {
 Type one = Type(1.0);
 Type inf1=select_dome_pars(0); //inf1
 Type inf2=select_dome_pars(1); //inf2
 Type g1=select_dome_pars(2); //g1
 Type g2=select_dome_pars(3); //g2
 //
 Type selectivity=(one/(one+exp(( Type(-1.0)*length+inf1 )/g1 )) )*(one/( one+exp( (length-inf2 )/g2 )) );
 return selectivity;
 };

 //double logistic selectivity by length;
 template <class Type>
 Type doublelogistic_sel_by_length_f(Type length, vector<Type> select_doublelogistic_pars) {
 Type one=Type(1.0);
 Type al1=select_doublelogistic_pars(0); //slope alpha1
 Type be1=select_doublelogistic_pars(1); //inflection beta1
 Type om1=select_doublelogistic_pars(2); //omega 1
 Type al2=select_doublelogistic_pars(3); //slope alpha2
 Type be2=select_doublelogistic_pars(4); //inflection beta2
 Type om2=select_doublelogistic_pars(5); //omega 2
 //
 Type selectivity=om1/(one+exp(-al1*(length-be1 )))-(1-om2)/(one+exp(-al2*(length-be2)) );
 return(selectivity);
 };

 //loglikelihood for Dirichlet-Multinomial likelihood for the length compositions in a year
 template <class Type>
 Type logDiriMultinom_f(int year, int nlengths, int SampleSize, Type theta, vector<Type> prop_obs,
                      vector<Type> prop_pred) {
 Type zero=Type(0.0);
 Type one=Type(1.0);
 vector<Type> freq_obs(nlengths);
 vector<Type> freq_pred(nlengths);
 freq_obs=SampleSize*prop_obs;
 freq_pred=SampleSize*prop_pred;
 Type ll=zero;
 ll+=lgamma(SampleSize+one)+lgamma(SampleSize*theta)-lgamma(SampleSize+SampleSize*theta);
 for(int il=0; il<nlengths; il++)
    ll+= -lgamma(freq_obs(il)+one) + lgamma(freq_obs(il)+freq_pred(il)*theta +Type(1.0e-10))-lgamma(freq_pred(il)*theta+Type(1.0e-10));
                                                              //Type(1.0e-10) to avoid Inf
 return ll; //return loglikelihood;
 };

 //bounded inverse logit: maps x on the real line to (lower, upper)
 template <class Type>
 Type bounded_invlogit(Type x, Type upper, Type lower){
   return lower + (upper - lower) / (Type(1.0) + exp(-x));
 };

 //logistic selectivity by length, parameterized by L05 and L95; Kim et al. (2024)
 template <class Type>
 Type logistic_sel_95_05_len(Type L, Type L95, Type L05){
   // safety
   if(L95 <= L05) return Type(1.0e-12);

   return Type(19.0) / ( Type(19.0) +
     exp( -log(Type(361.0)) * ((L - L95) / (L95 - L05)) ) );
 };

 //objective function
 template <class Type>
 Type objective_function<Type>::operator() () {

 //==================================================================================
 //Data section
 DATA_INTEGER(lengthcomp_code);  //0 = multinomial; 1 = Dirichlet-multinomial
 DATA_INTEGER(M_scenario_code);  //0 = constant M; 1 = Then et al.; 2 = Charnov et al.

 DATA_SCALAR(mort_frac);         //fraction of the year elapsed before spawning
 DATA_INTEGER(nages);            //number of imaginary age classes;
 DATA_VECTOR(N0s);               //plausible abundances at the 1st year; //N01, N02,  ... ,N0A;

 DATA_MATRIX(data_yieldcpue);    //yield and cpue data; one row per year, 5 columns (year, LPS_Yield, TheOthers, All_yield, LPS_cpue);
 vector<Type> yield=data_yieldcpue.col(3);      //total yield data in data_yieldcpue
 vector<Type> cpue=data_yieldcpue.col(4);       //cpue data in data_yieldcpue

 //length frequency data
 DATA_SCALAR(CV_length_r);        //CV of lengths at age 1
 DATA_VECTOR(x);                  //midpoints of length classes;
 DATA_MATRIX(data_length_freq);   //length frequency data (years x length classes); //Do NOT use IMATRIX;
 DATA_IVECTOR(SS_length);         //raw sample size for the length composition data;

 //QL = q * selectivity for the predicted cpue
 DATA_VECTOR(bounds_q);           //lower and upper bounds of q

 //Bounds of the four parameters in the dome shape selectivity for the LPS (large purse seine) fishery
 //These values are from the previous study (J. Gim)
 DATA_VECTOR(bounds_domeinf1);
 DATA_VECTOR(bounds_domeinf2);
 DATA_VECTOR(bounds_domeg1);
 DATA_VECTOR(bounds_domeg2);

 //length-weight relationship (centered parameterization)
 //log(W) = alpha_c_LW + beta_LW * (log(L) - mean_logL_LW)
 DATA_SCALAR(mean_logL_LW);       //mean of log(FL)
 DATA_VECTOR(mu_LW);              //prior mean of (alpha_c_LW, beta_LW)
 DATA_MATRIX(V_LW);               //prior covariance of (alpha_c_LW, beta_LW)
 DATA_MATRIX(L_LW);               //lower Cholesky factor: V_LW = L_LW * transpose(L_LW)

 //length-maturation relationship
 DATA_VECTOR(mu_mat);             //prior mean of (b0_mat, log_b1_mat)
 DATA_MATRIX(V_mat);              //prior covariance of (b0_mat, log_b1_mat)

 DATA_SCALAR(ratio_female);

 DATA_VECTOR(musig_logit_h);      //prior for steepness: (h at the prior center, SD of logit_h)

 DATA_SCALAR(CV_yield);           //CV of the yield data (fixed)
 DATA_VECTOR(modeCV_sigI2);       //inverse gamma prior for sig2_cpue: (mode, CV)

 //Estimates of parameters in the dome shape selectivity
 //for the LPS (large purse seine) fishery; //These estimate are from the previous study, J. Gim.
 DATA_VECTOR(select_dome_estimates);  //dome_inf1, dome_inf2, dome_g1, dome_g2;

 //six parameters assumed for the double-logistic selectivity
 DATA_VECTOR(select_doublelogistic_pars_values); //slope alpha1, inflection beta1, omega 1, slope alpha2, inflection beta2, omega 2

 DATA_VECTOR(lambda);             //likelihood weights

 DATA_VECTOR(bounds_L05);         //lower and upper bounds of L05
 Type L05_lower = bounds_L05(0);
 Type L05_upper = bounds_L05(1);

 //F values for YPR and SPR
 DATA_VECTOR(F_input);
 int indnum_F =  F_input.size();

 Type zero = Type(0.0);
 Type one = Type(1.0);
 Type two = Type(2.0);

 //==================================================================================
 //Parameter section
 PARAMETER(mu_lengths_r);                              //the population mean of lengths at age 1;
 Type sig2_lengths_r=square(CV_length_r*mu_lengths_r); //the variance of lengths at age 1;

 //abundance in the initial year
 PARAMETER(logN1_par);           //log(NAA(0,0));

 PARAMETER(logR0);               //unexploited recruitment

 PARAMETER(logit_h);             //steepness
 Type h=Type(0.2001)+Type(0.7999)/(Type(1.0)+exp(-logit_h));

 PARAMETER_VECTOR(logRec);       //log(recruits) as random effects;
 vector<Type> Rec=exp(logRec);
 PARAMETER(log_sig_logRec);
 PARAMETER(logF1);
 PARAMETER_VECTOR(logFt);        //log(fully selected F) as random effects (random walk);
 PARAMETER(log_sig_logF);

 PARAMETER(log_sig_cpue);
 Type sig_cpue=exp(log_sig_cpue);

 //Standardized LW parameters. The original parameters are reconstructed as
 //theta_LW = mu_LW + L_LW * z_LW, where V_LW = L_LW * transpose(L_LW).
 PARAMETER_VECTOR(z_LW);

 //maturation parameters: theta_mat = (b0_mat, log_b1_mat)
 PARAMETER_VECTOR(theta_mat);
 Type b0_mat = theta_mat(0);
 Type log_b1_mat = theta_mat(1);
 Type b1_mat = exp(log_b1_mat);

 //natural mortality
 PARAMETER(logM);                //common M (M_scenario_code = 0)

 //QL(xind) = q*select_length(xind);   //cpue data are also from the LPS fishery;
 PARAMETER(logit_q_domain);      //logit_q_domain=logit((q-lower)/(upper-lower));

 //growth
 PARAMETER(logLinf);
 PARAMETER(log_kappa);           //kappa in von-Bertalanffy growth equation;
                                 //Brody coefficient, Rho=exp(Type(-1.0)*kappa);
 PARAMETER(log_sig_L);           //sig_L, where L is the L_{a+1} equation;

 int nlengths=x.size();          //the number of length classes;
 int nyrs=yield.size();          //the number of years
 vector<Type> select_length(nlengths);      //fishery selectivity
 select_length.setZero();

 //logistic selectivity by length (L05 and L95)
 PARAMETER(logit_L05);           //L05 on the bounded logit scale
 PARAMETER(log_L95);             //constant L95
 Type L05 = bounded_invlogit(logit_L05, L05_upper, L05_lower);
 Type L95 = exp(log_L95);

 for(int xind=0; xind<nlengths; xind++) {
    select_length(xind) = logistic_sel_95_05_len(x(xind), L95, L05);
 }  //gear selectivity by length

 PARAMETER(logtheta);            //Dirichlet-Multinomial;
 Type theta=exp(logtheta);

 //==================================================================================
 //Derived quantities of data

 Type SSB0;                      //spawning biomass under no fishing;

 int r=1;                        //recruit is defined as the pop size at age 1;

 vector<Type> L=x;               //length after growth;

 //Centered length-weight parameterization with standardized optimization scale
 //z_LW is optimized on an approximately unit scale.
 //theta_LW = mu_LW + L_LW * z_LW preserves the original MVN(mu_LW, V_LW) prior.
 //theta_LW(0) = alpha_c_LW
 //theta_LW(1) = beta_LW
 //log(W) = alpha_c_LW + beta_LW * (log(L) - mean_logL_LW)
 vector<Type> theta_LW(2);
 theta_LW = mu_LW + L_LW * z_LW;

 Type alpha_c_LW = theta_LW(0);
 Type beta_LW    = theta_LW(1);

 Type log_alpha_LW = alpha_c_LW - beta_LW * mean_logL_LW;
 Type alpha_LW = exp(log_alpha_LW);

 Type q_lower=bounds_q(0);
 Type q_upper=bounds_q(1);

 Type kappa=exp(log_kappa);              //von-Bertalanffy;
 Type Rho=exp(Type(-1.0)*kappa);         //Brody coefficient;
 Type N1_par=exp(logN1_par);
 Type F1=exp(logF1);

 Type sig_L=exp(log_sig_L);

 //QL for predicted cpue = q * selectivity
 vector<Type> QL(nlengths);
 QL.setZero();

 //Derived quantities of parameters
 matrix<Type> logM_tx(nyrs,nlengths);            //log of instantaneous natural mortality
 logM_tx.setZero();
 matrix<Type> M_tx(nyrs,nlengths);               //instantaneous natural mortality
 M_tx.setZero();

 vector<Type> pred_Wt(nlengths);                 //body weight by length classes;
 pred_Wt.setZero();
 matrix<Type> pred_Maturation(nyrs+5,nlengths);  //maturation rate by length classes;
 pred_Maturation.setZero();

 vector<Type> Ft=exp(logFt);
 matrix<Type> F_tx(nyrs,nlengths);               //instantaneous fishing mortality; considering selectivity
 F_tx.setZero();
 matrix<Type> Z_tx(nyrs,nlengths);               //instantaneous fishing mortality + instantaneous natural mortality
 Z_tx.setZero();
 matrix<Type> ExpZ_tx(nyrs,nlengths);            //survival rate
 ExpZ_tx.setZero();

 vector<Type> Mu(nlengths);                      //differ by length
 Mu.setZero();

 vector<Type> SS(nages);                         //differ by age
 SS.setZero();
 vector<Type> p(nlengths);
 p.setZero();
 vector<Type> p_plus(nlengths);                  //the last age class;
 p_plus.setZero();

 array<Type> f_total(nages, nlengths, nyrs);
 f_total.setZero();
 array<Type> pp(nlengths,nlengths,nages+1);      //pp(L,x,a); //where nlengths (row) x nlengths (columns) at each level;
 pp.setZero();

 Type Linf=exp(logLinf);

 array<Type> NL(nyrs,nlengths,nages);            //at the level of each age
 NL.setZero();

 matrix<Type> NAA(nyrs,nages);
 NAA.setZero();
 matrix<Type> pred_NAA(nyrs,nages);              //pred_NAA = N_{y-1,a-1}*exp(-Z_{y-1,a-1});
 pred_NAA.setZero();

 matrix<Type> Spawners(nyrs,nages);
 Spawners.setZero();
 array<Type> SpawnersL(nyrs,nlengths,nages);     //at the level of each age
 SpawnersL.setZero();
 matrix<Type> SpawnerBiomass(nyrs,nages);
 SpawnerBiomass.setZero();
 array<Type> SpawnerBiomassL(nyrs,nlengths,nages); //at the level of each age
 SpawnerBiomassL.setZero();
 vector<Type> SSB_y(nyrs);
 SSB_y.setZero();
 vector<Type> recruits_pred(nyrs);
 recruits_pred.setZero();

 array<Type> predcpue_3d(nyrs,nlengths,nages);
 predcpue_3d.setZero();
 matrix<Type> predcpue_ya(nyrs,nages);
 predcpue_ya.setZero();
 vector<Type> predcpue(nyrs);
 predcpue.setZero();
 array<Type> Yield3D(nyrs,nlengths,nages);
 Yield3D.setZero();

 Type CNum=zero;
 Type CWt=zero;
 vector<Type> TCatch(nyrs);
 TCatch.setZero();
 matrix<Type> Catch(nyrs,nlengths);
 Catch.setZero();
 vector<Type> Yieldhat(nyrs);
 Yieldhat.setZero();

 array<Type> BL(nyrs,nlengths,nages);            //see NL, which is a 3d array
 BL.setZero();
 matrix<Type> BAA(nyrs,nages);
 BAA.setZero();
 vector<Type> B(nyrs);
 B.setZero();
 array<Type> BDY(nyrs,nlengths,nages);           //Biomass for calculation of CPUE during the year
 BDY.setZero();

 vector<Type> Neff_lengthcomp(nyrs);             //effective sample size for the length composition
 Neff_lengthcomp.setZero();

 vector<Type> dispersion_lengthcomp(nyrs);
 dispersion_lengthcomp.setZero();

 //Weight and maturation rate by length
 for(int xind=0; xind<nlengths; xind++) {        //dont forget zero index in TMB
       pred_Wt(xind)=exp(alpha_c_LW + beta_LW*(log(x(xind)) - mean_logL_LW))/Type(1000);   //the division of 1000 is to convert gram to kg;
 };

 for(int m=0; m<nyrs+5; m++) {
   for(int xind=0; xind<nlengths; xind++) {      //dont forget zero index in TMB
     pred_Maturation(m,xind)=exp(b0_mat+b1_mat*x(xind))/(one+exp(b0_mat+b1_mat*x(xind)));
   }
 };

 for(int m=0; m<nyrs; m++) {
   for(int xind=0; xind<nlengths; xind++) {
     if(M_scenario_code == 0) {
       logM_tx(m,xind) = logM;  // M1: constant
     }
     else if(M_scenario_code == 1) {
       logM_tx(m,xind) = log(Type(4.1181) * pow(kappa, 0.73) * pow(Linf, Type(-0.33)));  // M2: Then et al.
     }
     else if(M_scenario_code == 2) {
       logM_tx(m,xind) = Type(-1.5)*(log(x(xind)) - log(Linf)) + log(kappa);  // M3: Charnov et al.
     }
     M_tx(m,xind) = exp(logM_tx(m,xind));
   };
 };

 for(int t=0; t<nyrs; t++) { //t is year;
    for(int xind=0; xind<nlengths; xind++){
       F_tx(t,xind)=select_length(xind)*Ft(t);
       Z_tx(t,xind)=M_tx(t,xind)+F_tx(t,xind);
       ExpZ_tx(t,xind)=exp(Type(-1.0)*Z_tx(t,xind));  //survival;
    };
 };

 vector<Type> ExpZ_tx_colsums(nlengths);
 ExpZ_tx_colsums=ExpZ_tx.colwise().sum();

 vector<Type> ExpZ_tx_mean(nlengths);
 ExpZ_tx_mean = ExpZ_tx_colsums/nyrs;

 //LVB body growth;
 int a=0;
 SS(a)=sig2_lengths_r;             //SS(0): Var{lengths at age 1}
 for(int m=0;m<nyrs;m++)
   for(int xind=0;xind<nlengths;xind++)
     f_total(a,xind,m)=dnorm(x(xind), mu_lengths_r, sqrt(sig2_lengths_r))/sum(dnorm(x,mu_lengths_r,sqrt(sig2_lengths_r)));

 for(int xind=0; xind<nlengths; xind++) {
    Mu(xind)=Linf-(Linf-x(xind))*Rho;
 };

 for(int a=1; a<nages; a++) { //be careful the index in TMB; //i.e., a=1 means the 2nd element;
    //this SS is from Cohen and Fishman (1980); //it was used for the shrimp in the Quinns paper;
    SS(a)=square(sig_L)*(one-pow(Rho,(two*(a+1-r))))/(one-square(Rho))+pow(Rho,(two*(a+1-r)))*sig2_lengths_r;
 };

 Type kkk;
 for(int a=0; a<nages; a++) {
    for(int xind=0; xind<nlengths; xind++) {
       kkk=Type(0.0);
       for(int Lind=0; Lind<nlengths; Lind++) {
          pp(Lind,xind,a)=Type(0.0);

          if(Lind>=xind)  {
             pp(Lind,xind,a)=dnorm(L(Lind),Mu(xind),sqrt(SS(a)));  // f(L|x) in Quinn et al. (1998);
             kkk=kkk+pp(Lind,xind,a);
          };
       };
       for(int Lind=0; Lind<nlengths; Lind++) {
          pp(Lind,xind,a)=pp(Lind,xind,a)/kkk;  //normalize f(L|x);
       };
    };
 };

 //no growth in the plus group (identity transition matrix)
 for(int Lind = 0; Lind < nlengths; Lind++) {
   for(int xind = 0; xind < nlengths; xind++) {
     if(Lind == xind) {
       pp(Lind, xind, nages) = 1.0;
     } else {
       pp(Lind, xind, nages) = 0.0;
     };
   };
 };

 //==================================================================================
 //Unfished spawners per recruit (SPR_0) for the Beverton-Holt stock-recruitment model
 matrix<Type> p_ref0(nages,nlengths);
 Type SR_alpha;
 Type SR_beta;

 for(int Lind=0; Lind<nlengths; Lind++) {
      p_ref0(0,Lind) = f_total(0,Lind,nyrs-1); //0 = age 1; Lind = length index; nyrs-1 = terminal year
 };

 for(int iage=1; iage<nages; iage++) {
    for(int Lind=0; Lind<nlengths; Lind++) {
        p_ref0(iage,Lind)=zero;
        for(int xind=0; xind<nlengths; xind++) {
             p_ref0(iage,Lind)+=p_ref0(iage-1,xind)*exp(Type(-1.0)*M_tx(nyrs-1,xind))*pp(Lind,xind,iage);
        };
    };
 };

 for(int Lind=0; Lind<nlengths; Lind++) {
    p_ref0(nages-1,Lind) = p_ref0(nages-1,Lind) / (one - exp(Type(-1.0)*M_tx(nyrs-1,Lind)));
 };

 vector<Type> SPR_0_vec(nlengths);
 SPR_0_vec.setZero();
 vector<Type> SPR_0(nyrs);       //SPR_0 by year

 //note: the terms below are written out for nages = 6
 for(int Lind=0;Lind<nlengths;Lind++){
      SPR_0_vec(Lind)=p_ref0(0,Lind)*pred_Wt(Lind)*pred_Maturation(0,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                      p_ref0(1,Lind)*pred_Wt(Lind)*pred_Maturation(1,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                      p_ref0(2,Lind)*pred_Wt(Lind)*pred_Maturation(2,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                      p_ref0(3,Lind)*pred_Wt(Lind)*pred_Maturation(3,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                      p_ref0(4,Lind)*pred_Wt(Lind)*pred_Maturation(4,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                      p_ref0(5,Lind)*pred_Wt(Lind)*pred_Maturation(5,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind));
  };

  SPR_0(0)=SPR_0_vec.sum();

  Type R0=exp(logR0);

  // ==========================================================================================
  // ====== S: length frequency at different age classes in the 1st time (e.g., 1st year)
  int m=0;
  for(int a=1; a<nages; a++) {  //the case of a=0 was made above;
     for(int Lind=0; Lind<nlengths; Lind++) {
        for(int xind=0; xind<nlengths; xind++) {                 //note ExpZ_tx_mean below instead of ExpZ_tx;
            f_total(a,Lind,m)+=f_total(a-1,xind,m)*ExpZ_tx_mean(xind)*pp(Lind,xind,a);
        };
     };
  };

  //normalize f_total(a,Lind,0);
  vector<Type> temsumbyage(nages-1); //the case of a=0 was made above;
  for(int newa=0; newa<nages-1; newa++) {
    Type temSum=0.0;
    for(int Lind=0;Lind<nlengths;Lind++) {
        temSum+=f_total(newa+1,Lind,0);
        temsumbyage(newa)=temSum;
    };
  };
  for(int newa=0; newa<nages-1; newa++)
     for(int Lind=0;Lind<nlengths;Lind++)
        f_total(newa+1,Lind,0)/=temsumbyage(newa);

  // ====== E: length frequency at different age classes in the 1st time (e.g., 1st year)
  // ==========================================================================================

  // ==========================================================================================
  // ====== S: abundances in the 1st year, N_{0,0}, N_{0,1}, ..., N_{0,A}
  a=0;
  NAA(0,a) = exp(logN1_par);     //NAA(0,0)

  for(int Lind=0;Lind<nlengths;Lind++){
    NL(0,Lind,a)=NAA(0,a)*f_total(a,Lind,0);
  };

  for(int a=1; a<nages; a++) {
     if(a != nages-1) {
        for(int Lind=0; Lind<nlengths; Lind++){
           for(int xind=0; xind<nlengths; xind++) {
              NL(0,Lind,a) += NL(0,xind,a-1) * ExpZ_tx(0,xind) * pp(Lind,xind,a);
           };
           pred_NAA(0,a) += NL(0,Lind,a);
        };
        NAA(0,a) = pred_NAA(0,a);
     }
     else if(a == nages-1) {
        for(int Lind=0; Lind<nlengths; Lind++){
           for(int xind=0; xind<nlengths; xind++) {
              NL(0,Lind,a) += NL(0,xind,a-1) * ExpZ_tx(0,xind) * pp(Lind,xind,a);
           };
           NL(0,Lind,a) = NL(0,Lind,a) / (one - ExpZ_tx(0,Lind));
           pred_NAA(0,a) += NL(0,Lind,a);
        };
        NAA(0,a) = pred_NAA(0,a);
     };
  };

  for(int a=0; a<nages; a++) {
     for(int Lind=0;Lind<nlengths;Lind++){
        SpawnersL(0,Lind,a)=NL(0,Lind,a)*pred_Maturation(5,Lind)*ratio_female*exp(-mort_frac*Z_tx(0,Lind));
        SpawnerBiomassL(0,Lind,a)=SpawnersL(0,Lind,a)*pred_Wt(Lind);
        Spawners(0,a)+=SpawnersL(0,Lind,a);
        SpawnerBiomass(0,a)+=SpawnerBiomassL(0,Lind,a);
        };
        SSB_y(0)+=SpawnerBiomass(0,a);
  };

  //R_{t+1} = alpha*SSB_t/(beta+SSB_t)
  recruits_pred(0)=(Type(4.0)*h*SSB_y(0)*R0)/(R0*SPR_0(0)*(Type(1.0)-h)+SSB_y(0)*(Type(5.0)*h-Type(1.0)));
     //time index 0 in SSB_y = year 0
     //time index 0 in recruits_pred = year 1

  // ====== E: abundances in the 1st year
  // ==========================================================================================

 //loop over years instead of cohorts
 for(int m=1;m<nyrs;m++) {
   SPR_0_vec.setZero();
   for(int Lind=0;Lind<nlengths;Lind++){
    SPR_0_vec(Lind)=p_ref0(0,Lind)*pred_Wt(Lind)*pred_Maturation(m,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                    p_ref0(1,Lind)*pred_Wt(Lind)*pred_Maturation(m+1,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                    p_ref0(2,Lind)*pred_Wt(Lind)*pred_Maturation(m+2,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                    p_ref0(3,Lind)*pred_Wt(Lind)*pred_Maturation(m+3,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                    p_ref0(4,Lind)*pred_Wt(Lind)*pred_Maturation(m+4,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind))+
                    p_ref0(5,Lind)*pred_Wt(Lind)*pred_Maturation(m+5,Lind)*ratio_female*exp(-mort_frac*M_tx(nyrs-1,Lind));
   };

   SPR_0(m)=SPR_0_vec.sum();
   //S: a=0 means age 1
   a=0;
   for(int xind=0; xind<nlengths; xind++) {
       NL(m,xind,a)=exp(logRec(m))*f_total(a,xind,m);
       NAA(m,a) += NL(m,xind,a);

       SpawnersL(m,xind,a)=NL(m,xind,a)*pred_Maturation(m+5,xind)*ratio_female*exp(-mort_frac*Z_tx(m,xind));
       SpawnerBiomassL(m,xind,a)=SpawnersL(m,xind,a)*pred_Wt(xind);
       Spawners(m,a)+=SpawnersL(m,xind,a);
       SpawnerBiomass(m,a)+=SpawnerBiomassL(m,xind,a);
   };
   SSB_y(m)+=SpawnerBiomass(m,a);

   pred_NAA(m,a)=NAA(m,a);
   //E: a=0 means age 1;

   for(int a=1; a<nages; a++) {

      if(a!=(nages-1)) {
         Type SumP=zero;
         for(int Lind=0; Lind<nlengths; Lind++) {
            p(Lind)=zero;
            for(int xind=0; xind<nlengths; xind++) {
               p(Lind)+=f_total(a-1,xind,m-1)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a);
            };
            SumP+=p(Lind);
         };

         for(int Lind=0; Lind<nlengths; Lind++) {
            f_total(a,Lind,m)=p(Lind)/SumP;
            for(int xind=0; xind<nlengths; xind++) {
              NL(m,Lind,a)+=NL(m-1,xind,a-1)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a);
            };
            pred_NAA(m,a) += NL(m,Lind,a);

            SpawnersL(m,Lind,a)=NL(m,Lind,a)*pred_Maturation(m+5,Lind)*ratio_female*exp(-mort_frac*Z_tx(m,Lind));
            SpawnerBiomassL(m,Lind,a)=SpawnersL(m,Lind,a)*pred_Wt(Lind);
            Spawners(m,a)+=SpawnersL(m,Lind,a);
            SpawnerBiomass(m,a)+=SpawnerBiomassL(m,Lind,a);
         };

         NAA(m,a)=pred_NAA(m,a);
      }
      else if(a==(nages-1))  {  //for the last age plus group, A
         //S: Part 1 for making f_total(A,xind,m);
         Type SumP=zero;
         for(int Lind=0; Lind<nlengths; Lind++) {
            p(Lind)=zero;
            for(int xind=0; xind<nlengths; xind++) {
               p(Lind)+=f_total(a-1,xind,m-1)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a);
            };
            SumP+=p(Lind);
         };

         for(int Lind=0; Lind<nlengths; Lind++)
            f_total(a,Lind,m)=p(Lind)/SumP;
         //E: Part 1 for making f_total(A,xind,m);

         for(int Lind=0; Lind<nlengths; Lind++) {
            p_plus(Lind)=zero;
            for(int xind=0; xind<nlengths; xind++) {
               p_plus(Lind)+=f_total(a,xind,m-1)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a); //a means A
            };
         };

         for(int Lind=0; Lind<nlengths; Lind++) {
           for(int xind=0; xind<nlengths; xind++) {
             NL(m,Lind,a)+=NL(m-1,xind,a-1)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a) + NL(m-1,xind,a)*ExpZ_tx(m-1,xind)*pp(Lind,xind,a+1);
           };
            pred_NAA(m,a) += NL(m,Lind,a);

            SpawnersL(m,Lind,a)=NL(m,Lind,a)*pred_Maturation(m+5,Lind)*ratio_female*exp(-mort_frac*Z_tx(m,Lind));
            SpawnerBiomassL(m,Lind,a)=SpawnersL(m,Lind,a)*pred_Wt(Lind);
            Spawners(m,a)+=SpawnersL(m,Lind,a);
            SpawnerBiomass(m,a)+=SpawnerBiomassL(m,Lind,a);
         };

         NAA(m,a)=pred_NAA(m,a);
      };
      SSB_y(m)+=SpawnerBiomass(m,a);
   }; //age a

  recruits_pred(m)=(Type(4.0)*h*SSB_y(m)*R0)/(R0*SPR_0(m)*(Type(1.0)-h)+SSB_y(m)*(Type(5.0)*h-Type(1.0)));
       //Recall that time index m is different between SSB_y and recruits_pred;
 }; //m

 Type aver_SPR_0=SPR_0.sum()/nyrs;

 SR_alpha=Type(4.0)*h*R0/((Type(5.0)*h)-Type(1.0));
 SR_beta=R0*aver_SPR_0*(Type(1.0)-h)/(Type(5.0)*h-Type(1.0));
 SSB0=aver_SPR_0*R0;

 //catch, yield, and biomass
 for(int m=0;m<nyrs;m++) {
    for(int a=0;a<nages;a++) {
       for(int xind=0;xind<nlengths;xind++) {
          CNum=NL(m,xind,a)*(F_tx(m,xind)/Z_tx(m,xind))*(one - ExpZ_tx(m,xind));
          CWt=CNum*pred_Wt(xind);              //in kg
          Catch(m,xind)+=CNum;
          TCatch(m)+=CNum;
          Yieldhat(m)+=CWt;
          Yield3D(m,xind,a) = CWt;
          BL(m,xind,a)=NL(m,xind,a)*pred_Wt(xind);
          BDY(m,xind,a)=0.5*(BL(m,xind,a)+(BL(m,xind,a)-Yield3D(m,xind,a)));
          BAA(m,a)+=NL(m,xind,a)*pred_Wt(xind);
          B(m)+=NL(m,xind,a)*pred_Wt(xind);
       };
    };
 };

 //For predicted cpue; //The cpue data for the chub mackerel fish were from the LPS fishery;
 Type q = q_lower+(q_upper-q_lower)/(1+exp(-logit_q_domain));
 for(int xind=0; xind<nlengths; xind++){
    QL(xind) = q * select_length(xind);
 };

 for(int m=0;m<nyrs;m++)
    for(int a=0;a<nages;a++)
       for(int xind=0;xind<nlengths;xind++) {
          predcpue_3d(m,xind,a)=BDY(m,xind,a)*QL(xind);
          predcpue_ya(m,a)+=predcpue_3d(m,xind,a);
       };
 predcpue=predcpue_ya.rowwise().sum();
 predcpue=predcpue/Type(1000);

 //====================================================================================
 //====================================================================================
 //The objective functions
 vector<Type> nll(9);     //elements of the objective funtion, which is the negative loglikelihood;
 nll.setZero();

 Type nll0=zero, nll1=zero, nll2=zero, nll3=zero, nll4=zero, nll5=zero, nll6=zero, nll7=zero, nll8=zero;

 //length-composition data
 matrix<Type> freq_out(nyrs, nlengths);
 matrix<Type> freq_obs(nyrs, nlengths);
 matrix<Type> freq_pred(nyrs, nlengths);
 freq_out.setZero();             //filled only when lengthcomp_code = 0
 freq_obs.setZero();
 freq_pred.setZero();

 if(lengthcomp_code==0)  {  //multinomial
   for(int m=0;m<nyrs;m++) {
     vector<Type> prop_obs = data_length_freq.row(m)/data_length_freq.row(m).sum();
     vector<Type> prop_pred = Catch.row(m)/Catch.row(m).sum();
     vector<Type> freq=prop_obs*SS_length(m);

     freq_out.row(m) = freq;
     freq_obs.row(m) = prop_obs;
     freq_pred.row(m) = prop_pred;

     nll(0)-= dmultinom(freq, prop_pred, true);

     Type temsum1=zero;
     Type temsum2=zero;
     for(int il=0; il<nlengths; il++) {
        temsum1 += prop_pred(il)*(1-prop_pred(il));
        temsum2 += square(prop_obs(il) - prop_pred (il) );
     };
     Neff_lengthcomp(m)=temsum1/temsum2;
   };
 }
 else {  //Dirichlet-multinomial
   for(int m=0;m<nyrs;m++)   {
     vector<Type> prop_obs = data_length_freq.row(m)/data_length_freq.row(m).sum();
     vector<Type> prop_pred = Catch.row(m)/Catch.row(m).sum();

     nll(0)-=logDiriMultinom_f(m, nlengths, SS_length(m), theta, prop_obs, prop_pred);

     Neff_lengthcomp(m)=(one+theta*SS_length(m))/(one+theta);
     dispersion_lengthcomp(m)=SS_length(m)*theta;
   };
 };
 nll(0)=lambda(0)*nll(0);
 nll0=nll(0);

 //lognormal for yield data (traditional way)
 Type sig2_yield =log(square(CV_yield)+one  );  //yield~lognormal
 Type sig_yield=sqrt(sig2_yield);
 for(int m=0;m<nyrs;m++)
    nll(1)-= dnorm(log(yield(m)), log(Yieldhat(m)/Type(1000)), sig_yield, true);
 nll(1)=lambda(1)*nll(1);
 nll1=nll(1);

 //lognormal for cpue data
 //log(cpue) ~ normal(log(q*Bt), sig2_logcpue);
 for(int m=0;m<nyrs;m++)
    nll(2)-= dnorm(log(cpue(m)), log(predcpue(m)), sig_cpue, true);
 nll(2)=lambda(2)*nll(2);
 nll2=nll(2);

 //process of recruits as random effects
 Type sig_logRec=exp(log_sig_logRec);
 nll(3)-=dnorm(logRec(0),log(NAA(0,0)), sig_logRec,true);
 for(int m=1;m<nyrs;m++)
     nll(3)-=dnorm(logRec(m), log(recruits_pred(m-1)), sig_logRec,true);
 nll(3)=lambda(3)*nll(3);
 nll3=nll(3);

 //When fishing effort is missing;
 //deviataions around the fishing mortality;
 Type sig_logF=exp(log_sig_logF);
 nll(4)-=dnorm(logFt(0), logF1, sig_logF, true);
 for(int t=1; t<nyrs; t++)
    nll(4)-=dnorm(logFt(t), logFt(t-1), sig_logF, true);
 nll(4)=lambda(4)*nll(4);
 nll4=nll(4);

 //Informative prior for logit_h; //logit_h ~ normal
 Type h_prior=musig_logit_h(0);
 Type h_logit_sd=musig_logit_h(1);
 Type mu_logit = log(((h_prior-Type(0.2001))/Type(0.7999)) / (Type(1.0) - (h_prior-Type(0.2001))/Type(0.7999)));
 nll(5)-= dnorm(logit_h, mu_logit, h_logit_sd, true);
 nll5=nll(5);

 //Informative MVN prior for common maturation parameters
 // theta_mat = (b0_mat, log_b1_mat)
 vector<Type> dev_mat(2);
 dev_mat = theta_mat - mu_mat;

 density::MVNORM_t<Type> nll_mat(V_mat);
 nll(6) += nll_mat(dev_mat);

 nll6=nll(6);

 // Informative MVN prior for centered LW parameters
 // theta_LW = (alpha_c_LW, beta_LW)
 // The density is evaluated on theta_LW so the original MVN prior,
 // including its normalizing constant, is unchanged by the reparameterization.
 vector<Type> dev_LW(2);
 dev_LW = theta_LW - mu_LW;

 density::MVNORM_t<Type> nll_LW(V_LW);
 nll(7) += nll_LW(dev_LW);

 nll7=nll(7);

 //Informative prior for sig2_cpue; //sig2_cpue ~ inverse gamma
 Type sig2_cpue=square(sig_cpue);
 Type prior_mode_sigI2=modeCV_sigI2(0);
 Type prior_CV_sigI2=modeCV_sigI2(1);
 Type alpha_sigI2 = (1.0/square(prior_CV_sigI2) )+2.0;
 Type beta_sigI2 = prior_mode_sigI2*(alpha_sigI2+1);
 nll(8)-= alpha_sigI2*log(beta_sigI2)-lgamma(alpha_sigI2)-(alpha_sigI2+1.0)*log(sig2_cpue)-beta_sigI2/sig2_cpue;
 nll8=nll(8);

 Type jnll=nll.sum();

 //REPORT
 REPORT(nll0);
 REPORT(nll1);
 REPORT(nll2);
 REPORT(nll3);
 REPORT(nll4);
 REPORT(nll5);
 REPORT(nll6);
 REPORT(nll7);
 REPORT(nll8);

 REPORT(jnll);
 REPORT(SR_alpha);
 REPORT(SR_beta);
 REPORT(SSB_y);
 REPORT(recruits_pred);
 REPORT(logRec);
 REPORT(predcpue);
 REPORT(Catch);
 REPORT(Yieldhat);
 REPORT(NAA);
 REPORT(BAA);
 REPORT(B);
 REPORT(Spawners);
 REPORT(SpawnerBiomass);
 REPORT(NL);
 REPORT(QL);
 REPORT(Mu);
 REPORT(f_total);
 REPORT(pp);
 REPORT(M_tx);
 REPORT(Ft);
 REPORT(dispersion_lengthcomp);
 REPORT(Neff_lengthcomp);
 REPORT(freq_out);
 REPORT(freq_obs);
 REPORT(freq_pred);
 REPORT(Rho);
 REPORT(sig2_lengths_r);
 REPORT(SS);
 REPORT(log_sig_logRec);
 REPORT(log_sig_logF);
 REPORT(logit_q_domain);
 REPORT(q);
 REPORT(SSB0);
 REPORT(pred_Wt);
 REPORT(pred_Maturation);
 REPORT(SPR_0);
 REPORT(kappa);
 REPORT(log_sig_L);
 REPORT(logR0);
 REPORT(logtheta);
 REPORT(logN1_par);
 REPORT(logF1);
 REPORT(b0_mat);
 REPORT(log_b1_mat);
 REPORT(logit_h);
 REPORT(h);
 REPORT(sig_yield);
 REPORT(sig_cpue);
 REPORT(p_ref0);
 REPORT(z_LW);
 REPORT(theta_LW);
 REPORT(theta_mat);
 REPORT(alpha_c_LW);
 REPORT(log_alpha_LW);
 REPORT(alpha_LW);
 REPORT(beta_LW);
 REPORT(select_length);
 REPORT(logit_L05);
 REPORT(log_L95);
 REPORT(L05);
 REPORT(L95);

 ADREPORT(M_tx);
 ADREPORT(Ft);
 ADREPORT(Yieldhat);
 ADREPORT(predcpue);
 ADREPORT(SSB_y);
 ADREPORT(logRec);
 ADREPORT(Rec);
 ADREPORT(q);
 ADREPORT(kappa);
 ADREPORT(R0);
 ADREPORT(theta);
 ADREPORT(sig_logRec);
 ADREPORT(sig_logF);
 ADREPORT(sig_L);
 ADREPORT(N1_par);
 ADREPORT(F1);
 ADREPORT(b0_mat);
 ADREPORT(b1_mat);
 ADREPORT(sig_yield);
 ADREPORT(sig_cpue);
 ADREPORT(h);
 ADREPORT(alpha_c_LW);
 ADREPORT(log_alpha_LW);
 ADREPORT(alpha_LW);
 ADREPORT(beta_LW);
 ADREPORT(L05);
 ADREPORT(L95);

 // ========================================================================================
 // ========================================================================================
 /////////////////////////////////////// YPR & SPR /////////////////////////////////////////

 array<Type> p_ref(nages,nlengths,indnum_F);
 p_ref.setZero();
 array<Type> Zref(nyrs,indnum_F,nlengths);
 Zref.setZero();
 array<Type> ExpZ_ref(nyrs,indnum_F,nlengths);
 ExpZ_ref.setZero();

 for(int y=0; y<nyrs; y++){
   for(int ind_F=0; ind_F<indnum_F; ind_F++){
     for(int xind=0; xind<nlengths; xind++){
       Zref(y,ind_F,xind)=F_input(ind_F) * select_length(xind) + M_tx(y,xind);
       ExpZ_ref(y,ind_F,xind) = exp(-Zref(y,ind_F,xind));
     };
   };
 };

 // p_ref: survival and growth from the cell at age 1 to the last age class along one cohort
 //        that enters at age 1 in year T-5 (index nyrs-6) and reaches the plus group
 //        in the terminal year T, under the equilibrium assumption
 for(int ind_F=0;ind_F<indnum_F;ind_F++){
   for(int Lind=0; Lind<nlengths; Lind++) {
    p_ref(0,Lind,ind_F) = f_total(0,Lind,nyrs-6); // T-5 year;
   };
 };

 int y0 = nyrs - nages;

 for(int ind_F=0; ind_F<indnum_F; ind_F++){
   for(int iage=1; iage<nages; iage++) {

     int y_use = y0 + (iage - 1);   //year used for the transition from age iage-1 to age iage

     for(int Lind=0; Lind<nlengths; Lind++) {
       p_ref(iage,Lind,ind_F) = zero;

       for(int xind=0; xind<nlengths; xind++) {
         p_ref(iage,Lind,ind_F) += p_ref(iage-1,xind,ind_F) * ExpZ_ref(y_use, ind_F, xind) *pp(Lind, xind, iage);
       };
     };
   };
 };

 for(int ind_F=0; ind_F<indnum_F; ind_F++){
   for(int Lind=0; Lind<nlengths; Lind++){
     p_ref(nages-1,Lind,ind_F)=p_ref(nages-1,Lind,ind_F)/(one-ExpZ_ref(nyrs-1,ind_F,Lind));
   };
 };

 //YPR; note: the terms below are written out for nages = 6
 matrix<Type> YPR_mat(indnum_F,nlengths);
 vector<Type> YPR(indnum_F);

 for(int ind_F=0;ind_F<indnum_F;ind_F++){
   for(int Lind=0;Lind<nlengths;Lind++){
      YPR_mat(ind_F,Lind)=p_ref(0,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-6,ind_F,Lind))*(one-exp(-Zref(nyrs-6,ind_F,Lind)))+
                          p_ref(1,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-5,ind_F,Lind))*(one-exp(-Zref(nyrs-5,ind_F,Lind)))+
                          p_ref(2,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-4,ind_F,Lind))*(one-exp(-Zref(nyrs-4,ind_F,Lind)))+
                          p_ref(3,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-3,ind_F,Lind))*(one-exp(-Zref(nyrs-3,ind_F,Lind)))+
                          p_ref(4,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-2,ind_F,Lind))*(one-exp(-Zref(nyrs-2,ind_F,Lind)))+
                          p_ref(5,Lind,ind_F)*pred_Wt(Lind)*(F_input(ind_F)*select_length(Lind)/Zref(nyrs-1,ind_F,Lind))*(one-exp(-Zref(nyrs-1,ind_F,Lind)));
   };
 };

 YPR=YPR_mat.rowwise().sum();

 //SPR; note: the terms below are written out for nages = 6
 matrix<Type> SPR_T_matrix(indnum_F,nlengths);
 SPR_T_matrix.setZero();
 vector<Type> SPR_T(indnum_F);
 SPR_T.setZero();

 vector<Type> spawnpotenratio(indnum_F);  //spawning potential ratio = SPR_T/SPR0
 spawnpotenratio.setZero();

 for(int ind_F=0;ind_F<indnum_F;ind_F++){
   for(int Lind=0;Lind<nlengths;Lind++){
      SPR_T_matrix(ind_F,Lind)=p_ref(0,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs-1,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-6,ind_F,Lind))+
                               p_ref(1,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-5,ind_F,Lind))+
                               p_ref(2,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs+1,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-4,ind_F,Lind))+
                               p_ref(3,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs+2,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-3,ind_F,Lind))+
                               p_ref(4,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs+3,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-2,ind_F,Lind))+
                               p_ref(5,Lind,ind_F)*pred_Wt(Lind)*pred_Maturation(nyrs+4,Lind)*ratio_female*exp(-mort_frac*Zref(nyrs-1,ind_F,Lind));
   };
 };

 SPR_T=SPR_T_matrix.rowwise().sum();   //SPR at each F in F_input

 spawnpotenratio=SPR_T/SPR_0(nyrs-1);

 //equilibrium SSB, recruitment, and yield at each F; MSY
 vector<Type> SSB_F(indnum_F);
 SSB_F.setZero();
 vector<Type> Rec_F(indnum_F);
 Rec_F.setZero();
 vector<Type> Yield_F(indnum_F);
 Yield_F.setZero();
 Type MSY;

 SSB_F=SR_alpha*SPR_T-SR_beta;
 Rec_F=SSB_F/SPR_T;

 Yield_F=YPR*Rec_F; //yield;
 MSY=max(Yield_F);  //msy

 //REPORT
 REPORT(YPR);
 REPORT(spawnpotenratio);
 REPORT(SPR_T);
 REPORT(Yield_F);
 REPORT(MSY);
 REPORT(Rec_F);
 REPORT(SSB_F);
 //
 return jnll;
 }
'

#
write(sbmack, file="sbmack_nonTSR_centeredLW.cpp");
compile("sbmack_nonTSR_centeredLW.cpp");
dyn.load(dynlib("sbmack_nonTSR_centeredLW"));
