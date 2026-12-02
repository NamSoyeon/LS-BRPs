#M_v2
#log_q
#estimate mat params
source(file="data_importv2_centeredLW.R")
tic <- Sys.time()

#####################################################################
# Settings
#####################################################################
N1_code=1;          #how to treat N_{0,a}s; #0 = deviations; #1 = equilibrium

lengthcomp_code=1;  #0 = multinomial; 1 = Dirichlet-multinomial
M_scenario_code=0;  #0 = constant M; 1 = Then et al. M; 2 = Charnov et al. M
bounds_q=c(exp(-20.0), exp(-7));
modeCV_sigI2=c(0.0001, 10)      #inverse gamma prior for sig2_cpue: (mode, CV)
log_L95_init=log(37.18)         #32.94, 35.06, 37.18
nages=6;                        #number of age classes
mort_frac=4/12;                 #fraction of the year elapsed before spawning
CV_length_r=0.1;                #CV of lengths at age 1

#bounds of the four parameters in the dome-shape selectivity
bounds_domeinf1=c(5.0, 35.0);
bounds_domeinf2=c(35.0, 55.0);
bounds_domeg1=c(0.1, 10.0);
bounds_domeg2=c(0.1, 10.0);

select_dome_estimates =c(1.392, 5.349, 0.355, 0.661);  #estimates of four parameters in the dome-selectivity; JW's study

select_doublelogistic_pars_values=c(0.45, 27.5, 1.0, 0.4, 55, 0.0);
#slope alpha1, inflection beta1, omega 1,
#slope alpha2, inflection beta2, omega 2

N0s.f=function(nages=6) {
  if(nages==6)
    N0s=c(1.0e+06, 450000, 177000, 44000, 37000, 1000)*1000
  else if(nages==7)
    N0s=c(1.0e+06,  450000, 177000, 44000, 37000, 1000, 500)*1000
  else if(nages==19)
    N0s=c(1.0e+06,  450000, 177000, 44000, 37000, 1000, 500, 1,1,1,1,1,1,1,1,1,1,1,1)*1000;
  return(N0s);
};

N0s=N0s.f(nages=nages);

N1.code.v5.f=function(N1_code=0, nages=nages,
                      val_logN1_par_low=log(1.0e-5), val_logN1_par_up=log(5.0),
                      logN01=log(500.0E+06),
                      val_logN01_low =log(1.0e+05), val_logN01_up=log(1.0e+15) ) {
  if(N1_code==0)  {
    logN1_par=rep(log(1.0),nages);
    logN1_par_low=rep(val_logN1_par_low, nages);
    logN1_par_up=rep(val_logN1_par_up, nages);
  }
  else if(N1_code==1) {
    logN1_par=c(logN01);
    logN1_par_low=c(val_logN01_low);
    logN1_par_up=c(val_logN01_up);
  };
  return(list(N1_code=N1_code, logN1_par=logN1_par, logN1_par_low=logN1_par_low, logN1_par_up=logN1_par_up));
};

logN1_par_f_output = N1.code.v5.f(N1_code=N1_code, nages=nages);
logN1_par = logN1_par_f_output$logN1_par;
logN1_par_low =logN1_par_f_output$logN1_par_low;
logN1_par_up =logN1_par_f_output$logN1_par_up;

#logtheta for the Dirichlet-Multinomial likelihood
logtheta=log(0.01);

musig_logit_h=c(0.6,1.5)        #prior for steepness: (h at the prior center, SD of logit_h)

F_input=seq(0.0, 3.0, by=0.01); #F values for YPR and SPR
data_total_freq_annual<-rowSums(data_length_freq_annual)

bounds_L05 <- c(2, 29)          #5% selectivity length range
L05_init <- 23

logit_from_bounds <- function(val, lower, upper){
  log((val - lower) / (upper - val))
}

logit_L05_init <- logit_from_bounds(L05_init, bounds_L05[1], bounds_L05[2])

# Standardized LW parameterization
# chol(V_LW) in R is upper triangular; transpose it to obtain L_LW
# such that V_LW = L_LW %*% t(L_LW).
L_LW <- t(chol(V_LW))

# theta_LW is reconstructed in C++ as theta_LW = mu_LW + L_LW %*% z_LW,
# so z_LW = 0 gives theta_LW = mu_LW.
z_LW_lower <- c(-10.0, -10.0)
z_LW_upper <- c( 10.0,  10.0)

#####################################################################
# Data, initial values, and model object
#####################################################################
data <- list(
  "lengthcomp_code"=lengthcomp_code,
  "M_scenario_code"=M_scenario_code,

  "mort_frac"=mort_frac,
  "nages"=nages,
  "F_input"=F_input,
  "N0s"=N0s,
  "data_yieldcpue"=data_yieldcpue_mackerel,
  "CV_length_r"=CV_length_r,
  "x"=bin,
  "data_length_freq"=data_length_freq_annual,
  "SS_length"=data_total_freq_annual,
  "bounds_q"=bounds_q,
  "bounds_domeinf1"=bounds_domeinf1,
  "bounds_domeinf2"=bounds_domeinf2,
  "bounds_domeg1"=bounds_domeg1,
  "bounds_domeg2"=bounds_domeg2,

  "mu_LW" = mu_LW,
  "V_LW"  = V_LW,
  "L_LW"  = L_LW,
  "mean_logL_LW" = mean_logL_LW,
  "mu_mat" = mu_mat,
  "V_mat"  = V_mat,

  "ratio_female"=ratio_female,
  "CV_yield"=c(0.05),
  "modeCV_sigI2"=modeCV_sigI2,
  "musig_logit_h"=musig_logit_h,
  "lambda"=c(1,1,1,1,1,1,1,1),
  "bounds_L05"=bounds_L05,
  "select_dome_estimates"=select_dome_estimates,
  "select_doublelogistic_pars_values"=select_doublelogistic_pars_values
)

initial_values <- list(
  "mu_lengths_r"   = 23.8,
  "logN1_par"      = logN1_par,
  "logR0"          = 23.0,
  "logit_h"        = 0.8,
  "logRec"         = rep(22.0, nyrs),
  "log_sig_logRec" = log(0.2),
  "logF1"          = log(0.2),
  "logFt"          = rep(log(0.2), nyrs),
  "log_sig_logF"   = log(0.2),
  "logit_L05"      = c(logit_L05_init),
  "log_L95"        = log_L95_init,
  "log_sig_cpue"   = log(0.1),
  "logit_q_domain" = 0.5,
  "logLinf"        = log(39.3),
  "log_kappa"      = log(0.9),
  "log_sig_L"      = log(0.99),
  "logM"           = log(0.53),
  "z_LW"           = c(0, 0),       # standardized LW parameters; theta_LW = mu_LW + L_LW %*% z_LW
  "theta_mat"      = mu_mat,
  "logtheta"       = logtheta
)

length_based=MakeADFun(data=data,
                       parameters=initial_values,
                       DLL="sbmack_nonTSR_centeredLW",

                       random=c(
                         "logRec",
                         "logFt"
                       ),

                       map=list(
                         "mu_lengths_r"=factor(NA),
                         "logM"=factor(NA),
                         "logLinf"=factor(NA),
                         "log_L95"=factor(NA)
                       ),

                       silent=T
);

# set bounds
Low_bound <- list(
  "logN1_par"       = logN1_par_low,
  "logR0"           = log(1e6),

  "logit_h"         = c(-5.0),
  "log_sig_logRec"  = log(1.0e-5),

  "logF1"           = log(0.01),
  "log_sig_logF"    = log(0.00001),

  "log_sig_cpue"    = log(0.00001),

  # z_LW is on a standardized (approximately SD-unit) scale.
  # Wide ±10 bounds are used as numerical safeguards; under the MVN prior,
  # reaching these bounds would already be extremely unlikely.
  "z_LW"            = z_LW_lower,
  "theta_mat"       = c(-30, log(0.001)),

  "logit_q_domain"  = c(-10.0),

  "log_kappa"       = log(0.1),
  "log_sig_L"       = log(0.001),

  "logit_L05"       = c(-10),

  "logtheta"        = log(0.0001)
)

Up_bound <- list(
  "logN1_par"       = logN1_par_up,
  "logR0"           = log(1.0e+20),

  "logit_h"         = c(9.0),
  "log_sig_logRec"  = log(10.0),

  "logF1"           = log(5.0),
  "log_sig_logF"    = log(10.0),

  "log_sig_cpue"    = log(20.0),

  "z_LW"            = z_LW_upper,
  "theta_mat"       = c(5, log(5)),

  "logit_q_domain"  = c(50.0),

  "log_kappa"       = log(3.0),
  "log_sig_L"       = log(5.0),

  "logit_L05"       = c(10),

  "logtheta"        = log(100.0)
)

lower_vec <- rep(-Inf, length(length_based$par))
upper_vec <- rep( Inf, length(length_based$par))

names(lower_vec) <- names(length_based$par)
names(upper_vec) <- names(length_based$par)

for(nm in names(Low_bound)){
  idx <- which(names(length_based$par) == nm)
  if(length(idx) > 0){
    lower_vec[idx] <- Low_bound[[nm]]
  }
}

for(nm in names(Up_bound)){
  idx <- which(names(length_based$par) == nm)
  if(length(idx) > 0){
    upper_vec[idx] <- Up_bound[[nm]]
  }
}

#####################################################################
# Fit
#####################################################################
fit <- nlminb(length_based$par, length_based$fn, length_based$gr,
              upper = upper_vec, lower = lower_vec,
              control = list(eval.max = 10000, iter.max = 10000))
fit

reports=length_based$report();

# Centered LW diagnostics
reports$z_LW
reports$theta_LW
reports$alpha_c_LW
reports$log_alpha_LW
reports$alpha_LW
reports$beta_LW

sdrep<-sdreport(obj=length_based);
sdrep;

reports=length_based$report();

elapsed_sec <- as.numeric(difftime(Sys.time(), tic, units = "secs"))
elapsed_sec

estimates=data.frame(
  "params"=names(sdrep$value),
  "estimates"=sdrep$value,
  "sd"=sdrep$sd
)

estimates

#convergence diagnostics
TrueOrFalse_Hessian= sdrep$pdHess;
TrueOrFalse_Hessian;

max.abs.grad=max(abs( sdrep$gradient.fixed)); #maximum of the absolute values of all gradients;
max.abs.grad;

#AIC
k   <- length(fit$par)            # 고정효과 + 분산/하이퍼파라미터만 카운트
AIC <- 2 * fit$objective + 2 * k
AIC

#effective sample size for the length composition data
ESS=reports$Neff_lengthcomp
harmonic_mean <- function(x) {
  length(x) / sum(1 / x)
}
harmonic_mean(ESS)

#negative log-likelihood components
reports$jnll;
sapply(paste0("nll", 0:8), function(nm) reports[[nm]]);

#estimated and derived quantities
reports$select_length;

reports$dispersion_lengthcomp;
reports$Neff_lengthcomp;

reports$NAA;
reports$NAA/1.0e+6;

reports$Catch;

reports$BAA;
reports$B;
reports$SpawnerBiomass;
reports$Spawners;

reports$M_tx;
reports$Ft;

reports$SSB_y;
reports$recruits_pred;
reports$logRec;
reports$SR_alpha;
reports$SR_beta;

#####################################################################
# Selectivity, M, and F
#####################################################################
plot(x, reports$select_length,
     type = "l",
     ylab = "Selectivity",
     ylim = c(0.0, 1.0),
     xlab = "Length",
     lwd = 2)

par(mfcol=c(2,1), mar=c(5,5,1,1))
plot(x, reports$M_tx[1,], type='l', ylab="M", ylim=c(0.0, 1.0), xlab="Length");
for(t in 2:nyrs)
  lines(x, reports$M_tx[t,], lty=t);

plot(year_t, reports$Ft, type="l", ylab="Ft");

#####################################################################
# Reference points (calculated from the YPR and SPR curves)
#####################################################################
YPR_matrix=cbind(F_input, reports$YPR)
Yield_matrix=cbind(F_input, reports$Yield_F)
SSB_F=reports$SSB_F
SSBmsy=SSB_F[which.max(reports$Yield_F)]
spr_table=matrix(c(F_input, reports$spawnpotenratio, SSB_F, reports$YPR), ncol=4)
spr_table
SPR40=which.min(abs(spr_table[, 2] - 0.4))
SPR35=which.min(abs(spr_table[, 2] - 0.35))
SPR30=which.min(abs(spr_table[, 2] - 0.3))
SPR20=which.min(abs(spr_table[, 2] - 0.2))
spr_table[SPR40,]
F40=spr_table[SPR40,1]
Y40=reports$Yield_F[SPR40]

#####################################################################
# Goodness of fit: yield and cpue
#####################################################################
Yieldhat=reports$Yieldhat;
All_Yield=data_yieldcpue_mackerel[,"All_yield"];

predcpue=reports$predcpue;
LPS_cpue=data_yieldcpue_mackerel[,"LPS_cpue"];

par(mfrow=c(2,1), mar=c(1, 5, 1, 1), oma=c(3.5,1,1,1));
plot(year_t, All_Yield/10^5,  ylim=c(0.5, 2.3),
     xlab="Year", ylab=expression(paste("Yield (x ", 10^5, " MT) ")),
     cex.lab=1.5, cex.axis=1.5, cex.main=2.0, xaxt="n")
axis(side = 1, labels = FALSE, tick = TRUE)
lines(year_t, Yieldhat/10^3/10^5, col="red")

#MSY and yield at F40%
abline(h=reports$MSY/10^3/10^5, col="red", lty=2, lwd=3);
abline(h=Y40/10^3/10^5, col="blue")

plot(year_t, LPS_cpue, xlab="Year", ylab="CPUE (MT/haul)", ylim=c(10, 40), cex.lab=1.5,
     cex.axis=1.5, cex.main=2.0)
lines(year_t, predcpue, col="red")
mtext("Year", side = 3, line = -19, adj = 0.5, cex = 1.5)

#####################################################################
# Goodness of fit: length frequency (prop_obs vs prop_pred)
#####################################################################
neff=reports$Neff_lengthcomp;
Catch_hat=reports$Catch
length_comp_pred<-matrix(data=NA, nrow=nyrs, ncol=nlengths);
length_comp_obs<-matrix(data=NA, nrow=nyrs, ncol=nlengths);

for(i in 1:nyrs) {
  length_comp_pred[i,]=(Catch_hat[i,]/sum(Catch_hat[i,]))*neff[i];
  length_comp_obs[i,]= (data_length_freq_annual[i,]/sum(data_length_freq_annual[i,]))*neff[i];
};

cexx=1.5;
par(mfrow=c(3,3), oma=c(0,0,0,0), mar=c(2, 2, 1.5, 1), cex=cexx)

for(i in 1:nyrs) {   #9 panels per page
  plot(x, length_comp_obs[i,], type="h", ylim=c(0,neff[i]/9), main=year_t[i]);
  lines(x, length_comp_pred[i,], col='red');
};

#####################################################################
# YPR, yield, and SPR curves
#####################################################################
png(filename = "YPR_Yield_SPR.png", width = 180, height = 240,
    units = "mm", res = 1000, bg = "white")

par(mfrow=c(3,1), mar=c(1,8,1,1), oma=c(6.5,0,1,1), mgp=c(5,1,0))

# YPR
plot(F_input, reports$YPR, type="l", ylab="YPR", xlab="",
     cex.lab=2.5, cex.axis=2, xaxt="n", lwd=3, las=1)
axis(side=1, labels=FALSE, tick=TRUE)
legend("topleft", legend="(a)", bty="n", cex=2, text.font=2,
       inset=c(-0.04,0), xpd=TRUE)

# Yield
plot(F_input, reports$Yield_F/10^8, type="l",
     ylab=expression(paste("Yield (", "\u00D7", " ", 10^5, " MT)")),
     xlab="", cex.lab=2.5, cex.axis=2, xaxt="n", lwd=3, las=1)
axis(side=1, labels=FALSE, tick=TRUE)
abline(v=F_input[which.max(reports$Yield_F)], lty=2, col="red", lwd=2)
abline(v=F40, lty=2, col="blue", lwd=2)
legend("topleft", legend="(b)", bty="n", cex=2, text.font=2,
       inset=c(-0.04,0), xpd=TRUE)

# SPR
plot(F_input, reports$spawnpotenratio, type="l", ylab="SPR",
     cex.lab=2.5, cex.axis=2, lwd=3, las=1, ylim=c(0,1))
abline(h=0.4, lty=2, lwd=2, col="green")
abline(v=F_input[which.min(abs(reports$spawnpotenratio-0.4))],
       lty=2, col="blue", lwd=2)
abline(v=F_input[which.max(reports$Yield_F)], lty=2, col="red", lwd=2)
legend("topright", legend="(c)", bty="n", cex=2, text.font=2)

mtext(expression("Fishing mortality (" * year^{-1} * ")"),
      side=3, line=-25, adj=0.5, cex=1.5)

dev.off()

#####################################################################
# Recruits and SSB
#####################################################################
par(mfrow=c(2,1), mar=c(1, 4.5, 1, 1), oma=c(3.5,1,1,1));

Rec=exp(reports$logRec)
SSB=reports$SSB_y
plot(year_t, Rec/10^9, type='l', ylab="Recruits (X 10^9 individuals)")
plot(year_t, SSB/10^5/10^3, type='l', ylab="SSB (X 10^5 MT)")

#####################################################################
# Inverse gamma prior for sig2_cpue
#####################################################################
library(invgamma)
alpha_sigo2_I=1/(modeCV_sigI2[2])^2+2
beta_sigo2_I=modeCV_sigI2[1]*(alpha_sigo2_I+1)
xx=seq(0.00001, 0.004 ,by=0.00001);
yy=dinvgamma(xx,alpha_sigo2_I,beta_sigo2_I)
plot(xx,yy,type='l')
