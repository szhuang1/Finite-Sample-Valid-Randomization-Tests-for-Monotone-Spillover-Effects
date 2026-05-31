#' use DGP calibrated to Sinclair et al. 2012 data 
#'   with a heterogeneous DGP: default `direct_pp`, `within_pp` and `p0_map`

rm(list = ls())
gc()


library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")
source("DGP_Sinclair.R") # the Sinclair DGP

#' re-define the `p0_map`
simulate_household_turnout_tau = function(
    hh_design,
    tau1 = 0, tau2 = 0, tau3 = 0,               # exposure effects: core_only / half / all vs control
    direct_pp = 0.044,                          # optional: treated person's turnout increase (pp)
    within_pp = 0.013,                          # optional: other members' increase in treated HH (pp)
    eps = 1e-6,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  # Baseline per-person turnout in pure control (Appendix Table A1, y000 row)
  # hh_type: hh3, hh2_noncore, hh2_core, hh1
  p0_map = c(
    hh3 = 0.2141,
    hh2_noncore = 0.2155,
    hh2_core = 0.2520,
    hh1 = 0.1642
  )
  # p0_map = c(
  #   hh3 = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
  #   hh2_noncore = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
  #   hh2_core = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
  #   hh1 = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4
  # )
  
  # Exposure effect mapping by zip_design
  tau_map = c(control = 0, core_only = tau1, half = tau2, all = tau3)
  
  # Fetch baseline p0 by household type
  p0 = as.numeric(p0_map[hh_design$hh_type])
  if (any(is.na(p0))) stop("Unknown hh_type found in hh_design.")
  
  # Household-level expected voting RATE under "control" saturation but same t1:
  # - if hh_treat=0: everyone has p0
  # - if hh_treat=1: one treated member has p0+direct_pp, others have p0+within_pp
  pT = p0 + direct_pp
  pS = p0 + within_pp
  
  # clamp individual probs
  clamp = function(x) pmin(1 - eps, pmax(eps, x))
  pT = clamp(pT); pS = clamp(pS); p0 = clamp(p0)
  
  s = hh_design$hh_size
  treat = hh_design$hh_treat
  
  # expected household voting rate before exposure
  p_hh_base = ifelse(
    treat == 0L,
    p0,
    (pT + (s - 1L) * pS) / s
  )
  
  # add exposure effect based on realized zip_design (t2)
  tau = as.numeric(tau_map[hh_design$zip_design])
  if (any(is.na(tau))) stop("Unknown zip_design found in hh_design.")
  
  p_hh = clamp(p_hh_base + tau)
  
  # simulate household vote count, then derive rate/any
  Y_count = rbinom(nrow(hh_design), size = s, prob = p_hh)
  
  out = hh_design
  out$p_hh   = p_hh
  out$Y_h_count = Y_count
  out$Y_h_rate  = Y_count / s
  out$Y_h_any   = as.integer(Y_count > 0L)
  
  out
}


############################# simulation params ################################
SEED = 2024
set.seed(SEED)

N_sims = 5000 # num simulations in a batch
  
paras = expand.grid("tau" = c(-0.1, -0.05, -0.02, -0.01, 0, 0.01, 0.02, 0.05, 0.1),
                    stringsAsFactors = F)

args = as.numeric(commandArgs(trailingOnly = TRUE)) # parallel for tau
nH = 4 # number of exposure levels / first-stage probs: 4 in Sinclair
tau = paras[args, "tau"]

cat(
  "START-----", 
  format(Sys.time(), "%b %d %X"), 
  "_SEED_", SEED,
  "_Nsims_", N_sims,
  "_nH_", nH,
  "_tau_", tau,
  "\n"
)

################################################################################

### outcome model to simulate from

Pi = rep(1 / nH, nH) # 1st stage trt prob
expset = c("control", "core_only", "half", "all") # 2nd stage prob and exposures
exp_contrasts_lists = cbind(expset[1:(nH-1)], expset[2:nH]) # monotone sub-hypotheses


library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)

num_rands = 2000


library(lmtest)
library(sandwich)
library(mvtnorm)


pvals_simu = foreach(isimu = 1:N_sims, 
                     .packages = c("dplyr", "lmtest", "sandwich", "mvtnorm"),
                     .errorhandling = "remove") %dopar% 
  {
    
    ############################## realized treatment and outcome
    tau1 = tau
    tau2 = tau * 1.2
    tau3 = tau * 1.5
    
    hhdat = draw_one_rep_hh_tau(tau1 = tau1, tau2 = tau2, tau3 = tau3,
                                direct_pp = 0.044, within_pp = 0.013,
                                seed_pop = SEED+isimu, seed_assign = SEED+isimu, seed_y = SEED+isimu)
    
    zipdat = hhdat %>% group_by(zip_id) %>% summarise(num_HH=n(), zip_trt=first(zip_design))
    # the cluster structure
    n_cs = zipdat %>% pull(num_HH)
    n_cs_presum = c(0, cumsum(n_cs))[seq_len(length(n_cs))] # length = #cls, 0-based starts
    
    # observed 1st stage
    Z_fs_trt = zipdat %>% pull(zip_trt) # one of "control", "core_only", "half", "all"
    Z_fs_trt_long = hhdat$zip_design
    
    # observed 2nd stage: trt id in each cls
    # Z_ss_trt = Map(function(n_c, mi) sample.int(n_c, mi), n_cs, W_obs_trt)
    
    
    ######################### randomization test ########################
    # which H0k the cluster is assigned to test
    #  note: only 2 sub-hypothesis: Y(0, "half") <= Y(0, "all") is not testable b/c no Y(0, "all")
    cls_to_H0k = sample(1: (nH-2), size=nrow(zipdat), replace=T)
    act_cls_trt = unlist(Map(function (k, fs_trt) fs_trt %in% exp_contrasts_lists[k,], cls_to_H0k, Z_fs_trt)) # cluster has desired #trt units.
    
    
    exp_rands_lists = c()
    Ysubs = c()
    num_acls = c() # number of active clusters
    num_afus = c() # number of afus
    for (i_Hypo in 1:(nH-2)) {
      act_cls = (cls_to_H0k == i_Hypo) & act_cls_trt # active clusters for H0k
      num_acls[i_Hypo] = sum(act_cls)
      
      hhdat_act = hhdat[hhdat$zip_id %in% zipdat$zip_id[act_cls], ]
      
      # sample AFUs in each clusters: sample n_c - n_c * w_{k+1} among all controls
      #  returns the id of AFUs in each cluster
      act_f_units = hhdat_act %>% group_by(zip_id) %>% group_map(
        function (gp, ...) {
          hh_ctl = gp$hh_id[gp$hh_treat==0]
          H0k_p1 = exp_contrasts_lists[i_Hypo, 2]
          obs_exp = first(gp$zip_design)
          core_id = gp$hh_id[gp$core_hh][1]
          
          # wobs = wk: use all controls as focals
          if (obs_exp == H0k_p1) {
            return (hh_ctl)
          }
          
          # otherwise wobs < wk
          if (H0k_p1 == "core_only") {
            return (setdiff(hh_ctl, core_id)) # all but core HH by design
          }
          if (H0k_p1 == "half") {
            return (sample_n(hh_ctl, ceiling(length(hh_ctl) / 2))) # n - floor(...)
          }
          if (H0k_p1 == "all") {
            return (c())
          }
        }
      )
      
      # find Y id of the AFU
      Ysubs[[i_Hypo]] = hhdat[unlist(act_f_units), "Y_h_rate"] # Y of the AFU
      num_afus[i_Hypo] = length(unlist(act_f_units))
      
      # sample randomization: a clustered sample s.t. w=k w.p. pi_k; w=k+1 w.p. pi_{k+1}
      exp_rands_H0k = sample(
        c(exp_contrasts_lists[i_Hypo, 1], exp_contrasts_lists[i_Hypo, 2]), 
        num_rands * num_acls[i_Hypo], 
        replace=TRUE, 
        prob=c(Pi[i_Hypo], Pi[i_Hypo+1])
      )
      exp_rands_H0k = cbind(
        Z_fs_trt[act_cls], # bind w/ observed exp
        matrix(exp_rands_H0k, nrow=num_acls[i_Hypo])
      )
      # store the full exps for all AFUs
      exp_rands_lists[[i_Hypo]] = exp_rands_H0k[rep.int(seq_len(num_acls[i_Hypo]), times=sapply(act_f_units, length)), , drop=F]
    }
  
    
    # conduct test
    pvals_DiM = c()
    pvals_logeps = c()
    pvals_logY = c()
    pvals_QiM = c()
    pvals_rs5 = c()
    pvals_rs20 = c()
    
    for (i_Hypo in 1:(nH-2)) {
      
      all_exps = exp_rands_lists[[i_Hypo]]
      all_exps = apply(all_exps, 2, function (col) {col %in% (exp_contrasts_lists[i_Hypo, 1])}) * 1 # binarize to 0/1
      Ysub = Ysubs[[i_Hypo]]
      
      pval_DiM = rtest(Ysub, all_exps, DiM)
      pvals_DiM = c(pvals_DiM, pval_DiM$pval)
      
      pval_QiM = rtest(Ysub, all_exps, QiM)
      pvals_QiM = c(pvals_QiM, pval_QiM$pval)
      
      # ignore the result of `pval_logY`: just a placeholder
      # pval_logY = rtest(log(Ysub), all_exps, DiM)
      pvals_logY = c(pvals_logY, pval_DiM$pval)
      
      pval_logYeps = rtest(log(Ysub + 1e-10), all_exps, DiM)
      pvals_logeps = c(pvals_logeps, pval_logYeps$pval)
      
      pval_rs5 = rtest_stephensum(Ysub, all_exps, s=5)
      pvals_rs5 = c(pvals_rs5, pval_rs5$pval)
      
      pval_rs20 = rtest_stephensum(Ysub, all_exps, s=20)
      pvals_rs20 = c(pvals_rs20, pval_rs20$pval)
    }
    
    
    ##################### regression based test ########################
    #' a max-t test of H0: beta_core >= 0, beta_half - beta_core >= 0
    hhdat$zip_design = factor(hhdat$zip_design, levels=c("control", "core_only", "half", "all"))
    nm = c("zip_designcore_only", "zip_designhalf")
    OLSfit = lm(Y_h_rate ~ hh_treat * zip_design, data=hhdat)
    Vmat = vcovHC(OLSfit, type = "HC0")[nm, nm, drop = FALSE]
    b = coef(OLSfit)[nm]
    
    # theta = (beta_core_only, beta_half - beta_core_only)
    A = matrix(c(1,0,
                -1,1), nrow = 2, byrow = TRUE)
    
    theta_hat = as.vector(A %*% b)
    Vtheta    = A %*% Vmat %*% t(A)
    se_theta  = sqrt(diag(Vtheta))
    
    t1 = (-theta_hat[1]) / se_theta[1]            # tests beta_core >= 0
    t2 = (-theta_hat[2]) / se_theta[2]            # tests beta_half - beta_core >= 0
    Tobs = max(t1, t2)                            # larger --> reject
    
    rho = Vtheta[1,2] / (se_theta[1] * se_theta[2])
    Sigma = matrix(c(1, rho, rho, 1), 2, 2)
    OLSpval = 1 - as.numeric(pmvnorm(upper = rep(Tobs, 2), sigma = Sigma))  # 1 - P(z1<=Tobs, z2<=Tobs))
    

    
    # return
    outpvals = list(pvals_DiM, pvals_logY, pvals_logeps, pvals_QiM, 
                    pvals_rs5, pvals_rs20,
                    as.numeric(table(cls_to_H0k)), # #EFU for each H0k
                    num_afus, # #AFU for each H0k
                    list(OLScoef=coef(OLSfit)), OLSpval, list(t1=t1, t2=t2, Tobs=Tobs))
  
    outpvals
    
  }



save(list = c("SEED", "N_sims", "tau", "pvals_simu"),
     file = paste0(
       "simout_multifocal_sinclair_new_defaultparams_defaultp0map",
       "_SEED_", SEED,
       "_Nsims_", N_sims,
       "_tau_", tau,
       "_outmod_mono",
       ".RData"
     ))


################################################################################
rm(list=ls())
gc()

library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)

####
SEED_h = 2024
N_sims_h = 5000 # num simulations in a batch
nH_h = 4 # number of exposure levels / first-stage probs: 4 in Sinclair
####

TEST_STAT_SELECT = c(1, 3, 5, 6)

tau_table_values = c(-0.1, -0.05, -0.02, -0.01, 0, 0.01, 0.02, 0.05, 0.1)
tau_grid = c(-0.05, -0.02, -0.01, 0, 0.01, 0.02, 0.05)
# tau_grid = tau_table_values

Stouffer_comb = function (pvs, w) {
  pvs = pmin(pvs, 1 - 1e-4)
  pvs = pmax(1e-4, pvs)
  tstat = sum(qnorm(pvs) * w) / sqrt(sum(w^2))
  pv_c = pnorm(tstat)
  pv_c
}


#################################################################################
ts_names = c("DiM", "logY", "logeps", "QiM", "rs5", "rs20", "eli_fu", "act_fu", "OLScoef", "OLSpval")

# all the 3 p-values for 6 test stats, #efu, and #afu
ts_pvals = vector("list", 8)
for (its in 1:8) {
  ts_pvals[[its]] = vector("list", length(tau_grid))
}

# OLS pval and coef
OLS_pval = vector("list", length(tau_grid))
OLS_coef = vector("list", length(tau_grid))

# FCT and Stouffer
ts_pvals_FCT = vector("list", 6)
ts_pvals_Stouffer = vector("list", 6) # only the first 6 are test stats


for (i_tau in 1:length(tau_grid)) {
  tau = tau_grid[i_tau]
  path = paste0(
    "simout_multifocal_sinclair_new_defaultparams_defaultp0map",
    "_SEED_", SEED_h,
    "_Nsims_", N_sims_h,
    "_tau_", tau,
    "_outmod_mono",
    ".RData"
  )
  if (!file.exists(path)) {
    cat("\ntau=", tau, "is missing\n")
    next
  }
  load(path)
  
  for (its in 1:8) {
    ts_pvals[[its]][[i_tau]] = lapply(pvals_simu, function (pv) {pv[[its]]})
  }
  OLS_pval[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[10]]})
  OLS_coef[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[9]]})
}


for (its in 1:6) {
  
  if (its == 2) {
    ts_pvals_FCT[[its]] = ts_pvals_FCT[[1]]
    ts_pvals_Stouffer[[its]] = ts_pvals_Stouffer[[1]]
    next
  }
  
  # FCT
  ts_pvals_FCT[[its]] = lapply(ts_pvals[[its]], function (pval_tau) {
    lapply(pval_tau, function (pvals) {
      Tstat = -2 * sum(log(pvals))
      1 - pchisq(Tstat, df = 2 * length(pvals))
      # length(pvals) * min(pvals)
    })
  })
  
  
  # Stouffer
  Stouffer_temp = vector("list", length(tau_grid))
  for (itau in 1:length(tau_grid)) {
    for (irep in 1:length(ts_pvals[[its]][[itau]])) {
      Stouffer_temp[[itau]][[irep]] = Stouffer_comb(ts_pvals[[its]][[itau]][[irep]], ts_pvals[[8]][[itau]][[irep]])
    }
  }
  ts_pvals_Stouffer[[its]] = Stouffer_temp
  
}



# rs5 and rs20 individual rejections
ts_pvals_rs5_H01 = sapply(ts_pvals[[5]][[4]], function (pval) {pval[1]})
ts_pvals_rs20_H01 = sapply(ts_pvals[[6]][[4]], function (pval) {pval[1]})
ts_pvals_rs5_H02 = sapply(ts_pvals[[5]][[4]], function (pval) {pval[2]})
ts_pvals_rs20_H02 = sapply(ts_pvals[[6]][[4]], function (pval) {pval[2]})


alpha = 0.05

### FCT rejection
rejs_tests = c()
color_lists = palette.colors(n = 7,palette = "R4")
for (its in (1:6)[TEST_STAT_SELECT]) {
  rejs_tests = rbind(
    rejs_tests,
    data.frame(tstat = ts_names[its], 
               tau = tau_grid,
               color_used = color_lists[its],
               rej = unlist(lapply(ts_pvals_FCT[[its]], function (pvals) {mean(pvals <= alpha, na.rm=T)})))
  )
}
rejs_tests = rbind(
  rejs_tests, 
  data.frame(tstat = "OLS", 
             tau = tau_grid,
             color_used = color_lists[its],
             rej =  unlist(lapply(OLS_pval, function (pvals) {mean(pvals <= alpha, na.rm=T)})))
)

rejs_tests = rejs_tests %>% filter(round(tau, 3) %in% tau_table_values) %>% select(!color_used)

rejs_tests_pivoted = rejs_tests %>%
  mutate(rej = 100*rej) %>%
  pivot_wider(
    names_from = tau,   # Columns will be created based on the 'tau' values
    values_from = rej   # Values will come from the 'rej' column
  )

print(xtable::xtable(rejs_tests_pivoted, 
                     caption = paste0(
                       "Sinclair calibrated simulations, ",
                       "hetero",
                       " FCT"
                     ),
                     digits = 2),
      include.rownames = F)



