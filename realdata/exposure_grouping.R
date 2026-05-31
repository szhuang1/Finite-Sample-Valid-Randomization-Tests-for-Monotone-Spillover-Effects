# Randomization analysis for whether [>=3] is enough.
rm(list=ls())
gc()

library(dplyr)
source("../functions/functions.R")

load("../Medellin_Data_readonly/medellin.rda")
load("../Medellin_Data_readonly/hs_network.rda")
load("../Medellin_Data_readonly/simul.rda")


medellin$crimeindex = (medellin$hmotos +  medellin$hcarros)*0.221 + medellin$homicidio*0.550 + medellin$lesiones*0.112 + medellin$hpersonas*0.116

tstat = function(y, w) {
  
  w$total10 = w$total
  w$total10[w$total10 >= 10] = 10
  
  w$total3 = w$total
  w$total3[w$total3 >= 3] = 3
  
  w = w[, c("total3", "total10")]
  
  foc = which(medellin$hs==0)
  
  y = y[foc]
  w = w[foc,]
  
  fit_0 = lm(y ~ factor(w$total3))
  fit_1 =  lm(y ~ factor(w$total10))
  AIC(fit_0) - AIC(fit_1)
  # if total10 is really better, then should expect a smaller AIC, i.e., AIC1 < AIC0
  # so that Tstat = AIC0 - AIC1 should be at the right tail of randomization distribution -- one-sided pval.
  
}



# ready.

library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)


outcomes = c(
  "homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex"
)
rdist_all = c()

for (outcome in outcomes) {
  
  if (outcome == "crimeindex") {
    baseline = c("homicidio_14", "lesiones_14", "hpersonas_14", "hcarros_14", "hmotos_14")
  } else {
    baseline = paste(outcome, "_14", sep = "")
  }
  
  
  ### observed outcome, exposures and covariates
  Y = as.numeric(medellin[, outcome])
  
  W = get_exposure(medellin$objectid[medellin$Tr==1])
  
  # X = medellin %>% select(near_comunitario, near_educacion, near_justicia, near_transporte, near_institucional, 
  #                         near_recreacion, near_salud, near_policia, near_religioso, length, q_seg_count, q_hs_count) %>% 
  #  mutate(baseline=medellin[,baseline])
  
  T_obs = tstat(Y, W)
  
  ### randomization distribution
  T_vals = c()
  T_vals = foreach(j = 1:10000, .packages = c("dplyr"), .combine = "c") %dopar% 
    {
      W_j = get_exposure(get_treated_randID(j))
      tstat(Y, W_j)
    }
  
  R = length(T_vals)
  pval = (1/(R+1)) * (1 + sum(T_vals >= T_obs))
  
  ### save results
  rdist_all[[outcome]] = list(
    varname = outcome,
    T_obs = T_obs,
    T_vals = T_vals,
    pval = pval
  )
  
  cat(outcome, "done", format(Sys.time(), "%b %d %X"), "\n")
  save(rdist_all, file = "spillovers_exposurelevels.rda")
}


save(rdist_all, file = "spillovers_exposurelevels.rda")


######### plot ############
rm(list=ls())
gc()

load("spillovers_exposurelevels.rda")
outcomes = c(
  "homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex"
)

GEN_PLOT_png = TRUE

library(patchwork)
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
outcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")

pval_hists = list()

for (i_outcome in 1:length(outcome_lst)) {
  
  outcome = outcome_lst[i_outcome]
  outcome_name = outcome_lst_names[i_outcome]
  outcome_hist = ggplot(data.frame(Trand = rdist_all[[outcome]]$T_vals), aes(x = Trand)) + 
    theme_bw() + 
    geom_histogram(color = "darkblue", fill = "lightblue", bins = 30) + 
    labs(x = 'T rand', y = "Frequency") +
    ggtitle(glue::glue("Outcome = {outcome_name}")) + 
    geom_vline(xintercept = rdist_all[[outcome]]$T_obs, linetype = "solid", color = "red", size=1) +
    geom_text(data=NULL, x = rdist_all[[outcome]]$T_obs, y=700, inherit.aes = FALSE, 
              label = glue::glue('T obs\n pval = {round(rdist_all[[outcome]]$pval, 3)}'),
              color = "red", size = 4, hjust = -0.1) + 
    theme(plot.title = element_text(hjust = 0.5, size = 16), 
          panel.grid.minor = element_blank(),
          axis.text = element_text(size = 14),
          axis.title = element_text(size = 16))
  pval_hists[[outcome]] = outcome_hist
}
outcome_hists_layout = (pval_hists$homicidio + pval_hists$lesiones + pval_hists$hpersonas) / 
  (pval_hists$hcarros + pval_hists$hmotos + pval_hists$crimeindex)
# print(outcome_hists_layout)

if (GEN_PLOT_png) {ggsave("plots/appdx_group3_pval_dist.png", plot = outcome_hists_layout, width = 10, height = 6)}

