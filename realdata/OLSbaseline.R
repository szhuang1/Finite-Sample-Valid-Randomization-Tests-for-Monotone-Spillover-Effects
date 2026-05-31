#' This script applies the naive OLS regression for monotone hypothesis, 
#'   for both the control units and treated units

rm(list = ls())
gc()


library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")

load("../Medellin_Data_readonly/medellin.rda")
load("../Medellin_Data_readonly/hs_network.rda")

medellin$crimeindex = (medellin$hmotos +  medellin$hcarros)*0.221 + medellin$homicidio*0.550 + medellin$lesiones*0.112 + medellin$hpersonas*0.116
medellin$crimeindex_14 = (medellin$hmotos_14 +  medellin$hcarros_14)*0.221 + medellin$homicidio_14*0.550 + medellin$lesiones_14*0.112 + medellin$hpersonas_14*0.116

medellin_hs = medellin %>% filter(hs == 1) %>% select(objectid, pTreat)

# spill radius = 225
hs_network = hs_network[hs_network$near_dist <= 225, ]

library(lmtest)
library(sandwich)


############################## regression test
# realized treatment
W = get_exposure(medellin[medellin$Tr == 1, "objectid"], return_idx = T)

outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
outcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")

X_varlst = c("near_comunitario", "near_educacion", "near_justicia", "near_transporte", "near_institucional", 
             "near_recreacion", "near_salud", "near_policia", "near_religioso", "length", "q_seg_count", "q_hs_count")

testall_ctr_df = data.frame(Yname = outcome_lst, 
                            "pval_plain" = 0, 
                            "coef_plain" = 0,
                            "pval_baseY" = 0,
                            "coef_baseY" = 0, 
                            "pval_baseY_X" = 0,
                            "coef_baseY_X" = 0)

testall_trt_df = data.frame(Yname = outcome_lst, 
                            "pval_plain" = 0, 
                            "coef_plain" = 0,
                            "pval_baseY" = 0,
                            "coef_baseY" = 0, 
                            "pval_baseY_X" = 0,
                            "coef_baseY_X" = 0)

for (outcome in outcome_lst) {
  
  baseline = paste(outcome, "_14", sep = "") 
  Ysub = medellin[match(W$objectid, medellin$objectid), 
                  c("objectid", outcome, baseline, X_varlst)]
  
  regdf = data.frame(Y = Ysub[, outcome], Tr= W$Tr, total = W$total, base=Ysub[, baseline], X=Ysub[, X_varlst])
  OLSfit_trt = lm(Y ~ total + base, data=regdf[regdf$Tr == T, ])
  OLSfit_trt = coeftest(OLSfit_trt, vcov = vcovHC(OLSfit_trt, type = "HC0"))
  
  # Y ~ 1 + Z + F + ZF
  OLSfit = lm(Ysub[, outcome] ~ W$Tr * W$total)
  Vmat = vcovHC(OLSfit, type = "HC0")
  OLSfit = coeftest(OLSfit, vcov = Vmat)
  ## control units
  OLSpval = pnorm(OLSfit["W$total", "t value"], lower.tail = FALSE) # one-sided p-value
  OLSpval_coef = OLSfit["W$total", "Estimate"]
  ## treated units
  OLSpval_trt_coef = OLSfit["W$total", "Estimate"] + OLSfit["W$TrTRUE:W$total", "Estimate"]
  OLSpval_trt = pnorm(OLSpval_trt_coef / sqrt(Vmat["W$total", "W$total"] + Vmat["W$TrTRUE:W$total", "W$TrTRUE:W$total"] + 2 * Vmat["W$total", "W$TrTRUE:W$total"]), lower.tail = FALSE) # one-sided p-value
  
  # Y ~ 1 + Z + F + ZF + base Y
  OLSfit_baseY = lm(Ysub[, outcome] ~ W$Tr * W$total + Ysub[, baseline])
  Vmat_baseY = vcovHC(OLSfit_baseY, type = "HC0")
  OLSfit_baseY = coeftest(OLSfit_baseY, vcov = Vmat_baseY)
  ## control units
  OLSpval_baseY = pnorm(OLSfit_baseY["W$total", "t value"], lower.tail = FALSE) # one-sided p-value
  OLSpval_baseY_coef = OLSfit_baseY["W$total", "Estimate"]
  ## treated units
  OLSpval_baseY_trt_coef = OLSfit_baseY["W$total", "Estimate"] + OLSfit_baseY["W$TrTRUE:W$total", "Estimate"]
  OLSpval_baseY_trt = pnorm(OLSpval_baseY_trt_coef / sqrt(Vmat_baseY["W$total", "W$total"] + Vmat_baseY["W$TrTRUE:W$total", "W$TrTRUE:W$total"] + 2 * Vmat_baseY["W$total", "W$TrTRUE:W$total"]), lower.tail = FALSE) # one-sided p-value
  
  #Y ~ 1 + Z + F + ZF + base Y + X
  OLSfit_baseY_X = lm(Ysub[, outcome] ~ W$Tr * W$total + Ysub[, baseline] + as.matrix(Ysub[, X_varlst]))
  Vmat_baseY_X = vcovHC(OLSfit_baseY_X, type = "HC0")
  OLSfit_baseY_X = coeftest(OLSfit_baseY_X, vcov = Vmat_baseY_X)
  ## control units
  OLSpval_baseY_X = pnorm(OLSfit_baseY_X["W$total", "t value"], lower.tail = FALSE) # one-sided p-value
  OLSpval_baseY_X_coef = OLSfit_baseY_X["W$total", "Estimate"]
  ## treated units
  OLSpval_baseY_X_trt_coef = OLSfit_baseY_X["W$total", "Estimate"] + OLSfit_baseY_X["W$TrTRUE:W$total", "Estimate"]
  OLSpval_baseY_X_trt = pnorm(OLSpval_baseY_X_trt_coef / sqrt(Vmat_baseY_X["W$total", "W$total"] + Vmat_baseY_X["W$TrTRUE:W$total", "W$TrTRUE:W$total"] + 2 * Vmat_baseY_X["W$total", "W$TrTRUE:W$total"]), lower.tail = FALSE) # one-sided p-value
  
  testall_ctr_df[testall_ctr_df$Yname == outcome, 2:7] = c(OLSpval, OLSpval_coef, OLSpval_baseY, OLSpval_baseY_coef, OLSpval_baseY_X, OLSpval_baseY_X_coef)
  testall_trt_df[testall_trt_df$Yname == outcome, 2:7] = c(OLSpval_trt, OLSpval_trt_coef, OLSpval_baseY_trt, OLSpval_baseY_trt_coef, OLSpval_baseY_X_trt, OLSpval_baseY_X_trt_coef)
  
}


#### OLS result for control units --- Table 2 OLS
testall_ctr_df$Yname = outcome_lst_names
print(testall_ctr_df)
print(xtable::xtable(testall_ctr_df, 
                     caption = "OLS results for control units",
                     digits = 3),
      include.rownames = F)

# \begin{table}[ht]
# \centering
# \begin{tabular}{lrrrrrr}
# \hline
# Yname & pval\_plain & coef\_plain & pval\_baseY & coef\_baseY & pval\_baseY\_X & coef\_baseY\_X \\ 
# \hline
# homicides & 0.000 & 0.004 & 0.000 & 0.003 & 0.000 & 0.003 \\ 
# assault & 0.000 & 0.021 & 0.000 & 0.018 & 0.000 & 0.016 \\ 
# robbery & 0.000 & 0.140 & 0.001 & 0.049 & 0.000 & 0.049 \\ 
# car theft & 0.000 & 0.004 & 0.000 & 0.003 & 0.183 & 0.001 \\ 
# moto theft & 0.000 & 0.024 & 0.000 & 0.018 & 0.000 & 0.010 \\ 
# crime index & 0.000 & 0.027 & 0.000 & 0.015 & 0.000 & 0.014 \\ 
# \hline
# \end{tabular}
# \caption{OLS results for control units} 
# \end{table}




#### OLS result for control units --- Table A15 OLS
testall_trt_df$Yname = outcome_lst_names
print(testall_trt_df)
print(xtable::xtable(testall_trt_df, 
                     caption = "OLS results for treated units",
                     digits = 3),
      include.rownames = F)

# \begin{table}[ht]
# \centering
# \begin{tabular}{lrrrrrr}
# \hline
# Yname & pval\_plain & coef\_plain & pval\_baseY & coef\_baseY & pval\_baseY\_X & coef\_baseY\_X \\ 
# \hline
# homicides & 0.121 & 0.006 & 0.125 & 0.006 & 0.135 & 0.006 \\ 
# assault & 0.000 & 0.070 & 0.000 & 0.060 & 0.000 & 0.059 \\ 
# robbery & 0.000 & 0.434 & 0.002 & 0.207 & 0.002 & 0.206 \\ 
# car theft & 0.205 & 0.009 & 0.200 & 0.009 & 0.214 & 0.009 \\ 
# moto theft & 0.886 & -0.007 & 0.949 & -0.010 & 0.976 & -0.012 \\ 
# crime index & 0.000 & 0.062 & 0.000 & 0.045 & 0.000 & 0.045 \\ 
# \hline
# \end{tabular}
# \caption{OLS results for treated units} 
# \end{table}
