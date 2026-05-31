DiM = function (Z, Y) {
  ind1 = which(Z == 1)
  ind2 = which(Z == 0)
  mean(Y[ind1]) - mean(Y[ind2])
}

QiM = function (Z, Y) {
  ind1 = which(Z == 1)
  ind2 = which(Z == 0)
  
  mean(Y[ind1]) / mean(Y[ind2])
}

stephensum = function(Z, Y, s = 5) {
  Yrank = rank(Y, ties.method = "first") 
  phi_rank = choose(Yrank-1, rep(s-1, length(Yrank)))
  # phi_rank = phi_rank / max(phi_rank)
  
  # check duplicate
  dupY = which(table(Y) > 1)
  if (length(dupY) > 0) {
    for (dupval in as.numeric(names(dupY))) {
      phi_rank[which(abs(Y - dupval) < 1e-10)] = mean(phi_rank[which(abs(Y - dupval) < 1e-10)])
    }
  }
  
  sum(phi_rank * (Z == 1))
}

rtest = function (Y, all_exps, tstat, ...) {
  tobs = tstat(all_exps[, 1], Y, ...)
  trand = apply(all_exps[,-1], 2, function (z) {tstat(z, Y, ...)})
  trand = trand[!is.na(trand)]
  pval = (sum(trand >= tobs) + 1) / (length(trand) + 1)
  
  list(tobs = tobs, trand = trand, pval = pval)
}

#' specifically designed for stephenson ranksum to speed up
rtest_stephensum = function (Y, all_exps, s = 5) {
  
  # calculate the rank, and average the duplication
  Yrank = rank(Y, ties.method = "first") 
  phi_rank = choose(Yrank-1, rep(s-1, length(Yrank)))
  phi_rank = phi_rank / max(phi_rank)
  
  dupY = which(table(Y) > 1)
  if (length(dupY) > 0) {
    for (dupval in as.numeric(names(dupY))) {
      phi_rank[which(abs(Y - dupval) < 1e-10)] = mean(phi_rank[which(abs(Y - dupval) < 1e-10)])
    }
  }
  
  # rand test
  tobs = sum(phi_rank * (all_exps[, 1] == 1))
  trand = apply(all_exps[,-1], 2, function (z) {sum(phi_rank * (z == 1))})
  trand = trand[!is.na(trand)]
  pval = (sum(trand >= tobs) + 1) / (length(trand) + 1)
  
  list(tobs = tobs, trand = trand, pval = pval)
}


pval_FCT = function (pvals) {
  Tstat = -2 * sum(log(pvals))
  1 - pchisq(Tstat, df = 2 * length(pvals))
}

pval_Bonf = function (pvals) {
  length(pvals) * min(pvals)
}


test_agg = function (pvals, alpha = 0.05) {
  out = data.frame(hypothesis = c(paste("H", 1:length(pvals), sep = "0"), "H_all_FCT", "H_all_Bonf"), 
                   pval = c(pvals, pval_FCT(pvals), pval_Bonf(pvals)))
  out$rejection = out$pval <= alpha
  
  out
}


