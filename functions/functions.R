# Functions for Medellin data

#' Return exposure vector [avg, total] for all units in MEDELLIN (med) when (treated_id) are being treated.
#' 
#' treated_id = vector of objectids. (should be HS)
get_exposure = function(treated_id, med=medellin, hs_net=hs_network, return_idx = FALSE) {
  
  stopifnot(all(med %>% filter(objectid %in% treated_id) %>% pull(hs))) # check if all hotspots.
  net1 = hs_net %>% mutate(nei_hs_treated=(near_objectid %in% treated_id)) # treated neighbors in {0,1}
  # net1 =
  #   objectid, near_objectid, near_dist, nei_hs_treated
  #    ..       .               ...        0
  net1 = net1  %>% group_by(objectid) %>% summarize(avg = mean(nei_hs_treated), 
                                                    weighted_avg=weighted.mean(nei_hs_treated,w=1/l2_dist),
                                                    total=sum(nei_hs_treated))
  
  m1 = medellin[ , c("objectid", "hs")] %>% left_join(net1, by = "objectid")
  m1[is.na(m1)] = 0 # NA can happen because of a street that appears in MEDELLIN data but in HS_NETWORK
  
  Tr_vec = (m1$objectid %in% treated_id)
  
  if (return_idx) {
    W = m1 %>% mutate(Tr=Tr_vec) %>% select(objectid, hs, Tr, avg, weighted_avg, total)
  } else {
    W = m1 %>% mutate(Tr=Tr_vec) %>% select(Tr, avg, weighted_avg, total)
  }
  
  return(W)
}


plot_two_streets = function(s1, s2, med=medellin) {
  plot(med$cx, med$cy, cex=0.8, pch=20)
  
  out = med %>% filter(objectid %in% c(s1, s2)) %>% select(cx, cy)
  points(out$cx[1], out$cy[1], col="red", pch="x", cex=2)
  points(out$cx[2], out$cy[2], col="blue", pch="x", cex=2)
}


get_treated_randID = function(randID, sim=simul) {
  stopifnot(randID >=1 & randID <= ncol(sim)-1)
  treated_id = sim$objectid[sim[, randID+1]==1] # binary vector  
  return(treated_id)
}

#' Find focal units by connected components
focalu_concomps = function (Gr, sample_size = 200) {
  
  sample_ind = sort(sample(1:length(V(Gr)), size = sample_size))
  Gexp_sampled = subgraph(Gr, V(Gr)[sample_ind])
  # plot(Gexp_sampled, vertex.size = 5, vertex.label=NA)
  
  comps = components(Gexp_sampled)
  # comps$no
  
  fu = names(comps$membership)[!duplicated(comps$membership)]
  
  fu
}



#' Greedy approach to find focal units in spill test
#'    Initialize `fu = c()`, `rem = all`
#'    1. Randomly select one unit `u` from `rem`, `fu = c(fu, u)`
#'    2. Remove all units connected to `fu` from `rem`
#'    3. Repeat
focalu_greedy = function (Amat, minsize = 100) {
  
  fu = c()
  objid_names = rownames(Amat)
  rem = objid_names
  
  cumsum = rep(0, nrow(Amat))
  while ((length(fu) < minsize) & (length(rem) > 0)) {
    u = sample(rem, 1)
    fu = c(fu, u)
    
    cumsum = cumsum + (Amat[u, ] == 1) * 1
    objid_remove = objid_names[which(cumsum > 0)]
    
    rem = setdiff(rem, objid_remove)
  }
  
  fu
}

#' Find focal units in spill test along a sequence
#'    Initialize `fu = c()`, `rem = all`
#'    1. Select the first unit `u` in `rem`, `fu = c(fu, u)`
#'    2. Remove all units connected to `fu` from `rem`
#'    3. Repeat
focalu_alongprob = function (Amat, alongu, minsize = 100) {
  
  fu = c()
  objid_names = rownames(Amat)
  rem = alongu
  
  cumsum = rep(0, nrow(Amat))
  while ((length(fu) < minsize) & (length(rem) > 0)) {
    u = rem[1]
    rem = rem[-1]
    fu = c(fu, u)
    
    cumsum = cumsum + (Amat[u, ] == 1) * 1
    objid_remove = objid_names[which(cumsum > 0)]
    
    rem = setdiff(rem, objid_remove)
  }
  
  fu
}


#' Rejection sampling for spill test
gen_rand = function(hnf, expgrp) {
  
  hnf_treat = hnf %>% 
    group_by(objectid) %>% 
    group_modify(
      
      function (gp, y) {
        while (TRUE) {
          Z = rbinom(nrow(gp), 1, gp$pTreat)
          if (sum(Z) %in% expgrp) {break}
        }
        gp %>% mutate(neitreat = Z)
      }
      
    )
  
  exps = hnf_treat %>% summarise(exposure = sum(neitreat)) %>% ungroup()
  stopifnot(all(exps$exposure %in% expgrp))
  
  exps
  
}

#' calculate probability distribution of exposure
prob_eachexp = function(hnf_id, expgps) {
  
  num_focalhs = nrow(hnf_id)
  
  # switch between exact calculation and MC
  if (num_focalhs <= 10) {
    # exact calculation
    
    out_probs = c()
    for (expos in expgps[expgps <= num_focalhs]) {
      
      if (expos > 0) {
        all_perm = gtools::combinations(num_focalhs, expos, 1:num_focalhs)
        cur_prob = 0
        for (i_perm in 1:nrow(all_perm)) {
          
          succs = hnf_id[all_perm[i_perm, ], "pTreat"]
          fails = hnf_id[-all_perm[i_perm, ], "pTreat"]
          cur_prob = cur_prob + prod(succs, 1 - fails)
          
        }
        out_probs = rbind(out_probs, c(expos, cur_prob))
      } else {
        out_probs = rbind(out_probs, c(expos, prod(1 - hnf_id$pTreat)))
      }
      
    }
    
    out_probs[, 2] = out_probs[, 2] / sum(out_probs[, 2])
    
  } else {
    # MC approximation
    
    MC_sample = replicate(1e5, rbinom(num_focalhs, 1, hnf_id$pTreat))
    MC_sample = apply(MC_sample, 2, sum)
    out_probs = matrix(expgps[expgps <= num_focalhs])
    out_probs = cbind(out_probs, apply(out_probs, 1, function (val) {sum(MC_sample == val)}))
    out_probs[, 2] = out_probs[, 2] / sum(out_probs[, 2])
  }
  
  out_probs = data.frame(out_probs)
  colnames(out_probs) = c("exps", "probs")
  
  out_probs
}

#' calculate exposure prob
cal_expprob = function(hnf, expgrp) {
  
  hnf %>% group_by(objectid) %>%
    group_modify( function (ff, y) {prob_eachexp(ff, expgps = expgrp)} ) %>% ungroup()
  
}


gen_rand_focal = function(sp, num_rands = 2000) {
  
  all_rand = sp %>% group_by(objectid) %>% group_map(
    
    function (gp, y) {
      
      rands_id = rmultinom(num_rands, 1, gp$probs)
      rands = apply(rands_id, 2, function (cc) {which(cc == 1)})
      gp$exps[rands]
      
    }
    
  )
  
  all_rand = matrix(unlist(all_rand), ncol = num_rands, byrow = T)
  
  list(all_rand = all_rand, objid = sp %>% group_by(objectid) %>% summarize() %>% pull(objectid))
}
