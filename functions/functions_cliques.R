library(igraphdata)
library(biclust)

clique_decom_quality = function(out) {
  #' out is a list of cliques.
  
  #' average size of cliques
  s = t(sapply(1:length(out),  function(i) {
    c( nrow(out[[i]]), ncol(out[[i]]), nrow(out[[i]])*ncol(out[[i]]))
  }))
  
  #' support of randomization distributions, and support / num.a
  focala_uniquefocala = c()
  for (cliq in out) {
    all_focal_assign = apply(cliq, 2, paste, collapse = " ")
    unique_focal_assign = length(unique(all_focal_assign))
    focala_uniquefocala = rbind(focala_uniquefocala, c(length(all_focal_assign), unique_focal_assign))
  }
  colnames(focala_uniquefocala) = c("num.a", "num.a.uniq")
  stopifnot(all(s[,2] == focala_uniquefocala[,1])) # check
  s = cbind(s, focala_uniquefocala[,2], focala_uniquefocala[,2] / focala_uniquefocala[,1])
  
  #' num.a.uniq * num.foc
  s = cbind(s, s[, 1] * s[, 4])
  
  colnames(s) = c("num.foc", "num.a", "num.f*num.a", "num.a.uniq", "num.a.uniq/num.a", "num.f*num.a.uniq")
  
  
  return (s)
}
# clique_decompose_* = clique decomposition function

#' TODO: Probably need to tinker with this to make sure that Exposure1, Exposure2, ... are orthogonal as much as possible.

clique_decompose_bimax = function(NEgraph, Zobs_id, minr, minc,stop_at_Zobs=FALSE) {
  
  iremove = which(rowSums(NEgraph!=0)==0)  # removes isolated units.
  if(length(iremove)!=0){ NEgraph = NEgraph[-iremove,] }
  numb = 1
  ncol = ncol(NEgraph)
  
  decomp = c()
  new.NEgraph = NEgraph[,1:ncol]
  numleft = ncol(new.NEgraph)
  oldnames = colnames(new.NEgraph)
  ii=1
  
  while(numleft>0){
    minc.new = min(minc,numleft)
    bitest = biclust(new.NEgraph, method=BCBimax(), minr, minc.new, number=numb)
    bicliqMat = bicluster(new.NEgraph,bitest)
    themat = bicliqMat$Bicluster1
    while(length(themat)==0){   ### if current minc gives no biclique decomposition, try a smaller one.
      numleft=numleft-1
      minc.new = min(minc,numleft)
      bitest = biclust(new.NEgraph!=0, method=BCBimax(), minr, minc.new, number=numb)
      bicliqMat = bicluster(new.NEgraph,bitest)
      themat = bicliqMat$Bicluster1
    }
    dropnames = colnames(themat)
    oldnames = colnames(new.NEgraph)
    drop.ind = match(dropnames,oldnames)
    
    if(stop_at_Zobs){
      if(sum(dropnames==Zobs_id)==1){
        themat.Zobs.s = themat; cat("\r","found clique with Zobs!")
        return(themat.Zobs.s)
      }
    }
    new.NEgraph = new.NEgraph[,-drop.ind]
    numleft = dim(new.NEgraph)[2]
    if(length(numleft)==0){ numleft=0 }
    decomp[[ii]] = themat
    cat("Zleft =", numleft, format(Sys.time(), "%b %d %X") , '... \n')
    ii=ii+1
  }
  return(decomp)
}


i_clique_decompose = function(NEgraph, num_ass){
  
  focal_units = c() # set of focal units
  focal_ass = c() # set of focal assignments
  
  CONT = TRUE
  NEgraph_original = NEgraph
  
  get_clique_size = function(units) {
    units = as.character(units)
    # the input units are actual row names of NEgraph_original
    ne_temp = matrix(NEgraph_original[units,], ncol=ncol(NEgraph_original))
    # sum(apply(ne_temp^2, 2, prod)) # the apply() gives 1 for assignments which all focals are connected to.
    sum(colSums(ne_temp) == length(units))
  }
  
  get_clique = function(units) {
    units = as.character(units)
    ne_temp = matrix(NEgraph_original[units,], ncol=ncol(NEgraph_original))
    # a = apply(ne_temp^2, 2, prod) # =1 for assignments which all focals are connected to.
    a = (colSums(ne_temp) == length(units)) * 1 # should not use as.numeric: keep the column names
    keep_ass = which(a==1)
    return_clique = NEgraph_original[units, keep_ass]
    if (is.matrix(return_clique)) {return(NEgraph_original[units, keep_ass])} else {
      # either a 1xN or Nx1 clique
      return_clique = matrix(return_clique, nrow = length(units), ncol = length(keep_ass))
      rownames(return_clique) = units
      colnames(return_clique) = keep_ass
      return (return_clique)
    }
  }
  
  while(CONT) {
    # print(paste("Dim of NEgraph=",dim(NEgraph)))
    units = as.numeric(rownames(NEgraph))  # 2, 5, 6, ...
    ass = as.numeric(colnames(NEgraph))
    
    # degree = as.numeric(rowSums(NEgraph))
    # rand_id = sample(1:length(units), 1, prob = degree) # random unit
    rand_id = sample(1:length(units), 1) # select a random unit, only an index of that unit but not rowname.
    focal_unit = units[rand_id]  # rowname of that randomly selected unit.
    
    # print(paste("Select", focal_unit)) # unit name.
    iass_remove = which(NEgraph[rand_id,]==0)  # remove assignments that are not connected to this randomly selected unit.
    NEgraph = NEgraph[-c(rand_id),-iass_remove]
    focal_units = c(focal_units, focal_unit)  # add this unit to the set of focal units.
    
    nsize = get_clique_size(focal_units)
    if(nsize > num_ass) {
      # print(paste("Added focal. Total", length(focal_units),"focal units. Clique size=", nsize,'\n'))
    } else { # the algorithm ends if after adding this unit, num of assignments in the biclique is below num_ass
      focal_units = setdiff(focal_units, focal_unit)
      CONT = FALSE
    }
  }
  if (length(focal_units)==0) {
    # if the NEgraph contains a biclique that incorporates all units, and numcol>=num_ass, return directly
    if (get_clique_size(as.integer(rownames(NEgraph_original))) >= num_ass ) {
      return(list(clique = get_clique(as.integer(rownames(NEgraph_original))) ))
    } else {return(list(clique = NULL))} # no clique found under this threshold
  } else {
    focal_ass = as.numeric(colnames(NEgraph))
    clique = get_clique(focal_units)
    return(list(clique = clique))
    
  }
}


clique_decompose_greedy = function(NEgraph, Zobs_id, num_ass, stop_at_Zobs=FALSE){
  
  NEgraph = abs(NEgraph) # 
  iremove = which(rowSums(NEgraph!=0)==0)  # removes isolated units.
  if(length(iremove)!=0){ NEgraph = NEgraph[-iremove,] }
  
  cc = 1
  CONT = TRUE
  allcliques = list()
  
  while(CONT){
    
    test = i_clique_decompose(NEgraph, num_ass)
    clique = test$clique
    focalass = colnames(clique)
    zobs_there = which(focalass==Zobs_id)
    if(stop_at_Zobs){ if(length(zobs_there)!=0){ CONT=FALSE } } # see whether selected clique contains Zobs
    if(!stop_at_Zobs){  }
    iass_remove = match(focalass,colnames(NEgraph))
    NEgraph = NEgraph[,-iass_remove]
    cat('\r','found greedy clique',cc,'...')
    allcliques[[cc]] = clique
    if(dim(NEgraph)[2]<=num_ass){ # when remaining cols not enough to do the greedy algo.
      units_leftover = which(rowSums(NEgraph^2)==dim(NEgraph^2)[2])
      allcliques[[cc+1]] = NEgraph[units_leftover,]
      CONT=FALSE
    }
    cc = cc+1
  }
  
  if(stop_at_Zobs) {
    returnlist = clique
  } else {
    returnlist = allcliques
  }
  
  return(returnlist)
}


# the iMBEA function, from https://bmcresnotes.biomedcentral.com/articles/10.1186/s13104-020-04955-0
# github: https://github.com/YupingLu/biclique/blob/master/src/biclique.c
biclique_find = function (NE, U, V, L, R, P, Q, minr, minc, outs) {
  
  break_signal = outs[[length(outs)]]$break_signal
  ### enumerate biclique
  i = 1
  while (length(P) > 0) {
    
    x = P[i]
    if (is.na(x)) {break}
    Rprime = c(R, x)
    Lprime = L[which(NE[L, x] == 1)]
    Lprimebar = setdiff(L, Lprime); C = c(x)
    Pprime = c(); Qprime = c()
    
    is_maximal = TRUE
    
    for (v in Q) {
      Nv = Lprime[which(NE[Lprime, v] == 1)]
      if (length(Nv) == length(Lprime)) {
        is_maximal = FALSE
        break
      } else if (length(Nv) > 0) {
        Qprime = c(Qprime, v)
      }
    }
    
    # Stop this branch if it is not maximal
    if (!is_maximal) {
      i = i + 1
      next
    }
    
    for (v in setdiff(P, x)) {
      
      Nv = Lprime[which(NE[Lprime, v] == 1)]
      if (length(Nv) == length(Lprime)) {
        Rprime = c(Rprime, v)
        S = Lprimebar[which(NE[Lprimebar, v] == 1)]
        if (length(S) == 0) { C = c(C, v) }
      } else if (length(Nv) > 0) {
        Pprime = c(Pprime, v)
      }
      
    }
    
    # cat("current maximum biclique:", "rows:", length(Lprime), "cols:", length(Rprime), '\n')
    # cat("current maximum biclique:", "rows:", Lprime, "cols:", Rprime, '\n')
    outs[[length(outs) + 1]] = list(break_signal = break_signal, rows = Lprime, cols = Rprime)
    if ((length(Lprime) >= minr) & (length(Rprime) >= minc)) {
      outs[[length(outs)]]$break_signal = TRUE
      return (outs)
    }
    if (length(Pprime) > 0) {
      outs = biclique_find(NE, U, V, Lprime, Rprime, Pprime, Qprime, minr, minc, outs)
    }
    
    
    if (outs[[length(outs)]]$break_signal) { break }
    
    Q = c(Q, C); P = setdiff(P, C)
    
  }
  
  return (outs)
}

iMBEA = function (NE, minr, minc, P_init_algo="basic") {
  
  # initialization
  U = 1:nrow(NE)
  V = 1:ncol(NE)
  L = U # subset of U
  R = c() # subset of V
  
  P = NA
  # TODO: Implement order.
  # TODO: Compare between algos.
  if(P_init_algo=="basic") {
    P = V
  } else if (P_init_algo=="shuffle") {
    P = sample(V) 
  } else if(P_init_algo=="order") {
    # Want to order assignments as Z_1, Z_2, .... Z_N such that 
    #   degree and similarity.
    degree = colSums(NE)
    P=V
    B = t(abs(NE)) %*% abs(NE) # shared neighbors.
    cl = kmeans(B, ceiling(0.5*ncol(NE)/minc))
    # TODO: finding B and especially calculating cl is too comp heavy, and requires much memory in real network.
    J = max(cl$cluster)
    # Order clusters by avg degree.
    # Order c1, c2, ... and then order within cluster per degree.
    deg_cl = sapply(1:J, function(j) mean(degree[which(cl$cluster==j)]) ) # avg cluster degree
    ord_deg_cl = rev(order( deg_cl))
    I  = c() # order of units by cluster size
    for(j in ord_deg_cl) {
      I_j = which(cl$cluster==j) # units in cluster j
      I_j = I_j[rev(order(degree[I_j]))] # ordered by degree
      I = c(I, I_j)
    }
    # cl$cluster[I] = 6 6 6 6 7 7 7  10 10 ....  cluster id of each unit, clusters ordered by cluster size.
    
    P = P[I] # units ordered by cluster degree, then by degree within cluster.
  } else {
    stop("error")
  }
  
  Q = c()
  init_outs = list(); init_outs[[1]] = list(break_signal=FALSE)
  
  # Implementation of main MBEA search.
  all_cliques_out = biclique_find(NE, U, V, L, R, P, Q, minr, minc, init_outs)
  
  all_cliques_out 
}

#' iMBEA Algorithm - Improved Maximum Biclique Enumeration Algorithm
#' NEgraph = [units x assignments] - Should be named. Values -1,1, 0
#' minr, minc = minimum size of clique.
#' 
clique_decompose_iMBEA = function(NEgraph, Zobs_id, minr, minc, stop_at_Zobs = FALSE,  P_init_algo = "basic") {
  
  if (!is.matrix(NEgraph)) {
    # convert possible sparse matrix class to base matrix class
    NEgraph = as.matrix(NEgraph)
  }
  if( is.null(rownames(NEgraph)) ) {
    rownames(NEgraph) = 1:nrow(NEgraph)
  }
  if( is.null(colnames(NEgraph) ) ) {
    colnames(NEgraph) = 1:ncol(NEgraph)
  }

  
  # the inputed NEgraph should be a named matrix
  NEgraph_ori = NEgraph
  rowunits = 1:nrow(NEgraph_ori); colunits = 1:ncol(NEgraph_ori)
  
  NEgraph = abs(NEgraph_ori); rownames(NEgraph) = NULL; colnames(NEgraph) = NULL
  
  # removes isolated units
  iremove = which( rowSums(NEgraph != 0) ==0 )
  if( length(iremove) != 0 ){
    NEgraph = NEgraph[-iremove, ,drop = F]
    rowunits = rowunits[-iremove]
  }
  
  # remove isolated assignments.
  iremove_col = which(colSums(NEgraph != 0) ==0 )
  if ( length(iremove_col) != 0 ) {
    NEgraph = NEgraph[, -iremove_col, drop = F]
    colunits = colunits[-iremove_col]
  }
  
  # decompositions
  decomp = c()
  numleft = length(colunits)
  ii = 1
  
  while( numleft > 0 ) {
    
    if (numleft > 2 * minc) {
      
      # decompose current NEgraph using iMBEA
      iMBEA_decomp = iMBEA(NEgraph, minr = minr, minc = minc, P_init_algo =  P_init_algo)
      # focal units and assigns correspond to current NEgraph row and col index
      focal_units_current = iMBEA_decomp[[length(iMBEA_decomp)]]$rows 
      focal_assigns_current = iMBEA_decomp[[length(iMBEA_decomp)]]$cols
      
    } else {
      
      # decompose current NEgraph using BiMax with decreasing columns
      minc_current = minc
      minr_current = minr
      while (TRUE) {
        bimax_cls = biclust(NEgraph, method=BCBimax(), minr_current, minc_current, number = 1)
        mat_current = bicluster(NEgraph, bimax_cls)$Bicluster1
        if (sum(mat_current) > 0) {
          break
        } else {
          minc_current = max(1, minc_current %/% 2)
          minr_current = max(1, minr_current %/% 2)
        }
      }
      
      # focal units and assigns correspond to current NEgraph row and col index
      focal_units_current = which(slot(bimax_cls, "RowxNumber"))
      focal_assigns_current = which(slot(bimax_cls, "NumberxCol"))
    }
    
    # focal units and assigns correspond to original NEgraph row and col index
    focal_units = rowunits[focal_units_current]
    focal_assigns = colunits[focal_assigns_current]
    
    # the biclique found at this round
    biclique_mat = NEgraph_ori[focal_units, focal_assigns, drop = FALSE]
    
    if (stop_at_Zobs) {
      if (any(Zobs_id %in% focal_assigns)) {
        cat("\r", "found clique with Zobs!")
        return (biclique_mat)
      }
    }
    
    NEgraph = NEgraph[, -focal_assigns_current, drop=FALSE]
    colunits = colunits[ -focal_assigns_current ]
    numleft = length(colunits)

    decomp[[ii]] = biclique_mat
    cat("Remaining Assignments =", numleft, format(Sys.time(), "%b %d %X") , '... \r') # Not informative! 
    ii = ii + 1
  }
  
  return(decomp)
}

# find the biclique that contains Zobs given a decomposition
find_clique = function(decomp, Zobs_id) {
  find_clique_id = lapply(decomp, function(clique) { any(colnames(clique) == Zobs_id) })
  find_clique_id = which(unlist(find_clique_id))
  decomp[[find_clique_id]]
}


# Benchmark Clique decomposition algorithms.
benchmark = function() {
  
  data("enron")
  enron = as.undirected(simplify(enron), mode = "collapse")
  
  A = as_adjacency_matrix(enron)
  
  I = seq(1, nrow(A))
  I1 = seq(1, nrow(A)/2)
  I2 = setdiff( I, I1)
  
  NE = A[I1, I2]
  A[I1, I1]=0
  A[I2, I2]=0
  # NE[NE==0] =-1
  # g = make_bipartite_graph( (I %in% I1)+1,
  g = graph_from_adjacency_matrix(A, mode="undirected")
  V(g)$type = (I %in% I1)
  g %>% add_layout_(as_bipartite()) %>% plot(vertex.size=4, vertex.color=V(g)$type+1)
  
  # TODO: What about the real graph? DO these algos differ?
  K = 4
  out1 = clique_decompose_iMBEA(NE, Zobs_id = 1, minr=K, minc=K, P_init_algo = "basic")
  out2 = clique_decompose_iMBEA(NE, Zobs_id = 1, minr=K, minc=K, P_init_algo = "shuffle")
  out3 = clique_decompose_iMBEA(NE, Zobs_id = 1, minr=K, minc=K, P_init_algo = "order")
  #out2 = clique_decompose_iMBEA(NE, Zobs_id = 1, minr=1, minc=5, stop_at_Zobs = FALSE)
  #out3 = clique_decompose_iMBEA(NE, Zobs_id = 1, minr=3, minc=3, stop_at_Zobs = FALSE)
  
  colMeans(clique_decom_quality(out1))
  colMeans(clique_decom_quality(out2))
  colMeans(clique_decom_quality(out3))
  
  # Given time budget, search minr, minc over a list, and choose the combo that is of best quality
  
  iMBEA_params = expand.grid("minr" = c(1,2), "minc" = 2:4, "P_init" = c("basic", "shuffle", "order"))
  iMBEA_params = split(iMBEA_params, seq(nrow(iMBEA_params)))
  
  out1_budget = clique_decompose_iMBEA_timebudget(NE, Zobs_id = 1, iMBEA_params, maxtime_each = 5, stop_at_Zobs = F)
  out1_quality = lapply(out1_budget, function (out) {
    if (!is.list(out)) {return(NA)}
    colMeans(clique_decom_quality(out))
  })

  out1_quality_bestid = which.max(
    sapply(
      out1_quality, function(summ) {
        summ["num.f*num.a"] * (summ["num.a"] >= 2) * (summ["num.foc"] >= 2) * (summ["num.a.uniq/num.a"] >= 0.1)
      }
    )
  )
  
  iMBEA_params[[out1_quality_bestid]] # best param
  
}

#' `maxtime_each`: maximum time (in seconds) allowed for each decomposition
clique_decompose_iMBEA_timebudget = function(NEgraph, Zobs_id, iMBEA_params, maxtime_each = 60, stop_at_Zobs = FALSE) {
  
  all_decomps = list()
  for (i_para in 1:length(iMBEA_params)) {
    
    minr = as.numeric(iMBEA_params[[i_para]][1])
    minc = as.numeric(iMBEA_params[[i_para]][2])
    P_init_algo = as.character(iMBEA_params[[i_para]][[3]])
    
    cat("current decomp para:", minr, minc, P_init_algo, "\n")
    
    decomp = tryCatch(
      res <- { 
        setTimeLimit(maxtime_each)
        clique_decompose_iMBEA(NEgraph, Zobs_id, minr, minc, stop_at_Zobs, P_init_algo)
      }, 
      error = function (err) { paste("no biclique decomposition with minr minc being", minr, minc, "within", maxtime_each, "seconds") }
    )
    
    all_decomps[[i_para]] = decomp
    cat("\n")
  }
  
  return (all_decomps)
}

