pspliner3.groups = function(Y, X, S = 2, select = "BIC", nseg = 20, bdeg = 3, pord = 2, llambda = seq(-2, 5, by = 0.25)){
  # Y list of matrix with responses
  # X list of vectors with a predictor to be smoothed
  # S = imposed rank
  # nseg = number of knots
  # bdeg = degree of b-splines
  # pord = order of difference matrix
  # llamba = log of lambda sequence (lambda = penalty parameter)
  
  library(JOPS)
  library(Matrix)
  library(RSpectra)
  
  # -------------------------------------------------------------------
  # create and center Y
  # -------------------------------------------------------------------
  Y = do.call(rbind, Y)
  Y = scale(Y, center = TRUE, scale = FALSE)
  meany = attr(Y, "scaled:center")
  
  # -------------------------------------------------------------------
  # create b-spline bases for each predictor variable
  # -------------------------------------------------------------------
  xx = do.call(rbind, X)
  minx = min(xx)
  maxx = max(xx)
  G = length(X)
  SS = list()
  for(g in 1:G){
    x = X[[g]]
    SS[[g]] = bbase (x, xl = minx, xr = maxx, nseg = nseg, bdeg = bdeg)
  }
  Sx = .bdiag(SS)
  eye = diag(ncol(Sx))
  nn = bdeg + nseg
  D = diff ( diag(nn), diff = pord)
  
  # -------------------------------------------------------------------
  # some constants from the data
  # -------------------------------------------------------------------
  N = nrow(Y)
  R = ncol(Y)
  P = G
  
  # -------------------------------------------------------------------
  # compute some matrices once, that we need multiple times
  # -------------------------------------------------------------------
  tSxSx = t(Sx) %*% Sx 
  tSxY = t(Sx) %*% Y
  tDD = t(D) %*% D 
  # tZZ = t(Z) %*% Z
  # itZZtZ = solve(t(Z) %*% Z) %*% t(Z)
  
  # -------------------------------------------------------------------
  # grid of lambdas 
  # -------------------------------------------------------------------
  LL = list(); for(p in 1:P){LL[[p]] = llambda}
  mygrid = expand.grid(LL)
  
  L = nrow(mygrid)
  NLL = rep(NA, L)
  ED = rep(NA, L)
  AIC = rep(NA, L)
  BIC = rep(NA, L)
  Blist = list()
  Vlist = list()
  
  # -------------------------------------------------------------------
  # Startimg values for V
  # -------------------------------------------------------------------
  YY = scale(Y)
  # M = t(YY) %*% YY
  # Msp = as(M, "dgCMatrix")
  # V = eigen( t(YY) %*% YY )$vectors[ , 1:S] # starting values
  # V = eigs_sym(Msp  , k = S)$vectors # starting values 
  V = svds(YY, k = S, nu = S, nv = S)$v
  # -------------------------------------------------------------------
  # fit model for each combination of lambdas
  # -------------------------------------------------------------------
  cat("Progress:", "\n")
  for(l in 1:L){
    # cat("This is the", l, "-th penalty values, from", L, "\n")
    if (l %% length(llambda) == 0) cat(".", "\n") else cat(".")
    loss.old = 1e8
    lams = 10 ^ mygrid[l, ]
    if(P == 1){
      Pen = lams * tDD + 1e-5 * eye
    }
    else{
      Pen = kronecker( diag(lams), tDD ) + 1e-5 * eye # small ridge penalty
    }
    
    for(iter in 1:10000){
      # -------------------------------------------------------------------
      # update B
      B = solve((tSxSx + Pen), tSxY %*% V)
      
      # -------------------------------------------------------------------
      # update V
      udv = svd(t(B) %*% tSxY) # U = Sx %*% B => t(U) = t(B) %*% tSx => dus klopt!
      V = t(udv$u[, 1:S] %*% t(udv$v[, 1:S]))
      
      # -------------------------------------------------------------------
      # expected Y and loss
      Yhat = Sx %*% B %*% t(V)  
      loss.new = sum((Y - Yhat)^2) + sum( diag( t(B) %*% Pen %*% B ) ) # ssq + trace
      
      # -------------------------------------------------------------------
      # convergence
      if (2 * (loss.old - loss.new) / (loss.old + loss.new) < 1e-6) break
      loss.old = loss.new
    }
    Blist[[l]] = B
    Vlist[[l]] = V
    
    # -------------------------------------------------------------------
    # Effective dimension
    # -------------------------------------------------------------------
    ED[l] = sum( diag( tSxSx %*% solve(tSxSx + Pen) )) + (R - S) * S # first part for B, second for V (s.t. V'V = I)
    
    # -------------------------------------------------------------------
    # AIC
    # -------------------------------------------------------------------
    RES = Y - Yhat
    sigma2 = sd(RES)^2
    nll = sum(RES^2)/(2 * sigma2) + N*R/2 * log(sqrt(2 * pi * sigma2)) # check formula probably need adaption...
    NLL[l] = nll
    AIC[l] = 2 * nll + 2 * ED[l]
    BIC[l]= 2 * nll + log(N) * ED[l]
  }
  # browser()
  # determine optimal lambda-values
  if(select == "AIC") l.opt = which.min(AIC)
  else if (select == "BIC") l.opt = which.min(BIC)
  
  Yhat = Sx %*% Blist[[l.opt]] %*% t(Vlist[[l.opt]])

  # make output list
  mydf = cbind(mygrid, NLL, ED, AIC, BIC)
  colnames(mydf) = c(paste0("lambda", 1:P),"NLL" , "ED", "AIC", "BIC")

  output = list(X = X,
                Y = Y,
                G = G,
                Sx = Sx,
                Yhat = Yhat,
                fit = mydf,
                B = Blist[[l.opt]],
                V = Vlist[[l.opt]],
                U = Sx %*% Blist[[l.opt]],
                D = D,
                Bs = Blist,
                Vs = Vlist,
                meany = meany,
                minx = minx,
                maxx = maxx,
                nseg = nseg,
                bdeg = bdeg,
                lopt = l.opt)
  class(output) = "sr3g"
  return(output)
}

plot.sr3g = function(object, dims = c(1,2), 
                      ycol = "darkgreen", xcol = "darkblue", ocol = "grey",
                      markersize = 2.5, labelsize = 3){
  library(lmap)
  library(ggplot2)
  # ----------------------------------------------------------------
  # points for observations
  # ----------------------------------------------------------------
  G = object$G # length(object$minx)
  Gnames = LETTERS[1:G]
  ynames = colnames(object$Y)
  
  ngrps = rep(NA, G)
  for(g in 1:G){
    ngrps[g] = length(object$X[[g]])
  }
  
  Y = object$Y
  meany = object$meany
  
  Sx = object$Sx
  B = object$B
  
  U = as.data.frame(as.matrix(object$U[ , dims]))
  N = nrow(U)
  colnames(U) = c("dim1", "dim2")
  U$kleur = rep(xcol, ngrps)
  
  # ----------------------------------------------------------------
  # variable axes for response variables
  # ----------------------------------------------------------------
  V = object$V[ , dims]
  R = nrow(V)
  MCy <- data.frame(labs=character(),
                    vary = integer(),
                    dim1 = double(),
                    dim2 = double(), stringsAsFactors=FALSE)
  ll = 0
  for(r in 1:R){
    lo = pretty((Y[ , r] + meany[r]))
    l.m = length(lo)
    markerlabs = paste(lo)
    
    markers = matrix(lo - meany[r], length(lo), 1)
    v = matrix(V[r, dims], nrow = 2, ncol = 1)
    markerscoord = markers %*% t(v %*% solve(t(v) %*% v))
    MCy[(ll + 1): (ll + l.m), 1] = markerlabs
    MCy[(ll + 1): (ll + l.m), 2] = r
    MCy[(ll + 1): (ll + l.m), 3:4] = markerscoord
    ll = ll + l.m
  }  
  
  # ----------------------------------------------------------------
  # plot points and variable axes
  # ----------------------------------------------------------------
  biplt = ggplot() +
    geom_point(data = U, aes(x = .data$dim1, y = .data$dim2, colour = .data$kleur), show.legend = FALSE) # , colour = ocol) 
    
  # ----------------------------------------------------------------
  # get margins of the plot
  # ----------------------------------------------------------------
  margins <- c("l" = ggplot_build(biplt)$layout$panel_scales_x[[1]]$range$range[1],
               "r" = ggplot_build(biplt)$layout$panel_scales_x[[1]]$range$range[2],
               "b" = ggplot_build(biplt)$layout$panel_scales_y[[1]]$range$range[1],
               "t" = ggplot_build(biplt)$layout$panel_scales_y[[1]]$range$range[2])
  
  # ----------------------------------------------------------------
  # plot variable axes
  # ----------------------------------------------------------------
  biplt = biplt +
    geom_abline(intercept = 0, slope = V[,2]/V[,1], colour = ycol) +
    geom_label(data = MCy, aes(x = .data$dim1, y = .data$dim2, label = labs), 
               fill = ycol, fontface = "bold", color = "white", size = markersize)
  
  
  
  # ----------------------------------------------------------------
  # add trajectories to plot for each predictor variable
  # ----------------------------------------------------------------
  ngrid = 450
  n = ncol(object$D)
  pp = 1:n
  
  ZZZ = NULL
  
  Rplts = list(); for(r in 1:R){Rplts[[r]] = ggplot()}
  ns = c(0, rep(NA, G))
  for(g in 1:G){
    ns[g+1] = length(object$X[[g]])
    p.grid = seq(object$minx , object$maxx , length = ngrid )
    Bgp = bbase (p.grid , xl = object$minx , xr = object$maxx, nseg = object$nseg, bdeg = object$bdeg)
    Z = as.matrix(Bgp %*% object$B[pp, ])
    ZZ = as.data.frame(Z); colnames(ZZ) = c("dim1", "dim2")
    ZZZ = rbind(ZZZ, ZZ[ngrid, , drop = FALSE])
    
    p.grid2 = pretty(p.grid)
    p.grid2 = p.grid2[which(p.grid2 > object$minx)]
    p.grid2 = p.grid2[which(p.grid2 < object$maxx)]
    markerlabs = paste(p.grid2)
    Bgp2 = bbase (p.grid2 , xl = object$minx , xr = object$maxx, nseg = object$nseg, bdeg = object$bdeg)
    Z2 = as.matrix(Bgp2 %*% object$B[pp, ])
    ZZ2 = as.data.frame(Z2);colnames(ZZ2) = c("dim1", "dim2") # , "labs")
    ZZ2$labs = markerlabs
    
    if( length(xcol) > 1){ xgcol = xcol[g] } else {xgcol = xcol}
    biplt = biplt + 
      geom_path(data = ZZ, aes(x = .data$dim1, y = .data$dim2), colour = xgcol, linewidth = 1) + 
      geom_label(data = ZZ2, aes(x = .data$dim1, y = .data$dim2, label = labs), 
                 fill = xgcol, fontface = "bold", color = "white", size = markersize)   
    
    for(r in 1:R){
      v = matrix(V[r, ], ncol = 1)
      Yr = Y[(ns[g]+1):sum(ns[1:g+1]) , r] + object$meany[r]
      xp = object$X[[g]]
      datadf = as.data.frame(cbind(xp, Yr)); colnames(datadf) = c("x","y")

      Zhat= Z %*% v  + object$meany[r]
      modeldf = as.data.frame(cbind(p.grid, Zhat)); colnames(modeldf) = c("x","y")

      Rplts[[r]] = Rplts[[r]] + 
        geom_point(data = datadf, aes(x = x, y = y), colour = xgcol) +
        geom_line(data = datadf, aes(x = x, y = y), linewidth = 0.5, linetype = 3, colour = xgcol) +
        geom_line(data = modeldf, aes(x = x, y = y), color = xgcol, linewidth = 1)
      
      if(g == G){
        Rplts[[r]] = Rplts[[r]] + 
        xlab("Predictor") + ylab("Response") + ggtitle(paste("Response Variable:", ynames[r])) +
        JOPS_theme()
      }
    }
    pp = pp + n
  }
  
  ZZZ = as.data.frame(ZZZ) #cbind(Z2, markerlabs))
  colnames(ZZZ) = c("dim1", "dim2") # , "labs")
  ZZZ$labs = Gnames
  
  # ----------------------------------------------------------------
  # some computations for placing variable labels of response variables
  # ----------------------------------------------------------------
  BV = V
  PP = 0
  CC = nrow(V)
  
  df2 = make.df.for.varlabels(BV = V, names = ynames, margins = margins, P = 0, R = R)
  df2$type = factor(df2$type)
  
  # variable lables for response vraaiables and impose margins.
  biplt = biplt + 
    geom_label_repel(data = df2, aes(x = .data$dim1, y = .data$dim2, label = .data$var, colour = .data$type, family = "mono", fontface = "bold"), size = labelsize, show.legend = FALSE) + 
    geom_label(data = ZZZ, aes(x = .data$dim1, y = .data$dim2, label = labs), colour = xcol, family = "mono", fontface = "bold", size = labelsize)  +
    scale_color_manual(values = c("0" = xcol, "1" = ycol)) +
    xlim(margins["l"], margins["r"]) + ylim(margins["b"],margins["t"]) +
    coord_fixed() + JOPS_theme() + theme(aspect.ratio=1) + xlab("") + ylab("")  
  
  # plt = plt  # + theme_lmda()
  # suppressWarnings(print(biplt))
  
  output = list(biplot = biplt, 
                Rplots = Rplts)
  return(output)
}