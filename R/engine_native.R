## =============================================================================
##  Native NicheCorr engine: joint penalized likelihood of the Gaussian copula
##  with negative-binomial margins, using exact discrete rectangle
##  probabilities (src/ncj_rectangle.h). Internal; the user-facing entry
##  point is nc_fit(engine = "native").
##
##  NB2 parameterization: Var(Y) = mu + mu^2/size; the manuscript's
##  overdispersion phi = 1/size.
## =============================================================================

#' Control settings for the native engine
#'
#' @param ... Any of \code{iter.max}, \code{eval.max}, \code{rel.tol},
#'   \code{x.tol} (optimizer), \code{score_step} (finite-difference step for
#'   the score), \code{quad_tol}, \code{quad_depth} (rectangle quadrature),
#'   \code{nthreads} (OpenMP threads for the likelihood), \code{gradient_tol},
#'   \code{size_bounds} (bounds on log NB size) and \code{integration_check}.
#' @return A list of settings.
#' @export
ncj_control <- function(...) {
  defaults <- list(iter.max=300L, eval.max=800L, rel.tol=1e-9,
    x.tol=1e-7, score_step=2e-4, quad_tol=1e-8, quad_depth=16L,
    nthreads=1L, gradient_tol=2e-4, size_bounds=c(-12,18),
    integration_check=TRUE)
  extra <- list(...)
  if (length(setdiff(names(extra),names(defaults)))) stop("Unknown control argument")
  defaults[names(extra)] <- extra
  if (length(defaults$size_bounds)!=2L || any(!is.finite(defaults$size_bounds)) ||
      diff(defaults$size_bounds)<=0 || any(abs(defaults$size_bounds)>25) ||
      !is.finite(defaults$score_step) || defaults$score_step<=0 ||
      defaults$quad_tol<=0 || defaults$quad_tol>=.1 ||
      defaults$quad_depth<0 || defaults$quad_depth>24 ||
      defaults$nthreads<1 || defaults$nthreads!=as.integer(defaults$nthreads))
    stop("Invalid control values")
  defaults
}

ncj_require_kernel <- function() invisible(TRUE)
ncj_counts <- function(y,n) {
  if (!is.numeric(y) || length(y)!=n || any(!is.finite(y)) ||
      any(y<0 | y!=floor(y))) stop("Counts must be finite nonnegative integers, with no missing rows")
  as.numeric(y)
}
ncj_offsets <- function(offset,n) {
  if (is.null(offset)) return(rep(0,n))
  if (!is.numeric(offset) || length(offset)!=n || any(!is.finite(offset)) || any(abs(offset)>50))
    stop("Offsets must be a finite length-n log exposure vector, with absolute values <=50")
  as.numeric(offset)
}

# Shared, UNBINNED smooth design. MEMs must be supplied using the analysis's
# prespecified graph/eigenvector selection. They are not inferred from expression.
ncj_setup <- function(x,mem=NULL,group=NULL,k=8L,bs="tp") {
  if (!requireNamespace("mgcv",quietly=TRUE)) stop("Install mgcv")
  if (!is.numeric(x) || any(!is.finite(x)) || length(x)<10L ||
      length(k)!=1L || !is.finite(k) || k<3L || k!=as.integer(k) || length(unique(x))<k)
    stop("Need finite x, integer k>=3 and at least k distinct x values")
  n <- length(x)
  if (!bs %in% c("tp","cr")) stop("This implementation supports bs='tp' or 'cr'")
  if (is.null(group)) group <- factor(rep("reference",n))
  if (length(group)!=n || anyNA(group)) stop("Invalid group")
  group <- if(is.factor(group)) droplevels(group) else factor(group)
  if (any(table(group)<k+1L)) stop("Insufficient observations per group for requested basis")
  if (is.null(mem)) mem <- matrix(numeric(0),n,0)
  mem <- as.matrix(mem)
  if (!is.numeric(mem) || nrow(mem)!=n || any(!is.finite(mem))) stop("Invalid MEM matrix")
  mc <- colMeans(mem); ms <- if(ncol(mem)) apply(mem,2,stats::sd) else numeric(0)
  if (any(ms<=0)) stop("Constant MEM column; remove it")
  mz <- if(ncol(mem)) sweep(sweep(mem,2,mc,"-"),2,ms,"/") else mem
  sm <- mgcv::smoothCon(mgcv::s(x,k=k,bs=bs), data=data.frame(x=x),
                        absorb.cons=TRUE,scale.penalty=TRUE)[[1L]]
  if (length(sm$S)!=1L) stop("Expected one penalty per smooth")
  B <- sm$X; p <- ncol(B); lev <- levels(group)
  dc <- lapply(lev[-1L],function(g) colMeans(B[group==g,,drop=FALSE]))
  names(dc) <- lev[-1L]
  st <- structure(list(n=n,x=x,mem=mem,mem_center=mc,mem_scale=ms,
    group=group,levels=lev,smooth=sm,B=B,S=sm$S[[1]],dev_center=dc,
    k=k,bs=bs),class="ncj_setup")
  design <- ncj_design(st,B,group,mz)
  if (qr(design$X,tol=1e-9)$rank<ncol(design$X) || n<=ncol(design$X)+3L)
    stop("Rank-deficient or oversized design: revise k, groups or MEM covariates")
  st$design <- design
  st
}
ncj_design <- function(setup,B,group,mem_standardized) {
  n <- nrow(B); p <- ncol(B)
  X <- matrix(1,n,1,dimnames=list(NULL,"intercept")); role <- "intercept"
  terms <- list()
  add <- function(A,names,what) {
    colnames(A) <- names
    start <- ncol(X)+1L
    X <<- cbind(X,A);role <<- c(role,rep(what,ncol(A)))
    seq.int(start,ncol(X))
  }
  for(g in setup$levels[-1L])
    add(matrix(as.numeric(group==g),n,1),paste0("group:",g),"group")
  at <- add(B,paste0("smooth:",seq_len(p)),"smooth")
  terms[["base"]] <- list(columns=at,S=setup$S)
  for(g in setup$levels[-1L]) {
    D <- sweep(B,2,setup$dev_center[[g]],"-")*as.numeric(group==g)
    at <- add(D,paste0("dev:",g,":",seq_len(p)),"dev")
    terms[[paste0("dev:",g)]] <- list(columns=at,S=setup$S)
  }
  if(ncol(mem_standardized))
    add(mem_standardized,paste0("mem:",seq_len(ncol(mem_standardized))),"mem")
  list(X=X,role=role,terms=terms)
}
ncj_model <- function(setup,rho_mode=c("full","constant","group_equal","group_shape")) {
  rho_mode <- match.arg(rho_mode)
  if(rho_mode %in% c("group_equal","group_shape") && length(setup$levels)<2L)
    stop("Group comparison requires at least two groups")
  d <- setup$design
  drop <- switch(rho_mode,full=character(0),constant=c("smooth","dev"),
                 group_equal=c("group","dev"),group_shape="dev")
  keep <- which(!d$role %in% drop)
  p <- ncol(d$X); pr <- length(keep)
  index <- list(mu1=seq_len(p),mu2=p+seq_len(p),rho=2L*p+seq_len(pr),
                logsize=2L*p+pr+seq_len(2L))
  nam <- c(paste0("mu1/",colnames(d$X)),paste0("mu2/",colnames(d$X)),
           paste0("rho/",colnames(d$X)[keep]),"logsize1","logsize2")
  terms <- list()
  for(which in c("mu1","mu2","rho")) for(tn in names(d$terms)) {
    t <- d$terms[[tn]]
    used <- if(which=="rho") match(t$columns,keep) else t$columns
    if(all(is.na(used))) next
    if(anyNA(used)) stop("Partial smooth removal is not implemented")
    terms[[paste(which,tn,sep=".")]] <- list(columns=index[[which]][used],S=t$S)
  }
  list(Xmu=d$X,Xrho=d$X[,keep,drop=FALSE],rho_keep=keep,
       rho_mode=rho_mode,index=index,names=nam,terms=terms,npar=length(nam))
}
ncj_lambdas <- function(lambda,setup) {
  # One value, three predictor-specific values, or every named smooth penalty.
  full <- ncj_model(setup,"full")
  tn <- names(full$terms)
  if(!is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)) || any(lambda<0))
    stop("lambda must contain finite nonnegative penalty multipliers")
  if(length(lambda)==1L) return(stats::setNames(rep(as.numeric(lambda),length(tn)),tn))
  if(length(lambda)==3L && (is.null(names(lambda)) || setequal(names(lambda),c("mu1","mu2","rho")))) {
    if(is.null(names(lambda))) names(lambda) <- c("mu1","mu2","rho")
    return(stats::setNames(vapply(tn,function(t) lambda[[strsplit(t,".",fixed=TRUE)[[1]][1]]],numeric(1)),tn))
  }
  if(is.null(names(lambda)) || !setequal(names(lambda),tn))
    stop("Supply one lambda, c(mu1=...,mu2=...,rho=...), or all smooth names")
  lambda[tn]
}
ncj_penalty <- function(model,lambda) {
  P <- matrix(0,model$npar,model$npar)
  for(nm in names(model$terms)) {
    t <- model$terms[[nm]]; ii <- t$columns
    P[ii,ii] <- P[ii,ii]+lambda[[nm]]*t$S
  }
  P
}

# NB2: Var(Y|x)=mu+mu^2/size; manuscript overdispersion phi=1/size.
# Both tails are calculated to avoid subtracting probabilities close to one.
ncj_margin <- function(y,eta,logsize) {
  if(any(!is.finite(eta)) || any(abs(eta)>40) || !is.finite(logsize) || abs(logsize)>28)
    stop("Numerically unsupported mean or dispersion predictor")
  mu <- exp(eta); size <- exp(logsize)
  quantile_at <- function(v) {
    lf <- stats::pnbinom(v,size=size,mu=mu,log.p=TRUE)
    ls <- stats::pnbinom(v,size=size,mu=mu,lower.tail=FALSE,log.p=TRUE)
    use <- lf<=log(.5)
    z <- numeric(length(v))
    z[use] <- stats::qnorm(lf[use],log.p=TRUE)
    z[!use] <- stats::qnorm(ls[!use],lower.tail=FALSE,log.p=TRUE)
    z
  }
  list(a=quantile_at(y-1),b=quantile_at(y),
       lp=stats::dnbinom(y,size=size,mu=mu,log=TRUE))
}
ncj_rect <- function(m1,m2,eta_rho,control) {
  rho <- tanh(eta_rho)
  ans <-   .ncj_rectangles_cpp(m1$a,m1$b,m2$a,m2$b,m1$lp,m2$lp,rho,
     control$quad_tol,as.integer(control$quad_depth),as.integer(control$nthreads))
  if(any(ans$status!=0L) || any(!is.finite(ans$logpmf)))
    stop("Discrete rectangle evaluation failed; inspect extreme parameters or increase quadrature depth/accuracy")
  as.numeric(ans$logpmf)
}
ncj_eval <- function(y1,y2,eta1,eta2,logsize,eta_rho,control,score=FALSE) {
  m1 <- ncj_margin(y1,eta1,logsize[1]);m2 <- ncj_margin(y2,eta2,logsize[2])
  lp <- ncj_rect(m1,m2,eta_rho,control)
  if(!score) return(list(logpmf=lp))
  h <- control$score_step
  s1 <- (ncj_rect(ncj_margin(y1,eta1+h,logsize[1]),m2,eta_rho,control)-
         ncj_rect(ncj_margin(y1,eta1-h,logsize[1]),m2,eta_rho,control))/(2*h)
  s2 <- (ncj_rect(m1,ncj_margin(y2,eta2+h,logsize[2]),eta_rho,control)-
         ncj_rect(m1,ncj_margin(y2,eta2-h,logsize[2]),eta_rho,control))/(2*h)
  sz1 <- (ncj_rect(ncj_margin(y1,eta1,logsize[1]+h),m2,eta_rho,control)-
          ncj_rect(ncj_margin(y1,eta1,logsize[1]-h),m2,eta_rho,control))/(2*h)
  sz2 <- (ncj_rect(m1,ncj_margin(y2,eta2,logsize[2]+h),eta_rho,control)-
          ncj_rect(m1,ncj_margin(y2,eta2,logsize[2]-h),eta_rho,control))/(2*h)
  sr <- (ncj_rect(m1,m2,eta_rho+h,control)-ncj_rect(m1,m2,eta_rho-h,control))/(2*h)
  list(logpmf=lp,score=cbind(mu1=s1,mu2=s2,rho=sr,logsize1=sz1,logsize2=sz2))
}

# Marginal NB fits are used ONLY as initial values; all parameters are reestimated
# by the joint objective below. They can be cached by gene/design/lambda as starts.
ncj_marginal_start <- function(y,X,P,offset,control) {
  p <- ncol(X); mu0 <- max(mean(y/exp(offset)),1e-4)
  v <- stats::var(y); s0 <- if(v>mean(y)) mean(y)^2/(v-mean(y)) else 100
  init <- c(log(mu0),rep(0,p-1L),log(max(.1,min(s0,100))))
  fn <- function(b) {
    eta <- drop(X%*%b[seq_len(p)])+offset
    if(any(abs(eta)>40)) return(Inf)
    val <- -sum(stats::dnbinom(y,size=exp(b[p+1L]),mu=exp(eta),log=TRUE))+
      .5*sum(b[seq_len(p)]*(P%*%b[seq_len(p)]))
    val/length(y)
  }
  gr <- function(b) {
    eta <- drop(X%*%b[seq_len(p)])+offset;mu <- exp(eta); s <- exp(b[p+1L])
    sm <- (y-mu)/(1+mu/s)
    sz <- s*(digamma(y+s)-digamma(s)+log(s)+1-log(s+mu)-(s+y)/(s+mu))
    c(-drop(crossprod(X,sm))+drop(P%*%b[seq_len(p)]),-sum(sz))/length(y)
  }
  bounds <- control$size_bounds
  fit <- stats::nlminb(init,fn,gr,lower=c(rep(-Inf,p),bounds[1]),
    upper=c(rep(Inf,p),bounds[2]),control=list(iter.max=control$iter.max,eval.max=control$eval.max,rel.tol=control$rel.tol))
  if(!is.finite(fit$objective)) stop("Failed marginal initial fit")
  fit$par
}

ncj_problem <- function(y1,y2,model,lambda,offset1,offset2,control,rows) {
  X <- model$Xmu[rows,,drop=FALSE];R <- model$Xrho[rows,,drop=FALSE]
  yy1 <- y1[rows];yy2 <- y2[rows];o1 <- offset1[rows];o2 <- offset2[rows]
  P <- ncj_penalty(model,lambda); ix <- model$index; n <- length(rows)
  last <- NULL; cached <- NULL
  evaluate <- function(b,score=FALSE) {
    if(is.null(last) || !identical(as.numeric(b),last) || (score && is.null(cached$score))) {
      result <- ncj_eval(yy1,yy2,drop(X%*%b[ix$mu1])+o1,
        drop(X%*%b[ix$mu2])+o2,b[ix$logsize],drop(R%*%b[ix$rho]),control,score)
      last <<- as.numeric(b);cached <<- result
    }
    cached
  }
  fn <- function(b) {
    ans <- tryCatch(evaluate(b),error=function(e) NULL)
    if(is.null(ans)) return(Inf)
    (-sum(ans$logpmf)+.5*sum(b*(P%*%b)))/n
  }
  gr <- function(b) {
    ans <- evaluate(b,TRUE);s <- ans$score
    g <- numeric(model$npar)
    g[ix$mu1] <- -crossprod(X,s[,1]);g[ix$mu2] <- -crossprod(X,s[,2])
    g[ix$rho] <- -crossprod(R,s[,3]);g[ix$logsize] <- -colSums(s[,4:5,drop=FALSE])
    (g+drop(P%*%b))/n
  }
  list(fn=fn,gr=gr,evaluate=evaluate,P=P,X=X,R=R,n=n)
}

ncj_fit <- function(y1,y2,setup,lambda=1,rho_mode="full",offset1=NULL,offset2=NULL,
                    start=NULL,control=ncj_control(),hessian=FALSE,rows=NULL) {
  ncj_require_kernel()
  y1 <- ncj_counts(y1,setup$n);y2 <- ncj_counts(y2,setup$n)
  offset1 <- ncj_offsets(offset1,setup$n);offset2 <- ncj_offsets(offset2,setup$n)
  if(is.null(rows)) rows <- seq_len(setup$n)
  if(!is.numeric(rows) || anyNA(rows) || any(rows!=as.integer(rows)) ||
      any(rows<1 | rows>setup$n) || anyDuplicated(rows)) stop("Invalid fitting rows")
  if(length(rows)<=ncol(setup$design$X)+3L || sum(y1[rows])==0 || sum(y2[rows])==0)
    stop("Insufficient information: too few rows or an all-zero gene")
  model <- ncj_model(setup,rho_mode); lambda <- ncj_lambdas(lambda,setup)
  if(qr(model$Xmu[rows,,drop=FALSE],tol=1e-9)$rank<ncol(model$Xmu) ||
     qr(model$Xrho[rows,,drop=FALSE],tol=1e-9)$rank<ncol(model$Xrho))
    stop("Training design is rank deficient")
  pr <- ncj_problem(y1,y2,model,lambda,offset1,offset2,control,rows)
  ix <- model$index
  if(is.null(start)) {
    b1 <- ncj_marginal_start(y1[rows],pr$X,pr$P[ix$mu1,ix$mu1],offset1[rows],control)
    b2 <- ncj_marginal_start(y2[rows],pr$X,pr$P[ix$mu2,ix$mu2],offset2[rows],control)
    start <- numeric(model$npar)
    start[ix$mu1] <- b1[-length(b1)];start[ix$mu2] <- b2[-length(b2)]
    start[ix$logsize] <- c(utils::tail(b1,1),utils::tail(b2,1))
  } else {
    if(is.null(names(start))) {
      if(length(start)!=model$npar) stop("Invalid start length")
    } else {
      prior <- start;start <- stats::setNames(numeric(model$npar),model$names)
      use <- intersect(names(prior),model$names);start[use] <- prior[use]
      if(!all(c("logsize1","logsize2") %in% use)) stop("Warm start must contain both dispersions")
    }
  }
  names(start) <- model$names
  lower <- rep(-Inf,model$npar);upper <- rep(Inf,model$npar)
  lower[ix$logsize] <- control$size_bounds[1];upper[ix$logsize] <- control$size_bounds[2]
  if(any(!is.finite(start)) || any(start<lower | start>upper) || !is.finite(pr$fn(start)))
    stop("Initial joint parameters are invalid")
  opt <- stats::nlminb(start,pr$fn,pr$gr,lower=lower,upper=upper,
    control=list(iter.max=control$iter.max,eval.max=control$eval.max,
      rel.tol=control$rel.tol,x.tol=control$x.tol))
  beta <- opt$par;names(beta) <- model$names
  val <- pr$evaluate(beta,TRUE); grad <- pr$gr(beta)
  projected <- grad
  projected[beta<=lower+1e-7 & grad>0] <- 0
  projected[beta>=upper-1e-7 & grad<0] <- 0
  boundary <- any(beta[ix$logsize]-lower[ix$logsize]<1e-5 |
                  upper[ix$logsize]-beta[ix$logsize]<1e-5)
  eta_rho <- drop(model$Xrho[rows,,drop=FALSE]%*%beta[ix$rho])
  boundary <- boundary || any(abs(tanh(eta_rho))>0.9999)
  discrepancy <- NA_real_
  if(control$integration_check) {
    # The kernel cannot deliver relative accuracy much below ~1e-9 when |rho| is
    # near 1 (normal-quantile error is amplified by rho/sqrt(1-rho^2)), and its
    # adaptive rule halves the tolerance at every bisection. A check tolerance of
    # 0.01*quad_tol (1e-11 for quad_tol=1e-9) therefore exhausted the depth on
    # ordinary cells and aborted the fit. Floor it, allow full depth, and treat a
    # failed check as non-convergence rather than an error or a silent pass.
    tight <- control
    tight$quad_tol <- max(control$quad_tol*.1,1e-9)
    tight$quad_depth <- 24L
    tighter <- tryCatch(ncj_eval(y1[rows],y2[rows],drop(pr$X%*%beta[ix$mu1])+offset1[rows],
      drop(pr$X%*%beta[ix$mu2])+offset2[rows],beta[ix$logsize],eta_rho,tight),
      error=function(e) NULL)
    discrepancy <- if(is.null(tighter)) Inf else max(abs(tighter$logpmf-val$logpmf))
  }
  converged <- opt$convergence==0L && max(abs(projected))<=control$gradient_tol &&
    !boundary && (is.na(discrepancy) || discrepancy<1e-5)
  H <- V <- NULL
  if(hessian) {
    H <- stats::optimHess(beta,pr$fn,pr$gr)*length(rows);H <- (H+t(H))/2
    ee <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
    if(min(ee)>max(ee)*1e-10) V <- chol2inv(chol(H))
  }
  structure(list(coefficients=beta,loglik=sum(val$logpmf),
    penloglik=sum(val$logpmf)-.5*sum(beta*(pr$P%*%beta)),
    lambda=lambda,model=model,setup=setup,
    size=stats::setNames(exp(beta[ix$logsize]),c("size1","size2")),
    phi=stats::setNames(exp(-beta[ix$logsize]),c("phi1","phi2")),offset1=offset1,offset2=offset2,rows=rows,
    converged=converged,optimizer=opt,max_mean_score=max(abs(projected)),
    boundary=boundary,integration_discrepancy=discrepancy,hessian=H,
    covariance=V,control=control),class="ncj_fit")
}

ncj_new_design <- function(setup,x=NULL,mem=NULL,group=NULL) {
  if(is.null(x)) {
    if(!is.null(mem) || !is.null(group)) stop("Supply x for new-data prediction")
    return(setup$design$X)
  }
  if(!is.numeric(x) || any(!is.finite(x))) stop("Invalid prediction x")
  n <- length(x)
  if(is.null(group)) {
    if(length(setup$levels)>1L) stop("Supply prediction group")
    group <- rep(setup$levels[1],n)
  }
  if(length(group)!=n || anyNA(group) || any(!as.character(group) %in% setup$levels))
    stop("Invalid prediction groups")
  if(length(setup$mem_center)) {
    mem <- as.matrix(mem)
    if(!is.numeric(mem) || nrow(mem)!=n || ncol(mem)!=length(setup$mem_center) || any(!is.finite(mem)))
      stop("Supply MEM values for every new prediction row")
    mz <- sweep(sweep(mem,2,setup$mem_center,"-"),2,setup$mem_scale,"/")
  } else mz <- matrix(numeric(0),n,0)
  B <- mgcv::PredictMat(setup$smooth,data.frame(x=x))
  ncj_design(setup,B,as.character(group),mz)$X
}
ncj_predict <- function(fit,x=NULL,mem=NULL,group=NULL,offset1=NULL,offset2=NULL,
                         interval=FALSE,level=.95) {
  X <- ncj_new_design(fit$setup,x,mem,group);ix <- fit$model$index;b <- fit$coefficients
  if(is.null(x)) {
    o1 <- if(is.null(offset1)) fit$offset1 else ncj_offsets(offset1,nrow(X))
    o2 <- if(is.null(offset2)) fit$offset2 else ncj_offsets(offset2,nrow(X))
  } else {
    # Explicit offsets are required if training used a nonzero exposure offset.
    if((is.null(offset1) && any(fit$offset1!=0)) || (is.null(offset2) && any(fit$offset2!=0)))
      stop("Supply prediction log exposure offsets")
    o1 <- ncj_offsets(offset1,nrow(X));o2 <- ncj_offsets(offset2,nrow(X))
  }
  eta <- drop(X[,fit$model$rho_keep,drop=FALSE]%*%b[ix$rho])
  out <- data.frame(mu1=exp(drop(X%*%b[ix$mu1])+o1),mu2=exp(drop(X%*%b[ix$mu2])+o2),
             eta_rho=eta,rho=tanh(eta),size1=unname(fit$size[1]),size2=unname(fit$size[2]))
  if(interval) {
    if(!fit$converged || is.null(fit$covariance))
      stop("Intervals require a converged fit with hessian=TRUE and positive definite information")
    if(length(level)!=1L || !is.finite(level) || level<=0 || level>=1)
      stop("level must lie in (0,1)")
    XR <- X[,fit$model$rho_keep,drop=FALSE]
    vr <- rowSums((XR%*%fit$covariance[ix$rho,ix$rho,drop=FALSE])*XR)
    if(any(vr < -1e-10)) stop("Invalid predictive variance")
    se <- sqrt(pmax(vr,0));q <- stats::qnorm((1+level)/2)
    out$eta_rho_se <- se
    out$rho_lower <- tanh(eta-q*se);out$rho_upper <- tanh(eta+q*se)
    attr(out,"interval_method") <- "Pointwise penalized-information approximation, conditional on lambda and independent cells"
  }
  out
}

#' Choose the native-engine penalty by cross-validated joint likelihood
#'
#' Selects \code{lambda} for \code{nc_fit(engine = "native")} by held-out
#' joint negative log-likelihood over prespecified folds (use spatial blocks).
#' Choose it on data independent of the pairs to be tested.
#'
#' @param y1,y2 Counts.
#' @param setup Output of \code{ncj_setup()} (internal; build it with
#'   \code{NicheCorr:::ncj_setup(x, mem, group, k)}).
#' @param lambda_grid List of candidate \code{lambda} values.
#' @param folds Fold label per cell.
#' @param rho_mode,offset1,offset2,control Model options.
#' @return List with the selected \code{lambda} and fold losses.
#' @export
ncj_cv <- function(y1,y2,setup,lambda_grid,folds,rho_mode="full",offset1=NULL,
                   offset2=NULL,control=ncj_control()) {
  if(!is.list(lambda_grid) || !length(lambda_grid)) stop("lambda_grid must be a nonempty list")
  if(length(folds)!=setup$n || anyNA(folds) || length(unique(folds))<2L)
    stop("Supply a prespecified length-n fold assignment with at least two folds")
  y1 <- ncj_counts(y1,setup$n);y2 <- ncj_counts(y2,setup$n)
  o1 <- ncj_offsets(offset1,setup$n);o2 <- ncj_offsets(offset2,setup$n)
  grids <- lapply(lambda_grid,ncj_lambdas,setup=setup)
  losses <- matrix(NA_real_,length(grids),length(unique(folds)))
  for(j in seq_along(grids)) for(f in seq_along(unique(folds))) {
    test <- which(folds==unique(folds)[f]);train <- which(folds!=unique(folds)[f])
    # lambda is on the summed loglik scale; preserve relative penalty in folds.
    fit <- ncj_fit(y1,y2,setup,lambda=grids[[j]]*length(train)/setup$n,
       rho_mode=rho_mode,offset1=o1,offset2=o2,control=control,rows=train)
    if(!fit$converged) stop("A CV fit did not converge; no failed folds are silently dropped")
    pred <- ncj_predict(fit)
    ev <- ncj_eval(y1[test],y2[test],log(pred$mu1[test]),log(pred$mu2[test]),
      log(fit$size),pred$eta_rho[test],control)
    losses[j,f] <- -sum(ev$logpmf)
  }
  totals <- rowSums(losses);best <- which.min(totals)
  list(lambda=grids[[best]],index=best,loss=totals,fold_loss=losses,
       method="held-out joint negative log likelihood",folds=folds)
}

ncj_simulate <- function(fit,seed=NULL) {
  if(!is.null(seed)) set.seed(seed)
  pr <- ncj_predict(fit);n <- nrow(pr)
  z1 <- stats::rnorm(n);z2 <- pr$rho*z1+sqrt((1-pr$rho)*(1+pr$rho))*stats::rnorm(n)
  to_count <- function(z,mu,size) {
    ans <- numeric(length(z));lower <- z<=0
    ans[lower] <- stats::qnbinom(stats::pnorm(z[lower],log.p=TRUE),
        size=size,mu=mu[lower],log.p=TRUE)
    ans[!lower] <- stats::qnbinom(stats::pnorm(z[!lower],lower.tail=FALSE,log.p=TRUE),
        size=size,mu=mu[!lower],lower.tail=FALSE,log.p=TRUE)
    ans
  }
  data.frame(y1=to_count(z1,pr$mu1,fit$size[1]),y2=to_count(z2,pr$mu2,fit$size[2]))
}

# Plug-in parametric bootstrap, conditional independence across rows assumed.
# The same fitting/selection procedure is repeated for every replicate.
# MEM covariates adjust predictors; they do NOT define a residual spatial model.
ncj_test <- function(y1,y2,setup,lambda=1,null="constant",B=199L,seed=NULL,
    offset1=NULL,offset2=NULL,lambda_grid=NULL,folds=NULL,control=ncj_control()) {
  if(!null %in% c("constant","group_equal","group_shape")) stop("Invalid scientific null")
  if(length(B)!=1L || !is.finite(B) || B<1 || B!=as.integer(B)) stop("B must be a positive integer")
  if(!is.null(seed)) set.seed(seed)
  compare <- function(a,b) {
    cv <- if(!is.null(lambda_grid)) ncj_cv(a,b,setup,lambda_grid,folds,
      offset1=offset1,offset2=offset2,control=control) else NULL
    lam <- if(is.null(cv)) lambda else cv$lambda
    nfit <- ncj_fit(a,b,setup,lambda=lam,rho_mode=null,offset1=offset1,
                      offset2=offset2,control=control)
    if(!nfit$converged) stop("Null fit did not converge; bootstrap aborted")
    afit <- ncj_fit(a,b,setup,lambda=lam,rho_mode="full",offset1=offset1,
                     offset2=offset2,start=nfit$coefficients,control=control)
    if(!afit$converged) stop("Alternative fit did not converge; bootstrap aborted")
    if(afit$penloglik<nfit$penloglik-1e-6*max(1,abs(nfit$penloglik)))
      stop("Alternative objective is inferior to nested null: optimization failure")
    # This is NOT assigned a chi-square reference distribution.
    T <- max(0,2*(afit$loglik-nfit$loglik))
    list(null=nfit,full=afit,T=T,cv=cv)
  }
  observed <- compare(y1,y2);boot <- numeric(B)
  for(b in seq_len(B)) {
    sim <- ncj_simulate(observed$null)
    boot[b] <- compare(sim$y1,sim$y2)$T
  }
  list(statistic=observed$T,p.value=(1+sum(boot>=observed$T))/(B+1),
    bootstrap=boot,B=B,null=observed$null,full=observed$full,cv=observed$cv,
    method="pair-specific fitted-null parametric bootstrap; ties included",
    statistic_definition="positive part of twice the unpenalized joint loglik improvement from penalized fits")
}

# Memory-bounded pair iteration. All joint fits still reevaluate both marginals.
# Only designs are shared; fitted nuisance parameters are never silently frozen.
ncj_pairs <- function(counts,pairs,setup,lambda=1,offset=NULL,control=ncj_control(),
                       callback=NULL) {
  counts <- as.matrix(counts)
  if(!is.numeric(counts) || nrow(counts)!=setup$n || any(!is.finite(counts)) ||
      any(counts<0 | counts!=floor(counts))) stop("Invalid raw count matrix")
  if(!is.data.frame(pairs) || !all(c("i","j") %in% names(pairs)) ||
      !nrow(pairs) || anyNA(pairs$i) || anyNA(pairs$j) ||
      any(pairs$i!=as.integer(pairs$i) | pairs$j!=as.integer(pairs$j)) ||
      any(pairs$i<1 | pairs$j<1 | pairs$i>ncol(counts) | pairs$j>ncol(counts) | pairs$i==pairs$j))
    stop("Supply a finite block of valid gene-pair indices")
  offset <- ncj_offsets(offset,setup$n)
  answer <- if(is.null(callback)) vector("list",nrow(pairs)) else NULL
  for(p in seq_len(nrow(pairs))) {
    fit <- ncj_fit(counts[,pairs$i[p]],counts[,pairs$j[p]],setup,lambda=lambda,
                    offset1=offset,offset2=offset,control=control)
    if(is.null(callback)) answer[[p]] <- fit else callback(p,pairs[p,],fit)
  }
  invisible(answer)
}
