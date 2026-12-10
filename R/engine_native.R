## =============================================================================
##  Shared model setup for the closed-form screen (engine_screen.R): spline
##  design, penalties, NB margins and marginal starting values. Internal.
##  Full model fits use GJRM (see nc_fit()).
##
##  NB2 parameterization: Var(Y) = mu + mu^2/size; the manuscript's
##  overdispersion phi = 1/size.
## =============================================================================

#' Control settings for the internal model setup
#'
#' @param ... Any of \code{iter.max}, \code{eval.max}, \code{rel.tol},
#'   \code{x.tol} (optimizer), \code{score_step} (finite-difference step for
#'   the score), \code{quad_tol}, \code{quad_depth} (rectangle quadrature),
#'   \code{nthreads} (OpenMP threads for the likelihood), \code{gradient_tol},
#'   \code{size_bounds} (bounds on log NB size) and \code{integration_check}.
#' @return A list of settings.
#' @noRd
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