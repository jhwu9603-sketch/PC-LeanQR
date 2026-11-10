# Full-loop C++ sampler with an independent R reference implementation.
# Source this file to load functions only. No working directory or priors change.
.pc_leanqr_cpp <- local({
  paths <- Filter(function(z) is.character(z) && length(z)==1L,
                  lapply(sys.frames(), function(z) z$ofile))
  path <- if(length(paths)) tail(paths,1L)[[1L]] else "PC_LeanQR.R"
  kernel <- file.path(dirname(normalizePath(path,mustWork=FALSE)),"pc_leanqr.cpp")
  cache <- new.env(parent=globalenv()); loaded <- FALSE
  function() {
    if(!loaded) {
      for(pkg in c("Rcpp","RcppArmadillo","GIGrvg"))
        if(!requireNamespace(pkg,quietly=TRUE)) stop("Required package: ",pkg)
      if(!file.exists(kernel)) stop("Missing C++ source: ",kernel)
      old <- Sys.getenv(c("PKG_CPPFLAGS","PKG_CXXFLAGS","PKG_LIBS"),unset=NA_character_)
      on.exit(for(nm in names(old)) {
        if(is.na(old[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv,setNames(list(old[[nm]]),nm))
      },add=TRUE)
      flags <- if(is.na(old[["PKG_CXXFLAGS"]])) "" else old[["PKG_CXXFLAGS"]]
      Sys.setenv(PKG_CXXFLAGS=paste(flags,"-ffp-contract=off"))
      if(identical(Sys.info()[["sysname"]],"Darwin") && nzchar(Sys.which("xcrun"))) {
        sdk <- suppressWarnings(system2("xcrun","--show-sdk-path",stdout=TRUE,stderr=FALSE))
        if(length(sdk)==1L) {
          headers <- file.path(sdk,"usr/include/c++/v1")
          if(file.exists(file.path(headers,"cmath")))
            Sys.setenv(PKG_CPPFLAGS=paste(if(is.na(old[["PKG_CPPFLAGS"]])) "" else old[["PKG_CPPFLAGS"]],
                                        "-isystem",shQuote(headers)))
        }
        # Some binary R installations contain the Fortran runtime but omit
        # the unversioned linker names and the standalone gfortran toolchain.
        # Supply temporary linker aliases to R's OWN libraries; install nothing.
        runtime <- file.path(R.home("lib"),c("libgfortran.5.dylib","libquadmath.0.dylib"))
        if(all(file.exists(runtime))) {
          libdir <- tempfile("pc-leanqr-link-"); dir.create(libdir)
          on.exit(unlink(libdir,recursive=TRUE),add=TRUE)
          if(!all(file.symlink(runtime,file.path(libdir,c("libgfortran.dylib","libquadmath.dylib")))))
            stop("Cannot create temporary Fortran runtime linker aliases.")
          Sys.setenv(PKG_LIBS=paste(if(is.na(old[["PKG_LIBS"]])) "" else old[["PKG_LIBS"]],
                                   paste0("-L",shQuote(libdir))))
        }
      }
      Rcpp::sourceCpp(kernel,env=cache,showOutput=FALSE)
      loaded <<- TRUE
    }
    cache
  }
})

.pc_leanqr_priors <- function(prior=list()) {
  out <- list(slab_shape=3, slab_rate=32, ratio_shape=2, ratio_rate=1e-4,
              q_a=1, q_b=1, theta_shape=2, theta_rate=1, intercept_var=100)
  if(!is.list(prior) || (length(prior) && (is.null(names(prior)) ||
      any(!names(prior) %in% names(out)) || anyDuplicated(names(prior)))))
    stop("prior must be a uniquely named list of known hyperparameters.")
  out[names(prior)] <- prior
  if(!all(vapply(out,function(v) is.numeric(v) && length(v)==1L && is.finite(v) && v>0,TRUE)))
    stop("All prior hyperparameters must be finite and positive.")
  out
}

# A deterministic Gaussian map also used to test the sampling covariance.
.pc_leanqr_gaussian <- function(design,weights,response,variances,method="chol",
                                 normals=NULL,observation_normals=NULL) {
  k <- ncol(design); n <- nrow(design)
  if(!k) return(numeric())
  if(method=="chol") {
    Q <- crossprod(design,weights*design)+diag(1/variances,k)
    U <- chol(Q)
    mu <- backsolve(U,forwardsolve(t(U),crossprod(design,weights*response)))
    if(is.null(normals)) normals <- rnorm(k)
    return(drop(mu+backsolve(U,normals)))
  }
  L <- sqrt(weights)*design
  C <- tcrossprod(sweep(L,2,sqrt(variances),"*"))+diag(n)
  U <- chol(C)
  if(is.null(normals)) normals <- rnorm(k)
  if(is.null(observation_normals)) observation_normals <- rnorm(n)
  b0 <- sqrt(variances)*normals
  v <- backsolve(U,forwardsolve(t(U),sqrt(weights)*response-drop(L%*%b0)-observation_normals))
  drop(b0+variances*drop(crossprod(L,v)))
}

# Integrating u out of the existing Skinny target gives this alpha log density.
# B remains fixed during this update; it is NOT omitted from the target.
.pc_leanqr_alpha_log <- function(alpha,response_without_active,B,theta,tau,prior_var) {
  d <- response_without_active-alpha
  -alpha^2/(2*prior_var)-sum(sqrt(d^2+B)+(2*tau-1)*d)/(2*theta)
}
.pc_leanqr_alpha_slice <- function(alpha,response_without_active,B,theta,tau,prior_var,width) {
  logf <- function(a) .pc_leanqr_alpha_log(a,response_without_active,B,theta,tau,prior_var)
  height <- logf(alpha)-rexp(1)
  left <- alpha-width*runif(1); right <- left+width
  # Unlimited stepping out is valid here: the proper normal prior bounds slices.
  steps <- 0L
  while(logf(left)>height) {left <- left-width; steps <- steps+1L; if(steps>1e6) stop("Slice expansion failed.")}
  while(logf(right)>height) {right <- right+width; steps <- steps+1L; if(steps>1e6) stop("Slice expansion failed.")}
  repeat {
    a <- runif(1,left,right)
    if(logf(a)>=height) return(a)
    if(a<alpha) left <- a else right <- a
    steps <- steps+1L
    if(steps>1e6) stop("Slice shrinkage failed.")
  }
}

.pc_leanqr_reference <- function(x,y,tau,nburn,nsave,state,prior,joint,collapsed,
                                  gaussian_backend,woodbury_switch,slice_width,store_u) {
  n <- nrow(x); p <- ncol(x); ntot <- nburn+nsave
  beta <- state$beta; Z <- state$Z; u <- state$u; theta <- state$theta
  slab <- state$slab; ratio <- state$ratio; qn <- state$qn; alpha <- state$alpha
  phi1 <- (1-2*tau)/(tau*(1-tau)); phi2sq <- 2/(tau*(1-tau))
  bd <- zd <- matrix(0,p,nsave)
  ud <- if(store_u) matrix(0,n,nsave) else NULL
  records <- matrix(0,nsave,10)
  nchol <- nwood <- 0L
  for(it in seq_len(ntot)) {
    A <- which(Z==1L); I <- which(Z==0L); s <- length(A)
    SA <- sum(beta[A]^2); BI <- sum(beta[I]^2)
    slab <- 1/rgamma(1,prior$slab_shape+p/2,rate=prior$slab_rate+(SA+BI/ratio)/2)
    ratio <- 1/rgamma(1,prior$ratio_shape+length(I)/2,rate=prior$ratio_rate+BI/(2*slab))
    spike <- ratio*slab
    w <- 1/(theta*phi2sq*u); sw <- sum(w)
    XA <- x[,A,drop=FALSE]
    method <- if(gaussian_backend=="auto") if(s+as.integer(joint)>woodbury_switch*n) "woodbury" else "chol" else gaussian_backend
    if(joint) {
      draw <- .pc_leanqr_gaussian(cbind(1,XA),w,y-phi1*u,c(prior$intercept_var,rep(slab,s)),method)
      alpha <- draw[1L]; beta[A] <- draw[-1L]
    } else {
      vv <- 1/(1/prior$intercept_var+sw)
      alpha <- rnorm(1,vv*sum(w*(y-drop(XA%*%beta[A])-phi1*u)),sqrt(vv))
    }
    beta[I] <- rnorm(length(I),0,sqrt(1/(sw+1/spike)))
    if(!joint && s) beta[A] <- .pc_leanqr_gaussian(XA,w,y-alpha-phi1*u,rep(slab,s),method)
    if(joint || s) {if(method=="chol") nchol <- nchol+1L else nwood <- nwood+1L}
    active_fit <- drop(XA%*%beta[A]); BI <- sum(beta[I]^2)
    # Partially collapsed block: alpha marginal update, then immediately u.
    if(collapsed) alpha <- .pc_leanqr_alpha_slice(alpha,y-active_fit,BI,theta,tau,prior$intercept_var,slice_width)
    d <- y-alpha-active_fit
    chi <- (d^2+BI)/(theta*phi2sq); psi <- (phi1^2/phi2sq+2)/theta
    u <- vapply(chi,function(v) GIGrvg::rgig(1,.5,v,psi),0.0)
    theta <- 1/rgamma(1,prior$theta_shape+1.5*n,
                      rate=prior$theta_rate+sum(u)+sum(((d-phi1*u)^2+BI)/u)/(2*phi2sq))
    w <- 1/(theta*phi2sq*u); sw <- sum(w)
    residual <- y-alpha-phi1*u-active_fit
    vi <- 1/(sw+1/spike)
    odds0 <- qlogis(qn)+.5*log1p(spike*sw)
    for(j in seq_len(p)) {
      xj <- x[,j]; minus <- residual+Z[j]*beta[j]*xj
      h <- sum(w*xj*minus); dj <- sum(w*xj^2)
      va <- 1/(dj+1/slab); ma <- va*h
      Z[j] <- rbinom(1,1,plogis(odds0-.5*log1p(slab*dj)+.5*h*ma))
      beta[j] <- if(Z[j]) rnorm(1,ma,sqrt(va)) else rnorm(1,0,sqrt(vi))
      residual <- minus-Z[j]*beta[j]*xj
    }
    qn <- rbeta(1,prior$q_a+sum(Z),prior$q_b+p-sum(Z))
    if(it>nburn) {
      k <- it-nburn; bd[,k] <- beta; zd[,k] <- Z
      if(store_u) ud[,k] <- u
      rb <- sum(w*(residual+alpha))/(sw+1/prior$intercept_var)
      records[k,] <- c(slab,sum(Z),theta,alpha,qn,ratio,spike,sum(beta[Z==0]^2),rb,1/(sw+1/prior$intercept_var))
    }
  }
  list(beta_draws=bd,Z_record=zd,u_record=ud,records=records,nchol=nchol,nwood=nwood)
}

PC_LeanQR <- function(
    x,y,tau,rs,nburn=1000,nsave=1000,backend=c("auto","Rcpp","R"),
    intercept_update=c("joint","separate"),collapsed_intercept=FALSE,
    gaussian_backend=c("auto","chol","woodbury"),woodbury_switch=2,
    slice_width=1,prior=list(),store_u=TRUE,compute_metrics=TRUE,metrics_chunk_size=128L) {
  backend <- match.arg(backend); intercept_update <- match.arg(intercept_update)
  gaussian_backend <- match.arg(gaussian_backend); prior <- .pc_leanqr_priors(prior)
  if(!is.matrix(x) || !is.numeric(x) || min(dim(x))<1L || any(!is.finite(x))) stop("x must be a finite, nonempty numeric matrix.")
  if(!is.numeric(y) || length(y)!=nrow(x) || any(!is.finite(y))) stop("y must contain one finite numeric response per row.")
  if(length(tau)!=1L || !is.finite(tau) || tau<=0 || tau>=1) stop("tau must lie in (0,1).")
  integer_ok <- function(v,lower) is.numeric(v) && length(v)==1L && is.finite(v) && v>=lower && v==floor(v) && v<=.Machine$integer.max
  if(!integer_ok(nburn,0) || !integer_ok(nsave,1) || nburn+nsave>.Machine$integer.max) stop("Invalid iteration counts.")
  if(!integer_ok(metrics_chunk_size,1)) stop("Invalid metrics_chunk_size.")
  for(v in list(collapsed_intercept,store_u,compute_metrics))
    if(!is.logical(v) || length(v)!=1L || is.na(v)) stop("Boolean options must be TRUE or FALSE.")
  for(v in list(woodbury_switch,slice_width))
    if(!is.numeric(v) || length(v)!=1L || !is.finite(v) || v<=0) stop("Switch and slice width must be positive and finite.")
  if(!requireNamespace("GIGrvg",quietly=TRUE)) stop("Required package: GIGrvg")
  kernels <- NULL
  if(backend!="R") kernels <- tryCatch(.pc_leanqr_cpp(),error=function(e) {
    if(backend=="Rcpp") stop(e)
    warning("Using the R reference backend: ",conditionMessage(e),call.=FALSE); NULL
  })
  storage.mode(x) <- "double"; y <- as.numeric(y); n <- nrow(x); p <- ncol(x)
  set.seed(rs)
  slab <- 1/rgamma(1,prior$slab_shape,rate=prior$slab_rate)
  ratio <- 1/rgamma(1,prior$ratio_shape,rate=prior$ratio_rate)
  theta <- 1/rgamma(1,prior$theta_shape,rate=prior$theta_rate)
  u <- rexp(n,rate=1/theta); qn <- rbeta(1,prior$q_a,prior$q_b); Z <- rbinom(p,1,qn)
  beta <- numeric(p); beta[Z==1] <- rnorm(sum(Z),0,sqrt(slab)); beta[Z==0] <- rnorm(p-sum(Z),0,sqrt(ratio*slab))
  state <- list(beta=beta,Z=Z,u=u,theta=theta,slab=slab,ratio=ratio,qn=qn,alpha=0)
  joint <- intercept_update=="joint"
  raw <- if(is.null(kernels)) .pc_leanqr_reference(x,y,tau,nburn,nsave,state,prior,joint,collapsed_intercept,
                 gaussian_backend,woodbury_switch,slice_width,store_u) else
    kernels$pc_leanqr_full_loop(x,y,tau,as.integer(nburn),as.integer(nsave),state,prior,joint,collapsed_intercept,
                             gaussian_backend,woodbury_switch,slice_width,store_u)
  z <- raw$records
  fit <- list(betaEst=rowMeans(raw$beta_draws),label_est=rowMeans(raw$Z_record),
    beta_draws=raw$beta_draws,Z_record=raw$Z_record,qrloss_record=NULL,MSE_record=NULL,
    u_record=raw$u_record,snSq.A_record=z[,1],GA_record=z[,2],theta_record=z[,3],
    interceptEst=mean(z[,4]),intercept_draws=z[,4],qn_record=z[,5],r_record=z[,6],snSq.I_record=z[,7],
    B_I_record=z[,8],interceptEst_RB=mean(z[,9]),intercept_conditional_mean=z[,9],
    intercept_conditional_var=z[,10],betaEst_active=numeric(p))
  if(compute_metrics) {
    fit$qrloss_record <- fit$MSE_record <- fit$qrloss_active_record <- fit$MSE_active_record <- numeric(nsave)
  }
  # Chunked postprocessing does not consume random numbers or change transitions.
  for(start in seq.int(1L,nsave,by=metrics_chunk_size)) {
    ii <- seq.int(start,min(nsave,start+metrics_chunk_size-1L))
    active <- fit$beta_draws[,ii,drop=FALSE]*fit$Z_record[,ii,drop=FALSE]
    fit$betaEst_active <- fit$betaEst_active+rowSums(active)/nsave
    if(compute_metrics) {
      res <- y-sweep(x%*%fit$beta_draws[,ii,drop=FALSE],2,fit$intercept_draws[ii],"+")
      fit$qrloss_record[ii] <- colMeans(res*(tau-(res<0))); fit$MSE_record[ii] <- colMeans(res^2)
      res <- y-sweep(x%*%active,2,fit$intercept_draws[ii],"+")
      fit$qrloss_active_record[ii] <- colMeans(res*(tau-(res<0))); fit$MSE_active_record[ii] <- colMeans(res^2)
    }
  }
  attr(fit,"sampler_info") <- list(backend=if(is.null(kernels)) "R" else "Rcpp",
    intercept_update=intercept_update,collapsed_intercept=collapsed_intercept,prior=prior,
    gaussian_backend=gaussian_backend,chol_draws=raw$nchol,woodbury_draws=raw$nwood,
    slice_width=slice_width,seed=rs,nburn=nburn,nsave=nsave,tau=tau,
    target="Original InterceptFix Skinny target; default priors unchanged")
  fit
}

PC_LeanQR_intercept_diagnostics <- function(fit,x,y,tau,true_intercept=NULL) {
  alpha <- fit$intercept_draws
  ess <- if(requireNamespace("coda",quietly=TRUE)) as.numeric(coda::effectiveSize(alpha)) else NA_real_
  active <- if(!is.null(fit$betaEst_active)) fit$betaEst_active else rowMeans(fit$beta_draws*fit$Z_record)
  B <- if(!is.null(fit$B_I_record)) fit$B_I_record else colSums((1-fit$Z_record)*fit$beta_draws^2)
  ans <- list(mean=mean(alpha),median=median(alpha),interval=quantile(alpha,c(.025,.975)),
    ESS=ess,MCSE=if(is.finite(ess) && ess>0) sd(alpha)/sqrt(ess) else NA_real_,
    mean_B_I=mean(B),mean_theta=mean(fit$theta_record),mean_active_size=mean(fit$GA_record),
    residual_quantile=as.numeric(quantile(drop(y-x%*%active),tau)))
  if(!is.null(true_intercept)) ans$estimation_error <- mean(alpha)-true_intercept
  ans
}


