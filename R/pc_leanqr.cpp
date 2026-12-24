#include <RcppArmadillo.h>
#include <R_ext/Rdynload.h>
#include <cmath>
#include <string>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]

namespace {
arma::vec normals(int n) {
  arma::vec out(n);
  for(int i=0;i<n;++i) out[i]=R::rnorm(0.,1.);
  return out;
}
arma::vec triangular_solve(const arma::mat& U,const arma::vec& b) {
  arma::vec v=arma::solve(arma::trimatl(U.t()),b,arma::solve_opts::fast);
  return arma::solve(arma::trimatu(U),v,arma::solve_opts::fast);
}
arma::vec gaussian_map(const arma::mat& design,const arma::vec& w,
                      const arma::vec& response,const arma::vec& variances,
                      const std::string& method,const arma::vec* given_z=NULL,
                      const arma::vec* given_e=NULL) {
  const int n=design.n_rows,k=design.n_cols;
  if(!k) return arma::vec();
  if(method=="chol") {
    arma::mat WX=design; WX.each_col()%=w;
    arma::mat Q=design.t()*WX; Q.diag()+=1./variances;
    arma::mat U;
    if(!arma::chol(U,Q)) Rcpp::stop("Coefficient precision Cholesky failed; no jitter was added.");
    const arma::vec rhs=design.t()*(w%response);
    arma::vec mu=triangular_solve(U,rhs);
    arma::vec z=given_z ? *given_z : normals(k);
    return mu+arma::solve(arma::trimatu(U),z,arma::solve_opts::fast);
  }
  arma::vec sw=arma::sqrt(w);
  arma::mat L=design; L.each_col()%=sw;
  arma::mat LD=L; LD.each_row()%=arma::sqrt(variances).t();
  arma::mat C=LD*LD.t(); C.diag()+=1.;
  arma::mat U;
  if(!arma::chol(U,C)) Rcpp::stop("Woodbury Cholesky failed; use gaussian_backend='chol'.");
  arma::vec z=given_z ? *given_z : normals(k);
  arma::vec e=given_e ? *given_e : normals(n);
  arma::vec b0=arma::sqrt(variances)%z;
  arma::vec v=triangular_solve(U,sw%response-L*b0-e);
  return b0+variances%(L.t()*v);
}
double alpha_log(double alpha,const arma::vec& response,double B,
                 double theta,double tau,double prior_var) {
  long double total=0.;
  for(arma::uword i=0;i<response.n_elem;++i) {
    const double d=response[i]-alpha;
    total+=std::hypot(d,std::sqrt(B))+(2.*tau-1.)*d;
  }
  return -alpha*alpha/(2.*prior_var)-static_cast<double>(total)/(2.*theta);
}
double slice_alpha(double alpha,const arma::vec& response,double B,
                   double theta,double tau,double prior_var,double width) {
  const double height=alpha_log(alpha,response,B,theta,tau,prior_var)-R::rexp(1.);
  if(!std::isfinite(height)) Rcpp::stop("Non-finite intercept slice density.");
  double left=alpha-width*R::runif(0.,1.),right=left+width;
  int steps=0;
  while(alpha_log(left,response,B,theta,tau,prior_var)>height) {
    left-=width; if(++steps>1000000) Rcpp::stop("Slice expansion failed.");
    if((steps&127)==0) Rcpp::checkUserInterrupt();
  }
  while(alpha_log(right,response,B,theta,tau,prior_var)>height) {
    right+=width; if(++steps>1000000) Rcpp::stop("Slice expansion failed.");
    if((steps&127)==0) Rcpp::checkUserInterrupt();
  }
  for(;;) {
    const double a=R::runif(left,right);
    if(alpha_log(a,response,B,theta,tau,prior_var)>=height) return a;
    if(a<alpha) left=a; else right=a;
    if(++steps>1000000) Rcpp::stop("Slice shrinkage failed.");
    if((steps&127)==0) Rcpp::checkUserInterrupt();
  }
}
double invgamma(double shape,double rate) {
  const double out=1./R::rgamma(shape,1./rate);
  if(!std::isfinite(out) || out<=0.) Rcpp::stop("Non-finite inverse-gamma draw.");
  return out;
}
}

// Exposed deterministic map: verifies actual production Gaussian computation.
// [[Rcpp::export]]
arma::vec pc_leanqr_gaussian_map(const arma::mat& design,const arma::vec& weights,
                             const arma::vec& response,const arma::vec& variances,
                             std::string method,const arma::vec& normals,
                             const arma::vec& observation_normals) {
  return gaussian_map(design,weights,response,variances,method,&normals,&observation_normals);
}
// Actual production slice transition, exposed for distribution validation.
// [[Rcpp::export]]
Rcpp::NumericVector pc_leanqr_alpha_slice_test(const arma::vec& response,double B,
    double theta,double tau,double prior_var,double width,double initial,int count) {
  Rcpp::NumericVector out(count); double a=initial;
  for(int i=0;i<count;++i) {
    a=slice_alpha(a,response,B,theta,tau,prior_var,width); out[i]=a;
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::List pc_leanqr_full_loop(const arma::mat& x,const arma::vec& y,double tau,
    int nburn,int nsave,Rcpp::List state,Rcpp::List prior,bool joint,bool collapsed,
    std::string gaussian_backend,double woodbury_switch,double slice_width,bool store_u) {
  const int n=x.n_rows,p=x.n_cols;
  const double sa=Rcpp::as<double>(prior["slab_shape"]),sb=Rcpp::as<double>(prior["slab_rate"]);
  const double ra=Rcpp::as<double>(prior["ratio_shape"]),rb=Rcpp::as<double>(prior["ratio_rate"]);
  const double qa=Rcpp::as<double>(prior["q_a"]),qb=Rcpp::as<double>(prior["q_b"]);
  const double ta=Rcpp::as<double>(prior["theta_shape"]),tb=Rcpp::as<double>(prior["theta_rate"]);
  const double av=Rcpp::as<double>(prior["intercept_var"]);
  arma::vec beta=Rcpp::as<arma::vec>(state["beta"]),Z=Rcpp::as<arma::vec>(state["Z"]);
  arma::vec u=Rcpp::as<arma::vec>(state["u"]);
  double slab=Rcpp::as<double>(state["slab"]),ratio=Rcpp::as<double>(state["ratio"]);
  double theta=Rcpp::as<double>(state["theta"]),qn=Rcpp::as<double>(state["qn"]);
  double alpha=Rcpp::as<double>(state["alpha"]);
  const double phi1=(1.-2.*tau)/(tau*(1.-tau)),phi2sq=2./(tau*(1.-tau));
  Rcpp::NumericMatrix beta_draws(p,nsave),Z_record(p,nsave),records(nsave,10);
  Rcpp::NumericMatrix u_record(store_u ? n : 0,store_u ? nsave : 0);
  int nchol=0,nwood=0;
  typedef SEXP (*gig_function)(int,double,double,double);
  gig_function gig=reinterpret_cast<gig_function>(R_GetCCallable("GIGrvg","do_rgig"));
  arma::vec w(n),residual(n),minus(n),active_fit(n),response(n);
  for(int it=0;it<nburn+nsave;++it) {
    Rcpp::checkUserInterrupt();
    arma::uvec A=arma::find(Z>.5),I=arma::find(Z<.5); const int s=A.n_elem;
    const double SA=arma::dot(beta.elem(A),beta.elem(A));
    double BI=arma::dot(beta.elem(I),beta.elem(I));
    slab=invgamma(sa+p/2.,sb+(SA+BI/ratio)/2.);
    ratio=invgamma(ra+I.n_elem/2.,rb+BI/(2.*slab));
    const double spike=ratio*slab;
    w=1./(theta*phi2sq*u); double sw=arma::accu(w);
    arma::mat XA=x.cols(A);
    const std::string method=gaussian_backend=="auto" ?
      (s+static_cast<int>(joint)>woodbury_switch*n ? "woodbury" : "chol") : gaussian_backend;
    if(joint) {
      arma::mat design(n,s+1); design.col(0).ones();
      if(s) design.cols(1,s)=XA;
      arma::vec variances(s+1); variances.fill(slab); variances[0]=av;
      arma::vec draw=gaussian_map(design,w,y-phi1*u,variances,method);
      alpha=draw[0]; if(s) beta.elem(A)=draw.subvec(1,s);
    } else {
      active_fit.zeros(); if(s) active_fit=XA*beta.elem(A);
      const double vv=1./(1./av+sw);
      alpha=R::rnorm(vv*arma::dot(w,y-active_fit-phi1*u),std::sqrt(vv));
    }
    const double sdI=std::sqrt(1./(sw+1./spike));
    for(arma::uword j=0;j<I.n_elem;++j) beta[I[j]]=R::rnorm(0.,sdI);
    if(!joint && s) {
      arma::vec variances(s); variances.fill(slab);
      beta.elem(A)=gaussian_map(XA,w,y-alpha-phi1*u,variances,method);
    }
    if(joint || s) {if(method=="chol") ++nchol; else ++nwood;}
    active_fit.zeros(); if(s) active_fit=XA*beta.elem(A);
    BI=arma::dot(beta.elem(I),beta.elem(I));
    response=y-active_fit;
    // Marginal alpha transition MUST be followed by u before theta/selection.
    if(collapsed) alpha=slice_alpha(alpha,response,BI,theta,tau,av,slice_width);
    response-=alpha;
    const double psi=(phi1*phi1/phi2sq+2.)/theta;
    for(int i=0;i<n;++i) {
      if((i&255)==0) Rcpp::checkUserInterrupt();
      const double chi=(response[i]*response[i]+BI)/(theta*phi2sq);
      Rcpp::Shield<SEXP> draw(gig(1,.5,chi,psi)); u[i]=REAL(draw)[0];
      if(!std::isfinite(u[i]) || u[i]<=0.) Rcpp::stop("Non-finite latent-variable draw.");
    }
    long double scale_total=0.;
    for(int i=0;i<n;++i) {
      const double r=response[i]-phi1*u[i];
      scale_total+=(r*r+BI)/u[i];
    }
    theta=invgamma(ta+1.5*n,tb+arma::accu(u)+static_cast<double>(scale_total)/(2.*phi2sq));
    w=1./(theta*phi2sq*u); sw=arma::accu(w);
    residual=y-alpha-phi1*u-active_fit;
    const double vi=1./(sw+1./spike),sdi=std::sqrt(vi);
    const double odds0=R::qlogis(qn,0.,1.,true,false)+.5*std::log1p(spike*sw);
    int size=0;
    // Fuse weighted column squares with the sequential pair scan.
    // No n-by-p squared or weighted temporary matrix is needed.
    for(int j=0;j<p;++j) {
      if((j&127)==0) Rcpp::checkUserInterrupt();
      const double* col=x.colptr(j); const double old=Z[j]*beta[j];
      long double hh=0.,dd=0.;
      for(int i=0;i<n;++i) {
        minus[i]=residual[i]+old*col[i];
        hh+=(w[i]*col[i])*minus[i]; dd+=w[i]*(col[i]*col[i]);
      }
      const double h=static_cast<double>(hh),dj=static_cast<double>(dd);
      const double va=1./(dj+1./slab),ma=va*h;
      const double odds=odds0-.5*std::log1p(slab*dj)+.5*h*ma;
      if(std::isnan(odds)) Rcpp::stop("Non-finite selection log odds.");
      Z[j]=R::rbinom(1.,R::plogis(odds,0.,1.,true,false));
      beta[j]=Z[j]>.5 ? R::rnorm(ma,std::sqrt(va)) : R::rnorm(0.,sdi);
      const double effect=Z[j]*beta[j]; size+=static_cast<int>(Z[j]);
      for(int i=0;i<n;++i) residual[i]=minus[i]-effect*col[i];
    }
    qn=R::rbeta(qa+size,qb+p-size);
    if(it>=nburn) {
      const int k=it-nburn; BI=0.;
      for(int j=0;j<p;++j) {
        beta_draws(j,k)=beta[j]; Z_record(j,k)=Z[j];
        if(Z[j]<.5) BI+=beta[j]*beta[j];
      }
      if(store_u) for(int i=0;i<n;++i) u_record(i,k)=u[i];
      records(k,0)=slab; records(k,1)=size; records(k,2)=theta; records(k,3)=alpha;
      records(k,4)=qn; records(k,5)=ratio; records(k,6)=spike; records(k,7)=BI;
      records(k,8)=arma::dot(w,residual+alpha)/(sw+1./av); records(k,9)=1./(sw+1./av);
    }
  }
  return Rcpp::List::create(Rcpp::_["beta_draws"]=beta_draws,Rcpp::_["Z_record"]=Z_record,
    Rcpp::_["u_record"]=store_u ? Rcpp::wrap(u_record) : R_NilValue,Rcpp::_["records"]=records,
    Rcpp::_["nchol"]=nchol,Rcpp::_["nwood"]=nwood);
}

