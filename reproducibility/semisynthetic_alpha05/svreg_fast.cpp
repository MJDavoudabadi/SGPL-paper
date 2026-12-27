// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

struct StdData {
  mat X, Z;
  vec y, xm, xs, zm, zs;
  double ym;
};

static StdData standardize_all(const mat& X, const mat& Z, const vec& y) {
  StdData s;
  s.xm = mean(X, 0).t(); s.zm = mean(Z, 0).t(); s.ym = mean(y);
  mat Xc = X.each_row() - s.xm.t();
  mat Zc = Z.each_row() - s.zm.t();
  s.xs = sqrt(mean(square(Xc), 0)).t();
  s.zs = sqrt(mean(square(Zc), 0)).t();
  s.xs.elem(find(s.xs == 0)).ones();
  s.zs.elem(find(s.zs == 0)).ones();
  s.X = Xc.each_row() / s.xs.t();
  s.Z = Zc.each_row() / s.zs.t();
  s.y = y - s.ym;
  s.X.elem(find_nonfinite(s.X)).zeros();
  s.Z.elem(find_nonfinite(s.Z)).zeros();
  return s;
}

static mat interaction_design(const mat& X, const mat& Z) {
  const uword n=X.n_rows, p=X.n_cols, K=Z.n_cols;
  mat H(n, p + p*K);
  H.cols(0, p-1) = X;
  for (uword j=0; j<p; ++j)
    for (uword k=0; k<K; ++k)
      H.col(p + j*K + k) = X.col(j) % Z.col(k);
  return H;
}

static mat nuisance_design(const mat& Z, bool zlinear) {
  mat A(Z.n_rows, zlinear ? Z.n_cols+1 : 1, fill::ones);
  if (zlinear) A.cols(1, Z.n_cols) = Z;
  return A;
}

static void residualize(const mat& A, const mat& H, const vec& y,
                        mat& Hr, vec& yr) {
  mat G = A.t()*A;
  mat coefH = pinv(G) * A.t() * H;
  vec coefy = pinv(G) * A.t() * y;
  Hr = H - A*coefH; yr = y - A*coefy;
}

static vec soft_vec(const vec& x, double t) {
  return sign(x) % clamp(abs(x)-t, 0.0, datum::inf);
}
static void group_shrink(vec& x, double t) {
  double nrm = norm(x,2);
  if (nrm <= t || nrm == 0) x.zeros();
  else x *= (1.0 - t/nrm);
}

static vec prox_pl(vec v, uword p, uword K, double step,
                   double lambda, double alpha) {
  for (uword j=0; j<p; ++j) {
    uvec ti = regspace<uvec>(p+j*K, p+j*K+K-1);
    vec th = soft_vec(v.elem(ti), step*alpha*lambda);
    group_shrink(th, step*(1-alpha)*lambda);
    vec all(K+1); all(0)=v(j); all.tail(K)=th;
    group_shrink(all, step*(1-alpha)*lambda);
    v(j)=all(0); v.elem(ti)=all.tail(K);
  }
  return v;
}

static std::vector<uvec> partitions(const IntegerVector& df, uword total) {
  std::vector<uvec> out; uword pos=0;
  for (int d0 : df) {
    int d = (int)std::round((double)d0);
    if (d<=0 || pos+(uword)d>total) stop("Invalid group sizes.");
    out.push_back(regspace<uvec>(pos,pos+d-1)); pos += d;
  }
  if (pos != total) stop("Group sizes do not sum to the number of columns.");
  return out;
}

static vec prox_gpl(vec v, uword p, uword K, double step,
                    double lambda, double alpha,
                    const std::vector<uvec>& gx,
                    const std::vector<uvec>& gz) {
  // The penalty groups form a tree: singleton theta entries are nested in
  // modifier subgroups, which are nested in each complete X group.
  for (const uvec& J : gx) {
    double sx = std::sqrt((double)J.n_elem);
    for (uword jj : J)
      for (uword k=0;k<K;++k) {
        uword q=p+jj*K+k;
        double a=std::abs(v(q))-step*alpha*lambda;
        v(q)=(a>0 ? std::copysign(a,v(q)) : 0.0);
      }
    for (const uvec& G : gz) {
      uvec idx(J.n_elem*G.n_elem); uword z=0;
      for (uword jj : J) for (uword k : G) idx(z++)=p+jj*K+k;
      vec block=v.elem(idx);
      double w=sx*std::sqrt((double)G.n_elem/(1.0+(double)K));
      group_shrink(block,step*(1-alpha)*lambda*w); v.elem(idx)=block;
    }
    uvec all(J.n_elem*(K+1)); uword z=0;
    for (uword jj:J) all(z++)=jj;
    for (uword jj:J) for (uword k=0;k<K;++k) all(z++)=p+jj*K+k;
    vec block=v.elem(all); group_shrink(block,step*(1-alpha)*lambda*sx);
    v.elem(all)=block;
  }
  return v;
}

static double largest_eigen(const mat& H, int maxit=100) {
  vec v(H.n_cols,fill::ones); v/=norm(v,2); double old=0, val=0;
  for(int i=0;i<maxit;++i){ vec w=H.t()*(H*v)/(double)H.n_rows;
    val=dot(v,w); double nw=norm(w,2); if(nw==0) return 1.0;
    v=w/nw; if(std::abs(val-old)<1e-10*std::max(1.0,std::abs(val))) break; old=val; }
  return std::max(val,1e-12);
}

static double penalty(const vec& b,uword p,uword K,double lam,double alpha,
                      bool gpl,const std::vector<uvec>& gx,
                      const std::vector<uvec>& gz){
  double out=0;
  if(!gpl){ for(uword j=0;j<p;++j){ vec th=b.subvec(p+j*K,p+j*K+K-1);
      out+=(1-alpha)*lam*(std::sqrt(b(j)*b(j)+dot(th,th))+norm(th,2));
      out+=alpha*lam*accu(abs(th)); }}
  else { for(const uvec& J:gx){ double sx=std::sqrt((double)J.n_elem), ss=0;
      for(uword j:J){ss+=b(j)*b(j); vec th=b.subvec(p+j*K,p+j*K+K-1);ss+=dot(th,th);out+=alpha*lam*accu(abs(th));}
      out+=(1-alpha)*lam*sx*std::sqrt(ss);
      for(const uvec& G:gz){double q=0;for(uword j:J)for(uword k:G){double a=b(p+j*K+k);q+=a*a;}
        out+=(1-alpha)*lam*sx*std::sqrt((double)G.n_elem/(1.0+K))*std::sqrt(q);}}}
  return out;
}

static List path_core(const mat& X0,const mat& Z0,const vec& y0,vec lambdas,
                      double alpha,double tt,bool zlinear,double tol,int iter,
                      bool gpl,const IntegerVector& dfx,const IntegerVector& dfz){
  if(X0.n_rows!=Z0.n_rows||X0.n_rows!=y0.n_elem)stop("Sample sizes differ.");
  lambdas=sort(lambdas,"descend"); 
  if(lambdas.n_elem==0||lambdas.min()<0)stop("Invalid lambda_seq.");
  StdData s=standardize_all(X0,Z0,y0); 
  uword n=X0.n_rows,p=X0.n_cols,K=Z0.n_cols,L=lambdas.n_elem;
  mat H=interaction_design(s.X,s.Z),A=nuisance_design(s.Z,zlinear),Hr;
  vec yr;residualize(A,H,s.y,Hr,yr);
  std::vector<uvec> gx,gz;
  if(gpl){gx=partitions(dfx,p);gz=partitions(dfz,K);}
  else{
    for(uword j=0;j<p;++j)gx.push_back(uvec{j});
    gz.push_back(regspace<uvec>(0,K-1));
    }
  mat B(p,L),Braw(p,L),T0(K,L),T0raw(K,L);
  cube Th(p,K,L),Thraw(p,K,L);
  vec I0(L),I0raw(L),objs(L);ivec niter(L);
  vec b(p+p*K,fill::zeros);
  double Lip=largest_eigen(Hr),step=std::min(tt,0.99/Lip);
  // FISTA (Beck & Teboulle 2009) with function-value adaptive restart
  // (O'Donoghue & Candes 2015): momentum is reset whenever the objective
  // would increase, so accepted iterates are monotone. Convergence is
  // declared on the change in objective between accepted iterates.
  for(uword li=0;li<L;++li){
    vec rr0=yr-Hr*b; 
    double old=.5*dot(rr0,rr0)/(double)n+penalty(b,p,K,lambdas(li),alpha,gpl,gx,gz);
    double obj=old; vec z=b; 
    double tk=1; niter(li)=0;
    for(int it=1;it<=iter;++it){vec grad=Hr.t()*(Hr*z-yr)/(double)n;
      vec bn=gpl?prox_gpl(z-step*grad,p,K,step,lambdas(li),alpha,gx,gz):prox_pl(z-step*grad,p,K,step,lambdas(li),alpha);
      vec rr=yr-Hr*bn;obj=.5*dot(rr,rr)/(double)n+penalty(bn,p,K,lambdas(li),alpha,gpl,gx,gz);
      niter(li)=it;
      if(obj>old && tk>1){ 
        z=b; tk=1; obj=old; continue;
        }   // restart momentum
      if(std::abs(old-obj)<=tol){ if(obj<=old) b=bn; 
        else obj=old; 
        break; 
        }
      double tn=.5*(1+std::sqrt(1+4*tk*tk));
      z=bn+((tk-1)/tn)*(bn-b);
      b=bn; 
      tk=tn; 
      old=obj;
    }
    vec beta=b.head(p);mat theta(K,p);
    for(uword j=0;j<p;++j)theta.col(j)=b.subvec(p+j*K,p+j*K+K-1);
    vec base=s.y-H*b;
    vec nu=pinv(A.t()*A)*A.t()*base;
    double b0=nu(0);vec t0(K,fill::zeros);
    if(zlinear)t0=nu.tail(K);
    vec br=beta/s.xs;mat tr=theta;
    for(uword j=0;j<p;++j)
      for(uword k=0;k<K;++k)tr(k,j)/=(s.xs(j)*s.zs(k));
    vec rawres=y0-X0*br;
    for(uword j=0;j<p;++j)rawres-=(X0.col(j)*ones<rowvec>(K)%Z0)*tr.col(j);
    mat Ar=nuisance_design(Z0,zlinear);
    vec nur=pinv(Ar.t()*Ar)*Ar.t()*rawres;
    B.col(li)=beta;Braw.col(li)=br;
    I0(li)=b0;
    I0raw(li)=nur(0);
    T0.col(li)=t0;
    if(zlinear)T0raw.col(li)=nur.tail(K);
    else T0raw.col(li).zeros();
    for(uword j=0;j<p;++j){Th.slice(li).row(j)=theta.col(j).t();
      Thraw.slice(li).row(j)=tr.col(j).t();
      }
    objs(li)=obj;
  }
  return List::create(_["lambda_seq"]=lambdas,_["beta_mat"]=B,_["theta_mat"]=Th,_["beta0_vec"]=I0,_["theta0_vec"]=T0,
    _["beta_raw_mat"]=Braw,_["theta_raw_mat"]=Thraw,_["beta0_raw_vec"]=I0raw,_["theta0_raw_vec"]=T0raw,_["fmin_vec"]=objs,_["n_iter"]=niter);
}

// [[Rcpp::export]]
List plasso_cpp(const arma::mat& X,const arma::mat& Z,const arma::vec& Y,
                arma::vec lambda_seq,double alpha=.5,double tt=.1,bool zlinear=true,double tol=1e-7,int iter=500){
  return path_core(X,Z,Y,lambda_seq,alpha,tt,zlinear,tol,iter,false,IntegerVector(),IntegerVector());
}

// [[Rcpp::export]]
List svReg_cpp(const arma::mat& X,const arma::mat& Z,const arma::vec& Y,
               IntegerVector df_X,IntegerVector df_Z,arma::vec lambda_seq,double alpha=.5,double tt=.1,bool zlinear=true,double tol=1e-7,int iter=500){
  return path_core(X,Z,Y,lambda_seq,alpha,tt,zlinear,tol,iter,true,df_X,df_Z);
}
