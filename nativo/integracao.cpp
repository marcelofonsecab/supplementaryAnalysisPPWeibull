#define R_NO_REMAP
#include <Rinternals.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Stream one column of L_H^alpha at a time, avoiding a nodes-by-quadrature
// matrix. All sums have exactly the same nodes, order, and fallback guards
// as the R integrator; there is no tail truncation or change to quadrature.
extern "C" SEXP kernel_lote(SEXP pr, SEXP lc_, SEXP lh_, SEXP alpha_, SEXP peso_) {
    const int n=Rf_nrows(pr), m=Rf_ncols(pr), nq=Rf_length(alpha_);
    if (TYPEOF(pr)!=REALSXP || TYPEOF(lc_)!=REALSXP || TYPEOF(lh_)!=REALSXP ||
        TYPEOF(alpha_)!=REALSXP || TYPEOF(peso_)!=REALSXP || n<1 || m<1 || nq<1 ||
        Rf_length(lc_)!=n || Rf_length(lh_)!=n || Rf_length(peso_)!=nq) return R_NilValue;
    auto prior=REAL(pr), lc=REAL(lc_), lh=REAL(lh_), alpha=REAL(alpha_), w=REAL(peso_);
    const double da=*std::max_element(lc,lc+n), dh=*std::max_element(lh,lh+n);
    if (!std::isfinite(da) || !std::isfinite(dh)) return R_NilValue;
    std::vector<double> hc(n), x(n), current(size_t(n)*m), h1(n);
    for (int i=0;i<n;++i) {
        hc[i]=lh[i]-dh;
        h1[i]=std::exp(hc[i]);
        x[i]=std::exp(lc[i]-da);
    }
    SEXP res=PROTECT(Rf_allocVector(VECSXP,5));
    auto output = [&](int k,int nr,int nc) {
        SEXP a=PROTECT(Rf_allocMatrix(REALSXP,nr,nc)); SET_VECTOR_ELT(res,k,a); UNPROTECT(1);
        return REAL(a);
    };
    double *theta=output(0,n,m),*palpha=output(1,nq,m),*logc=output(2,nq,m),
           *loge=output(3,nq,m),*ext=output(4,2,m);
    std::fill(theta,theta+size_t(n)*m,0.);
    for (int j=0;j<m;++j) {
        auto a=current.data()+size_t(j)*n; auto p=prior+size_t(j)*n;
        double c1=0.,n1=0.; long double at=0;
        for (int i=0;i<n;++i) {
            a[i]=x[i]*p[i]; at+=a[i]; c1+=h1[i]*p[i]; n1+=h1[i]*a[i];
        }
        if (!(c1>=1e-260 && n1>=1e-260 && std::isfinite(c1) && std::isfinite(n1))) {
            UNPROTECT(1); return R_NilValue;
        }
        ext[2*j]=std::log((double)at)+da;
        ext[2*j+1]=std::log(n1)-std::log(c1)+da;
    }
    for (int q=0;q<nq;++q) {
        if (alpha[q]==0.) std::fill(x.begin(),x.end(),1.);
        else for (int i=0;i<n;++i) x[i]=std::exp(alpha[q]*hc[i]);
        for (int j=0;j<m;++j) {
            const double *p=prior+size_t(j)*n,*a=current.data()+size_t(j)*n;
            double c=0., num=0.;
            for (int i=0;i<n;++i) { c+=x[i]*p[i]; num+=x[i]*a[i]; }
            if (!(c>=1e-260 && num>=1e-260 && std::isfinite(c) && std::isfinite(num))) {
                UNPROTECT(1); return R_NilValue;
            }
            size_t k=size_t(j)*nq+q;
            logc[k]=std::log(c)+alpha[q]*dh; loge[k]=std::log(num)-std::log(c)+da;
            palpha[k]=w[q]*num/c;
            double cr=w[q]/c, *t=theta+size_t(j)*n;
            for (int i=0;i<n;++i) t[i]+=x[i]*cr;
        }
    }
    for (int j=0;j<m;++j) {
        auto t=theta+size_t(j)*n, p=palpha+size_t(j)*nq, a=current.data()+size_t(j)*n;
        long double tot=0, toa=0;
        for (int i=0;i<n;++i) {t[i]*=a[i]; tot+=t[i];}
        for (int q=0;q<nq;++q) toa+=p[q];
        if (!(std::isfinite((double)tot) && tot>0 && std::isfinite((double)toa) && toa>0)) {
            UNPROTECT(1); return R_NilValue;
        }
        double dt=static_cast<double>(tot), di=static_cast<double>(toa);
        for (int i=0;i<n;++i) t[i]/=dt;
        for (int q=0;q<nq;++q) p[q]/=di;
    }
    UNPROTECT(1); return res;
}
