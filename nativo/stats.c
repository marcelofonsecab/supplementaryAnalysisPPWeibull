#include <R.h>
#include <Rinternals.h>
#include <math.h>

/* Row-group sums follow the order in rowsum(). The weighted CDF passes
   through the midpoint of the mass at each DISTINCT target value. */
SEXP vida_fast_stats(SEXP x_, SEXP w_, SEXP q_, SEXP ord_, SEXP probs_) {
    const int n = Rf_length(x_);
    if (TYPEOF(x_) != REALSXP || TYPEOF(w_) != REALSXP || Rf_length(w_) != n ||
        TYPEOF(probs_) != REALSXP || Rf_length(probs_) != 3)
        Rf_error("Dados invalidos no resumo por quadratura.");
    const double *x = REAL(x_), *w = REAL(w_), *p = REAL(probs_);
    long double sm = 0.0L, s2 = 0.0L;
    for (int i = 0; i < n; ++i) sm += (double)(w[i] * x[i]);
    const double mu = (double) sm;
    for (int i = 0; i < n; ++i) {
        const double a = x[i] - mu;
        s2 += (double)(w[i] * (a * a));
    }
    const double variance = (double) s2;
    double q[3] = {NA_REAL, NA_REAL, NA_REAL};
    if (q_ != R_NilValue) {
        if(TYPEOF(q_) != REALSXP || Rf_length(q_) != 3) Rf_error("Quantis invalidos");
        for(int j=0;j<3;++j) q[j] = REAL(q_)[j];
    } else {
        if(TYPEOF(ord_) != VECSXP || Rf_length(ord_) != 3) Rf_error("Ordem malformada");
        SEXP ind_ = VECTOR_ELT(ord_, 0), vals_ = VECTOR_ELT(ord_, 1), grp_ = VECTOR_ELT(ord_, 2);
        if(TYPEOF(ind_) != INTSXP || TYPEOF(vals_) != REALSXP ||
           (grp_ != R_NilValue && (TYPEOF(grp_) != INTSXP || Rf_length(grp_) != Rf_length(ind_))))
            Rf_error("Indices malformados");
        const int ni=Rf_length(ind_), ng=Rf_length(vals_);
        const int *idx=INTEGER(ind_), *grp=grp_==R_NilValue?NULL:INTEGER(grp_);
        const double *values = REAL(vals_);
        double *weights = (double *) R_alloc(ng, sizeof(double));
        for(int g=0;g<ng;++g) weights[g]=0.0;
        for(int i=0;i<ni;++i) {
            const int k=idx[i]-1, g=grp ? grp[i]-1:i;
            if(k<0 || k>=n || g<0 || g>=ng) Rf_error("Indice de quadratura invalido");
            if(R_FINITE(w[k]) && w[k]>0.) weights[g]+=w[k];
        }
        long double total=0.0L;
        for(int g=0;g<ng;++g) total+=weights[g];
        long double acc=0.0L;
        double prev_mid=0., prev_x=0.;
        int j=0, seen=0;
        for(int g=0;g<ng && j<3;++g) {
            if(weights[g]==0.) continue;
            const double norm = weights[g]/(double)total;
            acc += norm;
            const double mid=(double)acc - norm/2.;
            const double curr=values[g];
            if(!seen) { prev_x=curr; seen=1; }
            /* approx(..., ties="ordered") uses the rightmost value on a
               plateau when floating point makes several CDF midpoints equal. */
            while(j<3 && p[j]<mid) {
                q[j]=mid>prev_mid ? prev_x+(curr-prev_x)*((p[j]-prev_mid)/(mid-prev_mid)):curr;
                ++j;
            }
            prev_mid=mid; prev_x=curr;
        }
        if(seen) for(;j<3;++j) q[j]=prev_x;
    }
    SEXP out=PROTECT(Rf_allocVector(REALSXP,7));
    double *z=REAL(out);
    z[0]=mu; z[1]=q[1]; z[2]=sqrt(variance); z[3]=variance;
    z[4]=q[0]; z[5]=q[2]; z[6]=q[2]-q[0];
    UNPROTECT(1);
    return out;
}

/* Sums for each of the four bands, their union, and the share of each
   parameter's second moment in the union. Each node belongs to the
   union at most once. */
SEXP vida_fast_diag(SEXP p_, SEXP u_, SEXP v_, SEXP shape_, SEXP scale_, SEXP bounds_) {
    const int n=Rf_length(p_);
    if(n==0 || TYPEOF(p_)!=REALSXP || TYPEOF(bounds_)!=REALSXP || Rf_length(bounds_)!=4)
        Rf_error("Diagnostico de borda invalido");
    SEXP vecs[4]={u_,v_,shape_,scale_};
    for(int i=0;i<4;i++)
        if(TYPEOF(vecs[i])!=REALSXP || Rf_length(vecs[i])!=n) Rf_error("Grade de borda invalida");
    const double *p=REAL(p_),*u=REAL(u_),*v=REAL(v_),*sh=REAL(shape_),*sc=REAL(scale_),
        *b=REAL(bounds_);
    double max_shape=sh[0],max_scale=sc[0];
    for(int i=1;i<n;++i) {
        if(sh[i]>max_shape) max_shape=sh[i];
        if(sc[i]>max_scale) max_scale=sc[i];
    }
    long double sums[10]={0.L};
    for(int i=0;i<n;++i) {
        double w=p[i], a=sh[i]/max_shape, e=sc[i]/max_scale;
        double s=w*(a*a), t=w*(e*e);
        int l=u[i]<=b[0],r=u[i]>=b[1],d=v[i]<=b[2],up=v[i]>=b[3];
        if(l) sums[0]+=w;
        if(r) sums[1]+=w;
        if(d) sums[2]+=w;
        if(up) sums[3]+=w;
        if(l||r||d||up) {sums[4]+=w;sums[5]+=s;sums[6]+=t;}
        sums[7]+=s; sums[8]+=t; sums[9]+=w;
    }
    SEXP out=PROTECT(Rf_allocVector(REALSXP,8));
    double *o=REAL(out);
    for(int j=0;j<5;j++) o[j]=(double)sums[j];
    o[5]=(double)sums[5]/(double)sums[7];
    o[6]=(double)sums[6]/(double)sums[8];
    o[7]=(double)sums[9];
    UNPROTECT(1);
    return out;
}
