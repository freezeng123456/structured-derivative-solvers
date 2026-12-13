#pragma once
#include "common.hpp"
#include <utility>

// Positive banded heat control. All labels are nonnegative integers, in
// half-open ranges. The tilt is fixed and supplied by the caller.
namespace semimoment_hermite {

constexpr double tail_exponent = 56.;

struct Range { int lo, hi; };
struct Band {
    Range r;
    std::vector<double> w;
    explicit Band(Range range) : r(range), w(std::max(0,range.hi-range.lo)) {}
    double &operator[](int j) { return w[j-r.lo]; }
    double operator[](int j) const { return w[j-r.lo]; }
    double at(int j) const { return (r.lo<=j && j<r.hi) ? (*this)[j] : 0.; }
};

// dev <= H for a Poisson or <= 2H for a compound Poisson with jumps 1,2.
// cap is a hard degree constraint, not a statistical cutoff.
inline Range window(double mu, int cap, int max_jump=1) {
    if (mu==0.) return {0,1};
    const double h = max_jump*tail_exponent;
    const int mid = std::min(cap,int(mu));
    if (dev(mid,mu)>h)
        throw std::runtime_error("Hermite label outside window; check tilt");
    int l=0, r=mid;
    while (l<r) {
        int j=l+(r-l)/2;
        if (dev(j,mu)>h) l=j+1;
        else r=j;
    }
    int lo=l;
    l=mid; r=cap+1;
    while (l<r) {
        int j=l+(r-l)/2;
        if (dev(j,mu)<=h) l=j+1;
        else r=j;
    }
    return {lo,l};
}
inline Band poisson(Range r, double mu) {
    Band h(r);
    for(int j=r.lo;j<r.hi;++j) h[j]=pmf(j,mu);
    return h;
}

inline void add_scaled(int len, double a, const double* __restrict src,
                       double* __restrict dst) {
    for (int j=0;j<len;++j) dst[j]+=a*src[j];
}

// P(S+2L'=q), positive and parity preserving even at small singleton rates.
inline Band local(int alpha,double s,double mu) {
    Band S=poisson(window(s,alpha),s);
    Band L=poisson(window(mu,alpha/2),mu);
    Band h(window(s+2*mu,alpha,2));
    for(int m=L.r.lo;m<L.r.hi;++m){
        int lo=std::max(S.r.lo,h.r.lo-2*m);
        int hi=std::min(S.r.hi,h.r.hi-2*m);
        if(lo<hi) add_scaled(hi-lo,L[m],&S[lo],&h[lo+2*m]);
    }
    return h;
}

struct Site {
    // Z_j(z) = P(Pois(a*h)=z) P(S+2L'=alpha-z-j), j=0,1,2.
    Band Z0,Z1,Z2,Q,invK,M;
    double s,dloop,a,V,prevA;
    Site(const Data &x,int i,int cap,double oldA,double A,double h,double delta,
         Range qrange) :
        Z0(window(x.u[i]*x.t[i]*h,x.alpha[i],2)),
        Z1(Z0.r), Z2(Z0.r),
        Q(poisson(qrange,oldA*h)),
        invK(window(A*h,cap,2)),
        M(poisson(window(.5*delta*A*A,cap/2),.5*delta*A*A)),
        s(x.b[i]*x.t[i]), dloop(.5*x.d[i]*x.t[i]*x.t[i]),
        a(x.u[i]*x.t[i]), V(x.v[i]*x.t[i]), prevA(oldA) {
        Band H=local(x.alpha[i],s,.5*(x.d[i]-x.u[i]*x.v[i])*x.t[i]*x.t[i]);
        for(int z=Z0.r.lo;z<Z0.r.hi;++z){
            double pz=pmf(z,a*h);
            int j=x.alpha[i]-z;
            Z0[z]=pz*H.at(j);
            Z1[z]=pz*H.at(j-1);
            Z2[z]=pz*H.at(j-2);
        }
        for(int k=invK.r.lo;k<invK.r.hi;++k) invK[k]=1./pmf(k,A*h);
    }

    Band forward(const Band &f,Range lrange) const {
        // Bin(k,z;a/A) = P_Z(z) Q(k-z) / P_K(k).
        Band y(f.r), g(invK.r);
        for(int q=f.r.lo;q<f.r.hi;++q) y[q]=f[q]*Q[q];
        for(int z=Z0.r.lo;z<Z0.r.hi;++z){
            if(Z0[z]==0.) continue;
            int lo=std::max(f.r.lo,g.r.lo-z);
            int hi=std::min(f.r.hi,g.r.hi-z);
            if(lo<hi) add_scaled(hi-lo,Z0[z],&y[lo],&g[lo+z]);
        }
        for(int k=g.r.lo;k<g.r.hi;++k) g[k]*=invK[k];
        Band out(lrange);
        for(int m=M.r.lo;m<M.r.hi;++m){
            int lo=std::max(out.r.lo,g.r.lo-2*m);
            int hi=std::min(out.r.hi,g.r.hi-2*m);
            if(lo<hi) add_scaled(hi-lo,M[m],&g[lo+2*m],&out[lo]);
        }
        return out;
    }

    // adj is the usual transpose weight on the prefix label l. extra is
    // the sum of adjoints with one future degree lowered, weighted by V_j.
    void reverse(int i,const Band &f,Band &adj,Band &extra,Result &res) const {
        Band r(invK.r), w(invK.r);
        for(int m=M.r.lo;m<M.r.hi;++m){
            int lo=std::max(adj.r.lo,r.r.lo-2*m);
            int hi=std::min(adj.r.hi,r.r.hi-2*m);
            if(lo<hi){
                add_scaled(hi-lo,M[m],&adj[lo],&r[lo+2*m]);
                add_scaled(hi-lo,M[m],&extra[lo],&w[lo+2*m]);
            }
        }
        for(int k=r.r.lo;k<r.r.hi;++k) { r[k]*=invK[k]; w[k]*=invK[k]; }
        Band prev(f.r), prev_extra(f.r);
        double single=0., loop=0., incoming=0., outgoing=0.;
        for(int q=f.r.lo;q<f.r.hi;++q){
            int lo=std::max(Z0.r.lo,r.r.lo-q);
            int hi=std::min(Z0.r.hi,r.r.hi-q);
            double c0=0., c1=0., c2=0., e0=0., e1=0.;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
            for(int z=lo;z<hi;++z){
                double v=r[q+z], y=w[q+z];
                c0+=v*Z0[z];
                c1+=v*Z1[z];
                c2+=v*Z2[z];
                e0+=y*Z0[z];
                e1+=y*Z1[z];
            }
            double pq=Q[q];
            prev[q]=pq*c0;
            prev_extra[q]=pq*(e0+V*c1);
            single+=pq*f[q]*c1;
            loop+=pq*f[q]*c2;
            incoming+=pq*f.at(q+1)*c1;
            outgoing+=pq*f[q]*e1;
        }
        res.gb[i]=s*single/res.p;
        res.gd[i]=dloop*loop/res.p;
        res.gv[i]=V*prevA*incoming/res.p;
        res.gu[i]=a*outgoing/res.p;
        adj=std::move(prev);
        extra=std::move(prev_extra);
    }
};

inline Result evaluate(const Data &x) {
    const int n=x.n;
    std::vector<double> A(n+1),r(n+1),h(n+1);
    for(int i=0;i<n;++i) {
        if(x.u[i]<=0 || x.v[i]<=0 || x.t[i]<=0 || x.b[i]<0 ||
           x.d[i]<x.u[i]*x.v[i] || x.alpha[i]<=0)
            throw std::invalid_argument("outside active Hermite domain");
        A[i+1]=A[i]+x.u[i]*x.t[i];
        r[i]=x.v[i]/x.u[i];
    }
    for(int i=n-1;i>=0;--i) {
        if(r[i]<r[i+1]) throw std::invalid_argument("increasing Markov ratio");
        h[i]=h[i+1]+(r[i]-r[i+1])*A[i+1];
    }
    std::vector<Band> f;
    std::vector<Site> sites;
    f.reserve(n+1); sites.reserve(n);
    f.emplace_back(Range{0,1}); f.front()[0]=1.;
    int cap=0;
    for(int i=0;i<n;++i) {
        cap+=x.alpha[i];
        sites.emplace_back(x,i,cap,A[i],A[i+1],h[i],r[i]-r[i+1],f.back().r);
        f.push_back(sites.back().forward(f.back(),window(A[i+1]*h[i+1],cap,2)));
    }
    Result out(n);
    out.p=f.back()[0];
    if(!(out.p>0.) || !std::isfinite(out.p))
        throw std::runtime_error("unrepresentable Hermite probability");
    Band adj({0,1}), extra({0,1});
    adj[0]=1.;
    for(int i=n-1;i>=0;--i) sites[i].reverse(i,f[i],adj,extra,out);
    return out;
}

} // namespace semimoment_hermite

inline Result hermite(const Data &x) { return semimoment_hermite::evaluate(x); }
