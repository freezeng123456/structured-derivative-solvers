#pragma once
#include "common.hpp"
#include <Accelerate/Accelerate.h>
#include <complex>

// Single-threaded Fourier-Taylor comparator. Inputs use the positive saddle tilt.
// clang++ -std=c++17 -O3 ... -framework Accelerate
namespace taylor_detail {
using V = std::vector<double>;
using Z = std::complex<double>;
constexpr double H=51., pi=3.14159265358979323846;
struct Grid {
    double m;
    int o,l,r;
    V p;
    explicit Grid(double mean):m(mean),o(int(mean)),l(0),r(0){
        if(m==0.){p={1.};return;}
        int a=0,b=o;
        while(a<b){int k=(a+b)/2;if(dev(k,m)>H)a=k+1;else b=k;}
        l=a;
        a=o+1;b=a+int(std::sqrt(2*H*m)+2*H)+3;
        while(dev(b,m)<H) b+=b-o;
        while(a<b){int k=(a+b)/2;if(dev(k,m)<H)a=k+1;else b=k;}
        r=a+1; // includes a Poisson size-bias shift
        p.resize(r-l+1);
        p[o-l]=pmf(o,m);
        for(int k=o;k<r;k++)p[k+1-l]=p[k-l]*m/(k+1.);
        for(int k=o;k>l;k--)p[k-1-l]=p[k-l]*k/m;
    }
};
struct Split{
    V r,i;
    explicit Split(int m=0):r(m),i(m){}
    DSPDoubleSplitComplex at(int j=0){return {r.data()+j,i.data()+j};}
};
struct FFT {
    int m=8, lg=3;
    FFTSetupD plan;
    explicit FFT(int len){
        while(m<len){m*=2;lg++;}
        plan=vDSP_create_fftsetupD(lg,kFFTRadix2);
        if(!plan)throw std::runtime_error("Taylor FFT setup");
    }
    FFT(const FFT&)=delete;
    ~FFT(){vDSP_destroy_fftsetupD(plan);}
    void run(Split& a,int sign=FFT_FORWARD){
        auto z=a.at();
        vDSP_fft_zipD(plan,&z,1,lg,sign);
    }
    // FFT of z -> sum_a p(a) exp(i theta (a-o)) f(z+a).
    // kernel is the FFT of the reflected centered mass, divided by m.
    void correlation(Split &f,Split &kernel,int j,Split &out,int conj=1){
        int last=m-j;
        auto a=f.at(),b=kernel.at(j),c=out.at();
        vDSP_zvmulD(&b,1,&a,1,&c,1,last,conj);
        if(j){
            a=f.at(last);b=kernel.at();c=out.at(last);
            vDSP_zvmulD(&b,1,&a,1,&c,1,j,conj);
        }
        run(out,FFT_INVERSE);
    }
    // Add rho times the output convolution in frequency space.
    void accumulate(Split &f, Split &kernel,int j, Z rho, Split &out){
        auto part=[&](int d,int e,int len){
            double * __restrict ar=f.r.data()+d,* __restrict ai=f.i.data()+d;
            double * __restrict br=kernel.r.data()+e,* __restrict bi=kernel.i.data()+e;
            double * __restrict cr=out.r.data()+d,* __restrict ci=out.i.data()+d;
            double x=rho.real(),y=rho.imag();
            for(int t=0;t<len;t++){
                double u=ar[t]*br[t]-ai[t]*bi[t],v=ar[t]*bi[t]+ai[t]*br[t];
                cr[t]+=x*u-y*v; ci[t]+=y*u+x*v;
            }
        };
        if(j)part(0,m-j,j);
        part(j,0,m-j);
    }
};
struct Site {
    int alpha,period=8;
    double s,mu,scale;
    Site(int a,double b,double d):alpha(a),s(b),mu(d),scale(pmf(int(std::max(s,mu)),std::max(s,mu))){
        // Aliases require D-alpha to be a nonzero multiple of period
        // (allow 2 for a size bias). D has jumps <=2, E D = alpha.
        while(dev(a+period-2,double(a))<2*H)period*=2;
    }
};
inline double sincorr(double x) {
    if(std::abs(x)>.25)return std::sin(x)-x;
    double z=x*x;
    return x*z*(-1./6+z*(1./120+z*(-1./5040+z*(1./362880+z*(-1./39916800+z/6227020800.)))));
}
// Emit non-conjugate frequencies. In parity mode the two coefficients
// multiply even/odd values of the centered label sum. The real part of
// the sum incorporates the conjugate frequencies by multiplicity.
template<class Callback>
inline void frequencies(const Site& site,int q0,int m,bool parity,Callback emit){
    int p=site.period;
    double s=site.s,mu=site.mu;
    for(int j=0;j<=p/4;j++){
        double t=2*pi*j/p,st=std::sin(t),ct=std::cos(t),st2=std::sin(t/2);
        double energy=2*mu*st*st+2*s*st2*st2;
        if(energy>H)break;
        int k=j*(m/p);
        double phase=(s+2*mu-q0)*t+s*sincorr(t)+mu*sincorr(2*t);
        double factor=(j==0 || j==p/4 ? 1.:2.)/(p*site.scale);
        Z plus=std::polar(factor*std::exp(-energy),phase);
        Z u(ct,st);
        if(parity){
            // Compute 1-exp(-2s e^{it}) without subtracting near equals.
            double z=-2*s*ct,v=-2*s*st,e=std::exp(z),r=std::sin(v/2);
            Z odd=plus*Z(-std::expm1(z)+2*e*r*r,-e*std::sin(v));
            Z even=2.*plus-odd;
            if(q0&1)std::swap(even,odd);
            emit(k,u,even,odd);
        }else{
            emit(k,u,plus,Z());
            if(energy+2*s*ct<=H){
                Z minus=plus*std::polar(std::exp(-2*s*ct),-2*s*st);
                if(q0&1)minus=-minus;
                emit(k+m/2,-u,minus,Z());
            }
        }
    }
}
// At the first and last sites a cut label fixes all incident edges.
struct Edge {
    V val,one,two;
    Edge(const Grid& cut,const Site& site):val(cut.p.size()),one(val.size()),two(val.size()){
        int p=site.period;
        FFT fft(p);
        Split a(p),b(p);
        frequencies(site,site.alpha-cut.o,p,true,[&](int j,Z,Z even,Z odd){
            a.r[j]=even.real();a.i[j]=even.imag();b.r[j]=odd.real();b.i[j]=odd.imag();
        });
        fft.run(a,FFT_INVERSE);fft.run(b,FFT_INVERSE);
        auto h=[&](int k){
            int j=(k-cut.o)&(p-1);
            if(k>site.alpha)return 0.;
            return std::clamp((j&1)?b.r[j]:a.r[j],0.,1.);
        };
        for(int k=cut.l;k<=cut.r;k++){
            val[k-cut.l]=h(k);one[k-cut.l]=h(k+1);two[k-cut.l]=h(k+2);
        }
    }
    double contract(const Grid& cut,const Site& site,const V& g,int i, Result& y){
        double z=0.,b=0.,d=0.,e=0.;
        for(int k=cut.l;k<=cut.r;k++){
            int j=k-cut.l;
            double w=cut.p[j]*g[j];
            z+=w*val[j];b+=w*one[j];d+=w*two[j];e+=w*val[j]*k;
        }
        y.gb[i]=site.s*b;y.gd[i]=site.mu*d;
        (i==0?y.gu:y.gv)[i]=e;
        return z;
    }
};
inline int extent(const Grid &A,const Grid &B,const Grid &K){
    return std::max(A.r+B.r+1,K.r)-std::min(A.l+B.l,K.l)+1;
}
// Traverse K -> L. The reverse pass exchanges A,C and contracts the
// transition with the stored forward message to compute all four moments.
inline V step(const Site& site,const Grid& K,const Grid& L,const V& f,
              const Grid& A,const Grid& B,const Grid& C,bool parity,
              const V* g,int i,Result& result,int degreeParity,double oddBound){
    int channels=parity?2:1;
    FFT fft(std::max({site.period,extent(A,B,K),extent(C,B,L)}));
    int m=fft.m,mask=m-1;
    Split pa(m),pc(m),tmp(m);
    int ok=A.o+B.o, ol=B.o+C.o;
    for(int a=A.l;a<=A.r;a++)pa.r[(A.o-a)&mask]=A.p[a-A.l]/m;
    for(int c=C.l;c<=C.r;c++)pc.r[(c-C.o)&mask]=C.p[c-C.l]/m;
    fft.run(pa);fft.run(pc);
    std::vector<Split> F,G,ua,uc,out;
    for(int h=0;h<channels;h++){
        F.emplace_back(m);ua.emplace_back(m);out.emplace_back(m);
        for(int k=K.l;k<=K.r;k++)if(((k-ok)&(channels-1))==h)F[h].r[(k-ok)&mask]=f[k-K.l];
        fft.run(F[h]);
        if(g){
            G.emplace_back(m);uc.emplace_back(m);
            for(int l=L.l;l<=L.r;l++)if(((l-ol)&(channels-1))==h)G[h].r[(l-ol)&mask]=(*g)[l-L.l];
            fft.run(G[h]);
        }
    }
    double sb=0.,sd=0.,sa=0.,sc=0.;
    frequencies(site,site.alpha-A.o-C.o,m,parity,[&](int j,Z u,Z same,Z other){
        for(int h=0;h<channels;h++){
            fft.correlation(F[h],pa,j,ua[h]);
            if(g)fft.correlation(G[h],pc,j,uc[h],-1);
        }
        for(int h=0;h<channels;h++){
            auto &a=ua[h];
            if(g)for(int l=0;l<channels;l++){
                auto &c=uc[l];
                Z z{},z1{},z2{};
                for(int b=B.l;b<=B.r;b++){
                    int k=(b-B.o)&mask, k1=(k+1)&mask;
                    double p=B.p[b-B.l];
                    Z x(a.r[k],a.i[k]),y(c.r[k],c.i[k]);
                    z+=p*x*y;
                    z1+=p*Z(a.r[k1],a.i[k1])*y;
                    z2+=p*x*Z(c.r[k1],c.i[k1]);
                }
                Z w=(h==l?same:other),odd=parity?(h==l?other:same):same;
                sb+=(z*u*odd).real();
                sd+=(z*u*u*w).real();
                sa+=(z1*u*w).real();
                sc+=(z2*u*w).real();
            }
            std::fill(tmp.r.begin(),tmp.r.end(),0.);
            std::fill(tmp.i.begin(),tmp.i.end(),0.);
            for(int b=B.l;b<=B.r;b++){
                int k=(b-B.o)&mask;
                tmp.r[k]=B.p[b-B.l]*a.r[k];tmp.i[k]=B.p[b-B.l]*a.i[k];
            }
            fft.run(tmp);
            fft.accumulate(tmp,pc,j,same,out[h]);
            if(parity)fft.accumulate(tmp,pc,j,other,out[1-h]);
        }
    });
    if(g){
        result.gb[i]=site.s*sb;result.gd[i]=site.mu*sd;
        result.gu[i]=A.m*sa;result.gv[i]=C.m*sc;
    }
    for(auto& v:out)fft.run(v,FFT_INVERSE);
    V y(L.p.size());
    for(int k=L.l;k<=L.r;k++){
        int j=(k-ol)&mask;
        // An odd mismatch forces an odd singleton count at some processed site.
        double bound=((k^degreeParity)&1)?oddBound:1.;
        y[k-L.l]=std::clamp(out[j&(channels-1)].r[j]/L.p[k-L.l],0.,bound);
    }
    return y;
}
inline Result solve(const Data &x){
    int n=x.n;
    Result y(n);
    std::vector<Grid> cut;
    std::vector<Site> site;
    V u(n),v(n),pre(n+1),post(n+1);
    double s=0.,factor=1.;
    for(int i=0;i<n;i++){
        u[i]=x.u[i]*x.t[i];v[i]=x.v[i]*x.t[i];
        pre[i+1]=pre[i]+u[i];
        site.emplace_back(x.alpha[i],x.b[i]*x.t[i],.5*x.d[i]*x.t[i]*x.t[i]);
        factor*=site.back().scale;s+=site.back().s;
    }
    for(int i=n-1;i>=0;i--)post[i]=post[i+1]+v[i];
    for(int i=0;i<=n;i++)cut.emplace_back(pre[i]*post[i]);
    bool parity=s<.2;
    std::vector<V> forward(n);
    Edge first(cut[1],site[0]);
    double z;
    if(n==1)z=first.contract(cut[1],site[0],V{1.},0,y);
    else{
        forward[1]=first.val;
        int degreeParity=x.alpha[0]&1;
        double oddBound=parity?std::sinh(s):1.;
        for(int i=1;i<n-1;i++){
            Grid A(pre[i]*v[i]),B(pre[i]*post[i+1]),C(u[i]*post[i+1]);
            degreeParity^=x.alpha[i]&1;
            forward[i+1]=step(site[i],cut[i],cut[i+1],forward[i],A,B,C,parity,nullptr,i,y,degreeParity,oddBound);
        }
        Edge last(cut[n-1],site[n-1]);
        z=last.contract(cut[n-1],site[n-1],forward[n-1],n-1,y);
        V g=std::move(last.val);
        degreeParity=x.alpha[n-1]&1;
        for(int i=n-2;i>0;i--){
            Grid A(pre[i]*v[i]),B(pre[i]*post[i+1]),C(u[i]*post[i+1]);
            degreeParity^=x.alpha[i]&1;
            g=step(site[i],cut[i+1],cut[i],g,C,B,A,parity,&forward[i],i,y,degreeParity,oddBound);
        }
        first.contract(cut[1],site[0],g,0,y);
    }
    y.p=z*factor;
    for(auto* a:{&y.gb,&y.gd,&y.gu,&y.gv})for(double& v:*a)v/=z;
    return y;
}
}
inline Result taylor(const Data& x){return taylor_detail::solve(x);}
