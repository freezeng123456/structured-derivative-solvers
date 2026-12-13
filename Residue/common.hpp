#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>
struct Data {
    int n;
    std::vector<int> alpha;
    std::vector<double> b,d,u,v,t;
};
struct Result {
    double p;
    std::vector<double> gb,gd,gu,gv;
    explicit Result(int n):p(0),gb(n),gd(n),gu(n),gv(n){}
};
inline double dev(int k, double mu) {
    if(k==0) return mu;
    if(mu==0) return std::numeric_limits<double>::infinity();
    const double a=k, v=(a-mu)/(a+mu);
    if(std::abs(v)>.15) return a*std::log(a/mu)+(mu-a);
    double y=(a-mu)*v, t=2*a*v;
    for(int j=3;j<29;j+=2) {
        t*=v*v;
        double y1=y+t/j;
        if(y1==y) break;
        y=y1;
    }
    return y;
}
inline double pmf(int k,double mu){
    if(k<0) return 0.;
    if(k==0) return std::exp(-mu);
    if(mu==0) return 0.;
    if(k<16) return std::exp(k*std::log(mu)-mu-std::lgamma(k+1.));
    const double r=1./k,p=r*r;
    const double c=r*(1./12+p*(-1./360+p*(1./1260+p*(-1./1680+p*(1./1188-p*691./360360)))));
    return std::exp(-dev(k,mu)-c)*std::sqrt(r*.15915494309189533577);
}
inline double saddle(Data &x){
    long long order=0;
    for(int a:x.alpha){
        if(a<=0)throw std::invalid_argument("remove inactive variables first");
        order+=a;
    }
    if(order>(1LL<<29))throw std::overflow_error("integer grid size");
    x.t.resize(x.n);
    for(int i=0;i<x.n;i++) x.t[i]=2.*x.alpha[i]/(x.b[i]+std::sqrt(x.b[i]*x.b[i]+4.*x.alpha[i]*x.d[i]));
    std::vector<double> f(x.n);
    for(int it=0;it<300;it++){
        double pre=0.,post=0.,err=0.;
        for(int i=0;i<x.n;i++){f[i]=x.b[i]+x.t[i]*x.d[i]+pre*x.v[i]; pre+=x.t[i]*x.u[i];}
        for(int i=x.n-1;i>=0;i--){
            f[i]=(f[i]+x.u[i]*post)*x.t[i];
            post+=x.t[i]*x.v[i];
            double ratio=x.alpha[i]/f[i];
            err=std::max(err,std::abs(1.-ratio));
            x.t[i]*=std::sqrt(ratio);
        }
        if(err<8e-15) return err;
    }
    throw std::runtime_error("saddle iteration");
}
