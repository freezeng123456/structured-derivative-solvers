#include "hermite.hpp"
#include <cassert>
#include <iostream>
#include <iomanip>
#include <functional>

// Enumerate edge counts directly in the original model. Finish each term
// using exactly evaluated finite univariate masses, no mean tilting here.
static long double poisson_direct(int k,long double mu){
    if(k<0) return 0.L;
    long double t=std::exp(-mu);
    for(int j=1;j<=k;++j) t*=mu/j;
    return t;
}
static long double local_direct(int k,long double s,long double d){
    long double p=0;
    for(int j=0;j<=k/2 && k>=0;++j)
        p+=poisson_direct(k-2*j,s)*poisson_direct(j,d);
    return p;
}
static long double enumerate(const Data& x, std::vector<int> q){
    std::function<long double(int,int)> visit=[&](int i,int j) -> long double {
        if(i==x.n){
            long double t=1.;
            for(int k=0;k<x.n;++k) t*=local_direct(q[k],x.b[k]*x.t[k],
                                                 .5L*x.d[k]*x.t[k]*x.t[k]);
            return t;
        }
        if(j==x.n) return visit(i+1,i+2);
        long double sum=0.;
        for(int a=0;a<=std::min(q[i],q[j]);++a) {
            q[i]-=a; q[j]-=a;
            sum+=poisson_direct(a,x.u[i]*x.t[i]*x.v[j]*x.t[j])*visit(i,j+1);
            q[i]+=a; q[j]+=a;
        }
        return sum;
    };
    return visit(0,1);
}

static void test(Data x) {
    if(x.t.empty()) saddle(x);
    Result h=hermite(x);
    long double p=enumerate(x,x.alpha);
    long double maxerr=0.;
    auto check=[&](long double got,long double want) {
        long double err=want?std::abs(got/want-1):std::abs(got);
        if(!(err<1e-12)){
            std::cerr << "observed " << got << " expected " << want << "\n";
            std::abort();
        }
        maxerr=std::max(maxerr,err);
    };
    check(h.p,p);
    for(int i=0;i<x.n;++i){
        auto q=x.alpha;
        --q[i]; check(h.gb[i],x.b[i]*x.t[i]*enumerate(x,q)/p);
        --q[i]; check(h.gd[i],.5*x.d[i]*x.t[i]*x.t[i]*enumerate(x,q)/p);
        ++q[i];
        long double du=0.,dv=0.;
        for(int j=0;j<x.n;++j) if(i!=j) {
            --q[j];
            double u=x.u[std::min(i,j)],v=x.v[std::max(i,j)];
            (i<j?du:dv)+=u*v*x.t[i]*x.t[j]*enumerate(x,q)/p;
            ++q[j];
        }
        check(h.gu[i],du); check(h.gv[i],dv);
    }
    assert(h.gv.front()==0. && h.gu.back()==0.);
    std::cout << "n=" << x.n << " p=" << h.p << " max relative error=" << maxerr << "\n";
}
int main(){
    std::cout << std::setprecision(12);
    test({1,{11},{.8},{1.55},{1.},{1.},{}});
    test({2,{1,2},{.085,1.1},{2.,1.4},{.7,1.1},{1.4,.7},{}});
    test({3,{7,8,6},{.7,.9,1.1},{1.,1.5,.8},{1.,1.2,.8},{1.,.9,.5},{1.4,1.3,1.7}});
    test({4,{3,6,5,4},{1.3,.3,.4,1.2},{3.,2.,1.1,2.},{1.,.8,1.,1.2},{1.8,1.,.8,.48},{}});
}
