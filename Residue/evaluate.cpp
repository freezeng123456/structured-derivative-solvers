// clang++ -O3 -std=c++17 -mcpu=native -ffp-contract=off evaluate.cpp -framework Accelerate -o evaluate
#include "residue.hpp"
#include "hermite.hpp"
#include "taylor.hpp"
#include <cstdio>
#include <iostream>
#include <string>
#include <iomanip>
#include <memory>
#include <sys/resource.h>
#include <time.h>
namespace scale {
struct DD {
    double a,b;
    DD(double h=0,double l=0):a(h),b(l){}
    static DD sum(double a,double b){
        double y=a+b,z=y-a;return {y,(a-(y-z))+(b-z)};
    }
    DD operator-() const{return {-a,-b};}
    DD operator+(DD x) const{DD y=sum(a,x.a);return sum(y.a,(b+x.b)+y.b);}
    DD operator-(DD x) const{return *this+(-x);}
    DD operator*(DD x) const{
        double z=a*x.a;return sum(z,std::fma(a,x.a,-z)+(a*x.b+b*x.a));
    }
    DD operator/(DD x) const{
        double z=a/x.a;return sum(z,(*this-x*z).a/x.a);
    }
};
inline DD logarithm(double x) {
    int e; double y=std::frexp(x,&e);
    if(y<.7071067811865475){y*=2;--e;}
    DD w=DD(y-1)/DD::sum(y,1.),p=w*w,z;
    for(int i=43;i>=1;i-=2)z=z*p+DD(2.)/i;
    return w*z+DD(.69314718055994530942,2.319046813846299615e-17)*double(e);
}
inline DD logfac(int n) {
    if(n<16){DD y;for(int i=2;i<=n;i++)y=y+logarithm(i);return y;}
    double r=1./n,p=r*r;
    double c=r*(1./12+p*(-1./360+p*(1./1260+p*(-1./1680+p*(1./1188-p*691./360360)))));
    return logarithm(n)*(n+.5)-n+DD(.91893853320467274178,-3.87829415806724145e-17)+c;
}
inline DD logder(const Data &x,double prob){
    DD ret(std::log(prob)),acc;
    for(int i=0;i<x.n;i++){
        DD t=x.t[i];
        ret=ret+logfac(x.alpha[i])-logarithm(x.t[i])*x.alpha[i]
                +t*x.b[i]+t*t*(.5*x.d[i])+acc*t*x.v[i];
        acc=acc+t*x.u[i];
    }
    return ret;
}
}
static double cpu(){
    struct timespec t;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);
    return t.tv_sec+1.e-9*t.tv_nsec;
}
int main(int argc,char**argv) {
    if(argc<2)return 1;
    std::string method(argv[1]);
    Data x;
    std::cin>>x.n;
    x.alpha.resize(x.n);
    for(auto &a:x.alpha)std::cin>>a;
    for(auto p:{&x.b,&x.d,&x.u,&x.v}){
        p->resize(x.n);
        for(auto &a:*p)std::cin>>a;
    }
    if(!std::cin)return 2;
    std::unique_ptr<residue::Plan> plan;
    auto setup=[&](){
        plan.reset();
        saddle(x);
        if(method=="residue"||method=="unit")plan=std::make_unique<residue::Plan>(x,method=="residue");
    };
    std::vector<double> out(2+4*x.n);
    auto run=[&](){
        Result y=plan?plan->solve():(method=="hermite"?hermite(x):taylor(x));
        auto logd=scale::logder(x,y.p);
        out[0]=logd.a;out[1]=logd.b;
        int j=2;
        for(auto p:{&y.gb,&y.gd,&y.gu,&y.gv})
            for(double z:*p)out[j++]=z;
    };
    try{
        auto start=cpu();setup();auto mid=cpu();run();auto end=cpu();
        std::cout<<std::setprecision(17);
        for(double v:out) std::cout<<v<<" ";
        std::cout<<"\n";
        auto measure=[&](bool newplan){
            double t=cpu(),elapsed=0.;
            int k=0;
            do{
                if(newplan)setup();run();
                elapsed=cpu()-t;++k;
            }while(elapsed<.008 && k<128);
            return elapsed/k;
        };
        double warm=argc>2?0.:measure(false);
        double total=argc>2?0.:measure(true);
        struct rusage ru;
        getrusage(RUSAGE_SELF,&ru);
        std::cout<<mid-start<<" "<<end-mid<<" "<<warm<<" "<<total<<" "<<ru.ru_maxrss<<" "<<(plan?plan->r:0)<<"\n";
    }catch(const std::exception &e){std::cerr<<e.what()<<"\n";return 3;}
}
