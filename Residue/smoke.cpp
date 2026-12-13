#include <iostream>
#include <iomanip>
#include "residue.hpp"
int main(){
    std::cout<<std::setprecision(16);
    for(int m:{1,2,4,16,128,512,2048,32768,1<<20,1<<25}){
        for(double b:{1.,0.000125}){
            Data x{4,{m,m+1,m+2,m+4},{b,b,b,b},{2,2,2,2},{1,1,1,1},{1,.9,.8,.7},{}};
            saddle(x);
            residue::Plan p(x);
            Result y=p.solve();
            std::cout<<m<<" "<<b<<" "<<p.r<<" "<<p.cut[2].m<<" "<<p.site[1].S.r<<" "<<y.p;
            double e=0.;
            for(int i=0;i<x.n;i++)e=std::max(e,std::abs((y.gb[i]+2*y.gd[i]+y.gu[i]+y.gv[i])/x.alpha[i]-1.));
            std::cout<<" "<<e;
            for(auto v:{y.gb,y.gd,y.gu,y.gv})for(double a:v)std::cout<<" "<<a;
            if(m<4096){auto w=residue::Plan(x,false).solve();std::cout<<" "<<y.p/w.p-1;}
            std::cout<<"\n";
        }
    }
}
