#include "taylor.hpp"
#include <iostream>
#include <iomanip>
#include <cassert>
#include <functional>
using namespace std;

// Independent dense recurrence. F[beta] = P(D=beta) at fixed tilt.
Result reference(const Data& x){
    const int n=x.n;
    vector<int> stride(n),q(n);
    int length=1;
    long double mass=0.;
    vector<long double> s(n),mu(n);
    vector<vector<long double>>lambda(n,vector<long double>(n));
    for(int i=0;i<n;i++){
        stride[i]=length;
        length*=x.alpha[i]+1;
        mass+=(s[i]=(long double)x.b[i]*x.t[i])+(mu[i]=.5L*x.d[i]*x.t[i]*x.t[i]);
        for(int j=0;j<i;j++)mass+=(lambda[i][j]=lambda[j][i]=(long double)x.u[j]*x.t[j]*x.v[i]*x.t[i]);
    }
    vector<long double> p(length);
    p[0]=exp(-mass);
    for(int a=1;a<length;a++){
        int i=-1;
        for(int j=0;j<n;j++){
            q[j]=(a/stride[j])%(x.alpha[j]+1);
            if(q[j])i=j;
        }
        int b=a-stride[i];
        long double v=s[i]*p[b];
        if(q[i]>=2)v+=2*mu[i]*p[b-stride[i]];
        for(int j=0;j<i;j++)if(q[j])v+=lambda[i][j]*p[b-stride[j]];
        p[a]=v/q[i];
    }
    int a=length-1;
    Result y(n);
    y.p=p[a];
    for(int i=0;i<n;i++){
        y.gb[i]=s[i]*p[a-stride[i]]/p[a];
        if(x.alpha[i]>=2)y.gd[i]=mu[i]*p[a-2*stride[i]]/p[a];
        for(int j=0;j<i;j++){
            double v=lambda[i][j]*p[a-stride[i]-stride[j]]/p[a];
            y.gu[j]+=v;
            y.gv[i]+=v;
        }
    }
    return y;
}
int main(){
    cout<<scientific<<setprecision(4);
    bool pass=true;
    for(int n=1;n<=5;n++)for(double b:{.67,0.00003,0.013}){
        int k=n==5?10:19;
        Data x{n};
        for(int i=0;i<n;i++){
            x.alpha.push_back(k+(i*3)%7);
            x.b.push_back(b*(1.+.17*i));x.d.push_back(.52+.33*i);
            x.u.push_back(.66+.27*i);x.v.push_back(1.4-.18*i);
        }
        saddle(x);
        auto r=reference(x),q=taylor(x);
        auto err=[](double u,double v){return u==v?0.:abs(u/v-1);};
        double e=0;
        for(int i=0;i<n;i++){
            for(double z:{err(q.gb[i],r.gb[i]),err(q.gd[i],r.gd[i]),err(q.gu[i],r.gu[i]),err(q.gv[i],r.gv[i])}){
                if(!(z<1e-9))pass=false;
                e=max(e,z);
            }
        }
        cout<<"n "<<n<<" singleton base "<<b<<" relative errors p "<<err(q.p,r.p)<<" gradient "<<e<<endl;
        if(!(err(q.p,r.p)<1e-9))pass=false;
    }
    return !pass;
}
