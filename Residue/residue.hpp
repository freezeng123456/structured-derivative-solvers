#pragma once
#include "common.hpp"
namespace residue {
using std::vector;
inline int mod(int k, int r){k%=r;return k<0?k+r:k;}
inline int maxstep(double rho,double limit,bool odd){
    if(2*rho<=limit) return 1;
    int r=int(3.14159265358979323846/std::asin(std::sqrt(limit/(2*rho))));
    if(odd && r%2==0) --r;
    return std::max(1,r);
}
struct Grid{
    int lo,hi,r,m;
    vector<double> p;
    int arg(int j) const{return lo+r*j;}
    void range(int l,int h,int step,int anchor) {
        r=step; lo=l+mod(anchor-l,r);
        m=std::max(0,(h-lo+r)/r); hi=lo+(m-1)*r;
    }
    void init(double mu,double H,int step,int anchor) {
        if(mu==0){range(0,0,step,anchor);}
        else{
            double w=std::sqrt((2*H)*mu);
            int l=std::max(0,int(mu-w)-3),h=int(mu+w+H)+4;
            while(l+2<mu && dev(l+2,mu)>H) ++l;
            while(h-2>mu && dev(h-2,mu)>H) --h;
            range(l,h,step,anchor);
        }
        p.resize(m);
        for(int j=0;j<m;j++)p[j]=pmf(arg(j),mu);
    }
};
struct Site {
    double a=0,b=0,c=0,s=0,mu=0;
    Grid A,B,C,Q,S;
    vector<double> qs,qm; // local joint masses with count insertions
    void local(int k, int r,double H,bool compressed){
        int rs=compressed?maxstep(1/(4/s+2/mu),H,true):1;
        S.init(s,H,rs,int(std::round(s)));
        int qlo=k-A.hi-C.hi, qhi=k-A.lo-C.lo;
        Q.range(std::max(0,qlo),qhi,r,qlo);
        Q.p.assign(Q.m,0.); qs.assign(Q.m,0.);qm.assign(Q.m,0.);
        for(int j=0;j<Q.m;j++){
            int q=Q.arg(j);
            double w=0.,sx=0.,mx=0.;
            int b0=mod(q-S.lo,2);
            for(int z=b0;z<S.m && S.arg(z)<=q;z+=2){
                int single=S.arg(z),loop=(q-single)/2;
                double f=S.p[z]*pmf(loop,mu);
                w+=f;sx+=f*single;mx+=f*loop;
            }
            Q.p[j]=rs*w;qs[j]=rs*sx;qm[j]=rs*mx;
        }
    }
};
struct Entry{double p,s,m,c,a;};
struct Plan {
    int n,r;
    vector<Site> site;
    vector<Grid> cut;
    vector<int> alpha;
    double H;
    explicit Plan(const Data &x,bool compressed=true):n(x.n),site(n),cut(n+1),alpha(x.alpha),H(43.+1.5*n){
        vector<int> inc(n,0);
        vector<double> f(n+1,0.);
        for(int i=0;i<n;i++){
            Site &g=site[i]; double t=x.t[i];
            g.mu=.5*x.d[i]*t*t;g.s=x.b[i]*t;
            for(int j=i+1;j<n;j++){
                double w=(x.u[i]*t)*(x.v[j]*x.t[j]);
                g.c+=w;site[j].a+=w;
                for(int h=i+1;h<j;h++) site[h].b+=w;
                if(j-i<=2){++inc[i];++inc[j];}
            }
            f[i+1]=g.b+g.c;
        }
        const double eta=.80, g0=.4, cos2=std::pow(std::cos(g0*.5),2);
        bool strong=true;
        double rho=1e300,rhostrong=rho;
        for(int i=0;i<n;i++){
            const Site &g=site[i];
            strong&=std::min(2*g.s,(1-std::cos(g0))*g.s+(1-std::cos(2*g0))*eta*g.mu)>H;
            for(int j=i+1;j<std::min(n,i+3);j++){
                double w=(x.u[i]*x.t[i])*(x.v[j]*x.t[j]);
                double charge=(inc[i]/g.mu+inc[j]/site[j].mu)/eta;
                rho=std::min(rho,1/(4/w+charge));
                rhostrong=std::min(rhostrong,1/(1/w+charge/(4*cos2)));
            }
        }
        r=(!compressed || n<2)?1:std::max(maxstep(rho,H,true),strong?maxstep(rhostrong,H,false):1);
        for(int h=0;h<=n;h++)
            cut[h].init(f[h],H,r,int(std::round(f[h])));
        for(const Grid &h:cut) {
            if(!h.m || !(h.p.front()>0.) || !(h.p.back()>0.))
                throw std::range_error("cut mass underflow");
        }
        for(int i=0;i<n;i++){
            Site &g=site[i];int z=int(std::round(g.b));
            g.A.init(g.a,H,r,cut[i].lo-z);
            g.B.init(g.b,H,r,z);
            g.C.init(g.c,H,r,cut[i+1].lo-z);
            g.local(alpha[i],r,H,compressed);
        }
    }
    vector<Entry> layer(int i) const {
        const Site &g=site[i];
        const Grid &A=g.A,&B=g.B,&C=g.C,&Q=g.Q,&in=cut[i],&out=cut[i+1];
        if(in.m && out.m>std::numeric_limits<int>::max()/in.m)
            throw std::overflow_error("table index");
        vector<Entry> table(in.m*out.m);
        const double scale=double(i==0?1:r)*(i>0 && i+1<n?r:1);
        for(int h=0;h<in.m;h++) {
            int a1=(in.arg(h)-B.lo-A.lo)/r;
            for(int k=0;k<out.m;k++){
                int c1=(out.arg(k)-B.lo-C.lo)/r;
                int q1=(alpha[i]-in.arg(h)-out.arg(k)+2*B.lo-Q.lo)/r;
                int mlo=std::max({0,a1-A.m+1,c1-C.m+1,(1-q1)/2});
                int mhi=std::min({B.m-1,a1,c1,(Q.m-1-q1)/2});
                if(mlo>mhi || q1+2*mlo>=Q.m) continue;
                double val=0.,gs=0.,gm=0.,gc=0.,ga=0.;
                for(int z=mlo;z<=mhi;z++){
                    int q=q1+2*z;
                    double w=A.p[a1-z]*B.p[z]*C.p[c1-z];
                    double v=w*Q.p[q];
                    val+=v;gs+=w*g.qs[q];gm+=w*g.qm[q];
                    gc+=v*C.arg(c1-z);ga+=v*A.arg(a1-z);
                }
                table[h*out.m+k]={scale*val,scale*gs,scale*gm,scale*gc,scale*ga};
            }
        }
        return table;
    }
    Result solve() const {
        Result y(n);
        vector<vector<Entry>> T(n);
        vector<vector<double>> left(n+1); left[0]={1.};
        for(int i=0;i<n;i++) {
            T[i]=layer(i);
            auto &L=left[i+1]; L.assign(cut[i+1].m,0.);
            for(int h=0;h<cut[i].m;h++){
                auto t=T[i].data()+h*L.size();
                for(int k=0;k<int(L.size());k++) L[k]+=left[i][h]*t[k].p;
            }
            for(int k=0;k<int(L.size());k++) L[k]/=cut[i+1].p[k];
        }
        y.p=left[n].at(0);
        if(!(y.p>0.) || !std::isfinite(y.p)) throw std::range_error("probability");
        vector<double> right(1,1.);
        for(int i=n-1;i>=0;i--) {
            int m=cut[i+1].m;
            vector<double> prev(cut[i].m);
            double gs=0.,gm=0.,gc=0.,ga=0.;
            for(int h=0;h<cut[i].m;h++){
                auto t=T[i].data()+h*m;
                double sum=0.;
                for(int k=0;k<m;k++){
                    double w=left[i][h]*right[k];
                    sum+=right[k]*t[k].p;
                    gs+=w*t[k].s;gm+=w*t[k].m;gc+=w*t[k].c;ga+=w*t[k].a;
                }
                prev[h]=sum/cut[i].p[h];
            }
            y.gb[i]=gs/y.p;y.gd[i]=gm/y.p;y.gu[i]=gc/y.p;y.gv[i]=ga/y.p;
            right.swap(prev);
        }
        return y;
    }
};
}
