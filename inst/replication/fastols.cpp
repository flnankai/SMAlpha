// c++ -O3 -march=native -fno-math-errno -std=c++11 -fPIC -shared fastols.cpp -o _fastols.so
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct Entry { int i,j; double value; };

// LDL' elimination. Only endpoints of surviving edges need to be included.
// A failed pivot triggers the original increase of C by 0.25.
double solve(int n,double *A,double *v) {
    double value=0.;
    for(int k=0;k<n;k++) {
        const double *a=A+k*n;
        const double pivot=a[k];
        if(!(pivot>0.)) return -1.;
        const double inv=1./pivot;
        const double z=v[k]*inv;
        value+=v[k]*z;
        for(int i=k+1;i<n;i++) {
            if(a[i]==0.) continue;
            double * __restrict__ b=A+i*n;
            const double factor=a[i]*inv;
            v[i]-=z*a[i];
            for(int j=i;j<n;j++) b[j]-=a[j]*factor;
        }
    }
    return value;
}

template<int K, bool Lower=false>
inline void downdate(int n,const double *__restrict__ G0,const double *__restrict__ proj,
                     const double *__restrict__ alpha,double H,double *__restrict__ G){
    for(int i=0;i<n;i++) {
        const double *r=G0+i*n;
        double *g=G+i*n;
        for(int j=0;j<(Lower?i+1:n);j++) {
            double q=H*alpha[i]*alpha[j];
            for(int k=0;k<K;k++)q+=proj[k*n+i]*proj[k*n+j];
            g[j]=r[j]-q;
        }
    }
}
}

extern "C" double fastols(int t,int n,int p,double H,double threshold,
    double *G,const double* alpha,double *out,const double *G0,const double *proj) {
    if(G0) {
        if(p==3) downdate<3>(n,G0,proj,alpha,H,G);
        else if(p==5) downdate<5>(n,G0,proj,alpha,H,G);
        else return -1.;
    }
    const double v=t-p-1;
    const double unit=std::sqrt(std::log(double(n))/t);
    const double screening=std::log(std::log(double(t)))*std::sqrt(std::log(double(n)));
    const double fly=2.*unit;
    const double limit=std::min(threshold,fly);
    const double sqrtH=std::sqrt(H);
    std::vector<double>x(n),scale(n);
    double select=0.,xx=0.,s1=0.,s2=0.,s3=0.,mx=0.;
    for(int i=0;i<n;i++) {
        const double ss=G[i*n+i];
        if(!(ss>0.))return -2.;
        const double zi=alpha[i]*alpha[i]*H*v/ss;
        scale[i]=1./std::sqrt(ss);
        x[i]=sqrtH*alpha[i]/std::sqrt(ss/t);
        if(std::abs(x[i])>screening) select+=x[i]*x[i];
        xx+=x[i]*x[i];
        s1+=zi;s2+=zi*zi;s3+=zi*zi*zi;mx=std::max(mx,zi);
    }
    double a=0.,b=0.,c=0.,d=0.;
    std::vector<Entry> edges;
    edges.reserve(n);
    for(int i=1;i<n;i++) {
        const double *g=G+i*n;
        for(int j=0;j<i;j++) {
            const double r=g[j]*scale[i]*scale[j];
            const double u=std::abs(r);
            if(u<=limit)continue;
            if(u>threshold) {
                const double r2=r*r, r4=r2*r2;
                a+=r2; b+=r4; c+=r4*r2; d+=r4*r4;
            }
            if(u>fly)edges.push_back({i,j,r});
        }
    }
    a=1.+2.*a/n; b=1.+2.*b/n; c=1.+2.*c/n; d=1.+2.*d/n;
    double C=2., quad=xx;
    if(!edges.empty()) {
        std::vector<int> id(n);
        std::vector<double> active(n),A;
        while(C*unit<1.) {
            const double cut=C*unit;
            std::fill(id.begin(),id.end(),-1);
            int m=0;
            double isolated=0.;
            for(const Entry &e:edges) if(std::abs(e.value)>cut)id[e.i]=id[e.j]=0;
            for(int i=0;i<n;i++) {
                if(id[i]<0)isolated+=x[i]*x[i];
                else {id[i]=m;active[m++]=x[i];}
            }
            if(m==0)break;
            A.assign(m*m,0.);
            for(int i=0;i<m;i++)A[i*m+i]=1.;
            for(const Entry &e:edges) if(std::abs(e.value)>cut)
                A[id[e.j]*m+id[e.i]]=std::copysign(std::abs(e.value)-cut,e.value);
            const double part=solve(m,A.data(),active.data());
            if(part>=0.) {quad=isolated+part;break;}
            C+=.25;
        }
    }
    const double mu2=v/(v-2.),mu4=3.*mu2*v/(v-4.),mu6=5.*mu4*v/(v-6.);
    const double q2=2*a+(10*a+4*b)/v;
    const double q4=72*a+24*b+(936*a+864*b+192*c)/v;
    const double q6=4050*a+5400*b+720*c+(101250*a+202500*b+114480*c+12960*d)/v;
    out[0]=(s1*(v-2.)/v-n)/std::sqrt(2*n*(v-1.)/(v-4.)*a);
    out[1]=(s1-n*mu2)/std::sqrt(n*q2);
    out[2]=(s2-n*mu4)/std::sqrt(n*q4);
    out[3]=(s3-n*mu6)/std::sqrt(n*q6);
    out[4]=mx;
    const double wald=(quad-n)/std::sqrt(2.*n);
    out[5]=wald+std::sqrt(double(n))*select;
    out[6]=(v/t)*wald-((t-v)/t)*std::sqrt(n*.5);
    return C;
}

// LS-only variant: recycle one scratch matrix, updating its lower half.
extern "C" int fastols_only(int t,int n,int p,double H,double threshold,
   int K,const double *G0,const double *packed,double *scores) {
    std::vector<double> G(n*n);
    for(int k=0;k<K;k++) {
        const double *a=packed+(p+1)*n*k;
        if(p==3)downdate<3,true>(n,G0,a+n,a,H,G.data());
        else if(p==5)downdate<5,true>(n,G0,a+n,a,H,G.data());
        else return -1;
        if(!(fastols(t,n,p,H,threshold,G.data(),a,scores+7*k,nullptr,nullptr)>0))return -2;
    }
    return 1;
}
