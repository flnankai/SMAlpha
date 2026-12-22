// LFM Q, split-trace and OBES infinity, evaluated on already projected rows.
// g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -fno-math-errno -ffp-contract=fast -fopenmp-simd -shared -fPIC fast_sign.cpp -o _fast_sign.so
#include <algorithm>
#include <cmath>
#include <vector>

using D=double;
using Arr=std::vector<D>;
using Syrk=void (*)(char*,char*,int*,int*,D*,D*,int*,D*,D*,int*);
using namespace std;

struct Kernel {
    int T,N,P;
    const D *F,*h,*W,*pa;
    D H=0.;
    Arr hh,d,ob,theta,nd,dt,id,a,zs,r2,sq,G,A,B,aa,bb,ab,tmp,wt,cw;
    Kernel(int t,int n,int p,const D*f,const D*H0,const D*w,const D*maps):
      T(t),N(n),P(p),F(f),h(H0),W(w),pa(maps),
      hh(t),d(n),ob(n),theta(n),nd(n),dt(n),id(n),a(n),zs(n*t),r2(t),sq(n*t),
      G(t*t),A(t*t),B(t*t),aa(t*t),bb(t*t),ab(t*t),tmp(p*t),wt(p*t),cw(t) {
        for(int i=0;i<t;i++)H+=(hh[i]=h[i]*h[i]);
    }

    int qstat(const D*z,D& answer){
        const D c=D(N)/T;
        fill(d.begin(),d.end(),0.);
        for(int i=0;i<T;i++){
            const D* row=z+i*N;
            D *row2=sq.data()+i*N;
            #pragma omp simd
            for(int j=0;j<N;j++){D v=row[j]*row[j];row2[j]=v;d[j]+=v;}
        }
        for(int j=0;j<N;j++) d[j]/=T;
        for(int it=0;;it++){
            if(it==500)return -1;
            #pragma omp simd
            for(int j=0;j<N;j++){id[j]=1./d[j];nd[j]=0.;}
            for(int i=0;i<T;i++){
                const D* row=sq.data()+i*N;
                D norm=0.;
                #pragma omp simd reduction(+:norm)
                for(int j=0;j<N;j++) norm+=row[j]*id[j];
                const D w=(r2[i]=1./norm);
                #pragma omp simd
                for(int j=0;j<N;j++) nd[j]+=w*row[j];
            }
            D diff=0.;
            #pragma omp simd reduction(max:diff)
            for(int j=0;j<N;j++){nd[j]*=c;diff=max(diff,abs(nd[j]/d[j]-1.));}
            if(diff<=1.e-7)break;
            d.swap(nd);
        }
        #pragma omp simd
        for(int j=0;j<N;j++){a[j]=0.;id[j]=1./sqrt(d[j]);}
        for(int i=0;i<T;i++){
            const D w=h[i]*sqrt(r2[i]);
            #pragma omp simd
            for(int j=0;j<N;j++){a[j]+=w*z[i*N+j];zs[i*N+j]=id[j]*z[i*N+j];}
        }
        D q=0.;
        #pragma omp simd reduction(+:q)
        for(int j=0;j<N;j++)q+=a[j]*a[j]/d[j];
        answer=N*(q/H-1.);
        return 0;
    }

    int obstat(const D*z,D&answer){
        fill(theta.begin(),theta.end(),0.);
        for(int i=0;i<T;i++){
            #pragma omp simd
            for(int j=0;j<N;j++)theta[j]+=z[i*N+j];
        }
        for(int j=0;j<N;j++)theta[j]/=T;
        fill(ob.begin(),ob.end(),0.);
        for(int i=0;i<T;i++){
            #pragma omp simd
            for(int j=0;j<N;j++){D x=z[i*N+j]-theta[j];ob[j]+=x*x;}
        }
        D s=0.;
        for(int j=0;j<N;j++)s+=ob[j];
        for(int j=0;j<N;j++)ob[j]*=N/s;
        const D c=D(N)/T;
        for(int it=0;it<500;it++){
            #pragma omp simd
            for(int j=0;j<N;j++){id[j]=1./ob[j];nd[j]=0.;dt[j]=0.;}
            D sumw=0.,sumr=0.,sumr2=0.;
            for(int i=0;i<T;i++){
                const D* row=z+i*N;
                D norm=0.;
                #pragma omp simd reduction(+:norm)
                for(int j=0;j<N;j++){
                    D x=row[j]-theta[j];a[j]=x;norm+=x*x*id[j];
                }
                const D r=sqrt(norm),w=1./r,w2=1./norm;
                sumw+=w;sumr+=r;sumr2+=norm;
                #pragma omp simd
                for(int j=0;j<N;j++){
                    D x=a[j];nd[j]+=w2*(x*x);dt[j]+=w*x;
                }
            }
            D err=0.;s=0.;
            #pragma omp simd reduction(max:err) reduction(+:s)
            for(int j=0;j<N;j++){
                nd[j]*=c;s+=nd[j];dt[j]/=sumw;
                err=max(err,abs(dt[j])/sqrt(ob[j]));
                err=max(err,abs(nd[j]/ob[j]-1.));
            }
            if(err<1.e-8){
                const D kappa=1.-H/T,m=sumw/T,den=1.-2.*kappa*m*sumr/T+kappa*m*m*sumr2/T;
                D v=0.;
                for(int j=0;j<N;j++)v=max(v,theta[j]*theta[j]/ob[j]);
                answer=T*N*m*m*v/den-2.*log(N)+log(log(N));
                return den>0 ? 0:-2;
            }
            #pragma omp simd
            for(int j=0;j<N;j++){theta[j]+=dt[j];ob[j]=nd[j]*(N/s);}
        }
        return -3;
    }

    // Evaluate rows l..u of (I - W F_[lo:hi]')G for the specified fit.
    void left(D* R,int l,int u,const D* w,int lo,int hi){
        fill(tmp.begin(),tmp.end(),0.);
        for(int r=lo;r<hi;r++)for(int k=0;k<P;k++){
            D x=F[r*P+k];
            #pragma omp simd
            for(int j=0;j<T;j++)tmp[k*T+j]+=x*G[r*T+j];
        }
        for(int i=l;i<u;i++){
            D*row=R+i*T;
            copy_n(G.data()+i*T,T,row);
            for(int k=0;k<P;k++){
                D x=w[i*P+k];
                #pragma omp simd
                for(int j=0;j<T;j++)row[j]-=x*tmp[k*T+j];
            }
        }
    }
    // R times the transpose of the second residual maker.
    void right(const D*R,D*RR,int l,int u,const D*w,int lo,int hi){
        for(int k=0;k<P;k++){
            for(int j=lo;j<hi;j++)wt[k*T+j]=F[j*P+k];
            for(int j=l;j<u;j++)tmp[k*T+j]=w[j*P+k];
        }
        for(int i=l;i<u;i++){
            D*row=RR+i*T;
            copy(R+i*T+l,R+i*T+u,row+l);
            for(int k=0;k<P;k++){
                D x=0.;
                #pragma omp simd reduction(+:x)
                for(int j=lo;j<hi;j++)x+=R[i*T+j]*wt[k*T+j];
                #pragma omp simd
                for(int j=l;j<u;j++)row[j]-=x*tmp[k*T+j];
            }
        }
    }
    D trace(Syrk syrk){
        char ul='U', trans='T';D one=1.,zero=0.;
        syrk(&ul,&trans,&T,&N,&one,zs.data(),&N,&zero,G.data(),&T);
        for(int i=0;i<T;i++)for(int j=0;j<i;j++)G[j*T+i]=G[i*T+j];
        const int m=T/2;D v=0.;
        for(int k=0;k<3;k++){
            const int cut=k==0?m+1:k==1?m-1:m;
            const int l=k==1?m:0,u=k==0?m:T;
            const D*w=W+k*2*P*T,*w2=w+P*T,*map=pa+k*2*T*T,*map2=map+T*T;
            left(A.data(),l,u,w,0,cut);
            left(B.data(),l,u,w2,cut,T);
            right(A.data(),aa.data(),l,u,w,0,cut);
            right(A.data(),ab.data(),l,u,w2,cut,T);
            right(B.data(),bb.data(),l,u,w2,cut,T);
            for(int i=l;i<u;i++){
                const int jl=(k==2&&i<m)?m:l,ju=(k==2&&i>=m)?m:u;
                const D ai=aa[i*(T+1)],bi=bb[i*(T+1)],abi=ab[i*(T+1)];
                D sum=0.;
                for(int j=jl;j<ju;j++){
                    if(i==j) continue;
                    const D x=map[i*T+j], y=map2[j*T+i];
                    const D num=ab[i*T+j]+x*ab[j*(T+1)]+y*abi+x*y*ab[j*T+i];
                    const D d1=ai+x*(2*aa[i*T+j]+x*aa[j*(T+1)]);
                    const D d2=bb[j*(T+1)]+y*(2*bb[i*T+j]+y*bi);
                    sum+=hh[j]*num*num/(d1*d2);
                }
                v+=hh[i]*sum;
            }
        }
        return N*N*v/(H*(H-1));
    }
};
extern "C" int fitqob(int nb,int t,int n,int p,const D*z,const D*Q,const D*h,const D*W,const D*pa,D*out,Syrk syrk){
    Kernel app(t,n,p,Q,h,W,pa);
    for(int i=0;i<nb;i++,z+=t*n,out+=3){
        int status=app.qstat(z,out[0]);if(status)return status;
        status=app.obstat(z,out[2]);if(status)return status;
        out[1]=app.trace(syrk);
        if(!(out[1]>0.))return -4;
    }
    return 0;
}
