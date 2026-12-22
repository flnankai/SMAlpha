// Off-diagonal graphical lasso on a correlation matrix.
// Build with c++ -O3 -std=c++11 -fPIC -shared xz_glasso.cpp -o _xz_glasso.so
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" int xz_solve(int n,const double *r,double lambda,double tol,double *out) {
    const int nn=n*n;
    std::vector<double> w(nn), tmp(n);
    for(int i=0;i<nn;i++) w[i]=(1.-lambda)*r[i];
    for(int i=0;i<n;i++) w[i*n+i]=1.;
    std::fill(out,out+nn,0.);
    for(int sweep=0;sweep<120;sweep++) {
        double change=0.;
        for(int j=0;j<n;j++) {
            // Solve the jth dual column update by lasso on the other variables.
            double *coef=out+j*n;
            const double *target=r+j*n;
            std::fill(tmp.begin(),tmp.end(),0.);
            for(int i=0;i<n;i++) if(coef[i]!=0.) {
                const double b=coef[i];
                const double *row=w.data()+i*n;
                for(int k=0;k<n;k++) tmp[k]+=b*row[k];
            }
            constexpr int maxit=5000;
            for(int it=0;it<maxit;it++) {
                double delta=0.;
                for(int i=0;i<n;i++) if(i!=j) {
                    const double z=target[i]-tmp[i]+coef[i];
                    const double b=(z>lambda) ? z-lambda : ((z < -lambda)?z+lambda:0.);
                    const double db=b-coef[i];
                    if(db!=0.) {
                        coef[i]=b;
                        delta=std::max(delta,std::abs(db));
                        const double *row=w.data()+i*n;
                        for(int k=0;k<n;k++) tmp[k]+=db*row[k];
                    }
                }
                if(delta<tol*.1) break;
                if(it+1==maxit) return -1;
            }
            for(int i=0;i<n;i++) if(i!=j) {
                change=std::max(change,std::abs(tmp[i]-w[j*n+i]));
                w[j*n+i]=w[i*n+j]=tmp[i];
            }
        }
        if(change<tol) {
            for(int j=0;j<n;j++) {
                double *coef=out+j*n;
                double d=1.;
                for(int i=0;i<n;i++) d-=w[j*n+i]*coef[i];
                if(!(d>0.)) return -2;
                const double c=1./d;
                for(int i=0;i<n;i++) coef[i]*=-c;
                coef[j]=c;
            }
            for(int j=0;j<n;j++) for(int i=0;i<j;i++)
                out[i*n+j]=out[j*n+i]=(out[i*n+j]+out[j*n+i])*.5;
            return sweep+1;
        }
    }
    return -3;
}
