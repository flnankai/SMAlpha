// Sparse active set for exact off-diagonal graphical lasso column updates.
// g++ -O3 -march=native -ffp-contract=fast -fno-math-errno -std=c++11 -fPIC -shared xz_stop.cpp -o _xz_stop.so
#include <algorithm>
#include <cmath>
#include <vector>
#include <numeric>
#include <functional>

namespace {
struct Entry {
    int index; double strength;
    bool operator<(const Entry& b)const{return strength>b.strength;}
};
struct Solver {
    const int n;
    std::vector<double> w, ch, rhs, v, rm, beta;
    std::vector<int> active, na;
    std::vector<Entry> viol;
    Solver(int N):n(N),w(n*n),ch(n*n),rhs(n),v(n),rm(n),beta(n*n),active(n*n),na(n),viol(n){}
    void init(const double*r,double lam) {
        std::fill(na.begin(),na.end(),0);
        std::fill(beta.begin(),beta.end(),0.);
        for(int i=0;i<n*n;i++)
            w[i]=std::copysign(std::max(std::abs(r[i])-lam,0.),r[i]);
        for(int i=0;i<n;i++) w[i*n+i]=1.;
    }
    int update(int j,const double* target,double lam,double tol){
        int* ids=active.data()+j*n;
        int a=na[j];
        double* b=beta.data()+j*n;
        for(int it=0;it<50;it++){
            // Solve W_AA b_A = r_A - lambda*sign(b_A) on active coordinates.
            for(int l=0;l<a;l++){
                int i=ids[l];
                const double* Wi=w.data()+i*n;
                double* L=ch.data()+l*n;
                double diag=1.,res=target[i]-std::copysign(lam,b[i]);
                for(int k=0;k<l;k++) {
                    const double* D=ch.data()+k*n;
                    double s=Wi[ids[k]];
                    for(int h=0;h<k;h++)s-=L[h]*D[h];
                    s*=D[k]; L[k]=s;
                    res-=s*rhs[k];diag-=s*s;
                }
                if(!(diag>1.e-9))return -1;
                L[l]=1./std::sqrt(diag);
                rhs[l]=res*L[l];
            }
            for(int l=a-1;l>=0;l--){
                const double* L=ch.data()+l*n;
                double x=rhs[l]*L[l];
                rhs[l]=x;
                for(int k=0;k<l;k++)rhs[k]-=x*L[k];
            }
            int nn=0;
            for(int l=0;l<a;l++){
                int i=ids[l];double x=rhs[l];
                if(std::signbit(b[i])!=std::signbit(x) || std::abs(x)<1.e-14)b[i]=0.;
                else {b[i]=x;ids[nn++]=i;}
            }
            if(nn<a){a=nn;continue;}
            // Recompute the full vector to check *all* KKT conditions.
            double* __restrict__ tmp=v.data();
            std::fill(tmp,tmp+n,0.);
            for(int l=0;l<a;l++){
                int i=ids[l];
                const double c=b[i],* __restrict__ wi=w.data()+i*n;
                for(int k=0;k<n;k++)tmp[k]+=c*wi[k];
            }
            int nv=0;
            for(int k=0;k<n;k++){
                double err=std::abs(target[k]-tmp[k]);
                if(err>lam+tol*.01 && k!=j)viol[nv++]={k,err};
            }
            if(nv==0){na[j]=a; return a;}
            int m=(it>19)?1:std::max(10,a/2);
            if(nv>m){std::nth_element(viol.begin(),viol.begin()+m,viol.begin()+nv);nv=m;}
            for(int k=0;k<nv;k++){
                const int i=viol[k].index;
                if(b[i]!=0.)return -2;
                ids[a++]=i;
                b[i]=target[i]-tmp[i];
            }
        }
        return -3;
    }
    int solve(const double*r,double lam,double tol,double*out,bool cold){
        if(cold)init(r,lam);
        else {
            for(int k=0;k<n*n;k++)w[k]=std::max(r[k]-lam,std::min(w[k],r[k]+lam));
        }
        for(int sweep=0;sweep<60;sweep++) {
            double change=0.;
            for(int j=0;j<n;j++){
                int ok=update(j,r+j*n,lam,tol);
                if(ok<0)return ok;
                double* wj=w.data()+j*n;
                v[j]=1.;
                // Set the diagonal of the dual matrix exactly to one.
                for(int k=0;k<n;k++) {
                    double x=v[k];change=std::max(change,std::abs(wj[k]-x));
                    wj[k]=x;w[k*n+j]=x;
                }
            }
            if(change<=tol*.01) {
                std::fill(out,out+n*n,0.);
                for(int j=0;j<n;j++) {
                    const int* ids=active.data()+j*n;
                    const double* b=beta.data()+j*n,*wj=w.data()+j*n;
                    double den=1.;
                    for(int l=0;l<na[j];l++){int i=ids[l];den-=wj[i]*b[i];}
                    if(!(den>1.e-8))return -4;
                    const double d=1./den;out[j*n+j]=d;
                    for(int l=0;l<na[j];l++){int i=ids[l];double x=-.5*d*b[i];out[j*n+i]+=x;out[i*n+j]+=x;}
                }
                return sweep+1;
            }
        }
        return -5;
    }
};
}
extern "C" int xz_active(int n,int ns,const double* r,double lam,double tol,double* out,int*status){
    Solver s(n);
    int errors=0;
    for(int i=0;i<ns;i++){
        int a=i*n*n;
        int ok=s.solve(r+a,lam,tol,out+a,i==0 || status[i-1]<0);
        if(ok<0 && i)ok=s.solve(r+a,lam,tol,out+a,true);
        status[i]=ok;
        if(ok<0)errors++;
    }
    return errors;
}

// Vectorized stream of projected residual Gram matrices and top-k statistics.
extern "C" int xz_stream(int n,int t,int q,int ns,double H,const double* base,
                    const double* projections,double threshold,double lambda,double tol,
                    double* out,int*status,int cutoff,double margin) {
    int hit[10]={};
    Solver solver(n);
    int fail=0;
    std::vector<double> r(n*n), K(n*n),diag(n),meana(n),a(n),omit(n),v(n);
    double invt=1./t, invH=1./std::sqrt(H);
    for(int l=0;l<ns;l++) {
        const double* u=projections+l*n*q;
        for(int j=0;j<n;j++){
            double s=base[j*n+j];
            for(int k=0;k<q;k++)s-=u[k*n+j]*u[k*n+j];
            a[j]=u[(q-1)*n+j]*invH;
            omit[j]=std::abs(a[j])<=threshold*std::sqrt(s*invt/H)?a[j]:0.;
            diag[j]=1./std::sqrt(s*invt+omit[j]*omit[j]);
            meana[j]=a[j]*diag[j];
        }
        for(int i=0;i<n;i++){
            double* __restrict__ row=r.data()+i*n;
            for(int j=0;j<n;j++)row[j]=base[i*n+j];
            for(int k=0;k<q;k++){
                double d=u[k*n+i];const double* v0=u+k*n;
                for(int j=0;j<n;j++)row[j]-=d*v0[j];
            }
            for(int j=0;j<n;j++)row[j]=(row[j]*invt+omit[i]*omit[j])*diag[i]*diag[j];
            row[i]=1.;
        }
        int ok=solver.solve(r.data(),lambda,tol,K.data(),l==0||status[l-1]<=0);
        if(ok<0&&l)ok=solver.solve(r.data(),lambda,tol,K.data(),true);
        status[l]=ok;
        if(ok<0){fail++;continue;}
        for(int i=0;i<n;i++){
            const double* row=K.data()+i*n;
            double x=0.;
            for(int j=0;j<n;j++)x+=row[j]*meana[j];
            v[i]=t*x*x/row[i];
        }
        std::partial_sort(v.begin(),v.begin()+10,v.end(),std::greater<double>());
        double s=0.; for(int i=0;i<10;i++)out[l*10+i]=s+=v[i];
        // If *every* partial sum has at least cutoff strict exceedances, the
        // column that will maximize the observed standardized score also
        // has at least cutoff of them, whatever the final means and SDs.
        // Failed fits are excluded from the count and are recomputed in Python.
        if(cutoff>0 && l>=1 && status[0]>0) {
            bool stop=true;
            for(int i=0;i<10;i++) {
                if(out[l*10+i] > out[i]+margin*(1.+std::abs(out[i])))hit[i]++;
                if(hit[i]<cutoff)stop=false;
            }
            if(stop)break;
        }
    }
    return fail;
}
