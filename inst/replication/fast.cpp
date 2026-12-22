// Scalar AR-GARCH and cross-sectional AR recursions, with no fused operations.
#include <algorithm>
#include <cmath>
extern "C" void ar1(double *g,int t,int n){
 const double c=std::sqrt(.84);
 for(int i=0;i<t;++i)for(int j=1;j<n;++j){
  const int k=i*n+j;
  g[k]=.4*g[k-1]+c*g[k];
 }
}
extern "C" void garchpath(double *z, int t,int p, double *rho,double *omega,double *a,double *b){
 for(int j=0;j<p;++j){
  double prev=0.,h=omega[j],e=0.;
  const double c=omega[j]*(1.-a[j]-b[j]);
  for(int i=0;i<t;++i){
   h=std::max(c+a[j]*(e*e)+b[j]*h,1.e-8);
   e=std::sqrt(h)*z[i*p+j];
   prev=rho[j]*prev+e;
   z[i*p+j]=prev;
  }
 }
}
