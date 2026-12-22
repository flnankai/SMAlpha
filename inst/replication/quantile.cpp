// Exact lower median of each column's pairwise absolute differences.
// Each search step counts sorted pairs. Only the last narrow band is sorted.
#include <algorithm>
#include <vector>
#include <cmath>
extern "C" int pairscale(int t,int n,const double *v,double *d){
 if(t<2||n<1)return -1;
 std::vector<double> a(t), candidates;
 std::vector<int> lo(t), hi(t), next(t);
 const int total=t*(t-1)/2, kth=(total-1)/2;
 candidates.reserve(t*3);
 for(int j=0;j<n;++j){
   for(int i=0;i<t;++i)a[i]=v[i*n+j];
   std::sort(a.begin(),a.end());
   int low=0, high=total;
   double left=0., right=a.back()-a[0];
   for(int i=0;i<t;++i){lo[i]=i+1;hi[i]=t;}
   for(int iter=0;iter<24 && high-low>t+25;++iter){
     double pivot=left+0.5*(right-left);
     if(!(left<pivot && pivot<right))break;
     int b=1,nlow=0;
     for(int i=0;i<t;++i){
       b=std::max(b,lo[i]);
       while(b<hi[i] && a[b]-a[i]<=pivot)++b;
       next[i]=b;
       nlow+=b-i-1;
     }
     if(nlow>kth){hi.swap(next);high=nlow;right=pivot;}
     else{lo.swap(next);low=nlow;left=pivot;}
   }
   candidates.clear();
   for(int i=0;i<t;++i)for(int b=lo[i];b<hi[i];++b)
     candidates.push_back(a[b]-a[i]);
   if(int(candidates.size())!=high-low || kth>=high||kth<low)return -2;
   std::nth_element(candidates.begin(),candidates.begin()+kth-low,candidates.end());
   d[j]=candidates[kth-low];
 }
 return 0;
}
