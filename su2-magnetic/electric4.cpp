// L=4 positive electric row transfer. Double exploratory computation only.
#include <vector>
#include <cmath>
#include <algorithm>
extern "C" void rows4(int q, const double* w, double* out) {
 const int count=q*q*q*q;
 std::vector<double> local(q*q*q*q);
 auto idx=[q](int u,int v,int a,int b){return ((u*q+v)*q+a)*q+b;};
 for(int u=0;u<q;u++)for(int v=0;v<q;v++)for(int a=0;a<q;a++)for(int b=0;b<q;b++){
 int lo=std::max(std::abs(u-v),std::abs(a-b)), hi=std::min(u+v,a+b);
 if((u+v+a+b)%2==0 && hi>=lo)local[idx(u,v,a,b)]=(1+(hi-lo)/2)*w[b];
 }
 #pragma omp parallel for schedule(static)
 for(int i=0;i<count;i++){
  std::vector<double> rs(q*q),tu(q*q);
  for(int j=0;j<count;j++){
   int ia[4],ja[4],ii=i,jj=j;double vert=1;
   for(int z=0;z<4;z++){ia[z]=ii%q;ja[z]=jj%q;ii/=q;jj/=q;vert*=w[ja[z]];}
   const double *r=&local[idx(ia[0],ja[0],0,0)],*s=&local[idx(ia[1],ja[1],0,0)],*t=&local[idx(ia[2],ja[2],0,0)],*u=&local[idx(ia[3],ja[3],0,0)];
   std::fill(rs.begin(),rs.end(),0);std::fill(tu.begin(),tu.end(),0);
   for(int a=0;a<q;a++)for(int b=0;b<q;b++){
    if(r[a*q+b])for(int c=0;c<q;c++)rs[a*q+c]+=r[a*q+b]*s[b*q+c];
    if(t[a*q+b])for(int c=0;c<q;c++)tu[a*q+c]+=t[a*q+b]*u[b*q+c];
   }
   double val=0;for(int a=0;a<q;a++)for(int c=0;c<q;c++)val+=rs[a*q+c]*tu[c*q+a];
   out[(long)i*count+j]=vert*val;
  }
 }
}
