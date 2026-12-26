#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint32_t *pr; static size_t np;
int main(int argc,char**argv){
  uint64_t N=1000000000ULL; uint8_t*b=calloc(N/2+1,1);
  for(uint64_t i=3;i*i<=N;i+=2) if(!b[i/2]) for(uint64_t j=i*i;j<=N;j+=2*i) b[j/2]=1;
  size_t cnt=1; for(uint64_t i=3;i<=N;i+=2) if(!b[i/2]) cnt++;
  pr=malloc(cnt*4); np=0; pr[np++]=2; for(uint64_t i=3;i<=N;i+=2) if(!b[i/2]) pr[np++]=i;
  double cs[6]={0,0.1,0.25,0.5,1,2};
  long double best=1e30L; uint32_t bd=0; double bc=0;
  for(uint32_t d=1000; d<=1000000; d++){
    uint32_t m=d,phi=d; for(uint32_t q=2;(uint64_t)q*q<=m;q++) if(m%q==0){ phi=phi/q*(q-1); while(m%q==0)m/=q;} if(m>1) phi=phi/m*(m-1);
    for(int ci=0;ci<6;ci++){
      long double T=(1.0L+(long double)cs[ci]) * (long double)phi * logl((long double)d);
      size_t lo=0,hi=np; while(lo<hi){size_t mid=(lo+hi)/2; if((long double)pr[mid]<=T) lo=mid+1; else hi=mid;}
      long double e1= lo<np? (long double)pr[lo]-T : 1e30L; long double e0= lo>0? T-(long double)pr[lo-1]:1e30L;
      long double e=e1<e0?e1:e0; if(e<best){best=e;bd=d;bc=cs[ci];}
    }
  }
  printf("min |p-T| over all d in [1000,1e6], c in set: %.9Lg at d=%u c=%g\n",best,bd,bc);
}
