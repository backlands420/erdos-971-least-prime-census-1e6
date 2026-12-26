#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static const int SP[]={2,3,5,7,11,13,17,19,23,29,31,37};
static int isprime(u64 n){
  if(n<2)return 0;
  for(int i=0;i<12;i++){if(n==(u64)SP[i])return 1;if(n%SP[i]==0)return 0;}
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){u64 x=powmod(SP[i],d,n);if(x==1||x==n-1)continue;int ok=0;
    for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}
    if(!ok)return 0;}
  return 1;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  double cs[6]={0,0.1,0.25,0.5,1,2};
  printf("d,phi,N0,N0.1,N0.25,N0.5,N1,N2,M\n");
  for(int k=1;k<argc;k++){
    u64 d=strtoull(argv[k],0,10);
    u64 phi=0; long long N[6]={0}; u64 M=0;
    long double L; 
    // phi
    {u64 n=d,r=d;for(u64 p=2;p*p<=n;p++)if(n%p==0){while(n%p==0)n/=p;r=r/p*(p-1);}if(n>1)r=r/n*(n-1);phi=r;}
    L=(long double)phi*logl((long double)d);
    long double thr[6];for(int i=0;i<6;i++)thr[i]=(1.0L+(long double)cs[i])*L;
    /* use exact decimal constants for c */
    thr[1]=(1.0L+0.1L)*L;thr[2]=(1.0L+0.25L)*L;thr[3]=(1.0L+0.5L)*L;
    long long cnt=0;
    #pragma omp parallel for num_threads(3) schedule(dynamic,4096) reduction(+:N[:6],cnt) reduction(max:M)
    for(u64 a=1;a<d;a++){
      if(gcd(a,d)!=1)continue;
      u64 p=a; if(p<2)p+=d;
      while(!isprime(p))p+=d;
      cnt++;
      if(p>M)M=p;
      for(int i=0;i<6;i++) if((long double)p>thr[i])N[i]++;
    }
    if(cnt!=(long long)phi){fprintf(stderr,"phi mismatch %llu\n",d);}
    printf("%llu,%llu,%lld,%lld,%lld,%lld,%lld,%lld,%llu\n",d,phi,N[0],N[1],N[2],N[3],N[4],N[5],M);
    fflush(stdout);
  }
}
