// Erdos 971: for each d in [D0,D1], count reduced residues a with p(a,d) > (1+c) phi(d) log d,
// c in {0,0.1,0.25,0.5,1,2}. Optional full mode: also max_a p(a,d).
// usage: c971 D0 D1 PMAX full_upto out.csv nthreads
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
static uint32_t *primes; static size_t np;
static const double CS[6]={0,0.1,0.25,0.5,1,2};
static void sieve(uint64_t N){
  uint8_t *b=calloc(N/2+1,1); // odd only
  for(uint64_t i=3;i*i<=N;i+=2) if(!b[i/2]) for(uint64_t j=i*i;j<=N;j+=2*i) b[j/2]=1;
  size_t cnt=1; for(uint64_t i=3;i<=N;i+=2) if(!b[i/2]) cnt++;
  primes=malloc(cnt*4); np=0; primes[np++]=2;
  for(uint64_t i=3;i<=N;i+=2) if(!b[i/2]) primes[np++]=(uint32_t)i;
  free(b);
}
int main(int argc,char**argv){
  uint32_t D0=atoi(argv[1]),D1=atoi(argv[2]); uint64_t PMAX=strtoull(argv[3],0,10);
  uint32_t FULL=atoi(argv[4]); const char*out=argv[5]; int nt=atoi(argv[6]);
  sieve(PMAX); fprintf(stderr,"primes %zu up to %llu\n",np,(unsigned long long)PMAX);
  uint32_t n=D1-D0+1;
  uint32_t *phi_=malloc(n*4); uint32_t (*cnt)[6]=malloc((size_t)n*24); uint32_t *maxp=calloc(n,4);
  omp_set_num_threads(nt);
  int fail=0;
  #pragma omp parallel
  {
    uint8_t *st=malloc(1100000); uint32_t *pf=malloc(64*4);
    #pragma omp for schedule(dynamic,16)
    for(uint32_t d=D0; d<=D1; d++){
      // prime factors of d
      int k=0; uint32_t m=d; for(uint32_t q=2;(uint64_t)q*q<=m;q++){ if(m%q==0){pf[k++]=q; while(m%q==0)m/=q;} } if(m>1) pf[k++]=m;
      memset(st,0,d); uint32_t phi=d;
      for(int i=0;i<k;i++){ phi=phi/pf[i]*(pf[i]-1); for(uint32_t r=0;r<d;r+=pf[i]) st[r]=1; }
      phi_[d-D0]=phi;
      double L=phi*log((double)d);
      uint64_t M=UINT64_C(0xFFFFFFFFFFFFFFFF)/d+1;
      size_t idx=0; uint32_t hits=0, last=0;
      for(int ci=0;ci<6;ci++){
        double T=(1+CS[ci])*L;
        // primes p <= T count as <=T : "p > T" means not hit by primes <= T
        while(idx<np && (double)primes[idx]<=T){
          uint32_t p=primes[idx++]; uint64_t lo=M*p; uint32_t r=(uint32_t)(((__uint128_t)lo*d)>>64);
          uint8_t s=st[r]; hits+=!s; if(!s) last=p; st[r]=1;
        }
        if(idx>=np && (double)primes[np-1]<T){ fail=1; }
        cnt[d-D0][ci]=phi-hits;
      }
      if(d<=FULL){
        // continue until all filled
        while(hits<phi){
          if(idx>=np){fail=1;break;}
          uint32_t p=primes[idx++]; uint64_t lo=M*p; uint32_t r=(uint32_t)(((__uint128_t)lo*d)>>64);
          uint8_t s=st[r]; if(!s){hits++; last=p;} st[r]=1;
        }
        maxp[d-D0]=last;
      }
    }
  }
  if(fail){fprintf(stderr,"PRIME TABLE EXHAUSTED\n"); return 1;}
  FILE*f=fopen(out,"w"); fprintf(f,"d,phi,n_c0,n_c0.1,n_c0.25,n_c0.5,n_c1,n_c2,maxp\n");
  for(uint32_t d=D0;d<=D1;d++){ fprintf(f,"%u,%u",d,phi_[d-D0]); for(int c=0;c<6;c++) fprintf(f,",%u",cnt[d-D0][c]); fprintf(f,",%u\n",maxp[d-D0]); }
  fclose(f); return 0;
}
