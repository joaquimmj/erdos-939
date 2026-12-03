// near-miss finder: one of a,b,c,e in Q (5-powerful up to 5-free cofactor k), the others in P.
// case E: q - c = a + b  (lookup in pair-sum table S); case A: q + c = e - b (lookup in difference table D).
// Prints raw hits "E q k c v" / "A q k c v"; recovery and filtering done in post.py.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef struct{uint64_t v;uint32_t i,j;}T3;
static int cmpT(const void*a,const void*b){uint64_t x=((T3*)a)->v,y=((T3*)b)->v;return x<y?-1:x>y;}
static uint64_t g2(uint64_t a,uint64_t b){while(b){uint64_t t=a%b;a=b;b=t;}return a;}
static long lb(T3*A,long N,uint64_t v){long lo=0,hi=N;while(lo<hi){long mid=(lo+hi)/2;if(A[mid].v<v)lo=mid+1;else hi=mid;}return lo;}
typedef unsigned __int128 u128;
#define LOG 26
#define SZ (1u<<LOG)
static uint64_t *S,*D;
static inline uint64_t h(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;return x&(SZ-1);}
static void ins(uint64_t*T,uint64_t v){uint64_t i=h(v);while(T[i]&&T[i]!=v)i=(i+1)&(SZ-1);T[i]=v;}
static int has(uint64_t*T,uint64_t v){uint64_t i=h(v);while(T[i]){if(T[i]==v)return 1;i=(i+1)&(SZ-1);}return 0;}
int main(int argc,char**argv){
  uint64_t X=strtoull(argv[1],0,10);
  FILE*f=fopen("P.txt","r");uint64_t*P=malloc(8*200000);int n=0;while(fscanf(f,"%lu",&P[n])==1)n++;fclose(f);
  f=fopen("Q.txt","r");uint64_t*Q=malloc(8*20000000),*Kk=malloc(8*20000000);int m=0;while(fscanf(f,"%lu %lu",&Q[m],&Kk[m])==2)m++;fclose(f);
  S=calloc(SZ,8);D=calloc(SZ,8);long ns=0,nd=0;
  T3*SA=malloc(sizeof(T3)*20000000),*DA=malloc(sizeof(T3)*20000000);
  for(int i=0;i<n;i++)for(int j=i;j<n&&P[i]+P[j]<=X;j++){ins(S,P[i]+P[j]);SA[ns].v=P[i]+P[j];SA[ns].i=i;SA[ns].j=j;ns++;}
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ins(D,P[j]-P[i]);DA[nd].v=P[j]-P[i];DA[nd].i=i;DA[nd].j=j;nd++;}
  qsort(SA,ns,sizeof(T3),cmpT);qsort(DA,nd,sizeof(T3),cmpT);
  fprintf(stderr,"n=%d m=%d ns=%ld nd=%ld\n",n,m,ns,nd);
  for(int t=0;t<m;t++){uint64_t q=Q[t];
    for(int i=0;i<n;i++){uint64_t c=P[i];
      if(c<q && has(S,q-c)){uint64_t v=q-c;for(long r=lb(SA,ns,v);r<ns&&SA[r].v==v;r++){uint64_t a=P[SA[r].i],b=P[SA[r].j];
        if(c<=b && g2(g2(a,b),c)==1)printf("E k=%lu  %lu + %lu + %lu = %lu*\n",Kk[t],a,b,c,q);}}
      if(q+c<=X && has(D,q+c)){uint64_t v=q+c;for(long r=lb(DA,ns>nd?nd:nd,v);r<nd&&DA[r].v==v;r++){uint64_t b=P[DA[r].i],e=P[DA[r].j];
        if(c<=b && g2(g2(q,b),c)==1)printf("A k=%lu  %lu* + %lu + %lu = %lu\n",Kk[t],q,b,c,e);}}
      if(q+c>X && c>=q)break;}}
  return 0;}
