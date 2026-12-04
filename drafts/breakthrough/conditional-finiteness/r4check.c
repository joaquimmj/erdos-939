/* Independent partial re-verification of the external claim (royvanrijn/jacobian-research,
 * ERDOS_939_PRIMITIVE_FOUR_FULL_TRIPLES.md): no a + b = c with a, b, c 4-full, gcd(a,b) = 1, max(a,b) <= 1e22.
 * Written from scratch for this repo (conditional-finiteness angle); algorithm differs from theirs:
 * per-residue-class SORTED MERGE (no hashing, no bit filters).
 *
 * Usage:
 *   r4check gen  B OUT        enumerate 4-full n <= 2B, write sorted 16-byte LE values to OUT (all) ; prints counts
 *   r4check run  B FILE i0 i1 for every summand index i in [i0,i1) (smaller summand b = S[i]), test all a >= b, a <= B
 *   r4check rand B FILE k seed   same for k random indices
 * Output: per run, number of pairs tested, number of 4-full sums (all, and those passing the 2,3 local rule), coprime hits.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
#define MOD 1296u /* 16*81 */

static u128 *V; static size_t NV, CAP;
static unsigned *P; static size_t NP;
static u128 LIM;

static void push(u128 x){ if(NV==CAP){CAP=CAP?2*CAP:1<<20; V=realloc(V,CAP*sizeof(u128));} V[NV++]=x; }
static void rec(u128 v, size_t i0){
  push(v);
  for(size_t i=i0;i<NP;i++){
    u128 p=P[i], q=p*p*p*p;
    if(q > LIM/v) break;
    u128 w=v*q;
    for(;;){ rec(w,i+1); if(w > LIM/p) break; w*=p; }
  }
}
static int cmp(const void*a,const void*b){ u128 x=*(u128*)a,y=*(u128*)b; return x<y?-1:x>y; }
static u128 parse(const char*s){ u128 x=0; for(;*s;s++){ if(*s=='e'){ int k=atoi(s+1); while(k--) x*=10; break;} x=x*10+(*s-'0'); } return x; }
static void pr(u128 x){ char b[64]; int n=0; do{b[n++]='0'+(int)(x%10); x/=10;}while(x); while(n) putchar(b[--n]); }
static u128 gcd(u128 a,u128 b){ while(b){u128 t=a%b;a=b;b=t;} return a; }

static void gen(u128 B,const char*out){
  LIM=2*B; unsigned L=1; while((u128)(L+1)*(L+1)*(L+1)*(L+1)<=LIM) L++;
  char*c=calloc(L+1,1); P=malloc(sizeof(unsigned)*(L+1));
  for(unsigned i=2;i<=L;i++){ if(c[i]) continue; P[NP++]=i; for(unsigned long j=(unsigned long)i*i;j<=L;j+=i) c[j]=1; }
  rec(1,0); qsort(V,NV,sizeof(u128),cmp);
  size_t ns=0; while(ns<NV && V[ns]<=B) ns++;
  printf("fourth-root prime limit %u, primes %zu, summands(<=B) %zu, targets(<=2B) %zu\n",L,NP,ns,NV);
  FILE*f=fopen(out,"wb"); for(size_t i=0;i<NV;i++){ unsigned char b[16]; for(int k=0;k<16;k++) b[k]=(unsigned char)(V[i]>>(8*k)); fwrite(b,1,16,f);} fclose(f);
}

static u128 *T; static size_t NT, NS;            /* all values (targets), NS = #summands */
static u128 *cls[MOD]; static size_t ncls[MOD];   /* per class, sorted */
static size_t *sidx[MOD];                         /* summand index of class members */

static void load(u128 B,const char*fn){
  FILE*f=fopen(fn,"rb"); fseek(f,0,SEEK_END); NT=ftell(f)/16; fseek(f,0,SEEK_SET);
  T=malloc(NT*16); for(size_t i=0;i<NT;i++){ unsigned char b[16]; if(fread(b,1,16,f)!=16) exit(3); u128 x=0; for(int k=15;k>=0;k--) x=(x<<8)|b[k]; T[i]=x; }
  fclose(f); NS=0; while(NS<NT && T[NS]<=B) NS++;
  for(size_t i=0;i<NT;i++) ncls[(unsigned)(T[i]%MOD)]++;
  for(unsigned r=0;r<MOD;r++){ cls[r]=malloc((ncls[r]+1)*16); sidx[r]=malloc((ncls[r]+1)*sizeof(size_t)); ncls[r]=0; }
  for(size_t i=0;i<NT;i++){ unsigned r=(unsigned)(T[i]%MOD); sidx[r][ncls[r]]=i; cls[r][ncls[r]++]=T[i]; }
}
static int ok23(unsigned ra,unsigned rb){ unsigned c=ra+rb; /* same local rule as the external checker */
  return !((ra%2==0&&rb%2==0)||(ra%3==0&&rb%3==0)||(c%2==0&&c%16!=0)||(c%3==0&&c%81!=0)); }

static int SKIP;
static unsigned long long npairs,nsum_all,nsum_loc,nhit;
/* all a with S-index >= i (a >= b), a <= B, via merge of class lists */
static void one(size_t i,u128 B){
  u128 b=T[i]; unsigned rb=(unsigned)(b%MOD);
  for(unsigned ra=0;ra<MOD;ra++){
    if(!ncls[ra]) continue;
    if(SKIP && !ok23(ra,rb)) continue; /* SKIP=1: drop pairs that cannot be coprime or whose sum cannot be 4-full at 2,3 */
    unsigned rc=(ra+rb)%MOD;
    u128*A=cls[ra]; size_t na=ncls[ra];
    /* first a in class with summand index >= i */
    size_t lo=0,hi=na; while(lo<hi){ size_t m=(lo+hi)/2; if(sidx[ra][m]<i) lo=m+1; else hi=m; }
    size_t ja=lo;
    u128*C=cls[rc]; size_t nc=ncls[rc];
    if(ja>=na || nc==0) continue;
    /* first target >= A[ja]+b */
    u128 c0=A[ja]+b; lo=0;hi=nc; while(lo<hi){ size_t m=(lo+hi)/2; if(C[m]<c0) lo=m+1; else hi=m; }
    size_t jc=lo; int loc=ok23(ra,rb);
    for(; ja<na && A[ja]<=B; ja++){
      npairs++;
      u128 c=A[ja]+b;
      while(jc<nc && C[jc]<c) jc++;
      if(jc>=nc){ npairs += 0; /* remaining a in this class have no target */
        size_t k=ja+1; while(k<na && A[k]<=B) {npairs++; k++;} break; }
      if(C[jc]==c){
        nsum_all++; if(loc) nsum_loc++;
        if(gcd(A[ja],b)==1){ nhit++; printf("HIT "); pr(b); printf(" + "); pr(A[ja]); printf(" = "); pr(c); printf("\n"); fflush(stdout);}
      }
    }
  }
}
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage\n"); return 2; }
  u128 B=parse(argv[2]);
  if(!strcmp(argv[1],"gen")){ gen(B,argv[3]); return 0; }
  load(B,argv[3]); SKIP=getenv("SKIP")&&atoi(getenv("SKIP"));
  if(!strcmp(argv[1],"run")){
    size_t i0=atol(argv[4]), i1=atol(argv[5]); if(i1>NS) i1=NS;
    for(size_t i=i0;i<i1;i++) one(i,B);
    printf("range [%zu,%zu) b<=",i0,i1); pr(T[i1-1]);
  } else { /* rand */
    long k=atol(argv[4]); srand48(atol(argv[5]));
    for(long t=0;t<k;t++){ size_t i=(size_t)(drand48()*NS); one(i,B); }
    printf("random %ld indices seed %s",k,argv[5]);
  }
  printf(" NS=%zu NT=%zu pairs=%llu sums4full=%llu sums4full_localrule=%llu coprime_hits=%llu\n",NS,NT,npairs,nsum_all,nsum_loc,nhit);
  return 0;
}
