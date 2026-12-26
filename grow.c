// iterated greedy growth of G-invariant constant-GC RC codes
// usage: grow n d mult lsiters tries seconds seed [w]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef uint64_t u64;
int n,d,w; u64 M55;
static u64 rs; static inline u64 rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int dist(u64 x,u64 y){u64 z=x^y;return __builtin_popcountll((z|z>>1)&M55);}
int G; int ga[4096],gb[4096],gs[4096];
static inline u64 act(int k,u64 x){u64 r=0;for(int i=0;i<n;i++){u64 c=(x>>(2*i))&3;int j=(ga[k]*i+gb[k])%n;r|=(c^(gs[k]?3:0))<<(2*j);}return r;}
void mkgroup(int m){ G=0; static int seen[64][64][2]; memset(seen,0,sizeof seen);
  static int qa[8192],qb[8192],qs[8192];int h=0,t=0; qa[t]=1;qb[t]=0;qs[t]=0;t++;seen[1][0][0]=1;
  int gen[3][3]={{m,0,0},{1,m?1:0,0},{n-1,n-1,1}}; int ng=m?3:1; int g0=m?0:2;
  while(h<t){int a=qa[h],b=qb[h],s=qs[h];h++;ga[G]=a;gb[G]=b;gs[G]=s;G++;
    for(int k=(m?0:2);k<3;k++){int a2=(gen[k][0]*a)%n,b2=(gen[k][0]*b+gen[k][1])%n,s2=s^gen[k][2];
      if(!seen[a2][b2][s2]){seen[a2][b2][s2]=1;qa[t]=a2;qb[t]=b2;qs[t]=s2;t++;}}} (void)ng;(void)g0;}
#define MAXC 200000
u64 code[MAXC];int nc=0; int orbof[MAXC]; int norb=0;
int pen(u64 x){int p=0;for(int k=1;k<G;k++){u64 y=act(k,x);if(y==x){if(gs[k])p+=d;continue;}int e=dist(x,y);if(e<d)p+=d-e;}
  for(int i=0;i<nc;i++){int e=dist(x,code[i]);if(e<d)p+=d-e;}return p;}
u64 randword(){u64 x=0;int pos[64];for(int i=0;i<n;i++)pos[i]=i;for(int i=0;i<n;i++){int j=i+rnd()%(n-i);int t=pos[i];pos[i]=pos[j];pos[j]=t;}
  for(int i=0;i<n;i++){int gc=i<w;int l=gc?(1+rnd()%2):((rnd()&1)?3:0);x|=(u64)l<<(2*pos[i]);}return x;}
void addorb(u64 x){int s0=nc;for(int k=0;k<G;k++){u64 y=act(k,x);int f=0;for(int j=s0;j<nc;j++)if(code[j]==y){f=1;break;}if(!f){code[nc]=y;orbof[nc]=norb;nc++;}}norb++;}
void delorb(int o){int k=0;for(int i=0;i<nc;i++)if(orbof[i]!=o){code[k]=code[i];orbof[k]=orbof[i];k++;}nc=k;}
int lsfind(int ls,u64 *out){u64 x=randword();int p=pen(x);
  for(int it=0;it<ls&&p>0;it++){int i=rnd()%n,j=rnd()%n;u64 y=x;
    if(rnd()&1){y^=3ULL<<(2*i);} else {u64 ci=(x>>(2*i))&3,cj=(x>>(2*j))&3;y&=~(3ULL<<(2*i));y&=~(3ULL<<(2*j));y|=cj<<(2*i)|ci<<(2*j);}
    int q=pen(y);if(q<=p||rnd()%16==0){x=y;p=q;}}
  *out=x;return p==0;}
int main(int argc,char**argv){n=atoi(argv[1]);d=atoi(argv[2]);int m=atoi(argv[3]);int ls=atoi(argv[4]);int tries=atoi(argv[5]);double secs=atof(argv[6]);rs=atoll(argv[7])*2654435761ULL+99;
  w=argc>8?atoi(argv[8]):n/2;M55=0;for(int i=0;i<n;i++)M55|=1ULL<<(2*i);mkgroup(m);fprintf(stderr,"G=%d\n",G);
  static u64 best[MAXC];int nbest=0;time_t T=time(0);
  while(difftime(time(0),T)<secs){
    int fails=0;while(fails<tries){u64 x;if(lsfind(ls,&x)){addorb(x);fails=0;}else fails++; if(difftime(time(0),T)>secs)break;}
    if(nc>nbest){nbest=nc;memcpy(best,code,8*nc);fprintf(stderr,"size %d (%d orbits) t=%.0f\n",nc/2,norb,difftime(time(0),T));}
    // perturb: drop ~1/3 orbits at random (renumber)
    static int alive[MAXC];int na=0;for(int i=0;i<nc;i++){int o=orbof[i];int f=0;for(int j=0;j<na;j++)if(alive[j]==o){f=1;break;}if(!f)alive[na++]=o;}
    int kill=1+na/3;for(int t=0;t<kill&&na;t++){int r=rnd()%na;delorb(alive[r]);alive[r]=alive[--na];}
  }
  printf("# n=%d d=%d w=%d mult=%d size=%d\n",n,d,w,m,nbest/2);
  const char L[]="ACGT";for(int i=0;i<nbest;i++){for(int p=0;p<n;p++)putchar(L[(best[i]>>(2*p))&3]);putchar('\n');}
}
