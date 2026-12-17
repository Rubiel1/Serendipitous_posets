/* Exhaustive scan of all ladders with broken rungs L_{n,B}, B subset of {0..n-4}.
   Prints the minimum balance constant (double screening) and every B within 1e-9 of it.
   Exact rechecks are done in Python (ladders.py). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int n;
double bal(uint32_t B){
  uint32_t below[64]; int s=(n+1)/2, t=n/2;
  for(int v=0;v<n;v++){ below[v]=0;
    if(v>=2) below[v]|=below[v-2]|(1u<<(v-2));
    if(v>=3 && !((B>>(v-3))&1)) below[v]|=below[v-3]|(1u<<(v-3)); }
  static double T[40][40],R[40][40]; static int in[40][40];
  for(int i=0;i<=s;i++)for(int j=0;j<=t;j++){
    uint32_t set=0; for(int k=0;k<i;k++)set|=1u<<(2*k); for(int k=0;k<j;k++)set|=1u<<(2*k+1);
    int ok=1; if(i>0 && (below[2*(i-1)]&~set)) ok=0; if(j>0 && (below[2*(j-1)+1]&~set)) ok=0;
    in[i][j]=ok; }
  for(int i=0;i<=s;i++)for(int j=0;j<=t;j++){ T[i][j]=0; if(!in[i][j])continue;
    if(!i&&!j){T[i][j]=1;continue;} T[i][j]=(i?T[i-1][j]:0)+(j?T[i][j-1]:0);}
  for(int i=s;i>=0;i--)for(int j=t;j>=0;j--){ R[i][j]=0; if(!in[i][j])continue;
    if(i==s&&j==t){R[i][j]=1;continue;} R[i][j]=(i<s?R[i+1][j]:0)+(j<t?R[i][j+1]:0);}
  double e=T[s][t], best=0;
  /* pinched => decomposable: skip (return 1) */
  for(int k=1;k<s+t;k++){int c=0; for(int i=0;i<=s;i++){int j=k-i; if(j>=0&&j<=t&&in[i][j])c++;} if(c==1) return 1.0;}
  for(int i=1;i<=s;i++){ double acc=0; for(int j=1;j<=t;j++){
      if(in[i-1][j-1]&&in[i][j-1]) acc+=T[i-1][j-1]*R[i][j-1];
      double p=acc/e, b=p<0.5?p:1-p; if(p>1e-12 && p<1-1e-12 && b>best) best=b; } }
  return best; }
int main(int argc,char**argv){ n=atoi(argv[1]); int m=n-3; double mn=1; uint32_t arg=0;
  double *v=malloc(sizeof(double)<<m);
  for(uint32_t B=0;B<(1u<<m);B++){ v[B]=bal(B); if(v[B]<mn){mn=v[B];arg=B;} }
  printf("n=%d min=%.15f\n",n,mn);
  int cnt=0; for(uint32_t B=0;B<(1u<<m);B++) if(v[B]<mn+1e-9 && cnt<20){cnt++; printf("B="); for(int k=0;k<m;k++) if((B>>k)&1) printf("%d,",k); printf(" %.15f\n",v[B]);}
  return 0; }
