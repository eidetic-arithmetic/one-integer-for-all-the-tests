// Order 6. See "The fifth singular sample" for the error bounds.
// g++ -std=c++17 -O3 -fopenmp six.cpp -lgmpxx -lgmp -o six
// OMP_NUM_THREADS=4 ./six
// Needs 64-bit long, GMP and assertions. All divisions truncate toward zero.
#ifdef NDEBUG
#error This certificate requires assertions.
#endif
#include <gmpxx.h>
#include <array>
#include <cassert>
#include <algorithm>
#include <cstdio>
#include <map>
#include <vector>
static_assert(sizeof(long)>=8);
using namespace std;
using Z=mpz_class;
using Quad=array<int,4>;
using I=__int128;
constexpr I S=I(1000000000000000L)*1000000000000L;
const int g[]={0,1,4,8,12,15,16,17,20,24,28,31,32};
constexpr int H=340;
const Z D=Z(1)<<H;
Z power(const Z& a,int n){Z b;mpz_pow_ui(b.get_mpz_t(),a.get_mpz_t(),n);return b;}
int fact(int i){return i?i*fact(i-1):1;}
struct C{Z x,y;};
C mul(const C&a,const C&b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
C rot(C a,int k){
 switch(k%4){case 1:return {-a.y,a.x};case 2:return {-a.x,-a.y};case 3:return {a.y,-a.x};default:return a;}
}
C phase(Z u){ // u/D radians
 C r{D,0}; Z t=D;
 for(int k=1;k<=350;k++){
  t=(t*u)/(D*k); C w=rot({t,0},k);r.x+=w.x;r.y+=w.y;
 }
 return r;
}
// Integer locations on the 1/32 mesh. p counts preceding identical knots.
struct Shape{
 int a[6],p[6],sum=0,s=0; Z den=1;
 Shape(Quad t):a{0,g[t[0]],g[t[1]],g[t[2]],g[t[3]],32}{
  for(int i=0;i<6;i++){
   p[i]=(i&&a[i]==a[i-1])?p[i-1]+1:0;
   s+=p[i];sum+=a[i];
   for(int j=0;j<i;j++)if(a[i]!=a[j])den*=a[i]-a[j];
  }
 }
};

// One aperture layer. A mixed derivative divided by both factorials
// is stored in entry[a][b][p][r], scaled by D.
struct Table{
 C entry[33][33][5][5],center[25601]; Z norm[31],divisor;
 Table(int k){
  Z end("115269183937890995828129333079054701528181753683347668581831423312706022019998221");
  Z q=D*((16-g[k])*9*power(10,79)+g[k]*end)/(16*power(10,79));
  for(int i=0;i<=30;i++)norm[i]=Z(-34560)*power(10,27)*power(32,30-i)*power(D,8);
  divisor=power(q,15);
  for(int i=0;i<=25600;i++)center[i]=phase(-q*i/6144);
  for(int a=0;a<=32;a++)for(int b=0;b<=32;b++){
   C e=phase(q*a*b/1024);
   for(int p=0;p<=4;p++)for(int r=0;r<=4;r++){
    C c{};
    for(int j=0;j<=min(p,r);j++){
     int m=p+r-j;
     Z num=power(q,m)*power(a,r-j)*power(b,p-j);
     Z den=power(D,m)*power(32,p+r-2*j)*fact(j)*fact(p-j)*fact(r-j);
     C w=rot(e,m);c.x+=(w.x*num)/den;c.y+=(w.y*num)/den;
    }
    entry[a][b][p][r]=c;
   }
  }
 }
 I eval(const Shape&a,const Shape&b)const{
  // Leading-row minors on column subsets. After centering, the
  // resulting scale is D^7. Dividing by (q/D)^15 leaves D^8.
  C d[64];d[0].x=1;
  for(int mask=1;mask<64;mask++){
   int i=__builtin_popcount(mask)-1; C& v=d[mask];
   for(int m=mask;m;m&=m-1){
    int j=__builtin_ctz(m);const C& e=entry[a.a[i]][b.a[j]][a.p[i]][b.p[j]];
    C w=mul(d[mask^(1<<j)],e);
    if(__builtin_parity(mask>>(j+1))){v.x-=w.x;v.y-=w.y;}
    else{v.x+=w.x;v.y+=w.y;}
   }
  }
  C f=mul(d[63],center[a.sum*b.sum]);Z den=divisor*a.den*b.den;
  Z x=f.y*norm[a.s+b.s]/den;
  assert(abs(x)<=power(10,27)+1);
  Z t=abs(x),u=t>>60;
  I v=(I(u.get_ui())<<60)+(t.get_ui()&((1UL<<60)-1));
  return x<0?-v:v;
 }
};
Quad rev(Quad a,int m){return {m-a[3],m-a[2],m-a[1],m-a[0]};}
const int B[7][7]={
{727650,0,0,0,0,0,0},
{-2352735,3686400,-882000,445500,-294000,245760,-121275},
{3425884,-6488064,5785920,-3278880,2242240,-1900544,941094},
{-2569413,5111808,-5668320,6979500,-5668320,5111808,-2569413},
{941094,-1900544,2242240,-3278880,5785920,-6488064,3425884},
{-121275,245760,-294000,445500,-882000,3686400,-2352735},
{0,0,0,0,0,0,727650}};
I dot(int j,const I *x){
 I a=0;
 for(int i=0;i<7;i++)a+=B[j][i]*x[i];
 a/=727650;assert(-2*S<=a&&a<=2*S);return a;
}
struct Step{int row,ind[7];};
struct Plan{
 int cut;
 vector<int> idx;
 vector<Step> plan[4];
 vector<Quad> last;
 Quad canon(Quad t,int k){
  sort(t.begin(),t.begin()+min(k,cut));
  sort(t.begin()+min(k,cut),t.begin()+cut);
  sort(t.begin()+cut,t.begin()+max(k,cut));
  sort(t.begin()+max(k,cut),t.end());return t;
 }
 Plan(int c,const map<Quad,int>& ids):cut(c){
  map<Quad,int> prev;
  for(int k=0;k<=4;k++){
   map<Quad,int> next;
   for(int u=0;u<2401;u++){
    int v=u;Quad t;for(int& a:t){a=v%7;v/=7;}
    if(t!=canon(t,k))continue;
    int id=next.size();next[t]=id;
    if(k==0){
     for(int i=cut;i<4;i++)t[i]+=6;
     idx.push_back(ids.at(min(t,rev(t,12))));
    }else{
     if(k==4)last.push_back(t);
     Step s;s.row=t[k-1];
     for(int i=0;i<7;i++){t[k-1]=i;s.ind[i]=prev.at(canon(t,k-1));}
     plan[k-1].push_back(s);
    }
   }
   prev.swap(next);
  }
 }
 void apply(vector<I>& a,int cols){
  for(auto& steps:plan){
   vector<I> v(steps.size()*cols);int l=0;
   for(auto& s:steps)for(int j=0;j<cols;j++){
    I t[7];for(int i=0;i<7;i++)t[i]=a[s.ind[i]*cols+j];
    v[l++]=dot(s.row,t);
   }
   a.swap(v);
  }
 }
};
int main(){
 vector<Shape> a;map<Quad,int> ids;
 for(int i=0;i<=12;i++)for(int j=i;j<=12;j++)for(int k=j;k<=12;k++)for(int l=k;l<=12;l++){
  Quad t{i,j,k,l};if(t<=rev(t,12)){ids[t]=a.size();a.emplace_back(t);}
 }
 int n=a.size(),m=n*(n+1)/2;
 printf("shapes %d\n",n);fflush(stdout);
 vector<array<I,7>> vals(m);
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<7;k++){
  Table t(k);
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++)vals[i*(i+1)/2+j][k]=t.eval(a[i],a[j]);
  printf("layer %d done\n",k);fflush(stdout);
 }
 for(auto& v:vals){auto t=v;for(int j=0;j<7;j++)v[j]=dot(j,t.data());}
 #pragma omp parallel for schedule(dynamic)
 for(int h=0;h<42;h++){
  int u=h/7,k=h%7,w=0;while(u>w){u-=w+1;w++;}
  Plan p(4-u,ids),r(4-w,ids);
  int x=p.idx.size(),y=r.idx.size();vector<I> v;
  for(int i:p.idx)for(int j:r.idx){int l=max(i,j);v.push_back(vals[l*(l+1)/2+min(i,j)][k]);}
  p.apply(v,y);vector<I> b;
  for(int j=0;j<y;j++)for(int i=0;i<x;i++)b.push_back(v[i*y+j]);
  r.apply(b,x);
  int l=0,zeros=0;I low=S;
  for(auto t:r.last)for(auto s:p.last){
   int count=0;for(int j:t)count+=(j>0&&j<6);for(int j:s)count+=(j>0&&j<6);
   I z=b[l++];
   if(k==6&&u==0&&w==2&&s==Quad{0,0,0,0}&&t==Quad{0,0,6,6}){
    assert(z>=-2&&z<=2);zeros++;continue;
   }
   low=min(low,z-S/1000000000-count*S/5000-(k>0&&k<6)*S/1000);
  }
  printf("%d %d %d %d %ld %d\n",u,w,k,l,long(low/(S/1000000000000L)),zeros);fflush(stdout);
  assert(low>0);
 }
}
