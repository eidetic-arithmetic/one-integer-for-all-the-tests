// Order 5. See "The fifth singular sample" for the error bounds.
// g++ -std=c++17 -O3 -fopenmp five.cpp -lgmpxx -lgmp -o five
// OMP_NUM_THREADS=4 ./five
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
using Triple=array<int,3>;
constexpr long S=100000000000000000L;
constexpr int H=220;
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
 for(int k=1;k<=260;k++){
  t=(t*u)/(D*k); C w=rot({t,0},k);r.x+=w.x;r.y+=w.y;
 }
 return r;
}
// Integer locations on the 1/20 mesh. p counts preceding identical knots.
struct Shape{
 int a[5],p[5],sum=0,s=0; Z den=1;
 Shape(Triple t):a{0,t[0],t[1],t[2],20}{
  for(int i=0;i<5;i++){
   p[i]=(i&&a[i]==a[i-1])?p[i-1]+1:0;
   s+=p[i];sum+=a[i];
   for(int j=0;j<i;j++)if(a[i]!=a[j])den*=a[i]-a[j];
  }
 }
};
struct Val{long x,y;};
// One aperture layer. A mixed derivative divided by both factorials
// is stored in entry[a][b][p][r], scaled by D.
struct Table{
 C entry[21][21][5][5],center[6401]; Z norm[21],divisor;
 Table(int k){
  Z pi("3141592653589793238462643383279502884197169399375105820974944");
  Z q=(D*((25-k)*5*power(10,60)+4*k*pi))/(25*power(10,60));
  for(int i=0;i<=20;i++)norm[i]=Z(-288)*S*power(20,20-i)*power(D,4);
  divisor=power(q,10);
  for(int i=0;i<=6400;i++)center[i]=phase(-q*i/2000);
  for(int a=0;a<=20;a++)for(int b=0;b<=20;b++){
   C e=phase(q*a*b/400);
   for(int p=0;p<=4;p++)for(int r=0;r<=4;r++){
    C c{};
    for(int j=0;j<=min(p,r);j++){
     int m=p+r-j;
     Z num=power(q,m)*power(a,r-j)*power(b,p-j);
     Z den=power(D,m)*power(20,p+r-2*j)*fact(j)*fact(p-j)*fact(r-j);
     C w=rot(e,m);c.x+=(w.x*num)/den;c.y+=(w.y*num)/den;
    }
    entry[a][b][p][r]=c;
   }
  }
 }
 Val eval(const Shape&a,const Shape&b)const{
  // Leading-row minors on column subsets. After centering, the
  // resulting scale is D^6. Dividing by (q/D)^10 leaves D^4.
  C d[32];d[0].x=1;
  for(int mask=1;mask<32;mask++){
   int i=__builtin_popcount(mask)-1; C& v=d[mask];
   for(int m=mask;m;m&=m-1){
    int j=__builtin_ctz(m);const C& e=entry[a.a[i]][b.a[j]][a.p[i]][b.p[j]];
    C w=mul(d[mask^(1<<j)],e);
    if(__builtin_parity(mask>>(j+1))){v.x-=w.x;v.y-=w.y;}
    else{v.x+=w.x;v.y+=w.y;}
   }
  }
  C f=mul(d[31],center[a.sum*b.sum]);Z den=divisor*a.den*b.den;
  Z x=f.x*norm[a.s+b.s]/den,y=f.y*norm[a.s+b.s]/den;
  assert(abs(x)<=S+1&&abs(y)<=S+1);return {x.get_si(),y.get_si()};
 }
};
Triple rev(Triple a,int m){return {m-a[2],m-a[1],m-a[0]};}
vector<Triple> triples(int m){
 vector<Triple> v;
 for(int i=0;i<=m;i++)for(int j=i;j<=m;j++)for(int k=j;k<=m;k++){
  Triple a{i,j,k};if(a<=rev(a,m))v.push_back(a);
 }
 return v;
}
// 240 times inverse degree-five Bernstein collocation.
const int B[6][6]={
 {240,0,0,0,0,0},{-308,1200,-1200,800,-300,48},{269,-1450,2950,-2300,925,-154},
 {-154,925,-2300,2950,-1450,269},{48,-300,800,-1200,1200,-308},{0,0,0,0,0,240}};
constexpr int L=216,N=L*L*6;
void convert(vector<Val>&v){
 for(int h=1;h<N;h*=6)for(int i=0;i<N;i+=6*h)for(int j=i;j<i+h;j++){
  Val a[6];
  for(int k=0;k<6;k++){
   __int128 x=0,y=0;
   for(int r=0;r<6;r++){Val w=v[j+h*r];x+=(__int128)w.x*B[k][r];y+=(__int128)w.y*B[k][r];}
   x/=240;y/=240;assert(x>=-2*S&&x<=2*S&&y>=-2*S&&y<=2*S);
   a[k]={(long)x,(long)y};
  }
  for(int k=0;k<6;k++)v[j+h*k]=a[k];
 }
}
struct Id{int i,sgn;};
int main(){
 auto ts=triples(20),bs=triples(3); int n=ts.size(),M=bs.size();
 vector<Shape> a;map<Triple,int> ids;
 for(auto t:ts){ids[t]=a.size();a.emplace_back(t);}
 printf("nodes %d blocks %d\n",n,M);fflush(stdout);
 vector<vector<Val>> vals(26,vector<Val>(n*(n+1)/2));
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<26;k++){
  Table t(k);
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++)vals[k][i*(i+1)/2+j]=t.eval(a[i],a[j]);
  printf("layer %d done\n",k);fflush(stdout);
 }
 // The sorted shapes stored above are canonical up to reflection.
 // Undo the conjugations separately at every interpolation node.
 vector<array<Id,L>> ix(M);
 for(int b=0;b<M;b++)for(int j=0;j<L;j++){
  Triple t=bs[b];int l=j;
  for(int& u:t){u=5*u+l%6;l/=6;}sort(t.begin(),t.end());
  auto v=rev(t,20);ix[b][j]={ids.at(min(t,v)),t<=v?1:-1};
 }
 long low=S;int bad=0,zeros=0;
 #pragma omp parallel for reduction(min:low) reduction(+:bad,zeros) schedule(dynamic)
 for(int u=0;u<M;u++)for(int w=0;w<=u;w++)for(int b=0;b<5;b++){
  vector<Val> v(N);
  for(int k=0;k<6;k++)for(int j=0;j<L;j++)for(int i=0;i<L;i++){
   auto p=ix[u][i],r=ix[w][j];int x=max(p.i,r.i),y=min(p.i,r.i);
   Val z=vals[5*b+k][x*(x+1)/2+y]; z.y*=p.sgn*r.sgn;v[k*L*L+j*L+i]=z;
  }
  // One direction must work on the entire box, including its faces.
  convert(v);
  long best=-10*S;int cnt=0;
  for(int dir=-6;dir<=6;dir++){
   long least=10*S;int nz=0;
   for(int j=0;j<N;j++){
    int t=j;Triple e=bs[u],f=bs[w];int interiors=0;
    for(auto p:{&e,&f})for(int& h:*p){int l=t%6;t/=6;h=h*5+l;interiors+=(l!=0&&l!=5);}
    if(5*b+t==25&&interiors==0){
     sort(e.begin(),e.end());sort(f.begin(),f.end());
     auto aa=min(e,rev(e,20)),bb=min(f,rev(f,20));
     if(min(aa,bb)==Triple{0,0,0}&&max(aa,bb)==Triple{0,10,20}){
      assert(abs(v[j].x)<=2&&abs(v[j].y)<=2);nz++;continue;
     }
    }
    long err=S/1000000+interiors*(S/2000)+(t!=0&&t!=5)*(7*S/100000);
    long margin=(4*v[j].x+dir*v[j].y)/(4+abs(dir))-err;
    least=min(least,margin);
   }
   if(least>best)best=least;
   cnt=nz;
   if(least>=S/1000)break;
  }
  if(best<=0){printf("bad %d %d %d %ld\n",u,w,b,best);bad++;}
  low=min(low,best);zeros+=cnt;
 }
 printf("low %ld bad %d zeros %d\n",low,bad,zeros);assert(low>=S/1000&&zeros==1&&bad==0);
}
