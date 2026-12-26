// Integer subdivision proof for the odd one-outlier problem, 9 <= n <= 17.
// Floating point only suggests the projection, subdivision and square root.
// All acceptance decisions are checked with integers.
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
using namespace std;
using I=__int128;
using L=int64_t;
constexpr L U=L(1)<<30, S=L(1)<<40, P=L(1)<<20;
constexpr I H=I(1)<<68;
constexpr int K=6, D=96;
constexpr L ceilings[]={551910,625509,699198,772683,845872};
constexpr L local[]={250,195,136,95,66};
struct C { I x=0,y=0; };
struct Series {
    I h[D+1];
    void include(L t,int n) {
        for(int d=1;d<=D;++d)
            h[d]+=h[d-1]*t/(I(U)*(n+d-1));
    }
    void extra(const Series& f,L t,int n) {
        h[0]=H;
        for(int d=1;d<=D;++d)
            h[d]=(f.h[d]*n*U+h[d-1]*t)/(I(U)*(n+d));
    }
    C value() const {
        C z{h[0],0};
        for(int d=1;d<=D;d+=4){
            z.x+=h[d+3]-h[d+1];
            z.y+=h[d]-h[d+2];
        }
        return z;
    }
};
struct Project {
    L a,b;
    Project(C z) {
        const double h=hypot(double(z.x),double(z.y));
        a=h?lround(P*double(z.x)/h):P;
        b=h?lround(P*double(z.y)/h):0;
        assert(-P<=a&&a<=P&&-P<=b&&b<=P);
        assert(a*a+b*b<=(P+1)*(P+1));
    }
    L value(C z) const {
        return (a*z.x+b*z.y)/(H*P/S);
    }
    L rotated(C z) const {
        return value({-z.y,z.x});
    }
};
struct Bin {
    L lo,hi;
    int count;
    L radius() const {return (hi-lo)/2;}
    L center() const {return (lo+hi)/2;}
};
using Box=array<Bin,K+1>;
L root_up(I x) {
    L k=L(sqrt(double(x)))+1;
    assert(0<=k&&k<(L(1)<<48)&&I(k)*k>=x);
    return k;
}
I up(I a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
struct Test {
    int m,n,limit;
    L B;
    size_t nodes=0,skipped=0,nearby=0,first=0,second=0,failed=0;
    int deepest=0;
    explicit Test(int m):m(m),n(2*m+1),limit(m<=6?5:6),B(ceilings[m-4]*(U>>16)){}
    bool local_box(const Box& box,int k) {
        int index=0;
        for(int j=0;j<k;++j) {
            Bin t=box[j];
            for(int i=0;i<t.count;++i) {
                L base=index<m?-B:index==m?0:B;
                if(1000*max(base-t.lo,t.hi-base)>local[m-4]*U)
                    return false;
                ++index;
            }
        }
        assert(index==n);
        return true;
    }
    void run(const Box& box,int k,int depth) {
        ++nodes;
        deepest=max(depth,deepest);
        assert(k<=limit);
        if(box[0].lo>U-B||box[k-1].hi<B-U||
           box[0].lo+box[k-1].lo>0||box[0].hi+box[k-1].hi<0) {
            ++skipped;
            return;
        }
        if(local_box(box,k)){
            ++nearby;
            return;
        }
        L rmax=0;
        I square=0;
        Series zero{};
        zero.h[0]=H;
        for(int j=0;j<k;++j) {
            Bin t=box[j];
            rmax=max(rmax,t.radius());
            square+=I(t.radius())*t.radius()*t.count;
            for(int i=0;i<t.count;++i)
                zero.include(t.center(),n);
        }
        C f=zero.value();
        Project proj(f);
        L N=n*n*(n+1);
        I gap=(proj.value(f)-8)*N;
        Series extra[K];
        L values[K];
        double merit[K];
        for(int j=0;j<k;++j){
            Bin t=box[j];
            extra[j].extra(zero,t.center(),n);
            C v=extra[j].value();
            values[j]=proj.value(v);
            L grad=(abs(proj.rotated(v)-proj.rotated(f))+16)*n*(n+1);
            gap-=up(I(grad)*t.count*t.radius(),U);
            merit[j]=double(t.radius())*t.radius()*t.count;
        }
        I scale=up(square*n*(P+1),I(U)*U);
        if(gap>up(scale*(S/P),2)){
            ++first;
            return;
        }
        if(gap>0) {
            L radical=root_up(up(3*square+24*I(rmax)*rmax,(n+2)*(n+3)));
            gap-=up(scale*radical*(S/P),I(6)*U);
        }
        for(int j=0;j<k&&gap>0;++j) {
            Bin t=box[j];
            for(int l=0;l<=j&&gap>0;++l) {
                Bin b=box[l];
                Series second_extra;
                second_extra.extra(extra[j],b.center(),n+1);
                L v=proj.value(second_extra.value());
                L u=(n+1)*(values[j]+values[l]-proj.value(f));
                L h=abs(u-n*v)+8*(5*n+3);
                I charge=I(h)*t.count*(l==j?b.count-1:2*b.count);
                if(l==j) charge+=I(abs(u-2*n*v)+8*(5*n+3))*t.count;
                gap-=up(charge*t.radius()*b.radius(),I(2)*U*U);
            }
        }
        if(gap>0){
            ++second;
            return;
        }
        int split=max_element(merit,merit+k)-merit;
        Bin t=box[split];
        if(t.radius()<=1||depth>=80) {
            if(++failed<4){
                printf("Failed m=%d\n",m);
                for(int i=0;i<k;++i)
                    printf(" %.9f %.9f x%d\n",double(box[i].lo)/U,double(box[i].hi)/U,box[i].count);
                fflush(stdout);
            }
            return;
        }
        assert((t.hi-t.lo)%4==0);
        for(int i=0;i<=t.count;++i) {
            bool both=i>0&&i<t.count;
            if(both&&k==limit)
                continue;
            Box next=box;
            for(int a=k-1;a>split;--a)
                next[a+both]=box[a];
            if(i>0)
                next[split]={t.lo,t.center(),i};
            if(i<t.count)
                next[split+both]={t.center(),t.hi,t.count-i};
            run(next,k+both,depth+1);
        }
    }
    void prove(){
        for(int left=1;left<=m;++left) {
            Box box{};
            box[0]={-B,0,left};box[1]={0,B,n-left};
            run(box,2,0);
            printf("m=%d left=%d nodes=%zu skip=%zu local=%zu linear=%zu quadratic=%zu failed=%zu depth=%d\n",
                   m,left,nodes,skipped,nearby,first,second,failed,deepest);
            fflush(stdout);
        }
        assert(!failed);
    }
};
int main(int argc,char**argv){
    for(int m=4;m<=8;++m)
        if(argc==1||atoi(argv[1])==m)
            Test(m).prove();
}
