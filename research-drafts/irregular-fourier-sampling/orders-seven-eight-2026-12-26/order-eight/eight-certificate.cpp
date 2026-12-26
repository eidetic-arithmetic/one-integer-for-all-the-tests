// Fixed-line Bernstein check for the order-eight Fourier certificate.
#ifdef NDEBUG
#error This certificate requires assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using I=__int128;
using Labels=array<int,6>;

static_assert(sizeof(long)>=8);
constexpr int ScaleExponent=94;
constexpr I Scale=I(1)<<ScaleExponent;

struct C { I x,y; };
static_assert(sizeof(C)==32);

constexpr C conj(C z) {return {z.x,-z.y};}

Labels reflected(Labels t,int maximum) {
    reverse(t.begin(),t.end());
    for(int& v:t)
        v=maximum-v;
    return t;
}

struct Access { int id; bool conjugate; };

#include "eight_certificate.inc"

constexpr int ApertureMatrix[7][7] = {
    {727650,0,0,0,0,0,0},
    {-2352735,3686400,-882000,445500,-294000,245760,-121275},
    {3425884,-6488064,5785920,-3278880,2242240,-1900544,941094},
    {-2569413,5111808,-5668320,6979500,-5668320,5111808,-2569413},
    {941094,-1900544,2242240,-3278880,5785920,-6488064,3425884},
    {-121275,245760,-294000,445500,-882000,3686400,-2352735},
    {0,0,0,0,0,0,727650}
};
constexpr int ApertureDenominator = 727650;

C dot_aperture(int row,const C* values) {
    C z{};
    for(int j=0;j<7;++j) {
        z.x+=ApertureMatrix[row][j]*values[j].x;
        z.y+=ApertureMatrix[row][j]*values[j].y;
    }
    z.x/=ApertureDenominator;
    z.y/=ApertureDenominator;
    assert(-2*Scale<=z.x&&z.x<=2*Scale);
    assert(-2*Scale<=z.y&&z.y<=2*Scale);
    return z;
}
C dot_shape(int row,const C* values) {
    C result{};
    for(int j=0;j<6;++j) {
        result.x+=I(ShapeMatrix[row][j])*values[j].x;
        result.y+=I(ShapeMatrix[row][j])*values[j].y;
    }
    result.x/=ShapeDenominator;
    result.y/=ShapeDenominator;
    assert(-2*Scale<=result.x&&result.x<=2*Scale);
    assert(-2*Scale<=result.y&&result.y<=2*Scale);
    return result;
}
struct Step {
    int row;
    int indices[6];
};
// Fix one half interval and one conversion status in each symmetry class.
struct Plan {
    int cut;
    vector<Access> accesses;
    vector<Step> plan[6];
    vector<Labels> labels;
    Labels canonical(Labels t,int stage) const {
        for(int left=0;left<6;++left)
            for(int right=left+1;right<6;++right) {
                bool same_interval=(left<cut)==(right<cut);
                bool same_status=(left<stage)==(right<stage);
                if(same_interval&&same_status&&t[left]>t[right])
                    swap(t[left],t[right]);
            }
        return t;
    }
    Plan(int cut,const map<Labels,int>& known):cut(cut) {
        map<Labels,int> previous;
        for(int stage=0;stage<=6;++stage) {
            map<Labels,int> ids;
            for(int packed=0;packed<46656;++packed) {
                int n=packed;
                Labels t;
                for(int& v:t) {v=n%6;n/=6;}
                if(t!=canonical(t,stage))
                    continue;
                ids[t]=ids.size();
                if(stage==0) {
                    for(int i=cut;i<6;++i)
                        t[i]+=5;
                    Labels reflection=reflected(t,10);
                    accesses.push_back({known.at(min(t,reflection)),t>reflection});
                } else {
                    if(stage==6)
                        labels.push_back(t);
                    Step s;
                    s.row=t[stage-1];
                    for(int v=0;v<6;++v) {
                        t[stage-1]=v;
                        s.indices[v]=previous.at(canonical(t,stage-1));
                    }
                    plan[stage-1].push_back(s);
                }
            }
            previous.swap(ids);
        }
    }
    void apply(vector<C>& v,size_t cols) const {
        for(auto& steps:plan) {
            vector<C> next(steps.size()*cols);
            #pragma omp parallel for schedule(static)
            for(size_t row=0;row<steps.size();++row) {
                const auto& s=steps[row];
                if(s.row==0||s.row==5) {
                    copy(v.begin()+s.indices[s.row]*cols,v.begin()+(s.indices[s.row]+1)*cols,next.begin()+row*cols);
                    continue;
                }
                for(size_t col=0;col<cols;++col) {
                    C t[6];
                    for(int j=0;j<6;++j)
                        t[j]=v[s.indices[j]*cols+col];
                    next[row*cols+col]=dot_shape(s.row,t);
                }
            }
            v.swap(next);
        }
    }
};
int verify_intervals() {
    map<Labels,int> known;
    int shape_count=0;
    for(int a=0;a<=10;++a)
        for(int b=a;b<=10;++b)
            for(int c=b;c<=10;++c)
                for(int d=c;d<=10;++d)
                    for(int e=d;e<=10;++e)
                        for(int f=e;f<=10;++f) {
                            Labels t{a,b,c,d,e,f};
                            if(t<=reflected(t,10)) {
                                known[t]=shape_count++;
                            }
                        }
    assert(shape_count==4032);
    size_t m=shape_count;
    vector<vector<C>> layers(7);
    for(int k=0;k<=6;++k) {
        auto& values=layers[k];
        string file="eight-upper-"+to_string(k)+".bin";
        FILE* stored=fopen(file.c_str(),"rb");
        if(!stored) {
            fprintf(stderr,"missing required %s\n",file.c_str());
            return 1;
        }
        size_t count=m*(m+1)/2;
        values.resize(count);
        assert(fread(values.data(),sizeof(C),count,stored)==count);
        assert(fgetc(stored)==EOF);
        assert(fclose(stored)==0);
        printf("layer %d loaded\n",k);
    }
    {
        #pragma omp parallel for schedule(static)
        for(size_t l=0;l<layers[0].size();++l) {
            C prev[7];
            for(int j=0;j<7;++j)
                prev[j]=layers[j][l];
            for(int k=0;k<7;++k)
                layers[k][l]=dot_aperture(k,prev);
        }
    }
    size_t omissions=0;
    for(int z=0;z<10;++z) {
        int u=z,w=0;
        while(u>w) {u-=w+1;w++;}
        Plan p(6-u,known),r(6-w,known);
        size_t x=p.labels.size(),y=r.labels.size();
        const int64_t a=Normals[z][0],beta=Normals[z][1];
        int64_t lo=1,hi=1<<25;
        while(lo<hi) {
            int64_t mid=(lo+hi)/2;
            if(mid*mid>=a*a+beta*beta)
                hi=mid;
            else
                lo=mid+1;
        }
        const int64_t length=lo;
        I margin=Scale;
        for(int k=0;k<=6;++k) {
            vector<C> v(x*y),b(x*y);
            const auto& values=layers[k];
            #pragma omp parallel for schedule(static)
            for(size_t i=0;i<x;++i)
                for(size_t j=0;j<y;++j) {
                    auto ai=p.accesses[i],bj=r.accesses[j];
                    int hi=max(ai.id,bj.id),lo=min(ai.id,bj.id);
                    C t=values[hi*(hi+1)/2+lo];
                    v[i*y+j]=ai.conjugate!=bj.conjugate?conj(t):t;
                }
            p.apply(v,y);
            #pragma omp parallel for schedule(static)
            for(size_t j=0;j<y;++j)
                for(size_t i=0;i<x;++i)
                    b[j*x+i]=v[i*y+j];
            vector<C>().swap(v);
            r.apply(b,x);
            I least=I(1)<<126;
            int skipped=0;
            #pragma omp parallel for reduction(min:least) reduction(+:skipped) schedule(static)
            for(size_t j=0;j<y;++j)
                for(size_t i=0;i<x;++i) {
                    const auto& s=p.labels[i];
                    const auto& t=r.labels[j];
                    if(k==6&&u==0&&w==3&&s==Labels{0,0,0,0,0,0}&&t==Labels{0,0,0,5,5,5}) {
                        ++skipped;
                        continue;
                    }
                    int sx=0,sy=0;
                    for(int label:s) sx+=0<label&&label<5;
                    for(int label:t) sy+=0<label&&label<5;
                    // Allow 10^-8 for the complex error in the coefficients.
                    constexpr int64_t conversion_error=11259000;
                    const int64_t charge=LabelCharge[sx][sy]+conversion_error
                                        +(k>0&&k<6)*ApertureCharge;
                    const I radius=I(charge)<<(ScaleExponent-50);
                    const C raw=b[j*x+i];
                    const I gap=I(a)*raw.x+I(beta)*raw.y-I(length)*radius;
                    least=min(least,gap);
                }
            assert(least>0);
            omissions+=skipped;
            margin=min(margin,least/length);
        }
        printf("box %d %d certified with margin %ld/2^50\n",u,w,
               long(margin>>(ScaleExponent-50)));
        fflush(stdout);
    }
    assert(omissions==1);
    puts("All ten order-eight shape boxes certified. One equality coefficient.");
    return 0;
}


int main() {
    return verify_intervals();
}
