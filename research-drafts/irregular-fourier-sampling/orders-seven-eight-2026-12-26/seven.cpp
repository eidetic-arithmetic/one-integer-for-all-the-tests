// Exact finite certificate for the first normalized Fourier zero in order seven.
// See the order-seven manuscript for the interpolation and arithmetic error estimates.
#ifdef NDEBUG
#error This certificate requires assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <gmpxx.h>
#include <string>
#include <utility>
#include <vector>

using namespace std;
static_assert(sizeof(unsigned long)>=8);
static_assert(GMP_NUMB_BITS==64);
using I = __int128;
constexpr int ScaleExponent=94;
constexpr I Scale=I(1)<<ScaleExponent;
constexpr int Precision=320;
constexpr int PhaseExponent=512;
using Z=mpz_class;
const Z fixed_scale=Z(1)<<Precision;
const Z phase_scale=Z(1)<<PhaseExponent;
struct C {
    I x=0,y=0;
};
struct G {
    Z x=0,y=0;
};
C conj(C z) {return {z.x,-z.y};}
Z power(const Z& x,int degree) {
    Z result;
    mpz_pow_ui(result.get_mpz_t(),x.get_mpz_t(),degree);
    return result;
}
G rotate(G z,int by) {
    switch(by%4) {
        case 1:return {-z.y,z.x};
        case 2:return {-z.x,-z.y};
        case 3:return {z.y,-z.x};
        default:return z;
    }
}
G exponential(const Z& argument) {
    G result{phase_scale,0};
    Z term=phase_scale;
    for(int k=1;k<=200;++k) {
        term *= argument;
        mpz_tdiv_q_2exp(term.get_mpz_t(),term.get_mpz_t(),PhaseExponent);
        mpz_tdiv_q_ui(term.get_mpz_t(),term.get_mpz_t(),k);
        switch(k%4) {
            case 0: result.x+=term; break;
            case 1: result.y+=term; break;
            case 2: result.x-=term; break;
            case 3: result.y-=term; break;
        }
    }
    return result;
}
// Every complex entry and every real normalization factor is truncated to
// units 2^-Precision. Pivot products and the final scaling are exact integers.
I to_integer(const Z& v) {
    Z t;
    mpz_abs(t.get_mpz_t(),v.get_mpz_t());
    mpz_tdiv_q_2exp(t.get_mpz_t(),t.get_mpz_t(),11*Precision-ScaleExponent);
    Z h=t>>64;
    assert(h.fits_ulong_p()&&h.get_ui()<=(1UL<<(ScaleExponent-64)));
    I out=(I(h.get_ui())<<64)+t.get_ui();
    assert(out<=Scale+1);
    return v<0?-out:out;
}
G phase_integer(G v) {
    mpz_tdiv_q_2exp(v.x.get_mpz_t(),v.x.get_mpz_t(),PhaseExponent-Precision);
    mpz_tdiv_q_2exp(v.y.get_mpz_t(),v.y.get_mpz_t(),PhaseExponent-Precision);
    return v;
}

struct ScalarWork {
    Z a,b,den;
    // Full integer product. The inputs may alias the output.
    void mul(G& dst,const G& x,const G& y) {
        mpz_mul(a.get_mpz_t(),x.x.get_mpz_t(),y.x.get_mpz_t());
        mpz_submul(a.get_mpz_t(),x.y.get_mpz_t(),y.y.get_mpz_t());
        mpz_mul(b.get_mpz_t(),x.x.get_mpz_t(),y.y.get_mpz_t());
        mpz_addmul(b.get_mpz_t(),x.y.get_mpz_t(),y.x.get_mpz_t());
        swap(dst.x,a);
        swap(dst.y,b);
    }
    void set_denominator(const G& y) {
        mpz_mul(den.get_mpz_t(),y.x.get_mpz_t(),y.x.get_mpz_t());
        mpz_addmul(den.get_mpz_t(),y.y.get_mpz_t(),y.y.get_mpz_t());
        assert(den>0);
    }
    void div(G& dst,const G& x,const G& y) {
        mpz_mul(a.get_mpz_t(),x.x.get_mpz_t(),y.x.get_mpz_t());
        mpz_addmul(a.get_mpz_t(),x.y.get_mpz_t(),y.y.get_mpz_t());
        mpz_mul(b.get_mpz_t(),x.y.get_mpz_t(),y.x.get_mpz_t());
        mpz_submul(b.get_mpz_t(),x.x.get_mpz_t(),y.y.get_mpz_t());
        mpz_mul_2exp(a.get_mpz_t(),a.get_mpz_t(),Precision);
        mpz_mul_2exp(b.get_mpz_t(),b.get_mpz_t(),Precision);
        mpz_tdiv_q(dst.x.get_mpz_t(),a.get_mpz_t(),den.get_mpz_t());
        mpz_tdiv_q(dst.y.get_mpz_t(),b.get_mpz_t(),den.get_mpz_t());
    }
    void eliminate(G& dst,const G& x,const G& y) {
        mpz_mul(a.get_mpz_t(),x.x.get_mpz_t(),y.x.get_mpz_t());
        mpz_submul(a.get_mpz_t(),x.y.get_mpz_t(),y.y.get_mpz_t());
        mpz_mul(b.get_mpz_t(),x.x.get_mpz_t(),y.y.get_mpz_t());
        mpz_addmul(b.get_mpz_t(),x.y.get_mpz_t(),y.x.get_mpz_t());
        mpz_tdiv_q_2exp(a.get_mpz_t(),a.get_mpz_t(),Precision);
        mpz_tdiv_q_2exp(b.get_mpz_t(),b.get_mpz_t(),Precision);
        mpz_sub(dst.x.get_mpz_t(),dst.x.get_mpz_t(),a.get_mpz_t());
        mpz_sub(dst.y.get_mpz_t(),dst.y.get_mpz_t(),b.get_mpz_t());
    }
};
using Labels = array<int,5>;
constexpr int sides = 7;
constexpr int Mesh[] = {0,1,4,8,12,15,16,17,20,24,28,31,32};
constexpr int M = 32;
constexpr int Fact[] = {1,1,2,6,24,120,720};
constexpr int B[sides][sides] = {
    {727650,0,0,0,0,0,0},
    {-2352735,3686400,-882000,445500,-294000,245760,-121275},
    {3425884,-6488064,5785920,-3278880,2242240,-1900544,941094},
    {-2569413,5111808,-5668320,6979500,-5668320,5111808,-2569413},
    {941094,-1900544,2242240,-3278880,5785920,-6488064,3425884},
    {-121275,245760,-294000,445500,-882000,3686400,-2352735},
    {0,0,0,0,0,0,727650}
};
constexpr int Bden = 727650;
struct Location {
    int at, prior;
};
struct Shape {
    Labels labels;
    array<Location,7> nodes;
    Z factor;
    int sum=0;
    Shape(Labels labels):labels(labels) {
        nodes[0]={0,0}; nodes[6]={M,0};
        for(int j=1;j<6;++j)
            nodes[j]={Mesh[labels[j-1]],0};
        Z denominator=1;
        int repetitions=0;
        for(int j=0;j<7;++j) {
            sum+=nodes[j].at-M/2;
            if(j&&nodes[j].at==nodes[j-1].at)
                nodes[j].prior=1+nodes[j-1].prior;
            repetitions+=nodes[j].prior;
            for(int k=0;k<j;++k)
                if(nodes[j].at!=nodes[k].at)
                    denominator*=nodes[j].at-nodes[k].at;
        }
        Z volume=power(M,21-repetitions)*power(15,repetitions);
        factor=(volume*fixed_scale)/denominator;
    }
};
// Each entry is a confluent derivative with the factors 15^p and 15^r removed.
struct Table {
    vector<G> values;
    vector<G> phase;
    Z normalization;
    static int index(Location a,Location b) {
        return ((a.at*(M+1)+b.at)*6+a.prior)*6+b.prior;
    }
    explicit Table(const Z& q): values((M+1)*(M+1)*36),phase(25*M*M/4+1) {
        normalization=(24883200*fixed_scale*power(phase_scale,21))/power(q,21);
        for(int a:Mesh)
            for(int b:Mesh) {
                G e=exponential(q*(2*a-M)*(2*b-M)/(4*M*M));
                for(int p=0;p<6;++p)
                    for(int r=0;r<6;++r) {
                        G z;
                        for(int j=0;j<=min(p,r);++j) {
                            int m=p+r-j;
                            Z num=power(q,m)*power(2*a-M,r-j)*power(2*b-M,p-j);
                            Z den=power(phase_scale,m)*power(2*M,p+r-2*j)
                                *Fact[j]*Fact[p-j]*Fact[r-j]*power(15,p+r);
                            G w=rotate(e,m);
                            z.x+=w.x*num/den;
                            z.y+=w.y*num/den;
                        }
                        values[index({a,p},{b,r})]=phase_integer(z);
                    }
            }
        for(size_t i=0;i<phase.size();++i)
            phase[i]=phase_integer(exponential(-q*i/(7*M*M)));
    }
    struct Work {
        ScalarWork math;
        G matrix[7][7];
        G product,pivot_multiplier;
        Z weight;
        C eval(const Table& table,const Shape& x,const Shape& y) {
            for(int j=0;j<7;++j)
                for(int k=0;k<7;++k)
                    matrix[j][k]=table.values[index(x.nodes[j],y.nodes[k])];
            product=table.phase[abs(x.sum*y.sum)];
            if(x.sum*y.sum<0)
                product.y=-product.y;
            array<int,7> row_ids{0,1,2,3,4,5,6};
            for(int j=0;j<7;++j) {
                int k=j;
                mpz_srcptr best=matrix[row_ids[j]][j].x.get_mpz_t();
                for(int row=j;row<7;++row) {
                    const G& entry=matrix[row_ids[row]][j];
                    if(mpz_cmpabs(entry.x.get_mpz_t(),best)>0) {
                        k=row;
                        best=entry.x.get_mpz_t();
                    }
                    if(mpz_cmpabs(entry.y.get_mpz_t(),best)>0) {
                        k=row;
                        best=entry.y.get_mpz_t();
                    }
                }
                if(mpz_sgn(best)==0)
                    return {};
                if(k!=j) {
                    swap(row_ids[k],row_ids[j]);
                    product.x=-product.x;
                    product.y=-product.y;
                }
                int pivot_row=row_ids[j];
                const G& pivot=matrix[pivot_row][j];
                math.mul(product,product,pivot);
                if(j<6) math.set_denominator(pivot);
                for(int row=j+1;row<7;++row) {
                    int row_id=row_ids[row];
                    math.div(pivot_multiplier,matrix[row_id][j],pivot);
                    for(int col=j+1;col<7;++col)
                        math.eliminate(matrix[row_id][col],pivot_multiplier,
                                       matrix[pivot_row][col]);
                }
            }
            weight=x.factor*y.factor*table.normalization;
            product.x*=weight;
            product.y*=weight;
            return {to_integer(product.y),-to_integer(product.x)};
        }
    };
};
Labels reflected(Labels t,int max_index) {
    reverse(t.begin(),t.end());
    for(int& k:t)
        k=max_index-k;
    return t;
}
struct Access {
    int id;
    bool conjugate;
};
C dot(int row,const C* values) {
    C z{};
    for(int j=0;j<7;++j) {
        z.x+=B[row][j]*values[j].x;
        z.y+=B[row][j]*values[j].y;
    }
    z.x/=Bden;
    z.y/=Bden;
    assert(-2*Scale<=z.x&&z.x<=2*Scale);
    assert(-2*Scale<=z.y&&z.y<=2*Scale);
    return z;
}
struct Step {
    int row;
    int indices[sides];
};
// Fix one half interval and one conversion status in each symmetry class.
struct Plan {
    int cut;
    vector<Access> accesses;
    vector<Step> plan[5];
    vector<Labels> labels;
    Labels canonical(Labels t,int stage) const {
        for(int left=0;left<5;++left)
            for(int right=left+1;right<5;++right) {
                bool same_interval=(left<cut)==(right<cut);
                bool same_status=(left<stage)==(right<stage);
                if(same_interval&&same_status&&t[left]>t[right])
                    swap(t[left],t[right]);
            }
        return t;
    }
    Plan(int cut,const map<Labels,int>& known):cut(cut) {
        map<Labels,int> previous;
        for(int stage=0;stage<=5;++stage) {
            map<Labels,int> ids;
            for(int packed=0;packed<16807;++packed) {
                int n=packed;
                Labels t;
                for(int& v:t) {v=n%7;n/=7;}
                if(t!=canonical(t,stage))
                    continue;
                ids[t]=ids.size();
                if(stage==0) {
                    for(int i=cut;i<5;++i)
                        t[i]+=6;
                    Labels reflection=reflected(t,12);
                    accesses.push_back({known.at(min(t,reflection)),t>reflection});
                } else {
                    if(stage==5)
                        labels.push_back(t);
                    Step s;
                    s.row=t[stage-1];
                    for(int v=0;v<7;++v) {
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
                if(s.row==0||s.row==6) {
                    copy(v.begin()+s.indices[s.row]*cols,v.begin()+(s.indices[s.row]+1)*cols,next.begin()+row*cols);
                    continue;
                }
                for(size_t col=0;col<cols;++col) {
                    C t[7];
                    for(int j=0;j<7;++j)
                        t[j]=v[s.indices[j]*cols+col];
                    next[row*cols+col]=dot(s.row,t);
                }
            }
            v.swap(next);
        }
    }
};
#include "seven_adaptive.hpp"
int verify_interval(int left) {
    bool upper=left==12;
    const Z Pdec("14628840391932841424147874414790867682303891478031249938152250607018666439303648043956");
    const Z Pscale=power(10,84);
    const Z right=upper?Pdec:12*Pscale;
    vector<Shape> shapes;
    map<Labels,int> known;
    for(int a=0;a<=12;++a)
        for(int b=a;b<=12;++b)
            for(int c=b;c<=12;++c)
                for(int d=c;d<=12;++d)
                    for(int e=d;e<=12;++e) {
                        Labels t{a,b,c,d,e};
                        if(t<=reflected(t,12)) {
                            known[t]=shapes.size();
                            shapes.emplace_back(t);
                        }
                    }
    size_t m=shapes.size();
    vector<vector<C>> layers(7);
    for(int k=0;k<=6;++k) {
        Z q=phase_scale*((16-Mesh[k])*left*Pscale+Mesh[k]*right)/(16*Pscale);
        auto& values=layers[k];
        int key = !upper&&k==6 ? 12 : left;
        int slot = !upper&&k==6 ? 0 : k;
        string filename="node-"+to_string(key)+"-"+to_string(slot)+".bin";
        const size_t count=m*(m+1)/2;
        if(FILE* stored=fopen(filename.c_str(),"rb")) {
            values.resize(count);
            assert(fread(values.data(),sizeof(C),count,stored)==count);
            assert(fgetc(stored)==EOF);
            fclose(stored);
            printf("layer %d cached\n",k);fflush(stdout);
            continue;
        }
        Table table(q);
        values.resize(count);
        #pragma omp parallel
        {
            Table::Work work;
            #pragma omp for schedule(dynamic,8)
            for(size_t i=0;i<m;++i)
                for(size_t j=0;j<=i;++j)
                    values[i*(i+1)/2+j]=work.eval(table,shapes[i],shapes[j]);
        }
        string temp=filename+".tmp";
        FILE* stored=fopen(temp.c_str(),"wb");
        assert(stored);
        assert(fwrite(values.data(),sizeof(C),count,stored)==count);
        assert(fclose(stored)==0);
        assert(rename(temp.c_str(),filename.c_str())==0);
        printf("layer %d done\n",k);fflush(stdout);
    }
    {
        #pragma omp parallel for schedule(static)
        for(size_t l=0;l<layers[0].size();++l) {
            C prev[7];
            for(int j=0;j<7;++j)
                prev[j]=layers[j][l];
            for(int k=0;k<7;++k)
                layers[k][l]=dot(k,prev);
        }
    }
    size_t omissions=0;
    for(int z=0;z<=5;++z) {
        int u=z,w=0;
        while(u>w) {u-=w+1;w++;}
        Plan p(5-u,known),r(5-w,known);
        size_t x=p.labels.size(),y=r.labels.size();
        auto box=adaptive::base_box(upper,u,w);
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
            #pragma omp parallel for schedule(static)
            for(size_t j=0;j<y;++j)
                for(size_t i=0;i<x;++i) {
                    const C raw=b[j*x+i];
                    auto box_x=box.x.find(p.labels[i]);
                    auto box_y=box.y.find(r.labels[j]);
                    size_t offset=box.index(k,box_x,box_y);
                    box.data[offset]={adaptive::convert(raw.x),adaptive::convert(raw.y)};
                }
            printf("box %d %d aperture %d prepared\n",u,w,k);fflush(stdout);
        }
        adaptive::Stats stats;
        adaptive::validate(box,stats);
        printf("box %d %d certified %zu failed %zu depth %d controls %zu omitted %zu margin %ld/2^50\n",
               u,w,stats.certified,stats.failed,stats.depth,stats.total,stats.omitted,long(stats.minimum));
        fflush(stdout);
        if(stats.failed)
            return 2;
        omissions+=stats.omitted;
    }
    assert((omissions>0)==upper);
    return 0;
}

int main(int argc,char** argv) {
    if(argc==1) {
        if(int failure=verify_interval(9))
            return failure;
        return verify_interval(12);
    }
    if(argc==2&&string(argv[1])=="lower")
        return verify_interval(9);
    if(argc==2&&string(argv[1])=="upper")
        return verify_interval(12);
    fprintf(stderr,"usage: seven [lower|upper]\n");
    return 1;
}
