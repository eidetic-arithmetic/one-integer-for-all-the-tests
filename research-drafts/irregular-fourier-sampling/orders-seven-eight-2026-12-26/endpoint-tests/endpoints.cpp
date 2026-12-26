// Two-endpoint lists against arbitrary Fourier spectra in orders nine and ten.
#ifdef NDEBUG
#error This certificate requires assertions.
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <gmpxx.h>
#include <utility>
#include <vector>
#include <cmath>
#include <cstdint>
#include <unordered_map>

using namespace std;
using I=__int128;
using Z=mpz_class;

static_assert(sizeof(long) >= 8 && GMP_NUMB_BITS == 64);

constexpr int Precision=512;
constexpr int Phase=640;
constexpr int Mesh=128;
constexpr int MaximumOrder=10;
constexpr int Exponents=9;
constexpr int Nodes[]={0,1,4,8,12,15,16};

const Z Multiplier=Z(1)<<Phase;

const int Matrix[7][7]={
    {727650,0,0,0,0,0,0},
    {-2352735,3686400,-882000,445500,-294000,245760,-121275},
    {3425884,-6488064,5785920,-3278880,2242240,-1900544,941094},
    {-2569413,5111808,-5668320,6979500,-5668320,5111808,-2569413},
    {941094,-1900544,2242240,-3278880,5785920,-6488064,3425884},
    {-121275,245760,-294000,445500,-882000,3686400,-2352735},
    {0,0,0,0,0,0,727650}
};

const Z End9("168429541069545762406650737665286865161813749230031312915537262376294050582561378077");
const Z End10("163651229051424854034267383716344303533034439047386607282332943390320285317954548112");

Z power(const Z& value,unsigned exponent) {
    Z answer;
    mpz_pow_ui(answer.get_mpz_t(),value.get_mpz_t(),exponent);
    return answer;
}

int factorial(int n) {
    int out=1;
    for(int i=2;i<=n;++i)
        out*=i;
    return out;
}

int choose(int n,int k) {
    return factorial(n)/factorial(k)/factorial(n-k);
}

Z product_factorials(int n) {
    Z out=1;
    for(int j=1;j<n;++j)
        out*=factorial(j);
    return out;
}

struct Complex { Z x,y; };

Complex rotate(Complex z,int k) {
    switch(k%4) {
        case 1:return {-z.y,z.x};
        case 2:return {-z.x,-z.y};
        case 3:return {z.y,-z.x};
        default:return z;
    }
}

Complex exponent(const Z& arg) {
    Complex value{Multiplier,0};
    Z w=Multiplier;
    for(int k=1;k<=250;++k) {
        w*=arg;
        mpz_tdiv_q_2exp(w.get_mpz_t(),w.get_mpz_t(),Phase);
        mpz_tdiv_q_ui(w.get_mpz_t(),w.get_mpz_t(),k);
        switch(k%4) {
            case 0:value.x+=w;break;
            case 1:value.y+=w;break;
            case 2:value.x-=w;break;
            default:value.y-=w;
        }
    }
    return value;
}

int grid(int x) {
    return 16*(x/6)+Nodes[x%6];
}

using Knots=array<int,MaximumOrder>;

struct Aperture {
    int n;
    vector<Complex> derivatives;

    static int index(int arg,int power,int jet) {
        return ((arg+Mesh/2)*Exponents+power)*MaximumOrder+jet;
    }

    Aperture(int order,const Z& q):n(order),derivatives((Mesh+1)*Exponents*MaximumOrder) {
        for(int u=-Mesh/2;u<=Mesh/2;++u) {
            Complex phase=exponent(q*u/Mesh);
            for(int s=0;s<=2*(n/2)-2;++s)
                for(int r=0;r<n;++r) {
                    Complex value{};
                    for(int j=0;j<=min(s,r);++j) {
                        Z num=choose(s,j)*power(q,r-j)*power(u,s-j);
                        Z den=power(Multiplier,r-j)*power(Mesh,s-j)*factorial(r-j);
                        den<<=Phase-Precision;
                        Complex w=rotate(phase,r-j);
                        value.x+=w.x*num/den;
                        value.y+=w.y*num/den;
                    }
                    derivatives[index(u,s,r)]=value;
                }
        }
    }
};


using Label=uint32_t;
using Values=array<I,2>;
constexpr int EndpointStore=88;
constexpr I EndpointUnit=I(1)<<EndpointStore;
constexpr int LowCharge[2][6]={{0,7,10,10,9,0},{0,5,7,8,7,7}};
constexpr int HighCharge[2][6]={{0,134,102,76,62,0},{0,65,57,46,38,35}};
constexpr int TimeCharge[2][6]={{0,1,2,5,7,0},{0,1,2,4,7,8}};
constexpr I Million=(EndpointUnit+999999)/1000000;
constexpr I Rounding=(EndpointUnit+999999999)/1000000000;

Complex multiply(const Complex& a,const Complex& b) {
    return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};
}

void divide_exact(Complex& value,const Complex& divisor) {
    Z denominator=divisor.x*divisor.x+divisor.y*divisor.y;
    assert(denominator>0);
    Complex numerator=multiply(value,{divisor.x,-divisor.y});
    assert(mpz_divisible_p(numerator.x.get_mpz_t(),denominator.get_mpz_t()));
    assert(mpz_divisible_p(numerator.y.get_mpz_t(),denominator.get_mpz_t()));
    mpz_divexact(value.x.get_mpz_t(),numerator.x.get_mpz_t(),denominator.get_mpz_t());
    mpz_divexact(value.y.get_mpz_t(),numerator.y.get_mpz_t(),denominator.get_mpz_t());
}

Complex gaussian_determinant(int rank,Complex matrix[5][5]) {
    Complex previous{1,0};
    int sign=1;
    for(int p=0;p<rank-1;++p) {
        int pivot=p;
        while(pivot<rank&&matrix[pivot][p].x==0&&matrix[pivot][p].y==0)
            ++pivot;
        if(pivot==rank)
            return {};
        if(pivot!=p) {
            sign=-sign;
            for(int j=p;j<rank;++j)
                swap(matrix[p][j],matrix[pivot][j]);
        }
        for(int i=p+1;i<rank;++i)
            for(int j=p+1;j<rank;++j) {
                Complex upper=multiply(matrix[p][p],matrix[i][j]);
                Complex lower=multiply(matrix[i][p],matrix[p][j]);
                Complex& next=matrix[i][j];
                next={upper.x-lower.x,upper.y-lower.y};
                divide_exact(next,previous);
            }
        previous=matrix[p][p];
    }
    auto out=matrix[rank-1][rank-1];
    return sign==1?out:Complex{-out.x,-out.y};
}

I to_store(const Z& value) {
    Z magnitude=abs(value),top=magnitude>>64;
    assert(top.fits_ulong_p() && top.get_ui()<=(1UL<<(EndpointStore-64)));
    I converted=(I(top.get_ui())<<64)+magnitude.get_ui();
    assert(converted<=EndpointUnit+1);
    return value<0?-converted:converted;
}

struct EndpointLayer {
    Aperture data;
    vector<array<Complex,6>> centers;
    Z numerator[6],denominator[6];

    EndpointLayer(int n,const Z& q):data(n,q),centers(n*Mesh/4+1) {
        for(int sum=-n*Mesh/2;sum<=n*Mesh/2;sum+=4) {
            auto& correction=centers[(sum+n*Mesh/2)/4];
            correction[1]=exponent(-q*sum/(n*Mesh));
            for(int k=2;k<=n/2;++k) {
                auto t=multiply(correction[k-1],correction[1]);
                correction[k]={t.x/Multiplier,t.y/Multiplier};
            }
        }
        for(int k=1;k<=n/2;++k) {
            int d=k*(n-k);
            numerator[k]=product_factorials(n);
            numerator[k]<<=Phase*d-Precision*k+EndpointStore;
            if((k*(k-1)/2)%2)
                numerator[k]=-numerator[k];
            denominator[k]=power(q,d)*product_factorials(k)*product_factorials(n-k)*Multiplier;
        }
    }

    struct Work {
        Complex table[MaximumOrder];
        Complex moments[Exponents];
        Complex matrix[5][5];

        array<Values,6> eval(const EndpointLayer& a,const Knots& u) {
            int n=a.data.n;
            int sum=0;
            for(int i=0;i<n;++i)
                sum+=u[i];
            assert(sum%4==0);
            const auto& correction=a.centers[(sum+n*Mesh/2)/4];
            for(int s=0;s<=2*(n/2)-2;++s) {
                for(int i=0;i<n;++i)
                    table[i]=a.data.derivatives[Aperture::index(u[i],s,0)];
                for(int order=1;order<n;++order)
                    for(int i=0;i<n-order;++i) {
                        auto& out=table[i];
                        if(u[i]==u[i+order]) {
                            out=a.data.derivatives[Aperture::index(u[i],s,order)];
                        } else {
                            int diff=u[i+order]-u[i];
                            assert(diff>0);
                            mpz_sub(out.x.get_mpz_t(),table[i+1].x.get_mpz_t(),out.x.get_mpz_t());
                            mpz_sub(out.y.get_mpz_t(),table[i+1].y.get_mpz_t(),out.y.get_mpz_t());
                            mpz_mul_2exp(out.x.get_mpz_t(),out.x.get_mpz_t(),7);
                            mpz_mul_2exp(out.y.get_mpz_t(),out.y.get_mpz_t(),7);
                            mpz_tdiv_q_ui(out.x.get_mpz_t(),out.x.get_mpz_t(),diff);
                            mpz_tdiv_q_ui(out.y.get_mpz_t(),out.y.get_mpz_t(),diff);
                        }
                    }
                moments[s]=rotate(table[0],(1-n+s+4*MaximumOrder)%4);
            }
            array<Values,6> out{};
            for(int k=1;k<=n/2;++k) {
                for(int i=0;i<k;++i)
                    for(int j=0;j<k;++j)
                        matrix[i][j]=moments[i+j];
                Complex raw=multiply(gaussian_determinant(k,matrix),correction[k]);
                out[k]={to_store(raw.x*a.numerator[k]/a.denominator[k]),
                        to_store(raw.y*a.numerator[k]/a.denominator[k])};
            }
            return out;
        }
    };
};

int digit(Label packed,int index) {
    return (packed>>(4*index))&15;
}
Label set_digit(Label packed,int index,int value) {
    return (packed&~(Label(15)<<(4*index)))|(Label(value)<<(4*index));
}

template<class Callback>
void combinations(Label packed,int place,int dims,int maximum,int floor,const Callback& use) {
    if(place==dims) {
        use(packed);
        return;
    }
    for(int j=floor;j<=maximum;++j)
        combinations(set_digit(packed,place,j),place+1,dims,maximum,j,use);
}

Label reflected(Label packed,int dims) {
    Label out=0;
    for(int i=0;i<dims;++i)
        out=set_digit(out,i,12-digit(packed,dims-1-i));
    return out;
}

template<class Callback>
void group_labels(int dims,int cut,int converted,int place,int floor,Label packed,const Callback& use) {
    if(place==dims) {
        use(packed);
        return;
    }
    if(place==cut||place==converted)
        floor=0;
    for(int j=floor;j<=6;++j)
        group_labels(dims,cut,converted,place+1,j,set_digit(packed,place,j),use);
}

Label canonical(Label p,int dims,int cut,int converted) {
    for(int i=0;i<dims;++i)
        for(int j=i+1;j<dims;++j)
            if((i<cut)==(j<cut)&&(i<converted)==(j<converted)&&digit(p,i)>digit(p,j)) {
                int tmp=digit(p,i);
                p=set_digit(p,i,digit(p,j));
                p=set_digit(p,j,tmp);
            }
    return p;
}

struct AxisConversion {
    int row;
    array<int,7> indices;
};

struct ShapeConversion {
    vector<pair<int,bool>> origins;
    vector<vector<AxisConversion>> steps;
    vector<Label> labels;

    ShapeConversion(int dims,int cut,const unordered_map<Label,int>& shape_ids):steps(dims) {
        unordered_map<Label,int> previous;
        for(int i=0;i<=dims;++i) {
            unordered_map<Label,int> here;
            group_labels(dims,cut,i,0,0,0,[&](Label p) {
                here.emplace(p,here.size());
                if(!i) {
                    Label global=p;
                    for(int j=cut;j<dims;++j)
                        global=set_digit(global,j,6+digit(global,j));
                    auto mirror=reflected(global,dims);
                    origins.push_back({shape_ids.at(min(global,mirror)),mirror<global});
                } else {
                    if(i==dims)
                        labels.push_back(p);
                    AxisConversion step{digit(p,i-1),{}};
                    for(int j=0;j<7;++j)
                        step.indices[j]=previous.at(canonical(set_digit(p,i-1,j),dims,cut,i-1));
                    steps[i-1].push_back(step);
                }
            });
            previous.swap(here);
        }
    }

    vector<Values> apply(const vector<array<Values,6>>& samples,int k) const {
        vector<Values> work(origins.size());
        for(size_t i=0;i<origins.size();++i) {
            work[i]=samples[origins[i].first][k];
            if(origins[i].second)
                work[i][1]=-work[i][1];
        }
        for(const auto& layer:steps) {
            vector<Values> next(layer.size());
            for(size_t i=0;i<layer.size();++i) {
                const auto& s=layer[i];
                if(s.row==0||s.row==6) {
                    next[i]=work[s.indices[s.row]];
                    continue;
                }
                Values sums{};
                for(int j=0;j<7;++j)
                    for(int c=0;c<2;++c)
                        sums[c]+=I(Matrix[s.row][j])*work[s.indices[j]][c];
                for(int c=0;c<2;++c) {
                    next[i][c]=sums[c]/727650;
                    assert(-2*EndpointUnit<=next[i][c]&&next[i][c]<=2*EndpointUnit);
                }
            }
            work.swap(next);
        }
        return work;
    }
};

bool exceptional(int n,int k,bool upper,int cut,int time,Label p) {
    if(!upper||time!=6)
        return false;
    if(n==10&&k==5&&cut==8&&p==0)
        return true;
    if(k!=1||cut!=4)
        return false;
    for(int j=0;j<n-2;++j)
        if(digit(p,j)!=((j<3||(j==3&&n==10))?0:6))
            return false;
    return true;
}

void convert_time(array<vector<Values>,7>& v) {
    for(size_t i=0;i<v[0].size();++i) {
        Values out[7]={};
        for(int k=0;k<7;++k) {
            for(int j=0;j<7;++j)
                for(int c=0;c<2;++c)
                    out[k][c]+=I(Matrix[k][j])*v[j][i][c];
            for(int c=0;c<2;++c) {
                out[k][c]/=727650;
                assert(-2*EndpointUnit<=out[k][c]&&out[k][c]<=2*EndpointUnit);
            }
        }
        for(int k=0;k<7;++k)
            v[k][i]=out[k];
    }
}

int find_norm(int a,int b) {
    long target=long(a)*a+long(b)*b;
    int lo=1,hi=1<<23;
    while(lo<hi) {
        int mid=(lo+hi)/2;
        if(long(mid)*mid<target)
            lo=mid+1;
        else
            hi=mid;
    }
    return lo;
}

struct Witness {
    Label labels=0;
    int time=0;
};

bool positive_coefficients(int n,int k,bool upper,int cut,bool subdivided,
                           const vector<Label>& labels,const array<vector<Values>,7>& v,
                           const vector<I>& shape_error,const array<I,7>& time_error,
                           Witness& low_witness,Witness& high_witness) {
    const long double pi=acosl(-1);
    long double base=0,lo=-pi,hi=pi;
    bool first=true;
    auto charge=[&](int q,size_t i) {return Rounding+shape_error[i]+time_error[q];};
    for(int q=0;q<7;++q)
        for(size_t i=0;i<labels.size();++i) {
            if(!subdivided&&exceptional(n,k,upper,cut,q,labels[i]))
                continue;
            long double x=v[q][i][0],y=v[q][i][1],e=charge(q,i);
            long double length=hypotl(x,y);
            if(length<=e) {
                printf("unresolved %x index %d small %.8Lf %.8Lf %.8Lf\n",labels[i],q,x/EndpointUnit,y/EndpointUnit,e/EndpointUnit);
                low_witness=high_witness={labels[i],q};
                return false;
            }
            long double angle=atan2l(y,x);
            if(first) {
                base=angle;
                first=false;
            }
            angle=remainderl(angle-base,2*pi);
            long double half=acosl(e/length);
            if(angle-half>lo) {
                lo=angle-half;
                low_witness={labels[i],q};
            }
            if(angle+half<hi) {
                hi=angle+half;
                high_witness={labels[i],q};
            }
            if(hi<=lo) {
                printf("unresolved %x index %d incompatible arc %.8Lf %.8Lf\n",labels[i],q,lo,hi);
                return false;
            }
        }
    long double angle=base+(lo+hi)/2;
    int a=llroundl((1<<20)*cosl(angle)),b=llroundl((1<<20)*sinl(angle));
    assert(abs(a)<=(1<<20) && abs(b)<=(1<<20) && (a||b));
    int norm=find_norm(a,b);
    assert(long(norm)*norm>=long(a)*a+long(b)*b);
    I margin=EndpointUnit;
    int omissions=0;
    for(int q=0;q<7;++q)
        for(size_t i=0;i<labels.size();++i) {
            if(!subdivided&&exceptional(n,k,upper,cut,q,labels[i])) {
                assert(shape_error[i]==0 && time_error[q]==0);
                ++omissions;
                continue;
            }
            I gap=I(a)*v[q][i][0]+I(b)*v[q][i][1]-I(norm)*charge(q,i);
            if(gap<=0) {
                printf("unresolved %x index %d exact line test\n",labels[i],q);
                return false;
            }
            margin=min(margin,gap/norm);
        }
    bool equal_corner=upper && ((k==1 && cut==4) || (n==10 && k==5 && cut==8));
    assert(omissions==int(equal_corner));
    printf("line %d %d with margin %ld/2^52\n",a,b,long(margin>>(EndpointStore-52)));
    return true;
}

array<vector<Values>,7> restrict_time(const array<vector<Values>,7>& from,bool right) {
    array<vector<Values>,7> out;
    for(int row=0;row<7;++row) {
        auto& v=out[right?6-row:row];
        v.resize(from[0].size());
        for(size_t i=0;i<v.size();++i) {
            for(int j=0;j<=row;++j)
                for(int c=0;c<2;++c)
                    v[i][c]+=choose(row,j)*from[right?6-j:j][i][c];
            for(int c=0;c<2;++c)
                v[i][c]/=1<<row;
        }
    }
    return out;
}

struct ShapePatch {
    vector<int> groups;
    vector<int> depth;
    vector<int> position;
    vector<Label> labels;
    array<vector<Values>,7> values;
    array<I,7> time_error{};
    int time_depth=0;
};

array<I,7> local_charge(int depth,int position,int charge) {
    if(!depth)
        return {0,Million*charge,Million*charge,Million*charge,Million*charge,Million*charge,0};
    Z scale=Z(1)<<depth;
    array<Z,8> polynomial{};
    polynomial[0]=1;
    int degree=0;
    for(int node:Nodes) {
        ++degree;
        Z constant=16*position-node*scale;
        for(int j=degree;j>=1;--j)
            polynomial[j]=constant*polynomial[j]+16*polynomial[j-1];
        polynomial[0]*=constant;
    }
    array<Z,8> degree_seven;
    for(int i=0;i<=7;++i) {
        Z coefficient=0;
        for(int j=0;j<=i;++j)
            coefficient+=polynomial[j]*choose(i,j)*(105/choose(7,j));
        degree_seven[i]=abs(coefficient);
    }
    array<Z,7> degree_six;
    for(int i=0;i<=6;++i)
        degree_six[i]=6*max(degree_seven[i],degree_seven[i+1]);
    degree_six[0]=6*degree_seven[0];
    degree_six[6]=6*degree_seven[7];
    Z near_left=7*degree_seven[1]-degree_seven[0];
    Z near_right=7*degree_seven[6]-degree_seven[7];
    degree_six[1]=max(degree_six[1],near_left);
    degree_six[5]=max(degree_six[5],near_right);
    Z denominator=6*105*power(16*scale,7)*92;
    Z multiplier=((Z(1)<<EndpointStore)+999999)/1000000*charge*100000;
    array<I,7> out{};
    for(int i=0;i<=6;++i)
        out[i]=to_store((degree_six[i]*multiplier+denominator-1)/denominator);
    return out;
}

vector<I> shape_charge(const ShapePatch& patch,int original) {
    int dims=patch.groups.size();
    vector<array<I,7>> charge(dims);
    for(int i=0;i<dims;++i)
        charge[i]=local_charge(patch.depth[i],patch.position[i],original);
    vector<I> errors(patch.labels.size());
    for(size_t i=0;i<errors.size();++i)
        for(int pos=0;pos<dims;++pos)
            errors[i]+=charge[pos][digit(patch.labels[i],pos)];
    return errors;
}

Label canonical_group(Label p,const vector<int>& groups) {
    int dims=groups.size();
    for(int i=0;i<dims;++i)
        for(int j=i+1;j<dims&&groups[i]==groups[j];++j)
            if(digit(p,i)>digit(p,j)) {
                int tmp=digit(p,i);
                p=set_digit(p,i,digit(p,j));
                p=set_digit(p,j,tmp);
            }
    return p;
}

template<class Callback>
void patch_labels(const vector<int>& groups,int j,int floor,Label p,const Callback& use) {
    if(j==int(groups.size())) {
        use(p);
        return;
    }
    if(j&&groups[j]!=groups[j-1])
        floor=0;
    for(int next=floor;next<=6;++next)
        patch_labels(groups,j+1,next,set_digit(p,j,next),use);
}

void restrict_axis(ShapePatch& patch,int axis,bool right,int group) {
    unordered_map<Label,size_t> old;
    for(size_t i=0;i<patch.labels.size();++i)
        old.emplace(patch.labels[i],i);
    ShapePatch next;
    next.groups=patch.groups;
    next.groups[axis]=group;
    next.depth=patch.depth;
    ++next.depth[axis];
    next.position=patch.position;
    next.position[axis]=2*patch.position[axis]+right;
    next.time_depth=patch.time_depth;
    next.time_error=patch.time_error;
    patch_labels(next.groups,0,0,0,[&](Label p) {
        int row=right?6-digit(p,axis):digit(p,axis);
        Values change[7]={};
        for(int j=0;j<=row;++j) {
            auto s=old.at(canonical_group(set_digit(p,axis,right?6-j:j),patch.groups));
            int coefficient=choose(row,j);
            for(int q=0;q<7;++q)
                for(int c=0;c<2;++c)
                    change[q][c]+=coefficient*patch.values[q][s][c];
        }
        int denominator=1<<row;
        for(int q=0;q<7;++q)
            next.values[q].push_back({change[q][0]/denominator,change[q][1]/denominator});
        next.labels.push_back(p);
    });
    patch=std::move(next);
}

bool verify_patch(int n,int k,bool upper,int cut,const ShapePatch& patch,int depth) {
    Witness low,high;
    printf("depth %d ",depth);
    int original=(upper?HighCharge:LowCharge)[n-9][k];
    auto errors=shape_charge(patch,original);
    if(positive_coefficients(n,k,upper,cut,depth>0,patch.labels,patch.values,errors,patch.time_error,low,high))
        return true;
    if(depth==16||k==1||(n==10&&k==5&&cut==8))
        return false;
    int dims=n-2;
    int start=-1,end=-1;
    long double best=ldexpl(0.5L*abs(low.time-high.time)+.5L,-patch.time_depth);
    for(int lo=0,hi=1;lo<dims;lo=hi,++hi) {
        while(hi<dims&&patch.groups[hi]==patch.groups[lo])
            ++hi;
        long double distance=0;
        for(int j=lo;j<hi;++j) {
            int a=digit(low.labels,j),b=digit(high.labels,j);
            distance+=abs(a-b)+.4L*(0<a&&a<6)+.4L*(0<b&&b<6);
        }
        long double score=ldexpl(distance/(hi-lo)+.4L,-patch.depth[lo]);
        if(score>best) {
            best=score;
            start=lo;
            end=hi;
        }
    }
    if(start<0) {
        bool accept=true;
        for(bool right:{false,true}) {
            ShapePatch child{patch.groups,patch.depth,patch.position,patch.labels,
                             restrict_time(patch.values,right),{},patch.time_depth+1};
            for(int row=0;row<7;++row) {
                I error=0;
                for(int j=0;j<=row;++j)
                    error+=choose(row,j)*patch.time_error[right?6-j:j];
                int denominator=1<<row;
                child.time_error[right?6-row:row]=(error+denominator-1)/denominator;
            }
            printf("aperture half %d ",right);
            if(!verify_patch(n,k,upper,cut,child,depth+1))
                accept=false;
        }
        return accept;
    }
    int new_group=*max_element(patch.groups.begin(),patch.groups.end())+1;
    bool accept=true;
    for(int middle=start;middle<=end;++middle) {
        ShapePatch child=patch;
        for(int axis=start;axis<end;++axis)
            restrict_axis(child,axis,axis>=middle,new_group+(axis>=middle));
        printf("shape depth %d split %d:%d:%d ",depth+1,start,middle,end);
        if(!verify_patch(n,k,upper,cut,child,depth+1))
            accept=false;
    }
    return accept;
}

int run(int n,bool upper) {
    int dims=n-2;
    vector<Knots> shapes;
    unordered_map<Label,int> lookup;
    combinations(0,0,dims,12,0,[&](Label p) {
        if(p>reflected(p,dims))
            return;
        lookup.emplace(p,shapes.size());
        Knots u{};
        u[0]=-Mesh/2;
        u[n-1]=Mesh/2;
        for(int i=0;i<dims;++i)
            u[i+1]=4*(grid(digit(p,i))-16);
        shapes.push_back(u);
    });
    Z decimal=power(10,82),lower=(upper?13:9)*decimal;
    Z higher=upper?(n==9?End9:End10):13*decimal;
    vector<array<Values,6>> samples[7];
    for(int q=0;q<7;++q) {
        Z aperture=Multiplier*((16-Nodes[q])*lower+Nodes[q]*higher)/(16*decimal);
        EndpointLayer layer(n,aperture);
        samples[q].resize(shapes.size());
        #pragma omp parallel
        {
            EndpointLayer::Work work;
            #pragma omp for schedule(static)
            for(size_t i=0;i<shapes.size();++i)
                samples[q][i]=work.eval(layer,shapes[i]);
        }
        printf("order %d upper %d aperture node %d done, %zu shapes\n",n,upper,q,shapes.size());
        fflush(stdout);
    }
    int failures=0;
    for(int high=0;high<=dims/2;++high) {
        int cut=dims-high;
        ShapeConversion plan(dims,cut,lookup);
        for(int k=1;k<=n/2;++k) {
            array<vector<Values>,7> values;
            for(int q=0;q<7;++q)
                values[q]=plan.apply(samples[q],k);
            convert_time(values);
            printf("order %d upper %d split %d chart %d controls %zu ",n,upper,k,high,7*plan.labels.size());
            ShapePatch patch{vector<int>(dims),vector<int>(dims),vector<int>(dims),
                             plan.labels,std::move(values)};
            for(int i=cut;i<dims;++i)
                patch.groups[i]=1;
            for(int q=1;q<6;++q)
                patch.time_error[q]=Million*TimeCharge[n-9][k];
            if(!verify_patch(n,k,upper,cut,patch,0))
                ++failures;
            fflush(stdout);
        }
    }
    printf("order %d upper %d unresolved %d\n",n,upper,failures);
    return failures!=0;
}

int main(int argc,char** argv) {
    if(argc!=3) {
        fprintf(stderr,"usage: endpoints order upper\n");
        return 1;
    }
    int n=atoi(argv[1]),upper=atoi(argv[2]);
    assert(n==9||n==10);
    assert(upper==0||upper==1);
    return run(n,upper);
}
