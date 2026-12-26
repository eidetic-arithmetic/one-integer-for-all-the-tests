#pragma once
// Exact finite certificate for the first normalized Fourier zero in order eight.
// See the order-eight manuscript for the interpolation and arithmetic error estimates.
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
constexpr int PhaseExponent=640;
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
    for(int k=1;k<=250;++k) {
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
    mpz_tdiv_q_2exp(t.get_mpz_t(),t.get_mpz_t(),12*Precision-ScaleExponent);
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
using Labels = array<int,6>;
constexpr int Mesh[] = {0,1,8,16,23,24,25,32,40,47,48};
constexpr int M = 48;
constexpr int Fact[] = {1,1,2,6,24,120,720,5040};
constexpr int N = 8;
constexpr int Triangle = 28;
constexpr int Jet = 7;
constexpr int PowerCenterDenominator = N*M*M;
constexpr long FactorialProduct = 125411328000L;
constexpr int ApertureNodes[] = {0,1,4,8,12,15,16};

struct Location {
    int at, prior;
};
struct Shape {
    Labels labels;
    array<Location,N> nodes;
    Z factor;
    int sum=0;
    Shape(Labels labels):labels(labels) {
        nodes[0]={0,0}; nodes[N-1]={M,0};
        for(int j=1;j<N-1;++j)
            nodes[j]={Mesh[labels[j-1]],0};
        Z denominator=1;
        int repetitions=0;
        for(int j=0;j<N;++j) {
            sum+=nodes[j].at-M/2;
            if(j&&nodes[j].at==nodes[j-1].at)
                nodes[j].prior=1+nodes[j-1].prior;
            repetitions+=nodes[j].prior;
            for(int k=0;k<j;++k)
                if(nodes[j].at!=nodes[k].at)
                    denominator*=nodes[j].at-nodes[k].at;
        }
        Z volume=power(M,Triangle-repetitions)*power(15,repetitions);
        assert(volume < (denominator << 103));
        factor=(volume*fixed_scale)/denominator;
    }
};
// Each entry is a confluent derivative with the factors 15^p and 15^r removed.
struct Table {
    vector<G> values;
    vector<G> phase;
    Z normalization;
    static int index(Location a,Location b) {
        return ((a.at*(M+1)+b.at)*Jet+a.prior)*Jet+b.prior;
    }
    explicit Table(const Z& q): values((M+1)*(M+1)*Jet*Jet),phase(9*M*M+1) {
        Z normalization_numerator=FactorialProduct*power(phase_scale,Triangle);
        Z normalization_denominator=power(q,Triangle);
        assert((normalization_numerator << 51)<normalization_denominator);
        normalization=(normalization_numerator*fixed_scale)/normalization_denominator;
        for(int a:Mesh)
            for(int b:Mesh) {
                G e=exponential(q*(2*a-M)*(2*b-M)/(4*M*M));
                for(int p=0;p<Jet;++p)
                    for(int r=0;r<Jet;++r) {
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
            phase[i]=phase_integer(exponential(-q*i/(PowerCenterDenominator)));
    }
    struct Work {
        ScalarWork math;
        G matrix[N][N];
        G product,pivot_multiplier;
        Z weight;
        C eval(const Table& table,const Shape& x,const Shape& y) {
            for(int j=0;j<N;++j)
                for(int k=0;k<N;++k)
                    matrix[j][k]=table.values[index(x.nodes[j],y.nodes[k])];
            product=table.phase[abs(x.sum*y.sum)];
            if(x.sum*y.sum<0)
                product.y=-product.y;
            array<int,N> row_ids{0,1,2,3,4,5,6,7};
            for(int j=0;j<N;++j) {
                int k=j;
                mpz_srcptr best=matrix[row_ids[j]][j].x.get_mpz_t();
                for(int row=j;row<N;++row) {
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
                if(j<N-1) math.set_denominator(pivot);
                for(int row=j+1;row<N;++row) {
                    int row_id=row_ids[row];
                    math.div(pivot_multiplier,matrix[row_id][j],pivot);
                    for(int col=j+1;col<N;++col)
                        math.eliminate(matrix[row_id][col],pivot_multiplier,
                                       matrix[pivot_row][col]);
                }
            }
            weight=x.factor*y.factor*table.normalization;
            product.x*=weight;
            product.y*=weight;
            return {to_integer(product.x),to_integer(product.y)};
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
