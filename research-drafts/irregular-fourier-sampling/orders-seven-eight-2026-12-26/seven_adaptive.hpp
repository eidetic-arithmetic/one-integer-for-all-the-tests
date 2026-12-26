#pragma once

#include <climits>
#include <cstdint>

namespace adaptive {

using A=std::int64_t;
constexpr A unit=A(1)<<50;
constexpr int knot_width=1<<20;
constexpr size_t maximum_controls=80000000;
constexpr int maximum_depth=22;

struct Control {
    A real=0,imag=0;
};

struct Row {
    int denominator;
    int numerator[7];
};

struct Change {
    int source,target;
    Row fit[7];
    Row residual[6];
};

#include "seven_subdivisions.inc"

const Change& subdivision(int degree) {
    if(degree==6)
        return Sub6To4;
    if(degree==4)
        return Sub4To3;
    assert(degree==3);
    return Sub3To3;
}

A signed_units(I n) {
    assert(-I(LLONG_MAX)<=n&&n<=LLONG_MAX);
    return A(n);
}

A ceiling_ratio(I n,int positive_denominator) {
    return signed_units(n/positive_denominator+(n%positive_denominator>0));
}

A absolute(A n) {return n<0?-n:n;}

I numerator(const Row& row,const A* values,int degree,bool right) {
    I sum=0;
    for(int j=0;j<=degree;++j)
        sum+=I(row.numerator[j])*values[right?degree-j:j];
    return sum;
}

Control combine(const Row& row,const Control* values,int degree,bool right) {
    I x=0,y=0;
    for(int j=0;j<=degree;++j) {
        auto z=values[right?degree-j:j];
        x+=I(row.numerator[j])*z.real;
        y+=I(row.numerator[j])*z.imag;
    }
    return {signed_units(x/row.denominator),signed_units(y/row.denominator)};
}

A reduction_cost(const Change& step,const Control* values,bool right) {
    if(step.source==step.target)
        return 0;
    A cost=0;
    for(int j=0;j<step.source-1;++j) {
        const Row& row=step.residual[j];
        Control z=combine(row,values,step.source,right);
        cost=max(cost,signed_units(I(absolute(z.real))+absolute(z.imag)+2));
    }
    return cost;
}

struct Axis {
    int group=-1;
    int degree=6;
    int lo=0,hi=knot_width;
    A loss[7]={};
};

// Restrict the old scalar charge and add an upper bound on the lost higher degrees.
Axis reduce(const Axis& old,const Change& step,bool right,A cost,int new_group) {
    Axis axis=old;
    axis.group=new_group;
    axis.degree=step.target;
    if(right)
        axis.lo=(axis.lo+axis.hi)/2;
    else
        axis.hi=(axis.lo+axis.hi)/2;
    A extra=0;
    if(step.target<step.source)
        for(int j=0;j<step.source-1;++j) {
            const Row& row=step.residual[j];
            extra=max(extra,ceiling_ratio(numerator(row,old.loss,step.source,right),row.denominator));
        }
    for(int j=0;j<=step.target;++j) {
        const Row& row=step.fit[right?step.target-j:j];
        A v=ceiling_ratio(numerator(row,old.loss,step.source,right),row.denominator);
        axis.loss[j]=max(A(0),signed_units(v+(j>0&&j<step.target)*(I(extra)+cost)));
    }
    return axis;
}

struct Layout {
    std::array<Axis,5> axes;
    std::vector<Labels> labels;
    std::vector<int> lookup,canonical_id;
    explicit Layout(std::array<Axis,5> axes):axes(axes),lookup(16807,-1),canonical_id(16807,-1) {
        for(int code=0;code<16807;++code) {
            Labels t=unpack(code);
            if(!valid(t))
                continue;
            Labels r=sort_groups(t);
            int rep=pack(r);
            if(rep==code) {
                lookup[code]=int(labels.size());
                labels.push_back(t);
            }
            canonical_id[code]=rep;
        }
        for(int& n:canonical_id)
            if(n>=0) {
                n=lookup[n];
                assert(n>=0);
            }
    }
    static Labels unpack(int code) {
        Labels t;
        for(int& v:t) {
            v=code%7;
            code/=7;
        }
        return t;
    }
    static int pack(const Labels& t) {
        return t[0]+7*t[1]+49*t[2]+343*t[3]+2401*t[4];
    }
    bool valid(const Labels& t) const {
        for(int j=0;j<5;++j)
            if(t[j]>axes[j].degree)
                return false;
        return true;
    }
    Labels sort_groups(Labels t) const {
        for(int j=0;j<5;++j)
            for(int k=j+1;k<5;++k)
                if(axes[j].group==axes[k].group&&t[j]>t[k])
                    std::swap(t[j],t[k]);
        return t;
    }
    int find(const Labels& t) const {
        int result=canonical_id[pack(t)];
        assert(result>=0);
        return result;
    }
};

struct Certificate {
    int upper, u,w;
    Axis aperture;
    Layout x,y;
    std::vector<Control> data;
    A control_error;
    int group_next=2;
    int depth=0;

    Certificate(int upper,int u,int w,Axis aperture,Layout x,Layout y,A error):
        upper(upper),u(u),w(w),aperture(aperture),x(std::move(x)),y(std::move(y)),
        data(count()),control_error(error) {}

    size_t count() const {
        return x.labels.size()*y.labels.size()*(aperture.degree+1);
    }
    size_t index(int q,size_t i,size_t j) const {
        return (q*y.labels.size()+j)*x.labels.size()+i;
    }
    bool is_root_corner(int q,const Labels& a,const Labels& b) const {
        if(!upper||u!=0||w!=2||aperture.hi!=knot_width||q!=aperture.degree)
            return false;
        for(int i=0;i<5;++i)
            if(a[i]!=0||x.axes[i].lo!=0)
                return false;
        int zero=0,middle=0,right=0;
        for(int j=0;j<5;++j) {
            const auto& t=y.axes[j];
            int value=b[j]==0?t.lo:b[j]==t.degree?t.hi:-1;
            zero+=value==0;
            middle+=value==knot_width/2;
            right+=value==knot_width;
        }
        return zero==2&&middle==1&&right==2;
    }
    A analytic_error(int q,const Labels& a,const Labels& b) const {
        I e=aperture.loss[q];
        for(int i=0;i<5;++i)
            e+=I(x.axes[i].loss[a[i]])+y.axes[i].loss[b[i]];
        return signed_units(e);
    }
};

struct Label {
    int q;
    Labels a,b;
};

// Floating-point slope intervals select a candidate. The exact projection checks it.
struct Separator {
    long double lower=-1,upper=1;
    long double nl=sqrtl(2),nu=sqrtl(2);
    size_t low_witness=SIZE_MAX,high_witness=SIZE_MAX;
    int orientation;
    bool possible() const {return lower<upper;}
    Separator(int direction):orientation(direction){}
    void add(Control value,A loss,size_t index) {
        if(!possible())
            return;
        long double a=0,b=0;
        switch(orientation) {
            case 0: a=value.real; b=value.imag;break;
            case 1: a=value.imag; b=-value.real;break;
            case 2: a=-value.real; b=-value.imag;break;
            case 3: a=-value.imag; b=value.real;break;
            default: std::abort();
        }
        bool good_lower=a+b*lower>loss*nl;
        bool good_upper=a+b*upper>loss*nu;
        if(good_lower&&good_upper)
            return;
        long double peak=0;
        if(!good_lower&&!good_upper) {
            if(a<=0||b/a<=lower||b/a>=upper||a*a+b*b<=(long double)loss*loss) {
                if(low_witness==SIZE_MAX) low_witness=index;
                if(high_witness==SIZE_MAX) high_witness=index;
                if(lower<upper)
                    lower=upper;
                return;
            }
            peak=b/a;
        }
        if(!good_lower) {
            long double l=lower,r=good_upper?upper:peak;
            for(int j=0;j<38;++j) {
                long double m=(l+r)/2;
                if(a+b*m>loss*sqrtl(1+m*m))
                    r=m;
                else
                    l=m;
            }
            lower=r;
            nl=sqrtl(1+lower*lower);
            low_witness=index;
        }
        if(!good_upper) {
            long double l=good_lower?lower:peak,r=upper;
            for(int j=0;j<38;++j) {
                long double m=(l+r)/2;
                if(a+b*m>loss*sqrtl(1+m*m))
                    l=m;
                else
                    r=m;
            }
            upper=l;
            nu=sqrtl(1+upper*upper);
            high_witness=index;
        }
    }
    std::pair<A,A> candidate() const {
        constexpr A step=A(1)<<24;
        A slope=llroundl(step*(lower+upper)/2);
        switch(orientation) {
            case 0: return {step,slope};
            case 1: return {-slope,step};
            case 2: return {-step,-slope};
            case 3: return {slope,-step};
            default: std::abort();
        }
    }
};

A norm_upper(A a,A b) {
    A lo=1,hi=(A(1)<<25)+1;
    while(lo<hi) {
        A mid=(lo+hi)/2;
        if(mid*mid>=a*a+b*b)
            hi=mid;
        else
            lo=mid+1;
    }
    return lo;
}

Label decode(const Certificate& box,size_t at) {
    if(at==SIZE_MAX)
        return {box.aperture.degree/2,Labels{3,3,3,3,3},Labels{3,3,3,3,3}};
    size_t i=at%box.x.labels.size(),j=at/box.x.labels.size();
    return {int(j/box.y.labels.size()),box.x.labels[i],box.y.labels[j%box.y.labels.size()]};
}

struct Decision {
    bool certified;
    size_t omitted;
    A margin;
    int split_axis;
};

int next_axis(const Certificate& box,const array<Separator,4>& sep) {
    int best_axis=0;
    long double best_score=-1;
    for(int k=0;k<11;++k) {
        const Axis& axis=k==10?box.aperture:k<5?box.x.axes[k]:box.y.axes[k-5];
        if(axis.degree==0||axis.hi-axis.lo<=1)
            continue;
        int n=0;
        long double score=0;
        for(const auto& option:sep) {
            auto first=decode(box,option.low_witness),second=decode(box,option.high_witness);
            if(option.low_witness==SIZE_MAX&&option.high_witness==SIZE_MAX)
                continue;
            if(k==10) {
                int l=first.q,r=second.q;
                score+=abs(l-r)+(0<l&&l<axis.degree)+(0<r&&r<axis.degree);
            } else {
                const auto& axes=k<5?box.x.axes:box.y.axes;
                const auto& left=k<5?first.a:first.b;
                const auto& right=k<5?second.a:second.b;
                int n_group=0;
                long double sum=0;
                for(int j=0;j<5;++j)
                    if(axes[j].group==axis.group) {
                        sum+=3*abs(left[j]-right[j])+(0<left[j]&&left[j]<axis.degree)+(0<right[j]&&right[j]<axis.degree);
                        n_group++;
                    }
                score+=sum/n_group;
            }
            ++n;
        }
        long double response=(score/max(1,n)+.4L)*(axis.hi-axis.lo)/axis.degree;
        if(k==10)
            response*=.7L;
        if(response>best_score) {
            best_score=response;
            best_axis=k;
        }
    }
    return best_axis;
}

Decision check(const Certificate& box) {
    std::array<Separator,4> options{Separator(0),Separator(1),Separator(2),Separator(3)};
    bool bad=false;
    bool possible=true;
    for(int q=0;q<=box.aperture.degree&&possible;++q)
        for(size_t j=0;j<box.y.labels.size()&&possible;++j)
            for(size_t i=0;i<box.x.labels.size()&&possible;++i) {
                const auto& x=box.x.labels[i];
                const auto& y=box.y.labels[j];
                if(box.is_root_corner(q,x,y))
                    continue;
                const A loss=signed_units(I(box.analytic_error(q,x,y))+box.control_error);
                size_t k=box.index(q,i,j);
                possible=false;
                for(auto& d:options) {
                    d.add(box.data[k],loss,k);
                    possible|=d.possible();
                }
            }
    for(const auto& d:options) {
        if(!d.possible())
            continue;
        auto [a,b]=d.candidate();
        const A scale=norm_upper(a,b);
        A best=LLONG_MAX;
        size_t omitted=0;
        bad=false;
        #pragma omp parallel for reduction(min:best) reduction(+:omitted) reduction(|:bad) schedule(static)
        for(int q=0;q<=box.aperture.degree;++q)
            for(size_t j=0;j<box.y.labels.size();++j)
                for(size_t i=0;i<box.x.labels.size();++i) {
                    const auto& x=box.x.labels[i];
                    const auto& y=box.y.labels[j];
                    if(box.is_root_corner(q,x,y)) {
                        ++omitted;
                        continue;
                    }
                    const A e=signed_units(I(box.analytic_error(q,x,y))+box.control_error);
                    auto z=box.data[box.index(q,i,j)];
                    I gap=I(a)*z.real+I(b)*z.imag-I(scale)*e;
                    if(gap<=0)
                        bad=true;
                    else
                        best=min(best,signed_units(gap/scale));
                }
        if(!bad&&best>0)
            return {true,omitted,best,-1};
    }
    return {false,0,0,next_axis(box,options)};
}

A matrix_error(A error,const Change& change) {
    return ceiling_ratio(I(error)* (change.source==change.target?1:11),change.source==change.target?1:10)+2;
}

struct Fibers {
    vector<array<int,7>> locations;
    vector<array<int,7>> audit;
    Fibers(const Layout& old,const Layout& next,int active) {
        locations.reserve(next.labels.size());
        int degree=old.axes[active].degree;
        for(Labels label:next.labels) {
            array<int,7> ids{};
            for(int v=0;v<=degree;++v) {
                label[active]=v;
                ids[v]=old.find(label);
            }
            locations.push_back(ids);
        }
        auto axes=next.axes;
        axes[active].degree=0;
        int unused=0;
        for(const auto& a:axes)
            unused=max(unused,a.group+1);
        axes[active].group=unused;
        Layout projections(axes);
        audit.reserve(projections.labels.size());
        for(Labels label:projections.labels) {
            array<int,7> ids{};
            for(int v=0;v<=degree;++v) {
                label[active]=v;
                ids[v]=old.find(label);
            }
            audit.push_back(ids);
        }
    }
};

Certificate halve_axis(const Certificate& old,int split,bool right,int new_group) {
    const Axis& axis=split==10?old.aperture:split<5?old.x.axes[split]:old.y.axes[split-5];
    const Change& step=subdivision(axis.degree);
    auto x_axes=old.x.axes,y_axes=old.y.axes;
    Axis q_axis=old.aperture;
    Axis updated=reduce(axis,step,right,0,new_group);
    if(split==10)
        q_axis=updated;
    else if(split<5)
        x_axes[split]=updated;
    else
        y_axes[split-5]=updated;
    Certificate out(old.upper,old.u,old.w,q_axis,Layout(x_axes),Layout(y_axes),matrix_error(old.control_error,step));
    out.group_next=old.group_next;
    out.depth=old.depth;
    const int x=old.x.labels.size(),y=old.y.labels.size(),new_x=out.x.labels.size(),new_y=out.y.labels.size();
    A cost=0;
    if(split==10) {
        #pragma omp parallel for reduction(max:cost) schedule(static)
        for(size_t t=0;t<size_t(x)*y;++t) {
            Control from[7];
            for(int q=0;q<=step.source;++q)
                from[q]=old.data[q*x*y+t];
            cost=max(cost,reduction_cost(step,from,right));
            for(int q=0;q<=step.target;++q)
                out.data[q*x*y+t]=combine(step.fit[right?step.target-q:q],from,step.source,right);
        }
        out.aperture=reduce(axis,step,right,signed_units(I(cost)+old.control_error),new_group);
    } else if(split<5) {
        Fibers f(old.x,out.x,split);
        if(step.source>step.target) {
            #pragma omp parallel for reduction(max:cost) schedule(static)
            for(int t=0;t<(old.aperture.degree+1)*y;++t)
                for(auto ids:f.audit) {
                    Control from[7];
                    for(int v=0;v<=step.source;++v)
                        from[v]=old.data[t*x+ids[v]];
                    cost=max(cost,reduction_cost(step,from,right));
                }
        }
        #pragma omp parallel for schedule(static)
        for(int t=0;t<(old.aperture.degree+1)*y;++t)
            for(int i=0;i<new_x;++i) {
                Control from[7];
                for(int v=0;v<=step.source;++v)
                    from[v]=old.data[t*x+f.locations[i][v]];
                int label=out.x.labels[i][split];
                out.data[t*new_x+i]=combine(step.fit[right?step.target-label:label],from,step.source,right);
            }
        out.x.axes[split]=reduce(axis,step,right,signed_units(I(cost)+old.control_error),new_group);
    } else {
        Fibers f(old.y,out.y,split-5);
        if(step.source>step.target) {
            #pragma omp parallel for reduction(max:cost) schedule(static)
            for(int q=0;q<=old.aperture.degree;++q)
                for(auto ids:f.audit)
                    for(int i=0;i<x;++i) {
                        Control from[7];
                        for(int v=0;v<=step.source;++v)
                            from[v]=old.data[(q*y+ids[v])*x+i];
                        cost=max(cost,reduction_cost(step,from,right));
                    }
        }
        #pragma omp parallel for schedule(static)
        for(int q=0;q<=old.aperture.degree;++q)
            for(int j=0;j<new_y;++j)
                for(int i=0;i<x;++i) {
                    Control from[7];
                    for(int v=0;v<=step.source;++v)
                        from[v]=old.data[(q*y+f.locations[j][v])*x+i];
                    int label=out.y.labels[j][split-5];
                    out.data[(q*new_y+j)*x+i]=combine(step.fit[right?step.target-label:label],from,step.source,right);
                }
        out.y.axes[split-5]=reduce(axis,step,right,signed_units(I(cost)+old.control_error),new_group);
    }
    return out;
}

vector<int> group_axes(const Certificate& box,int active) {
    if(active==10)
        return {10};
    const auto& layout=active<5?box.x:box.y;
    int offset=active<5?0:5;
    int group=layout.axes[active-offset].group;
    vector<int> members;
    for(int j=0;j<5;++j)
        if(layout.axes[j].group==group)
            members.push_back(offset+j);
    return members;
}

// The exact transforms commute within each new interval. Maximize the scalar charges
// within its symmetry class before testing the child.
Certificate halve_group(const Certificate& box,const vector<int>& members,int right_count) {
    int half=int(members.size())-right_count;
    int fresh=box.group_next;
    Certificate child=halve_axis(box,members[0],half==0,fresh+(half==0));
    for(size_t j=1;j<members.size();++j) {
        bool right=int(j)>=half;
        child=halve_axis(child,members[j],right,fresh+right);
    }
    if(members[0]!=10) {
        int offset=members[0]<5?0:5;
        auto& dimensions=members[0]<5?child.x.axes:child.y.axes;
        for(bool right:{false,true}) {
            A common[7]={};
            for(size_t i=0;i<members.size();++i)
                if((int(i)>=half)==right) {
                    const Axis& axis=dimensions[members[i]-offset];
                    for(int j=0;j<=axis.degree;++j)
                        common[j]=max(common[j],axis.loss[j]);
                }
            for(size_t i=0;i<members.size();++i)
                if((int(i)>=half)==right) {
                    Axis& axis=dimensions[members[i]-offset];
                    for(int j=0;j<=axis.degree;++j)
                        axis.loss[j]=common[j];
                }
        }
    }
    child.group_next=fresh+2;
    child.depth=box.depth+1;
    return child;
}

struct Stats {
    size_t certified=0,failed=0,total=0,omitted=0;
    int depth=0;
    A minimum=unit;
};

void validate(const Certificate& box,Stats& stats,size_t footprint=0) {
    stats.total+=box.count();
    stats.depth=max(stats.depth,box.depth);
    Decision decision=check(box);
    if(decision.certified) {
        stats.certified++;
        stats.omitted+=decision.omitted;
        stats.minimum=min(stats.minimum,decision.margin);
        return;
    }
    if(box.depth>=maximum_depth||footprint+box.count()>2*maximum_controls) {
        ++stats.failed;
        printf("unresolved at depth %d, count %zu, aperture %d..%d, split %d\n",
               box.depth,box.count(),box.aperture.lo,box.aperture.hi,decision.split_axis);
        for(const auto& layout:{&box.x,&box.y}) {
            for(auto axis:layout->axes)
                printf(" %d:%d..%d",axis.degree,axis.lo,axis.hi);
            printf("\n");
        }
        fflush(stdout);
        return;
    }
    if(box.depth<8)
        printf("split %d depth %d count %zu\n",decision.split_axis,box.depth,box.count());
    fflush(stdout);
    const auto members=group_axes(box,decision.split_axis);
    for(int upper=0;upper<=int(members.size());++upper) {
        Certificate child=halve_group(box,members,upper);
        validate(child,stats,footprint+box.count());
        if(stats.failed)
            return;
    }
}

Axis base_axis(int group,int lo,int hi,A cost) {
    Axis a;
    a.group=group;
    a.lo=lo;
    a.hi=hi;
    for(int j=1;j<6;++j)
        a.loss[j]=cost;
    return a;
}

Layout base_layout(int u,A cost) {
    array<Axis,5> init;
    for(int i=0;i<5;++i)
        init[i]=i<5-u?base_axis(0,0,knot_width/2,cost)
                     :base_axis(1,knot_width/2,knot_width,cost);
    return Layout(init);
}

A up(A n,A d) {
    return A((I(n)*unit+(d-1))/d);
}

Certificate base_box(bool upper,int u,int w) {
    A shape_cost=upper?up(128,100000):up(261,1000000);
    A aperture_cost=upper?up(145,1000000):up(363,1000000);
    return Certificate(upper,u,w,base_axis(0,0,knot_width,aperture_cost),
                       base_layout(u,shape_cost),base_layout(w,shape_cost),up(1,100000000));
}

A convert(I x) {
    return A(x/(Scale/unit));
}
}
