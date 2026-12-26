#include "eight_kernel.hpp"

const Z Upper("13975864001001039918030666771288371057013541243006190367039651496516804019023397299419");
const Z ApertureDenominator=power(10,84);

vector<Shape> make_shapes() {
    vector<Shape> result;
    for(int a=0;a<=10;++a)
        for(int b=a;b<=10;++b)
            for(int c=b;c<=10;++c)
                for(int d=c;d<=10;++d)
                    for(int e=d;e<=10;++e)
                        for(int f=e;f<=10;++f) {
                            Labels t{a,b,c,d,e,f};
                            if(t<=reflected(t,10))
                                result.emplace_back(t);
                        }
    assert(result.size()==4032);
    return result;
}

int main(int argc,char** argv) {
    assert(Upper<ApertureDenominator*14);
    assert(Upper>ApertureDenominator*13);
    const int first=argc>1?atoi(argv[1]):0;
    const int last=argc>2?atoi(argv[2]):6;
    assert(first>=0&&first<=last&&last<=6);
    const Z low=9*ApertureDenominator;
    const Z high=Upper;
    auto labels=make_shapes();
    const size_t n=labels.size();
    const size_t count=n*(n+1)/2;
    for(int layer=first;layer<=last;++layer) {
        int u=ApertureNodes[layer];
        const Z q=phase_scale*((16-u)*low+u*high)/(16*ApertureDenominator);
        const string name="eight-upper-"+to_string(layer)+".bin";
        if(FILE* existing=fopen(name.c_str(),"rb")) {
            assert(fseek(existing,0,SEEK_END)==0);
            assert(ftell(existing)==long(count*sizeof(C)));
            assert(fclose(existing)==0);
            printf("layer %d cached\n",layer);
            fflush(stdout);
            continue;
        }
        printf("layer %d starting\n",layer);
        fflush(stdout);
        Table table(q);
        vector<C> values(count);
        #pragma omp parallel
        {
            Table::Work work;
            #pragma omp for schedule(dynamic,8)
            for(size_t i=0;i<n;++i)
                for(size_t j=0;j<=i;++j) {
                    values[i*(i+1)/2+j]=work.eval(table,labels[i],labels[j]);
                }
        }
        string staging=name+".tmp";
        FILE* target=fopen(staging.c_str(),"wb");
        assert(target);
        assert(fwrite(values.data(),sizeof(C),count,target)==count);
        assert(fclose(target)==0);
        assert(rename(staging.c_str(),name.c_str())==0);
        printf("layer %d done\n",layer);
        fflush(stdout);
    }
}
