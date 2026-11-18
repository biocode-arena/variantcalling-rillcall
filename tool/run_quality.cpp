#include "run_quality.hpp"
#include <algorithm>
#include <cmath>

void QualityMoments::add_locus(const QualityMoments& s) {
    if (!s.n) return;
    n+=s.n;total+=s.total;squares+=s.squares;
    within+=std::max(0.,s.squares-s.total*s.total/s.n);
    degrees+=s.n-1;
}
namespace {
struct Curve {double mean=24,variance=32;};
void merge(QualityMoments& x,const QualityMoments& y) {
    x.n+=y.n;x.total+=y.total;x.squares+=y.squares;x.within+=y.within;x.degrees+=y.degrees;
}
double kernel(int l,int t,double span) {
    double d=(l-t)/span;
    return std::abs(d)>4.5 ? 0:std::exp(-0.5*d*d);
}
std::vector<Curve> refine(const std::vector<QualityMoments>& cells,const std::vector<Curve>& parents,
                          int groups,int lengths,double strength,bool outer) {
    std::vector<Curve> fine(cells.size());
    for (int c=0;c<groups;++c) {
        int parent=outer?c%64:c/16;
        for (int l=0;l<lengths;++l) {
            const auto& root=parents[parent*lengths+l];
            double w=strength,residual=0,square=strength*root.variance;
            for (int t=1;t<lengths;++t) {
                const auto& s=cells[c*lengths+t];
                if (!s.n) continue;
                double amount=std::min(s.n,140.)*kernel(l,t,1.35+0.07*l);
                if (!amount) continue;
                double m=s.total/s.n, d=m-parents[parent*lengths+t].mean;
                w+=amount;residual+=amount*d;square+=amount*(s.squares/s.n-m*m+d*d);
            }
            double change=residual/w;
            fine[c*lengths+l]={root.mean+change,std::max(1.5,square/w-change*change)};
        }
    }
    return fine;
}
}
std::vector<float> fit_run_quality(const std::vector<QualityMoments>& cells,int lengths) {
    std::vector<QualityMoments> both(4*lengths),near(64*lengths);
    for (int c=0;c<1024;++c) for (int l=1;l<lengths;++l) {
        auto& s=cells[c*lengths+l];
        merge(both[((c%64)/16)*lengths+l],s);
        merge(near[(c%64)*lengths+l],s);
    }
    std::vector<Curve> initial(both.size());
    for (int b=0;b<4;++b) for (int l=0;l<lengths;++l) {
        double w=0,x=0,y=0,xx=0,xy=0,var=0;
        for (int j=0;j<4;++j) for (int t=1;t<lengths;++t) {
            const auto& s=both[j*lengths+t];
            if (!s.n) continue;
            double amount=kernel(l,t,1.05+0.065*l)*std::min(240.,s.n)*(b==j?1:b+j==3?0.31:0.10);
            double d=t-l,m=s.total/s.n;
            w+=amount;x+=amount*d;y+=amount*m;xx+=amount*d*d;xy+=amount*d*m;
            var+=amount*std::max(0.,s.squares/s.n-m*m);
        }
        if (w<0.01) continue;
        double slope=std::clamp((xy-x*y/w)/(xx-x*x/w+12.),-2.0,1.2);
        initial[b*lengths+l]={(y-slope*x)/w,std::max(1.5,var/w)};
    }
    auto immediate=refine(near,initial,64,lengths,75,false);
    auto curve=refine(cells,immediate,1024,lengths,50,true);
    // A sequence-dependent quality shift shared by reads from one locus
    // supplies less independent evidence than read-to-read variation.
    double weight[4]{};
    for (int b=0;b<4;++b) {
        double total=0,within=0;
        for (int c=0;c<1024;++c) if ((c%64)/16==b) for (int l=4;l<lengths;++l) {
            auto& s=cells[c*lengths+l];
            if (s.degrees<3 || s.n-s.degrees<2) continue;
            double n=std::min(180.,s.n);
            total+=n*std::max(0.,s.squares/s.n-std::pow(s.total/s.n,2));
            within+=n*s.within/s.degrees;
        }
        double correlation=std::clamp(1.-(within+10)/(total+10),0.,0.95);
        weight[b]=0.78/(1+7*correlation);
    }
    std::vector<float> table(1024*lengths*61);
    for (int c=0;c<1024;++c) for (int l=0;l<lengths;++l) {
        auto m=curve[c*lengths+l];
        for (int q=0;q<=60;++q) {
            double z=(q-m.mean)/std::sqrt(m.variance);
            double density=0.90/std::sqrt(m.variance)*std::pow(1+z*z/5.,-3.)+0.10/28;
            table[(c*lengths+l)*61+q]=std::pow(density,weight[(c%64)/16]);
        }
    }
    return table;
}
