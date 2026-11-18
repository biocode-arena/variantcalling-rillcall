#include "tandem.hpp"
#include <numeric>

int repeat_family(std::string_view unit,bool reverse) {
    int period=unit.size();
    if (period<2 || period>6) return -1;
    int best=10000,gc=0,repeated=0,purines=0;
    for (int i=0;i<period;++i) {
        if (base(unit[i])<0) return -1;
        gc+=unit[i]=='G'||unit[i]=='C';
        purines+=unit[i]=='A'||unit[i]=='G';
        repeated+=unit[i]==unit[(i+1)%period];
    }
    for (int p=1;p<period;++p)
        if (period%p==0 && unit.substr(p)==unit.substr(0,period-p)) return -1;
    if (period==2) {
        for (int i=0;i<2;++i) {
            int a=base(unit[i]),b=base(unit[1-i]);
            best=std::min(best,reverse ? 4*(3-b)+(3-a):4*a+b);
        }
        return best;
    }
    if (reverse) purines=period-purines;
    return 16+(period-3)*12+(purines*2>period?6:0)+(repeated?3:0)+(gc*3<period ? 0:gc*3>2*period ? 2:1);
}
void sample_tandems(const std::string& ref,const std::vector<Read>& reads,const std::vector<std::vector<int>>& bins,
                    int lo,int hi,Platform platform,std::vector<TandemSite>& out) {
    for (int p=2;p<=6;++p) {
        for (int i=lo+p;i<hi;) {
            if (ref[i]!=ref[i-p]) {++i;continue;}
            int start=i-p;
            while (i<hi && ref[i]==ref[i-p]) ++i;
            int len=i-start,copies=len/p,remain=len%p;
            if (copies<2 || copies>40 || start<=lo || i>=hi || len>190) continue;
            if (copies==2 && (uint32_t(start)*2654435761U>>27)!=0) continue;
            if (copies==3 && (uint32_t(start)*2654435761U>>30)!=0) continue;
            auto unit=std::string_view(ref).substr(start,p);
            int family=repeat_family(unit);
            if (family<0) continue;
            TandemSite site{{family,repeat_family(unit,true)},copies,{}};
            for (int id:bins[(start-lo)/128]) {
                auto& r=reads[id];
                int x=projection(r,start-1),y=projection(r,i);
                if (x<0 || y<=x || r.seq[x]!=ref[start-1] || r.seq[y]!=ref[i]) continue;
                int n=y-x-1;
                if (n<remain || (n-remain)%p || n>len+70) continue;
                int errors=0,limit=platform==Platform::Illumina?0:std::min(2,n/12);
                for (int j=0,u=0;j<n && errors<=limit;++j) {
                    errors+=r.seq[x+1+j]!=unit[u];
                    if (++u==p) u=0;
                }
                if (errors<=limit) site.observed.push_back({uint8_t((n-remain)/p),bool(r.flags&16)});
                if (site.observed.size()>=90) break;
            }
            if (site.observed.size()>=5 && site.observed.size()<90) out.emplace_back(std::move(site));
        }
    }
}
namespace {
int period_group(int f) {return f<16?0:1+(f-16)/12;}
}
double TandemModel::emission(int family,int truth,int observed) const {
    int delta=observed-truth;
    double p=probability[(family*lengths+std::clamp(truth,0,lengths-1))*deltas+radius+std::clamp(delta,-radius,radius)];
    if (std::abs(delta)>radius) p*=std::exp(-0.8*(std::abs(delta)-radius));
    return std::max(1e-10,p);
}
void TandemModel::fit(const std::vector<TandemSite>& sites,Platform platform) {
    std::vector<int> counts(probability.size());
    for (int pass=0;pass<2;++pass) {
        std::fill(counts.begin(),counts.end(),0);
        for (auto& site:sites) {
            bool different=false;
            if (pass) {
                for (int d=-2;d<=2 && !different;++d) {
                    if (!d || site.copies+d<0) continue;
                    double homo=0,het=0;
                    for (auto obs:site.observed) {
                        int f=site.family[obs.reverse];
                        double v=std::clamp(emission(f,site.copies+d,obs.count)/
                                            emission(f,site.copies,obs.count),0.001,1000.);
                        homo+=std::log(v);het+=std::log(0.5+0.5*v);
                    }
                    different=std::max(homo,het)>5.6;
                }
            }
            if (different) continue;
            for (auto obs:site.observed) {
                int row=(site.family[obs.reverse]*lengths+std::min(site.copies,lengths-1))*deltas;
                ++counts[row+radius+std::clamp(int(obs.count)-site.copies,-radius,radius)];
            }
        }
        for (int f=0;f<families;++f) for (int n=0;n<lengths;++n) {
            int row=(f*lengths+n)*deltas;
            double base_error=platform==Platform::Illumina?0.0008:platform==Platform::HiFi?0.0013:0.007;
            double error=std::min(0.36,base_error*(1.+0.22*std::pow(std::max(0,n-2),1.7)));
            std::array<double,deltas> pooled{};
            pooled[radius]=80*(1-error);
            for (int d=1;d<=radius;++d) {
                double tail=80*error*0.8*std::pow(0.2,d-1);
                pooled[radius-d]=0.6*tail;pooled[radius+d]=0.4*tail;
            }
            for (int h=0;h<families;++h) {
                if (period_group(h)!=period_group(f)) continue;
                for (int l=std::max(0,n-4);l<=std::min(lengths-1,n+4);++l) {
                    int index=(h*lengths+l)*deltas;
                    double total=std::accumulate(counts.begin()+index,counts.begin()+index+deltas,0.);
                    double w=(f==h?1.:0.17)*std::exp(-0.5*std::pow((n-l)/1.35,2))*
                             std::min(1.,160/std::max(1.,total));
                    for (int d=0;d<deltas;++d) pooled[d]+=w*counts[index+d];
                }
            }
            double sum=std::accumulate(pooled.begin(),pooled.end(),0.),norm=0;
            for (int d=0;d<deltas;++d) {
                probability[row+d]=n+d<radius ? 0 : counts[row+d]+90*pooled[d]/sum+1e-5;
                norm+=probability[row+d];
            }
            for (int d=0;d<deltas;++d) probability[row+d]/=norm;
        }
    }
}
