#include "model.hpp"
#include <numeric>

namespace {
const std::array<double,256> sub_cost=[] {
    std::array<double,256> v{};
    for (int q=0;q<256;++q) v[q]=std::clamp((q==255?26:q)*0.2302585,0.45,8.);
    return v;
}();
}
double mapping_noise(const Read& r, Platform platform) {
    int q=r.mq;
    if (q==0) return 0.70;
    if (q<5) return 0.18;
    if (q<10) return 0.09;
    if (q<20) return 0.035;
    if (q<35) return 0.009;
    return platform==Platform::Nanopore ? 0.0018 : q>=50 ? 0.00025 : 0.0015;
}
double mismatch_cost(const Read& r, int i, Platform platform) {
    int q=uint8_t(r.qual[i]);
    double cost=sub_cost[q];
    if (platform==Platform::Illumina) {
        if (q<=15) cost*=0.72;
        cost*=r.cleanliness;
        int x=std::min(i-r.aligned_start,r.aligned_end-i-1);
        if (x<5) cost*=x<=1 ? 0.58 : 0.83;
        bool nearclip=(r.aligned_start>=5 && i<r.aligned_start+10) ||
            (int(r.seq.size())-r.aligned_end>=5 && i>=r.aligned_end-10);
        if (nearclip) cost*=0.63;
    } else {
        cost=std::min(cost,platform==Platform::HiFi ? 7.5 : 6.0);
        if (i<r.aligned_start+12 || i>=r.aligned_end-12) cost*=0.5;
    }
    return std::max(0.35,cost);
}
double gap_cost(Platform platform, const Repeat& rep, int length) {
    double opening=platform==Platform::Illumina?7.4:platform==Platform::HiFi?6.6:4.9;
    double ext=0.75;
    if (rep.period>0 && rep.span>=rep.period*2) {
        double copies=double(rep.span)/rep.period;
        if (rep.period==1) {
            if (platform==Platform::Illumina) opening=std::clamp(7.8-0.27*(copies-3),1.65,7.6);
            if (platform==Platform::HiFi) opening=std::clamp(6.2-0.38*(copies-3),1.1,6.6);
            if (platform==Platform::Nanopore) opening=std::clamp(5.4-0.45*(copies-2),0.65,5.8);
        } else {
            opening=std::clamp(opening-0.28*(copies-3),1.8,opening);
            ext=length%rep.period==0 ? 0.24 : 0.75;
        }
    }
    return opening+std::max(0,length-1)*ext;
}
double alignment_cost(std::string_view obs, std::string_view hap, std::string_view qual,
                      Platform platform, const Repeat& rep) {
    if (obs==hap) return 0;
    size_t i=0;
    while (i<obs.size() && i<hap.size() && obs[i]==hap[i]) ++i;
    obs.remove_prefix(i); hap.remove_prefix(i); qual.remove_prefix(i);
    while (!obs.empty() && !hap.empty() && obs.back()==hap.back()) {
        obs.remove_suffix(1); hap.remove_suffix(1); qual.remove_suffix(1);
    }
    if (obs.empty() || hap.empty()) return gap_cost(platform,rep,obs.size()+hap.size());
    auto sub=[&](int j) {
        double x=sub_cost[uint8_t(qual[j])];
        if (platform==Platform::Illumina && uint8_t(qual[j])<=15) x*=0.70;
        return std::min(platform==Platform::Nanopore?5.8:7.8,x);
    };
    if (obs.size()==1 && hap.size()==1) return sub(0);
    int n=obs.size(),m=hap.size();
    if (n>800 || m>800) return 20+std::abs(n-m);
    thread_local std::vector<double> row,del;
    row.resize(m+1); del.assign(m+1,10000.);
    double open=gap_cost(platform,rep,1), ext=rep.period>1 ? 0.37:0.8;
    row[0]=0;
    for (int j=1;j<=m;++j) row[j]=open+(j-1)*ext;
    for (int i=1;i<=n;++i) {
        double diag=row[0],ins=10000,subcost=sub(i-1);
        row[0]=open+(i-1)*ext;
        for (int j=1;j<=m;++j) {
            double old=row[j];
            del[j]=std::min(del[j]+ext,old+open);
            ins=std::min(ins+ext,row[j-1]+open);
            row[j]=std::min({del[j],ins,diag+(obs[i-1]==hap[j-1]?0:subcost)});
            diag=old;
        }
    }
    return row[m];
}

double prefix_cost(std::string_view obs, std::string_view hap, std::string_view qual,
                   Platform platform,const Repeat& rep) {
    size_t shared=0;
    while (shared<hap.size() && shared<obs.size() && hap[shared]==obs[shared]) ++shared;
    obs.remove_prefix(shared); hap.remove_prefix(shared); qual.remove_prefix(shared);
    if (obs.empty()) return 0;
    int n=obs.size(),m=std::min<int>(hap.size(),n+24);
    double open=gap_cost(platform,rep,1),ext=rep.period>1 ? 0.37 : 0.8;
    thread_local std::vector<double> row,del;
    row.resize(m+1);del.assign(m+1,1000.);
    row[0]=0;
    for (int j=1;j<=m;++j) row[j]=open+(j-1)*ext;
    for (int i=1;i<=n;++i) {
        double diag=row[0],ins=1000,sub=sub_cost[uint8_t(qual[i-1])];
        if (platform==Platform::Illumina && uint8_t(qual[i-1])<=15) sub*=0.70;
        row[0]=open+(i-1)*ext;
        for (int j=1;j<=m;++j) {
            double old=row[j];
            del[j]=std::min(del[j]+ext,old+open);
            ins=std::min(ins+ext,row[j-1]+open);
            row[j]=std::min({del[j],ins,diag+(obs[i-1]==hap[j-1]?0:sub)});
            diag=old;
        }
    }
    return *std::min_element(row.begin(),row.end());
}

Genotype infer(std::vector<Observation>& obs, const std::vector<Read>& reads, int k,
               Platform platform, bool indel, const Repeat& rep, double prior_offset,int typical_depth,const double* allele_prior,const int* allele_length) {
    Genotype g;
    if (obs.empty() || k<2) return g;
    bool mixed=obs.front().foreign>=0;
    // Keep one observation per template when the two short ends overlap.
    // Keep the end with the larger separation between its best two alleles.
    if (platform==Platform::Illumina || std::any_of(obs.begin(),obs.end(),[&](auto& o){return reads[o.read].flags&2048;})) {
        std::sort(obs.begin(),obs.end(),[&](const auto& a,const auto& b) {
            auto id=reads[a.read].molecule, jd=reads[b.read].molecule;
            return id<jd || (id==jd && a.read<b.read);
        });
        int w=0;
        auto information=[&](const auto& x) {
            double mx=0,second=0;
            for (int j=0;j<k;++j)
                if (x.lik[j]>=mx) {second=mx;mx=x.lik[j];} else second=std::max(second,x.lik[j]);
            return mx-second;
        };
        for (auto& o:obs) {
            if (w && reads[obs[w-1].read].molecule==reads[o.read].molecule) {
                auto& keep=obs[w-1];
                if (platform==Platform::Illumina && ((reads[o.read].flags^reads[keep.read].flags)&64)) {
                    keep.span_limit=std::min(keep.span_limit,o.span_limit);
                    keep.foreign=std::min(keep.foreign,o.foreign);
                    double best=0;
                    for (int j=0;j<k;++j) {keep.lik[j]*=o.lik[j];best=std::max(best,keep.lik[j]);}
                    double floor=std::min(mapping_noise(reads[o.read],platform),mapping_noise(reads[keep.read],platform));
                    if (mixed) floor=std::min(floor,0.006);
                    for (int j=0;j<k;++j) keep.lik[j]=floor+(1-floor)*keep.lik[j]/best;
                } else if (information(o)>information(keep)) keep=o;
            } else obs[w++]=o;
        }
        obs.resize(w);
    }
    g.depth=obs.size();
    int good=std::count_if(obs.begin(),obs.end(),[&](auto& o){return reads[o.read].mq>=5;});
    int weak=g.depth-good;
    if (!mixed && good>=3 && weak>0.65*good+2) {
        double weight=(0.65*good+2)/weak;
        for (auto& o:obs) if (reads[o.read].mq<5)
            for (int j=0;j<k;++j) o.lik[j]=std::pow(o.lik[j],weight);
    }
    std::vector<double> background;
    if (mixed) {
        std::array<double,AlleleLimit> frequency{};
        frequency.fill(0.4);
        for (auto& o:obs) {
            double n=std::accumulate(o.lik.begin(),o.lik.begin()+k,0.);
            for (int j=0;j<k;++j) frequency[j]+=o.foreign*o.lik[j]/n;
        }
        double n=std::accumulate(frequency.begin(),frequency.begin()+k,0.);
        for (auto& o:obs) background.push_back(std::inner_product(o.lik.begin(),o.lik.begin()+k,frequency.begin(),0.)/n);
    }
    double contamination_null=-1e60;
    for (int allele=1;allele<k;++allele) {
        double value=-4.5, reliable=0, suspect=0, copy_ll=-6.8;
        double strand_alt[2]{},strand_ref[2]{},strand_het[2]{};
        int strand_n[2]{};
        bool extra_copy=mixed?g.depth>std::max(50,typical_depth*3):g.depth>std::max(20.,typical_depth*1.8+3.);
        double fraction=std::clamp(0.35*(1.-double(typical_depth)/g.depth),0.08,0.23);
        for (auto& o:obs) {
            double risk=reads[o.read].origin_risk;
            double r=o.lik[0],x=o.lik[allele];
            reliable+=risk<0.10 ? std::max(0.,r-x) : 0.;
            suspect+=risk>0.15 ? std::max(0.,x-r) : 0.;
            value+=std::log(std::max(1e-50,r+risk*(x-r)));
            if (extra_copy) copy_ll+=std::log(std::max(1e-50,r+fraction*(x-r)));
            if (platform==Platform::Nanopore) {
                int st=(reads[o.read].flags&16)!=0;
                ++strand_n[st];
                strand_ref[st]+=std::log(r);
                strand_alt[st]+=std::log(0.04*r+0.96*x);
                strand_het[st]+=std::log(0.5*r+0.5*x);
            }
        }
        if (extra_copy) contamination_null=std::max(contamination_null,copy_ll);
        if (platform==Platform::Nanopore && std::min(strand_n[0],strand_n[1])>=3) {
            double lp=indel && rep.period==1 && rep.span>=6 ? -4.8:-7.0;
            for (int st=0;st<2;++st)
                contamination_null=std::max(contamination_null,lp+strand_ref[1-st]+
                                              std::max(strand_alt[st],strand_het[st]));
        }
        if (!mixed && reliable>=2.8 && suspect>=1.6) contamination_null=std::max(contamination_null,value);
    }
    double top=-1e60, second=-1e60;
    for (int a=0;a<k;++a) for (int b=a;b<k;++b) {
        bool novel=a||b;
        double prior=novel ? (indel ? -6.0 : -6.1) : 0;
        if (novel) prior+=prior_offset;
        if (novel && indel && rep.period>0) {
            double copies=double(rep.span)/rep.period;
            prior+=std::clamp(0.42*(copies-3),0.,4.7);
        }
        if (allele_prior) prior+=allele_prior[a]+(b!=a?allele_prior[b]:0.);
        if (novel && a==b) prior-=0.7;
        if (a>0 && b!=a) prior-=indel && rep.span>=6 ? 1.35 : 2.8;
        double ll=prior, flip1=0, flip2=0;
        std::array<double,AlleleLimit+1> other1{},other2{};
        double by_strand[2][2]{};
        for (auto& o:obs) {
            double x=o.lik[a], y=o.lik[b];
            double share=0.5;
            if (a!=b && o.span_limit && allele_length && allele_length[a]!=allele_length[b]) {
                double sa=std::max(3,o.span_limit-allele_length[a]+1);
                double sb=std::max(3,o.span_limit-allele_length[b]+1);
                share=std::clamp(sa/(sa+sb),0.1,0.9);
            }
            double p=y+share*(x-y);
            // Residual reference-like reads arise from mapping bias or an
            // unmodelled alignment even at homozygous nonreference sites.
            double contamination=reads[o.read].mq>=50 ? 0.0025 : reads[o.read].mq>=35 ? 0.014:0.034;
            if (mixed) contamination=0.003+0.012*(1-reads[o.read].cleanliness);
            if (!indel && platform==Platform::Illumina && reads[o.read].mq>=55 &&
                (reads[o.read].flags&2) && reads[o.read].origin_risk<0.04) contamination=0.0009;
            if (a && b) p+=contamination*(o.lik[0]-p);
            double p1=p,p2=p;
            if (a!=b && o.phase) {
                double trust=std::abs(o.phase)==1 ? (platform==Platform::Nanopore?0.88:0.94)
                               : std::abs(o.phase)==2 ? 0.975:0.987;
                double trust_weight=1.-0.70*reads[o.read].origin_risk;
                if (mixed) trust_weight*=1.-0.65*o.foreign;
                trust=0.5+(trust-0.5)*trust_weight;
                if (o.phase<0) trust=1-trust;
                double w1=share*trust/(share*trust+(1-share)*(1-trust));
                double w2=share*(1-trust)/(share*(1-trust)+(1-share)*trust);
                double difference=(x-y)*(a && b ? 1-contamination:1.);
                p1=std::max(p+(w1-share)*difference,1e-50);
                p2=std::max(p+(w2-share)*difference,1e-50);
                if (!mixed) {flip1+=std::log(p1);flip2+=std::log(p2);}
            } else if (!mixed) ll+=std::log(std::max(p,1e-50));
            if (mixed) {
                for (int c=0;c<=k;++c) {
                    double remote=c==k?background[&o-obs.data()]:o.lik[c];
                    other1[c]+=std::log(std::max(1e-50,p1+(remote-p1)*o.foreign));
                    other2[c]+=std::log(std::max(1e-50,p2+(remote-p2)*o.foreign));
                }
            }
            if (novel) {
                int strand=(reads[o.read].flags&16)!=0;
                double alt=std::max(a?x:0.,b?y:0.);
                double ref=o.lik[0];
                by_strand[strand][alt>ref]+=std::abs(alt-ref)*(mixed?1-o.foreign:1.);
            }
        }
        if (mixed) {
            double maximum=-1e100;
            for (int c=0;c<=k;++c) maximum=std::max({maximum,other1[c],other2[c]});
            double mass=0;
            double different=novel?0.44:indel && rep.period>0?
                std::clamp(0.012*std::exp(0.22*std::min(13.,double(rep.span)/rep.period)),0.015,0.16):
                indel?0.012:0.023;
            for (int c=0;c<=k;++c) {
                double prior_remote=c==0?1-different:c==k?different*0.35:different*0.65/(k-1);
                mass+=0.5*prior_remote*(std::exp(other1[c]-maximum)+std::exp(other2[c]-maximum));
            }
            ll+=maximum+std::log(mass);
        } else ll+=std::max(flip1,flip2)+std::log1p(std::exp(-std::abs(flip1-flip2)))-0.69314718056;
        if (novel) {
            double n0=by_strand[0][0]+by_strand[0][1], n1=by_strand[1][0]+by_strand[1][1];
            if (n0 && n1) {
                double mean=(by_strand[0][1]+by_strand[1][1]+1)/(n0+n1+2);
                double gain=0;
                for (int s=0;s<2;++s) {
                    double f=(by_strand[s][1]+0.5)/(by_strand[s][0]+by_strand[s][1]+1);
                    gain+=by_strand[s][1]*std::log(f/mean)+by_strand[s][0]*std::log((1-f)/(1-mean));
                }
                ll-=std::max(0.,gain-1.5)*(platform==Platform::Nanopore?0.28:1.3);
            }
        }
        if (!novel) ll=std::max(ll,contamination_null);
        if (ll>top) {second=top; top=ll; g.a=a; g.b=b;}
        else second=std::max(second,ll);
    }
    g.margin=top-second;
    g.quality=std::clamp(int(g.margin*4.343+0.5),0,99);
    return g;
}
