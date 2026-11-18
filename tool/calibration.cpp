#include "calibration.hpp"
#include "run_quality.hpp"
#include <atomic>
#include <exception>
#include <mutex>
#include <numeric>
#include <thread>

namespace {
constexpr int L=Calibration::lengths, R=Calibration::radius, D=Calibration::deltas;
constexpr int Q=Calibration::run_q, C=Calibration::run_classes, B=Calibration::base_q;
int run_row(int ctx,int len,int q) {return ((ctx*L+len)*Q+q)*D;}
uint32_t mix32(uint32_t x) {
    x^=x>>16; x*=0x7feb352dU; x^=x>>15; x*=0x846ca68bU; return x^(x>>16);
}
const std::array<int,1024> reverse5=[] {
    std::array<int,1024> a{};
    for (int k=0;k<1024;++k) {
        int v=k,z=0;
        for (int j=0;j<5;++j) {z=z*4+(3-(v&3));v>>=2;}
        a[k]=z;
    }
    return a;
}();
struct SmallRun {uint16_t context; uint8_t length,q,mean_quality;};
struct RunSite {int length,start; std::vector<SmallRun> reads; bool excluded=false;};
struct Sample {
    std::vector<int> bases=std::vector<int>(1024*B*4);
    std::vector<RunSite> sites;
    std::vector<TandemSite> tandems;
    std::array<int,256> depths{};
};

void sample_window(Sample& sample,const std::string& ref,const Bam& bam,int lo,int hi) {
    auto chunks=bam.chunks(lo,hi);
    if (chunks.empty()) return;
    auto reads=bam.fetch(lo,hi,chunks);
    if (reads.empty()) return;
    int width=hi-lo;
    // A likely germline substitution must not train the substitution errors.
    using Counts=std::array<uint16_t,8>;
    std::vector<int> coverage(width+1);
    for (auto& r:reads) if (r.mq>=4 && !(r.flags&2048)) {
        ++coverage[std::max(lo,r.start)-lo];--coverage[std::min(hi,r.end)-lo];
    }
    int dp=0;
    for (int j=0;j<width;++j) {
        dp+=coverage[j];
        if (dp>0 && (j&31)==0) ++sample.depths[std::min(255,dp)];
    }
    std::vector<Counts> counts(width);
    std::vector<int16_t> contexts(width,-1);
    for (int i=0;i<width;++i)
        if ((mix32(lo+i)&3)==0) contexts[i]=context5(ref,lo+i);
    auto for_bases=[&](const auto& visit) {
        for (const auto& r:reads) {
            if (r.mq<20 || (r.flags&2048)) continue;
            int strand=(r.flags&16)!=0;
            for (auto s:r.segments) if (!s.op) {
                int l=std::max(lo,s.pos+2),h=std::min(hi,s.pos+s.length-2);
                for (int p=l;p<h;++p) {
                    int i=p-lo;
                    if (contexts[i]<0) continue;
                    int q=s.query+p-s.pos,k=base(r.seq[q]);
                    if (k>=0) visit(i,contexts[i],strand,k,uint8_t(r.qual[q]));
                }
            }
        }
    };
    for_bases([&](int i,int,int strand,int k,uint8_t) {
        auto& n=counts[i][strand*4+k]; if (n<65000) ++n;
    });
    for (int i=0;i<width;++i) if (contexts[i]>=0) {
        auto& c=counts[i];
        int n0=std::accumulate(c.begin(),c.begin()+4,0);
        int n1=std::accumulate(c.begin()+4,c.end(),0);
        if (n0+n1<4 || n0+n1>180) {contexts[i]=-1;continue;}
        int rb=(contexts[i]>>4)&3;
        for (int k=0;k<4;++k) if (k!=rb && c[k]+c[4+k]>=2 &&
            c[k]+c[4+k]>=(n0+n1)*0.2 && (c[k]>0.10*n0 || n0<2) && (c[k+4]>0.10*n1 || n1<2)) {
            contexts[i]=-1; break;
        }
    }
    for_bases([&](int,int ctx,int strand,int k,uint8_t q) {
        if (strand) {ctx=reverse5[ctx]; k=3-k;}
        ++sample.bases[(ctx*B+quality_bin(q))*4+k];
    });

    std::vector<std::vector<int>> bins(width/128+1);
    for (int i=0;i<int(reads.size());++i) {
        auto& r=reads[i];
        if (r.mq<18 || (r.flags&2048)) continue;
        int l=std::max(lo,r.start),h=std::min(hi,r.end);
        for (int b=(l-lo)/128;b<=(h-1-lo)/128;++b) bins[b].push_back(i);
    }
    sample_tandems(ref,reads,bins,lo,hi,bam.platform,sample.tandems);
    for (int p=std::max(1,lo);p<hi && p<int(ref.size())-1;) {
        int start=p++;
        while (p<int(ref.size()) && ref[p]==ref[start]) ++p;
        int len=p-start;
        if (len>=L || p>=hi || ref[start]==ref[start-1] || base(ref[start])<0) continue;
        uint32_t h=mix32(start);
        int mask=len==1?255:len==2?63:len==3?15:len==4?3:0;
        if (h&mask) continue;
        RunSite site{len,start,{}};
        for (int id:bins[(start-lo)/128]) {
            RunReading run;
            if (measure_run(reads[id],ref,start,len,bam.platform,run,false) && run.length<=100) {
                site.reads.push_back({uint16_t(run.context),uint8_t(run.length),uint8_t(run.quality_bin),run.mean_quality});
                if (site.reads.size()>=100) break;
            }
        }
        if (site.reads.size()>=5 && site.reads.size()<100) sample.sites.push_back(std::move(site));
    }
}
std::array<double,D> background(int len,Platform platform) {
    std::array<double,D> p{};
    double x=std::max(0,len-(platform==Platform::Illumina?5:2));
    double minus=0.0006,plus=0.0006;
    if (platform==Platform::Illumina) {minus+=0.00065*x*x;plus+=0.00040*x*x;}
    if (platform==Platform::HiFi) {minus+=0.0016*x*x;plus+=0.0008*x*x;}
    if (platform==Platform::Nanopore) {minus+=0.0045*x*x;plus+=0.0025*x*x;}
    minus=std::min(0.55,minus); plus=std::min(0.28,plus);
    if (!len) minus=0;
    p[R]=1.0 - minus - plus;
    double decay=std::min(0.76,0.10+0.023*x);
    for (int d=1;d<=R;++d) {
        p[R+d]=plus*(1-decay)*std::pow(decay,d-1);
        if (d<=len) p[R-d]=minus*(1-decay)*std::pow(decay,d-1);
    }
    double sum=std::accumulate(p.begin(),p.end(),0.);
    for (double& v:p) v/=sum;
    return p;
}
// A length row with few reference loci can have a very noisy empirical
// mode. Estimate the center and spread continuously across neighboring
// lengths before borrowing their histograms. In particular, borrowing a
// shorter run's histogram need not imply the same undercall in bases.
void smooth_long_lengths(std::vector<float>& table,const std::vector<int>& counts,
                         const std::vector<int>& base_sum,Platform platform) {
    struct Row {int b,l,q;double n=0,mean=0,var=0,fit=0,sd=0;};
    std::vector<Row> rows;
    for (int b=0;b<4;++b) for (int l=1;l<L;++l) for (int q=0;q<Q;++q) {
        Row r{b,l,q};
        int k=run_row(b,l,q);
        for (int d=-R;d<=R;++d) {
            double w=base_sum[k+d+R];
            double x=std::clamp<double>(d,-2-0.55*l,2+0.40*l);
            r.n+=w;r.mean+=w*x;r.var+=w*x*x;
        }
        if (r.n) {r.mean/=r.n;r.var=std::max(0.,r.var/r.n-r.mean*r.mean);}
        rows.push_back(r);
    }
    auto weight=[](const Row& a,const Row& b) {
        double scale=1.0+0.080*a.l;
        double dl=(a.l-b.l)/scale;
        if (std::abs(dl)>4.5 || !b.n) return 0.;
        double orient=a.b==b.b ? 1. : (a.b+b.b==3 ? 0.31 : 0.055);
        double qual=a.q==b.q ? 1. : std::abs(a.q-b.q)==1 ? 0.22:0.09;
        return std::min(b.n,260.)*orient*qual*std::exp(-0.5*dl*dl);
    };
    for (auto& a:rows) {
        auto bg=background(a.l,platform);
        double pm=0,pv=0;
        for (int d=-R;d<=R;++d) {pm+=bg[R+d]*d;pv+=bg[R+d]*d*d;}
        double w=3,x=0,y=3*pm,xx=0,xy=0,v=3*(pv-pm*pm);
        for (auto& r:rows) {
            double f=weight(a,r),dl=r.l-a.l;
            w+=f;x+=f*dl;y+=f*r.mean;xx+=f*dl*dl;xy+=f*dl*r.mean;
            v+=f*r.var*std::clamp(double(a.l)/r.l,0.5,2.0);
        }
        double slope=(xy-x*y/w)/(xx-x*x/w+18.);
        a.fit=std::clamp((y-std::clamp(slope,-0.75,0.50)*x)/w,-0.62*a.l,0.40*a.l);
        a.sd=std::sqrt(std::max(0.01,v/w));
    }
    for (auto& a:rows) {
        if (a.l<5) continue;
        auto smooth=background(a.l,platform);
        if (a.sd>0.42) {
            double n=0;
            for (int d=-R;d<=R;++d) {
                double t=(d-a.fit)/std::max(0.38,a.sd);
                smooth[d+R]=d< -a.l ? 0:1./std::pow(1.+t*t/7.,4.5);
                n+=smooth[d+R];
            }
            for (double& p:smooth) p/=n;
        }
        for (double& p:smooth) p*=12.;
        for (auto& r:rows) {
            double w=weight(a,r);
            if (w<0.0001) continue;
            int row=run_row(r.b,r.l,r.q);
            double stretch=std::clamp(a.sd/r.sd,0.65,1.55);
            for (int d=-R;d<=R;++d) {
                int count=base_sum[row+d+R];
                if (!count) continue;
                double at=a.sd>=0.42 && r.sd>=0.35 ? a.fit+(d-r.fit)*stretch : d;
                at=std::clamp(at,double(std::max(-R,-a.l)),double(R));
                int lower=int(std::floor(at));
                double fraction=at-lower, amount=w*count/r.n;
                smooth[R+lower]+=amount*(1-fraction);
                if (lower<R) smooth[R+lower+1]+=amount*fraction;
            }
        }
        double n=std::accumulate(smooth.begin(),smooth.end(),0.);
        for (int c=a.b*16;c<a.b*16+16;++c) {
            int k=run_row(c,a.l,a.q);
            double own=std::accumulate(counts.begin()+k,counts.begin()+k+D,0.);
            for (int d=0;d<D;++d)
                table[k+d]=(counts[k+d]+15*table[k+d]+180*smooth[d]/n)/(own+195.);
        }
    }
}
std::vector<float> run_tables(const std::vector<int>& count, Platform platform) {
    std::vector<float> table(count.size());
    std::vector<int> base_sum(4*L*Q*D), global(L*Q*D);
    for (int c=0;c<C;++c) for (int j=0;j<L*Q*D;++j) {
        base_sum[(c/16)*L*Q*D+j]+=count[c*L*Q*D+j];
        global[j]+=count[c*L*Q*D+j];
    }
    for (int c=0;c<C;++c) for (int l=0;l<L;++l) {
        auto prior=background(l,platform);
        for (int q=0;q<Q;++q) {
            std::array<double,D> pool=prior;
            for (auto& x:pool) x*=45;
            int g=run_row(0,l,q);
            double ng=std::accumulate(global.begin()+g,global.begin()+g+D,0.);
            for (int d=0;d<D;++d)
                pool[d]+=global[g+d]*std::min(1.,120/std::max(1.,ng));
            int b=(c/16)*L*Q*D;
            for (int dl=-3;dl<=3;++dl) {
                int h=l+dl;
                if (h<1 || h>=L || l==0) continue;
                int row=b+run_row(0,h,q);
                double n=std::accumulate(base_sum.begin()+row,base_sum.begin()+row+D,0.);
                double scale=dl==0 ? 1. : std::min(0.25,80/std::max(1.,n))/std::abs(dl);
                for (int d=0;d<D;++d) pool[d]+=base_sum[row+d]*scale;
            }
            double sum=std::accumulate(pool.begin(),pool.end(),0.);
            int row=run_row(c,l,q);
            double norm=0;
            for (int d=0;d<D;++d) {
                double p=count[row+d]+pool[d]*(100/sum)+1e-6;
                table[row+d]=l+d-R<0 ? 0:p;
                norm+=table[row+d];
            }
            for (int d=0;d<D;++d) table[row+d]/=norm;
        }
    }
    if (platform!=Platform::Illumina) smooth_long_lengths(table,count,base_sum,platform);
    return table;
}
}
int quality_bin(uint8_t q) {return q==255 ? 4 : q<8 ? 0:q<14 ? 1:q<21 ? 2:q<28 ? 3:q<35 ? 4:5;}
int context5(const std::string& ref,int pos) {
    if (pos<2 || pos+2>=int(ref.size())) return -1;
    int k=0;
    for (int i=pos-2;i<=pos+2;++i) {
        int b=base(ref[i]);
        if (b<0) return -1;
        k=4*k+b;
    }
    return k;
}
int run_quality_bin(double q,Platform p) {
    if (p==Platform::Illumina) return q<16?0:q<30?1:2;
    if (p==Platform::Nanopore) return q<9?0:q<13?1:q<17?2:q<22?3:4;
    return q<13?0:q<19?1:q<25?2:q<34?3:4;
}
uint8_t measured_quality(double q) {
    return q>80 ? 255:std::clamp(int(q+0.5),0,60);
}
int run_context(int b,int a,int c,int a2,int c2,bool reverse) {
    if (a2<0) a2=a;
    if (c2<0) c2=c;
    if (reverse) {
        std::swap(a,c);std::swap(a2,c2);
        b=3-b;a=3-a;c=3-c;a2=3-a2;c2=3-c2;
    }
    return (4*a2+c2)*64+b*16+a*4+c;
}
bool measure_run(const Read& r,const std::string& ref,int start,int length,Platform platform,
                 RunReading& out,bool rescue) {
    int end=start+length;
    if (start<1 || end>=int(ref.size())) return false;
    int b=base(ref[start]),left=base(ref[start-1]),right=base(ref[end]);
    if (b<0 || left<0 || right<0) return false;
    auto get=[&](int x,int y) {
        if (x<1 || y<x || y>=int(r.seq.size()) || y-x>length+100) return false;
        if (r.seq[x-1]!=ref[start-1] || r.seq[y]!=ref[end]) {
            if (r.seq[x-1]==ref[start] || r.seq[y]==ref[start] ||
                x<4 || y+4>int(r.seq.size()) || start<4 || end+4>int(ref.size())) return false;
            int matches=0;
            for (int j=1;j<=3;++j) {
                matches+=r.seq[x-1-j]==ref[start-1-j];
                matches+=r.seq[y+j]==ref[end+j];
            }
            if (matches<5) return false;
        }
        int sum=0,interruptions=0,bad_q=0;
        for (int i=x;i<y;++i) {
            if (r.seq[i]!=ref[start]) {++interruptions;bad_q=uint8_t(r.qual[i]);}
            sum+=uint8_t(r.qual[i]);
        }
        if (interruptions && (interruptions>1 || y-x<6 || (platform==Platform::Illumina && bad_q>17))) return false;
        double q=sum/double(std::max(1,y-x));
        if (x==y) q=(uint8_t(r.qual[x-1])+uint8_t(r.qual[y]))*0.5;
        int outer_left=start>1?base(ref[start-2]):left;
        int outer_right=end+1<int(ref.size())?base(ref[end+1]):right;
        int ctx=run_context(b,left,right,outer_left,outer_right,r.flags&16);
        out={y-x,ctx,run_quality_bin(q,platform),measured_quality(q)};
        return true;
    };
    int ql=projection(r,start-1),qr=projection(r,end);
    if (ql>=0 && qr>=0 && get(ql+1,qr)) return true;
    if (!rescue || platform!=Platform::Illumina) return false;
    // One projecting flank can still locate the whole tract when a
    // neighboring alignment gap absorbed the other flank.
    if (ql>=0 && r.seq[ql]==ref[start-1]) {
        int y=ql+1;
        while (y<int(r.seq.size()) && r.seq[y]==ref[start]) ++y;
        if (y+3<=int(r.seq.size()) && end+3<=int(ref.size()) && !r.seq.compare(y,3,ref,end,3) && get(ql+1,y)) return true;
    }
    if (qr>=0 && r.seq[qr]==ref[end]) {
        int x=qr;
        while (x>0 && r.seq[x-1]==ref[start]) --x;
        if (x>=3 && start>=3 && !r.seq.compare(x-3,3,ref,start-3,3) && get(x,qr)) return true;
    }
    if (!r.aligned_start && r.aligned_end==int(r.seq.size())) return false;
    int a=0,z=0;
    int x=boundary(r,ref,start,false,a),y=boundary(r,ref,end,true,z);
    return a>=2 && z>=2 && get(x,y);
}
int run_lower_bound(const Read& r,const std::string& ref,int start,int length,RunReading& out) {
    int end=start+length;
    if (start<4 || end+4>int(ref.size())) return 0;
    int a=base(ref[start-1]),b=base(ref[start]),c=base(ref[end]);
    if (std::min({a,b,c})<0) return 0;
    for (bool right:{false,true}) {
        int anchor=projection(r,right?end:start-1);
        if (anchor<0) continue;
        int flank=right?anchor:anchor-3, pos=right?end:start-4;
        if (flank<0 || flank+4>int(r.seq.size()) || r.seq.compare(flank,4,ref,pos,4)) continue;
        int n=right?anchor:int(r.seq.size())-1-anchor;
        if (n<2 || n>length+100) continue;
        int sum=0,j=0;
        for (;j<n;++j) {
            int at=anchor+(right?-j-1:j+1);
            if (r.seq[at]!=ref[start]) break;
            sum+=uint8_t(r.qual[at]);
        }
        if (j<n) continue;
        double q=double(sum)/n;
        if (q<12) continue;
        int ctx=run_context(b,a,c,base(ref[start-2]),base(ref[end+1]),r.flags&16);
        out={n,ctx,run_quality_bin(q,Platform::Illumina),measured_quality(q)};
        return n;
    }
    return 0;
}
double RunEmission::probability(int allele_length,const RunReading& obs) const {
    int l=std::clamp(allele_length,0,L-1);
    int delta=obs.length-allele_length;
    int index=std::clamp(delta,-R,R)+R;
    double p=detailed_runs.empty() ? runs[run_row(obs.context&63,l,obs.quality_bin)+index] :
        detailed_runs[run_row(obs.context,l,obs.quality_bin)+index];
    if (std::abs(delta)>R) p*=std::exp(-0.45*(std::abs(delta)-R));
    if (!run_quality.empty() && obs.mean_quality<=60 && obs.length)
        p*=run_quality[(obs.context*L+l)*61+obs.mean_quality];
    return std::max(1e-12,p);
}
const RunEmission& Calibration::run_model(int position) const {
    auto it=sampled_runs.find(position);
    return it==sampled_runs.end()?all_runs:held_out[it->second];
}
double Calibration::base_prob(int kmer,int truth,int obs,int qbin,bool reverse) const {
    if (kmer<0) return -1;
    kmer=(kmer & ~(3<<4)) | (truth<<4);
    if (reverse) {kmer=reverse5[kmer]; obs=3-obs;}
    return bases[(kmer*B+qbin)*4+obs];
}
void Calibration::train(const std::string& ref,const Bam& bam,const std::vector<Tile>& tiles,int threads) {
    struct Span {int l,h;};
    std::vector<Span> selected;
    if (bam.platform==Platform::Illumina) {
        int stride=std::max(1,int(tiles.size())/48);
        for (int i=0;i<int(tiles.size());i+=stride) {
            auto& t=tiles[i];
            int length=std::min(65536,t.hi-t.lo),room=t.hi-t.lo-length;
            int l=t.lo+(room?mix32(i)%room:0);
            selected.push_back({l,l+length});
        }
    } else {
        std::vector<Span> possible;
        for (auto& t:tiles) for (int l=t.lo;l<t.hi;l+=131072) {
            int h=std::min(l+131072,t.hi);
            if (!bam.chunks(l,h).empty()) possible.push_back({l,h});
        }
        int count=std::min<int>(64,possible.size());
        for (int i=0;i<count;++i) selected.push_back(possible[(2*i+1)*possible.size()/(2*count)]);
    }
    std::vector<Sample> samples(selected.size());
    std::atomic<int> next{0};
    std::mutex mu;
    std::exception_ptr error;
    auto work=[&] {
        try {
            for (;;) {
                int i=next.fetch_add(1);
                if (i>=int(samples.size())) break;
                sample_window(samples[i],ref,bam,selected[i].l,selected[i].h);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mu);
            if (!error) error=std::current_exception();
            next.store(samples.size());
        }
    };
    std::vector<std::thread> pool;
    for (int i=1;i<std::min<int>(threads,samples.size());++i) pool.emplace_back(work);
    work();
    for (auto& t:pool)t.join();
    if (error) std::rethrow_exception(error);
    std::array<int,256> depth_hist{};
    for (auto& sample:samples)
        for (int j=1;j<256;++j) depth_hist[j]+=sample.depths[j];
    int total=std::accumulate(depth_hist.begin(),depth_hist.end(),0),cum=0;
    for (int j=1;j<256 && total;++j) {
        cum+=depth_hist[j];
        if (cum*2>=total) {typical_depth=j;break;}
    }
    std::vector<int> counts(1024*B*4),tri(64*B*4),one(4*B*4);
    for (auto& s:samples)
        for (size_t j=0;j<counts.size();++j) counts[j]+=s.bases[j];
    for (int c=0;c<1024;++c) for (int i=0;i<B*4;++i) {
        tri[((c>>2)&63)*B*4+i]+=counts[c*B*4+i];
        one[((c>>4)&3)*B*4+i]+=counts[c*B*4+i];
    }
    bases.resize(counts.size());
    for (int c=0;c<1024;++c) for (int q=0;q<B;++q) {
        int row=(c*B+q)*4, cb=(c>>4)&3;
        int t=(((c>>2)&63)*B+q)*4,b=(cb*B+q)*4;
        double n=std::accumulate(counts.begin()+row,counts.begin()+row+4,0.);
        double nt=std::accumulate(tri.begin()+t,tri.begin()+t+4,0.);
        double nb=std::accumulate(one.begin()+b,one.begin()+b+4,0.);
        double err=std::array<double,6>{0.23,0.09,0.028,0.006,0.0015,0.0005}[q];
        for (int j=0;j<4;++j) {
            double p=(one[b+j]+200*(j==cb?1-err:err/3))/(nb+200);
            p=(tri[t+j]+120*p)/(nt+120);
            bases[row+j]=std::max(0.000025,(counts[row+j]+110*p)/(n+110));
        }
    }
    std::vector<TandemSite> tandem_sites;
    for (auto& sample:samples)
        for (auto& s:sample.tandems) tandem_sites.emplace_back(std::move(s));
    tandem.fit(tandem_sites,bam.platform);
    bool long_read=bam.platform!=Platform::Illumina;
    // Closely duplicated loci sometimes contribute the same ambiguous
    // alignment pattern repeatedly. Limit each identical two-sided
    // reference sequence to two examples when learning repeat errors.
    std::unordered_map<uint64_t,std::array<RunSite*,2>> representatives;
    for (auto& sample:samples) for (auto& site:sample.sites) {
        if (site.length<6) continue;
        int lo=std::max(0,site.start-24),hi=std::min(int(ref.size()),site.start+site.length+24);
        uint64_t key=14695981039346656037ULL;
        for (int p=lo;p<hi;++p) key=(key^uint8_t(ref[p]))*1099511628211ULL;
        auto& used=representatives[key];
        RunSite* next=&site;
        for (auto& entry:used) {
            if (!entry) {entry=next;next=nullptr;break;}
            if (mix32(next->start)<mix32(entry->start)) std::swap(next,entry);
        }
        if (next) next->excluded=true;
    }
    auto fit=[&](int exclude,bool detailed_context) {
        RunEmission model;
        std::vector<int> hist(C*L*Q*D);
        std::vector<int> detailed(detailed_context?16*C*L*Q*D:0);
        std::vector<QualityMoments> qualities(long_read?16*C*L:0);
        for (auto& sample:samples) for (auto& site:sample.sites) {
            int l=site.length;
            if (site.excluded || (exclude>=0 && l>=7 && int(mix32(site.start)&1)==exclude)) continue;
            QualityMoments strands[2];
            int contexts[2]={-1,-1};
            for (auto r:site.reads) {
                int d=std::clamp(int(r.length)-l,-R,R)+R;
                ++hist[run_row(r.context&63,l,r.q)+d];
                if (detailed_context) ++detailed[run_row(r.context,l,r.q)+d];
                if (long_read && r.mean_quality!=255 && r.length) {
                    int side=contexts[0]>=0 && r.context!=contexts[0];
                    contexts[side]=r.context;
                    strands[side].add(r.mean_quality);
                }
            }
            for (int s=0;s<2;++s) if (contexts[s]>=0) qualities[contexts[s]*L+l].add_locus(strands[s]);
        }
        model.runs=run_tables(hist,bam.platform);
        if (long_read) model.run_quality=fit_run_quality(qualities,L);
        if (detailed_context) {
            model.detailed_runs.resize(detailed.size());
            for (int c=0;c<16*C;++c) for (int l=0;l<L;++l) for (int q=0;q<Q;++q) {
                int row=run_row(c,l,q), coarse=run_row(c&63,l,q);
                double n=std::accumulate(detailed.begin()+row,detailed.begin()+row+D,0.);
                for (int d=0;d<D;++d)
                    model.detailed_runs[row+d]=(detailed[row+d]+60*model.runs[coarse+d])/(n+60);
            }
        }
        return model;
    };
    auto first=fit(-1,false);
    for (auto& sample:samples) for (auto& site:sample.sites) {
        if (site.excluded) continue;
        int l=site.length;
        int range=long_read && l>=9?std::min(7,2+l/4):3;
        double threshold=long_read?std::clamp(6.7-0.37*(l-3),1.8,6.5):5.8;
        for (int d=-range;d<=range && !site.excluded;++d) {
            if (d==0 || l+d<0) continue;
            double het=0,hom=0;
            for (auto r:site.reads) {
                RunReading o{r.length,r.context,r.q,r.mean_quality};
                double ratio=std::clamp(first.probability(l+d,o)/first.probability(l,o),0.001,1000.);
                hom+=std::log(ratio);het+=std::log(0.5+0.5*ratio);
            }
            site.excluded=std::max(het,hom)>threshold;
        }
        if (long_read && l>=7 && !site.excluded) sampled_runs[site.start]=mix32(site.start)&1;
    }
    all_runs=fit(-1,long_read);
    // Individual long reference tracts can dominate a sparse context table.
    // When evaluating a tract used for learning, use the disjoint half of
    // the long-tract observations and all of the common short tracts.
    if (sampled_runs.size()>=120) {
        for (int fold=0;fold<2;++fold) held_out[fold]=fit(fold,true);
    } else sampled_runs.clear();
}
