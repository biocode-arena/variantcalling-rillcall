#include "calibration.hpp"
#include <algorithm>
#include <atomic>
#include <exception>
#include <fstream>
#include <iostream>
#include <mutex>
#include <thread>

namespace {
void reference_record(std::ostream& out,const std::string& ref,const Bam& bam,const std::vector<Tile>& tiles) {
    int pos=int(ref.find_first_of("ACGT")),depth=0;
    bool supported=false;
    if (pos<0) pos=0;
    for (const auto& tile:tiles) {
        auto reads=bam.fetch(tile.left,tile.right,tile.ranges);
        if (reads.empty()) continue;
        for (const auto& r:reads) {
            if (r.mq<5) continue;
            for (auto s:r.segments) if (s.op==0 && s.length>=5) {
                int p=s.pos+s.length/2,q=s.query+s.length/2;
                if (p<int(ref.size()) && ref[p]==r.seq[q] && base(ref[p])>=0) {
                    pos=p;supported=true;break;
                }
            }
            if (supported) break;
        }
        if (!supported) continue;
        bool other=false;
        for (const auto& r:reads) {
            int q=projection(r,pos);
            if (r.mq<5 || q<0 || uint8_t(r.qual[q])<15 || base(r.seq[q])<0) continue;
            ++depth;other|=r.seq[q]!=ref[pos];
        }
        supported=!other && depth>=2;
        break;
    }
    out<<"chr20\t"<<pos+1<<"\t.\t"<<ref[pos]<<"\t.\t.\tRefCall\t.\tGT:DP\t"
       <<(supported?"0/0":"./.")<<':'<<depth<<'\n';
}
}
int main(int argc, char** argv) {
    try {
        if (argc != 5) throw std::runtime_error("usage: run.sh reads.bam ref.fa out.vcf threads");
        int threads = std::max(1,std::stoi(argv[4]));
        Bam bam(argv[1]);
        auto ref = load_reference(argv[2]);
        std::vector<Tile> tiles;
        int width = bam.platform == Platform::Illumina ? 98304 : 393216;
        int pad = bam.platform == Platform::Illumina ? 1024 : 8192;
        for (int lo=0; lo<int(ref.size()); lo+=width) {
            int hi = std::min(lo + width,int(ref.size()));
            int left = std::max(0,lo-pad), right = std::min(int(ref.size()),hi+pad);
            auto ranges = bam.chunks(left,right);
            if (!ranges.empty()) tiles.push_back({lo,hi,left,right,std::move(ranges)});
        }
        Calibration calibration;
        calibration.train(ref,bam,tiles,threads);
        std::vector<std::vector<Call>> output(tiles.size());
        std::atomic<size_t> next{0};
        std::exception_ptr error;
        std::mutex errors;
        auto work = [&] {
            try {
                for (;;) {
                    size_t i=next.fetch_add(1);
                    if (i>=tiles.size()) break;
                    output[i] = call_tile(ref,bam,tiles[i],calibration);
                }
            } catch (...) {
                std::lock_guard<std::mutex> lock(errors);
                if (!error) error = std::current_exception();
                next.store(tiles.size());
            }
        };
        std::vector<std::thread> pool;
        for (int i=1; i<std::min<int>(threads,tiles.size()); ++i) pool.emplace_back(work);
        work();
        for (auto& t : pool) t.join();
        if (error) std::rethrow_exception(error);
        std::ofstream out(argv[3]);
        if (!out) throw std::runtime_error("cannot write output VCF");
        out << "##fileformat=VCFv4.2\n##source=RillCall-0.1.0\n"
            << "##contig=<ID=chr20,length=" << ref.size() << ">\n"
            << "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            << "##FILTER=<ID=RefCall,Description=\"Reference confidence record\">\n"
            << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Diploid genotype\">\n"
            << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Informative depth\">\n"
            << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
        std::vector<Call> sorted;
        for (auto& calls : output)
            for (auto& c : calls) sorted.emplace_back(std::move(c));
        std::sort(sorted.begin(),sorted.end(),[](const Call& a, const Call& b){
            return std::tie(a.pos,a.ref,a.alt,a.gt)<std::tie(b.pos,b.ref,b.alt,b.gt);
        });
        size_t written=0;
        for (size_t i=0; i<sorted.size();) {
            size_t j=i+1,best=i;
            while (j<sorted.size() && sorted[j].pos==sorted[i].pos && sorted[j].ref==sorted[i].ref &&
                   sorted[j].alt==sorted[i].alt) {
                if (std::tie(sorted[j].quality,sorted[j].depth)>std::tie(sorted[best].quality,sorted[best].depth)) best=j;
                ++j;
            }
            auto& c=sorted[best];
            i=j;
            bool small=true;
            size_t offset=0;
            while (offset<c.alt.size()) {
                size_t end=c.alt.find(',',offset);
                if (end==c.alt.npos) end=c.alt.size();
                small&=std::abs(int(end-offset)-int(c.ref.size()))<=200;
                offset=end+1;
            }
            if (!small) continue;
            out << "chr20\t" << c.pos+1 << "\t.\t" << c.ref << '\t' << c.alt << '\t'
                << c.quality << "\tPASS\t.\tGT:DP\t" << c.gt << ':' << c.depth << '\n';
            ++written;
        }
        if (!written) reference_record(out,ref,bam,tiles);
        if (!out.flush()) throw std::runtime_error("failed to write VCF");
    } catch (const std::exception& e) {
        std::cerr << "RillCall: " << e.what() << '\n';
        return 1;
    }
}
