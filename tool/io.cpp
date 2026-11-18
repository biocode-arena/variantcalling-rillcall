#include "io.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

// The zlib runtime is also used by Python. Declare the public stream ABI
// here so the offline build does not need a zlib development package.
extern "C" {
struct ZStream {
    unsigned char* next_in;
    unsigned int avail_in;
    unsigned long total_in;
    unsigned char* next_out;
    unsigned int avail_out;
    unsigned long total_out;
    char* msg;
    void* state;
    void* (*zalloc)(void*, unsigned, unsigned);
    void (*zfree)(void*, void*);
    void* opaque;
    int data_type;
    unsigned long adler, reserved;
};
const char* zlibVersion();
int inflateInit2_(ZStream*, int, const char*, int);
int inflateReset(ZStream*);
int inflate(ZStream*, int);
int inflateEnd(ZStream*);
}
namespace {
template<class T> T word(const uint8_t* p) {
    T v;
    std::memcpy(&v, p, sizeof v);
    return v;
}
class Bgzf {
    const uint8_t* file;
    size_t size, at = 0, next = 0, used = 0, cursor = 0;
    std::array<uint8_t,65536> decoded;
    ZStream z{};
    void block(size_t offset) {
        if (offset + 18 > size) throw std::runtime_error("truncated BGZF header");
        auto p = file + offset;
        size_t header = 12 + word<uint16_t>(p + 10);
        if (header>size-offset) throw std::runtime_error("truncated BGZF extra fields");
        size_t length=0;
        for (size_t j=12;j+6<=header;) {
            size_t n=word<uint16_t>(p+j+2);
            if (p[j]=='B' && p[j+1]=='C' && n==2) {length=1U+word<uint16_t>(p+j+4);break;}
            j+=4+n;
        }
        if (length < header + 8 || offset + length > size || p[0] != 31 || p[1] != 139)
            throw std::runtime_error("invalid BGZF block");
        used = word<uint32_t>(p + length - 4);
        if (used > decoded.size()) throw std::runtime_error("oversize BGZF block");
        inflateReset(&z);
        z.next_in = const_cast<uint8_t*>(p + header);
        z.avail_in = length - header - 8;
        z.next_out = decoded.data();
        z.avail_out = decoded.size();
        if (inflate(&z, 4) != 1 || z.total_out != used)
            throw std::runtime_error("invalid BGZF payload");
        cursor = 0;
        at = offset;
        next = at + length;
    }
public:
    Bgzf(const uint8_t* ptr, size_t length): file(ptr), size(length) {
        if (inflateInit2_(&z, -15, zlibVersion(), sizeof z))
            throw std::runtime_error("zlib initialization failed");
    }
    ~Bgzf() { inflateEnd(&z); }
    void seek(uint64_t offset) {
        block(offset >> 16);
        cursor = offset & 65535;
        if (cursor > used) throw std::runtime_error("invalid BGZF virtual offset");
    }
    uint64_t tell() const {
        return cursor >= used ? (uint64_t(next) << 16) : (uint64_t(at) << 16) + cursor;
    }
    size_t compressed_end() const {return next;}
    void read(void* buffer, size_t n) {
        uint8_t* dest = static_cast<uint8_t*>(buffer);
        while (n) {
            if (cursor >= used) {
                block(next);
                if (!used) throw std::runtime_error("unexpected end of BAM");
            }
            size_t m = std::min(n, used - cursor);
            std::memcpy(dest, decoded.data() + cursor, m);
            dest += m; n -= m; cursor += m;
        }
    }
    int32_t integer() { int32_t v; read(&v,4); return v; }
};
template<class T> T get(std::ifstream& f) {
    T v{};
    if (!f.read(reinterpret_cast<char*>(&v),sizeof v)) throw std::runtime_error("invalid BAI index");
    return v;
}
// BAM stores a CIGAR with more than 65535 operations in a CG:B:I tag.
const uint8_t* extended_cigar(const uint8_t* p, const uint8_t* end, int& nops) {
    while (end-p>=3) {
        int tag0=p[0],tag1=p[1],type=p[2];
        p+=3;
        if (type=='Z' || type=='H') {
            auto stop=static_cast<const uint8_t*>(std::memchr(p,0,end-p));
            if (!stop) break;
            p=stop+1;
            continue;
        }
        bool array=type=='B';
        size_t n=1;
        if (array) {
            if (end-p<5) break;
            type=*p++; n=word<uint32_t>(p); p+=4;
        }
        int width=type=='A'||type=='c'||type=='C' ? 1 :
                  type=='s'||type=='S' ? 2 :
                  type=='i'||type=='I'||type=='f' ? 4 : type=='d' ? 8 : 0;
        if (!width || n>size_t(end-p)/width) break;
        if (array && tag0=='C' && tag1=='G' && type=='I') {
            nops=n;
            return p;
        }
        p+=n*width;
    }
    return nullptr;
}
uint64_t read_id(const char* name, int n) {
    uint64_t h = 14695981039346656037ULL;
    for (int i=0; i<n; ++i) h = (h ^ uint8_t(name[i])) * 1099511628211ULL;
    return h;
}
const std::array<uint16_t,256> pair_codes = [] {
    std::array<uint16_t,256> codes{};
    const char* bases = "NACNGNNNTNNNNNNN";
    for (int i=0; i<256; ++i) codes[i] = uint16_t(bases[i >> 4]) | (uint16_t(bases[i & 15]) << 8);
    return codes;
}();
}
struct Bam::Mapping {
    size_t size;
    size_t page_size;
    const uint8_t* bytes;
    explicit Mapping(const std::string& path):page_size(sysconf(_SC_PAGESIZE)) {
        int fd = open(path.c_str(), O_RDONLY);
        struct stat st{};
        if (fd < 0 || fstat(fd,&st)) throw std::runtime_error("cannot open " + path);
        size = st.st_size;
        void* memory = mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,0);
        close(fd);
        if (memory == MAP_FAILED) throw std::runtime_error("cannot map BAM");
        bytes = static_cast<const uint8_t*>(memory);
    }
    void release(size_t first,size_t last) const {
        if (size<=128*1024*1024 || last<=first+196608) return;
        // Other workers may share a BGZF block near either end. Interior
        // pages can leave our resident mapping once the reads are decoded.
        size_t lo=(first+65536+page_size-1)/page_size*page_size;
        size_t hi=(last-65536)/page_size*page_size;
        if (hi>lo) madvise(const_cast<uint8_t*>(bytes)+lo,hi-lo,MADV_DONTNEED);
    }
    ~Mapping() { munmap(const_cast<uint8_t*>(bytes),size); }
};

Bam::Bam(const std::string& path): data(new Mapping(path)) {
    Bgzf in(data->bytes,data->size);
    in.seek(0);
    char magic[4];
    in.read(magic,4);
    if (std::memcmp(magic,"BAM\1",4)) throw std::runtime_error("input is not BAM");
    std::string header(in.integer(),' ');
    in.read(header.data(),header.size());
    std::istringstream lines(header);
    std::string line;
    bool have_platform = false;
    while (!have_platform && std::getline(lines,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.compare(0,4,"@RG\t")) continue;
        std::istringstream fields(line);
        std::string field;
        while (std::getline(fields,field,'\t')) {
            if (field.compare(0,3,"PL:")) continue;
            have_platform = true;
            if (field == "PL:PACBIO") platform = Platform::HiFi;
            if (field == "PL:ONT") platform = Platform::Nanopore;
            break;
        }
    }
    int nref = in.integer();
    for (int id=0; id<nref; ++id) {
        std::string name(in.integer(),' ');
        in.read(name.data(),name.size());
        in.integer();
        if (std::string(name.c_str()) == "chr20") target = id;
    }
    if (target < 0) throw std::runtime_error("chr20 absent from BAM");
    std::ifstream index(path + ".bai", std::ios::binary);
    if (!index) {
        auto dot = path.find_last_of('.');
        index.open(path.substr(0,dot) + ".bai",std::ios::binary);
    }
    if (!index.read(magic,4) || std::memcmp(magic,"BAI\1",4) || get<int32_t>(index) <= target)
        throw std::runtime_error("missing or invalid BAM index");
    for (int id=0; id<=target; ++id) {
        int nbin = get<int32_t>(index);
        for (int i=0; i<nbin; ++i) {
            int bin = get<uint32_t>(index), n = get<int32_t>(index);
            if (id != target || bin > 37448) { index.seekg(16LL*n,std::ios::cur); continue; }
            auto& v = bins[bin];
            for (int j=0; j<n; ++j) v.push_back({get<uint64_t>(index),get<uint64_t>(index)});
        }
        int n = get<int32_t>(index);
        if (id != target) index.seekg(8LL*n,std::ios::cur);
        else {
            linear.resize(n);
            if (n) index.read(reinterpret_cast<char*>(linear.data()),8LL*n);
        }
    }
}
Bam::~Bam() = default;
std::vector<Chunk> Bam::chunks(int left, int right) const {
    std::vector<Chunk> ranges;
    if (!linear.empty() && left/16384>=int(linear.size())) return ranges;
    uint64_t floor = left/16384 < int(linear.size()) ? linear[left/16384] : 0;
    int offsets[] = {0,1,9,73,585,4681};
    for (int level=0; level<6; ++level) {
        int shift = 29-3*level;
        for (int b=offsets[level]+(left>>shift); b<=offsets[level]+((right-1)>>shift); ++b) {
            auto it = bins.find(b);
            if (it != bins.end())
                for (Chunk c : it->second)
                    if (c.end > floor) ranges.push_back({std::max(floor,c.begin),c.end});
        }
    }
    std::sort(ranges.begin(),ranges.end(),[](auto a, auto b) {return a.begin < b.begin;});
    size_t count = 0;
    for (Chunk c : ranges) {
        if (count && (c.begin >> 16) <= (ranges[count-1].end >> 16))
            ranges[count-1].end = std::max(ranges[count-1].end,c.end);
        else ranges[count++] = c;
    }
    ranges.resize(count);
    return ranges;
}
std::vector<Read> Bam::fetch(int left, int right, const std::vector<Chunk>& ranges) const {
    std::vector<Read> reads;
    Bgzf in(data->bytes,data->size);
    std::vector<uint8_t> record;
    for (auto range : ranges) {
        in.seek(range.begin);
        while (in.tell() < range.end) {
            int size = in.integer();
            if (size < 32 || size > (1<<28)) throw std::runtime_error("invalid BAM record size");
            record.resize(size);
            in.read(record.data(),record.size());
            const auto* p = record.data();
            int rid = word<int32_t>(p), pos = word<int32_t>(p+4);
            if (rid > target || (rid == target && pos >= right)) {
                data->release(range.begin>>16,in.compressed_end());
                return reads;
            }
            int flags = word<uint16_t>(p+14), mq = p[9];
            if (rid != target || pos < 0 || (flags & (4|256|512|1024))) continue;
            if ((flags & 2048) && (platform==Platform::Illumina || mq<20)) continue;
            int name_len = p[8], nops = word<uint16_t>(p+12), len = word<int32_t>(p+16);
            const auto* cigar = p + 32 + name_len;
            const auto* seq = cigar + 4*nops;
            const auto* qual = seq + (len+1)/2;
            if (!nops || len < 1 || qual + len > p + size) continue;
            if (nops==2 && word<uint32_t>(cigar)==(uint32_t(len)<<4 | 4) &&
                (word<uint32_t>(cigar+4)&15)==3) {
                const auto* extra=extended_cigar(qual+len,p+size,nops);
                if (!extra) continue;
                cigar=extra;
            }
            Read r{};
            r.start = pos; r.mq = mq; r.flags = flags;
            r.molecule = read_id(reinterpret_cast<const char*>(p+32), name_len-1);
            int x=pos, q=0;
            r.segments.reserve(std::min(nops,std::max(64,len/14)));
            for (int j=0; j<nops; ++j) {
                uint32_t c = word<uint32_t>(cigar+4*j);
                int op = c&15, n=c>>4;
                if (op == 4) {
                    if (!q) r.aligned_start = n;
                    q += n;
                } else if (op == 0 || op == 7 || op == 8) {
                    if (!r.segments.empty() && r.segments.back().op==0 &&
                        r.segments.back().query+r.segments.back().length==q) r.segments.back().length+=n;
                    else r.segments.push_back({x,q,n,0});
                    x+=n; q+=n; r.aligned_end=q;
                } else if (op == 1) {
                    r.segments.push_back({x,q,n,op}); q+=n; r.aligned_end=q;
                } else if (op == 2 || op == 3) {
                    r.segments.push_back({x,q,n,op}); x+=n;
                }
            }
            if (x <= left || q != len || r.segments.empty()) continue;
            r.end=x;
            int begin=0, finish=len;
            if (platform!=Platform::Illumina) {
                begin=r.aligned_start & ~1;
                finish=r.aligned_end;
                for (auto& seg:r.segments) seg.query-=begin;
                r.aligned_start-=begin; r.aligned_end-=begin;
            }
            int stored=finish-begin;
            r.seq.resize(stored);
            const auto* packed=seq+begin/2;
            for (int j=0; j<stored/2; ++j) {
                uint16_t bases=pair_codes[packed[j]];
                std::memcpy(r.seq.data()+j*2,&bases,2);
            }
            if (stored&1) r.seq.back()=char(pair_codes[packed[stored/2]] & 255);
            r.qual.assign(reinterpret_cast<const char*>(qual+begin),stored);
            reads.emplace_back(std::move(r));
        }
        data->release(range.begin>>16,in.compressed_end());
    }
    return reads;
}
std::string load_reference(const std::string& filename) {
    std::ifstream in(filename,std::ios::binary);
    if (!in) throw std::runtime_error("cannot open FASTA");
    std::string ref, line;
    std::ifstream index(filename+".fai");
    while (std::getline(index,line)) {
        std::istringstream fields(line);
        std::string name;
        int64_t count,offset,bases,stride;
        if (!(fields>>name>>count>>offset>>bases>>stride) || name!="chr20") continue;
        if (count<1 || count>2147483647 || bases<1 || stride<bases || stride-bases>2 || stride>1000000) break;
        int64_t rows=std::max<int64_t>(1,1048576/stride);
        std::vector<char> block(rows*stride);
        ref.resize(count);
        in.seekg(offset);
        int64_t filled=0;
        while (filled<count) {
            int64_t letters=std::min(count-filled,rows*bases);
            int64_t bytes=letters==count-filled?((letters-1)/bases)*stride+(letters-1)%bases+1:rows*stride;
            if (!in.read(block.data(),bytes)) break;
            for (int64_t at=0;at<bytes;at+=stride) {
                int64_t n=std::min(bases,bytes-at);
                for (int64_t i=0;i<n;++i) ref[filled+i]=block[at+i]&~32;
                filled+=n;
            }
        }
        if (filled==count) return ref;
        in.clear();in.seekg(0);ref.clear();break;
    }
    ref.reserve(65000000);
    bool active = false;
    while (std::getline(in,line)) {
        if (!line.empty() && line[0] == '>') {
            if (active) break;
            active = line.substr(1,line.find_first_of(" \t\r")-1) == "chr20";
        } else if (active) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            ref += line;
        }
    }
    if (ref.empty()) throw std::runtime_error("chr20 absent from FASTA");
    for (char& c: ref) c &= ~32;
    return ref;
}
