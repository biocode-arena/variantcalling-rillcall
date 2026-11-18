#pragma once
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

enum class Platform { Illumina, HiFi, Nanopore };

struct Segment {
    int pos, query, length, op;
};
struct Read {
    uint64_t molecule;
    int start, end, aligned_start, aligned_end;
    int mq, flags;
    double cleanliness = 1, origin_risk = 0;
    std::string seq, qual;
    std::vector<Segment> segments;
};
struct Chunk { uint64_t begin, end; };

class Bam {
    struct Mapping;
    std::unique_ptr<Mapping> data;
    std::unordered_map<int, std::vector<Chunk>> bins;
    std::vector<uint64_t> linear;
    int target = -1;
public:
    Platform platform = Platform::Illumina;
    explicit Bam(const std::string& path);
    ~Bam();
    std::vector<Chunk> chunks(int left, int right) const;
    std::vector<Read> fetch(int left, int right, const std::vector<Chunk>& ranges) const;
};

std::string load_reference(const std::string& filename);
