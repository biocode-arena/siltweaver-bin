#pragma once
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sw {
using std::array;
using std::string;
using std::vector;
constexpr int MaxSamples = 16;
constexpr int Dims = 40;
using Signature = array<float, Dims>;
using Samples = array<float, MaxSamples>;

inline double sq(double v) { return v*v; }
inline float square(float v) { return v*v; }

class Mapping {
    const char *data_ = nullptr;
    size_t size_ = 0;
public:
    explicit Mapping(const string &path) {
        int fd = open(path.c_str(), O_RDONLY);
        if (fd < 0) throw std::runtime_error("Cannot open " + path);
        struct stat st{};
        if (fstat(fd, &st) != 0) { close(fd); throw std::runtime_error("Cannot stat " + path); }
        size_ = st.st_size;
        if (size_) {
            void *p = mmap(nullptr, size_, PROT_READ, MAP_PRIVATE, fd, 0);
            if (p == MAP_FAILED) { close(fd); throw std::runtime_error("Cannot map " + path); }
            data_ = static_cast<const char *>(p);
        }
        close(fd);
    }
    Mapping(const Mapping &) = delete;
    Mapping &operator=(const Mapping &) = delete;
    ~Mapping() { release(); }
    void release() {
        if(data_) munmap(const_cast<char *>(data_),size_);
        data_=nullptr;size_=0;
    }
    void discard(size_t first,size_t end) const {
        if(size_<(128ul<<20) || end<=first) return;
        static const size_t page=std::max<long>(1,sysconf(_SC_PAGESIZE));
        first-=first%page;end-=end%page;
        if(end>first)madvise(const_cast<char *>(data_)+first,end-first,MADV_DONTNEED);
    }
    const char *data() const { return data_; }
    size_t size() const { return size_; }
};

struct Contig {
    string name;
    size_t first = 0, end = 0;
    int len = 0, usable = 0;
    Samples depth{}, variance{};
    Signature x{};
    float gc=.5f;
    bool has_depth = false;
};

struct Assembly {
    Mapping fasta;
    vector<Contig> ctg;
    std::unordered_map<std::string_view,int> index;
    int ns = 0;
    int64_t bp = 0;
    explicit Assembly(const string &fa_path, const string &dt_path) : fasta(fa_path) {
        if(!fasta.size()) return;
        const char *base = fasta.data(), *stop = base + fasta.size();
        const char *p = base;
        size_t cleared=0;
        while (p < stop) {
            const char *header = static_cast<const char *>(memchr(p,'>',stop-p));
            if (!header) break;
            const char *line_end = static_cast<const char *>(memchr(header,'\n',stop-header));
            if (!line_end) break;
            const char *name = header+1;
            while (name < line_end && *name <= ' ') ++name;
            const char *name_end = name;
            while (name_end < line_end && *name_end > ' ') ++name_end;
            p = static_cast<const char *>(memchr(line_end+1,'>',stop-line_end-1));
            if (!p) p = stop;
            if (name == name_end || p == line_end+1) continue;
            Contig c;
            c.name = std::string_view(name,name_end-name);
            c.first = line_end+1-base;
            c.end = p-base;
            for(size_t j=c.first;j<c.end;++j) c.len+=static_cast<unsigned char>(base[j])>' ';
            bp+=c.len;
            ctg.push_back(std::move(c));
            if(size_t(p-base)-cleared>=(64ul<<20)) {
                fasta.discard(cleared,p-base);cleared=p-base;
            }
        }
        fasta.discard(cleared,fasta.size());
        index.reserve(ctg.size());
        for(int i=0;i<int(ctg.size());++i)index.emplace(ctg[i].name,i);
        std::ifstream f(dt_path);
        if (!f) throw std::runtime_error("Cannot open " + dt_path);
        string line;
        if (std::getline(f,line)) {
            int columns = int(std::count(line.begin(),line.end(),'\t')) + 1;
            ns = std::clamp((columns-3)/2, 1, MaxSamples);
        }
        while (std::getline(f,line)) {
            size_t tab = line.find('\t');
            if (tab == string::npos) continue;
            auto it = index.find(std::string_view(line.data(),tab));
            if (it == index.end()) continue;
            Contig &c = ctg[it->second];
            char *end = nullptr;
            const char *s = line.c_str()+tab+1;
            std::strtol(s,&end,10);
            double total = std::strtod(end,&end);
            bool valid = true;
            for (int j=0;j<ns;++j) {
                s = end;
                double d = std::strtod(s,&end);
                if (s==end) {
                    if (j==0 && ns==1) d = total;
                    else valid = false;
                }
                double var = std::strtod(end,&end);
                valid &= std::isfinite(d);
                c.depth[j] = std::isfinite(d) ? std::max(0.,d) : 0;
                c.variance[j] = std::isfinite(var) ? std::max(0.,var) : 0;
            }
            c.has_depth = valid;
        }

    }
};

inline array<uint8_t,256> nucleotide_codes() {
    array<uint8_t,256> codes;
    codes.fill(4);
    for(int i=0;i<4;++i) codes[uint8_t("ACGT"[i])]=codes[uint8_t("acgt"[i])]=i;
    return codes;
}
inline const auto codes = nucleotide_codes();

inline vector<uint8_t> nucleotides(const Assembly &a, int id) {
    const auto &c=a.ctg[id];
    vector<uint8_t> seq;
    seq.reserve(c.len);
    for (size_t j=c.first;j<c.end;++j) {
        auto b=uint8_t(a.fasta.data()[j]);
        if (b>' ') seq.push_back(codes[b]);
    }
    return seq;
}

inline vector<uint8_t> nucleotide_window(const Assembly &a,int id,int offset,int length) {
    const auto &c=a.ctg[id];
    size_t bytes=c.end-c.first;
    size_t start=c.first+uint64_t(offset)*bytes/std::max(c.len,1);
    vector<uint8_t> w;
    w.reserve(length);
    for(size_t j=start;j<c.end && int(w.size())<length;++j) {
        auto b=uint8_t(a.fasta.data()[j]);
        if(b>' ')w.push_back(codes[b]);
    }
    if(int(w.size())<length) {
        // At the very end of an irregularly wrapped record, take its
        // last complete window.
        w.clear();
        for(size_t j=c.end;j>c.first && int(w.size())<length;) {
            auto b=uint8_t(a.fasta.data()[--j]);
            if(b>' ')w.push_back(codes[b]);
        }
        std::reverse(w.begin(),w.end());
    }
    return w;
}

template<class Id,class Fn> inline void record_batches(const Assembly &a,int n,Id record_of,Fn visit) {
    vector<int> cuts{0};
    for(int i=1;i<n;++i)
        if(a.ctg[record_of(i)].first-a.ctg[record_of(cuts.back())].first>=(48ul<<20)) cuts.push_back(i);
    cuts.push_back(n);
    #pragma omp parallel
    {
        for(int part=0;part+1<int(cuts.size());++part) {
            #pragma omp for schedule(dynamic,8)
            for(int i=cuts[part];i<cuts[part+1];++i) visit(i);
            #pragma omp single
            if(cuts[part]<cuts[part+1])
                a.fasta.discard(a.ctg[record_of(cuts[part])].first,a.ctg[record_of(cuts[part+1]-1)].end);
        }
    }
}

template<class Fn> inline void fasta_batches(const Assembly &a,Fn visit) {
    record_batches(a,a.ctg.size(),[](int i){return i;},visit);
}

inline uint64_t mix64(uint64_t x) {
    x ^= x>>30; x*=UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x>>27; x*=UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}

inline int reverse_word(int x,int k) {
    int r=0;
    for(int i=0;i<k;++i) {r=4*r+3-(x&3);x>>=2;}
    return r;
}
} // namespace sw
