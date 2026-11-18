#pragma once
#include "data.hpp"
#include <dlfcn.h>
#include <memory>
#include <omp.h>
#include <tuple>

namespace sw {
struct Contact {
    int a,b;                 // End numbers: left = 2*i, right = 2*i+1.
    int overlap=0;
    float pairs=0, indirect=0;
    float trust=0;
};

inline void combine_contacts(vector<Contact> &v) {
    std::sort(v.begin(),v.end(),[](const Contact &a,const Contact &b) {
        return std::tie(a.a,a.b)<std::tie(b.a,b.b);
    });
    size_t out=0;
    for(const auto &e:v) {
        if(out && v[out-1].a==e.a && v[out-1].b==e.b) {
            auto &p=v[out-1];
            p.overlap=std::max(e.overlap,p.overlap);
            p.pairs+=e.pairs; p.indirect+=e.indirect;
        } else v[out++]=e;
    }
    v.resize(out);
}

inline vector<Contact> terminal_contacts(const Assembly &a) {
    constexpr int cap=256, anchor=21;
    constexpr uint64_t mask=(uint64_t(1)<<(2*anchor))-1;
    struct End {
        array<uint8_t,cap/2> packed{};
        void put(int pos,unsigned base) {
            if(pos&1)packed[pos>>1]|=base<<4;
            else packed[pos>>1]=base;
        }
        unsigned operator[](int pos) const {
            return (packed[pos>>1]>>((pos&1)*4))&7;
        }
    };
    int ne=2*a.ctg.size();
    vector<End> ends(ne);
    vector<int> lengths(ne);
    fasta_batches(a,[&](int i) {
        auto &c=a.ctg[i];
        int len=std::min(cap,c.len),left=0,right=0;
        for(size_t j=c.first;left<len;++j) {
            uint8_t b=a.fasta.data()[j];
            if(b>' ') ends[2*i].put(left++,codes[b]);
        }
        for(size_t j=c.end;right<len;) {
            uint8_t b=a.fasta.data()[--j];
            if(b>' ') {int nt=codes[b];ends[2*i+1].put(right++,nt==4?4:3-nt);}
        }
        lengths[2*i]=lengths[2*i+1]=len;
    });
    struct Slot { uint64_t key=UINT64_MAX; int head=-1,count=0; };
    size_t size=1; while(size<size_t(ne)*2+1) size*=2;
    vector<Slot> table(size);
    vector<int> next(ne,-1);
    auto locate=[&](uint64_t key) {
        size_t at=mix64(key)&(size-1);
        while(table[at].key!=UINT64_MAX && table[at].key!=key) at=(at+1)&(size-1);
        return at;
    };
    for(int i=0;i<ne;++i) {
        if(lengths[i]<anchor) continue;
        int freq[4]{};
        uint64_t key=0;
        bool valid=true;
        for(int j=anchor-1;j>=0;--j) {
            unsigned int b=ends[i][j];
            if(b>=4) {valid=false;break;}
            ++freq[b]; key=(key<<2)|(3-b);
        }
        if(!valid || *std::max_element(freq,freq+4)>16) continue;
        auto &slot=table[locate(key)];
        slot.key=key; ++slot.count;
        next[i]=slot.head;slot.head=i;
    }
    vector<vector<Contact>> parts(omp_get_max_threads());
    #pragma omp parallel for schedule(static)
    for(int i=0;i<ne;++i) {
        uint64_t key=0;int run=0;
        for(int j=0;j<lengths[i];++j) {
            if(ends[i][j]>=4) {run=0;continue;}
            key=((key<<2)|ends[i][j])&mask;
            if(++run<anchor) continue;
            const auto &slot=table[locate(key)];
            if(slot.count>24 || slot.head<0) continue;
            int ov=j+1;
            for(int q=slot.head;q>=0;q=next[q]) {
                if(q<=i || (q>>1)==(i>>1) || lengths[q]<ov) continue;
                int k=anchor;
                for(;k<ov;++k)
                    if(ends[i][ov-1-k]>=4 || ends[i][ov-1-k]+ends[q][k]!=3) break;
                if(k==ov) parts[omp_get_thread_num()].push_back({i,q,ov});
            }
        }
    }
    vector<Contact> result;
    for(auto &p:parts) result.insert(result.end(),p.begin(),p.end());
    combine_contacts(result);
    return result;
}

// The zlib shared runtime is optional. These are the public stream ABI fields
// used by inflate. Keeping the interface here avoids a build-time header dependency.
struct InflateStream {
    const uint8_t *next_in=nullptr;
    unsigned avail_in=0;
    unsigned long total_in=0;
    uint8_t *next_out=nullptr;
    unsigned avail_out=0;
    unsigned long total_out=0;
    const char *message=nullptr;
    void *state=nullptr;
    void *(*alloc)(void *,unsigned,unsigned)=nullptr;
    void (*free_mem)(void *,void *)=nullptr;
    void *opaque=nullptr;
    int data_type=0;
    unsigned long checksum=0,reserved=0;
};
class InflateApi {
    void *lib=nullptr;
public:
    int (*init)(InflateStream *,int,const char *,int)=nullptr;
    int (*reset)(InflateStream *)=nullptr;
    int (*inflate)(InflateStream *,int)=nullptr;
    int (*end)(InflateStream *)=nullptr;
    const char *(*version)()=nullptr;
    InflateApi() {
        lib=dlopen("libz.so.1",RTLD_LAZY|RTLD_LOCAL);
        if(!lib) return;
        init=reinterpret_cast<decltype(init)>(dlsym(lib,"inflateInit2_"));
        reset=reinterpret_cast<decltype(reset)>(dlsym(lib,"inflateReset"));
        inflate=reinterpret_cast<decltype(inflate)>(dlsym(lib,"inflate"));
        end=reinterpret_cast<decltype(end)>(dlsym(lib,"inflateEnd"));
        version=reinterpret_cast<decltype(version)>(dlsym(lib,"zlibVersion"));
    }
    bool available() const { return init && reset && inflate && end && version; }
    ~InflateApi(){ if(lib) dlclose(lib); }
};
template<class T> inline T little(const uint8_t *p) {
    T v;
    std::memcpy(&v,p,sizeof v);
    return v; // fixed benchmark CPU uses little-endian integers
}
class Bgzf {
    const InflateApi &api;
    int fd;
    InflateStream stream{};
    array<uint8_t,131072> cache;
    array<uint8_t,65536> out;
    int64_t cached=-1, block=-1, following=0;
    int have=0, pos=0, filled=0;
    bool ready=false;
    bool ensure(int64_t at,int n) {
        if(cached>=0 && at>=cached && at+n<=cached+have) return true;
        ssize_t z=pread(fd,cache.data(),cache.size(),at);
        if(z<0) return false;
        cached=at;have=z;
        return have>=n;
    }
    bool load(int64_t at) {
        if(!ready || !ensure(at,18)) return false;
        auto p=cache.data()+(at-cached);
        if(p[0]!=31 || p[1]!=139 || !(p[3]&4)) return false;
        int head=12+little<uint16_t>(p+10);
        if(head>65528 || !ensure(at,head)) return false;
        p=cache.data()+(at-cached);
        int bytes=0;
        for(int j=12;j+4<=head;) {
            int n=little<uint16_t>(p+j+2);
            if(j+4+n>head) return false;
            if(p[j]=='B' && p[j+1]=='C' && n==2) bytes=little<uint16_t>(p+j+4)+1;
            j+=4+n;
        }
        if(bytes<head+8 || !ensure(at,bytes)) return false;
        p=cache.data()+(at-cached);
        if(api.reset(&stream)!=0) return false;
        stream.next_in=p; stream.avail_in=bytes;
        stream.next_out=out.data(); stream.avail_out=out.size();
        if(api.inflate(&stream,4)!=1) return false;
        block=at;following=at+bytes;pos=0;filled=stream.total_out;
        return filled>0;
    }
public:
    Bgzf(const InflateApi &lib,int file) : api(lib),fd(file) {
        ready=api.init(&stream,31,api.version(),sizeof(stream))==0;
    }
    ~Bgzf(){ if(ready) api.end(&stream); }
    bool seek(uint64_t virt) {
        if(block!=int64_t(virt>>16) && !load(virt>>16)) return false;
        pos=virt&65535;
        return pos<=filled;
    }
    bool read(void *dst,size_t n) {
        auto *p=static_cast<uint8_t *>(dst);
        while(n) {
            if(pos>=filled && !load(following)) return false;
            size_t take=std::min<size_t>(n,filled-pos);
            if(p) {std::memcpy(p,out.data()+pos,take);p+=take;}
            n-=take;pos+=take;
        }
        return true;
    }
};
struct Aln {
    int ref,pos,mate,mpos,len,tlen,flag,mq;
};
inline bool alignment(Bgzf &r,Aln &a) {
    uint8_t b[32]; int32_t size;
    if(!r.read(&size,4) || size<32 || size>(1<<28) || !r.read(b,32)) return false;
    a.ref=little<int32_t>(b);a.pos=little<int32_t>(b+4);
    a.mq=b[9];a.flag=little<uint16_t>(b+14);
    a.len=little<int32_t>(b+16);a.mate=little<int32_t>(b+20);
    a.mpos=little<int32_t>(b+24);a.tlen=little<int32_t>(b+28);
    return r.read(nullptr,size-32);
}

struct Target { int id=-1,len=0; uint64_t begin=0,right=0; };
inline vector<Target> targets(const Assembly &a,Bgzf &bam,const string &idx) {
    char magic[4];
    int32_t text_len=0,refs=0;
    if(!bam.seek(0) || !bam.read(magic,4) || std::memcmp(magic,"BAM\1",4) ||
       !bam.read(&text_len,4) || text_len<0 || !bam.read(nullptr,text_len) ||
       !bam.read(&refs,4) || refs<0 || refs>50000000) return {};
    vector<Target> t(refs);
    for(auto &v:t) {
        int32_t k,ln;
        if(!bam.read(&k,4) || k<1 || k>(1<<20)) return {};
        string name(k,'\0');
        if(!bam.read(name.data(),k) || !bam.read(&ln,4)) return {};
        name.resize(k-1); auto it=a.index.find(name);
        if(it!=a.index.end()) v.id=it->second;
        v.len=ln;
    }
    Mapping map(idx);
    if(map.size()<8)return {};
    const auto *p=reinterpret_cast<const uint8_t *>(map.data()),*stop=p+map.size();
    if(stop-p<8 || std::memcmp(p,"BAI\1",4) || little<int32_t>(p+4)!=refs) return {};
    p+=8;
    for(auto &v:t) {
        if(stop-p<4) return {};
        int nb=little<int32_t>(p);p+=4;
        if(nb<0)return {};
        uint64_t first=UINT64_MAX;
        for(int j=0;j<nb;++j) {
            if(stop-p<8) return {};
            int bin=little<uint32_t>(p),nc=little<int32_t>(p+4);p+=8;
            if(nc<0 || stop-p<int64_t(nc)*16) return {};
            if(nc && bin<37449) first=std::min(first,little<uint64_t>(p));
            p+=int64_t(nc)*16;
        }
        if(stop-p<4) return {};
        int nl=little<int32_t>(p);p+=4;
        if(nl<0 || stop-p<int64_t(nl)*8) return {};
        if(first!=UINT64_MAX) v.begin=first;
        // Allow for long inserts when choosing a legal alignment start in the
        // 16-kb BAI linear index. The exact terminal window is applied below.
        int right=std::min(nl-1,std::max(0,v.len-4096)>>14);
        if(right>=0) v.right=little<uint64_t>(p+8*right);
        if(!v.right) v.right=v.begin;
        p+=int64_t(nl)*8;
    }
    return t;
}

inline void bam_contacts(const Assembly &a,const string &manifest,vector<Contact> &edges) {
    if(manifest=="-") return;
    std::ifstream m(manifest);
    if(!m) return;
    vector<std::filesystem::path> paths;
    string line;
    while(std::getline(m,line)) {
        auto lo=line.find_first_not_of(" \t\r"),hi=line.find_last_not_of(" \t\r");
        if(lo==string::npos) continue;
        line=line.substr(lo,hi-lo+1);
        if(line=="-") return;
        paths.push_back(std::filesystem::path(manifest).parent_path()/line);
    }
    if(paths.empty()) return;
    InflateApi api;
    if(!api.available()) {
        std::cerr<<"SiltWeaver: zlib runtime unavailable for BAM contacts\n";
        return;
    }
    const int n=a.ctg.size(), ns=std::min<int>(paths.size(),MaxSamples);
    vector<unsigned> use(n),supplement(n);
    vector<uint8_t> overlap_degree(2*n);
    for(const auto &e:edges)if(e.overlap>=35) {
        if(overlap_degree[e.a]<2)++overlap_degree[e.a];
        if(overlap_degree[e.b]<2)++overlap_degree[e.b];
    }
    for(int i=0;i<n;++i) {
        const auto &c=a.ctg[i];
        array<int,MaxSamples> order;
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.begin()+ns,[&](int s,int t){return c.depth[s]>c.depth[t];});
        int open_ends=(overlap_degree[2*i]!=1)+(overlap_degree[2*i+1]!=1);
        float target=open_ends==2?39.f:(open_ends==1?29.f:17.f);
        double depth=0;
        for(int j=0;j<ns;++j) {
            int s=order[j];
            if(j && (depth>=target || c.depth[s]<.15)) break;
            if(depth>=17.f)supplement[i]|=1u<<s;
            use[i]|=1u<<s; depth+=c.depth[s];
        }
    }
    for(int s=0;s<ns;++s) {
        string bam=paths[s].string(),idx=bam+".bai";
        if(access(idx.c_str(),R_OK)) {
            auto alternate=paths[s];alternate.replace_extension(".bai");
            idx=alternate.string();
            if(access(idx.c_str(),R_OK)) continue;
        }
        int fd=open(bam.c_str(),O_RDONLY);
        if(fd<0) continue;
        Bgzf header(api,fd);
        auto t=targets(a,header,idx);
        if(t.empty()){close(fd);continue;}
        // Estimate the library's insert distribution from primary alignments.
        vector<int> inserts,reads;
        for(int j=0;j<std::min<int>(48,t.size());++j) {
            int i=int64_t(j)*t.size()/std::min<int>(48,t.size());
            if(!t[i].begin || !header.seek(t[i].begin)) continue;
            for(int k=0;k<36;++k) {
                Aln b;
                if(!alignment(header,b) || b.ref!=i) break;
                if((b.flag&1) && !(b.flag&0xD0C) && b.ref==b.mate && b.tlen>0 && b.tlen<30000) {
                    inserts.push_back(b.tlen);reads.push_back(b.len);
                }
            }
        }
        if(inserts.empty()){close(fd);continue;}
        std::sort(inserts.begin(),inserts.end());std::sort(reads.begin(),reads.end());
        int rl=reads[reads.size()/2];
        int reach=std::clamp(inserts[int(.98*(inserts.size()-1))]+rl,350,1800);
        vector<vector<Contact>> parts(omp_get_max_threads());
        #pragma omp parallel
        {
            Bgzf reader(api,fd);
            struct Hit {int a,b,pos;float paired,indirect;};
            vector<Hit> hits;
            #pragma omp for schedule(dynamic,64)
            for(int z=0;z<int(t.size());++z) {
                auto v=t[z];
                if(v.id<0 || !v.begin || !(use[v.id]&(1u<<s))) continue;
                hits.clear();
                bool extra=supplement[v.id]&(1u<<s);
                bool left=!extra || overlap_degree[2*v.id]!=1,right=!extra || overlap_degree[2*v.id+1]!=1;
                auto scan=[&](uint64_t start,int lo,int hi) {
                    if(!reader.seek(start)) return;
                    for(int nr=0;nr<160000;++nr) {
                        Aln b;
                        if(!alignment(reader,b) || b.ref!=z || b.pos>=hi) break;
                        if(b.pos<lo || !(b.flag&1) || (b.flag&0xF0C) || b.mq<10 ||
                           b.mate<0 || b.mate>=int(t.size()) || b.mate==z || b.mpos<0) continue;
                        auto u=t[b.mate];
                        if(u.id<0 || u.id==v.id) continue;
                        int side=(b.flag&16) ? 0:1, side2=(b.flag&32) ? 0:1;
                        int d1=side ? std::max(0,v.len-b.pos-b.len) : b.pos;
                        int d2=side2 ? std::max(0,u.len-b.mpos-rl) : b.mpos;
                        if(d1>reach || !(side?right:left))continue;
                        int e1=2*v.id+side,e2=2*u.id+side2;
                        bool opposite=(use[u.id]&(1u<<s)) &&
                            (!(supplement[u.id]&(1u<<s)) || overlap_degree[e2]!=1);
                        float mult=opposite ? .5f:1.f;
                        if(b.mq<20) mult*=.55f;
                        if(d1+d2<reach) hits.push_back({e1,e2,b.pos,mult,0});
                        else if(b.mq>=25) hits.push_back({e1,e2,b.pos,0,mult});
                    }
                };
                if(!right) scan(v.begin,0,reach+1);
                else if(!left) scan(v.right,std::max(0,v.len-reach-rl),v.len);
                else if(v.len<=2*reach+rl || v.right==v.begin) scan(v.begin,0,v.len);
                else {
                    scan(v.begin,0,reach+1);
                    scan(v.right,std::max(0,v.len-reach-rl),v.len);
                }
                if(hits.empty()) continue;
                std::sort(hits.begin(),hits.end(),[](const Hit &x,const Hit &y){
                    return std::tie(x.a,x.b,x.pos)<std::tie(y.a,y.b,y.pos);
                });
                for(size_t i=0;i<hits.size();) {
                    size_t j=i;float paired=0,indirect=0;int last=-1;
                    while(j<hits.size() && hits[j].a==hits[i].a && hits[j].b==hits[i].b) {
                        if(hits[j].pos!=last) {paired+=hits[j].paired;indirect+=hits[j].indirect;last=hits[j].pos;}
                        ++j;
                    }
                    int e1=hits[i].a,e2=hits[i].b;
                    if(e1>e2) std::swap(e1,e2);
                    parts[omp_get_thread_num()].push_back({e1,e2,0,paired,indirect});
                    i=j;
                }
            }
        }
        for(auto &p:parts) edges.insert(edges.end(),p.begin(),p.end());
        close(fd);
    }
    combine_contacts(edges);
}
} // namespace sw
