#pragma once
#include "data.hpp"
#include <omp.h>

namespace sw {
inline array<int,64> amino_table() {
    // Standard translation in T,C,A,G order.
    constexpr char table[]="FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR"
                           "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG";
    constexpr int order[]={2,1,3,0};
    array<int,64> aa{};
    for(int t=0;t<64;++t) {
        char a=table[16*order[t>>4]+4*order[(t>>2)&3]+order[t&3]];
        aa[t]=a=='*' ? 31:a-'A';
    }
    return aa;
}
inline const auto protein_code=amino_table();
inline array<int,32> reduced_alphabet() {
    array<int,32> code{};
    const char *groups[]={"A","C","DE","FY","G","H","ILMV","KR","NQ","P","ST","W"};
    for(int j=0;j<12;++j)for(const char *p=groups[j];*p;++p)code[*p-'A']=j;
    return code;
}
inline const auto reduced_code=reduced_alphabet();
struct LocusMatch {int a,b;float weight;};
struct Landmarks {
    static constexpr int Shards=64;
    using Bucket=array<vector<uint64_t>,Shards>;
    vector<Bucket> chunks;
    vector<int> start,owner;
    vector<LocusMatch> matches;
    int bits=1, ntmask=127, aasmask=31, groupmask=63;
    uint64_t mask=1;
    explicit Landmarks(const Assembly &a):chunks(omp_get_max_threads()),start(a.ctg.size()+1) {
        if(a.ns<=1 || a.bp<250000000) {ntmask=63;aasmask=15;groupmask=15;}
        for(int i=0;i<int(a.ctg.size());++i) start[i+1]=start[i]+(int64_t(a.ctg[i].len)+1023)/1024;
        while((uint64_t(1)<<bits)<=uint64_t(start.back()))++bits;
        mask=(uint64_t(1)<<bits)-1;
        owner.resize(start.back());
        for(int i=0;i<int(a.ctg.size());++i)
            std::fill(owner.begin()+start[i],owner.begin()+start[i+1],i);
    }
    struct Sink {
        Bucket &buckets;
        int first,len;uint64_t mask;int nt_sample,aa_sample,reduced_sample;
        void tag(uint64_t h,int pos,bool peptide) {
            int shard=(h>>52)&(Shards-1);
            uint64_t code=(h&((UINT64_C(1)<<63)-1)&~mask)|(uint64_t(peptide)<<63);
            buckets[shard].push_back(code|uint64_t(first+(pos>>10)));
        }
        void dna(const uint8_t *s) {
            constexpr int k=23;
            constexpr uint64_t ntmask=(uint64_t(1)<<(2*k))-1;
            uint64_t f=0,r=0;int run=0;
            for(int pos=139;pos<len-139;++pos) {
                unsigned b=s[pos];
                if(b>3){run=0;continue;}
                f=((f<<2)|b)&ntmask;r=(r>>2)|(uint64_t(3-b)<<(2*k-2));
                if(++run<k) continue;
                uint64_t h=mix64(std::min(f,r)+1259);
                if((h&nt_sample)==0)tag(h,pos-k/2,false);
            }
        }
    };
    Sink sink(int id,int len) { return {chunks[omp_get_thread_num()],start[id],len,mask,ntmask,aasmask,groupmask}; }
    void finish() {
        vector<Bucket> hits(omp_get_max_threads());
        int tile_shift=std::max(0,bits-6);
        #pragma omp parallel for schedule(dynamic,1)
        for(int sh=0;sh<Shards;++sh) {
            vector<uint64_t> records;
            size_t total=0;
            for(auto &chunk:chunks)total+=chunk[sh].size();
            records.reserve(total);
            for(auto &chunk:chunks) {
                auto &part=chunk[sh];records.insert(records.end(),part.begin(),part.end());
                vector<uint64_t>().swap(part);
            }
            std::sort(records.begin(),records.end());
            auto &out=hits[omp_get_thread_num()];
            for(size_t i=0;i<records.size();) {
                uint64_t key=records[i]&~mask;
                size_t j=i+1;
                while(j<records.size() && (records[j]&~mask)==key) ++j;
                if(j-i>=2 && j-i<=17) {
                    int tiles[17],n=0;
                    for(size_t z=i;z<j;++z) if(z==i || records[z]!=records[z-1])tiles[n++]=records[z]&mask;
                    if(n<=8) for(int x=0;x<n;++x)for(int y=x+1;y<n;++y) {
                        if(owner[tiles[x]]==owner[tiles[y]] && tiles[y]-tiles[x]<3)continue;
                        out[tiles[x]>>tile_shift].push_back((uint64_t(tiles[x])<<32)|uint32_t(tiles[y]));
                    }
                }
                i=j;
            }
        }
        array<vector<LocusMatch>,Shards> found;
        #pragma omp parallel for schedule(dynamic,1)
        for(int sh=0;sh<Shards;++sh) {
            vector<uint64_t> sorted;
            size_t n=0;for(auto &h:hits)n+=h[sh].size();
            sorted.reserve(n);
            for(auto &h:hits) {
                auto &v=h[sh];sorted.insert(sorted.end(),v.begin(),v.end());
                vector<uint64_t>().swap(v);
            }
            std::sort(sorted.begin(),sorted.end());
            for(size_t i=0;i<sorted.size();) {
                size_t j=i+1;while(j<sorted.size() && sorted[i]==sorted[j])++j;
                if(j-i>=2) {
                    int a=sorted[i]>>32,b=uint32_t(sorted[i]);
                    found[sh].push_back({a,b,std::min(1.f,.32f+.17f*(j-i))});
                }
                i=j;
            }
        }
        vector<uint16_t> degree(owner.size(),0);
        size_t n=0;for(auto &v:found)n+=v.size();matches.reserve(n);
        for(auto &v:found) {
            for(auto e:v) {
                if(degree[e.a]<65000)++degree[e.a];
                if(degree[e.b]<65000)++degree[e.b];
                matches.push_back(e);
            }
            vector<LocusMatch>().swap(v);
        }
        size_t used=0;
        for(auto e:matches) {
            int deg=std::max(degree[e.a],degree[e.b]);
            if(deg>14) continue;
            e.weight/=std::sqrt(std::max(1.f,.5f*deg));
            matches[used++]=e;
        }
        matches.resize(used);
    }
};
} // namespace sw
