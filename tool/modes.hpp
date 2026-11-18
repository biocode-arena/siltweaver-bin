#pragma once
#include "cluster.hpp"

namespace sw {
struct BinSample {
    vector<int> ids;
    float cn=0,dn=0;
    double weight=0;
};
inline vector<BinSample> members_of(const Clusterer &f) {
    vector<BinSample> m(f.bins.size());
    for(int i=0;i<int(f.labels.size());++i) {
        int id=f.labels[i];if(id<0)continue;
        auto &s=m[id];const auto &v=f.units.p[i];
        double w=std::min<int64_t>(90000,v.bp);
        s.cn+=w*v.cn;s.dn+=w*v.dn;s.weight+=w;
        s.ids.push_back(i);
    }
    for(auto &s:m) if(s.weight) {s.cn/=s.weight;s.dn/=s.weight;}
    return m;
}
struct LinkCount {
    float support=0, strongest=0;
    int pairs=0, a0=-1,b0=-1;
    bool many_a=false,many_b=false;
    void add(int a,int b,const Contact &e) {
        if(e.pairs<.9f && e.overlap<29) return;
        float w=std::min(1.8f,e.trust/3.1f);
        support+=w;strongest=std::max(strongest,e.trust);++pairs;
        if(a0<0){a0=a;b0=b;}
        else {many_a|=a!=a0;many_b|=b!=b0;}
    }
};
inline uint64_t pair_id(int a,int b) {
    return (uint64_t(std::min(a,b))<<32)|uint32_t(std::max(a,b));
}
using BinLinks=std::unordered_map<uint64_t,LinkCount>;
inline BinLinks between_links(const Clusterer &f,const vector<Contact> &edges) {
    BinLinks links;
    for(auto &e:edges) {
        int c=e.a>>1,d=e.b>>1;
        int a=f.labels[f.units.unit[c]],b=f.labels[f.units.unit[d]];
        if(a<0 || b<0 || a==b || (e.pairs<.9f && e.overlap<29))continue;
        if(a>b){std::swap(a,b);std::swap(c,d);}
        links[pair_id(a,b)].add(c,d,e);
    }
    return links;
}
// Count matches between disjoint kilobase intervals. A pair of populations
// with many homologous intervals in both members, in excess of their own
// internal duplication rates, can represent competing sequence variants.
struct RivalBins {
    vector<vector<std::pair<int,float>>> related;
    RivalBins(const Clusterer &f,const Landmarks &loci):related(f.bins.size()) {
        vector<double> internal(f.bins.size());
        struct Overlap {
            float count=0;
            int first_a=-1,first_b=-1;
            bool spread_a=false,spread_b=false;
        };
        std::unordered_map<uint64_t,Overlap> cross;
        for(auto &e:loci.matches) {
            int x=e.a,y=e.b;
            int a=f.labels[f.units.unit[loci.owner[x]]],b=f.labels[f.units.unit[loci.owner[y]]];
            if(a<0 || b<0)continue;
            if(a==b){internal[a]+=e.weight;continue;}
            if(a>b){std::swap(a,b);std::swap(x,y);}
            auto &s=cross[pair_id(a,b)];
            s.count+=e.weight;
            if(s.first_a<0){s.first_a=x;s.first_b=y;}
            else {s.spread_a|=std::abs(x-s.first_a)>4;s.spread_b|=std::abs(y-s.first_b)>4;}
        }
        for(auto &[key,e]:cross) {
            if(e.count<3.8f || !e.spread_a || !e.spread_b)continue;
            int a=key>>32,b=uint32_t(key);
            double x=f.bins[a].bp/1024.,y=f.bins[b].bp/1024.;
            double expected=(1.5+internal[a]+internal[b])*2*x*y/(x*x+y*y);
            double excess=(e.count-2.15*expected-2.5)/std::sqrt(3.+expected);
            double density=e.count/(1.+std::min(x,y));
            float level=std::clamp(excess/4.3,0.,1.)*std::clamp((density-.011)/.052,0.,1.);
            if(level>.14f) {related[a].emplace_back(b,level);related[b].emplace_back(a,level);}
        }
        for(auto &v:related)std::sort(v.begin(),v.end());
    }
    float strength(int a,int b) const {
        const auto &v=related[a];
        auto it=std::lower_bound(v.begin(),v.end(),std::make_pair(b,-1.f));
        return it!=v.end() && it->first==b ? it->second:0.f;
    }
};
struct Direction {
    Signature seq{};
    Samples dep{};
    float dc=0,dd=0;
    array<float,3> noise_a{},noise_b{};
    Direction(const Metric &m,const Profile &a,const Profile &b,const BinSample &sa,const BinSample &sb) {
        float vaC=0,vbC=0,vaD=0,vbD=0;
        constexpr float floor[]={.095f,.34f,.75f};
        for(int h=0;h<3;++h) {
            float v=.5f*(sa.cn+sb.cn)+floor[h];
            for(int k=m.sign.bounds[h];k<m.sign.bounds[h+1];++k) {
                float d=b.x[k]-a.x[k];
                seq[k]=d/v;
                dc+=seq[k]*d;
                vaC+=square(seq[k])*(sa.cn+floor[h]);
                vbC+=square(seq[k])*(sb.cn+floor[h]);
            }
        }
        if(a.dweight && b.dweight) {
            float obs=.5f*(sa.dn+sb.dn)+.00018f;
            float mm=0,dm=0;
            for(int s=0;s<m.ns;++s) {
                float mid=.5f*(a.cov[s]+b.cov[s]),d=b.cov[s]-a.cov[s];
                float v=obs+square(m.independent*mid);
                mm+=mid*mid/v;dm+=d*mid/v;
            }
            float rr=dm/(mm+1.f/square(m.common)),along=0;
            for(int s=0;s<m.ns;++s) {
                float mid=.5f*(a.cov[s]+b.cov[s]),d=b.cov[s]-a.cov[s];
                float add=.00018f+square(m.independent*mid);
                dep[s]=(d-rr*mid)/(.5f*(sa.dn+sb.dn)+add);
                dd+=d*dep[s];along+=dep[s]*mid;
                vaD+=square(dep[s])*(sa.dn+add);vbD+=square(dep[s])*(sb.dn+add);
            }
            vaD+=square(m.common*along);vbD+=square(m.common*along);
        }
        dd=std::max(dd,0.f);
        auto nv=[&](float c,float d) {
            return array<float,3>{std::sqrt(c)/std::max(.001f,dc),std::sqrt(d)/std::max(.001f,dd),
                std::sqrt(.36f*c+d)/std::max(.001f,.6f*dc+dd)};
        };
        noise_a=nv(vaC,vaD);noise_b=nv(vbC,vbD);
    }
    array<float,3> apply(const Profile &p,const Profile &origin,int ns) const {
        float x=0,y=0;
        #pragma omp simd reduction(+:x)
        for(int k=0;k<Dims;++k) x+=(p.x[k]-origin.x[k])*seq[k];
        for(int s=0;s<ns;++s) y+=(p.cov[s]-origin.cov[s])*dep[s];
        return {x/std::max(.001f,dc),y/std::max(.001f,dd),(.6f*x+y)/std::max(.001f,.6f*dc+dd)};
    }
};
struct Histogram {
    static constexpr int count=128;
    array<double,count> mass{};
    double total=0;
    void add(float x,double w) {
        int k=std::clamp(int((std::clamp(x,-2.f,3.f)+1.5f)*32),0,count-1);
        mass[k]+=w;total+=w;
    }
    array<float,5> summary() const {
        constexpr float q[]={.10f,.16f,.50f,.84f,.90f};
        array<float,5> v{};
        int j=0;double s=0;
        for(int k=0;k<count && j<5;++k) {
            s+=mass[k];
            while(j<5 && s>=q[j]*total) v[j++]=(k+.5f)/32.f-1.5f;
        }
        return v;
    }
};
inline float separation(const Histogram &a,const Histogram &b,float noise_a,float noise_b,bool sparse_a,bool sparse_b) {
    const auto x=a.summary(),y=b.summary();
    float diff=y[2]-x[2];
    if(diff<=.025f) return 0;
    float fa=(sparse_a?1.f:.65f)*noise_a, fb=(sparse_b?1.f:.65f)*noise_b;
    float sd=.5f*(std::max(fa,.5f*(x[3]-x[1]))+std::max(fb,.5f*(y[3]-y[1])));
    float gap=(std::min(y[0],y[2]-1.15f*fb)-std::max(x[4],x[2]+1.15f*fa))/diff;
    return std::max(0.f,std::min(diff/std::max(.025f,sd),2.15f+5.4f*gap));
}
inline float merge_evidence(const Clusterer &f,int i,int j,const vector<BinSample> &sample,
                            const LinkCount &links,float rivalry) {
    const auto &m=f.m;
    if(f.bins[i].bp>f.bins[j].bp)std::swap(i,j);
    const auto &a=f.bins[i],&b=f.bins[j];
    const auto &sa=sample[i],&sb=sample[j];
    float ratio=float(a.bp)/b.bp;
    bool sat=(a.bp<360000 && ratio<.32f) || (a.bp<800000 && ratio<.12f);
    bool tiny=(a.bp<100000 && ratio<.16f);
    auto raw=m.compare(a,b);
    bool bridging=links.support>2.0f && links.many_a && links.many_b;
    float link=bridging?std::min(1.6f,.25f*links.support):(links.strongest>=2.7f?.4f:0.f);
    float sqdiff=0;
    for(int k=0;k<Dims;++k)sqdiff+=square(a.x[k]-b.x[k]);
    bool depth_available=a.dweight && b.dweight &&
        std::any_of(b.cov.begin(),b.cov.begin()+m.ns,[](float x){return x>.35f;});
    if(tiny && rivalry<.45f && depth_available && m.ns>=3 && sqdiff<6.8f*m.sign.effective) {
        if(raw.shape<2.f && raw.scale<3.8f) return .45f;
        if(raw.relative>.24f && raw.relative<.9f) {
            float r=(2+raw.relative)/(2-raw.relative);
            int k=std::clamp(int(r*r+.5f),2,6);
            auto folded=m.compare(a,b,false,std::sqrt(float(k)));
            if(folded.shape<2.2f && folded.scale<4.f &&
               (links.support>.3f || sqdiff<4.6f*m.sign.effective))return .64f;
        }
    }
    Direction v(m,a,b,sa,sb);
    if((v.dc>440.f || v.dd>130.f) && !bridging) return 5.f;
    if(v.dc>310.f && v.dd>45.f) return 5.f;
    array<Histogram,3> ha,hb;
    auto fill=[&](const BinSample &s,array<Histogram,3> &h) {
        for(int id:s.ids) {
            const auto &p=f.units.p[id];
            auto proj=v.apply(p,a,m.ns);
            double w=std::min<int64_t>(p.bp,90000);
            for(int k=0;k<3;++k) h[k].add(proj[k],w);
        }
    };
    fill(sa,ha);fill(sb,hb);
    array<float,3> sep;
    for(int k=0;k<3;++k)
        sep[k]=separation(ha[k],hb[k],v.noise_a[k],v.noise_b[k],sa.ids.size()<5,sb.ids.size()<5);
    float threshold=3.30f+.50f*sat+.38f*tiny+link;
    if(sep[1]<1.5f && (!depth_available || v.dd<5.f)) {
        threshold+=.26f;
        if(depth_available && m.ns>=3) threshold+=.78f+.47f*sat;
    }
    if(v.dc<3.2f && v.dd>5.f && raw.relative>.23f && tiny)threshold+=.55f;
    float measure=std::max({sep[2],.95f*sep[0],.97f*sep[1]});
    // A large population represented by only a few very long sequences can
    // still be resolved if its depth or sequence signature is far away.
    if(!sat && std::min(sa.ids.size(),sb.ids.size())<=2 &&
       (std::sqrt(v.dc)>7.f || std::sqrt(v.dd)>5.5f)) return 2.f;
    if(!bridging || rivalry>.85f) threshold*=1.f-.42f*rivalry;
    return measure/threshold;
}
inline void consolidate(Clusterer &f,const vector<Contact> &edges,const Landmarks &marks) {
    for(int pass=0;pass<12 && f.bins.size()>1;++pass) {
        auto sample=members_of(f);
        auto links=between_links(f,edges);
        RivalBins rivals(f,marks);
        const auto &bins=f.bins;
        int n=bins.size();
        Nearby near(f.keys);near.rebuild(bins);
        vector<vector<int>> joint(n);
        for(auto &[key,v]:links) if(v.support>=1.4f) {
            int i=key>>32,j=int(uint32_t(key));joint[i].push_back(j);joint[j].push_back(i);
        }
        struct Pair {float rank;int a,b;};
        vector<vector<Pair>> entries(omp_get_max_threads());
        #pragma omp parallel
        {
            vector<int> cand;
            vector<std::pair<float,int>> ranked;
            #pragma omp for schedule(dynamic,4)
            for(int i=0;i<n;++i) {
                near.lookup(bins[i],n,cand);ranked.clear();
                auto a=bins[i];a.cn=sample[i].cn;a.dn=sample[i].dn;
                for(int j:cand) if(j!=i) {
                    auto b=bins[j];b.cn=sample[j].cn;b.dn=sample[j].dn;
                    ranked.emplace_back(f.m.energy(f.m.compare(a,b)),j);
                }
                int take=std::min<int>(9,ranked.size());
                std::partial_sort(ranked.begin(),ranked.begin()+take,ranked.end());
                for(int k=0;k<take;++k) joint[i].push_back(ranked[k].second);
                std::sort(joint[i].begin(),joint[i].end());
                joint[i].erase(std::unique(joint[i].begin(),joint[i].end()),joint[i].end());
            }
            #pragma omp for schedule(dynamic,4)
            for(int i=0;i<n;++i) for(int j:joint[i]) {
                if(j<i && std::binary_search(joint[j].begin(),joint[j].end(),i)) continue;
                const auto &clinks=links;
                auto it=clinks.find(pair_id(i,j));
                LinkCount l;
                if(it!=clinks.end()) l=it->second;
                float rank=merge_evidence(f,i,j,sample,l,rivals.strength(i,j));
                if(rank<1.f) entries[omp_get_thread_num()].push_back({rank,std::min(i,j),std::max(i,j)});
            }
        }
        vector<Pair> opt;
        for(auto &e:entries)opt.insert(opt.end(),e.begin(),e.end());
        std::sort(opt.begin(),opt.end(),[](auto x,auto y){
            return std::tie(x.rank,x.a,x.b)<std::tie(y.rank,y.a,y.b);
        });
        vector<uint8_t> used(n),drop(n);
        vector<int> remap(n);std::iota(remap.begin(),remap.end(),0);
        int merges=0;
        for(auto pair:opt) {
            int i=pair.a,j=pair.b;if(used[i] || used[j]) continue;
            f.bins[i].add(f.bins[j]);drop[j]=1;remap[j]=i;used[i]=used[j]=1;++merges;
        }
        if(!merges) break;
        vector<Profile> core;core.reserve(n-merges);
        vector<int> index(n,-1);
        for(int i=0;i<n;++i) if(!drop[i]){index[i]=core.size();core.push_back(f.bins[i]);}
        for(int &j:f.labels)if(j>=0)j=index[remap[j]];
        f.bins.swap(core);f.fit(4,true);
    }
    if(f.verbose)std::cerr<<"resolved modes "<<f.bins.size()<<'\n';
}
} // namespace sw
