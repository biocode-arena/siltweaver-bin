#pragma once
#include "nearby.hpp"

namespace sw {
struct Clusterer {
    const Metric &m;
    const Units &units;
    Coordinates keys;
    vector<Profile> bins;
    vector<int> labels;
    vector<float> query_keys;
    int key_size=0;
    bool verbose;
    Clusterer(const Metric &metric,const Units &u,bool trace):m(metric),units(u),keys(u.p,m.ns),verbose(trace) {
        if(u.p.size()<16000)return;
        key_size=KeyComp+m.ns;query_keys.resize(u.p.size()*key_size);
        #pragma omp parallel for schedule(static)
        for(int i=0;i<int(u.p.size());++i) {
            auto k=keys(u.p[i]);std::copy_n(k.begin(),key_size,query_keys.data()+size_t(i)*key_size);
        }
    }
    void lookup_unit(const Nearby &near,int i,int n,vector<int> &out) const {
        if(key_size)near.search(query_keys.data()+size_t(i)*key_size,units.p[i].dweight>0,n,out);
        else near.lookup(units.p[i],n,out);
    }
    float prior(const Profile &b) const {
        return -1.0f*std::log(std::clamp(float(b.bp)/150000.f,.025f,8.f));
    }
    void seed() {
        const auto &p=units.p;
        if(m.ns==1)labels.assign(p.size(),-1);
        vector<int> order(p.size());
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return p[a].bp>p[b].bp;});
        int64_t sum=0;for(auto &a:p) sum+=a.bp;
        int cap=std::max<int64_t>(1200,sum/95000);
        int64_t minlen=1150;
        if(!order.empty()) minlen=std::min(p[order[0]].bp,minlen);
        Nearby nearby(keys);
        vector<int> candidates;
        int last_update=0;
        for(int z=0;z<int(order.size());++z) {
            const Profile &a=p[order[z]];
            if(a.bp<minlen) break;
            int k=bins.size();
            if(k>Nearby::flat && (nearby.built<=Nearby::flat ||
               k-nearby.built>=std::clamp(k/7,40,256) || z-last_update>std::max(1600,2*k))) {
                nearby.rebuild(bins);last_update=z;
            }
            lookup_unit(nearby,order[z],k,candidates);
            int id=-1;float best=1e30f;
            for(int j:candidates) {
                auto g=m.compare(a,bins[j]);
                float lim=(m.ns>=3 && g.shape<1.5f && g.scale<3.f) ? 4.8f:3.15f;
                if(g.comp>lim || g.shape>4.2f || g.scale>10.f) continue;
                float score=m.energy(g)+.4f*prior(bins[j]);
                if(score<best || (score==best && j<id)){best=score;id=j;}
            }
            if(id>=0) bins[id].add(a);
            else if(k<cap) {id=k;bins.push_back(a);}
            if(!labels.empty())labels[order[z]]=id;
        }
        if(verbose) std::cerr<<"leaders "<<bins.size()<<'\n';
    }
    bool close(const Gap &g,int64_t small) const {
        float comp=small<45000 ? 3.05f : 2.1f;
        if(m.ns>=3 && g.shape<.85f && g.scale<2.f) comp*=1.85f;
        if(g.comp>comp || g.shape>3.1f || g.scale>6.8f) return false;
        return g.comp/comp+g.shape/4.5f+g.scale/11.f<1.85f;
    }
    void coalesce() {
        for(int pass=0;pass<5 && bins.size()>1;++pass) {
            struct Option {float score;int a,b;};
            vector<Option> opts(bins.size(),{1e30f,-1,-1});
            Nearby nearby(keys);nearby.rebuild(bins);
            #pragma omp parallel
            {
                vector<int> cands;
                #pragma omp for schedule(static)
                for(int i=0;i<int(bins.size());++i) {
                    nearby.lookup(bins[i],bins.size(),cands);
                    for(int j:cands) {
                        if(i==j) continue;
                        auto g=m.compare(bins[i],bins[j]);
                        if(!close(g,std::min(bins[i].bp,bins[j].bp))) continue;
                        float score=m.energy(g);
                        if(score<opts[i].score || (score==opts[i].score && j<opts[i].b))opts[i]={score,i,j};
                    }
                }
            }
            std::sort(opts.begin(),opts.end(),[](const Option &u,const Option &v){
                return std::tie(u.score,u.a,u.b)<std::tie(v.score,v.a,v.b);
            });
            Groups groups(bins);
            int merges=0;
            for(auto o:opts) {
                if(o.a<0) break;
                int i=groups.find(o.a),j=groups.find(o.b);
                if(i==j) continue;
                auto &a=groups.centers[i],&b=groups.centers[j];
                if(!close(m.compare(a,b),std::min(a.bp,b.bp))) continue;
                groups.join(i,j);++merges;
            }
            if(!merges) break;
            bins.clear();vector<int> index(groups.parent.size(),-1);
            for(int i=0;i<int(groups.parent.size());++i)if(groups.find(i)==i) {
                index[i]=bins.size();bins.push_back(groups.centers[i]);
            }
            for(int &j:labels)if(j>=0)j=index[groups.find(j)];
        }
        if(verbose) std::cerr<<"coalesced "<<bins.size()<<'\n';
    }
    void preserve_distinct_seeds(vector<uint8_t> &keep,const Nearby &nearby) const {
        // A small seed can represent a sparsely assembled population. Ask
        // whether its independent members prefer one another after removing
        // the query from the seed, compared with every surviving alternative.
        if(m.ns!=1)return;
        vector<vector<int>> group(bins.size());
        for(int i=0;i<int(labels.size());++i) if(labels[i]>=0 && !keep[labels[i]])
            group[labels[i]].push_back(i);
        vector<float> rescued(bins.size());
        #pragma omp parallel
        {
            vector<int> cand;
            #pragma omp for schedule(dynamic,8)
            for(int j=0;j<int(bins.size());++j) {
                const auto &b=bins[j];const auto &ids=group[j];
                if(ids.size()<3 || b.bp<9500 || b.bp>140000 || ids.size()>40)continue;
                nearby.lookup(b,bins.size(),cand);
                bool distinct=true;float nearest=1e30f;
                for(int k:cand)if(keep[k]) {
                    auto d=m.compare(b,bins[k]);nearest=std::min(nearest,m.energy(d));
                    if(d.comp<4.2f && d.shape<3.2f && d.scale<8.f){distinct=false;break;}
                }
                if(!distinct || nearest<24.f)continue;
                vector<float> advantage;double mean=0;
                for(int i:ids) {
                    const auto &q=units.p[i];
                    Profile ref;for(int ix:ids)if(ix!=i)ref.add(units.p[ix]);
                    auto within=m.compare(q,ref);
                    float inner=m.energy(within)+.62f*m.cw*std::log1p(ref.cn/(q.cn+.16f))
                               +.75f*m.ns*std::log1p(ref.dn/(q.dn+.001f));
                    float outer=1e30f;
                    nearby.lookup(q,bins.size(),cand);
                    for(int k:cand)if(keep[k]) {
                        auto d=m.compare(q,bins[k],true);
                        float cost=m.energy(d);
                        if(d.relative>.26f && d.relative<.95f) {
                            float r=(2+d.relative)/(2-d.relative);
                            int copy=std::clamp(int(r*r+.5f),2,8);
                            cost=std::min(cost,8.f+m.energy(m.compare(q,bins[k],true,std::sqrt(float(copy)))));
                        }
                        outer=std::min(outer,cost);
                    }
                    advantage.push_back(outer-inner);mean+=outer-inner;
                }
                std::sort(advantage.begin(),advantage.end());
                if(advantage.front()>-1.2f && advantage[ids.size()/3]>7.9f &&
                   mean/ids.size()>(ids.size()<5?12.5f:9.7f))rescued[j]=advantage[ids.size()/3];
            }
        }
        vector<std::pair<float,int>> ranked;
        for(int j=0;j<int(keep.size());++j)if(rescued[j]>0)ranked.emplace_back(-rescued[j],j);
        std::sort(ranked.begin(),ranked.end());
        int cap=std::max(2,int(std::count(keep.begin(),keep.end(),1))/8);
        for(int i=0;i<std::min<int>(cap,ranked.size());++i)keep[ranked[i].second]=1;
    }
    void prune() {
        if(bins.size()<2) return;
        Nearby nearby(keys);nearby.rebuild(bins);
        vector<uint8_t> keep(bins.size(),1);
        #pragma omp parallel
        {
            vector<int> cands;
            #pragma omp for schedule(static)
            for(int i=0;i<int(bins.size());++i) {
                const auto &b=bins[i];
                if(b.bp>=160000) continue;
                nearby.lookup(b,bins.size(),cands);
                float support=(b.bp>=65000 && b.members>2)?1.f:0.f;
                for(int j:cands) {
                    if(bins[j].bp<=1.55*b.bp || i==j) continue;
                    auto g=m.compare(b,bins[j]);
                    bool plausible=g.comp<(support?4.2f:9.f) && g.shape<(support?2.8f:7.5f)
                                  && g.scale<(support?7.5f:22.f);
                    bool small=b.bp<24000 && g.comp<22.f && g.shape<15.f && g.scale<75.f;
                    bool copy=b.bp<110000 && g.comp<3.8f && g.shape<2.8f &&
                              g.relative>.255f && g.relative<.74f;
                    if(plausible || small || copy) {keep[i]=0;break;}
                }
                if(b.bp<16000 && b.members<3) keep[i]=0;
            }
        }
        preserve_distinct_seeds(keep,nearby);
        if(std::find(keep.begin(),keep.end(),1)==keep.end()) {
            auto it=std::max_element(bins.begin(),bins.end(),[](auto &a,auto &b){return a.bp<b.bp;});
            keep[it-bins.begin()]=1;
        }
        vector<Profile> out;out.reserve(bins.size());
        for(int i=0;i<int(bins.size());++i) if(keep[i]) out.push_back(bins[i]);
        bins.swap(out);
        if(verbose) std::cerr<<"supported "<<bins.size()<<'\n';
    }
    void fit(int rounds,bool warm=false) {
        const auto &p=units.p;
        if(!warm || labels.size()!=p.size())labels.assign(p.size(),-1);
        vector<Gap> gap(p.size());
        struct Limit {float comp,scale,shape;};
        array<Limit,96> limits;
        for(int i=0;i<int(limits.size());++i) {
            float energy=2.f*(i+1)+.001f;
            limits[i]={std::expm1(energy/m.cw)/.72f,std::expm1(energy/5.2f)/.26f,
                       std::expm1(energy/(m.ns+3.f))/.58f};
        }
        for(int it=0;it<rounds;++it) {
            Nearby nearby(keys);nearby.rebuild(bins);
            vector<float> bias;for(auto &b:bins) bias.push_back(prior(b));
            int changed=0;
            #pragma omp parallel reduction(+:changed)
            {
                vector<int> cands;
                #pragma omp for schedule(static)
                for(int i=0;i<int(p.size());++i) {
                    lookup_unit(nearby,i,bins.size(),cands);
                    if(nearby.built>Nearby::flat && labels[i]>=0) {
                        auto it=std::find(cands.begin(),cands.end(),labels[i]);
                        if(it!=cands.end())std::iter_swap(cands.begin(),it);
                    }
                    int id=-1;float best=1e30f;
                    constexpr float infinity=std::numeric_limits<float>::infinity();
                    Limit bound{infinity,infinity,infinity};
                    for(int j:cands) {
                        auto g=m.compare(p[i],bins[j],true);
                        if(g.comp>bound.comp || g.scale>bound.scale || g.shape>bound.shape)continue;
                        float score=m.energy(g)+bias[j];
                        if(score<best || (score==best && j<id)) {
                            best=score;id=j;gap[i]=g;
                            // All distance terms are nonnegative and the most favorable prior is -log(8).
                            if(best<188.f)bound=limits[std::max(0,int(.5f*(best+2.081f)))];
                        }
                    }
                    changed+=labels[i]!=id; labels[i]=id;
                }
            }
            struct Acc {
                array<double,Dims> x{};
                array<double,MaxSamples> d{};
                double wc=0,wd=0,dw=0,gc=0;
                int64_t bp=0,valid=0;int n=0;
            };
            vector<Acc> acc(bins.size());
            for(int i=0;i<int(p.size());++i) {
                if(labels[i]<0) continue;
                auto &a=acc[labels[i]];const auto &q=p[i];auto g=gap[i];
                double wc=q.valid/std::sqrt(std::max(1.f,g.comp/2.8f));
                double wd=q.dweight/std::max(1.f,std::max(g.shape/2.2f,g.scale/4.f));
                for(int k=0;k<Dims;++k) a.x[k]+=wc*q.x[k];
                for(int s=0;s<m.ns;++s) a.d[s]+=wd*q.cov[s];
                a.gc+=wc*q.gc;a.wc+=wc;a.wd+=wd;a.dw+=q.dweight;a.bp+=q.bp;a.valid+=q.valid;a.n+=q.members;
            }
            vector<Profile> out;
            vector<int> remap(bins.size(),-1);
            for(int j=0;j<int(acc.size());++j) {
                auto &s=acc[j];
                if(!s.bp) continue;
                Profile b;b.bp=s.bp;b.valid=s.valid;b.members=s.n;b.dweight=s.dw;b.gc=s.wc?s.gc/s.wc:bins[j].gc;
                for(int k=0;k<Dims;++k) b.x[k]=s.wc?s.x[k]/s.wc:bins[j].x[k];
                if(s.wd) for(int k=0;k<m.ns;++k) b.cov[k]=s.d[k]/s.wd;
                b.uncertainty();remap[j]=out.size();out.push_back(b);
            }
            bool removed=out.size()<bins.size();
            if(removed) for(int &v:labels) if(v>=0)v=remap[v];
            bins.swap(out);
            if(!changed && !removed && it>=2)break;
        }
    }
    void discover() {
        seed();coalesce();prune();fit(7);
    }
};
} // namespace sw
