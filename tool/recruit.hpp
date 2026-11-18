#pragma once
#include "local.hpp"
#include "coverage.hpp"

namespace sw {
struct Neighbor {int ctg;float weight;};
struct PendingChoice {int contig,first,second;};
// Connect a small, compositionally atypical group when independent ends lead
// to the same larger bin and their abundance measurements are compatible.
inline void attach_satellites(vector<int> &label,const vector<Profile> &p,const vector<Contact> &edges,
                             const Clusterer &f,const RivalBins &rivals) {
    if(edges.empty() || f.bins.size()<2) return;
    vector<Profile> pooled(f.bins.size());
    for(int i=0;i<int(label.size());++i) if(label[i]>=0) pooled[label[i]].add(p[i]);
    struct Support {
        float weight=0,direct=0;
        int first_end=-1,first_partner=-1;
        bool independent_ends=false,independent_partners=false;
    };
    std::unordered_map<uint64_t,Support> links;
    vector<float> outgoing(pooled.size());
    for(const auto &e:edges) {
        int a=label[e.a>>1],b=label[e.b>>1],end=e.a,partner=e.b>>1;
        if(a==b || a<0 || b<0 || e.trust<.32f) continue;
        if(pooled[a].bp>pooled[b].bp) {std::swap(a,b);end=e.b;partner=e.a>>1;}
        if(pooled[a].bp>190000 || pooled[a].bp>.15*pooled[b].bp) continue;
        float direct=(e.overlap>=60?2.4f:(e.overlap>=29?1.65f:0.f))
                     +std::min(2.6f,1.25f*std::log1p(e.pairs));
        float weight=std::min({3.5f,e.trust,direct+.42f*std::log1p(e.indirect)});
        if(weight<.18f) continue;
        auto &s=links[(uint64_t(a)<<32)|uint32_t(b)];
        s.direct+=std::min(direct,weight);s.weight+=weight;outgoing[a]+=weight;
        if(s.first_end<0){s.first_end=end;s.first_partner=partner;}
        else {s.independent_ends|=end!=s.first_end;s.independent_partners|=partner!=s.first_partner;}
    }
    struct Candidate {int donor,host;float weight;};
    vector<Candidate> choices;
    Nearby near(f.keys);near.rebuild(pooled);
    vector<int> neighbors;
    for(const auto &[key,s]:links) {
        int a=key>>32,b=uint32_t(key);
        if(!s.independent_ends || s.weight<.52f || s.weight<.69f*outgoing[a] || rivals.strength(a,b)>.48f)continue;
        bool multiple=s.independent_partners && s.direct>=.72f && s.weight>=1.5f;
        if(!multiple) {
            if(s.weight<.85f && !s.independent_partners)continue;
            if(pooled[a].bp>.057*pooled[b].bp || !pooled[a].dweight || rivals.strength(a,b)>.28f)continue;
            Profile q=pooled[a];q.cn=std::max(q.cn,.25f);q.dn=std::max(q.dn,.003f);
            near.lookup(q,pooled.size(),neighbors);
            float score=f.m.energy(f.m.compare(q,pooled[b],true)),other=1e30f;
            for(int j:neighbors) if(j!=a && j!=b && pooled[j].bp>1.8*pooled[a].bp)
                other=std::min(other,f.m.energy(f.m.compare(q,pooled[j],true)));
            if(other<score+7.f)continue;
        }
        auto g=f.m.compare(pooled[a],pooled[b]);
        if(!multiple && (g.shape>1.9f || g.scale>2.8f || g.comp>14.f))continue;
        bool strong=s.weight>5.5f && s.direct>3.3f;
        if(g.comp>(strong?24.f:17.f) || g.shape>(strong?5.f:2.9f) || g.scale>(strong?9.f:4.6f))continue;
        if(!strong && (pooled[a].bp>.085*pooled[b].bp || !pooled[a].dweight || !pooled[b].dweight))continue;
        choices.push_back({a,b,s.weight});
    }
    std::sort(choices.begin(),choices.end(),[](const auto &a,const auto &b) {
        return a.weight!=b.weight ? a.weight>b.weight : a.donor<b.donor;
    });
    vector<int> dest(pooled.size());std::iota(dest.begin(),dest.end(),0);
    vector<int64_t> received(pooled.size());
    for(auto [a,b,w]:choices) {
        if(dest[a]!=a || dest[b]!=b || received[a])continue;
        if(received[b]+pooled[a].bp>(w>5.5f?.16:.09)*pooled[b].bp)continue;
        dest[a]=b;received[b]+=pooled[a].bp;
    }
    for(int &j:label)if(j>=0)j=dest[j];
}
inline vector<int> recruit(const vector<Profile> &p,const vector<Contact> &edges,const Clusterer &fit,const Landmarks &marks,const RivalBins &rivals,
                           vector<PendingChoice> &pending) {
    const auto &bins=fit.bins;const Metric &m=fit.m;
    int n=p.size();
    vector<int> offsets(n+1,0);
    for(auto &e:edges) {
        if(e.trust<.35f) continue;
        ++offsets[1+(e.a>>1)];++offsets[1+(e.b>>1)];
    }
    std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
    vector<int> head=offsets;
    vector<Neighbor> adj(offsets.back());
    for(auto &e:edges) {
        if(e.trust<.35f) continue;
        int a=e.a>>1,b=e.b>>1;
        float weight=std::min(16.f,3.f*e.trust);
        adj[head[a]++]={b,weight};adj[head[b]++]={a,weight};
    }
    vector<int> unit_bin(n),label(n),out(n);
    vector<float> bias;
    for(auto &b:bins) bias.push_back(fit.prior(b));
    for(int i=0;i<n;++i) {
        unit_bin[i]=fit.labels[fit.units.unit[i]];
        label[i]=unit_bin[i];
    }
    vector<BinCoverage> region(bins.size(),BinCoverage(m));
    {
        vector<vector<int>> ids(bins.size());
        for(int i=0;i<n;++i) if(unit_bin[i]>=0)ids[unit_bin[i]].push_back(i);
        #pragma omp parallel for schedule(dynamic,1)
        for(int j=0;j<int(bins.size());++j)region[j].learn(ids[j],p,bins[j],m);
    }
    vector<uint8_t> level(n);
    for(int i=0;i<n;++i)level[i]=BinCoverage::level(p[i].dn);
    auto score=[&](int i,int j) {
        const auto &a=p[i];const auto &reg=region[j];
        Profile adjusted;
        if(reg.trend){adjusted=bins[j];reg.adjust(adjusted,a.gc);}
        const Profile &b=reg.trend?adjusted:bins[j];
        auto d=reg.metric.compare(a,b,true);
        float en=m.energy(d);
        if(d.relative>.25f && d.relative<1.05f && d.scale>6.f) {
            float r=(2+d.relative)/(2-d.relative);
            int k=std::clamp(int(r*r+.5f),2,8);
            auto folded=reg.metric.compare(a,b,true,std::sqrt(float(k)));
            en=std::min(en,m.energy(folded)+7.8f+1.6f*std::log(float(k)));
        }
        en+=bias[j]+reg.norm[level[i]];
        if(unit_bin[i]==j && fit.units.p[fit.units.unit[i]].bp>a.bp)
            en-=2.8f;
        return en;
    };
    constexpr int keep=Shortlist;
    vector<array<Choice,keep>> choices(n);
    Nearby near(fit.keys);near.rebuild(bins);
    #pragma omp parallel
    {
        vector<int> cand;
        vector<Choice> list;
        #pragma omp for schedule(static)
        for(int i=0;i<n;++i) {
            near.lookup(p[i],bins.size(),cand);
            if(unit_bin[i]>=0 && std::find(cand.begin(),cand.end(),unit_bin[i])==cand.end())
                cand.push_back(unit_bin[i]);
            list.clear();
            for(int j:cand) list.push_back({j,score(i,j)});
            auto less=[](Choice a,Choice b){return a.score!=b.score?a.score<b.score:a.id<b.id;};
            int take=std::min<int>(keep,list.size());
            std::partial_sort(list.begin(),list.begin()+take,list.end(),less);
            std::copy_n(list.begin(),take,choices[i].begin());
        }
    }
    vector<vector<Choice>> redundancy(n);
    auto duplicate=[&](int i,int other,float weight) {
        if(i==other) return;
        int j=unit_bin[other];if(j<0 || rivals.related[j].empty())return;
        const auto &own=choices[other];
        float certainty=own[0].id==j ?
            std::clamp(.32f+(own[1].score-own[0].score)/7.f,.32f,1.f):.18f;
        auto &v=redundancy[i];
        for(auto &x:v)if(x.id==j){x.score+=weight*certainty;return;}
        v.push_back({j,weight*certainty});
    };
    for(auto &e:marks.matches) {
        int a=marks.owner[e.a],b=marks.owner[e.b];
        duplicate(a,b,e.weight);duplicate(b,a,e.weight);
    }
    for(int i=0;i<n;++i) if(!redundancy[i].empty()) {
        auto &base=choices[i];
        for(auto &c:base) {
            if(c.id<0)break;
            for(auto d:redundancy[i]) if(d.id==c.id) {
                float against=0;
                for(auto alt:base) if(alt.id>=0 && alt.id!=c.id && alt.score<c.score+24.f)
                    against=std::max(against,rivals.strength(c.id,alt.id));
                c.score+=against*std::min(19.f,5.3f*d.score/(1.f+.16f*d.score));
            }
        }
    }
    vector<float> margin(n),winning_votes(n);
    vector<int> runner(n,-1);
    auto propagate=[&](const vector<Choices> &costs) {
        for(int pass=0;pass<6;++pass) {
            int changes=0;
            #pragma omp parallel reduction(+:changes)
            {
                vector<Choice> votes;
                #pragma omp for schedule(static)
                for(int i=0;i<n;++i) {
                    votes.clear();
                    for(int v=offsets[i];v<offsets[i+1];++v) {
                        auto nb=adj[v];
                        int j=label[nb.ctg];if(j<0)continue;
                        auto it=std::find_if(votes.begin(),votes.end(),[&](auto &c){return c.id==j;});
                        if(it==votes.end()) votes.push_back({j,nb.weight});
                        else it->score+=nb.weight;
                    }
                    Choice first,second;
                    float win=0;
                    auto consider=[&](Choice c,float vote) {
                        c.score-=std::min(31.f,vote);
                        if(c.score<first.score) {second=first;first=c;win=vote;}
                        else if(c.score<second.score) second=c;
                    };
                    const auto &base=costs[i];
                    for(Choice c:base) {
                        if(c.id<0) break;
                        float v=0;
                        for(auto &item:votes) if(item.id==c.id){v=item.score;break;}
                        consider(c,v);
                    }
                    for(auto item:votes) {
                        if(std::any_of(base.begin(),base.end(),[&](Choice c){return c.id==item.id;})) continue;
                        consider({item.id,score(i,item.id)},item.score);
                    }
                    out[i]=first.id;runner[i]=second.id;margin[i]=second.score-first.score;winning_votes[i]=win;
                    changes+=out[i]!=label[i];
                }
            }
            label.swap(out);
            if(!changes) break;
        }
    };
    propagate(choices);
    vector<Choices> adjusted;
    for(int round=0;round<2;++round) {
        if(!local_scores(p,fit,label,choices,adjusted))break;
        propagate(adjusted);
    }
    // Marginal assignments on atypical short contigs are occasionally left open.
    for(int i=0;i<n;++i) if(label[i]>=0 && winning_votes[i]<1.f && p[i].bp<9000) {
        auto d=m.compare(p[i],bins[label[i]],true);
        if(margin[i]<.65f && (d.comp>3.4f || d.shape>3.2f)) {
            if(runner[i]>=0)pending.push_back({i,label[i],runner[i]});
            label[i]=-1;
        }
        else if(d.comp>17.f && d.shape>13.f && d.scale>15.f) label[i]=-1;
    }
    if(n && std::none_of(label.begin(),label.end(),[](int v){return v>=0;})) label=unit_bin;
    // Refer to retained contigs so a choice can follow both later bin merges.
    if(!pending.empty()) {
        vector<int> representative(bins.size(),-1);
        for(int i=0;i<n;++i)if(label[i]>=0)representative[label[i]]=i;
        for(auto &v:pending) {v.first=representative[v.first];v.second=representative[v.second];}
    }
    attach_satellites(label,p,edges,fit,rivals);
    return label;
}
} // namespace sw
