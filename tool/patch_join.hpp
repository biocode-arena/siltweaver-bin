#pragma once
#include "recruit.hpp"

namespace sw {
struct WindowRef {
    const Signature *x=nullptr;
    int ctg=0,position=0;
    float cn=0,radius=0;
    uint64_t key() const {return mix64((uint64_t(ctg)<<32)|uint32_t(position));}
    bool independent(const WindowRef &b) const {return ctg!=b.ctg || std::abs(position-b.position)>27500;}
};
inline float patch_distance(const WindowRef &a,const WindowRef &b,const Metric &m) {
    float dist=0,obs=a.cn+b.cn;
    constexpr float floor[]={.095f,.34f,.75f};
    for(int g=0;g<3;++g) {
        float d2=0;
        #pragma omp simd reduction(+:d2)
        for(int k=m.sign.bounds[g];k<m.sign.bounds[g+1];++k)d2+=square((*a.x)[k]-(*b.x)[k]);
        dist+=d2/(obs+floor[g]);
    }
    return dist;
}
struct PatchCloud {
    vector<WindowRef> points;
    bool ready=false;
    using Nearest=array<std::pair<float,int>,4>;
    void trim(int n) {
        if(int(points.size())<=n)return;
        auto less=[](const WindowRef &a,const WindowRef &b){return a.key()<b.key();};
        std::nth_element(points.begin(),points.begin()+n,points.end(),less);points.resize(n);
    }
    Nearest nearest(const WindowRef &a,const Metric &m) const {
        Nearest best;best.fill({1e28f,-1});
        for(int j=0;j<int(points.size());++j) {
            if(!a.independent(points[j]))continue;
            float d=patch_distance(a,points[j],m);
            if(d>=best.back().first)continue;
            int k=best.size()-1;
            while(k>0 && best[k-1].first>d){best[k]=best[k-1];--k;}
            best[k]={d,j};
        }
        return best;
    }
    void size_neighborhoods(const Metric &m) {
        vector<float> radii;radii.reserve(points.size());
        for(auto &a:points) {
            a.radius=nearest(a,m)[3].first;if(a.radius<1e27f)radii.push_back(a.radius);
        }
        if(radii.size()<9)return;
        ready=true;
        auto mid=radii.begin()+radii.size()/2;std::nth_element(radii.begin(),mid,radii.end());
        float median=*mid;
        for(auto &a:points)a.radius=std::clamp(a.radius,std::max(.02f,.63f*median),std::max(.02f,1.75f*median));
    }
    float match(const PatchCloud &small,const Metric &m) const {
        vector<float> values,local;
        int first=-1;bool diverse=false;
        for(const auto &a:small.points) {
            auto nb=nearest(a,m);
            if(nb[3].second<0)continue;
            float relative=0,sum=0;
            for(auto [d,i]:nb) {relative+=d/std::max(.02f,points[i].radius);sum+=d;}
            values.push_back(.25f*relative);
            if(first<0)first=nb[0].second;
            else diverse|=points[first].independent(points[nb[0].second]);
            auto own=small.nearest(a,m);
            if(own[1].second>=0)local.push_back(.5f*sum/std::max(.02f,own[0].first+own[1].first));
        }
        if(values.size()<3 || !diverse)return 10;
        std::sort(values.begin(),values.end());
        float score=.7f*values[values.size()/2]+.3f*values[int(.82*(values.size()-1))];
        if(local.size()>=5) {
            auto mid=local.begin()+local.size()/2;std::nth_element(local.begin(),mid,local.end());
            if(*mid>1.38f)score+=std::min(2.f,2.f*(*mid-1.38f));
        }
        return score;
    }
};
inline void patch_reconciliation(vector<int> &labels,const vector<Profile> &p,const Clusterer &f,
                                 const PatchBank &windows,const RivalBins &rival) {
    const int n=f.bins.size();if(n<2)return;
    vector<Profile> centers(n);
    for(int i=0;i<int(labels.size());++i)if(labels[i]>=0)centers[labels[i]].add(p[i]);
    vector<vector<int>> candidates(n);
    vector<uint8_t> needed(n);
    Nearby near(f.keys);near.rebuild(centers);
    vector<int> neighbors;
    int small_count=0;
    for(int i=0;i<n;++i) {
        const auto &a=centers[i];
        if(!a.bp || a.bp>205000 || !a.dweight)continue;
        near.lookup(a,n,neighbors);
        vector<std::pair<float,int>> ranked;
        for(int j:neighbors) {
            const auto &b=centers[j];
            if(b.bp<190000 || a.bp>.105f*b.bp || !b.dweight || rival.strength(i,j)>.34f)continue;
            auto g=f.m.compare(a,b);
            if(g.comp>28.f || g.shape>5.f || g.scale>11.f)continue;
            ranked.emplace_back(f.m.energy(g),j);
        }
        std::sort(ranked.begin(),ranked.end());
        for(int k=0;k<std::min<int>(5,ranked.size());++k) {
            candidates[i].push_back(ranked[k].second);needed[ranked[k].second]=2;
        }
        if(!ranked.empty()){needed[i]=std::max<uint8_t>(needed[i],1);++small_count;}
    }
    if(!small_count)return;
    vector<PatchCloud> cloud(n);
    for(int i=0;i<int(p.size());++i) {
        int id=labels[i];if(id<0 || !needed[id])continue;
        auto &points=cloud[id].points;
        if(windows.start[i]==windows.start[i+1]) {
            if(p[i].valid>=1400)points.push_back({&p[i].x,i,0,p[i].cn});
        } else for(int k=windows.start[i];k<windows.start[i+1];++k) {
            const auto &w=windows.points[k];if(w.cn<2.2f)points.push_back({&w.x,i,w.position,w.cn});
        }
    }
    #pragma omp parallel for schedule(dynamic,1)
    for(int j=0;j<n;++j) {
        cloud[j].trim(needed[j]==2?160:30);
        if(needed[j]==2 && cloud[j].points.size()>=12)cloud[j].size_neighborhoods(f.m);
    }
    vector<int> dst(n,-1);vector<float> confidence(n,0);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<n;++i) {
        if(candidates[i].empty() || cloud[i].points.size()<3)continue;
        float first=100,second=100;int best=-1;
        for(int j:candidates[i])if(cloud[j].ready) {
            float score=cloud[j].match(cloud[i],f.m);
            auto g=f.m.compare(centers[i],centers[j]);
            score+=.028f*g.shape+.016f*g.scale;
            if(score<first){second=first;first=score;best=j;}
            else second=std::min(second,score);
        }
        if(best<0 || first+.37f>second)continue;
        auto g=f.m.compare(centers[i],centers[best]);
        bool covered=false;for(int s=0;s<f.m.ns;++s)covered|=centers[i].cov[s]>.75f;
        float limit=covered?1.71f:1.23f;
        if(cloud[i].points.size()<5)limit-=.13f;
        if(g.comp>17.f || g.shape>2.6f || g.scale>4.3f || first>limit)continue;
        dst[i]=best;confidence[i]=limit-first;
        if(f.verbose) {
            #pragma omp critical
            std::cerr<<"domain match "<<i<<" -> "<<best<<" local distance "<<first<<'\n';
        }
    }
    vector<int> order;for(int i=0;i<n;++i)if(dst[i]>=0)order.push_back(i);
    std::sort(order.begin(),order.end(),[&](int i,int j){return confidence[i]>confidence[j];});
    vector<int64_t> added(n);
    for(int i:order) {
        int j=dst[i];
        if(added[i] || dst[j]>=0 || added[j]+centers[i].bp>.11*centers[j].bp)dst[i]=-1;
        else added[j]+=centers[i].bp;
    }
    for(int &id:labels) if(id>=0 && dst[id]>=0)id=dst[id];
}
} // namespace sw
