#pragma once
#include "metric.hpp"
#include <queue>

namespace sw {
constexpr int KeyComp=9;
using Key=array<float,KeyComp+MaxSamples>;
struct Coordinates {
    array<int,KeyComp> component{};
    int ns;
    explicit Coordinates(const vector<Profile> &p,int samples):ns(samples) {
        array<double,Dims> sum{},squares{};
        double total=0;
        for(const auto &a:p) {
            double w=std::min<int64_t>(a.bp,100000);
            total+=w;
            for(int j=0;j<Dims;++j) {
                sum[j]+=w*a.x[j];squares[j]+=w*square(a.x[j]);
            }
        }
        array<int,Dims> ord;
        std::iota(ord.begin(),ord.end(),0);
        for(int j=0;j<Dims;++j) squares[j]-=sum[j]*sum[j]/std::max(1.,total);
        std::stable_sort(ord.begin(),ord.end(),[&](int a,int b){return squares[a]>squares[b];});
        std::copy_n(ord.begin(),KeyComp,component.begin());
    }
    Key operator()(const Profile &p) const {
        Key k{};
        for(int j=0;j<KeyComp;++j) k[j]=p.x[component[j]];
        for(int s=0;s<ns;++s) k[KeyComp+s]=7.5f*std::log1p(square(p.cov[s]));
        return k;
    }
};
class BoxTree {
    struct Node { Key lo{},hi{}; int begin,end,left=-1,right=-1; };
    vector<Node> nodes;
    vector<int> ids;
    int first=0,last=0;
    int build(const vector<Key> &p,int begin,int end) {
        int idx=nodes.size();nodes.emplace_back();
        Node &n=nodes.back();n.begin=begin;n.end=end;
        n.lo=p[ids[begin]];n.hi=n.lo;
        for(int k=begin+1;k<end;++k) for(int j=first;j<last;++j) {
            n.lo[j]=std::min(n.lo[j],p[ids[k]][j]);
            n.hi[j]=std::max(n.hi[j],p[ids[k]][j]);
        }
        if(end-begin<=14) return idx;
        int split=first;
        for(int j=first+1;j<last;++j)
            if(n.hi[j]-n.lo[j]>n.hi[split]-n.lo[split]) split=j;
        int mid=(begin+end)/2;
        std::nth_element(ids.begin()+begin,ids.begin()+mid,ids.begin()+end,[&](int a,int b){
            return p[a][split]!=p[b][split] ? p[a][split]<p[b][split] : a<b;
        });
        int left=build(p,begin,mid),right=build(p,mid,end);
        nodes[idx].left=left;nodes[idx].right=right;
        return idx;
    }
    float bound(const Node &n,const float *p) const {
        float v=0;
        for(int j=first;j<last;++j) {
            float d=std::max({0.f,n.lo[j]-p[j],p[j]-n.hi[j]});
            v+=d*d;
        }
        return v;
    }
public:
    void reset(const vector<Key> &p,int lo,int hi) {
        nodes.clear();ids.resize(p.size());std::iota(ids.begin(),ids.end(),0);
        first=lo;last=hi;
        if(!ids.empty() && first<last) build(p,0,ids.size());
    }
    void query(const float *p,int count,vector<int> &out) const {
        if(nodes.empty()) return;
        using Item=std::pair<float,int>;
        thread_local vector<Item> queue;
        queue.clear();queue.emplace_back(0,0);
        auto insert=[&](float distance,int idx) {
            queue.emplace_back(distance,idx);std::push_heap(queue.begin(),queue.end(),std::greater<Item>());
        };
        int added=0;
        while(!queue.empty() && added<count) {
            int i=queue.front().second;std::pop_heap(queue.begin(),queue.end(),std::greater<Item>());queue.pop_back();
            const auto &n=nodes[i];
            if(n.left<0) {
                out.insert(out.end(),ids.begin()+n.begin,ids.begin()+n.end);added+=n.end-n.begin;
            } else {
                insert(bound(nodes[n.left],p),n.left);
                insert(bound(nodes[n.right],p),n.right);
            }
        }
    }
};
struct Nearby {
    const Coordinates &coords;
    BoxTree all,depth,seq;
    int built=0,depths=0;
    static constexpr int flat=144;
    explicit Nearby(const Coordinates &keys):coords(keys) {}
    void rebuild(const vector<Profile> &profiles) {
        built=profiles.size();
        if(built<=flat) return;
        vector<Key> p; p.reserve(built);
        for(auto &v:profiles) p.push_back(coords(v));
        depths=coords.ns;
        all.reset(p,0,KeyComp+depths);
        if(depths) depth.reset(p,KeyComp,KeyComp+depths);
        seq.reset(p,0,KeyComp);
    }
    void search(const float *k,bool measured,int size,vector<int> &out) const {
        out.clear();
        if(built<=flat) {
            out.resize(size);std::iota(out.begin(),out.end(),0);
            return;
        }
        all.query(k,52,out);
        if(depths && measured) depth.query(k,24,out);
        seq.query(k,20,out);
        thread_local vector<uint32_t> visited;
        thread_local uint32_t stamp=0;
        if(int(visited.size())<size)visited.resize(size);
        if(++stamp==0){std::fill(visited.begin(),visited.end(),0);++stamp;}
        int kept=0;
        for(int id:out) if(visited[id]!=stamp){visited[id]=stamp;out[kept++]=id;}
        out.resize(kept);
        for(int i=built;i<size;++i) out.push_back(i);
    }
    void lookup(const Profile &q,int size,vector<int> &out) const {
        Key k{};
        if(built>flat)k=coords(q);
        search(k.data(),q.dweight>0,size,out);
    }
};
} // namespace sw
