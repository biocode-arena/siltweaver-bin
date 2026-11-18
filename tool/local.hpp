#pragma once
#include "modes.hpp"

namespace sw {
struct Choice { int id=-1;float score=1e30f; };
constexpr int Shortlist=7;
using Choices=array<Choice,Shortlist>;
struct LocalMoments {
    Signature mu{},half[2]{};
    array<Signature,Dims> cov{};
    float n=0,cn=0;
    void learn(const vector<int> &ids,const vector<Profile> &p,const Profile &center,const Metric &metric) {
        double weight[2]{},w2=0,cn_sum=0;
        vector<float> weights;
        weights.reserve(ids.size());
        for(int i:ids) {
            const auto &a=p[i];auto d=metric.compare(a,center,true);
            float w=1.f/(a.cn+.16f)/std::sqrt(std::max({1.f,d.comp/4.5f,d.shape/5.5f,d.scale/18.f}));
            weights.push_back(w);
            int f=mix64(i+1981)&1;weight[f]+=w;w2+=square(w);cn_sum+=w*a.cn;
            for(int k=0;k<Dims;++k)half[f][k]+=w*a.x[k];
        }
        double total=weight[0]+weight[1];
        if(weight[0]<1e-8 || weight[1]<1e-8) return;
        n=sq(total)/w2;cn=cn_sum/total;
        for(int k=0;k<Dims;++k) {
            mu[k]=(half[0][k]+half[1][k])/total;
            for(int f=0;f<2;++f)half[f][k]/=weight[f];
        }
        constexpr float floor[]={.095f,.34f,.75f};
        for(int t=0;t<int(ids.size());++t) {
            const auto &a=p[ids[t]];Signature z;
            for(int h=0;h<3;++h) {
                float inv=1.f/std::sqrt(a.cn+floor[h]);
                for(int k=metric.sign.bounds[h];k<metric.sign.bounds[h+1];++k)z[k]=(a.x[k]-mu[k])*inv;
            }
            float w=weights[t]/total;
            for(int j=0;j<Dims;++j) {
                float y=z[j]*w;
                for(int k=0;k<=j;++k)cov[j][k]+=y*z[k];
            }
        }
    }
};
struct LocalPair {
    int a=0,b=0;
    Signature axis{};
    float gap=0,offset=0,va=1,vb=1,cn=0,floor=.2f,strength=0;
    void learn(int a0,int b0,const LocalMoments &pa,const LocalMoments &pb,const Metric &metric) {
        a=a0;b=b0;
        if(std::min(pa.n,pb.n)<6 || pa.n+pb.n<38) return;
        double wa=std::min(100.f,pa.n)/(std::min(100.f,pa.n)+std::min(100.f,pb.n));
        cn=.5f*(pa.cn+pb.cn);
        constexpr float intrinsic[]={.095f,.34f,.75f};
        Signature scale{};
        for(int g=0;g<3;++g)for(int j=metric.sign.bounds[g];j<metric.sign.bounds[g+1];++j)
            scale[j]=std::sqrt(cn+intrinsic[g]);
        double mat[Dims][Dims]{};
        double shrink=.22+std::min(.8,13./std::min(pa.n,pb.n));
        for(int j=0;j<Dims;++j)for(int k=0;k<=j;++k) {
            double c=wa*pa.cov[j][k]+(1-wa)*pb.cov[j][k];
            if(j==k)c+=shrink*std::max(c,.075*metric.sign.effective/Dims)+1e-7;
            c*=scale[j]*scale[k];
            for(int h=0;h<k;++h)c-=mat[j][h]*mat[k][h];
            mat[j][k]=(j==k)?std::sqrt(std::max(1e-10,c)):c/mat[k][k];
        }
        double y[Dims];
        for(int j=0;j<Dims;++j) {
            double t=pb.mu[j]-pa.mu[j];
            for(int h=0;h<j;++h)t-=mat[j][h]*y[h];
            y[j]=t/mat[j][j];
        }
        for(int j=Dims-1;j>=0;--j) {
            double t=y[j];
            for(int h=j+1;h<Dims;++h)t-=mat[h][j]*axis[h];
            axis[j]=t/mat[j][j];
        }
        float dfold[2]{};
        for(int j=0;j<Dims;++j) {
            float v=axis[j];gap+=v*(pb.mu[j]-pa.mu[j]);offset+=.5f*v*(pa.mu[j]+pb.mu[j]);
            for(int f=0;f<2;++f)dfold[f]+=v*(pb.half[f][j]-pa.half[f][j]);
        }
        if(gap<.05f) return;
        double ca=0,cb=0,sum=0,floors=0;
        for(int h=0;h<3;++h)for(int j=metric.sign.bounds[h];j<metric.sign.bounds[h+1];++j) {
            double mul=axis[j]*scale[j];
            double w=square(axis[j])*(wa*pa.cov[j][j]+(1-wa)*pb.cov[j][j]);
            sum+=w;floors+=intrinsic[h]*w;
            for(int k=0;k<=j;++k) {
                double d=(j==k?1.:2.)*mul*axis[k]*scale[k];
                ca+=d*pa.cov[j][k];cb+=d*pb.cov[j][k];
            }
        }
        floor=floors/std::max(sum,1e-9);
        // Share most of the projected variance to avoid a diffuse population
        // absorbing a narrow one when its training set is small.
        double v=.5*(ca+cb)+.19*gap;
        va=.34*ca+.66*v+.03;vb=.34*cb+.66*v+.03;
        float agree=std::clamp(1.6f*std::min(dfold[0],dfold[1])/gap,0.f,1.f);
        strength=.86f*agree*std::clamp((std::min(pa.n,pb.n)-4)/42.f,.14f,1.f);
    }
    float difference(int from,const Profile &p) const {
        float t=-offset;
        #pragma omp simd reduction(+:t)
        for(int k=0;k<Dims;++k)t+=axis[k]*p.x[k];
        float len=(p.cn+floor)/(cn+floor);
        float da=square(t+.5f*gap)/(va*len),db=square(t-.5f*gap)/(vb*len);
        float ll=7.f*(std::log1p(da/6.f)-std::log1p(db/6.f))+std::log(va/vb);
        return from==a ? -ll:ll;
    }
};
inline int local_scores(const vector<Profile> &p,const Clusterer &f,const vector<int> &label,
                        const vector<Choices> &base,vector<Choices> &adjusted) {
    int n=f.bins.size();
    if(n<2)return 0;
    struct Support {int observations=0;int64_t bp=0;};
    std::unordered_map<uint64_t,Support> potential;
    vector<vector<int>> subject(n);
    for(int i=0;i<int(p.size());++i) {
        int id=label[i];if(id<0)continue;
        subject[id].push_back(i);
        float best=1e30f;
        for(auto c:base[i])if(c.id>=0)best=std::min(best,c.score);
        for(auto c:base[i]) {
            if(c.id<0)break;
            if(c.id==id || c.score>best+21.f)continue;
            auto &s=potential[pair_id(c.id,id)];++s.observations;s.bp+=std::min<int64_t>(p[i].bp,30000);
        }
    }
    vector<std::pair<int64_t,uint64_t>> ranked;
    for(auto &[key,v]:potential)if(v.observations>=6 && v.bp>=9000)
        ranked.emplace_back(-v.bp,key);
    std::sort(ranked.begin(),ranked.end());
    vector<int> degree(n);
    vector<uint64_t> pairs;
    for(auto [neg,key]:ranked) {
        int a=key>>32,b=uint32_t(key);
        if(degree[a]>=10 || degree[b]>=10 || std::min(subject[a].size(),subject[b].size())<6)continue;
        ++degree[a];++degree[b];pairs.push_back(key);
    }
    if(pairs.empty())return 0;
    vector<int> stat(n,-1),ids;
    for(int j=0;j<n;++j)if(degree[j]){stat[j]=ids.size();ids.push_back(j);}
    vector<LocalMoments> moments(ids.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=0;t<int(ids.size());++t)moments[t].learn(subject[ids[t]],p,f.bins[ids[t]],f.m);
    vector<LocalPair> model(pairs.size());
    std::unordered_map<uint64_t,int> index;
    index.reserve(pairs.size());
    for(int j=0;j<int(pairs.size());++j)index.emplace(pairs[j],j);
    #pragma omp parallel for schedule(static)
    for(int t=0;t<int(pairs.size());++t) {
        int a=pairs[t]>>32,b=uint32_t(pairs[t]);
        model[t].learn(a,b,moments[stat[a]],moments[stat[b]],f.m);
    }
    const auto &lookup=index;
    adjusted=base;
    #pragma omp parallel for schedule(static)
    for(int i=0;i<int(p.size());++i) {
        int anchor=label[i];if(anchor<0 || !degree[anchor])continue;
        float anchcomp=-1,anchorcost=1e30f;
        for(auto c:base[i])if(c.id==anchor)anchorcost=c.score;
        if(anchorcost>=1e29f)continue;
        for(auto &c:adjusted[i]) {
            if(c.id<0)break;
            if(anchor==c.id || std::abs(anchorcost-c.score)>32.f)continue;
            auto it=lookup.find(pair_id(anchor,c.id));if(it==lookup.end())continue;
            const auto &local=model[it->second];
            if(local.strength<.02f)continue;
            if(anchcomp<0)anchcomp=f.m.cw*std::log1p(.72f*f.m.compare(p[i],f.bins[anchor],true).comp);
            float before=f.m.cw*std::log1p(.72f*f.m.compare(p[i],f.bins[c.id],true).comp)-anchcomp;
            float after=local.difference(anchor,p[i]);
            c.score+=local.strength*std::clamp(after-before,-16.f,16.f);
        }
    }
    return pairs.size();
}
} // namespace sw
