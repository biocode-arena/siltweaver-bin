#pragma once
#include "contacts.hpp"
#include "signature.hpp"

namespace sw {
struct Profile {
    Signature x{};
    Samples cov{};
    int64_t bp=0,valid=0;
    int members=0;
    double dweight=0;
    float cn=0,dn=0,gc=.5f;
    void uncertainty() {
        cn=std::pow(float(RefLen)/std::max<int64_t>(valid,1),.83f);
        dn=55.f/std::max(1.,dweight);
    }
    void add(const Profile &v) {
        if(!bp){*this=v;return;}
        bp+=v.bp;valid+=v.valid;members+=v.members;
        float f=double(v.valid)/std::max<int64_t>(valid,1);
        gc+=f*(v.gc-gc);
        for(int j=0;j<Dims;++j) x[j]+=f*(v.x[j]-x[j]);
        dweight+=v.dweight;
        if(v.dweight) {
            f=v.dweight/dweight;
            for(int j=0;j<MaxSamples;++j) cov[j]+=f*(v.cov[j]-cov[j]);
        }
        uncertainty();
    }
};
inline Profile individual(const Contig &c,int ns) {
    Profile p;p.bp=std::max(1,c.len);p.members=1;p.x=c.x;p.valid=c.usable;p.gc=c.gc;
    float dispersion=0,obs=0;
    for(int s=0;s<ns;++s) {
        p.cov[s]=std::sqrt(c.depth[s]);
        if(c.depth[s]>.1) {dispersion+=std::min(12.f,c.variance[s]/c.depth[s]);++obs;}
    }
    p.dweight=c.has_depth ? p.bp/std::clamp(dispersion/(1.3f*std::max(1.f,obs)),.75f,8.f) : 0;
    p.uncertainty();
    return p;
}
// Interpolate the natural log on each binary exponent interval. A 512-entry
// table bounds the interpolation error below 0.0000005 on [1, 2].
struct PositiveLog {
    array<std::pair<float,float>,512> table{};
    PositiveLog() {
        for(int j=0;j<512;++j) {
            double a=std::log1p(j/512.),b=std::log1p((j+1)/512.);
            table[j]={a,(b-a)/16384.};
        }
    }
    float one_plus(float x) const {
        if constexpr (!std::numeric_limits<float>::is_iec559 || sizeof(float)!=4)return std::log1p(x);
        float v=1.f+x;
        uint32_t bits;std::memcpy(&bits,&v,sizeof(bits));
        auto [base,slope]=table[(bits>>14)&511];
        return (int(bits>>23)-127)*.69314718056f+base+slope*float(bits&16383);
    }
};
inline const PositiveLog positive_log;
struct Gap { float comp=0,shape=0,scale=0,relative=0; };
struct Metric {
    const SignatureModel &sign;
    int ns;
    float independent, common;
    float cw;
    explicit Metric(const SignatureModel &sig,int samples) :
        sign(sig),ns(samples),independent(samples>1?.018f:0.f),common(.032f),
        cw(std::clamp(.66f*sig.effective+2.f,5.f,23.f)) {}
    struct Error {float diff,mean2,sampling;};
    static float fit_noise(const vector<Error> &obs,float def,float low,float high) {
        if(obs.size()<40) return def;
        for(int k=0;k<13;++k) {
            float tau=.5f*(low+high);
            int inside=0;
            for(const auto &e:obs) inside+=e.diff<.55f*(e.sampling+tau*tau*e.mean2);
            if(inside*2<int(obs.size())) low=tau;else high=tau;
        }
        return .5f*(low+high);
    }
    void calibrate(const vector<Profile> &p,const vector<Contact> &edges) {
        vector<Error> axis,scale;
        for(size_t i=0;i<edges.size();i+=std::max<size_t>(1,edges.size()/50000)) {
            const Contact &e=edges[i];
            if(e.overlap<31 && e.pairs<2.5) continue;
            const Profile &a=p[e.a>>1],&b=p[e.b>>1];
            if(std::min(a.bp,b.bp)<2500 || !a.dweight || !b.dweight) continue;
            float mm=0,dm=0,noise=a.dn+b.dn;
            for(int s=0;s<ns;++s) {
                float m=.5f*(a.cov[s]+b.cov[s]),d=a.cov[s]-b.cov[s];
                mm+=m*m;dm+=d*m;
            }
            if(mm<.3f || std::abs(dm/mm)>.42f) continue;
            float ratio=dm/mm;
            scale.push_back({ratio*ratio,1,noise/mm});
            if(ns<2) continue;
            for(int s=0;s<ns;++s) {
                float m=.5f*(a.cov[s]+b.cov[s]);
                float rest=1-m*m/mm;
                if(m<.4f || rest<.12f) continue;
                float d=a.cov[s]-b.cov[s]-ratio*m;
                axis.push_back({d*d/rest,m*m,noise});
            }
        }
        common=fit_noise(scale,common,.013f,.16f);
        if(ns>1) independent=fit_noise(axis,independent,.009f,.12f);
    }
    Gap compare(const Profile &a,const Profile &b,bool prediction=false,float copy=1) const {
        Gap g;
        float noise=a.cn+(prediction?std::min(b.cn,.10f):b.cn);
        constexpr float floor[3]={.095f,.34f,.75f};
        for(int h=0;h<3;++h) {
            float d2=0;
            #pragma omp simd reduction(+:d2)
            for(int k=sign.bounds[h];k<sign.bounds[h+1];++k) {
                float d=a.x[k]-b.x[k];d2+=d*d;
            }
            g.comp+=d2/(noise+floor[h]);
        }
        g.comp/=sign.effective;
        if(!a.dweight || !b.dweight || ns==0) return g;
        float obs=a.dn+(prediction?std::min(b.dn,.002f):b.dn)+.00018f;
        if(ns==1) {
            float d=a.cov[0]-copy*b.cov[0], m=.5f*(a.cov[0]+copy*b.cov[0]);
            g.scale=d*d/(obs+square(common*m));
            g.relative=d/(m+.02f);
            return g;
        }
        float dd=0,dm=0,mm=0;
        #pragma omp simd reduction(+:dd,dm,mm)
        for(int s=0;s<ns;++s) {
            float d=a.cov[s]-copy*b.cov[s],m=.5f*(a.cov[s]+copy*b.cov[s]);
            float inv=1.f/(obs+square(independent*m));
            dd+=d*d*inv;dm+=d*m*inv;mm+=m*m*inv;
        }
        if(mm>1e-6f) {
            float along=dm*dm/mm;
            g.shape=std::max(0.f,dd-along)/std::max(1,ns-1);
            g.scale=along/(1+mm*common*common);
            g.relative=dm/mm;
        }
        return g;
    }
    float energy(const Gap &g) const {
        return cw*positive_log.one_plus(.72f*g.comp)+5.2f*positive_log.one_plus(.26f*g.scale)
               +(ns>1 ? (ns+3.f)*positive_log.one_plus(.58f*g.shape) : 0.f);
    }
};

struct Groups {
    vector<int> parent;
    vector<Profile> centers;
    explicit Groups(const vector<Profile> &p):parent(p.size()),centers(p) {
        std::iota(parent.begin(),parent.end(),0);
    }
    int find(int i) {
        int r=i;
        while(r!=parent[r]) r=parent[r];
        while(i!=r) {int next=parent[i];parent[i]=r;i=next;}
        return r;
    }
    void join(int i,int j) {
        if(centers[i].bp<centers[j].bp) std::swap(i,j);
        centers[i].add(centers[j]);parent[j]=i;
    }
};

inline void contact_weights(vector<Contact> &e,int contigs) {
    vector<float> sum(2*contigs,0);
    for(auto &v:e) {
        float overlap=v.overlap>=64?3.7f:(v.overlap>=31?3.05f:(v.overlap>=23?1.85f:(v.overlap?1.3f:0.f)));
        v.trust=overlap+std::min(5.f,1.92f*std::log1p(v.pairs))+
                        std::min(1.65f,.54f*std::log1p(v.indirect));
        if(v.overlap>=31 || v.pairs>=1) {sum[v.a]+=v.trust;sum[v.b]+=v.trust;}
    }
    for(auto &v:e) {
        float ratio=std::max(sum[v.a],sum[v.b])/std::max(v.trust,.10f);
        v.trust/=1.f+.36f*std::log(std::max(1.f,ratio));
    }
}
struct Units {
    vector<Profile> p;
    vector<int> unit;
    Units(const vector<Profile> &contigs,const vector<Contact> &edges,const Metric &metric) {
        Groups g(contigs);
        vector<int> order;
        for(int k=0;k<int(edges.size());++k) {
            const auto &e=edges[k];
            if(e.trust>=1.9f && (e.overlap>=29 || e.pairs>=1.45f)) order.push_back(k);
        }
        std::stable_sort(order.begin(),order.end(),[&](int x,int y){return edges[x].trust>edges[y].trust;});
        for(int k:order) {
            const auto &e=edges[k];
            int i=g.find(e.a>>1),j=g.find(e.b>>1);
            if(i==j) continue;
            float f=std::clamp(.66f+.15f*e.trust,.85f,1.85f);
            const auto &u=g.centers[i],&v=g.centers[j];
            if(std::min(u.bp,v.bp)>160000) f*=.70f;
            auto d=metric.compare(u,v);
            if(d.shape>6.2f*f || d.scale>16.f*f || d.comp>11.f*f) continue;
            if(d.comp>5.f*f && (d.shape>2.5f*f || d.scale>4.f*f)) continue;
            g.join(i,j);
        }
        unit.resize(contigs.size());
        vector<int> which(contigs.size(),-1);
        for(int i=0;i<int(contigs.size());++i) {
            int root=g.find(i);
            if(which[root]<0) {which[root]=p.size();p.push_back(g.centers[root]);}
            unit[i]=which[root];
        }
    }
};
} // namespace sw
