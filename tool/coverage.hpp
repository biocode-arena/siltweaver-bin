#pragma once
#include "cluster.hpp"

namespace sw {
struct Regression {
    double xx=0,xy=0,yy=0,w=0,x=0,y=0,w2=0;
    void add(double u,double v,double z) {
        xx+=z*u*u;xy+=z*u*v;yy+=z*v*v;
        w+=z;w2+=z*z;x+=z*u;y+=z*v;
    }
    float slope(bool center) const {
        double dx=xx,dy=xy;
        if(center && w){dx-=x*x/w;dy-=x*y/w;}
        return std::clamp(dy/(std::max(0.,dx)+.000065*w+.00001),-4.5,4.5);
    }
    float strength(bool center) const {
        if(w<=0 || w*w<std::max(10.,8*w2))return 0;
        double vx=xx,vy=yy,c=xy;
        if(center){vx-=x*x/w;vy-=y*y/w;c-=x*y/w;}
        return c*c/std::max(1e-12,vx*vy);
    }
};
inline float validated_slope(const array<Regression,2> &fit,bool center) {
    float a=fit[0].slope(center),b=fit[1].slope(center);
    if(a*b<=0 || std::min(std::abs(a),std::abs(b))<.22f)return 0;
    float r2=std::min(fit[0].strength(center),fit[1].strength(center));
    if(r2<.047f)return 0;
    float small=std::min(std::abs(a),std::abs(b)),big=std::max(std::abs(a),std::abs(b));
    if(small<.28f*big)return 0;
    return .5f*(a+b)*std::clamp(2.4f*r2+.38f,.45f,.94f);
}
inline void correct_library_bias(vector<Profile> &p,const vector<Contact> &links,int ns) {
    // Learn a local derivative of log coverage with respect to GC in broad
    // GC ranges. Differences across a physical edge cancel genome abundance.
    array<array<array<Regression,2>,4>,MaxSamples> fit{};
    int used=0;
    for(size_t k=0;k<links.size();k+=std::max<size_t>(1,links.size()/140000)) {
        const auto &e=links[k];
        if(e.trust<2.f || (e.overlap<31 && e.pairs<2))continue;
        const auto &a=p[e.a>>1],&b=p[e.b>>1];
        if(std::min(a.bp,b.bp)<1850 || !a.dweight || !b.dweight)continue;
        float x=a.gc-b.gc,mid=.5f*(a.gc+b.gc);
        if(std::abs(x)>.20f || std::abs(x)<.004f)continue;
        int fold=mix64(uint64_t(e.a>>1)*9161+uint32_t(e.b>>1))&1;
        for(int s=0;s<ns;++s) {
            float m=.5f*(a.cov[s]+b.cov[s]);
            if(m<.8f || std::min(a.cov[s],b.cov[s])<.25f)continue;
            float y=std::log((a.cov[s]+.05f)/(b.cov[s]+.05f));
            if(std::abs(y)>.48f)continue;
            float w=std::min(150.f,1.f/((a.dn+b.dn)/(m*m)+.004f));
            for(int g=0;g<4;++g) {
                float central=.275f+.15f*g;
                float nearby=std::max(0.f,1.f-std::abs(mid-central)/.22f);
                if(nearby>.1f)fit[s][g][fold].add(x,y,w*nearby);
            }
        }
        ++used;
    }
    if(used<120)return;
    array<array<float,4>,MaxSamples> slopes{};bool any=false;
    for(int s=0;s<ns;++s) for(int g=0;g<4;++g) {
        slopes[s][g]=validated_slope(fit[s][g],false);any|=slopes[s][g]!=0;
    }
    if(!any)return;
    #pragma omp parallel for schedule(static)
    for(int i=0;i<int(p.size());++i) {
        auto &a=p[i];float variance=0;int measured=0;
        for(int s=0;s<ns;++s) {
            float response=0;
            for(int g=0;g<4;++g) {
                float lo=g==0?0.f:.20f+.15f*g,hi=g==3?1.f:.35f+.15f*g;
                response+=slopes[s][g]*(std::clamp(a.gc,lo,hi)-std::clamp(.5f,lo,hi));
            }
            float factor=std::exp(-std::clamp(response,-.72f,.72f));
            if(a.cov[s]>.2f){variance+=square(factor);++measured;}
            a.cov[s]*=factor;
        }
        if(measured)a.dweight/=variance/measured;
        a.uncertainty();
    }
}
struct BinCoverage {
    Metric metric;
    Samples slope{};
    bool trend=false;
    static constexpr int levels=13;
    array<float,levels> norm{};
    explicit BinCoverage(const Metric &m):metric(m){}
    static float error_at(int k) {return std::ldexp(.00015f,k);}
    static int level(float error) {
        int exp=0;std::frexp(error/.000106f,&exp);return std::clamp(exp-1,0,levels-1);
    }
    void adjust(Profile &ref,float gc) const {
        float delta=std::clamp(gc-ref.gc,-.17f,.17f);
        for(int s=0;s<metric.ns;++s) ref.cov[s]*=std::exp(std::clamp(delta*slope[s],-.38f,.38f));
    }
    void learn(const vector<int> &ids,const vector<Profile> &p,const Profile &b,const Metric &global) {
        if(ids.size()<16 || !b.dweight)return;
        int step=std::max<size_t>(1,ids.size()/1400);
        array<array<Regression,2>,MaxSamples> r{};
        for(int k=0;k<int(ids.size());k+=step) {
            const auto &a=p[ids[k]];if(!a.dweight)continue;
            int h=mix64(ids[k]+631)&1;
            for(int s=0;s<global.ns;++s) {
                if(b.cov[s]<.7f || a.cov[s]<.25f)continue;
                float y=std::log((a.cov[s]+.05f)/(b.cov[s]+.05f));
                if(std::abs(y)>.44f)continue;
                float w=std::min(180.f,1.f/(a.dn/square(b.cov[s])+.003f));
                r[s][h].add(a.gc-b.gc,y,w);
            }
        }
        for(int s=0;s<global.ns;++s){
            slope[s]=validated_slope(r[s],true);trend|=slope[s]!=0;
        }
        vector<Metric::Error> scales,shapes;
        for(int k=0;k<int(ids.size());k+=step) {
            const auto &a=p[ids[k]];if(!a.dweight)continue;
            Profile ref=b;if(trend)adjust(ref,a.gc);
            float mm=0,dm=0,noise=a.dn+ref.dn+.00018f;
            for(int s=0;s<global.ns;++s) {
                float m=.5f*(a.cov[s]+ref.cov[s]);mm+=m*m;dm+=m*(a.cov[s]-ref.cov[s]);
            }
            if(mm<.25f || std::abs(dm/mm)>.52f)continue;
            float ratio=dm/mm;scales.push_back({ratio*ratio,1.f,noise/mm});
            for(int s=0;s<global.ns && global.ns>1;++s) {
                float d=a.cov[s]-ref.cov[s],m=.5f*(a.cov[s]+ref.cov[s]);
                float rest=1-m*m/mm;
                if(rest>.12f && m>.4f) shapes.push_back({square(d-ratio*m)/rest,m*m,noise});
            }
        }
        float w=scales.size()/(scales.size()+50.f);
        auto shrink=[&](float fitted,float initial) {
            return std::sqrt(w*square(fitted)+(1-w)*square(initial));
        };
        metric.common=shrink(Metric::fit_noise(scales,global.common,.010f,.22f),global.common);
        if(global.ns>1)
            metric.independent=shrink(Metric::fit_noise(shapes,global.independent,.007f,.17f),global.independent);
        for(int k=0;k<levels;++k) {
            float err=error_at(k)+std::min(b.dn,.002f)+.00018f;
            double volume=1,old=0,now=0;
            for(int s=0;s<global.ns;++s) {
                float m2=square(b.cov[s]);
                float v0=err+square(global.independent)*m2,v1=err+square(metric.independent)*m2;
                volume*=v1/v0;now+=m2/v1;old+=m2/v0;
            }
            volume*=(1+now*square(metric.common))/(1+old*square(global.common));
            norm[k]=std::clamp(.78*std::log(volume),-5.,8.);
        }
    }
};
} // namespace sw
