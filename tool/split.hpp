#pragma once
#include "modes.hpp"

namespace sw {
constexpr int JointDims=Dims+MaxSamples;
using Axis=array<float,JointDims>;
struct LinePoint {float z,var,w;};
struct Component1D {float mean=0,extra=0,prob=1;};
struct Mixture1D {
    array<Component1D,2> c{};
    float gain=0,overlap=1,sep=0;
};
inline float student(float z,float obs,const Component1D &c,float &influence) {
    float v=std::max(1e-8f,obs+c.extra);
    float base=1.f+square(z-c.mean)/(7.f*v);
    influence=(8.f/7.f)/base;
    float inv=1.f/(base*base);
    return c.prob*inv*inv/std::sqrt(v);
}
inline double fit_scalar(const vector<LinePoint> &p,array<Component1D,2> &c,int k,int rounds) {
    double ll=0;
    for(int pass=0;pass<=rounds;++pass) {
        double mass[2]{},weight[2]{},loc[2]{},den[2]{},num[2]{};
        ll=0;
        for(auto &a:p) {
            float h[2],pr[2]{};
            for(int j=0;j<k;++j) pr[j]=student(a.z,a.var,c[j],h[j]);
            float total=std::max(1e-32f,pr[0]+pr[1]);
            if(pass==rounds) {ll+=a.w*std::log(total);continue;}
            for(int j=0;j<k;++j) {
                double q=a.w*pr[j]/total;
                double v=std::max(1e-8f,a.var+c[j].extra);
                double prec=q/v;
                mass[j]+=q;weight[j]+=prec*h[j];loc[j]+=prec*h[j]*a.z;
                den[j]+=prec/v;
                num[j]+=prec/v*(h[j]*sq(a.z-c[j].mean)-a.var);
            }
        }
        if(pass==rounds) break;
        double total=mass[0]+mass[1];
        for(int j=0;j<k;++j) if(weight[j]>1e-20 && den[j]>1e-20) {
            c[j].mean=loc[j]/weight[j];c[j].extra=std::max(1e-8,num[j]/den[j]);
            c[j].prob=k==1?1.f:std::clamp(mass[j]/total,.015,.985);
        }
    }
    return ll;
}
inline Mixture1D find_mixture(vector<LinePoint> &p) {
    Mixture1D mix;
    if(p.size()<10)return mix;
    std::sort(p.begin(),p.end(),[](auto &a,auto &b){return a.z<b.z;});
    double w=0,w2=0,svar=0;
    for(auto &a:p){w+=a.w;w2+=a.w*a.w;svar+=a.w*a.var;}
    float lo=p[p.size()/40].z,hi=p[p.size()-1-p.size()/40].z;
    double sum=0,sum2=0;
    for(auto &a:p) {
        float z=std::clamp(a.z,lo,hi);sum+=a.w*z;sum2+=a.w*z*z;
    }
    double var=sum2/w-sq(sum/w),noise=svar/w;
    if(var<.76*noise || hi-lo<2.4*std::sqrt(noise))return mix;
    double lb=0,ls=0,left=0,lefts=0,best=-1;
    for(size_t i=0;i+1<p.size();++i) {
        lb+=p[i].w;ls+=p[i].w*std::clamp(p[i].z,lo,hi);
        if(lb<.09*w || lb>.91*w) continue;
        double d=ls/lb-(sum-ls)/(w-lb);
        double score=lb*(w-lb)*d*d;
        if(score>best){best=score;left=lb;lefts=ls;}
    }
    if(best<0) return mix;
    array<Component1D,2> one{};
    one[0]={float(sum/w),float(std::max(var-noise,noise*.18)),1.f};
    double ll1=fit_scalar(p,one,1,9);
    float seed=float(std::max(.05*noise,.22*var-noise));
    mix.c[0]={float(lefts/left),seed,float(left/w)};
    mix.c[1]={float((sum-lefts)/(w-left)),seed,float(1-left/w)};
    double ll2=fit_scalar(p,mix.c,2,22);
    if(mix.c[1].mean<mix.c[0].mean)std::swap(mix.c[0],mix.c[1]);
    double neff=w*w/w2;
    mix.gain=(ll2-ll1)/w-(1.9*std::log(neff)+2.2)/neff;
    if(mix.gain<-.015f) return mix;
    float rms=.5f*(std::sqrt(noise+mix.c[0].extra)+std::sqrt(noise+mix.c[1].extra));
    mix.sep=(mix.c[1].mean-mix.c[0].mean)/std::max(.0001f,rms);
    double err[2]{},mass[2]{};
    for(auto &a:p) {
        float h;
        float l=student(a.z,a.var,mix.c[0],h),r=student(a.z,a.var,mix.c[1],h);
        int arm=r>l;
        err[arm]+=a.w*std::min(l,r)/std::max(1e-32f,l+r);mass[arm]+=a.w;
    }
    mix.overlap=std::max(err[0]/std::max(1.,mass[0]),err[1]/std::max(1.,mass[1]));
    return mix;
}
struct Projection {
    Axis dir{};
    int ns=0;
    float c=0,d=0,base=0;
    Projection(const Axis &v,const Profile &b,const Metric &m):dir(v),ns(m.ns) {
        constexpr float f[]={.095f,.34f,.75f};
        for(int g=0;g<3;++g) for(int k=m.sign.bounds[g];k<m.sign.bounds[g+1];++k) {
            float s=.70f*square(v[k]);c+=s;base+=s*f[g];
        }
        float along=0;
        for(int j=0;j<ns;++j) {
            float s=v[Dims+j];along+=s*b.cov[j];d+=s*s;
            base+=.00018f*s*s+.27f*square(m.independent*s*b.cov[j]);
        }
        base+=.27f*square(m.common*along);d*=.72f;
    }
    LinePoint apply(const Profile &p,const Profile &origin,float w) const {
        float z=0;
        #pragma omp simd reduction(+:z)
        for(int k=0;k<Dims;++k) z+=dir[k]*(p.x[k]-origin.x[k]);
        for(int j=0;j<ns;++j) z+=dir[j+Dims]*(p.cov[j]-origin.cov[j]);
        return {z,std::max(1e-7f,base+p.cn*c+p.dn*d),w};
    }
};
inline void add_principal(vector<Axis> &axes, const array<Axis,JointDims> &cov,
                          const Axis &scale,int begin,int end,int count) {
    if(end-begin<2) return;
    vector<Axis> basis;
    for(int k=0;k<count;++k) {
        Axis v{},u{};
        for(int j=begin;j<end;++j)v[j]=1.f+((j*13+k*7)%11)*.12f;
        for(int round=0;round<16;++round) {
            for(int j=begin;j<end;++j) {
                float d=0;for(int h=begin;h<end;++h)d+=cov[j][h]*v[h];
                u[j]=d;
            }
            for(auto &b:basis) {
                float dot=0;for(int j=begin;j<end;++j)dot+=u[j]*b[j];
                for(int j=begin;j<end;++j)u[j]-=dot*b[j];
            }
            float norm=0;
            for(int j=begin;j<end;++j)norm+=square(u[j]);
            if(norm<1e-20f)return;
            float inv=1.f/std::sqrt(norm);
            for(int j=begin;j<end;++j)v[j]=inv*u[j];
        }
        basis.push_back(v);
        for(int j=begin;j<end;++j)v[j]*=scale[j];
        axes.push_back(v);
    }
}
struct Alternative {int left,right;float w;bool holdout;};
inline bool alternative_axis(Axis &axis,const vector<Alternative> &pairs,const Clusterer &f,
                             const Profile &b,const Axis &scale,const array<Axis,JointDims> &population) {
    if(pairs.size()<18)return false;
    int n=Dims+f.m.ns;
    array<Axis,JointDims> endpoints{},contrast{};
    Axis mean{};
    double weights=0;
    auto coordinates=[&](int i) {
        Axis x{};const auto &p=f.units.p[i];
        for(int k=0;k<Dims;++k)x[k]=std::clamp(scale[k]*(p.x[k]-b.x[k]),-5.f,5.f);
        for(int j=0;j<f.m.ns;++j)x[Dims+j]=std::clamp(scale[Dims+j]*(p.cov[j]-b.cov[j]),-5.f,5.f);
        return x;
    };
    int count=0;
    for(auto e:pairs) if(!e.holdout) {
        auto x=coordinates(e.left),y=coordinates(e.right);
        weights+=e.w;++count;
        for(int j=0;j<n;++j) {
            float wx=.5f*e.w*x[j],wy=.5f*e.w*y[j];
            mean[j]+=wx+wy;
            for(int k=0;k<=j;++k) {
                endpoints[j][k]+=wx*x[k]+wy*y[k];
                contrast[j][k]-=wx*y[k]+wy*x[k];
            }
        }
    }
    if(count<12 || weights<6)return false;
    for(int j=0;j<n;++j)mean[j]/=weights;
    double factor[JointDims][JointDims]{};
    double shrink=.23+std::min(.8,18./count);
    for(int j=0;j<n;++j)for(int k=0;k<=j;++k) {
        double end=endpoints[j][k]/weights-mean[j]*mean[k];
        float cross=contrast[j][k]/weights+mean[j]*mean[k];
        contrast[j][k]=contrast[k][j]=cross;
        double h=.62*end+.38*population[j][k];
        if(j==k) h+=shrink*std::max(h,.16)+.001;
        for(int u=0;u<k;++u) h-=factor[j][u]*factor[k][u];
        factor[j][k]=(j==k)?std::sqrt(std::max(h,1e-8)):h/factor[k][k];
    }
    Axis v{};
    for(int j=0;j<n;++j)v[j]=1.f-.11f*((13*j+9)%17);
    for(int it=0;it<45;++it) {
        double y[JointDims]{};
        for(int j=0;j<n;++j) {
            double u=0;
            for(int k=0;k<n;++k)u+=contrast[j][k]*v[k];
            for(int k=0;k<j;++k)u-=factor[j][k]*y[k];
            y[j]=u/factor[j][j];
        }
        for(int j=n-1;j>=0;--j) {
            double u=y[j];for(int k=j+1;k<n;++k)u-=factor[k][j]*y[k];
            y[j]=u/factor[j][j];
        }
        float norm=0;
        for(int j=0;j<n;++j){v[j]=1.55f*v[j]+y[j];norm+=square(v[j]);}
        float inv=1.f/std::sqrt(std::max(norm,1e-20f));
        for(int j=0;j<n;++j)v[j]*=inv;
    }
    for(int j=0;j<n;++j)axis[j]=v[j]*scale[j];
    return true;
}
// Assess the density between tentative abundance modes in two disjoint
// subsets of the contigs. A smooth replication gradient can be broad and flat.
inline bool abundance_valley(const vector<LinePoint> &points,const Mixture1D &mix) {
    if(points.size()<75 || mix.c[1].mean<=mix.c[0].mean)return false;
    double mass[2][3]{},total[2]{};
    for(int i=0;i<int(points.size());++i) {
        const auto &a=points[i];
        int h=mix64(i+591)&1;
        float z=(a.z-mix.c[0].mean)/(mix.c[1].mean-mix.c[0].mean);
        for(int k=0;k<3;++k) {
            float delta=std::abs(z-.5f*k)/.36f;
            if(delta<1.f)mass[h][k]+=a.w*(1.f-delta*delta);
        }
        total[h]+=a.w;
    }
    for(int h=0;h<2;++h) {
        double peak=std::min(mass[h][0],mass[h][2]);
        if(peak<.083*total[h] || mass[h][1]+.75>.95*peak)return false;
    }
    return mass[0][1]+mass[1][1]+1.<.87*std::min(mass[0][0]+mass[1][0],mass[0][2]+mass[1][2]);
}
struct Bisection { Profile low,high;float evidence=0;int axis=-1; };
inline Bisection split_bin(const Clusterer &f,int bin,const BinSample &sample,
                          const vector<std::pair<int,int>> &links,const vector<Alternative> &alternative) {
    const Profile &b=f.bins[bin];const Metric &m=f.m;
    Bisection best;
    if(sample.ids.size()<12 || b.bp<155000) return best;
    vector<int> ids=sample.ids;
    if(ids.size()>640) {
        auto mid=ids.begin()+640;
        std::nth_element(ids.begin(),mid,ids.end(),[](int x,int y){return mix64(x+281)<mix64(y+281);});
        ids.resize(640);
    }
    vector<float> weights(ids.size());double wsum=0;
    for(int i=0;i<int(ids.size());++i) {
        weights[i]=std::clamp(std::sqrt(f.units.p[ids[i]].bp/4500.f),.4f,4.f);wsum+=weights[i];
    }
    Axis scale{};
    constexpr float floor[]={.095f,.34f,.75f};
    for(int g=0;g<3;++g)for(int k=m.sign.bounds[g];k<m.sign.bounds[g+1];++k)
        scale[k]=.8f/std::sqrt(sample.cn+floor[g]);
    for(int j=0;j<m.ns;++j)scale[Dims+j]=1.f/std::sqrt(
        sample.dn+.00018f+(square(m.independent)+square(m.common))*square(b.cov[j]));
    array<Axis,JointDims> cov{};int dim=Dims+m.ns;
    Axis mean{};
    for(int t=0;t<int(ids.size());++t) {
        auto &v=f.units.p[ids[t]];Axis x{};
        for(int k=0;k<Dims;++k)x[k]=std::clamp(scale[k]*(v.x[k]-b.x[k]),-6.f,6.f);
        for(int j=0;j<m.ns;++j)x[Dims+j]=std::clamp(scale[Dims+j]*(v.cov[j]-b.cov[j]),-6.f,6.f);
        float w=weights[t]/wsum;
        for(int k=0;k<dim;++k) {float s=w*x[k];mean[k]+=s;for(int h=0;h<dim;++h)cov[k][h]+=s*x[h];}
    }
    for(int k=0;k<dim;++k)for(int h=0;h<dim;++h)cov[k][h]-=mean[k]*mean[h];
    vector<Axis> axes;
    for(int j=0;j<m.ns;++j) {Axis v{};v[Dims+j]=scale[Dims+j];axes.push_back(v);}
    add_principal(axes,cov,scale,Dims,dim,2);
    int depth_end=axes.size();
    add_principal(axes,cov,scale,0,Dims,2);
    int comp_end=axes.size();
    if(m.ns) add_principal(axes,cov,scale,0,dim,1);
    int trained=axes.size();
    Axis paired{};
    if(alternative_axis(paired,alternative,f,b,scale,cov))axes.push_back(paired);
    vector<LinePoint> points(ids.size());
    for(int k=0;k<int(axes.size());++k) {
        bool comp=k>=depth_end && k<comp_end;
        Projection proj(axes[k],b,m);
        for(int i=0;i<int(ids.size());++i) points[i]=proj.apply(f.units.p[ids[i]],b,weights[i]);
        Mixture1D test=find_mixture(points);
        if(test.gain<-.008f || test.sep<2.25f || test.overlap>.15f) continue;
        auto arm=[&](int id) {
            auto v=proj.apply(f.units.p[id],b,1);float h;
            return int(student(v.z,v.var,test.c[1],h)>student(v.z,v.var,test.c[0],h));
        };
        double cross=0,ends=0,sw=0,sw2=0;
        for(auto e:alternative) if(k<trained || e.holdout) {
            int l=arm(e.left),r=arm(e.right);
            cross+=e.w*(l!=r);ends+=.5*e.w*(l+r);sw+=e.w;sw2+=square(e.w);
        }
        double frac=ends/std::max(1e-8,sw),expect=2*frac*(1-frac);
        double neff=sw*sw/std::max(1e-8,sw2),rate=cross/std::max(1e-8,sw);
        bool independent=neff>=7.5 && rate>.67 && rate>expect+.16 &&
            (rate-expect)*std::sqrt(neff/std::max(.09,expect*(1-expect)))>2.45;
        if(k>=trained && !independent)continue;
        bool trough=k<depth_end && abundance_valley(points,test);
        float gain_min=independent?.003f:(comp?.102f:(k>=comp_end?.077f:(trough?.012f:.044f)));
        float sep_min=independent?2.32f:(comp?3.7f:(trough?2.45f:2.9f));
        if(test.gain<gain_min || test.sep<sep_min || test.overlap>(independent?.142f:(comp?.073f:(trough?.136f:.098f))))continue;
        if(std::min(test.c[0].prob,test.c[1].prob)<(comp&&!independent?.145f:.085f))continue;
        Profile sub[2];
        int num[2]{};
        for(int i:sample.ids) {int a=arm(i);sub[a].add(f.units.p[i]);++num[a];}
        int64_t small=std::min(sub[0].bp,sub[1].bp);
        if(std::min(num[0],num[1])<4 || small<45000 || small<(comp?.13f:.065f)*b.bp)continue;
        if(comp && small<150000 && small<.26*b.bp)continue;
        auto gap=m.compare(sub[0],sub[1]);
        if(small<.24*b.bp && gap.shape<2.5f && gap.comp<3.5f && std::abs(gap.relative)>.29f)continue;
        int crosses=0;
        for(auto pair:links)crosses+=arm(pair.first)!=arm(pair.second);
        if(crosses>=3 && crosses>=.15*std::min(num[0],num[1]) && crosses>.23*links.size())continue;
        float evidence=test.gain-gain_min;
        if(evidence>best.evidence) best={sub[0],sub[1],evidence,k};
    }
    return best;
}
inline void separate_modes(Clusterer &f,const vector<Contact> &edges,const Landmarks &marks) {
    for(int pass=0;pass<4;++pass) {
        const auto sample=members_of(f);int n=f.bins.size();
        vector<vector<std::pair<int,int>>> links(n);
        for(auto &e:edges) if(e.trust>=1.9f) {
            int a=f.units.unit[e.a>>1],b=f.units.unit[e.b>>1];
            if(a!=b && f.labels[a]==f.labels[b] && f.labels[a]>=0) links[f.labels[a]].emplace_back(a,b);
        }
        vector<vector<std::pair<uint64_t,float>>> raw(n);
        for(auto &e:marks.matches) {
            int a=f.units.unit[marks.owner[e.a]],b=f.units.unit[marks.owner[e.b]];
            if(a!=b && f.labels[a]>=0 && f.labels[a]==f.labels[b])
                raw[f.labels[a]].emplace_back(pair_id(a,b),e.weight);
        }
        vector<Bisection> result(n);
        #pragma omp parallel for schedule(dynamic,1)
        for(int j=0;j<n;++j) {
            auto &v=raw[j];vector<Alternative> pairs;
            std::sort(v.begin(),v.end());
            for(size_t i=0;i<v.size();) {
                size_t k=i+1;float weight=v[i].second;
                while(k<v.size() && v[k].first==v[i].first){weight+=v[k].second;++k;}
                int a=v[i].first>>32,b=uint32_t(v[i].first);
                pairs.push_back({a,b,std::min(1.6f,weight),mix64(v[i].first+17)%3==0});
                i=k;
            }
            if(pairs.size()>800) {
                std::nth_element(pairs.begin(),pairs.begin()+800,pairs.end(),[](auto &a,auto &b){
                    return mix64(pair_id(a.left,a.right))<mix64(pair_id(b.left,b.right));
                });
                pairs.resize(800);
            }
            result[j]=split_bin(f,j,sample[j],links[j],pairs);
        }
        int count=0;
        for(int i=0;i<n;++i) if(result[i].evidence>(pass<2?0.f:.033f+.014f*(pass-2))) {
            if(pass>=2 && std::min(result[i].low.bp,result[i].high.bp)<100000)continue;
            f.bins[i]=result[i].low;f.bins.push_back(result[i].high);++count;
        }
        if(!count)break;
        if(f.verbose)std::cerr<<"supported splits "<<count<<'\n';
        f.fit(6,true);
    }
}
} // namespace sw
