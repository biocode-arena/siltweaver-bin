#pragma once
#include "landmarks.hpp"
#include "patches.hpp"
#include <omp.h>

namespace sw {
constexpr int Tetra = 136;
constexpr int Motifs = 64;
constexpr int RawN = Tetra+64+Motifs;
constexpr int RefLen = 3000;
using Raw = array<float, RawN>;

struct WordTables {
    array<int,256> tetra_index{};
    array<int,64> rev3{};
    array<int,256> rev4{};
    struct Motif { int k, w, rev; };
    vector<Motif> candidates;
    WordTables() {
        int n=0;
        for (int w=0;w<256;++w) {
            int r=reverse_word(w,4);
            rev4[w]=r;
            tetra_index[w]=w>r ? tetra_index[r] : n++;
        }
        for(int w=0;w<64;++w) rev3[w]=reverse_word(w,3);
        for(int k: {5,6}) for(int w=0;w<(1<<(2*k));++w) {
            int r=reverse_word(w,k);
            if(w<=r) candidates.push_back({k,w,r});
        }
    }
};
inline const WordTables words;

struct FrameBlock { float score=0; int code=0; };
struct Spectrum {
    array<uint32_t,4096> six{};
    array<float,256> p4{};
    array<float,64> inv3{};
    array<float,Tetra+64> base{};
    float inv_n=1;
    int usable=0;
    float gc=.5f;
    Spectrum(const uint8_t *s, int n, Landmarks::Sink *sink=nullptr) {
        array<uint32_t,256> four{};
        array<uint32_t,64> codons{};
        constexpr int block=96;
        vector<FrameBlock> chosen((n+block-1)/block);
        int starts[2][3]={{0,1,2},{0,1,2}};
        auto finish=[&](int start,int end,int code) {
            int span=end-start;
            if(span<45) return;
            for(int b=start/block;b<=(end-1)/block;++b) {
                int overlap=std::min(end,(b+1)*block)-std::max(start,b*block);
                float score=std::min(span,12000)*float(overlap*overlap);
                if(score>chosen[b].score) chosen[b]={score,code};
            }
        };
        int w=0,run=0,valid4=0,valid6=0;
        for(int i=0;i<n;++i) {
            int b=s[i];
            if(b<4) {
                w=((w<<2)|b)&4095; ++run;
                if(run>=4) { ++four[w&255]; ++valid4; }
                if(run>=6) { ++six[w]; ++valid6; }
            } else run=0;
            if(i<2) continue;
            int pos=i-2, phase=pos%3, t=w&63;
            if(run<3 || t==48 || t==50 || t==56) {
                finish(starts[0][phase],pos,phase);
                starts[0][phase]=pos+3;
            }
            if(run<3 || t==60 || t==28 || t==52) {
                finish(starts[1][phase],pos,phase+3);
                starts[1][phase]=pos+3;
            }
        }
        for(int h=0;h<2;++h) for(int f=0;f<3;++f) finish(starts[h][f],n,f+3*h);
        int nc=0;
        for(int b=0;b<int(chosen.size());++b) {
            int frame=chosen[b].code;
            int start=b*block+frame%3;
            int end=std::min(n,(b+1)*block);
            uint64_t peptide=0,backward=0,reduced=0,rev_reduced=0;int run_aa=0;
            for(int i=start;i+2<end;i+=3) {
                if((s[i]|s[i+1]|s[i+2])>=4) {run_aa=0;continue;}
                int word=(s[i]<<4)|(s[i+1]<<2)|s[i+2];
                int codon=frame<3 ? word : words.rev3[word];
                ++codons[codon]; ++nc;
                if(sink) {
                    int aa=protein_code[codon];
                    if(aa==31){run_aa=0;continue;}
                    peptide=((peptide<<5)|aa)&((UINT64_C(1)<<40)-1);
                    backward=(backward>>5)|(uint64_t(aa)<<35);
                    int group=reduced_code[aa];
                    reduced=((reduced<<4)|group)&((UINT64_C(1)<<40)-1);
                    rev_reduced=(rev_reduced>>4)|(uint64_t(group)<<36);
                    if(++run_aa>=8 && i>165 && i<n-139) {
                        uint64_t h=mix64(std::min(peptide,backward)+443);
                        if((h&sink->aa_sample)==0)sink->tag(h,i-10,true);
                        if(run_aa>=10) {
                            h=mix64(std::min(reduced,rev_reduced)+UINT64_C(0xbe117fb2d4));
                            if((h&sink->reduced_sample)==0)sink->tag(h,i-13,true);
                        }
                    }
                }
            }
        }
        usable=valid4;
        if(valid4) {
            uint64_t rich=0;
            for(int j=64;j<192;++j)rich+=four[j];
            gc=double(rich)/valid4;
        }
        float d4=1.f/(valid4+.5f*256);
        for(int w4=0;w4<256;++w4) {
            int r=words.rev4[w4];
            p4[w4]=(.5f*(four[w4]+four[r])+.5f)*d4;
            if(w4<=r) {
                float c=four[w4]+(w4==r ? 0 : four[r]);
                base[words.tetra_index[w4]]=2*std::sqrt((c+.25f)/(valid4+.25f*Tetra));
            }
        }
        for(int j=0;j<64;++j) {
            inv3[j]=1.f/(p4[4*j]+p4[4*j+1]+p4[4*j+2]+p4[4*j+3]);
            base[Tetra+j]=2*std::sqrt((codons[j]+.25f)/(nc+16.f));
        }
        inv_n=1.f/(valid6+64.f);
    }
    float motif(const WordTables::Motif &m) const {
        int w=m.w,r=m.rev;
        float count,expected;
        if(m.k==6) {
            count=six[w]+(w==r ? 0 : six[r]);
            expected=p4[w>>4]*p4[(w>>2)&255]*p4[w&255]*
                     inv3[(w>>4)&63]*inv3[(w>>2)&63]*(w==r ? 1.f : 2.f);
        } else {
            count=0;
            for(int b=0;b<4;++b) count+=six[4*w+b]+six[4*r+b];
            expected=2*p4[w>>2]*p4[w&255]*inv3[(w>>2)&63];
        }
        return 2*(std::sqrt((count+.19f)*inv_n)-std::sqrt(expected));
    }
    Raw collect(const array<int,Motifs> &which) const {
        Raw r{};
        std::copy(base.begin(),base.end(),r.begin());
        for(int i=0;i<Motifs;++i) r[Tetra+64+i]=motif(words.candidates[which[i]]);
        return r;
    }
};

struct CropPair { int id, first, second, len; uint64_t key; };
inline vector<CropPair> sample_pairs(const Assembly &a,int target,int limit,bool allow_short) {
    vector<CropPair> pairs;
    for(int i=0;i<int(a.ctg.size());++i) {
        int n=a.ctg[i].len, half=n/2;
        if(half<(allow_short ? std::min(800,target) : target)) continue;
        int len=std::min(target,half), span=half-len+1;
        int reps=std::clamp(half/target,1,96);
        for(int j=0;j<reps;++j) {
            uint64_t key=mix64((uint64_t(i)<<32)+j+target);
            int pos1=(int64_t(j)*span+int64_t(key%span))/reps;
            int pos2=mix64(key+7)%span;
            pairs.push_back({i,pos1,half+pos2,len,key});
        }
    }
    auto by_key=[](const CropPair &u,const CropPair &v){return u.key<v.key;};
    if(int(pairs.size())>limit) {
        std::nth_element(pairs.begin(),pairs.begin()+limit,pairs.end(),by_key);
        pairs.resize(limit);
    }
    std::sort(pairs.begin(),pairs.end(),[](const auto &u,const auto &v){
        return std::tie(u.id,u.first)<std::tie(v.id,v.first);
    });
    return pairs;
}

template<class Fn>
void visit_pairs(const Assembly &a,const vector<CropPair> &pairs,Fn apply) {
    vector<int> groups;
    for(int k=0;k<int(pairs.size());++k)
        if(k==0 || pairs[k].id!=pairs[k-1].id) groups.push_back(k);
    groups.push_back(pairs.size());
    record_batches(a,int(groups.size())-1,[&](int g){return pairs[groups[g]].id;},[&](int g) {
        int id=pairs[groups[g]].id;
        bool long_record=a.ctg[id].len>240000 && a.fasta.size()>(128ul<<20);
        vector<uint8_t> seq;
        if(!long_record) seq=nucleotides(a,id);
        for(int i=groups[g];i<groups[g+1];++i) {
            const auto &p=pairs[i];
            vector<uint8_t> wx,wy;
            if(long_record) {
                wx=nucleotide_window(a,id,p.first,p.len); wy=nucleotide_window(a,id,p.second,p.len);
            }
            Spectrum left(long_record?wx.data():seq.data()+p.first,p.len);
            Spectrum right(long_record?wy.data():seq.data()+p.second,p.len);
            apply(i,left,right);
        }
    });
}

using Matrix = vector<double>;
inline void orthogonalize(Matrix &q,int n,int k) {
    // Work in column order for the dot products.
    Matrix cols(n*k);
    for(int i=0;i<n;++i) for(int j=0;j<k;++j) cols[j*n+i]=q[i*k+j];
    for(int j=0;j<k;++j) {
        double *v=cols.data()+j*n;
        for(int h=0;h<j;++h) {
            const double *u=cols.data()+h*n;
            double dot=0;
            for(int i=0;i<n;++i) dot+=u[i]*v[i];
            for(int i=0;i<n;++i) v[i]-=dot*u[i];
        }
        double z=0;
        for(int i=0;i<n;++i) z+=v[i]*v[i];
        z=1./std::sqrt(std::max(1e-60,z));
        for(int i=0;i<n;++i) v[i]*=z;
    }
    for(int i=0;i<n;++i) for(int j=0;j<k;++j) q[i*k+j]=cols[j*n+i];
}
inline Matrix matmul(const Matrix &a,const Matrix &b,int n,int k,int m) {
    Matrix c(n*m,0);
    #pragma omp parallel for schedule(static) if(n>=64)
    for(int i=0;i<n;++i) for(int j=0;j<k;++j) {
        double x=a[i*k+j];
        for(int h=0;h<m;++h) c[i*m+h]+=x*b[j*m+h];
    }
    return c;
}

inline Matrix principal_axes(const Matrix &cov,int n,vector<double> &eval) {
    constexpr int k=Dims+8;
    Matrix q(n*k);
    for(size_t i=0;i<q.size();++i) q[i]=(int(mix64(i+161)%65537)-32768)/32768.;
    orthogonalize(q,n,k);
    for(int t=0;t<5;++t) {
        q=matmul(cov,q,n,n,k);
        orthogonalize(q,n,k);
    }
    Matrix u=matmul(cov,q,n,n,k), small(k*k,0), rot(k*k,0);
    for(int i=0;i<n;++i) for(int r=0;r<k;++r)
        for(int j=0;j<k;++j) small[r*k+j]+=q[i*k+r]*u[i*k+j];
    for(int j=0;j<k;++j) rot[j*k+j]=1;
    // Jacobi diagonalization on the low-rank subspace.
    for(int sweep=0;sweep<24;++sweep) {
        bool moved=false;
        for(int i=0;i<k;++i) for(int j=i+1;j<k;++j) {
            double off=small[i*k+j], d1=small[i*k+i], d2=small[j*k+j];
            if(std::abs(off)<1e-11*(1+std::sqrt(std::abs(d1*d2)))) continue;
            double tau=(d2-d1)/(2*off);
            double t=std::copysign(1.,tau)/(std::abs(tau)+std::hypot(1.,tau));
            double c=1./std::sqrt(1+t*t),s=t*c;
            for(int h=0;h<k;++h) {
                if(h!=i && h!=j) {
                    double x=small[h*k+i],y=small[h*k+j];
                    small[h*k+i]=small[i*k+h]=c*x-s*y;
                    small[h*k+j]=small[j*k+h]=s*x+c*y;
                }
                double x=rot[h*k+i],y=rot[h*k+j];
                rot[h*k+i]=c*x-s*y; rot[h*k+j]=s*x+c*y;
            }
            small[i*k+i]=d1-t*off; small[j*k+j]=d2+t*off;
            small[i*k+j]=small[j*k+i]=0; moved=true;
        }
        if(!moved) break;
    }
    vector<int> perm(k);
    std::iota(perm.begin(),perm.end(),0);
    std::sort(perm.begin(),perm.end(),[&](int i,int j){return small[i*k+i]>small[j*k+j];});
    Matrix select(k*Dims);
    eval.resize(Dims);
    for(int j=0;j<Dims;++j) {
        eval[j]=small[perm[j]*k+perm[j]];
        for(int h=0;h<k;++h) select[h*Dims+j]=rot[h*k+perm[j]];
    }
    return matmul(q,select,n,k,Dims);
}

struct SignatureModel {
    array<int,Motifs> motifs{};
    Raw mean{};
    array<Raw,Dims> axes{};
    array<int,4> bounds{};
    float effective=0;
    Signature project(const Raw &r) const {
        Raw centered;
        for(int j=0;j<RawN;++j) centered[j]=r[j]-mean[j];
        Signature s;
        for(int k=0;k<Dims;++k) {
            float dot=0;
            #pragma omp simd reduction(+:dot)
            for(int j=0;j<RawN;++j) dot+=centered[j]*axes[k][j];
            s[k]=dot;
        }
        return s;
    }
    void choose_motifs(const Assembly &a) {
        auto pilot=sample_pairs(a,4000,640,true);
        const int nc=words.candidates.size(), nt=omp_get_max_threads();
        vector<Matrix> stats(nt,Matrix(3*nc));
        visit_pairs(a,pilot,[&](int i,const Spectrum &l,const Spectrum &r) {
            auto &s=stats[omp_get_thread_num()];
            double scale=pilot[i].len/4000.;
            for(int j=0;j<nc;++j) {
                float x=l.motif(words.candidates[j]),y=r.motif(words.candidates[j]);
                double m=.5*(x+y);
                s[j]+=m; s[nc+j]+=m*m; s[2*nc+j]+=.5*sq(x-y)*scale;
            }
        });
        for(int t=1;t<nt;++t) for(int j=0;j<3*nc;++j) stats[0][j]+=stats[t][j];
        vector<double> score(nc);
        double n=std::max<size_t>(1,pilot.size());
        for(int j=0;j<nc;++j) {
            double var=stats[0][nc+j]/n-sq(stats[0][j]/n);
            score[j]=var/(stats[0][2*nc+j]/n+0.000035);
        }
        vector<int> order(nc);
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return score[i]>score[j];});
        int picked=0, pentas=0,hexas=0;
        array<int,Tetra> groups{};
        for(int i:order) {
            auto m=words.candidates[i];
            if((m.k==5 && pentas>=24) || (m.k==6 && hexas>=40)) continue;
            int group=words.tetra_index[(m.w>>2)&255];
            if(groups[group]>=3) continue;
            ++groups[group];
            if(m.k==5) ++pentas; else ++hexas;
            motifs[picked++]=i;
            if(picked==Motifs) break;
        }
    }
    explicit SignatureModel(const Assembly &a) {
        choose_motifs(a);
        auto pairs=sample_pairs(a,RefLen,2700,true);
        int n=pairs.size();
        if(n<12) {
            for(int k=0;k<Dims;++k) for(int j=0;j<Tetra;++j)
                axes[k][j]=(mix64(k*RawN+j)&1 ? 1.f : -1.f)*std::sqrt(float(RefLen)/Tetra);
            effective=Dims; bounds={0,Dims,Dims,Dims}; return;
        }
        vector<Raw> mid(n),diff(n);
        visit_pairs(a,pairs,[&](int i,const Spectrum &left,const Spectrum &right) {
            Raw l=left.collect(motifs),r=right.collect(motifs);
            float f=std::sqrt(.5f*pairs[i].len/RefLen);
            for(int j=0;j<RawN;++j) {mid[i][j]=.5f*(l[j]+r[j]); diff[i][j]=f*(l[j]-r[j]);}
        });
        for(auto &row:mid) for(int j=0;j<RawN;++j) mean[j]+=row[j]/n;
        Matrix w(RawN*RawN),t(RawN*RawN);
        #pragma omp parallel for schedule(static)
        for(int j=0;j<RawN;++j) {
            double *wc=w.data()+j*RawN,*tc=t.data()+j*RawN;
            for(int i=0;i<n;++i) {
                double u=diff[i][j],v=mid[i][j]-mean[j];
                for(int h=0;h<=j;++h) {
                    wc[h]+=u*diff[i][h];
                    tc[h]+=v*(mid[i][h]-mean[h]);
                }
            }
            for(int h=0;h<=j;++h) {wc[h]/=n;tc[h]/=n;}
        }
        double shrink=std::clamp(.035+24./n,.045,.55);
        for(int i=0;i<RawN;++i) for(int j=0;j<=i;++j) {
            if(j==i) w[i*RawN+j]+=shrink*std::max(w[i*RawN+j],.25/RefLen)+1e-9;
            t[j*RawN+i]=t[i*RawN+j];
        }
        // Whiten with the within-contig Cholesky factor.
        for(int i=0;i<RawN;++i) for(int j=0;j<=i;++j) {
            double dot=w[i*RawN+j];
            for(int h=0;h<j;++h) dot-=w[i*RawN+h]*w[j*RawN+h];
            w[i*RawN+j]=i==j ? std::sqrt(std::max(dot,1e-12)) : dot/w[j*RawN+j];
        }
        Matrix left=t;
        for(int i=0;i<RawN;++i) {
            for(int h=0;h<i;++h) {
                double f=w[i*RawN+h];
                for(int j=0;j<RawN;++j) left[i*RawN+j]-=f*left[h*RawN+j];
            }
            for(int j=0;j<RawN;++j) left[i*RawN+j]/=w[i*RawN+i];
        }
        for(int j=0;j<RawN;++j) for(int i=0;i<RawN;++i) t[i*RawN+j]=left[j*RawN+i];
        for(int i=0;i<RawN;++i) {
            for(int h=0;h<i;++h) {
                double f=w[i*RawN+h];
                for(int j=0;j<RawN;++j) t[i*RawN+j]-=f*t[h*RawN+j];
            }
            for(int j=0;j<RawN;++j) t[i*RawN+j]/=w[i*RawN+i];
        }
        vector<double> eval;
        Matrix u=principal_axes(t,RawN,eval);
        array<float,Dims> weight{};
        for(int k=0;k<Dims;++k) {
            for(int i=RawN-1;i>=0;--i) {
                double v=u[i*Dims+k];
                for(int h=i+1;h<RawN;++h) v-=w[h*RawN+i]*axes[k][h];
                axes[k][i]=v/w[i*RawN+i];
            }
            vector<float> obs(n);
            for(int i=0;i<n;++i) {
                float dot=0;
                #pragma omp simd reduction(+:dot)
                for(int j=0;j<RawN;++j) dot+=axes[k][j]*diff[i][j];
                obs[i]=std::abs(dot);
            }
            int cut=int(.7*n);
            std::nth_element(obs.begin(),obs.begin()+cut,obs.end());
            weight[k]=std::clamp((eval[k]-.48)/(eval[k]+2.5),.045,1.);
            float scale=std::sqrt(weight[k])/std::clamp(obs[cut]/1.036f,.65f,1.5f);
            for(float &v:axes[k]) v*=scale;
            effective+=weight[k];
        }
        // Estimate which projected signatures vary on longer genomic scales.
        auto distant=sample_pairs(a,16000,420,false);
        vector<Signature> delta(distant.size());
        visit_pairs(a,distant,[&](int i,const Spectrum &l,const Spectrum &r) {
            auto x=project(l.collect(motifs)),y=project(r.collect(motifs));
            for(int k=0;k<Dims;++k) delta[i][k]=std::abs(x[k]-y[k])/std::sqrt(2.f*weight[k]);
        });
        array<int,Dims> family{};
        for(int k=0;k<Dims;++k) {
            float v=.25f;
            if(delta.size()>=35) {
                vector<float> d; d.reserve(delta.size());
                for(auto &x:delta) d.push_back(x[k]);
                int cut=.7*d.size();
                std::nth_element(d.begin(),d.begin()+cut,d.end());
                v=square(d[cut]/1.036f);
            }
            family[k]=v>.62f ? 2 : (v>.34f ? 1 : 0);
        }
        auto original=axes;
        int next=0;
        for(int g=0;g<3;++g) {
            bounds[g]=next;
            for(int k=0;k<Dims;++k) if(family[k]==g) axes[next++]=original[k];
        }
        bounds[3]=Dims;
    }
    void extract(Assembly &a,Landmarks *marks=nullptr,PatchBank *windows=nullptr) const {
        fasta_batches(a,[&](int i) {
            auto seq=nucleotides(a,i);
            if(windows) {
                int n=seq.size(),count=windows->start[i+1]-windows->start[i];
                int len=std::min(7600,n/std::max(1,PatchBank::cells(n)));
                for(int j=0;j<count;++j) {
                    int pos=(int64_t(2*j+1)*n/count-len)/2;
                    Spectrum s(seq.data()+pos,len);
                    auto &part=windows->points[windows->start[i]+j];
                    part.cn=std::pow(float(RefLen)/std::max(1,s.usable),.83f);
                    part.x=project(s.collect(motifs));part.position=pos;
                }
            }
            if(marks) {
                auto sink=marks->sink(i,seq.size());sink.dna(seq.data());
                Spectrum s(seq.data(),seq.size(),&sink);
                a.ctg[i].gc=s.gc;a.ctg[i].usable=s.usable;a.ctg[i].x=project(s.collect(motifs));
            } else {
                Spectrum s(seq.data(),seq.size());
                a.ctg[i].gc=s.gc;a.ctg[i].usable=s.usable;a.ctg[i].x=project(s.collect(motifs));
            }
        });
    }
};
} // namespace sw
