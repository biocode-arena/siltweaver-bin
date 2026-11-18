#include "recruit.hpp"
#include "split.hpp"
#include "patch_join.hpp"

int main(int argc,char **argv) {
    using namespace sw;
    if(argc!=6) return 2;
    try {
        int threads=std::max(1,std::atoi(argv[5]));
        omp_set_dynamic(0);omp_set_num_threads(threads);
        bool verbose=std::getenv("SILT_TRACE")!=nullptr;
        Assembly assembly(argv[1],argv[2]);
        auto edges=terminal_contacts(assembly);
        SignatureModel signature(assembly);
        Landmarks marks(assembly);
        PatchBank patches(assembly);
        signature.extract(assembly,&marks,&patches);
        assembly.fasta.release();
        marks.finish();
        vector<Profile> profiles;
        profiles.reserve(assembly.ctg.size());
        for(auto &c:assembly.ctg) profiles.push_back(individual(c,assembly.ns));
        bam_contacts(assembly,argv[3],edges);
        assembly.index.clear();assembly.index.rehash(0);
        vector<string> names;names.reserve(assembly.ctg.size());
        for(auto &c:assembly.ctg)names.push_back(std::move(c.name));
        vector<Contig>().swap(assembly.ctg);
        contact_weights(edges,profiles.size());
        correct_library_bias(profiles,edges,assembly.ns);
        Metric metric(signature,assembly.ns);
        metric.calibrate(profiles,edges);
        Units units(profiles,edges,metric);
        if(verbose) std::cerr<<"contigs "<<profiles.size()<<" samples "<<assembly.ns
            <<" contacts "<<edges.size()<<" groups "<<units.p.size()<<" composition "<<signature.effective
            <<" depth scatter "<<metric.independent<<' '<<metric.common<<'\n';
        Clusterer cluster(metric,units,verbose);
        cluster.discover();
        consolidate(cluster,edges,marks);
        separate_modes(cluster,edges,marks);
        RivalBins rivals(cluster,marks);
        vector<PendingChoice> pending;
        auto bins=recruit(profiles,edges,cluster,marks,rivals,pending);
        patch_reconciliation(bins,profiles,cluster,patches,rivals);
        for(auto v:pending)if(v.first>=0 && v.second>=0 && bins[v.first]==bins[v.second])
            bins[v.contig]=bins[v.first];
        std::ofstream out(argv[4]);
        if(!out) throw std::runtime_error("Cannot write "+string(argv[4]));
        for(int i=0;i<int(bins.size());++i) if(bins[i]>=0)
            out<<names[i]<<'\t'<<"SW"<<bins[i]+1<<'\n';
        out.close();
        return out.fail();
    } catch(const std::exception &err) {
        std::cerr<<"SiltWeaver: "<<err.what()<<'\n';
        return 1;
    }
}
