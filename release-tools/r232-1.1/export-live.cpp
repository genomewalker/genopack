#include <genopack/archive.hpp>
#include <fstream>
#include <unordered_map>
#include <string>
#include <stdexcept>
int main(int argc,char **argv){
    if(argc!=3)return 2;
    genopack::ArchiveReader r;
    r.open(argv[1]);
    std::unordered_map<std::string,genopack::GenomeId> ids;
    r.scan_genome_accessions([&](std::string_view acc,genopack::GenomeId gid){
        if(!r.is_deleted(gid) && !ids.emplace(acc,gid).second) throw std::runtime_error("repeated live accession");
    });
    std::ofstream out(argv[2]);out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<"accession\tgenome_id\ttaxonomy\n";
    r.scan_taxonomy([&](std::string_view acc,std::string_view tax){
        auto it=ids.find(std::string(acc));
        if(it==ids.end())return;
        out<<acc<<'\t'<<it->second<<'\t'<<tax<<'\n';ids.erase(it);
    });
    out.close();
    return ids.empty()?0:1;
}
