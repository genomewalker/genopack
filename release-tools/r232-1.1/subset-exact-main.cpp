#include "overrides.hpp"
#include <genopack/subset.hpp>
#include <fstream>
#include <iostream>
#include <stdexcept>
std::unordered_map<std::string, std::string> lineage_overrides;

int main(int argc,char**argv) {
    if (argc != 6) return 2;
    genopack::SubsetConfig cfg;
    cfg.accessions = genopack::load_accession_set(argv[3]);
    cfg.threads = std::stoul(argv[4]);
    std::ifstream f(argv[5]);
    std::string line;
    if (!std::getline(f,line) || line!="accession\ttaxonomy") throw std::runtime_error("invalid header");
    while (std::getline(f,line)) {
        auto tab=line.find('\t');
        if (tab==std::string::npos) throw std::runtime_error("invalid override row");
        const auto accession=line.substr(0,tab);
        const auto taxonomy=line.substr(tab+1);
        if (!cfg.accessions.contains(accession) || taxonomy!="d__Bacteria" ||
            !lineage_overrides.emplace(accession,taxonomy).second)
            throw std::runtime_error("invalid or unselected override");
    }
    if (!f.eof() || lineage_overrides.empty() || std::filesystem::exists(argv[2]))
        throw std::runtime_error("invalid input or pre-existing output");
    genopack::subset_archive(argv[1],argv[2],cfg);
}
