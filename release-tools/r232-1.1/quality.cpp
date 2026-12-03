#include <genopack/archive.hpp>
#include <array>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>

using Q = genopack::QualRecord;
// QualRecord ends with three bytes of alignment padding after qscore_hi.
using Values = std::array<unsigned char, offsetof(Q, qscore_hi) + sizeof(Q::qscore_hi)>;
using Records = std::unordered_map<uint64_t, Values>;

Records collect(const char* archive, const std::unordered_set<uint64_t>& selected, bool subset) {
    genopack::ArchiveReader reader;
    reader.open(archive);
    Records records;
    reader.scan_qual([&](const Q& q) {
        if (!selected.contains(q.genome_id)) {
            if (subset) throw std::runtime_error("unexpected output QUAL genome ID");
            return;
        }
        Values bytes;
        std::memcpy(bytes.data(), &q, bytes.size());
        if (!records.emplace(q.genome_id, bytes).second)
            throw std::runtime_error("duplicate selected QUAL genome ID");
    });
    return records;
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    std::ifstream ids(argv[3]);
    std::unordered_set<uint64_t> selected;
    uint64_t id;
    while (ids >> id)
        if (!selected.insert(id).second) throw std::runtime_error("duplicate genome ID");
    if (!ids.eof() || selected.empty()) throw std::runtime_error("invalid genome ID list");
    const auto source = collect(argv[1], selected, false);
    const auto output = collect(argv[2], selected, true);
    if (source != output) throw std::runtime_error("source/output QUAL values differ");
    std::cout << "selected=" << selected.size() << " QUAL_records=" << source.size()
              << " missing_in_both=" << selected.size()-source.size() << "\n";
}
