#include "pass_b.hpp"

namespace genopack::check {
std::vector<ContigRecord> parse_fasta(std::string_view fasta) {
    std::vector<ContigRecord> result;
    const char* p   = fasta.data();
    const char* end = fasta.data() + fasta.size();

    while (p < end) {
        while (p < end && *p != '>') ++p;
        if (p >= end) break;

        const char* hstart = p + 1;
        while (p < end && *p != '\n') ++p;
        std::string header(hstart, p - hstart);
        if (!header.empty() && header.back() == '\r') header.pop_back();
        if (p < end) ++p;

        std::string seq;
        while (p < end && *p != '>') {
            const char* lstart = p;
            while (p < end && *p != '\n' && *p != '\r') ++p;
            seq.append(lstart, p - lstart);
            while (p < end && (*p == '\n' || *p == '\r')) ++p;
        }
        result.push_back({std::move(header), std::move(seq)});
    }
    return result;
}
}
