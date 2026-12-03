#pragma once
#include "format.hpp"
#include "mmap_file.hpp"
#include "types.hpp"
#include <array>
#include <filesystem>
#include <functional>
#include <iosfwd>
#include <string>
#include <string_view>
#include <vector>

namespace genopack {
struct Toc;
bool has_complete_build_signatures(const Toc &toc);
// SSIG v1 records are fixed width, keyed by the physical genome ID.
struct SourceSignature {
    GenomeId genome_id;
    uint64_t bp;
    uint64_t contigs;
    std::array<uint8_t, 32> digest;
};
static_assert(sizeof(SourceSignature) == 56);

SourceSignature source_signature(GenomeId id, std::string_view fasta);
SectionDesc write_source_signatures(AppendWriter &writer, uint64_t section_id,
                                    const std::vector<SourceSignature> &rows);
std::vector<SourceSignature> read_source_signatures(const MmapFileReader &file,
                                                    const SectionDesc &section);
std::string source_directory_sha256(const std::filesystem::path &archive);
void export_source_signatures(const std::filesystem::path &archive, std::ostream &output);
void export_source_canonicals(const std::filesystem::path &archive, std::ostream &output);
// Callback views are valid for the duration of the callback. Returns false if
// the archive has no SCAL; malformed or stale identity data raises an exception.
bool visit_source_canonicals(
    const std::filesystem::path &archive,
    const std::function<void(std::string_view accession, std::string_view canonical_accession,
                             std::string_view sequence_sha256)> &visitor);
void update_source_identities(const std::filesystem::path &archive,
                              const std::filesystem::path &identities,
                              const std::filesystem::path &canonicals, uint32_t source_part,
                              const std::string &directory_sha256);
} // namespace genopack
