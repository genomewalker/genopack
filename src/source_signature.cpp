#include <genopack/source_signature.hpp>
#include <genopack/archive.hpp>
#include <genopack/checksum.hpp>
#include <genopack/toc.hpp>
#include <openssl/sha.h>
#include <algorithm>
#include <cstring>
#include <ostream>
#include <stdexcept>
#include <unordered_map>

namespace genopack {
bool has_complete_build_signatures(const Toc &toc) {
    const auto sections = toc.find_by_type(SEC_SSIG);
    uint64_t count = 0;
    for (const auto *s : sections)
        count += s->item_count;
    // Conservative for backfilled archives with tombstones: recomputation
    // is safe even when only the live set was represented in the source.
    return !sections.empty() && count == toc.header.total_genome_count;
}
namespace {
using Digest = std::array<uint8_t, SHA256_DIGEST_LENGTH>;
Digest hash(std::string_view bytes) {
    Digest result{};
    if (!SHA256(reinterpret_cast<const unsigned char *>(bytes.data()), bytes.size(), result.data()))
        throw std::runtime_error("source signature: SHA256 failed");
    return result;
}
bool ascii_space(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
} // namespace

SourceSignature source_signature(GenomeId id, std::string_view fasta) {
    SourceSignature result{id, 0, 0, {}};
    std::vector<std::pair<uint64_t, Digest>> parts;
    std::string contig;
    bool in_contig = false;
    auto finish = [&] {
        if (contig.empty())
            throw std::runtime_error("empty contig in source FASTA");
        parts.emplace_back(contig.size(), hash(contig));
        result.bp += contig.size();
        contig.clear();
    };
    while (!fasta.empty()) {
        const size_t nl = fasta.find('\n');
        auto line = fasta.substr(0, nl);
        fasta.remove_prefix(nl == std::string_view::npos ? fasta.size() : nl + 1);
        if (line.starts_with('>')) {
            if (in_contig)
                finish();
            in_contig = true;
            continue;
        }
        while (!line.empty() && ascii_space(line.front()))
            line.remove_prefix(1);
        while (!line.empty() && ascii_space(line.back()))
            line.remove_suffix(1);
        if (line.empty())
            continue;
        if (!in_contig)
            throw std::runtime_error("sequence before first source FASTA header");
        const size_t begin = contig.size();
        contig.append(line);
        std::transform(contig.begin() + begin, contig.end(), contig.begin() + begin, [](char c) {
            return static_cast<char>(c >= 'a' && c <= 'z' ? c - 'a' + 'A' : c);
        });
    }
    if (!in_contig)
        throw std::runtime_error("missing source FASTA");
    finish();
    std::sort(parts.begin(), parts.end());
    std::string wire;
    wire.reserve(parts.size() * 40);
    for (const auto &[length, digest] : parts) {
        for (int shift = 56; shift >= 0; shift -= 8)
            wire.push_back(static_cast<char>((length >> shift) & 0xff));
        wire.append(reinterpret_cast<const char *>(digest.data()), digest.size());
    }
    result.contigs = parts.size();
    result.digest = hash(wire);
    return result;
}

SectionDesc write_source_signatures(AppendWriter &writer, uint64_t id,
                                    const std::vector<SourceSignature> &rows) {
    SectionDesc sd{};
    sd.type = SEC_SSIG;
    sd.version = 1;
    sd.section_id = id;
    writer.align(8);
    sd.file_offset = writer.current_offset();
    sd.item_count = rows.size();
    sd.compressed_size = sd.uncompressed_size = rows.size() * sizeof(SourceSignature);
    checksum_of(reinterpret_cast<const uint8_t *>(rows.data()), sd.compressed_size, sd.checksum);
    if (!rows.empty())
        writer.append(rows.data(), sd.compressed_size);
    return sd;
}

std::vector<SourceSignature> read_source_signatures(const MmapFileReader &file, const SectionDesc &sd) {
    if (sd.version != 1 || sd.flags != 0 || sd.file_offset > file.size() ||
        sd.compressed_size > file.size() - sd.file_offset ||
        sd.compressed_size != sd.uncompressed_size || sd.compressed_size % sizeof(SourceSignature) ||
        sd.item_count != sd.compressed_size / sizeof(SourceSignature))
        throw std::runtime_error("invalid source signature section");
    if (!checksum_matches(file.data() + sd.file_offset, sd.compressed_size, sd.checksum))
        throw std::runtime_error("source signature section checksum mismatch");
    std::vector<SourceSignature> rows(sd.item_count);
    if (!rows.empty())
        std::memcpy(rows.data(), file.data() + sd.file_offset, sd.compressed_size);
    return rows;
}

void export_source_signatures(const std::filesystem::path &path, std::ostream &out) {
    MmapFileReader file;
    file.open(path);
    const auto toc = TocReader::read(file);
    const auto sections = toc.find_by_type(SEC_SSIG);
    if (sections.empty())
        throw std::runtime_error("archive contains no build-time source signatures");
    ArchiveReader archive;
    archive.open(path, OpenMode::Lookup);
    std::unordered_map<GenomeId, std::string_view> live;
    archive.scan_genome_accessions([&](std::string_view acc, GenomeId id) {
        if (!archive.is_deleted(id) && !live.emplace(id, acc).second)
            throw std::runtime_error("duplicate live genome ID");
    });
    if (live.size() != archive.archive_stats().n_genomes_live)
        throw std::runtime_error("live source accession census differs from archive statistics");
    std::vector<std::pair<std::string_view, SourceSignature>> result;
    result.reserve(live.size());
    for (const auto *section : sections) {
        for (const auto &row : read_source_signatures(file, *section)) {
            if (archive.is_deleted(row.genome_id))
                continue;
            auto it = live.find(row.genome_id);
            if (it == live.end() || row.bp == 0 || row.contigs == 0)
                throw std::runtime_error("invalid or duplicate source signature genome ID");
            result.emplace_back(it->second, row);
            live.erase(it);
        }
    }
    if (!live.empty())
        throw std::runtime_error("live genomes are missing build-time signatures");
    const char *hex = "0123456789abcdef";
    out << "accession\tbp\tcontigs\tcontig_multiset_sha256\n";
    for (const auto &[accession, row] : result) {
        char encoded[64];
        for (size_t i = 0; i < row.digest.size(); ++i) {
            encoded[2 * i] = hex[row.digest[i] >> 4];
            encoded[2 * i + 1] = hex[row.digest[i] & 15];
        }
        out << accession << '\t' << row.bp << '\t' << row.contigs << '\t';
        out.write(encoded, sizeof(encoded)) << '\n';
    }
    if (!out)
        throw std::runtime_error("source signature TSV output failed");
}
} // namespace genopack
