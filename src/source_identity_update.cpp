#include <genopack/archive.hpp>
#include <genopack/checksum.hpp>
#include <genopack/source_signature.hpp>
#include <genopack/toc.hpp>
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <memory>
#include <span>
#include <stdexcept>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>

namespace genopack {
namespace fs = std::filesystem;
namespace {
using Digest = std::array<uint8_t, 32>;
void require(bool ok, const std::string &why) {
    if (!ok)
        throw std::runtime_error("source identities: " + why);
}
Digest digest_bytes(const void *buf, size_t n) {
    Digest d;
    unsigned len = 0;
    require(EVP_Digest(buf, n, d.data(), &len, EVP_sha256(), nullptr) == 1 && len == d.size(),
            "SHA256 failed");
    return d;
}
Digest digest_file(const fs::path &p) {
    MmapFileReader f;
    f.open(p);
    return digest_bytes(f.data(), f.size());
}
Digest decode_hex(std::string_view s) {
    require(s.size() == 64, "invalid SHA256 length");
    Digest d;
    auto nibble = [](char c) -> uint8_t {
        if (c >= '0' && c <= '9')
            return c - '0';
        if (c >= 'a' && c <= 'f')
            return c - 'a' + 10;
        throw std::runtime_error("invalid lowercase SHA256 digit");
    };
    for (size_t i = 0; i < d.size(); ++i)
        d[i] = (nibble(s[2 * i]) << 4) | nibble(s[2 * i + 1]);
    return d;
}
std::string hex(const Digest &d) {
    constexpr char alphabet[] = "0123456789abcdef";
    std::string out(2 * d.size(), '0');
    for (size_t i = 0; i < d.size(); ++i) {
        out[2 * i] = alphabet[d[i] >> 4];
        out[2 * i + 1] = alphabet[d[i] & 15];
    }
    return out;
}
uint64_t number(std::string_view s) {
    uint64_t value = 0;
    const auto [end, err] = std::from_chars(s.data(), s.data() + s.size(), value);
    require(err == std::errc{} && end == s.data() + s.size(), "invalid integer in TSV");
    return value;
}
template <size_t N, class Callback> void table(const fs::path &p, const char *header, Callback cb) {
    std::ifstream f(p);
    std::string line;
    require(bool(std::getline(f, line)) && line == header, "invalid header in " + p.string());
    while (std::getline(f, line)) {
        std::array<std::string_view, N> fields;
        std::string_view tail(line);
        for (size_t i = 0; i < N - 1; ++i) {
            auto end = tail.find('\t');
            require(end != tail.npos, "short TSV row");
            fields[i] = tail.substr(0, end);
            tail.remove_prefix(end + 1);
        }
        require(tail.find('\t') == tail.npos, "extra TSV field");
        fields.back() = tail;
        cb(fields);
    }
    require(f.eof(), "read failed for " + p.string());
}
constexpr char signature_header[] = "accession\tbp\tcontigs\tcontig_multiset_sha256";
constexpr char canonical_header[] =
    "accession\tsource_part\tcanonical_accession\tcanonical_part\tsequence_sha256";
struct Provenance {
    uint32_t part;
    uint32_t reserved = 0;
    Digest directory, signatures, mapping;
    bool operator==(const Provenance &) const = default;
};
struct CanonicalHeader {
    Provenance provenance;
    uint64_t total_genomes;
};
struct CanonicalEntry {
    uint64_t id;
    uint32_t part, length;
};
struct Alias {
    GenomeId gid;
    uint32_t part;
    std::string accession;
};
struct Journal {
    uint64_t magic = 0x3150445547495353ULL;
    uint64_t inode, device, original_size;
    Provenance provenance;
};
static_assert(sizeof(CanonicalEntry) == 16 && sizeof(Provenance) == 104 &&
              sizeof(CanonicalHeader) == 112);
std::span<const uint8_t> body(const MmapFileReader &f, const SectionDesc &s) {
    require(s.version == 1 && s.flags == 0 && s.compressed_size == s.uncompressed_size &&
                s.file_offset <= f.size() && s.compressed_size <= f.size() - s.file_offset,
            "invalid SCAL bounds");
    auto bytes = std::span(f.data() + s.file_offset, size_t(s.compressed_size));
    require(bytes.size() >= sizeof(CanonicalHeader) &&
                checksum_matches(bytes.data(), bytes.size(), s.checksum),
            "invalid canonical section checksum/header");
    return bytes;
}
template <class T> T consume(std::span<const uint8_t> &data) {
    require(data.size() >= sizeof(T), "short canonical section");
    T v;
    std::memcpy(&v, data.data(), sizeof(v));
    data = data.subspan(sizeof(v));
    return v;
}
template <class T> void append(std::string &data, const T &value) {
    data.append(reinterpret_cast<const char *>(&value), sizeof(value));
}
TailLocator bounded_tail(const MmapFileReader &f, uint64_t size) {
    require(size <= f.size() && size >= sizeof(TailLocator), "file length differs from source");
    // A packed file's tail need not be aligned.
    TailLocator tail;
    std::memcpy(&tail, f.data() + size - sizeof(tail), sizeof(tail));
    require(tail.magic == GPKT_MAGIC && tail.toc_offset <= size - sizeof(tail) &&
                tail.toc_size == size - sizeof(tail) - tail.toc_offset,
            "invalid source TOC bounds");
    return tail;
}
TailLocator checked_tail(const MmapFileReader &f, uint64_t size, const Digest &expected) {
    auto tail = bounded_tail(f, size);
    require(digest_bytes(f.data() + tail.toc_offset, size - tail.toc_offset) == expected,
            "source directory SHA256 mismatch");
    return tail;
}
struct UpdateLock {
    int fd;
    explicit UpdateLock(const fs::path &p) : fd(::open(p.c_str(), O_RDWR | O_CLOEXEC | O_NOFOLLOW)) {
        require(fd >= 0, "cannot open staged archive for update");
        if (flock(fd, LOCK_EX | LOCK_NB) != 0) {
            ::close(fd);
            throw std::runtime_error("another source identity update holds the archive lock");
        }
    }
    ~UpdateLock() { ::close(fd); }
};
struct ImportRows {
    std::vector<SourceSignature> signatures;
    std::vector<Alias> aliases;
};
ImportRows load_rows(ArchiveReader &archive, const fs::path &identities, const fs::path &canonical,
                     uint32_t part) {
    struct Slot {
        GenomeId id;
        size_t row = SIZE_MAX;
        bool routed = false;
        bool canonical_self = false;
    };
    std::unordered_map<std::string_view, Slot> live;
    archive.scan_genome_accessions([&](auto acc, GenomeId id) {
        if (!archive.is_deleted(id))
            require(live.emplace(acc, Slot{id}).second, "duplicate live accession");
    });
    require(live.size() == archive.archive_stats().n_genomes_live, "live accession census mismatch");
    ImportRows result;
    result.signatures.reserve(live.size());
    table<4>(identities, signature_header, [&](const auto &r) {
        auto it = live.find(r[0]);
        require(it != live.end() && it->second.row == SIZE_MAX,
                "duplicate or non-live signature accession: " + std::string(r[0]));
        auto bp = number(r[1]), n = number(r[2]);
        require(n && bp >= n, "invalid bp/contigs");
        it->second.row = result.signatures.size();
        result.signatures.push_back({it->second.id, bp, n, decode_hex(r[3])});
    });
    require(result.signatures.size() == live.size(), "missing live signatures");
    table<5>(canonical, canonical_header, [&](const auto &r) {
        auto it = live.find(r[0]);
        require(it != live.end() && !it->second.routed, "duplicate or non-live canonical source");
        const auto cp = number(r[3]);
        require(number(r[1]) == part && cp <= UINT32_MAX && !r[2].empty() && r[2].size() <= UINT32_MAX,
                "invalid canonical part/accession");
        require(r[2].find('\0') == std::string_view::npos && r[2].find('\r') == std::string_view::npos,
                "invalid character in canonical accession");
        const auto &sig = result.signatures[it->second.row];
        require(sig.digest == decode_hex(r[4]),
                "mapping differs from native digest for " + std::string(r[0]));
        if (cp == part) {
            auto target = live.find(r[2]);
            require(target != live.end(), "canonical target missing in same part");
            const auto &t = result.signatures[target->second.row];
            require(sig.bp == t.bp && sig.contigs == t.contigs && sig.digest == t.digest,
                    "same-part canonical identity mismatch");
        }
        if (r[0] != r[2] || part != cp)
            result.aliases.push_back({it->second.id, static_cast<uint32_t>(cp), std::string(r[2])});
        it->second.routed = true;
        it->second.canonical_self = (r[0] == r[2] && part == cp);
    });
    require(std::all_of(live.begin(), live.end(), [](const auto &entry) { return entry.second.routed; }),
            "missing source-to-canonical rows");
    for (const auto &a : result.aliases)
        if (a.part == part)
            require(live.at(a.accession).canonical_self, "local target is itself an alias");
    return result;
}
void stage_append(const fs::path &path, const fs::path &tmp, const MmapFileReader &original,
                  const Toc &base, const Journal &j, const fs::path &identities,
                  const fs::path &canonical) {
    ArchiveReader archive;
    archive.open(path, OpenMode::Lookup);
    auto rows = load_rows(archive, identities, canonical, j.provenance.part);
    const auto existing = base.find_by_type(SEC_SSIG);
    if (!existing.empty()) {
        std::unordered_map<GenomeId, const SourceSignature *> supplied;
        for (const auto &row : rows.signatures)
            supplied.emplace(row.genome_id, &row);
        for (const auto *sec : existing) {
            for (const auto &native : read_source_signatures(original, *sec)) {
                if (archive.is_deleted(native.genome_id))
                    continue;
                auto it = supplied.find(native.genome_id);
                require(it != supplied.end() && it->second->bp == native.bp &&
                            it->second->contigs == native.contigs && it->second->digest == native.digest,
                        "supplied identities conflict with existing native source signatures");
                supplied.erase(it);
            }
        }
    }
    require(digest_file(identities) == j.provenance.signatures &&
                digest_file(canonical) == j.provenance.mapping,
            "source identity inputs changed during import");
    const auto tail = checked_tail(original, j.original_size, j.provenance.directory);
    const auto &h = base.header;
    AppendWriter w;
    w.create(tmp);
    w.append(&j, sizeof(j));
    w.seek_to(j.original_size);
    TocWriter updated;
    uint64_t id = 0;
    for (auto s : base.sections) {
        id = std::max(id, s.section_id);
        if (s.type != SEC_SCAL && s.type != SEC_SSIG)
            updated.add_section(s);
    }
    updated.add_section(write_source_signatures(w, ++id, rows.signatures));
    std::string payload;
    append(payload, CanonicalHeader{j.provenance, h.total_genome_count});
    for (const auto &a : rows.aliases) {
        append(payload, CanonicalEntry{a.gid, a.part, static_cast<uint32_t>(a.accession.size())});
        payload.append(a.accession);
    }
    SectionDesc sec{};
    sec.type = SEC_SCAL;
    sec.version = 1;
    sec.section_id = ++id;
    w.align(8);
    sec.file_offset = w.append(payload.data(), payload.size());
    sec.compressed_size = sec.uncompressed_size = payload.size();
    sec.item_count = rows.aliases.size();
    checksum_of(reinterpret_cast<const uint8_t *>(payload.data()), payload.size(), sec.checksum);
    updated.add_section(sec);
    auto header = original.ptr_at<FileHeader>(0);
    updated.finalize(w, h.generation + 1, h.live_genome_count, h.total_genome_count, tail.toc_offset,
                     h.catalog_root_section_id, h.accession_root_section_id, h.tombstone_root_section_id,
                     header->file_uuid_lo, header->file_uuid_hi);
    w.flush();
}
void sync_dir(const fs::path &dir) {
    const int fd = ::open((dir.empty() ? fs::path(".") : dir).c_str(), O_DIRECTORY | O_RDONLY);
    require(fd >= 0, "cannot open output directory");
    int rc = fsync(fd);
    ::close(fd);
    require(rc == 0, "directory fsync failed");
}
} // namespace

std::string source_directory_sha256(const fs::path &path) {
    MmapFileReader file;
    file.open(path);
    auto tail = bounded_tail(file, file.size());
    return hex(digest_bytes(file.data() + tail.toc_offset, file.size() - tail.toc_offset));
}

void update_source_identities(const fs::path &path, const fs::path &identities,
                              const fs::path &canonical, uint32_t part,
                              const std::string &directory_sha256) {
    UpdateLock lock(path);
    struct stat st {};
    require(fstat(lock.fd, &st) == 0 && S_ISREG(st.st_mode), "invalid archive");
    require(st.st_nlink == 1, "updating a hard-linked archive would modify other paths");
    Provenance prov{part, 0, decode_hex(directory_sha256), digest_file(identities),
                    digest_file(canonical)};
    fs::path journal = path.string() + ".source-identity.pending";
    MmapFileReader original;
    original.open(path);
    if (!fs::exists(journal)) {
        bounded_tail(original, original.size());
        const auto base = TocReader::read(original);
        for (auto s : base.find_by_type(SEC_SCAL)) {
            auto b = body(original, *s);
            const auto h = consume<CanonicalHeader>(b);
            if (h.provenance == prov && base.header.prev_toc_offset &&
                base.header.total_genome_count == h.total_genomes) {
                // Verify this is the direct result of the requested source generation.
                auto prev = base.header.prev_toc_offset;
                auto previous = original.ptr_at<TocHeader>(prev);
                require(previous->section_count <=
                            (original.size() - prev - sizeof(TocHeader)) / sizeof(SectionDesc),
                        "invalid previous directory");
                const auto old_size = prev + sizeof(TocHeader) +
                                      previous->section_count * sizeof(SectionDesc) +
                                      sizeof(TailLocator);
                checked_tail(original, old_size, prov.directory);
                const auto signatures = base.find_by_type(SEC_SSIG);
                require(signatures.size() == 1, "invalid existing source signature section count");
                read_source_signatures(original, *signatures.front());
                return;
            }
        }
        checked_tail(original, original.size(), prov.directory);
        Journal j{};
        j.inode = st.st_ino;
        j.device = st.st_dev;
        j.original_size = original.size();
        j.provenance = prov;
        const fs::path tmp = journal.string() + ".building." + std::to_string(getpid());
        try {
            stage_append(path, tmp, original, base, j, identities, canonical);
            fs::rename(tmp, journal);
            sync_dir(path.parent_path());
        } catch (...) {
            std::error_code ec;
            fs::remove(tmp, ec);
            throw;
        }
    }
    // A crash can only leave a prefix of the durable redo bytes in the archive.
    // Never truncate: replay only a matching prefix against the same inode and input files.
    MmapFileReader redo;
    redo.open(journal);
    const auto j = *redo.ptr_at<Journal>(0);
    require(j.magic == Journal{}.magic && j.device == uint64_t(st.st_dev) &&
                j.inode == uint64_t(st.st_ino) && j.provenance == prov,
            "staged update belongs to different inputs or inode");
    const auto parent_tail = checked_tail(original, j.original_size, prov.directory);
    require(j.original_size <= original.size() && original.size() <= redo.size(),
            "archive length changed during update");
    require(!std::memcmp(original.data() + j.original_size, redo.data() + j.original_size,
                         original.size() - j.original_size),
            "existing append differs from the recovery payload");
    const auto new_tail = bounded_tail(redo, redo.size());
    require(new_tail.toc_offset >= j.original_size, "recovery directory crosses the source boundary");
    const auto new_toc = TocReader::read(redo);
    require(new_toc.header.prev_toc_offset == parent_tail.toc_offset &&
                new_toc.header.generation == parent_tail.generation + 1,
            "recovery directory does not extend the expected source generation");
    require(new_toc.find_by_type(SEC_SCAL).size() == 1 && new_toc.find_by_type(SEC_SSIG).size() == 1,
            "invalid recovery directory");
    for (auto sec : new_toc.sections)
        if (sec.type == SEC_SCAL || sec.type == SEC_SSIG) {
            require(
                sec.file_offset >= j.original_size && sec.file_offset <= redo.size() &&
                    sec.compressed_size <= redo.size() - sec.file_offset &&
                    checksum_matches(redo.data() + sec.file_offset, sec.compressed_size, sec.checksum),
                "recovery section integrity failure");
        }
    for (uint64_t off = original.size(); off < redo.size();) {
        const size_t n = std::min<uint64_t>(8ULL << 20, redo.size() - off);
        auto written = pwrite(lock.fd, redo.data() + off, n, off);
        if (written < 0 && errno == EINTR)
            continue;
        require(written > 0, "append failed; retry the same command to resume");
        off += written;
    }
    require(fsync(lock.fd) == 0, "archive fsync failed");
    MmapFileReader result;
    result.open(path);
    const auto sealed = TocReader::read(result);
    require(result.size() == redo.size() && sealed.header.generation == new_toc.header.generation &&
                !std::memcmp(result.data() + j.original_size, redo.data() + j.original_size,
                             redo.size() - j.original_size),
            "archive append readback failed");
    fs::remove(journal);
    sync_dir(path.parent_path());
}

namespace {
using CanonicalVisitor =
    std::function<void(std::string_view, uint32_t, std::string_view, uint32_t, std::string_view)>;
bool visit_canonical_rows(const fs::path &path, const CanonicalVisitor &visitor) {
    MmapFileReader f;
    f.open(path);
    bounded_tail(f, f.size());
    const auto toc = TocReader::read(f);
    auto sections = toc.find_by_type(SEC_SCAL);
    if (sections.empty())
        return false;
    require(sections.size() == 1, "no unique global canonical mapping in archive");
    auto values = body(f, *sections.front());
    auto hdr = consume<CanonicalHeader>(values);
    require(hdr.total_genomes == toc.header.total_genome_count,
            "archive has new sources since canonicalization");
    std::unordered_map<GenomeId, std::pair<uint32_t, std::string_view>> aliases;
    for (uint64_t i = 0; i < sections.front()->item_count; ++i) {
        const auto e = consume<CanonicalEntry>(values);
        require(e.length && e.length <= values.size(), "invalid canonical name length");
        std::string_view acc(reinterpret_cast<const char *>(values.data()), e.length);
        require(aliases.emplace(e.id, std::make_pair(e.part, acc)).second, "duplicate canonical ID");
        values = values.subspan(e.length);
    }
    require(values.empty(), "unexpected trailing canonical bytes");
    ArchiveReader archive;
    archive.open(path, OpenMode::Lookup);
    std::unordered_map<GenomeId, std::string_view> live;
    std::unordered_map<std::string_view, GenomeId> live_names;
    archive.scan_genome_accessions([&](auto acc, auto gid) {
        if (!archive.is_deleted(gid)) {
            require(live.emplace(gid, acc).second && live_names.emplace(acc, gid).second,
                    "duplicate native accession or ID");
        }
    });
    for (const auto &[id, target] : aliases)
        if (live.contains(id) && target.first == hdr.provenance.part)
            require(live_names.contains(target.second) &&
                        !aliases.contains(live_names.at(target.second)),
                    "local canonical target is missing or is itself an alias");
    for (auto sec : toc.find_by_type(SEC_SSIG))
        for (const auto &row : read_source_signatures(f, *sec)) {
            if (archive.is_deleted(row.genome_id)) {
                aliases.erase(row.genome_id);
                continue;
            }
            const auto it = live.find(row.genome_id);
            require(it != live.end(), "invalid source ID");
            auto alias = aliases.find(row.genome_id);
            auto target =
                alias == aliases.end() ? std::make_pair(hdr.provenance.part, it->second) : alias->second;
            visitor(it->second, hdr.provenance.part, target.second, target.first, hex(row.digest));
            live.erase(it);
            if (alias != aliases.end())
                aliases.erase(alias);
        }
    require(live.empty() && aliases.empty(), "incomplete canonical section");
    return true;
}
} // namespace
bool visit_source_canonicals(
    const fs::path &path,
    const std::function<void(std::string_view, std::string_view, std::string_view)> &visitor) {
    return visit_canonical_rows(path,
                                [&](auto a, uint32_t, auto t, uint32_t, auto h) { visitor(a, t, h); });
}
void export_source_canonicals(const fs::path &path, std::ostream &out) {
    out << canonical_header << '\n';
    bool present = visit_canonical_rows(path, [&](auto a, auto p, auto t, auto tp, auto h) {
        out << a << '\t' << p << '\t' << t << '\t' << tp << '\t' << h << '\n';
    });
    require(present && bool(out), "canonical TSV unavailable or write failed");
}
} // namespace genopack
