#include "output.h"
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <set>


// ===========================================================================
// Binary file format  (version 2; version 1 is still readable)
//
//  HEADER      64 bytes, packed (see RohBinHeader below)
//  CHROM TABLE n_chroms entries:  int32 idx | uint8 name_len | char name[]
//  SAMPLE TABLE n_samples entries: uint8 fid_len | char fid[] |
//                                  uint8 iid_len | char iid[]
//  ROH RECORDS n_records × 24 bytes  (RohRecord, see scan_roh.h)
//
//  Version 1 differs only in the 8-bit chromosome fields: header n_chroms
//  is uint8, chrom table idx is uint8, and records are 21 bytes (packed,
//  uint8 chrom_idx).  It could hold at most 255 chromosomes.
//
//  All multi-byte integers are native (little-endian on x86 / arm64).
// ===========================================================================

#pragma pack(push, 1)
struct RohBinHeader {
    char     magic[4];      // "ROHB"
    uint32_t version;       // 2
    uint64_t n_records;
    uint32_t n_samples;
    uint32_t n_snps;        // BIM row count (for cross-validation)
    uint32_t n_chroms;      // unique chromosomes in this file
    uint8_t  reserved[36];  // zeros
};

struct RohBinHeaderV1 {
    char     magic[4];      // "ROHB"
    uint32_t version;       // 1
    uint64_t n_records;
    uint32_t n_samples;
    uint32_t n_snps;
    uint8_t  n_chroms;
    uint8_t  reserved[39];
};

struct RohRecordV1 {
    int32_t  sample_idx;
    uint8_t  chrom_idx;
    int32_t  start_bp;
    int32_t  end_bp;
    int32_t  n_snps;
    int16_t  n_het;
    int16_t  n_missing;
};
#pragma pack(pop)

static_assert(sizeof(RohBinHeader)   == 64, "RohBinHeader must be 64 bytes");
static_assert(sizeof(RohBinHeaderV1) == 64, "RohBinHeaderV1 must be 64 bytes");
static_assert(sizeof(RohRecordV1)    == 21, "RohRecordV1 must be 21 bytes");


// ---------------------------------------------------------------------------
// Low-level I/O helpers (throw on any failure)
// ---------------------------------------------------------------------------

static void w_raw(FILE* f, const void* buf, size_t n) {
    if (fwrite(buf, 1, n, f) != n)
        throw std::runtime_error("binary write error");
}
static void r_raw(FILE* f, void* buf, size_t n) {
    if (fread(buf, 1, n, f) != n)
        throw std::runtime_error("binary read error (unexpected end of file)");
}
static void w_u8(FILE* f, uint8_t v) { w_raw(f, &v, 1); }
static uint8_t r_u8(FILE* f) { uint8_t v; r_raw(f, &v, 1); return v; }
static void w_i32(FILE* f, int32_t v) { w_raw(f, &v, 4); }
static int32_t r_i32(FILE* f) { int32_t v; r_raw(f, &v, 4); return v; }

static void w_str(FILE* f, const std::string& s) {
    if (s.size() > 255)
        throw std::runtime_error("string too long for binary format (max 255 chars)");
    w_u8(f, static_cast<uint8_t>(s.size()));
    if (!s.empty()) w_raw(f, s.data(), s.size());
}
static std::string r_str(FILE* f) {
    uint8_t len = r_u8(f);
    if (len == 0) return {};
    std::string s(len, '\0');
    r_raw(f, &s[0], len);
    return s;
}


// ===========================================================================
// write_roh_binary
// ===========================================================================

void write_roh_binary(
    const std::string&            path,
    const std::vector<RohRecord>& records,
    const FamData&                fam,
    const BimData&                bim)
{
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot open for writing: " + path);

    try {
        // Collect unique chrom indices from records (sorted)
        std::set<int32_t> seen;
        for (const auto& r : records) seen.insert(r.chrom_idx);
        std::vector<int32_t> chrom_idxs(seen.begin(), seen.end());

        // Write header
        RohBinHeader hdr;
        memset(&hdr, 0, sizeof(hdr));
        hdr.magic[0] = 'R'; hdr.magic[1] = 'O';
        hdr.magic[2] = 'H'; hdr.magic[3] = 'B';
        hdr.version   = 2;
        hdr.n_records = static_cast<uint64_t>(records.size());
        hdr.n_samples = static_cast<uint32_t>(fam.samples.size());
        hdr.n_snps    = static_cast<uint32_t>(bim.snps.size());
        hdr.n_chroms  = static_cast<uint32_t>(chrom_idxs.size());
        w_raw(f, &hdr, sizeof(hdr));

        // Write chrom table
        for (int32_t cidx : chrom_idxs) {
            const std::string name =
                (cidx >= 0 && static_cast<size_t>(cidx) < bim.chrom_names.size() &&
                 !bim.chrom_names[cidx].empty())
                ? bim.chrom_names[cidx]
                : std::to_string(cidx);
            w_i32(f, cidx);
            w_str(f, name);
        }

        // Write sample table
        for (const auto& s : fam.samples) {
            w_str(f, s.fid);
            w_str(f, s.iid);
        }

        // Write ROH records (bulk)
        if (!records.empty())
            w_raw(f, records.data(), sizeof(RohRecord) * records.size());

    } catch (...) {
        fclose(f);
        throw;
    }
    fclose(f);
}


// ===========================================================================
// read_roh_binary
// ===========================================================================

RohBinaryData read_roh_binary(const std::string& path)
{
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) throw std::runtime_error("cannot open for reading: " + path);

    RohBinaryData out;

    try {
        RohBinHeader hdr;
        r_raw(f, &hdr, sizeof(hdr));

        if (hdr.magic[0] != 'R' || hdr.magic[1] != 'O' ||
            hdr.magic[2] != 'H' || hdr.magic[3] != 'B')
            throw std::runtime_error("not a valid ROHB file: " + path);
        if (hdr.version != 1 && hdr.version != 2)
            throw std::runtime_error("unsupported ROHB version: " + path);

        const bool     v1        = (hdr.version == 1);
        uint32_t       n_chroms  = hdr.n_chroms;
        if (v1) {
            RohBinHeaderV1 hdr1;
            memcpy(&hdr1, &hdr, sizeof(hdr1));
            n_chroms = hdr1.n_chroms;
        }

        // Read chrom table
        for (uint32_t i = 0; i < n_chroms; ++i) {
            const int32_t cidx = v1 ? static_cast<int32_t>(r_u8(f)) : r_i32(f);
            std::string   name = r_str(f);
            if (cidx < 0)
                throw std::runtime_error("invalid chromosome index in: " + path);
            if (static_cast<size_t>(cidx) >= out.chrom_names.size())
                out.chrom_names.resize(static_cast<size_t>(cidx) + 1);
            out.chrom_names[cidx] = name;
        }

        // Read sample table
        out.fam.samples.resize(hdr.n_samples);
        for (uint32_t i = 0; i < hdr.n_samples; ++i) {
            out.fam.samples[i].fid = r_str(f);
            out.fam.samples[i].iid = r_str(f);
        }

        // Read ROH records (bulk)
        const size_t n_records = static_cast<size_t>(hdr.n_records);
        out.records.resize(n_records);
        if (n_records > 0 && !v1) {
            r_raw(f, out.records.data(), sizeof(RohRecord) * n_records);
        } else if (n_records > 0) {
            std::vector<RohRecordV1> old(n_records);
            r_raw(f, old.data(), sizeof(RohRecordV1) * n_records);
            for (size_t k = 0; k < n_records; ++k) {
                RohRecord& r = out.records[k];
                r.sample_idx = old[k].sample_idx;
                r.chrom_idx  = old[k].chrom_idx;
                r.start_bp   = old[k].start_bp;
                r.end_bp     = old[k].end_bp;
                r.n_snps     = old[k].n_snps;
                r.n_het      = old[k].n_het;
                r.n_missing  = old[k].n_missing;
            }
        }

    } catch (...) {
        fclose(f);
        throw;
    }
    fclose(f);
    return out;
}
