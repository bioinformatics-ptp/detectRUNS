#include "bed_reader.h"
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <cstring>

#ifdef _WIN32
#  include <windows.h>
#else
#  include <sys/mman.h>
#  include <sys/stat.h>
#  include <fcntl.h>
#  include <unistd.h>
#endif


// ---------------------------------------------------------------------------
// 256-entry LUT: maps one BED byte to four int8_t genotype values.
//
// BED 2-bit encoding (two bits per sample, LSB first within byte):
//   00 = homozygous first allele  → 0
//   01 = missing                  → GENO_MISSING (-1)
//   10 = heterozygous             → 1
//   11 = homozygous second allele → 0
//
// The LUT is indexed by the raw byte value (0-255). Each entry is an array
// of four genotype values for the four samples packed in that byte.
// ---------------------------------------------------------------------------

static bool lut_ready = false;
static int8_t BED_LUT[256][4];

static void build_lut() {
    if (lut_ready) return;

    static const int8_t decode[4] = {
        GENO_HOM,      // 00 → homozygous
        GENO_MISSING,  // 01 → missing
        GENO_HET,      // 10 → heterozygous
        GENO_HOM       // 11 → homozygous
    };

    for (int byte_val = 0; byte_val < 256; byte_val++) {
        for (int sample_in_byte = 0; sample_in_byte < 4; sample_in_byte++) {
            int two_bits = (byte_val >> (sample_in_byte * 2)) & 0x03;
            BED_LUT[byte_val][sample_in_byte] = decode[two_bits];
        }
    }
    lut_ready = true;
}


// ---------------------------------------------------------------------------
// Chromosome name → index mapping
// Every distinct chromosome name gets its own index (0, 1, 2, ...) in order
// of first appearance in the BIM file, so any number of chromosomes or
// scaffolds is supported and no two names can share an index.
// ---------------------------------------------------------------------------

static int32_t chrom_name_to_idx(const std::string& name,
                                 std::unordered_map<std::string, int32_t>& map,
                                 std::vector<std::string>& rev) {
    auto it = map.find(name);
    if (it != map.end()) return it->second;

    const int32_t idx = static_cast<int32_t>(rev.size());
    map[name] = idx;
    rev.push_back(name);
    return idx;
}


// ---------------------------------------------------------------------------
// BIM parser
// Format: CHR  SNP_ID  cM  BP  A1  A2  (tab or space separated)
// ---------------------------------------------------------------------------

BimData parse_bim(const std::string& bim_path) {
    BimData bim;
    std::ifstream f(bim_path);
    if (!f.is_open())
        throw std::runtime_error("Cannot open BIM file: " + bim_path);

    std::string line, chrom_str, snp_id, cm_str, bp_str, a1, a2;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        if (!(ss >> chrom_str >> snp_id >> cm_str >> bp_str)) continue;
        ss >> a1 >> a2;  // optional — not used in scan

        SnpInfo si;
        si.chrom_idx = chrom_name_to_idx(chrom_str, bim.chrom_map, bim.chrom_names);
        // std::stoi stops at the first non-digit and would read "1e+05" as 1
        size_t used = 0;
        try {
            si.bp_pos = std::stoi(bp_str, &used);
        } catch (const std::exception&) {   // out of range or not a number
            used = 0;
        }
        if (used != bp_str.size())
            throw std::runtime_error("Position '" + bp_str + "' of SNP " + snp_id +
                                     " in " + bim_path + " is not a plain integer up to 2147483647");
        si.snp_name  = snp_id;
        bim.snps.push_back(si);
    }
    return bim;
}


// ---------------------------------------------------------------------------
// FAM parser
// Format: FID  IID  PAT  MAT  SEX  PHENO  (space separated)
// ---------------------------------------------------------------------------

FamData parse_fam(const std::string& fam_path) {
    FamData fam;
    std::ifstream f(fam_path);
    if (!f.is_open())
        throw std::runtime_error("Cannot open FAM file: " + fam_path);

    std::string line, fid, iid, rest;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        if (!(ss >> fid >> iid)) continue;
        SampleInfo si;
        si.fid = fid;
        si.iid = iid;
        fam.samples.push_back(si);
    }
    return fam;
}


// ---------------------------------------------------------------------------
// BED file open: validate magic bytes, detect layout, check the file size
// ---------------------------------------------------------------------------

BedFile open_bed(const std::string& bed_path,
                 int n_samples, int n_snps) {
    BedFile bed;
    bed.n_samples  = n_samples;
    bed.n_snps     = n_snps;
    bed.row_bytes  = (n_samples + 3) / 4;   // bytes per SNP row (SNP-major)
    bed.col_bytes  = (n_snps   + 3) / 4;    // bytes per individual row (individual-major)

    std::ifstream f(bed_path, std::ios::binary);
    if (!f.is_open())
        throw std::runtime_error("Cannot open BED file: " + bed_path);

    uint8_t magic[3] = {0, 0, 0};
    f.read(reinterpret_cast<char*>(magic), 3);
    if (f.gcount() != 3 || magic[0] != 0x6C || magic[1] != 0x1B)
        throw std::runtime_error("Not a valid PLINK BED file: " + bed_path);

    if (magic[2] == 0x01) {
        bed.layout = BedLayout::SNP_MAJOR;
    } else if (magic[2] == 0x00) {
        bed.layout = BedLayout::INDIVIDUAL_MAJOR;
    } else {
        throw std::runtime_error("Unknown BED layout byte in: " + bed_path);
    }

    // The file must have exactly the size implied by the .bim/.fam: a shorter
    // file would be read past its end (crash or zeros), a longer one with the
    // wrong row length.  Each row is padded to a whole byte, so the expected
    // size depends on the layout.
    const size_t expected = (bed.layout == BedLayout::SNP_MAJOR)
        ? 3 + static_cast<size_t>(n_snps)    * bed.row_bytes
        : 3 + static_cast<size_t>(n_samples) * bed.col_bytes;
    f.seekg(0, std::ios::end);
    const std::streamoff actual = f.tellg();
    if (actual < 0)
        throw std::runtime_error("Cannot read the size of BED file: " + bed_path);
    if (static_cast<size_t>(actual) != expected) {
        std::ostringstream msg;
        msg << "BED file size (" << actual << " bytes) does not match the .bim/.fam "
            << "(expected " << expected << " bytes for " << n_snps << " SNPs and "
            << n_samples << " samples); the file may be truncated, or the .bim/.fam "
            << "may belong to another dataset: " << bed_path;
        throw std::runtime_error(msg.str());
    }
    bed.file_size = expected;
    f.close();

    // memory-map the file
#ifdef _WIN32
    bed.win_file = CreateFileA(bed_path.c_str(), GENERIC_READ, FILE_SHARE_READ,
                               nullptr, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (bed.win_file == INVALID_HANDLE_VALUE)
        throw std::runtime_error("CreateFile failed: " + bed_path);

    bed.win_map = CreateFileMappingA(bed.win_file, nullptr, PAGE_READONLY, 0, 0, nullptr);
    if (!bed.win_map)
        throw std::runtime_error("CreateFileMapping failed: " + bed_path);

    bed.data = static_cast<const uint8_t*>(
        MapViewOfFile(bed.win_map, FILE_MAP_READ, 0, 0, 0));
    if (!bed.data)
        throw std::runtime_error("MapViewOfFile failed: " + bed_path);
#else
    bed.fd = open(bed_path.c_str(), O_RDONLY);
    if (bed.fd < 0)
        throw std::runtime_error("open() failed: " + bed_path);

    bed.data = static_cast<const uint8_t*>(
        mmap(nullptr, bed.file_size, PROT_READ, MAP_SHARED, bed.fd, 0));
    if (bed.data == MAP_FAILED)
        throw std::runtime_error("mmap() failed: " + bed_path);
#endif

    build_lut();
    return bed;
}


// ---------------------------------------------------------------------------
// BED file close: release mmap and handles
// ---------------------------------------------------------------------------

void close_bed(BedFile& bed) {
#ifdef _WIN32
    if (bed.data)     UnmapViewOfFile(bed.data);
    if (bed.win_map)  CloseHandle(bed.win_map);
    if (bed.win_file != INVALID_HANDLE_VALUE) CloseHandle(bed.win_file);
    bed.data     = nullptr;
    bed.win_map  = nullptr;
    bed.win_file = INVALID_HANDLE_VALUE;
#else
    if (bed.data && bed.data != MAP_FAILED)
        munmap(const_cast<uint8_t*>(bed.data), bed.file_size);
    if (bed.fd >= 0) close(bed.fd);
    bed.data = nullptr;
    bed.fd   = -1;
#endif
}


// ---------------------------------------------------------------------------
// Decode one SNP row (SNP-major layout) into caller-supplied buffer.
// snp_idx:    0-based SNP index
// out[]:      caller-allocated buffer of size n_samples
// ---------------------------------------------------------------------------

void decode_snp_row(const BedFile& bed, int snp_idx, int8_t* out) {
    const uint8_t* row = bed.data + 3 + static_cast<size_t>(snp_idx) * bed.row_bytes;

    int n = bed.n_samples;
    int full_bytes = n / 4;
    int remainder  = n % 4;

    for (int b = 0; b < full_bytes; b++) {
        const int8_t* decoded = BED_LUT[row[b]];
        out[b*4 + 0] = decoded[0];
        out[b*4 + 1] = decoded[1];
        out[b*4 + 2] = decoded[2];
        out[b*4 + 3] = decoded[3];
    }
    if (remainder) {
        const int8_t* decoded = BED_LUT[row[full_bytes]];
        for (int r = 0; r < remainder; r++)
            out[full_bytes*4 + r] = decoded[r];
    }
}


// ---------------------------------------------------------------------------
// Decode one individual row (individual-major layout) into caller buffer.
// ind_idx:    0-based individual index
// out[]:      caller-allocated buffer of size n_snps
// ---------------------------------------------------------------------------

void decode_individual_row(const BedFile& bed, int ind_idx, int8_t* out) {
    const uint8_t* row = bed.data + 3 + static_cast<size_t>(ind_idx) * bed.col_bytes;

    int n = bed.n_snps;
    int full_bytes = n / 4;
    int remainder  = n % 4;

    for (int b = 0; b < full_bytes; b++) {
        const int8_t* decoded = BED_LUT[row[b]];
        out[b*4 + 0] = decoded[0];
        out[b*4 + 1] = decoded[1];
        out[b*4 + 2] = decoded[2];
        out[b*4 + 3] = decoded[3];
    }
    if (remainder) {
        const int8_t* decoded = BED_LUT[row[full_bytes]];
        for (int r = 0; r < remainder; r++)
            out[full_bytes*4 + r] = decoded[r];
    }
}


// ---------------------------------------------------------------------------
// Decode a range of SNPs for all samples into a SNP x sample table, whatever
// the layout of the file.
// first_snp:  0-based index of the first SNP
// n_snps:     number of SNPs in the range
// out[]:      caller-allocated buffer of size n_snps * n_samples;
//             out[s * n_samples + i] = SNP first_snp+s of sample i
// ---------------------------------------------------------------------------

void decode_snp_block(const BedFile& bed, int first_snp, int n_snps, int8_t* out) {
    const size_t N = static_cast<size_t>(bed.n_samples);

    if (bed.layout == BedLayout::SNP_MAJOR) {
        for (int s = 0; s < n_snps; s++)
            decode_snp_row(bed, first_snp + s, out + static_cast<size_t>(s) * N);
        return;
    }

    // Individual-major: one row per sample, SNP j in byte j/4, bits (j%4)*2.
    // Only the bytes of the requested SNPs are read.
    for (size_t i = 0; i < N; i++) {
        const uint8_t* row = bed.data + 3 + i * bed.col_bytes;
        for (int s = 0; s < n_snps; s++) {
            const int j = first_snp + s;
            out[static_cast<size_t>(s) * N + i] = BED_LUT[row[j >> 2]][j & 3];
        }
    }
}
