#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace kestrel {

struct BaseTables {
    std::array<int8_t, 256> nt4{};
    std::array<char, 256> comp{};
    std::array<char, 256> upper{};

    constexpr BaseTables() {
        for (int i = 0; i < 256; ++i) {
            nt4[i] = -1;
            comp[i] = 'N';
            upper[i] = (i >= 'a' && i <= 'z') ? static_cast<char>(i - 'a' + 'A')
                                              : static_cast<char>(i);
        }
        nt4['A'] = nt4['a'] = 0;
        nt4['C'] = nt4['c'] = 1;
        nt4['G'] = nt4['g'] = 2;
        nt4['T'] = nt4['t'] = 3;
        nt4['U'] = nt4['u'] = 3;

        // Exact IUPAC complement mapping matching standard/SAM convention
        comp['A'] = comp['a'] = 'T';
        comp['C'] = comp['c'] = 'G';
        comp['G'] = comp['g'] = 'C';
        comp['T'] = comp['t'] = 'A';
        comp['U'] = comp['u'] = 'A';
        comp['R'] = comp['r'] = 'Y';
        comp['Y'] = comp['y'] = 'R';
        comp['S'] = comp['s'] = 'S';
        comp['W'] = comp['w'] = 'W';
        comp['K'] = comp['k'] = 'M';
        comp['M'] = comp['m'] = 'K';
        comp['B'] = comp['b'] = 'V';
        comp['V'] = comp['v'] = 'B';
        comp['D'] = comp['d'] = 'H';
        comp['H'] = comp['h'] = 'D';
        comp['N'] = comp['n'] = 'N';
    }
};

inline constexpr BaseTables TABLES{};

inline uint64_t hash64(uint64_t key, uint64_t mask = ~0ULL) {
    key = (~key + (key << 21)) & mask;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & mask;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & mask;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & mask;
    return key;
}

inline void revcomp_into(std::string_view src, std::string& dst) {
    dst.resize(src.size());
    const size_t n = src.size();
    for (size_t i = 0; i < n; ++i) {
        dst[i] = TABLES.comp[static_cast<uint8_t>(src[n - 1 - i])];
    }
}

struct Reference {
    std::vector<std::string> names;
    std::vector<uint64_t> offsets;  // size = names.size() + 1
    std::string seq;                // uppercase ASCII concatenated

    uint32_t num_contigs() const { return static_cast<uint32_t>(names.size()); }
    uint64_t total_len() const { return static_cast<uint64_t>(seq.size()); }

    uint64_t contig_start(uint32_t cid) const { return offsets[cid]; }
    uint64_t contig_end(uint32_t cid) const { return offsets[cid + 1]; }
    uint64_t contig_len(uint32_t cid) const { return offsets[cid + 1] - offsets[cid]; }

    uint32_t find_contig(uint64_t gpos) const {
        auto it = std::upper_bound(offsets.begin() + 1, offsets.end(), gpos);
        return static_cast<uint32_t>(it - offsets.begin() - 1);
    }

    static Reference load_fasta(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) {
            throw std::runtime_error("Cannot open reference FASTA: " + path);
        }
        Reference ref;
        ref.offsets.push_back(0);
        // Reserve approximate capacity from file size
        in.seekg(0, std::ios::end);
        std::streamoff fsize = in.tellg();
        in.seekg(0, std::ios::beg);
        if (fsize > 0) {
            ref.seq.reserve(static_cast<size_t>(fsize));
        }

        std::string line;
        bool in_contig = false;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') {
                line.pop_back();
            }
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (in_contig) {
                    ref.offsets.push_back(ref.seq.size());
                }
                size_t start = 1;
                while (start < line.size() && (line[start] == ' ' || line[start] == '\t')) {
                    ++start;
                }
                size_t end = start;
                while (end < line.size() && line[end] != ' ' && line[end] != '\t') {
                    ++end;
                }
                if (end == start) {
                    throw std::runtime_error("Empty contig name in reference FASTA: " + path);
                }
                ref.names.emplace_back(line.substr(start, end - start));
                in_contig = true;
            } else {
                if (!in_contig) {
                    throw std::runtime_error("Sequence before first header in FASTA: " + path);
                }
                const size_t old_sz = ref.seq.size();
                ref.seq.resize(old_sz + line.size());
                char* dst = ref.seq.data() + old_sz;
                for (size_t i = 0; i < line.size(); ++i) {
                    dst[i] = TABLES.upper[static_cast<uint8_t>(line[i])];
                }
            }
        }
        if (in_contig) {
            ref.offsets.push_back(ref.seq.size());
        }
        if (ref.names.empty()) {
            throw std::runtime_error("Empty reference FASTA: " + path);
        }
        if (ref.seq.size() > static_cast<size_t>(UINT32_MAX)) {
            throw std::runtime_error("Reference exceeds 32-bit coordinate limit (4.29 Gbp)");
        }
        return ref;
    }
};

struct FastqRecord {
    std::string qname;  // without leading '@' and without trailing /1 or /2 for paired reads
    std::string seq;    // uppercase ASCII
    std::string qual;   // raw ASCII Phred+33
};

struct CigarOp {
    uint32_t len;
    char op;  // 'M', 'I', 'D', 'S'
};

struct Alignment {
    bool mapped = false;
    bool is_reverse = false;
    uint32_t cid = 0;
    uint32_t pos = 0;         // 0-based on contig
    uint32_t ref_len = 0;
    uint32_t q_start = 0;     // 0-based on oriented query
    uint32_t q_end = 0;       // exclusive on oriented query
    uint32_t aligned = 0;     // count of M/=/X
    uint32_t nm = 0;          // exact edit distance (mismatches + I + D)
    int32_t score = -1000000;
    uint32_t n_seeds = 0;
    uint32_t rep_seeds = 0;
    uint32_t total_seeds = 0;
    bool rep_capped = false;
    uint8_t mapq = 0;
    std::vector<CigarOp> cigar;
};

}  // namespace kestrel
