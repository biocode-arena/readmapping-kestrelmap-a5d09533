#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <utility>
#include <vector>

#include "seq.hpp"

namespace kestrel {

struct Minimizer {
    uint64_t kmer;
    uint32_t pos;    // 0-based start on sequence
    uint8_t strand;  // 0 = forward canonical, 1 = revcomp canonical, 2 = palindrome
};

struct IndexParams {
    int k = 15;
    int w = 5;
    bool use_syncmer = false;
    int syncmer_s = 9;  // used only if use_syncmer == true; requires (k - s) even
};

// Deterministic canonical minimizer extractor matching reference and query identically.
inline void extract_minimizers(
    std::string_view seq,
    uint32_t seq_offset,
    const IndexParams& params,
    std::vector<Minimizer>& out
) {
    const int k = params.k;
    const int w = params.w;
    const size_t n = seq.size();
    if (n < static_cast<size_t>(k)) return;

    const uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
    const int shift = 2 * (k - 1);

    if (params.use_syncmer) {
        const int s = params.syncmer_s;
        const int t = (k - s) / 2;
        const int n_smer = k - s + 1;
        const uint64_t smask = (1ULL << (2 * s)) - 1ULL;
        uint64_t fk = 0, rk = 0;
        int span = 0;
        for (size_t i = 0; i < n; ++i) {
            int8_t c = TABLES.nt4[static_cast<uint8_t>(seq[i])];
            if (c < 0) {
                fk = rk = 0;
                span = 0;
                continue;
            }
            fk = ((fk << 2) | static_cast<uint64_t>(c)) & mask;
            rk = (rk >> 2) | (static_cast<uint64_t>(3 - c) << shift);
            if (++span < k) continue;
            uint64_t canon;
            uint8_t strand;
            if (fk < rk) {
                canon = fk;
                strand = 0;
            } else if (rk < fk) {
                canon = rk;
                strand = 1;
            } else {
                canon = fk;
                strand = 2;
            }
            uint64_t min_h = ~0ULL;
            int min_j = 0;
            for (int j = 0; j < n_smer; ++j) {
                uint64_t smer = (canon >> (2 * (n_smer - 1 - j))) & smask;
                uint64_t h = hash64(smer);
                if (h < min_h) {
                    min_h = h;
                    min_j = j;
                }
            }
            if (min_j == t) {
                out.push_back({canon, seq_offset + static_cast<uint32_t>(i - k + 1), strand});
            }
        }
        return;
    }

    struct WinItem {
        uint64_t h;
        uint64_t kmer;
        uint32_t pos;
        uint8_t strand;
    };
    std::array<WinItem, 256> buf{};
    const int buf_cap = 256;
    if (w > buf_cap) {
        throw std::runtime_error("Minimizer window size exceeds 256");
    }

    uint64_t fk = 0, rk = 0;
    int span = 0;
    int win_fill = 0;
    int buf_pos = 0;
    uint32_t last_emitted = UINT32_MAX;

    auto flush_short_run = [&]() {
        if (win_fill > 0 && win_fill < w) {
            int best_idx = 0;
            uint64_t best_h = buf[0].h;
            for (int j = 1; j < win_fill; ++j) {
                if (buf[j].h <= best_h) {
                    best_h = buf[j].h;
                    best_idx = j;
                }
            }
            if (buf[best_idx].pos != last_emitted) {
                out.push_back({buf[best_idx].kmer, buf[best_idx].pos, buf[best_idx].strand});
                last_emitted = buf[best_idx].pos;
            }
        }
        win_fill = 0;
        buf_pos = 0;
        last_emitted = UINT32_MAX;
    };

    int min_idx = -1;
    uint64_t min_h = ~0ULL;

    for (size_t i = 0; i < n; ++i) {
        int8_t c = TABLES.nt4[static_cast<uint8_t>(seq[i])];
        if (c < 0) {
            flush_short_run();
            fk = rk = 0;
            span = 0;
            min_idx = -1;
            min_h = ~0ULL;
            continue;
        }
        fk = ((fk << 2) | static_cast<uint64_t>(c)) & mask;
        rk = (rk >> 2) | (static_cast<uint64_t>(3 - c) << shift);
        if (++span < k) continue;

        uint64_t canon;
        uint8_t strand;
        if (fk < rk) {
            canon = fk;
            strand = 0;
        } else if (rk < fk) {
            canon = rk;
            strand = 1;
        } else {
            canon = fk;
            strand = 2;
        }
        uint64_t h = hash64(canon);
        uint32_t kpos = seq_offset + static_cast<uint32_t>(i - k + 1);
        buf[buf_pos] = {h, canon, kpos, strand};

        if (win_fill < w) {
            ++win_fill;
            if (min_idx < 0 || h <= min_h) {
                min_h = h;
                min_idx = buf_pos;
            }
            if (win_fill == w) {
                if (buf[min_idx].pos != last_emitted) {
                    out.push_back({buf[min_idx].kmer, buf[min_idx].pos, buf[min_idx].strand});
                    last_emitted = buf[min_idx].pos;
                }
            }
        } else {
            if (h <= min_h) {
                min_h = h;
                min_idx = buf_pos;
            } else if (buf_pos == min_idx) {
                // Old minimum just got overwritten; rescan window from oldest to newest
                int best_idx = (buf_pos + 1) % w;
                uint64_t best_h = buf[best_idx].h;
                for (int step = 1; step < w; ++step) {
                    int idx = (buf_pos + 1 + step) % w;
                    if (buf[idx].h <= best_h) {
                        best_h = buf[idx].h;
                        best_idx = idx;
                    }
                }
                min_idx = best_idx;
                min_h = best_h;
            }
            if (buf[min_idx].pos != last_emitted) {
                out.push_back({buf[min_idx].kmer, buf[min_idx].pos, buf[min_idx].strand});
                last_emitted = buf[min_idx].pos;
            }
        }

        if (++buf_pos == w) buf_pos = 0;
    }
    flush_short_run();
}

struct SeedLookupResult {
    uint32_t count = 0;
    bool is_inline = false;
    uint32_t inline_pos = 0;
    uint8_t inline_strand = 0;
    const uint32_t* occ_pos = nullptr;
    const uint64_t* occ_strand = nullptr;
    uint32_t occ_offset = 0;

    void get(uint32_t i, uint32_t& pos, uint8_t& strand) const {
        if (is_inline) {
            pos = inline_pos;
            strand = inline_strand;
        } else {
            uint64_t idx = static_cast<uint64_t>(occ_offset) + i;
            pos = occ_pos[idx];
            strand = static_cast<uint8_t>((occ_strand[idx >> 6] >> (idx & 63)) & 1ULL);
        }
    }
};

class MinimizerIndex {
public:
    IndexParams params;

    void build(const Reference& ref, const IndexParams& p, int threads) {
        params = p;
        threads = std::max(1, threads);
        const uint64_t total_len = ref.total_len();
        if (total_len < 20000000ULL) {
            part_bits_ = 6;  // 64 partitions
        } else if (total_len < 400000000ULL) {
            part_bits_ = 8;  // 256 partitions
        } else {
            part_bits_ = 10;  // 1024 partitions
        }
        const size_t n_parts = static_cast<size_t>(1) << part_bits_;
        const int part_shift = 64 - part_bits_;
        parts_.assign(n_parts, Partition{});

        // Build deterministic chunk jobs across contigs (handles single huge contigs in parallel).
        struct ChunkJob {
            uint64_t start;
            uint64_t len;
            uint32_t emit_min;
            uint32_t emit_max;
        };
        const uint64_t kChunk = 2000000ULL;
        const uint64_t kOverlap = static_cast<uint64_t>(params.k + params.w + 16);
        std::vector<ChunkJob> jobs;
        for (uint32_t cid = 0; cid < ref.num_contigs(); ++cid) {
            uint64_t cs = ref.contig_start(cid);
            uint64_t cl = ref.contig_len(cid);
            if (cl < static_cast<uint64_t>(params.k)) continue;
            if (cl <= kChunk + kOverlap) {
                jobs.push_back({cs, cl, static_cast<uint32_t>(cs), static_cast<uint32_t>(cs + cl)});
            } else {
                uint64_t off = 0;
                while (off < cl) {
                    uint64_t win_s = (off > kOverlap) ? (off - kOverlap) : 0;
                    uint64_t emit_s = off;
                    uint64_t emit_e = std::min(cl, off + kChunk);
                    uint64_t win_e = std::min(cl, emit_e + kOverlap);
                    jobs.push_back({
                        cs + win_s,
                        win_e - win_s,
                        static_cast<uint32_t>(cs + emit_s),
                        static_cast<uint32_t>(cs + emit_e)
                    });
                    off = emit_e;
                }
            }
        }

        if (params.k <= 15) {
            // Compact 8-byte packed seed: [kmer:30b << 33 | pos:32b << 1 | strand:1b]
            // Cuts Phase 1 peak memory in half and enables single-integer sorting.
            std::vector<std::vector<std::vector<uint64_t>>> job_parts(jobs.size());
            {
                std::atomic<size_t> next_job{0};
                auto worker = [&]() {
                    std::vector<Minimizer> mins;
                    while (true) {
                        size_t j = next_job.fetch_add(1, std::memory_order_relaxed);
                        if (j >= jobs.size()) break;
                        const ChunkJob& jb = jobs[j];
                        mins.clear();
                        extract_minimizers(
                            std::string_view(ref.seq.data() + jb.start, jb.len),
                            static_cast<uint32_t>(jb.start),
                            params,
                            mins
                        );
                        auto& buckets = job_parts[j];
                        buckets.resize(n_parts);
                        for (const auto& m : mins) {
                            if (m.pos < jb.emit_min || m.pos >= jb.emit_max) continue;
                            size_t pid = static_cast<size_t>(hash64(m.kmer) >> part_shift);
                            uint64_t st = (m.strand == 2) ? 0ULL : static_cast<uint64_t>(m.strand);
                            uint64_t packed = (m.kmer << 33) | (static_cast<uint64_t>(m.pos) << 1) | st;
                            buckets[pid].push_back(packed);
                        }
                    }
                };
                std::vector<std::thread> pool;
                int nt = std::min(threads, std::max(1, static_cast<int>(jobs.size())));
                pool.reserve(nt);
                for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
                for (auto& th : pool) th.join();
            }
            {
                std::atomic<size_t> next_part{0};
                auto worker = [&]() {
                    std::vector<uint64_t> all;
                    while (true) {
                        size_t pid = next_part.fetch_add(1, std::memory_order_relaxed);
                        if (pid >= n_parts) break;
                        size_t total = 0;
                        for (size_t j = 0; j < jobs.size(); ++j) total += job_parts[j][pid].size();
                        all.clear();
                        all.reserve(total);
                        for (size_t j = 0; j < jobs.size(); ++j) {
                            auto& v = job_parts[j][pid];
                            all.insert(all.end(), v.begin(), v.end());
                            std::vector<uint64_t>().swap(v);
                        }
                        if (all.empty()) continue;
                        std::sort(all.begin(), all.end());
                        all.erase(std::unique(all.begin(), all.end()), all.end());

                        size_t n_uniq = 0, n_multi = 0;
                        for (size_t i = 0; i < all.size(); ) {
                            uint64_t km = all[i] >> 33;
                            size_t j = i + 1;
                            while (j < all.size() && (all[j] >> 33) == km) ++j;
                            ++n_uniq;
                            if (j - i > 1) n_multi += (j - i);
                            i = j;
                        }
                        Partition& part = parts_[pid];
                        size_t cap = 1;
                        size_t need = static_cast<size_t>(n_uniq * 1.38) + 2;
                        while (cap < need) cap <<= 1;
                        part.mask = cap - 1;
                        part.table.assign(cap, Slot{~0ULL, 0ULL});
                        part.occ_pos.reserve(n_multi);
                        part.occ_strand.assign((n_multi + 63) >> 6, 0ULL);

                        for (size_t i = 0; i < all.size(); ) {
                            uint64_t kmer = all[i] >> 33;
                            size_t j = i + 1;
                            while (j < all.size() && (all[j] >> 33) == kmer) ++j;
                            uint32_t cnt = static_cast<uint32_t>(j - i);
                            uint64_t val = 0;
                            if (cnt == 1) {
                                uint64_t ps = all[i] & ((1ULL << 33) - 1ULL);
                                val = (1ULL << 63) | ps;
                            } else {
                                uint32_t off = static_cast<uint32_t>(part.occ_pos.size());
                                for (size_t m = i; m < j; ++m) {
                                    uint64_t oidx = part.occ_pos.size();
                                    uint32_t pos = static_cast<uint32_t>((all[m] >> 1) & 0xffffffffULL);
                                    part.occ_pos.push_back(pos);
                                    if (all[m] & 1ULL) {
                                        part.occ_strand[oidx >> 6] |= (1ULL << (oidx & 63));
                                    }
                                }
                                val = (static_cast<uint64_t>(cnt) << 32) | off;
                            }
                            size_t slot = static_cast<size_t>(hash64(kmer)) & part.mask;
                            while (part.table[slot].kmer != ~0ULL) slot = (slot + 1) & part.mask;
                            part.table[slot] = {kmer, val};
                            i = j;
                        }
                    }
                };
                std::vector<std::thread> pool;
                int nt = std::min(threads, static_cast<int>(n_parts));
                pool.reserve(nt);
                for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
                for (auto& th : pool) th.join();
            }
            return;
        }

        // Phase 1: parallel extraction into per-job partitioned buffers (k > 15)
        std::vector<std::vector<std::vector<RawSeed>>> job_parts(jobs.size());
        {
            std::atomic<size_t> next_job{0};
            auto worker = [&]() {
                std::vector<Minimizer> mins;
                while (true) {
                    size_t j = next_job.fetch_add(1, std::memory_order_relaxed);
                    if (j >= jobs.size()) break;
                    const ChunkJob& jb = jobs[j];
                    mins.clear();
                    extract_minimizers(
                        std::string_view(ref.seq.data() + jb.start, jb.len),
                        static_cast<uint32_t>(jb.start),
                        params,
                        mins
                    );
                    auto& buckets = job_parts[j];
                    buckets.resize(n_parts);
                    for (const auto& m : mins) {
                        if (m.pos < jb.emit_min || m.pos >= jb.emit_max) continue;
                        size_t pid = static_cast<size_t>(hash64(m.kmer) >> part_shift);
                        uint8_t st = (m.strand == 2) ? 0 : m.strand;
                        buckets[pid].push_back({m.kmer, m.pos, st});
                    }
                }
            };
            std::vector<std::thread> pool;
            int nt = std::min(threads, std::max(1, static_cast<int>(jobs.size())));
            pool.reserve(nt);
            for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
        }

        // Phase 2: parallel per-partition merge, sort, deduplicate, and hash table construction
        {
            std::atomic<size_t> next_part{0};
            auto worker = [&]() {
                std::vector<RawSeed> all;
                while (true) {
                    size_t pid = next_part.fetch_add(1, std::memory_order_relaxed);
                    if (pid >= n_parts) break;
                    size_t total = 0;
                    for (size_t j = 0; j < jobs.size(); ++j) {
                        total += job_parts[j][pid].size();
                    }
                    all.clear();
                    all.reserve(total);
                    for (size_t j = 0; j < jobs.size(); ++j) {
                        auto& v = job_parts[j][pid];
                        all.insert(all.end(), v.begin(), v.end());
                        std::vector<RawSeed>().swap(v);
                    }
                    if (all.empty()) continue;
                    std::sort(all.begin(), all.end(), [](const RawSeed& a, const RawSeed& b) {
                        if (a.kmer != b.kmer) return a.kmer < b.kmer;
                        if (a.pos != b.pos) return a.pos < b.pos;
                        return a.strand < b.strand;
                    });
                    // Deduplicate exact identical (kmer, pos, strand) (safe against chunk borders)
                    size_t widx = 0;
                    for (size_t i = 0; i < all.size(); ++i) {
                        if (widx == 0 || all[i].kmer != all[widx - 1].kmer ||
                            all[i].pos != all[widx - 1].pos ||
                            all[i].strand != all[widx - 1].strand) {
                            all[widx++] = all[i];
                        }
                    }
                    all.resize(widx);

                    // Count unique k-mers and multi-occurrence count
                    size_t n_uniq = 0;
                    size_t n_multi = 0;
                    for (size_t i = 0; i < all.size(); ) {
                        size_t j = i + 1;
                        while (j < all.size() && all[j].kmer == all[i].kmer) ++j;
                        ++n_uniq;
                        if (j - i > 1) n_multi += (j - i);
                        i = j;
                    }

                    Partition& part = parts_[pid];
                    size_t cap = 1;
                    size_t need = static_cast<size_t>(n_uniq * 1.38) + 2;
                    while (cap < need) cap <<= 1;
                    part.mask = cap - 1;
                    part.table.assign(cap, Slot{~0ULL, 0ULL});
                    part.occ_pos.reserve(n_multi);
                    part.occ_strand.assign((n_multi + 63) >> 6, 0ULL);

                    for (size_t i = 0; i < all.size(); ) {
                        size_t j = i + 1;
                        while (j < all.size() && all[j].kmer == all[i].kmer) ++j;
                        uint64_t kmer = all[i].kmer;
                        uint32_t cnt = static_cast<uint32_t>(j - i);
                        uint64_t val = 0;
                        if (cnt == 1) {
                            uint64_t ps = (static_cast<uint64_t>(all[i].pos) << 1) | all[i].strand;
                            val = (1ULL << 63) | ps;
                        } else {
                            uint32_t off = static_cast<uint32_t>(part.occ_pos.size());
                            for (size_t m = i; m < j; ++m) {
                                uint64_t oidx = part.occ_pos.size();
                                part.occ_pos.push_back(all[m].pos);
                                if (all[m].strand) {
                                    part.occ_strand[oidx >> 6] |= (1ULL << (oidx & 63));
                                }
                            }
                            val = (static_cast<uint64_t>(cnt) << 32) | off;
                        }
                        size_t slot = static_cast<size_t>(hash64(kmer)) & part.mask;
                        while (part.table[slot].kmer != ~0ULL) {
                            slot = (slot + 1) & part.mask;
                        }
                        part.table[slot] = {kmer, val};
                        i = j;
                    }
                }
            };
            std::vector<std::thread> pool;
            int nt = std::min(threads, static_cast<int>(n_parts));
            pool.reserve(nt);
            for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
        }
    }

    SeedLookupResult lookup(uint64_t kmer) const {
        SeedLookupResult res;
        uint64_t h = hash64(kmer);
        size_t pid = static_cast<size_t>(h >> (64 - part_bits_));
        const Partition& part = parts_[pid];
        if (part.table.empty()) return res;
        size_t slot = static_cast<size_t>(h) & part.mask;
        while (true) {
            const Slot& s = part.table[slot];
            if (s.kmer == ~0ULL) return res;
            if (s.kmer == kmer) {
                if (s.val & (1ULL << 63)) {
                    res.count = 1;
                    res.is_inline = true;
                    uint64_t ps = s.val & ((1ULL << 63) - 1ULL);
                    res.inline_pos = static_cast<uint32_t>(ps >> 1);
                    res.inline_strand = static_cast<uint8_t>(ps & 1ULL);
                } else {
                    res.count = static_cast<uint32_t>(s.val >> 32);
                    res.is_inline = false;
                    res.occ_offset = static_cast<uint32_t>(s.val & 0xffffffffULL);
                    res.occ_pos = part.occ_pos.data();
                    res.occ_strand = part.occ_strand.data();
                }
                return res;
            }
            slot = (slot + 1) & part.mask;
        }
    }

private:
    struct RawSeed {
        uint64_t kmer;
        uint32_t pos;
        uint8_t strand;
    };

    struct Slot {
        uint64_t kmer;
        uint64_t val;
    };

    struct Partition {
        size_t mask = 0;
        std::vector<Slot> table;
        std::vector<uint32_t> occ_pos;
        std::vector<uint64_t> occ_strand;
    };

    int part_bits_ = 6;
    std::vector<Partition> parts_;
};

}  // namespace kestrel
