#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

#include "align.hpp"
#include "index.hpp"
#include "seq.hpp"

namespace kestrel {

enum class Tech {
    Illumina,
    Ont,
    Hifi
};

struct MapperConfig {
    Tech tech = Tech::Illumina;
    IndexParams idx;
    AlignParams aln;
    int band_w = 16;
    int band_w_rescue = 40;
    uint32_t occ_cap_1 = 250;
    uint32_t occ_cap_2 = 1500;
    int max_chain_lookback = 48;
    int max_chain_bw = 60;
    int max_dist_ref = 300;
    int max_align_cands_1 = 36;
    int max_align_cands_2 = 48;
    int unpaired_pen = 17;
    double min_score_ratio = 0.35;
    double pass2_trigger_ratio = 0.72;
    int min_chain_score = 40;
    int min_aln_score = 60;
    int max_overhang = 4096;

    static MapperConfig for_tech(Tech t, uint64_t total_ref_len) {
        MapperConfig c;
        c.tech = t;
        if (t == Tech::Illumina) {
            if (total_ref_len <= 250000000ULL) {
                c.idx.k = 15;
                c.idx.w = 5;
            } else {
                c.idx.k = 15;
                c.idx.w = 10;
            }
            c.aln = {2, 4, 1, 6, 1, 10, 200};
            c.band_w = 10;
            c.band_w_rescue = 40;
            c.occ_cap_1 = 250;
            c.occ_cap_2 = 1500;
            c.max_chain_lookback = 48;
            c.max_chain_bw = 64;
            c.max_dist_ref = 350;
            c.max_align_cands_1 = 36;
            c.max_align_cands_2 = 48;
            c.unpaired_pen = 17;
            c.min_score_ratio = 0.35;
            c.pass2_trigger_ratio = 0.72;
        } else if (t == Tech::Ont) {
            c.idx.k = 15;
            c.idx.w = 10;
            c.aln = {2, 4, 1, 4, 2, 10, 400};
            c.band_w = 96;
            c.band_w_rescue = 128;
            c.occ_cap_1 = 500;
            c.occ_cap_2 = 2000;
            c.max_chain_lookback = 64;
            c.max_chain_bw = 2000;
            c.max_dist_ref = 10000;
            c.min_chain_score = 40;
            c.min_aln_score = 60;
            c.max_overhang = 4096;
        } else {
            c.idx.k = 19;
            c.idx.w = 19;
            c.aln = {2, 4, 1, 6, 2, 10, 400};
            c.band_w = 64;
            c.band_w_rescue = 96;
            c.occ_cap_1 = 500;
            c.occ_cap_2 = 2000;
            c.max_chain_lookback = 64;
            c.max_chain_bw = 1000;
            c.max_dist_ref = 10000;
            c.min_chain_score = 50;
            c.min_aln_score = 80;
            c.max_overhang = 4096;
        }
        return c;
    }
};

enum class PairOrient {
    FR,
    RF,
    FF
};

struct InsertModel {
    PairOrient orient = PairOrient::FR;
    double mean = 400.0;
    double std_dev = 120.0;
    int32_t min_ins = 50;
    int32_t max_ins = 1200;
    double lib_err_rate = 0.01;  // empirical edit rate estimated from calibration pairs
    bool calibrated = false;
};

struct Anchor {
    uint32_t cid;
    uint32_t rpos;
    uint32_t qpos;
    uint8_t rev;
    uint8_t klen;
    uint16_t occ_bucket;
};

struct Chain {
    uint32_t cid = 0;
    uint8_t rev = 0;
    int32_t score = 0;
    uint32_t q_start = 0;
    uint32_t q_end = 0;
    uint32_t r_start = 0;
    uint32_t r_end = 0;
    int64_t r_expect = 0;
    uint32_t n_anchors = 0;
    uint32_t rep_anchors = 0;
    bool rep_capped = false;
    std::vector<Anchor> anchors;
};

struct LocalRescueScratch {
    std::array<uint32_t, 16384> stamp{};
    std::array<int32_t, 16384> head{};
    std::vector<int32_t> next;
    std::vector<uint16_t> qpos;
    std::vector<int32_t> diag_bins;
    uint32_t cur_stamp = 1;
    struct Peak { int bin; int hits; };
    std::vector<Peak> peaks;
    std::vector<int> used_bins;
};

struct ScoredPair {
    size_t i, j;
    int32_t score;
};

struct WorkerScratch {
    AlignScratch aln;
    LocalRescueScratch rescue;
    std::string q1_rc, q2_rc;
    std::vector<Minimizer> mins;
    std::vector<Anchor> anchors;
    std::vector<int32_t> dp_score;
    std::vector<int32_t> dp_prev;
    std::vector<uint8_t> used_anchor;
    std::vector<size_t> order;
    std::vector<Chain> chains;
    std::vector<Chain> dedup;
    std::vector<Alignment> cands1, cands2, extra, rescued1, rescued2;
    std::vector<ScoredPair> conc_pairs;
};

inline void append_uint(std::string& out, uint64_t v) {
    char buf[24];
    char* p = buf + sizeof(buf);
    if (v == 0) {
        out.push_back('0');
        return;
    }
    while (v > 0) {
        *--p = static_cast<char>('0' + (v % 10));
        v /= 10;
    }
    out.append(p, static_cast<size_t>((buf + sizeof(buf)) - p));
}

inline void append_int(std::string& out, int64_t v) {
    if (v < 0) {
        out.push_back('-');
        append_uint(out, static_cast<uint64_t>(-v));
    } else {
        append_uint(out, static_cast<uint64_t>(v));
    }
}

inline bool same_locus(const Alignment& a, const Alignment& b, int32_t tol) {
    if (a.cid != b.cid || a.is_reverse != b.is_reverse) return false;
    int64_t da = static_cast<int64_t>(a.pos);
    int64_t db = static_cast<int64_t>(b.pos);
    return std::abs(da - db) <= tol;
}

inline uint8_t phred_mapq_short(
    int32_t best_sc,
    int32_t sub_sc,
    int32_t max_possible_sc,
    uint32_t n_ties,
    bool rep_capped,
    double rep_seed_frac,
    bool is_pair_pinned,
    double lib_err_rate = 0.01,
    int32_t unpaired_gap = 1000000
) {
    if (best_sc <= 0) return 0;
    int32_t gap = best_sc - sub_sc;
    if (gap <= 0) return 0;
    // Empirical Bayes per-SNP log-odds derived from library substitution/edit rate (clamped [0.004, 0.12])
    double p_eff = std::clamp(lib_err_rate, 0.004, 0.12);
    double q_per_snp = std::clamp(10.0 * std::log10(3.0 / p_eff), 12.0, 29.0);
    double id_frac = std::clamp(static_cast<double>(best_sc) / std::max(1, max_possible_sc), 0.0, 1.0);
    double id_scale = std::clamp((id_frac - 0.25) / 0.65, 0.35, 1.0);
    // 1 substitution difference equals match + mismatch = 6 score points
    double raw = (static_cast<double>(gap) / 6.0) * q_per_snp * id_scale;
    // Guard unpaired-penalty gaps so structural-variant priors stay calibrated
    if (is_pair_pinned && unpaired_gap < gap + 1) {
        raw = std::min(raw, 3.0 * static_cast<double>(std::max(0, unpaired_gap)) * id_scale + (gap - unpaired_gap) * (q_per_snp / 6.0));
    }
    if (n_ties > 1) {
        raw -= 10.0 * std::log10(static_cast<double>(n_ties));
    }
    if (rep_capped && !is_pair_pinned) {
        raw = std::min(raw, 15.0);
    }
    if (rep_seed_frac > 0.8 && !is_pair_pinned && gap < 12) {
        raw *= 0.7;
    }
    return static_cast<uint8_t>(std::clamp(std::lround(raw), 0L, 60L));
}

inline uint8_t phred_mapq_long(
    int32_t best_sc,
    int32_t sub_sc,
    uint32_t qlen,
    uint32_t n_seeds,
    uint32_t n_ties,
    bool rep_capped,
    double rep_seed_frac
) {
    if (best_sc <= 0 || qlen == 0) return 0;
    int32_t gap = best_sc - std::max<int32_t>(0, sub_sc);
    if (gap <= 0) return 0;
    double ratio = 1.0 - static_cast<double>(std::max<int32_t>(0, sub_sc)) / static_cast<double>(best_sc);
    double seed_fac = std::min(1.0, static_cast<double>(n_seeds) / 8.0);
    double q_by_gap = 2.0 * static_cast<double>(gap);
    double q_by_ratio = 60.0 * std::sqrt(std::max(0.0, ratio)) + 15.0 * ratio;
    double raw = std::min(q_by_gap, std::max(q_by_ratio, std::min(60.0, 0.35 * gap)));
    if (ratio < 0.01 && gap < 16) raw = std::min(raw, 15.0);
    raw *= (0.5 + 0.5 * seed_fac);
    if (n_ties > 1) {
        raw -= 10.0 * std::log10(static_cast<double>(n_ties));
    }
    if (rep_capped) raw = std::min(raw, 25.0);
    if (rep_seed_frac > 0.9 && gap < 20) raw *= 0.65;
    return static_cast<uint8_t>(std::clamp(std::lround(raw), 0L, 60L));
}

// Fast half-read ungapped screen to reject random single-seed noise without hurting indels or divergence.
inline bool passes_quick_screen(std::string_view q, std::string_view cseq, int64_t r_expect) {
    const int64_t qlen = static_cast<int64_t>(q.size());
    const int64_t clen = static_cast<int64_t>(cseq.size());
    if (qlen < 30 || r_expect < -20 || r_expect + qlen > clen + 20) return true;
    const int half = static_cast<int>(qlen / 2);
    const int max_mm = std::max(6, half / 4);
    if (r_expect >= 0 && r_expect + half <= clen) {
        int mm = 0;
        const char* rp = cseq.data() + r_expect;
        for (int i = 0; i < half; ++i) {
            if (q[i] != rp[i] && ++mm > max_mm) break;
        }
        if (mm <= max_mm) return true;
    } else {
        return true;
    }
    int64_t r2 = r_expect + qlen - half;
    if (r2 >= 0 && r2 + half <= clen) {
        int mm = 0;
        const char* rp = cseq.data() + r2;
        const char* qp = q.data() + (qlen - half);
        for (int i = 0; i < half; ++i) {
            if (qp[i] != rp[i] && ++mm > max_mm) break;
        }
        if (mm <= max_mm) return true;
    } else {
        return true;
    }
    return false;
}

class ReadMapper {
public:
    ReadMapper(const Reference& ref, const MinimizerIndex& idx, const MapperConfig& cfg)
        : ref_(ref), idx_(idx), cfg_(cfg) {}

    InsertModel calibrate_insert(const std::vector<std::pair<FastqRecord, FastqRecord>>& sample_pairs) const {
        InsertModel model;
        if (cfg_.tech != Tech::Illumina || sample_pairs.empty()) return model;

        WorkerScratch ws;
        std::vector<int32_t> fr_lens, rf_lens, ff_lens;
        const size_t limit = std::min<size_t>(sample_pairs.size(), 2000);
        fr_lens.reserve(limit);
        rf_lens.reserve(limit);
        ff_lens.reserve(limit);

        uint64_t err_nm = 0, err_bases = 0;
        for (size_t i = 0; i < limit; ++i) {
            const auto& r1 = sample_pairs[i].first;
            const auto& r2 = sample_pairs[i].second;
            Alignment a1 = map_single_short_best_unique(r1.seq, ws);
            if (!a1.mapped || a1.mapq < 20) continue;
            Alignment a2 = map_single_short_best_unique(r2.seq, ws);
            if (!a2.mapped || a2.mapq < 20) continue;
            if (a1.cid != a2.cid) continue;
            int64_t e1 = static_cast<int64_t>(a1.pos) + a1.ref_len;
            int64_t e2 = static_cast<int64_t>(a2.pos) + a2.ref_len;
            int64_t tlen = std::max(e1, e2) - std::min<int64_t>(a1.pos, a2.pos);
            if (tlen <= 0 || tlen > 2500) continue;
            err_nm += a1.nm + a2.nm;
            err_bases += a1.aligned + a2.aligned;
            if (!a1.is_reverse && a2.is_reverse && a1.pos <= a2.pos) {
                fr_lens.push_back(static_cast<int32_t>(tlen));
            } else if (a1.is_reverse && !a2.is_reverse && a2.pos <= a1.pos) {
                fr_lens.push_back(static_cast<int32_t>(tlen));
            } else if (a1.is_reverse && !a2.is_reverse && a1.pos < a2.pos) {
                rf_lens.push_back(static_cast<int32_t>(tlen));
            } else if (!a1.is_reverse && a2.is_reverse && a2.pos < a1.pos) {
                rf_lens.push_back(static_cast<int32_t>(tlen));
            } else if (a1.is_reverse == a2.is_reverse) {
                ff_lens.push_back(static_cast<int32_t>(tlen));
            }
        }

        const std::vector<int32_t>* chosen = &fr_lens;
        model.orient = PairOrient::FR;
        if (rf_lens.size() > chosen->size() && rf_lens.size() >= 30) {
            chosen = &rf_lens;
            model.orient = PairOrient::RF;
        }
        if (ff_lens.size() > chosen->size() && ff_lens.size() >= 30) {
            chosen = &ff_lens;
            model.orient = PairOrient::FF;
        }
        if (chosen->size() < 30) return model;

        std::vector<int32_t> v = *chosen;
        std::sort(v.begin(), v.end());
        size_t n = v.size();
        double med = v[n / 2];
        double q1 = v[n / 4];
        double q3 = v[(3 * n) / 4];
        double sd = (q3 - q1) / 1.34898;
        if (sd < 15.0) sd = 25.0;
        double sum = 0.0, sum2 = 0.0;
        size_t cnt = 0;
        for (int32_t x : v) {
            if (x >= med - 4.0 * sd && x <= med + 4.0 * sd) {
                sum += x;
                sum2 += static_cast<double>(x) * x;
                ++cnt;
            }
        }
        if (cnt >= 20) {
            double mu = sum / cnt;
            double var = std::max(0.0, sum2 / cnt - mu * mu);
            model.mean = mu;
            model.std_dev = std::clamp(std::sqrt(var), 20.0, 600.0);
        } else {
            model.mean = med;
            model.std_dev = std::clamp(sd, 20.0, 600.0);
        }
        model.min_ins = std::max<int32_t>(1, static_cast<int32_t>(std::floor(model.mean - 5.0 * model.std_dev)));
        model.max_ins = std::min<int32_t>(4000, static_cast<int32_t>(std::ceil(model.mean + 5.0 * model.std_dev)));
        int32_t p_lo = v[n / 200];
        int32_t p_hi = v[std::min(n - 1, (n * 199) / 200)];
        model.min_ins = std::min(model.min_ins, std::max<int32_t>(1, p_lo - 40));
        model.max_ins = std::max(model.max_ins, std::min<int32_t>(4000, p_hi + 80));
        if (err_bases > 0) {
            model.lib_err_rate = std::clamp(static_cast<double>(err_nm) / static_cast<double>(err_bases), 0.004, 0.12);
        }
        model.calibrated = true;
        return model;
    }

    void map_pair(
        const FastqRecord& r1,
        const FastqRecord& r2,
        const InsertModel& ins,
        WorkerScratch& ws,
        Alignment& out1,
        Alignment& out2,
        bool& proper_pair
    ) const {
        out1 = Alignment{};
        out2 = Alignment{};
        proper_pair = false;

        revcomp_into(r1.seq, ws.q1_rc);
        revcomp_into(r2.seq, ws.q2_rc);

        const int32_t max_sc1 = static_cast<int32_t>(r1.seq.size()) * cfg_.aln.match + 2 * cfg_.aln.end_bonus;
        const int32_t max_sc2 = static_cast<int32_t>(r2.seq.size()) * cfg_.aln.match + 2 * cfg_.aln.end_bonus;
        const int32_t min_sc1 = std::max(25, static_cast<int32_t>(std::floor(cfg_.min_score_ratio * 2.0 * r1.seq.size())));
        const int32_t min_sc2 = std::max(25, static_cast<int32_t>(std::floor(cfg_.min_score_ratio * 2.0 * r2.seq.size())));

        bool cap1 = false, cap2 = false;
        uint32_t tot_s1 = 0, tot_s2 = 0, rep_s1 = 0, rep_s2 = 0;
        find_short_candidates(r1.seq, ws.q1_rc, cfg_.occ_cap_1, false, cfg_.band_w, cfg_.max_align_cands_1, ws, ws.cands1, cap1, tot_s1, rep_s1);
        find_short_candidates(r2.seq, ws.q2_rc, cfg_.occ_cap_1, false, cfg_.band_w, cfg_.max_align_cands_1, ws, ws.cands2, cap2, tot_s2, rep_s2);

        filter_valid_short(ws.cands1, min_sc1, static_cast<uint32_t>(r1.seq.size()));
        filter_valid_short(ws.cands2, min_sc2, static_cast<uint32_t>(r2.seq.size()));

        auto check_has_concordant = [&](const Alignment& a, size_t mate_idx, const std::vector<Alignment>& others, int32_t req_sc) {
            for (const auto& b : others) {
                int32_t tlen = 0;
                bool ok = (mate_idx == 1) ? is_concordant(a, b, ins, tlen) : is_concordant(b, a, ins, tlen);
                if (ok && b.score >= req_sc) return true;
            }
            return false;
        };

        // Fast local mate rescue FIRST (often fixes diverged/indel mates in ~5 us without Pass 2!)
        ws.rescued1.clear();
        ws.rescued2.clear();
        size_t n_anch1 = std::min<size_t>(ws.cands1.size(), 6);
        for (size_t i = 0; i < n_anch1; ++i) {
            if (ws.cands1[i].score < ws.cands1[0].score - 24) break;
            if (!check_has_concordant(ws.cands1[i], 1, ws.cands2, static_cast<int32_t>(0.68 * max_sc2))) {
                rescue_mate(ws.cands1[i], r2.seq, ws.q2_rc, true, ins, min_sc2, ws, ws.rescued2);
            }
        }
        size_t n_anch2 = std::min<size_t>(ws.cands2.size(), 6);
        for (size_t j = 0; j < n_anch2; ++j) {
            if (ws.cands2[j].score < ws.cands2[0].score - 24) break;
            if (!check_has_concordant(ws.cands2[j], 2, ws.cands1, static_cast<int32_t>(0.68 * max_sc1))) {
                rescue_mate(ws.cands2[j], r1.seq, ws.q1_rc, false, ins, min_sc1, ws, ws.rescued1);
            }
        }
        if (!ws.rescued1.empty()) {
            merge_alignments(ws.cands1, ws.rescued1, 20);
            filter_valid_short(ws.cands1, min_sc1, static_cast<uint32_t>(r1.seq.size()));
        }
        if (!ws.rescued2.empty()) {
            merge_alignments(ws.cands2, ws.rescued2, 20);
            filter_valid_short(ws.cands2, min_sc2, static_cast<uint32_t>(r2.seq.size()));
        }

        // Pass 2a: higher occurrence cap WITHOUT 1-mismatch probing (fast for high-copy exact repeats!)
        bool need_cap2_1 = (cap1 && (ws.cands1.empty() || ws.cands1[0].score < static_cast<int32_t>(0.90 * max_sc1)));
        bool need_cap2_2 = (cap2 && (ws.cands2.empty() || ws.cands2[0].score < static_cast<int32_t>(0.90 * max_sc2)));
        if (need_cap2_1) {
            bool c2 = false; uint32_t ts = 0, rs = 0;
            find_short_candidates(r1.seq, ws.q1_rc, cfg_.occ_cap_2, false, cfg_.band_w_rescue, cfg_.max_align_cands_2, ws, ws.extra, c2, ts, rs);
            cap1 = c2;
            merge_alignments(ws.cands1, ws.extra, 20);
            filter_valid_short(ws.cands1, min_sc1, static_cast<uint32_t>(r1.seq.size()));
        }
        if (need_cap2_2) {
            bool c2 = false; uint32_t ts = 0, rs = 0;
            find_short_candidates(r2.seq, ws.q2_rc, cfg_.occ_cap_2, false, cfg_.band_w_rescue, cfg_.max_align_cands_2, ws, ws.extra, c2, ts, rs);
            cap2 = c2;
            merge_alignments(ws.cands2, ws.extra, 20);
            filter_valid_short(ws.cands2, min_sc2, static_cast<uint32_t>(r2.seq.size()));
        }

        // Pass 2b: sensitive 1-mismatch neighbor fallback only if still missing or low-scoring
        bool need_p2_1 = ws.cands1.empty() || ws.cands1[0].score < static_cast<int32_t>(cfg_.pass2_trigger_ratio * max_sc1);
        bool need_p2_2 = ws.cands2.empty() || ws.cands2[0].score < static_cast<int32_t>(cfg_.pass2_trigger_ratio * max_sc2);
        if (need_p2_1) {
            bool c2 = false; uint32_t ts = 0, rs = 0;
            find_short_candidates(r1.seq, ws.q1_rc, cfg_.occ_cap_2, true, cfg_.band_w_rescue, cfg_.max_align_cands_2, ws, ws.extra, c2, ts, rs);
            cap1 = cap1 && c2;
            merge_alignments(ws.cands1, ws.extra, 20);
            filter_valid_short(ws.cands1, min_sc1, static_cast<uint32_t>(r1.seq.size()));
        }
        if (need_p2_2) {
            bool c2 = false; uint32_t ts = 0, rs = 0;
            find_short_candidates(r2.seq, ws.q2_rc, cfg_.occ_cap_2, true, cfg_.band_w_rescue, cfg_.max_align_cands_2, ws, ws.extra, c2, ts, rs);
            cap2 = cap2 && c2;
            merge_alignments(ws.cands2, ws.extra, 20);
            filter_valid_short(ws.cands2, min_sc2, static_cast<uint32_t>(r2.seq.size()));
        }
        // If Pass 2 found a brand-new anchor for one mate, rescue the partner from it
        if (need_p2_1 && !ws.cands1.empty() && !check_has_concordant(ws.cands1[0], 1, ws.cands2, static_cast<int32_t>(0.65 * max_sc2))) {
            ws.rescued2.clear();
            rescue_mate(ws.cands1[0], r2.seq, ws.q2_rc, true, ins, min_sc2, ws, ws.rescued2);
            if (!ws.rescued2.empty()) {
                merge_alignments(ws.cands2, ws.rescued2, 20);
                filter_valid_short(ws.cands2, min_sc2, static_cast<uint32_t>(r2.seq.size()));
            }
        }
        if (need_p2_2 && !ws.cands2.empty() && !check_has_concordant(ws.cands2[0], 2, ws.cands1, static_cast<int32_t>(0.65 * max_sc1))) {
            ws.rescued1.clear();
            rescue_mate(ws.cands2[0], r1.seq, ws.q1_rc, false, ins, min_sc1, ws, ws.rescued1);
            if (!ws.rescued1.empty()) {
                merge_alignments(ws.cands1, ws.rescued1, 20);
                filter_valid_short(ws.cands1, min_sc1, static_cast<uint32_t>(r1.seq.size()));
            }
        }

        int32_t best_s1 = ws.cands1.empty() ? 0 : ws.cands1[0].score;
        int32_t best_s2 = ws.cands2.empty() ? 0 : ws.cands2[0].score;
        int32_t tol1 = std::max<int32_t>(25, static_cast<int32_t>(r1.seq.size() / 2));
        int32_t tol2 = std::max<int32_t>(25, static_cast<int32_t>(r2.seq.size() / 2));

        bool found_conc = false;
        int32_t best_pair_sc = -100000000;
        size_t best_i = 0, best_j = 0;

        ws.conc_pairs.clear();
        for (size_t i = 0; i < ws.cands1.size(); ++i) {
            for (size_t j = 0; j < ws.cands2.size(); ++j) {
                int32_t tlen = 0;
                if (is_concordant(ws.cands1[i], ws.cands2[j], ins, tlen)) {
                    double z = (static_cast<double>(tlen) - ins.mean) / std::max(20.0, ins.std_dev);
                    int32_t ipen = std::min<int32_t>(10, static_cast<int32_t>(std::floor(0.35 * z * z)));
                    int32_t psc = ws.cands1[i].score + ws.cands2[j].score - ipen;
                    ws.conc_pairs.push_back({i, j, psc});
                    if (!found_conc || psc > best_pair_sc) {
                        found_conc = true;
                        best_pair_sc = psc;
                        best_i = i;
                        best_j = j;
                    }
                }
            }
        }

        int32_t best_unpaired_sc = -100000000;
        if (!ws.cands1.empty() && !ws.cands2.empty()) {
            best_unpaired_sc = best_s1 + best_s2 - cfg_.unpaired_pen;
        } else if (!ws.cands1.empty()) {
            best_unpaired_sc = best_s1 - cfg_.unpaired_pen;
        } else if (!ws.cands2.empty()) {
            best_unpaired_sc = best_s2 - cfg_.unpaired_pen;
        }

        const double rep_frac1 = tot_s1 ? static_cast<double>(rep_s1) / tot_s1 : 0.0;
        const double rep_frac2 = tot_s2 ? static_cast<double>(rep_s2) / tot_s2 : 0.0;

        if (found_conc && best_pair_sc >= best_unpaired_sc) {
            proper_pair = true;
            out1 = ws.cands1[best_i];
            out2 = ws.cands2[best_j];

            int32_t sub_p1 = best_unpaired_sc;
            int32_t sub_p2 = best_unpaired_sc;
            uint32_t ties1 = 1, ties2 = 1;
            for (const auto& sp : ws.conc_pairs) {
                bool same1 = same_locus(ws.cands1[sp.i], out1, tol1);
                bool same2 = same_locus(ws.cands2[sp.j], out2, tol2);
                if (!same1) {
                    if (sp.score > sub_p1) sub_p1 = sp.score;
                    if (sp.score >= best_pair_sc - 2) ++ties1;
                }
                if (!same2) {
                    if (sp.score > sub_p2) sub_p2 = sp.score;
                    if (sp.score >= best_pair_sc - 2) ++ties2;
                }
            }
            int32_t max_pair_sc = max_sc1 + max_sc2;
            bool anch1 = (out1.n_seeds > out1.rep_seeds);
            bool anch2 = (out2.n_seeds > out2.rep_seeds);
            bool pair_cap = (cap1 && !anch1) && (cap2 && !anch2);
            int32_t ugap = best_pair_sc - best_unpaired_sc;
            out1.mapq = phred_mapq_short(best_pair_sc, sub_p1, max_pair_sc, ties1, pair_cap, std::min(rep_frac1, rep_frac2), true, ins.lib_err_rate, ugap);
            out2.mapq = phred_mapq_short(best_pair_sc, sub_p2, max_pair_sc, ties2, pair_cap, std::min(rep_frac1, rep_frac2), true, ins.lib_err_rate, ugap);
            if (pair_cap) {
                out1.mapq = std::min<uint8_t>(out1.mapq, 15);
                out2.mapq = std::min<uint8_t>(out2.mapq, 15);
            }
        } else {
            proper_pair = false;
            if (!ws.cands1.empty()) {
                out1 = ws.cands1[0];
                int32_t sub1 = 0;
                uint32_t ties1 = 1;
                for (size_t i = 1; i < ws.cands1.size(); ++i) {
                    if (!same_locus(ws.cands1[i], out1, tol1)) {
                        if (ws.cands1[i].score > sub1) sub1 = ws.cands1[i].score;
                        if (ws.cands1[i].score >= out1.score - 2) ++ties1;
                    }
                }
                bool anch1 = (out1.n_seeds > out1.rep_seeds);
                out1.mapq = phred_mapq_short(out1.score, sub1, max_sc1, ties1, cap1 && !anch1, rep_frac1, false, ins.lib_err_rate);
            }
            if (!ws.cands2.empty()) {
                out2 = ws.cands2[0];
                int32_t sub2 = 0;
                uint32_t ties2 = 1;
                for (size_t j = 1; j < ws.cands2.size(); ++j) {
                    if (!same_locus(ws.cands2[j], out2, tol2)) {
                        if (ws.cands2[j].score > sub2) sub2 = ws.cands2[j].score;
                        if (ws.cands2[j].score >= out2.score - 2) ++ties2;
                    }
                }
                bool anch2 = (out2.n_seeds > out2.rep_seeds);
                out2.mapq = phred_mapq_short(out2.score, sub2, max_sc2, ties2, cap2 && !anch2, rep_frac2, false, ins.lib_err_rate);
            }
        }
    }

    Alignment map_long(const FastqRecord& rec, WorkerScratch& ws) const {
        Alignment best;
        if (rec.seq.size() < static_cast<size_t>(cfg_.idx.k)) return best;
        const uint32_t qlen = static_cast<uint32_t>(rec.seq.size());
        revcomp_into(rec.seq, ws.q1_rc);

        bool rep_capped = false;
        uint32_t tot_mins = 0, rep_mins = 0;
        std::vector<Chain> chains = chain_long_read(rec.seq, cfg_.occ_cap_1, ws, rep_capped, tot_mins, rep_mins);
        if (chains.empty() || chains[0].score < cfg_.min_chain_score * 2) {
            bool c2 = false; uint32_t tm2 = 0, rm2 = 0;
            std::vector<Chain> chains2 = chain_long_read(rec.seq, cfg_.occ_cap_2, ws, c2, tm2, rm2);
            if (!chains2.empty() && (chains.empty() || chains2[0].score > chains[0].score)) {
                chains = std::move(chains2);
                rep_capped = c2;
                tot_mins = tm2;
                rep_mins = rm2;
            }
        }
        if (chains.empty()) return best;

        auto fwd_qspan = [&](const Chain& ch, uint32_t& qs, uint32_t& qe) {
            if (ch.rev == 0) {
                qs = ch.q_start;
                qe = ch.q_end;
            } else {
                qs = qlen - ch.q_end;
                qe = qlen - ch.q_start;
            }
        };
        std::vector<size_t> selected;
        selected.push_back(0);
        uint32_t p_qs = 0, p_qe = 0;
        fwd_qspan(chains[0], p_qs, p_qe);
        for (size_t i = 1; i < chains.size() && selected.size() < 4; ++i) {
            const Chain& pc = chains[0];
            const Chain& ci = chains[i];
            uint32_t c_qs = 0, c_qe = 0;
            fwd_qspan(ci, c_qs, c_qe);
            int32_t qov = static_cast<int32_t>(std::min(p_qe, c_qe)) - static_cast<int32_t>(std::max(p_qs, c_qs));
            int32_t min_span = static_cast<int32_t>(std::min(p_qe - p_qs, c_qe - c_qs));
            bool q_overlap = (min_span > 0 && qov * 2 >= min_span);
            bool same_loc = (pc.cid == ci.cid && pc.rev == ci.rev &&
                             std::abs(static_cast<int64_t>(pc.r_expect) - static_cast<int64_t>(ci.r_expect)) <= static_cast<int64_t>(qlen / 2 + 500));
            if (q_overlap && !same_loc && ci.score * 2 >= pc.score) {
                selected.push_back(i);
            }
        }

        std::vector<Alignment> alns;
        alns.reserve(selected.size());
        for (size_t idx_s : selected) {
            const Chain& ch = chains[idx_s];
            std::string_view qo = ch.rev ? std::string_view(ws.q1_rc) : std::string_view(rec.seq);
            Alignment a = align_long_chain(ch, qo, ws);
            if (a.mapped && a.score >= cfg_.min_aln_score && a.aligned * 2 >= qlen) {
                alns.push_back(std::move(a));
            }
        }
        if (alns.empty()) {
            const Chain& ch = chains[0];
            std::string_view qo = ch.rev ? std::string_view(ws.q1_rc) : std::string_view(rec.seq);
            Alignment a = align_long_chain(ch, qo, ws);
            if (a.mapped && a.score >= cfg_.min_aln_score) {
                alns.push_back(std::move(a));
            } else {
                return best;
            }
        }

        std::sort(alns.begin(), alns.end(), [](const Alignment& a, const Alignment& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.pos != b.pos) return a.pos < b.pos;
            return a.is_reverse < b.is_reverse;
        });

        best = alns[0];
        int32_t sub_sc = 0;
        uint32_t n_ties = 1;
        for (size_t i = 1; i < alns.size(); ++i) {
            if (!same_locus(alns[i], best, static_cast<int32_t>(qlen / 2 + 500))) {
                if (alns[i].score > sub_sc) sub_sc = alns[i].score;
                if (alns[i].score >= best.score - 10) ++n_ties;
            }
        }
        for (size_t i = 1; i < chains.size(); ++i) {
            const Chain& ci = chains[i];
            uint32_t c_qs = 0, c_qe = 0;
            fwd_qspan(ci, c_qs, c_qe);
            int32_t qov = static_cast<int32_t>(std::min(p_qe, c_qe)) - static_cast<int32_t>(std::max(p_qs, c_qs));
            bool same_loc = (chains[0].cid == ci.cid && chains[0].rev == ci.rev &&
                             std::abs(static_cast<int64_t>(chains[0].r_expect) - static_cast<int64_t>(ci.r_expect)) <= static_cast<int64_t>(qlen / 2 + 500));
            if (!same_loc && qov > 0 && ci.score >= static_cast<int32_t>(0.90 * chains[0].score)) {
                bool already = false;
                for (size_t s : selected) if (s == i) { already = true; break; }
                if (!already) {
                    sub_sc = std::max(sub_sc, static_cast<int32_t>(best.score * 0.90));
                    ++n_ties;
                }
            }
        }
        double rep_frac = tot_mins ? static_cast<double>(rep_mins) / tot_mins : 0.0;
        bool best_anchored = (best.n_seeds > best.rep_seeds);
        best.mapq = phred_mapq_long(best.score, sub_sc, qlen, best.n_seeds, n_ties, rep_capped && !best_anchored, rep_frac);
        return best;
    }

private:
    const Reference& ref_;
    const MinimizerIndex& idx_;
    const MapperConfig& cfg_;

    bool is_concordant(const Alignment& a1, const Alignment& a2, const InsertModel& ins, int32_t& tlen) const {
        if (!a1.mapped || !a2.mapped || a1.cid != a2.cid) return false;
        int64_t s1 = a1.pos, e1 = static_cast<int64_t>(a1.pos) + a1.ref_len;
        int64_t s2 = a2.pos, e2 = static_cast<int64_t>(a2.pos) + a2.ref_len;
        int64_t span = std::max(e1, e2) - std::min(s1, s2);
        if (span < ins.min_ins || span > ins.max_ins) return false;
        tlen = static_cast<int32_t>(span);
        if (ins.orient == PairOrient::FR) {
            if (!a1.is_reverse && a2.is_reverse) return s1 <= e2 && s2 >= s1 - 20;
            if (a1.is_reverse && !a2.is_reverse) return s2 <= e1 && s1 >= s2 - 20;
            return false;
        } else if (ins.orient == PairOrient::RF) {
            if (a1.is_reverse && !a2.is_reverse) return s1 <= s2 + 20;
            if (!a1.is_reverse && a2.is_reverse) return s2 <= s1 + 20;
            return false;
        } else {
            return a1.is_reverse == a2.is_reverse;
        }
    }

    Alignment map_single_short_best_unique(std::string_view q, WorkerScratch& ws) const {
        Alignment best;
        revcomp_into(q, ws.q1_rc);
        bool cap = false; uint32_t ts = 0, rs = 0;
        find_short_candidates(q, ws.q1_rc, cfg_.occ_cap_1, false, cfg_.band_w, 8, ws, ws.cands1, cap, ts, rs);
        int32_t min_sc = std::max(25, static_cast<int32_t>(std::floor(0.55 * 2.0 * q.size())));
        filter_valid_short(ws.cands1, min_sc, static_cast<uint32_t>(q.size()));
        if (ws.cands1.empty()) return best;
        best = ws.cands1[0];
        int32_t sub = 0;
        for (size_t i = 1; i < ws.cands1.size(); ++i) {
            if (!same_locus(ws.cands1[i], best, static_cast<int32_t>(q.size() / 2))) {
                sub = std::max(sub, ws.cands1[i].score);
            }
        }
        int32_t max_sc = static_cast<int32_t>(q.size()) * cfg_.aln.match + 2 * cfg_.aln.end_bonus;
        best.mapq = phred_mapq_short(best.score, sub, max_sc, 1, cap, ts ? static_cast<double>(rs) / ts : 0.0, false);
        return best;
    }

    void collect_anchors(
        std::string_view q,
        uint32_t occ_cap,
        bool probe_1mm,
        WorkerScratch& ws,
        bool& hit_cap,
        uint32_t& total_seeds,
        uint32_t& rep_seeds
    ) const {
        ws.anchors.clear();
        ws.mins.clear();
        hit_cap = false;
        total_seeds = 0;
        rep_seeds = 0;
        const int k = cfg_.idx.k;
        const uint32_t qlen = static_cast<uint32_t>(q.size());
        if (qlen < static_cast<uint32_t>(k)) return;

        uint32_t last_cid = UINT32_MAX;
        uint64_t last_cs = 0, last_ce = 0;
        auto resolve_contig = [&](uint32_t gpos, uint32_t& cid, uint32_t& rpos) {
            if (last_cid != UINT32_MAX && gpos >= last_cs && gpos < last_ce) {
                cid = last_cid;
                rpos = static_cast<uint32_t>(gpos - last_cs);
            } else {
                cid = ref_.find_contig(gpos);
                last_cid = cid;
                last_cs = ref_.contig_start(cid);
                last_ce = ref_.contig_end(cid);
                rpos = static_cast<uint32_t>(gpos - last_cs);
            }
        };

        auto push_hits = [&](uint64_t canon, uint32_t qpos, uint8_t qstrand) {
            SeedLookupResult res = idx_.lookup(canon);
            if (res.count == 0) return;
            ++total_seeds;
            if (res.count > occ_cap) {
                hit_cap = true;
                ++rep_seeds;
                return;
            }
            if (res.count > 20) ++rep_seeds;
            uint16_t occ_b = (res.count > 20) ? 1 : 0;
            for (uint32_t i = 0; i < res.count; ++i) {
                uint32_t gpos = 0;
                uint8_t rstrand = 0;
                res.get(i, gpos, rstrand);
                uint32_t cid = 0, rpos = 0;
                resolve_contig(gpos, cid, rpos);
                if (qstrand == 2) {
                    ws.anchors.push_back({cid, rpos, qpos, 0, static_cast<uint8_t>(k), occ_b});
                    ws.anchors.push_back({cid, rpos, qlen - qpos - static_cast<uint32_t>(k), 1, static_cast<uint8_t>(k), occ_b});
                } else if (qstrand == rstrand) {
                    ws.anchors.push_back({cid, rpos, qpos, 0, static_cast<uint8_t>(k), occ_b});
                } else {
                    ws.anchors.push_back({cid, rpos, qlen - qpos - static_cast<uint32_t>(k), 1, static_cast<uint8_t>(k), occ_b});
                }
            }
        };

        extract_minimizers(q, 0, cfg_.idx, ws.mins);
        // For short/long reads inside high-copy repeats (occ > 100), cap how many high-copy seeds
        // we expand to prevent O(copies * minimizers) blowup while still discovering all repeat copies.
        if (cfg_.tech == Tech::Illumina && !ws.mins.empty()) {
            struct MinHit { uint32_t idx; uint32_t cnt; };
            std::vector<MinHit> rep_list;
            uint32_t n_low = 0;
            for (uint32_t mi = 0; mi < ws.mins.size(); ++mi) {
                const auto& m = ws.mins[mi];
                SeedLookupResult res = idx_.lookup(m.kmer);
                if (res.count == 0) continue;
                if (res.count <= 100) {
                    ++n_low;
                    push_hits(m.kmer, m.pos, m.strand);
                } else {
                    ++total_seeds;
                    ++rep_seeds;
                    if (res.count > occ_cap) {
                        hit_cap = true;
                    } else {
                        rep_list.push_back({mi, res.count});
                    }
                }
            }
            if (!rep_list.empty()) {
                // Keep up to 10 lowest-copy (or evenly spaced on ties) high-copy seeds if low-copy seeds are sparse
                const size_t max_rep_expand = (n_low >= 3) ? 2 : 10;
                if (rep_list.size() > max_rep_expand) {
                    // Pick evenly spaced indices across the read (preferring lowest count within buckets)
                    size_t n = rep_list.size();
                    std::vector<uint32_t> picked;
                    picked.reserve(max_rep_expand);
                    for (size_t b = 0; b < max_rep_expand; ++b) {
                        size_t lo = (b * n) / max_rep_expand;
                        size_t hi = ((b + 1) * n) / max_rep_expand;
                        size_t best_k = lo;
                        for (size_t k_i = lo + 1; k_i < hi; ++k_i) {
                            if (rep_list[k_i].cnt < rep_list[best_k].cnt) best_k = k_i;
                        }
                        picked.push_back(rep_list[best_k].idx);
                    }
                    for (uint32_t mi : picked) {
                        const auto& m = ws.mins[mi];
                        // Undo pre-counted total_seeds/rep_seeds before push_hits re-counts cleanly
                        --total_seeds;
                        --rep_seeds;
                        push_hits(m.kmer, m.pos, m.strand);
                    }
                } else {
                    for (const auto& rh : rep_list) {
                        const auto& m = ws.mins[rh.idx];
                        --total_seeds;
                        --rep_seeds;
                        push_hits(m.kmer, m.pos, m.strand);
                    }
                }
            }
        } else {
            for (const auto& m : ws.mins) {
                push_hits(m.kmer, m.pos, m.strand);
            }
        }

        if (probe_1mm) {
            const uint64_t mask = (1ULL << (2 * k)) - 1ULL;
            const int shift = 2 * (k - 1);
            const int step = std::max(3, static_cast<int>(qlen / 20));
            uint64_t fk = 0, rk = 0;
            int span = 0;
            for (uint32_t i = 0; i < qlen; ++i) {
                int8_t c = TABLES.nt4[static_cast<uint8_t>(q[i])];
                if (c < 0) { fk = rk = 0; span = 0; continue; }
                fk = ((fk << 2) | static_cast<uint64_t>(c)) & mask;
                rk = (rk >> 2) | (static_cast<uint64_t>(3 - c) << shift);
                if (++span < k) continue;
                uint32_t qpos = i - static_cast<uint32_t>(k) + 1;
                if (qpos % static_cast<uint32_t>(step) != 0 && qpos != qlen - static_cast<uint32_t>(k)) continue;
                uint64_t canon = fk < rk ? fk : rk;
                uint8_t qst = (fk < rk) ? 0 : (rk < fk ? 1 : 2);
                push_hits(canon, qpos, qst);
                for (int b = 0; b < k; ++b) {
                    int fshift = 2 * (k - 1 - b);
                    int rshift = 2 * b;
                    uint64_t orig = (fk >> fshift) & 3ULL;
                    for (uint64_t alt = 0; alt < 4ULL; ++alt) {
                        if (alt == orig) continue;
                        uint64_t mfk = (fk & ~(3ULL << fshift)) | (alt << fshift);
                        uint64_t mrk = (rk & ~(3ULL << rshift)) | ((3ULL - alt) << rshift);
                        uint64_t mcan = mfk < mrk ? mfk : mrk;
                        uint8_t mst = (mfk < mrk) ? 0 : (mrk < mfk ? 1 : 2);
                        SeedLookupResult res = idx_.lookup(mcan);
                        if (res.count == 0 || res.count > std::min<uint32_t>(occ_cap, 100)) continue;
                        uint16_t occ_b = (res.count > 20) ? 1 : 0;
                        for (uint32_t hi = 0; hi < res.count; ++hi) {
                            uint32_t gpos = 0; uint8_t rst = 0;
                            res.get(hi, gpos, rst);
                            uint32_t cid = 0, rpos = 0;
                            resolve_contig(gpos, cid, rpos);
                            if (mst == 2) {
                                ws.anchors.push_back({cid, rpos, qpos, 0, static_cast<uint8_t>(k), occ_b});
                                ws.anchors.push_back({cid, rpos, qlen - qpos - static_cast<uint32_t>(k), 1, static_cast<uint8_t>(k), occ_b});
                            } else if (mst == rst) {
                                ws.anchors.push_back({cid, rpos, qpos, 0, static_cast<uint8_t>(k), occ_b});
                            } else {
                                ws.anchors.push_back({cid, rpos, qlen - qpos - static_cast<uint32_t>(k), 1, static_cast<uint8_t>(k), occ_b});
                            }
                        }
                    }
                }
            }
        }
    }

    void find_short_candidates(
        std::string_view q_fwd,
        std::string_view q_rc,
        uint32_t occ_cap,
        bool probe_1mm,
        int band_w,
        int max_cands,
        WorkerScratch& ws,
        std::vector<Alignment>& out_alns,
        bool& hit_cap,
        uint32_t& total_seeds,
        uint32_t& rep_seeds
    ) const {
        out_alns.clear();
        collect_anchors(q_fwd, occ_cap, probe_1mm, ws, hit_cap, total_seeds, rep_seeds);
        if (ws.anchors.empty()) return;

        auto& anc = ws.anchors;
        std::sort(anc.begin(), anc.end(), [](const Anchor& a, const Anchor& b) {
            if (a.rev != b.rev) return a.rev < b.rev;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.rpos != b.rpos) return a.rpos < b.rpos;
            return a.qpos < b.qpos;
        });
        size_t widx = 0;
        for (size_t i = 0; i < anc.size(); ++i) {
            if (widx == 0 || anc[i].rev != anc[widx - 1].rev || anc[i].cid != anc[widx - 1].cid ||
                anc[i].rpos != anc[widx - 1].rpos || anc[i].qpos != anc[widx - 1].qpos) {
                anc[widx++] = anc[i];
            }
        }
        anc.resize(widx);

        ws.chains.clear();
        size_t i = 0;
        while (i < anc.size()) {
            size_t j = i + 1;
            while (j < anc.size() && anc[j].rev == anc[i].rev && anc[j].cid == anc[i].cid) ++j;
            const size_t m = j - i;
            if (m == 1) {
                const Anchor& a0 = anc[i];
                Chain ch;
                ch.cid = a0.cid;
                ch.rev = a0.rev;
                ch.score = a0.klen;
                ch.r_expect = static_cast<int64_t>(a0.rpos) - static_cast<int64_t>(a0.qpos);
                ch.r_start = a0.rpos;
                ch.r_end = a0.rpos + a0.klen;
                ch.q_start = a0.qpos;
                ch.q_end = a0.qpos + a0.klen;
                ch.n_anchors = 1;
                ch.rep_anchors = a0.occ_bucket ? 1 : 0;
                ws.chains.push_back(std::move(ch));
                i = j;
                continue;
            }
            ws.dp_score.assign(m, cfg_.idx.k);
            ws.dp_prev.assign(m, -1);
            for (size_t a = 0; a < m; ++a) {
                const Anchor& cur = anc[i + a];
                int32_t best_sc = cur.klen;
                int32_t best_p = -1;
                size_t start_b = (a > static_cast<size_t>(cfg_.max_chain_lookback)) ? (a - cfg_.max_chain_lookback) : 0;
                for (size_t b = a; b-- > start_b; ) {
                    const Anchor& prev = anc[i + b];
                    if (cur.rpos <= prev.rpos) continue;
                    int32_t dr = static_cast<int32_t>(cur.rpos - prev.rpos);
                    if (dr > cfg_.max_dist_ref) break;
                    if (cur.qpos <= prev.qpos) continue;
                    int32_t dq = static_cast<int32_t>(cur.qpos - prev.qpos);
                    int32_t dd = std::abs(dr - dq);
                    if (dd > cfg_.max_chain_bw) continue;
                    int32_t alpha = std::min(std::min(dr, dq), static_cast<int32_t>(cur.klen));
                    int32_t pen = dd ? (dd / 4 + 2) : 0;
                    int32_t cand = ws.dp_score[b] + alpha - pen;
                    if (cand > best_sc) {
                        best_sc = cand;
                        best_p = static_cast<int32_t>(b);
                    }
                }
                ws.dp_score[a] = best_sc;
                ws.dp_prev[a] = best_p;
            }
            ws.order.resize(m);
            for (size_t a = 0; a < m; ++a) ws.order[a] = a;
            std::sort(ws.order.begin(), ws.order.end(), [&](size_t a, size_t b) {
                if (ws.dp_score[a] != ws.dp_score[b]) return ws.dp_score[a] > ws.dp_score[b];
                return anc[i + a].rpos < anc[i + b].rpos;
            });
            ws.used_anchor.assign(m, 0);
            for (size_t a : ws.order) {
                if (ws.used_anchor[a]) continue;
                int32_t cur = static_cast<int32_t>(a);
                uint32_t n_anc = 0, n_rep = 0;
                uint32_t first_r = anc[i + a].rpos, first_q = anc[i + a].qpos;
                while (cur >= 0) {
                    if (ws.used_anchor[cur]) break;
                    ws.used_anchor[cur] = 1;
                    ++n_anc;
                    if (anc[i + cur].occ_bucket) ++n_rep;
                    first_r = anc[i + cur].rpos;
                    first_q = anc[i + cur].qpos;
                    cur = ws.dp_prev[cur];
                }
                Chain ch;
                ch.cid = anc[i + a].cid;
                ch.rev = anc[i + a].rev;
                ch.score = ws.dp_score[a];
                ch.r_expect = static_cast<int64_t>(first_r) - static_cast<int64_t>(first_q);
                ch.r_start = first_r;
                ch.r_end = anc[i + a].rpos + anc[i + a].klen;
                ch.q_start = first_q;
                ch.q_end = anc[i + a].qpos + anc[i + a].klen;
                ch.n_anchors = n_anc;
                ch.rep_anchors = n_rep;
                ws.chains.push_back(std::move(ch));
            }
            i = j;
        }

        std::sort(ws.chains.begin(), ws.chains.end(), [](const Chain& a, const Chain& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.rev != b.rev) return a.rev < b.rev;
            return a.r_expect < b.r_expect;
        });

        ws.dedup.clear();
        for (const auto& ch : ws.chains) {
            bool dup = false;
            for (const auto& ex : ws.dedup) {
                if (ex.cid == ch.cid && ex.rev == ch.rev && std::abs(ex.r_expect - ch.r_expect) <= 35) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                ws.dedup.push_back(ch);
                if (static_cast<int>(ws.dedup.size()) >= max_cands) break;
            }
        }

        const int32_t top_chain_sc = ws.dedup.empty() ? 0 : ws.dedup[0].score;
        const int32_t chain_cut = std::max<int32_t>(cfg_.idx.k, static_cast<int32_t>(top_chain_sc * 0.42));
        const int32_t good_aln_sc = static_cast<int32_t>(q_fwd.size()) * cfg_.aln.match + 2 * cfg_.aln.end_bonus - 48;

        for (size_t ci = 0; ci < ws.dedup.size(); ++ci) {
            const auto& ch = ws.dedup[ci];
            if (ci >= 1 && ch.score < chain_cut && !out_alns.empty() && out_alns[0].score >= good_aln_sc) {
                break;
            }
            std::string_view qo = ch.rev ? q_rc : q_fwd;
            std::string_view cseq(ref_.seq.data() + ref_.contig_start(ch.cid), ref_.contig_len(ch.cid));
            if (ci >= 1 && ch.n_anchors == 1 && !out_alns.empty() &&
                out_alns[0].score >= good_aln_sc &&
                !passes_quick_screen(qo, cseq, ch.r_expect)) {
                continue;
            }
            Alignment a = align_short_read(qo, cseq, ch.cid, ch.rev != 0, ch.r_expect, band_w, cfg_.aln, ws.aln);
            if (!a.mapped) continue;
            // Re-align wider if a large indel or soft-clip occurred on the narrow Pass 1 band
            if (band_w < cfg_.band_w_rescue) {
                uint32_t max_indel = 0;
                for (const auto& op : a.cigar) {
                    if ((op.op == 'I' || op.op == 'D') && op.len > max_indel) max_indel = op.len;
                }
                bool clipped = (a.q_start > 0 || a.q_end < q_fwd.size());
                if (clipped || max_indel + 4 >= static_cast<uint32_t>(band_w)) {
                    Alignment wider = align_short_read(qo, cseq, ch.cid, ch.rev != 0, ch.r_expect, cfg_.band_w_rescue, cfg_.aln, ws.aln);
                    if (wider.mapped && wider.score > a.score) a = std::move(wider);
                }
            }
            a.n_seeds = ch.n_anchors;
            a.rep_seeds = ch.rep_anchors;
            a.total_seeds = total_seeds;
            a.rep_capped = hit_cap;
            out_alns.push_back(std::move(a));
        }

        std::sort(out_alns.begin(), out_alns.end(), [](const Alignment& a, const Alignment& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.pos != b.pos) return a.pos < b.pos;
            return a.is_reverse < b.is_reverse;
        });
        size_t out_w = 0;
        for (size_t k = 0; k < out_alns.size(); ++k) {
            bool dup = false;
            for (size_t p = 0; p < out_w; ++p) {
                if (same_locus(out_alns[k], out_alns[p], 20)) { dup = true; break; }
            }
            if (!dup) {
                if (out_w != k) out_alns[out_w] = std::move(out_alns[k]);
                ++out_w;
            }
        }
        out_alns.resize(out_w);
    }

    static void merge_alignments(std::vector<Alignment>& dst, const std::vector<Alignment>& src, int32_t tol) {
        for (const auto& s : src) {
            bool merged = false;
            for (auto& d : dst) {
                if (same_locus(d, s, tol)) {
                    if (s.score > d.score) d = s;
                    merged = true;
                    break;
                }
            }
            if (!merged) dst.push_back(s);
        }
        std::sort(dst.begin(), dst.end(), [](const Alignment& a, const Alignment& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.pos != b.pos) return a.pos < b.pos;
            return a.is_reverse < b.is_reverse;
        });
    }

    static void filter_valid_short(std::vector<Alignment>& alns, int32_t min_sc, uint32_t qlen) {
        size_t w = 0;
        for (size_t i = 0; i < alns.size(); ++i) {
            if (alns[i].mapped && alns[i].score >= min_sc && alns[i].aligned >= 25 && alns[i].aligned * 2 >= qlen) {
                if (w != i) alns[w] = std::move(alns[i]);
                ++w;
            }
        }
        alns.resize(w);
    }

    void rescue_mate(
        const Alignment& anchor,
        std::string_view q_fwd,
        std::string_view q_rc,
        bool rescuing_mate2,
        const InsertModel& ins,
        int32_t min_sc,
        WorkerScratch& ws,
        std::vector<Alignment>& out
    ) const {
        const uint32_t cid = anchor.cid;
        const int64_t clen = static_cast<int64_t>(ref_.contig_len(cid));
        const int64_t qlen = static_cast<int64_t>(q_fwd.size());
        if (qlen < 7 || clen < 7) return;

        bool target_rev = false;
        int64_t win_s = 0, win_e = 0;
        int64_t a_start = anchor.pos;
        int64_t a_end = static_cast<int64_t>(anchor.pos) + anchor.ref_len;

        if (ins.orient == PairOrient::FR) {
            target_rev = !anchor.is_reverse;
            if (target_rev) {
                win_s = a_start - 30;
                win_e = a_start + ins.max_ins + 40;
            } else {
                win_s = a_end - ins.max_ins - 40;
                win_e = a_end + 30;
            }
        } else if (ins.orient == PairOrient::RF) {
            target_rev = !anchor.is_reverse;
            if (target_rev) {
                win_s = a_end - ins.max_ins - 40;
                win_e = a_end + 30;
            } else {
                win_s = a_start - 30;
                win_e = a_start + ins.max_ins + 40;
            }
        } else {
            target_rev = anchor.is_reverse;
            win_s = a_start - ins.max_ins - 40;
            win_e = a_end + ins.max_ins + 40;
        }
        (void)rescuing_mate2;
        win_s = std::max<int64_t>(0, win_s);
        win_e = std::min<int64_t>(clen, win_e);
        if (win_e - win_s < 25) return;

        std::string_view qo = target_rev ? q_rc : q_fwd;
        std::string_view cseq(ref_.seq.data() + ref_.contig_start(cid), static_cast<size_t>(clen));
        std::string_view rwin(cseq.data() + win_s, static_cast<size_t>(win_e - win_s));

        auto& rs = ws.rescue;
        if (++rs.cur_stamp == 0) {
            rs.stamp.fill(0);
            rs.cur_stamp = 1;
        }
        const uint32_t st = rs.cur_stamp;
        rs.next.assign(q_fwd.size(), -1);
        rs.qpos.assign(q_fwd.size(), 0);
        constexpr uint32_t kMask = (1U << 14) - 1U;
        uint32_t kmer = 0;
        int span = 0;
        int n_q = 0;
        for (int64_t i = 0; i < qlen; ++i) {
            int8_t c = TABLES.nt4[static_cast<uint8_t>(qo[i])];
            if (c < 0) { kmer = 0; span = 0; continue; }
            kmer = ((kmer << 2) | static_cast<uint32_t>(c)) & kMask;
            if (++span < 7) continue;
            uint16_t qp = static_cast<uint16_t>(i - 6);
            int32_t prev = (rs.stamp[kmer] == st) ? rs.head[kmer] : -1;
            rs.next[n_q] = prev;
            rs.qpos[n_q] = qp;
            rs.head[kmer] = n_q;
            rs.stamp[kmer] = st;
            ++n_q;
        }

        int64_t rlen = static_cast<int64_t>(rwin.size());
        int n_bins = static_cast<int>((rlen + qlen) / 8) + 4;
        rs.diag_bins.assign(n_bins, 0);
        kmer = 0; span = 0;
        for (int64_t j = 0; j < rlen; ++j) {
            int8_t c = TABLES.nt4[static_cast<uint8_t>(rwin[j])];
            if (c < 0) { kmer = 0; span = 0; continue; }
            kmer = ((kmer << 2) | static_cast<uint32_t>(c)) & kMask;
            if (++span < 7) continue;
            if (rs.stamp[kmer] != st) continue;
            int64_t rp = j - 6;
            int32_t idx = rs.head[kmer];
            int lim = 0;
            while (idx >= 0 && lim < 8) {
                int64_t diag = rp - rs.qpos[idx] + qlen;
                int bin = static_cast<int>(diag >> 3);
                if (bin >= 0 && bin < n_bins) ++rs.diag_bins[bin];
                idx = rs.next[idx];
                ++lim;
            }
        }

        rs.peaks.clear();
        for (int b = 0; b < n_bins; ++b) {
            int h = rs.diag_bins[b];
            if (b > 0) h += rs.diag_bins[b - 1] / 2;
            if (b + 1 < n_bins) h += rs.diag_bins[b + 1] / 2;
            if (h >= 2) rs.peaks.push_back({b, h});
        }
        std::sort(rs.peaks.begin(), rs.peaks.end(), [](const LocalRescueScratch::Peak& a, const LocalRescueScratch::Peak& b) {
            if (a.hits != b.hits) return a.hits > b.hits;
            return a.bin < b.bin;
        });

        int chosen = 0;
        rs.used_bins.clear();
        for (const auto& pk : rs.peaks) {
            bool close = false;
            for (int ub : rs.used_bins) {
                if (std::abs(ub - pk.bin) <= 3) { close = true; break; }
            }
            if (close) continue;
            rs.used_bins.push_back(pk.bin);
            int64_t r_expect = win_s + static_cast<int64_t>(pk.bin) * 8 - qlen + 4;
            Alignment a = align_short_read(qo, cseq, cid, target_rev, r_expect, cfg_.band_w_rescue, cfg_.aln, ws.aln);
            if (a.mapped && a.score >= min_sc && a.aligned >= 25 && a.aligned * 2 >= static_cast<uint32_t>(qlen)) {
                out.push_back(std::move(a));
            }
            if (++chosen >= 3) break;
        }
    }

    std::vector<Chain> chain_long_read(
        std::string_view q_fwd,
        uint32_t occ_cap,
        WorkerScratch& ws,
        bool& hit_cap,
        uint32_t& total_seeds,
        uint32_t& rep_seeds
    ) const {
        std::vector<Chain> result;
        collect_anchors(q_fwd, occ_cap, false, ws, hit_cap, total_seeds, rep_seeds);
        if (ws.anchors.empty()) return result;

        auto& anc = ws.anchors;
        std::sort(anc.begin(), anc.end(), [](const Anchor& a, const Anchor& b) {
            if (a.rev != b.rev) return a.rev < b.rev;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.rpos != b.rpos) return a.rpos < b.rpos;
            return a.qpos < b.qpos;
        });

        const double avg_k = static_cast<double>(cfg_.idx.k);
        size_t i = 0;
        while (i < anc.size()) {
            size_t j = i + 1;
            while (j < anc.size() && anc[j].rev == anc[i].rev && anc[j].cid == anc[i].cid) ++j;
            const size_t m = j - i;
            ws.dp_score.assign(m, cfg_.idx.k);
            ws.dp_prev.assign(m, -1);

            for (size_t a = 0; a < m; ++a) {
                const Anchor& cur = anc[i + a];
                int32_t best_sc = cur.klen;
                int32_t best_p = -1;
                int n_skip = 0;
                size_t start_b = (a > static_cast<size_t>(cfg_.max_chain_lookback)) ? (a - cfg_.max_chain_lookback) : 0;
                for (size_t b = a; b-- > start_b; ) {
                    const Anchor& prev = anc[i + b];
                    if (cur.rpos <= prev.rpos) continue;
                    int32_t dr = static_cast<int32_t>(cur.rpos - prev.rpos);
                    if (dr > cfg_.max_dist_ref) break;
                    if (cur.qpos <= prev.qpos) continue;
                    int32_t dq = static_cast<int32_t>(cur.qpos - prev.qpos);
                    if (dq > cfg_.max_dist_ref) continue;
                    int32_t dd = std::abs(dr - dq);
                    if (dd > cfg_.max_chain_bw) continue;
                    int32_t alpha = std::min(std::min(dr, dq), static_cast<int32_t>(cur.klen));
                    double gap_pen = (dd == 0) ? 0.0 : (0.01 * avg_k * dd + 0.5 * std::log2(static_cast<double>(dd) + 1.0));
                    int32_t cand = ws.dp_score[b] + alpha - static_cast<int32_t>(std::floor(gap_pen));
                    if (cand > best_sc) {
                        best_sc = cand;
                        best_p = static_cast<int32_t>(b);
                        n_skip = 0;
                    } else if (++n_skip > 25) {
                        break;
                    }
                }
                ws.dp_score[a] = best_sc;
                ws.dp_prev[a] = best_p;
            }

            ws.order.resize(m);
            for (size_t a = 0; a < m; ++a) ws.order[a] = a;
            std::sort(ws.order.begin(), ws.order.end(), [&](size_t a, size_t b) {
                if (ws.dp_score[a] != ws.dp_score[b]) return ws.dp_score[a] > ws.dp_score[b];
                return anc[i + a].rpos < anc[i + b].rpos;
            });
            ws.used_anchor.assign(m, 0);
            for (size_t a : ws.order) {
                if (ws.dp_score[a] < cfg_.min_chain_score) break;
                if (ws.used_anchor[a]) continue;
                std::vector<Anchor> seq;
                int32_t cur = static_cast<int32_t>(a);
                uint32_t n_rep = 0;
                while (cur >= 0) {
                    if (ws.used_anchor[cur]) break;
                    ws.used_anchor[cur] = 1;
                    seq.push_back(anc[i + cur]);
                    if (anc[i + cur].occ_bucket) ++n_rep;
                    cur = ws.dp_prev[cur];
                }
                if (seq.empty()) continue;
                std::reverse(seq.begin(), seq.end());
                Chain ch;
                ch.cid = seq[0].cid;
                ch.rev = seq[0].rev;
                ch.score = ws.dp_score[a];
                ch.q_start = seq.front().qpos;
                ch.q_end = seq.back().qpos + seq.back().klen;
                ch.r_start = seq.front().rpos;
                ch.r_end = seq.back().rpos + seq.back().klen;
                ch.r_expect = static_cast<int64_t>(ch.r_start) - static_cast<int64_t>(ch.q_start);
                ch.n_anchors = static_cast<uint32_t>(seq.size());
                ch.rep_anchors = n_rep;
                ch.rep_capped = hit_cap;
                ch.anchors = std::move(seq);
                result.push_back(std::move(ch));
            }
            i = j;
        }

        std::sort(result.begin(), result.end(), [](const Chain& a, const Chain& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cid != b.cid) return a.cid < b.cid;
            if (a.rev != b.rev) return a.rev < b.rev;
            return a.r_expect < b.r_expect;
        });
        if (result.size() > 16) result.resize(16);
        return result;
    }

    Alignment align_long_chain(const Chain& ch, std::string_view qo, WorkerScratch& ws) const {
        Alignment aln;
        if (ch.anchors.empty()) return aln;
        std::string_view cseq(ref_.seq.data() + ref_.contig_start(ch.cid), ref_.contig_len(ch.cid));
        const int qlen = static_cast<int>(qo.size());
        const int clen = static_cast<int>(cseq.size());

        struct Seg { int r_s, q_s, len; };
        std::vector<Seg> segs;
        segs.reserve(ch.anchors.size());
        for (const auto& a : ch.anchors) {
            int rs = static_cast<int>(a.rpos);
            int qs = static_cast<int>(a.qpos);
            int ln = static_cast<int>(a.klen);
            if (rs < 0 || qs < 0 || rs + ln > clen || qs + ln > qlen) continue;
            if (!segs.empty()) {
                int pe_r = segs.back().r_s + segs.back().len;
                int pe_q = segs.back().q_s + segs.back().len;
                int ov_r = pe_r - rs;
                int ov_q = pe_q - qs;
                int ov = std::max(ov_r, ov_q);
                if (ov > 0) {
                    rs += ov;
                    qs += ov;
                    ln -= ov;
                }
                if (ln <= 0 || rs < pe_r || qs < pe_q) continue;
            }
            segs.push_back({rs, qs, ln});
        }
        if (segs.empty()) return aln;

        size_t best_s = 0, best_e = 1;
        int32_t best_span_sc = segs[0].len;
        size_t cur_s = 0;
        int32_t cur_sc = segs[0].len;
        for (size_t i = 1; i < segs.size(); ++i) {
            int dr = segs[i].r_s - (segs[i - 1].r_s + segs[i - 1].len);
            int dq = segs[i].q_s - (segs[i - 1].q_s + segs[i - 1].len);
            if (dr <= 3000 && dq <= 3000 && std::abs(dr - dq) <= 1500) {
                cur_sc += segs[i].len;
            } else {
                cur_s = i;
                cur_sc = segs[i].len;
            }
            if (cur_sc > best_span_sc) {
                best_span_sc = cur_sc;
                best_s = cur_s;
                best_e = i + 1;
            }
        }
        std::vector<Seg> keep(segs.begin() + best_s, segs.begin() + best_e);

        auto& cigar = ws.aln.cigar_buf;
        cigar.clear();
        int32_t total_sc = 0;
        int r_begin = keep.front().r_s;
        int q_begin = keep.front().q_s;

        if (q_begin > 0) {
            int ext_q = std::min(q_begin, cfg_.max_overhang);
            int ext_r = std::min(r_begin, ext_q + cfg_.band_w_rescue + 128);
            if (ext_r > 0) {
                ws.aln.rev_q.assign(qo.data() + q_begin - ext_q, ext_q);
                std::reverse(ws.aln.rev_q.begin(), ws.aln.rev_q.end());
                ws.aln.rev_r.assign(cseq.data() + r_begin - ext_r, ext_r);
                std::reverse(ws.aln.rev_r.begin(), ws.aln.rev_r.end());
                int uq = 0, ur = 0;
                ws.aln.lops.clear();
                int32_t lsc = align_extend_zdrop(ws.aln.rev_q, ws.aln.rev_r, cfg_.band_w_rescue, cfg_.aln, ws.aln, uq, ur, ws.aln.lops);
                if (uq > 0 && ur > 0) {
                    std::reverse(ws.aln.lops.begin(), ws.aln.lops.end());
                    q_begin -= uq;
                    r_begin -= ur;
                    if (q_begin > 0) push_cigar_op(cigar, static_cast<uint32_t>(q_begin), 'S');
                    for (const auto& op : ws.aln.lops) push_cigar_op(cigar, op.len, op.op);
                    total_sc += lsc;
                } else {
                    push_cigar_op(cigar, static_cast<uint32_t>(q_begin), 'S');
                }
            } else {
                push_cigar_op(cigar, static_cast<uint32_t>(q_begin), 'S');
            }
        }

        for (size_t i = 0; i < keep.size(); ++i) {
            if (i > 0) {
                int pr_end = keep[i - 1].r_s + keep[i - 1].len;
                int pq_end = keep[i - 1].q_s + keep[i - 1].len;
                int gap_r = keep[i].r_s - pr_end;
                int gap_q = keep[i].q_s - pq_end;
                int bw = std::max(32, std::abs(gap_r - gap_q) + std::min(128, std::max(gap_r, gap_q) / 4 + 16));
                bw = std::min(bw, 512);
                ws.aln.gops.clear();
                total_sc += align_global_banded(
                    qo.substr(pq_end, gap_q),
                    cseq.substr(pr_end, gap_r),
                    bw,
                    cfg_.aln,
                    ws.aln,
                    ws.aln.gops
                );
                for (const auto& op : ws.aln.gops) push_cigar_op(cigar, op.len, op.op);
            }
            for (int t = 0; t < keep[i].len; ++t) {
                total_sc += base_score(qo[keep[i].q_s + t], cseq[keep[i].r_s + t], cfg_.aln);
            }
            push_cigar_op(cigar, static_cast<uint32_t>(keep[i].len), 'M');
        }

        int q_end = keep.back().q_s + keep.back().len;
        int r_end = keep.back().r_s + keep.back().len;
        int rem_q = qlen - q_end;
        if (rem_q > 0) {
            int ext_q = std::min(rem_q, cfg_.max_overhang);
            int ext_r = std::min(clen - r_end, ext_q + cfg_.band_w_rescue + 128);
            if (ext_r > 0) {
                int uq = 0, ur = 0;
                ws.aln.rops.clear();
                int32_t rsc = align_extend_zdrop(
                    qo.substr(q_end, ext_q),
                    cseq.substr(r_end, ext_r),
                    cfg_.band_w_rescue,
                    cfg_.aln,
                    ws.aln,
                    uq,
                    ur,
                    ws.aln.rops
                );
                if (uq > 0 && ur > 0) {
                    for (const auto& op : ws.aln.rops) push_cigar_op(cigar, op.len, op.op);
                    q_end += uq;
                    total_sc += rsc;
                }
            }
            if (qlen - q_end > 0) {
                push_cigar_op(cigar, static_cast<uint32_t>(qlen - q_end), 'S');
            }
        }

        aln.mapped = true;
        aln.is_reverse = (ch.rev != 0);
        aln.cid = ch.cid;
        aln.pos = static_cast<uint32_t>(r_begin);
        aln.score = total_sc;
        aln.n_seeds = ch.n_anchors;
        aln.rep_seeds = ch.rep_anchors;
        aln.rep_capped = ch.rep_capped;
        aln.cigar = cigar;
        finalize_alignment_stats(aln, qo, cseq);
        return aln;
    }
};

inline void format_sam_record(
    std::string& out,
    const FastqRecord& rec,
    const Alignment& aln,
    bool is_paired,
    bool is_first_mate,
    bool proper_pair,
    const Alignment* mate,
    const Reference& ref,
    std::string& tmp_seq
) {
    uint16_t flag = 0;
    if (is_paired) {
        flag |= 0x1;
        flag |= is_first_mate ? 0x40 : 0x80;
        if (proper_pair) flag |= 0x2;
        if (!mate || !mate->mapped) flag |= 0x8;
        else if (mate->is_reverse) flag |= 0x20;
    }
    if (!aln.mapped) {
        flag |= 0x4;
    } else if (aln.is_reverse) {
        flag |= 0x10;
    }

    out.append(rec.qname);
    out.push_back('\t');
    append_uint(out, flag);
    out.push_back('\t');

    if (!aln.mapped) {
        out.append("*\t0\t0\t*\t");
    } else {
        out.append(ref.names[aln.cid]);
        out.push_back('\t');
        append_uint(out, static_cast<uint64_t>(aln.pos) + 1);
        out.push_back('\t');
        append_uint(out, aln.mapq);
        out.push_back('\t');
        for (const auto& op : aln.cigar) {
            append_uint(out, op.len);
            out.push_back(op.op);
        }
        out.push_back('\t');
    }

    if (is_paired && mate && mate->mapped) {
        if (aln.mapped && mate->cid == aln.cid) {
            out.append("=\t");
        } else {
            out.append(ref.names[mate->cid]);
            out.push_back('\t');
        }
        append_uint(out, static_cast<uint64_t>(mate->pos) + 1);
        out.push_back('\t');
        if (aln.mapped && mate->cid == aln.cid) {
            int64_t s1 = aln.pos, e1 = static_cast<int64_t>(aln.pos) + aln.ref_len;
            int64_t s2 = mate->pos, e2 = static_cast<int64_t>(mate->pos) + mate->ref_len;
            int64_t span = std::max(e1, e2) - std::min(s1, s2);
            int64_t tlen = 0;
            if (s1 < s2 || (s1 == s2 && e1 > e2) || (s1 == s2 && e1 == e2 && is_first_mate)) {
                tlen = span;
            } else {
                tlen = -span;
            }
            append_int(out, tlen);
        } else {
            out.push_back('0');
        }
    } else {
        out.append("*\t0\t0");
    }

    out.push_back('\t');
    if (aln.mapped && aln.is_reverse) {
        revcomp_into(rec.seq, tmp_seq);
        out.append(tmp_seq);
        out.push_back('\t');
        tmp_seq.assign(rec.qual.rbegin(), rec.qual.rend());
        out.append(tmp_seq);
    } else {
        out.append(rec.seq);
        out.push_back('\t');
        out.append(rec.qual);
    }

    if (aln.mapped) {
        out.append("\tNM:i:");
        append_uint(out, aln.nm);
    }
    out.push_back('\n');
}

}  // namespace kestrel
