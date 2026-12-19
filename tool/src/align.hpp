#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

#include "seq.hpp"

namespace kestrel {

struct AlignParams {
    int match = 2;
    int mismatch = 4;
    int n_pen = 1;       // penalty when either base is N/ambiguous
    int gapo = 6;
    int gape = 1;
    int end_bonus = 10;  // bonus for reaching query start/end without soft-clip
    int zdrop = 200;
};

struct TrimStep {
    char op;
    int32_t delta;
};

struct AlignScratch {
    std::vector<int32_t> h_prev, h_cur, e_cur, f_prev, f_cur;
    std::vector<int32_t> row_lo, row_hi;
    std::vector<size_t> row_off;
    std::vector<uint8_t> bt;
    std::string rev_q, rev_r;
    std::vector<CigarOp> tmp_ops;
    std::vector<TrimStep> trim_steps;
    std::vector<int32_t> trim_pref;
    std::vector<CigarOp> gops, lops, rops, cigar_buf;
};

inline int base_score(char qa, char rb, const AlignParams& p) {
    if (qa == rb) {
        if (qa == 'A' || qa == 'C' || qa == 'G' || qa == 'T') return p.match;
        return -p.n_pen;
    }
    if (qa == 'N' || rb == 'N') return -p.n_pen;
    int8_t a = TABLES.nt4[static_cast<uint8_t>(qa)];
    int8_t b = TABLES.nt4[static_cast<uint8_t>(rb)];
    if (a < 0 || b < 0) return -p.n_pen;
    return -p.mismatch;
}

inline void push_cigar_op(std::vector<CigarOp>& ops, uint32_t len, char op) {
    if (len == 0) return;
    if (!ops.empty() && ops.back().op == op) {
        ops.back().len += len;
    } else {
        ops.push_back({len, op});
    }
}

// Recompute exact ref_len, q_start, q_end, aligned bases, and NM from CIGAR + sequences.
inline void finalize_alignment_stats(
    Alignment& aln,
    std::string_view q_oriented,
    std::string_view contig_seq
) {
    uint32_t qpos = 0;
    uint32_t rpos = aln.pos;
    uint32_t ref_len = 0;
    uint32_t aligned = 0;
    uint32_t nm = 0;
    uint32_t lead_s = 0;
    uint32_t trail_s = 0;

    for (size_t k = 0; k < aln.cigar.size(); ++k) {
        const auto& op = aln.cigar[k];
        if (op.op == 'S') {
            if (k == 0) lead_s = op.len;
            else trail_s = op.len;
            qpos += op.len;
        } else if (op.op == 'M') {
            const char* qp = q_oriented.data() + qpos;
            const char* rp = contig_seq.data() + rpos;
            for (uint32_t i = 0; i < op.len; ++i) {
                nm += (qp[i] != rp[i]);
            }
            qpos += op.len;
            rpos += op.len;
            ref_len += op.len;
            aligned += op.len;
        } else if (op.op == 'I') {
            qpos += op.len;
            nm += op.len;
        } else if (op.op == 'D') {
            rpos += op.len;
            ref_len += op.len;
            nm += op.len;
        }
    }
    aln.ref_len = ref_len;
    aln.q_start = lead_s;
    aln.q_end = static_cast<uint32_t>(q_oriented.size()) - trail_s;
    aln.aligned = aligned;
    aln.nm = nm;
}

inline int trace_gotoh_forward(
    const AlignScratch& sc,
    int end_i,
    int end_j,
    bool free_ref_start,
    std::vector<CigarOp>& out_ops
) {
    out_ops.clear();
    int i = end_i;
    int j = end_j;
    int state = 0;  // 0=H, 1=E(D), 2=F(I)
    while (i > 0 || (!free_ref_start && j > 0)) {
        if (i == 0) {
            push_cigar_op(out_ops, static_cast<uint32_t>(j), 'D');
            j = 0;
            break;
        }
        int lo = sc.row_lo[i];
        int hi = sc.row_hi[i];
        if (j < lo || j > hi) {
            if (j > 0) {
                push_cigar_op(out_ops, 1, 'D');
                --j;
            } else {
                push_cigar_op(out_ops, 1, 'I');
                --i;
            }
            state = 0;
            continue;
        }
        uint8_t b = sc.bt[sc.row_off[i] + static_cast<size_t>(j - lo)];
        if (state == 0) {
            int dir = b & 3;
            if (dir == 0) {
                push_cigar_op(out_ops, 1, 'M');
                --i;
                --j;
            } else if (dir == 1) {
                state = 1;
            } else {
                state = 2;
            }
        } else if (state == 1) {
            push_cigar_op(out_ops, 1, 'D');
            bool ext = ((b >> 2) & 1) != 0;
            --j;
            if (!ext) state = 0;
        } else {
            push_cigar_op(out_ops, 1, 'I');
            bool ext = ((b >> 3) & 1) != 0;
            --i;
            if (!ext) state = 0;
        }
    }
    std::reverse(out_ops.begin(), out_ops.end());
    return j;
}

// Trim low-scoring ends of a semi-global alignment (respecting end_bonus) without per-call heap allocations.
inline int32_t trim_semiglobal_to_local(
    std::string_view q,
    std::string_view r,
    int& r_start_in_slice,
    const AlignParams& p,
    AlignScratch& sc,
    std::vector<CigarOp>& ops
) {
    const int gap_open_step = p.gapo + p.gape;
    auto& steps = sc.trim_steps;
    steps.clear();

    int qi = 0;
    int rj = r_start_in_slice;
    for (const auto& op : ops) {
        if (op.op == 'M') {
            for (uint32_t k = 0; k < op.len; ++k) {
                steps.push_back({'M', base_score(q[qi++], r[rj++], p)});
            }
        } else if (op.op == 'I') {
            for (uint32_t k = 0; k < op.len; ++k) {
                steps.push_back({'I', -(k == 0 ? gap_open_step : p.gape)});
                ++qi;
            }
        } else if (op.op == 'D') {
            for (uint32_t k = 0; k < op.len; ++k) {
                steps.push_back({'D', -(k == 0 ? gap_open_step : p.gape)});
                ++rj;
            }
        }
    }

    const int n = static_cast<int>(steps.size());
    if (n == 0) return 0;

    auto& pref = sc.trim_pref;
    pref.resize(n + 1);
    pref[0] = 0;
    for (int i = 0; i < n; ++i) pref[i + 1] = pref[i] + steps[i].delta;

    // Fast skip: if full-length alignment never dips below -end_bonus from start or end, trimming cannot help
    bool can_trim = false;
    int32_t end_total = pref[n];
    for (int i = 1; i < n; ++i) {
        if (pref[i] < -p.end_bonus || (end_total - pref[i]) < -p.end_bonus) {
            can_trim = true;
            break;
        }
    }
    if (!can_trim) {
        return pref[n] + 2 * p.end_bonus;
    }

    int best_s = 0, best_e = n;
    int32_t best_sc = pref[n] + 2 * p.end_bonus;
    int min_s_pos = 1;
    int32_t min_pref_pos = pref[1];
    for (int e = 1; e <= n; ++e) {
        int32_t rbon = (e == n) ? p.end_bonus : 0;
        int32_t sc0 = pref[e] + p.end_bonus + rbon;
        if (sc0 > best_sc) {
            best_sc = sc0;
            best_s = 0;
            best_e = e;
        }
        if (e > 1) {
            int32_t sc_pos = pref[e] - min_pref_pos + rbon;
            if (sc_pos > best_sc) {
                best_sc = sc_pos;
                best_s = min_s_pos;
                best_e = e;
            }
            if (e < n && pref[e] < min_pref_pos) {
                min_pref_pos = pref[e];
                min_s_pos = e;
            }
        }
    }

    if (best_s == 0 && best_e == n) {
        return pref[n] + 2 * p.end_bonus;
    }

    while (best_s < best_e && steps[best_s].op != 'M') ++best_s;
    while (best_e > best_s && steps[best_e - 1].op != 'M') --best_e;
    if (best_s >= best_e) {
        ops.clear();
        return -1000000;
    }

    int lead_q = 0, lead_r = 0, trail_q = 0;
    for (int i = 0; i < best_s; ++i) {
        if (steps[i].op == 'M') { ++lead_q; ++lead_r; }
        else if (steps[i].op == 'I') { ++lead_q; }
        else if (steps[i].op == 'D') { ++lead_r; }
    }
    for (int i = best_e; i < n; ++i) {
        if (steps[i].op == 'M' || steps[i].op == 'I') { ++trail_q; }
    }
    r_start_in_slice += lead_r;
    ops.clear();
    if (lead_q > 0) push_cigar_op(ops, static_cast<uint32_t>(lead_q), 'S');
    for (int i = best_s; i < best_e; ++i) push_cigar_op(ops, 1, steps[i].op);
    if (trail_q > 0) push_cigar_op(ops, static_cast<uint32_t>(trail_q), 'S');

    int32_t final_sc = 0;
    bool prev_i = false, prev_d = false;
    int qi2 = lead_q;
    int rj2 = r_start_in_slice;
    for (int i = best_s; i < best_e; ++i) {
        char op = steps[i].op;
        if (op == 'M') {
            final_sc += base_score(q[qi2++], r[rj2++], p);
            prev_i = prev_d = false;
        } else if (op == 'I') {
            final_sc -= prev_i ? p.gape : gap_open_step;
            ++qi2;
            prev_i = true;
            prev_d = false;
        } else {
            final_sc -= prev_d ? p.gape : gap_open_step;
            ++rj2;
            prev_d = true;
            prev_i = false;
        }
    }
    if (lead_q == 0) final_sc += p.end_bonus;
    if (trail_q == 0) final_sc += p.end_bonus;
    return final_sc;
}

// Fast banded semi-global Gotoh alignment for short reads with optional end soft-clipping.
inline Alignment align_short_read(
    std::string_view q_oriented,
    std::string_view contig_seq,
    uint32_t cid,
    bool is_reverse,
    int64_t r_expect_contig,
    int band_w,
    const AlignParams& p,
    AlignScratch& sc
) {
    Alignment aln;
    const int qlen = static_cast<int>(q_oriented.size());
    const int64_t clen = static_cast<int64_t>(contig_seq.size());
    if (qlen == 0 || clen == 0) return aln;

    // Fast ungapped exact/1-mismatch path (provably optimal when mm <= 1 for standard scoring)
    if (r_expect_contig >= 0 && r_expect_contig + qlen <= clen) {
        int mm = 0;
        int n_amb = 0;
        int32_t sc_ug = 0;
        const char* qp = q_oriented.data();
        const char* rp = contig_seq.data() + r_expect_contig;
        for (int i = 0; i < qlen; ++i) {
            char qa = qp[i], rb = rp[i];
            if (qa == rb && (qa == 'A' || qa == 'C' || qa == 'G' || qa == 'T')) {
                sc_ug += p.match;
            } else {
                int s = base_score(qa, rb, p);
                sc_ug += s;
                if (qa != rb) ++mm;
                if (s == -p.n_pen) ++n_amb;
            }
        }
        int min_gap_loss = p.gapo + p.gape;
        if (mm == 0 || (n_amb == 0 && mm * (p.match + p.mismatch) < min_gap_loss)) {
            aln.mapped = true;
            aln.is_reverse = is_reverse;
            aln.cid = cid;
            aln.pos = static_cast<uint32_t>(r_expect_contig);
            aln.ref_len = static_cast<uint32_t>(qlen);
            aln.q_start = 0;
            aln.q_end = static_cast<uint32_t>(qlen);
            aln.aligned = static_cast<uint32_t>(qlen);
            aln.nm = static_cast<uint32_t>(mm);
            aln.score = sc_ug + 2 * p.end_bonus;
            aln.cigar.push_back({static_cast<uint32_t>(qlen), 'M'});
            return aln;
        }
    }

    int64_t pad = static_cast<int64_t>(band_w) + 4;
    int64_t slice_s = std::max<int64_t>(0, r_expect_contig - pad);
    int64_t slice_e = std::min<int64_t>(clen, r_expect_contig + qlen + pad);
    if (slice_e <= slice_s) return aln;
    std::string_view r(contig_seq.data() + slice_s, static_cast<size_t>(slice_e - slice_s));
    const int rlen = static_cast<int>(r.size());
    const int d0 = static_cast<int>(r_expect_contig - slice_s);

    const int32_t kNegInf = -100000000;
    const int gap_open_step = p.gapo + p.gape;
    const int match = p.match;
    const int mismatch = p.mismatch;
    const int gape = p.gape;

    sc.row_lo.resize(qlen + 1);
    sc.row_hi.resize(qlen + 1);
    sc.row_off.resize(qlen + 1);
    size_t total_cells = 0;
    for (int i = 0; i <= qlen; ++i) {
        int lo = std::max(0, d0 + i - band_w);
        int hi = std::min(rlen, d0 + i + band_w);
        if (lo > hi) {
            lo = std::clamp(d0 + i, 0, rlen);
            hi = lo;
        }
        sc.row_lo[i] = lo;
        sc.row_hi[i] = hi;
        sc.row_off[i] = total_cells;
        total_cells += static_cast<size_t>(hi - lo + 1);
    }

    const int max_w = 2 * band_w + 4;
    if (static_cast<int>(sc.h_prev.size()) < max_w) {
        sc.h_prev.resize(max_w);
        sc.h_cur.resize(max_w);
        sc.e_cur.resize(max_w);
        sc.f_prev.resize(max_w);
        sc.f_cur.resize(max_w);
    }
    if (sc.bt.size() < total_cells) {
        sc.bt.resize(total_cells);
    }

    int plo = sc.row_lo[0];
    int phi = sc.row_hi[0];
    for (int j = plo; j <= phi; ++j) {
        sc.h_prev[j - plo] = 0;
        sc.f_prev[j - plo] = kNegInf;
    }

    const char* qp = q_oriented.data();
    const char* rp = r.data();
    uint8_t* bt_all = sc.bt.data();

    static constexpr auto kIsAcgt = []() {
        std::array<uint8_t, 256> t{};
        t['A'] = t['C'] = t['G'] = t['T'] = 1;
        return t;
    }();

    for (int i = 1; i <= qlen; ++i) {
        const int lo = sc.row_lo[i];
        const int hi = sc.row_hi[i];
        uint8_t* bt_row = bt_all + sc.row_off[i];
        const char qa = qp[i - 1];
        const bool qa_acgt = kIsAcgt[static_cast<uint8_t>(qa)] != 0;

        int32_t* h_prev = sc.h_prev.data();
        int32_t* f_prev = sc.f_prev.data();
        int32_t* h_cur = sc.h_cur.data();
        int32_t* f_cur = sc.f_cur.data();

        const int safe_lo = std::max(lo + 1, plo + 1);
        const int safe_hi = std::min(hi, phi);

        int32_t e_left = kNegInf;
        int32_t h_left = kNegInf;

        // Left boundary: [lo, min(hi, safe_lo - 1)]
        const int left_end = std::min(hi, safe_lo - 1);
        for (int j = lo; j <= left_end; ++j) {
            const int col = j - lo;
            int32_t fval = kNegInf;
            uint8_t fext = 0;
            if (j >= plo && j <= phi) {
                const int pcol = j - plo;
                const int32_t fo = h_prev[pcol] - gap_open_step;
                const int32_t fe = f_prev[pcol] - gape;
                fext = (fe > fo) ? 1 : 0;
                fval = fext ? fe : fo;
            }
            f_cur[col] = fval;

            int32_t eval = kNegInf;
            uint8_t eext = 0;
            if (col > 0) {
                const int32_t eo = h_left - gap_open_step;
                const int32_t ee = e_left - gape;
                eext = (ee > eo) ? 1 : 0;
                eval = eext ? ee : eo;
            }
            e_left = eval;

            int32_t mval = kNegInf;
            if (j - 1 >= plo && j - 1 <= phi) {
                const int32_t hv = h_prev[(j - 1) - plo];
                const char rb = rp[j - 1];
                const int bs = (qa_acgt && kIsAcgt[static_cast<uint8_t>(rb)]) ? ((qa == rb) ? match : -mismatch) : -p.n_pen;
                mval = hv + bs;
            }

            int32_t hval = mval;
            uint8_t hdir = 0;
            if (eval > hval) { hval = eval; hdir = 1; }
            if (fval > hval) { hval = fval; hdir = 2; }
            h_cur[col] = hval;
            h_left = hval;
            bt_row[col] = static_cast<uint8_t>(hdir | (eext << 2) | (fext << 3));
        }

        // Branch-light interior: [safe_lo, safe_hi] — all 3 neighbors guaranteed in bounds!
        if (qa_acgt) {
            for (int j = safe_lo; j <= safe_hi; ++j) {
                const int col = j - lo;
                const int pcol = j - plo;

                const int32_t fo = h_prev[pcol] - gap_open_step;
                const int32_t fe = f_prev[pcol] - gape;
                const uint8_t fext = (fe > fo) ? 1 : 0;
                const int32_t fval = fext ? fe : fo;
                f_cur[col] = fval;

                const int32_t eo = h_left - gap_open_step;
                const int32_t ee = e_left - gape;
                const uint8_t eext = (ee > eo) ? 1 : 0;
                const int32_t eval = eext ? ee : eo;
                e_left = eval;

                const char rb = rp[j - 1];
                const int bs = kIsAcgt[static_cast<uint8_t>(rb)] ? ((qa == rb) ? match : -mismatch) : -p.n_pen;
                int32_t hval = h_prev[pcol - 1] + bs;
                uint8_t hdir = 0;
                if (eval > hval) { hval = eval; hdir = 1; }
                if (fval > hval) { hval = fval; hdir = 2; }
                h_cur[col] = hval;
                h_left = hval;
                bt_row[col] = static_cast<uint8_t>(hdir | (eext << 2) | (fext << 3));
            }
        } else {
            for (int j = safe_lo; j <= safe_hi; ++j) {
                const int col = j - lo;
                const int pcol = j - plo;
                const int32_t fo = h_prev[pcol] - gap_open_step;
                const int32_t fe = f_prev[pcol] - gape;
                const uint8_t fext = (fe > fo) ? 1 : 0;
                const int32_t fval = fext ? fe : fo;
                f_cur[col] = fval;

                const int32_t eo = h_left - gap_open_step;
                const int32_t ee = e_left - gape;
                const uint8_t eext = (ee > eo) ? 1 : 0;
                const int32_t eval = eext ? ee : eo;
                e_left = eval;

                int32_t hval = h_prev[pcol - 1] - p.n_pen;
                uint8_t hdir = 0;
                if (eval > hval) { hval = eval; hdir = 1; }
                if (fval > hval) { hval = fval; hdir = 2; }
                h_cur[col] = hval;
                h_left = hval;
                bt_row[col] = static_cast<uint8_t>(hdir | (eext << 2) | (fext << 3));
            }
        }

        // Right boundary: [max(left_end + 1, safe_hi + 1), hi]
        const int right_start = std::max(left_end + 1, safe_hi + 1);
        for (int j = right_start; j <= hi; ++j) {
            const int col = j - lo;
            const int32_t fval = kNegInf;
            f_cur[col] = fval;

            const int32_t eo = h_left - gap_open_step;
            const int32_t ee = e_left - gape;
            const uint8_t eext = (ee > eo) ? 1 : 0;
            const int32_t eval = eext ? ee : eo;
            e_left = eval;

            int32_t mval = kNegInf;
            if (j - 1 >= plo && j - 1 <= phi) {
                const int32_t hv = h_prev[(j - 1) - plo];
                const char rb = rp[j - 1];
                const int bs = (qa_acgt && kIsAcgt[static_cast<uint8_t>(rb)]) ? ((qa == rb) ? match : -mismatch) : -p.n_pen;
                mval = hv + bs;
            }
            int32_t hval = mval;
            uint8_t hdir = 0;
            if (eval > hval) { hval = eval; hdir = 1; }
            h_cur[col] = hval;
            h_left = hval;
            bt_row[col] = static_cast<uint8_t>(hdir | (eext << 2));
        }

        std::swap(sc.h_prev, sc.h_cur);
        std::swap(sc.f_prev, sc.f_cur);
        plo = lo;
        phi = hi;
    }

    int best_j = plo;
    int32_t best_sc = sc.h_prev[0];
    for (int j = plo + 1; j <= phi; ++j) {
        if (sc.h_prev[j - plo] > best_sc) {
            best_sc = sc.h_prev[j - plo];
            best_j = j;
        }
    }
    if (best_sc < kNegInf / 2) return aln;

    int r_start_slice = trace_gotoh_forward(sc, qlen, best_j, true, sc.tmp_ops);
    int32_t trimmed_sc = trim_semiglobal_to_local(q_oriented, r, r_start_slice, p, sc, sc.tmp_ops);
    if (sc.tmp_ops.empty() || trimmed_sc < -100000) return aln;

    aln.mapped = true;
    aln.is_reverse = is_reverse;
    aln.cid = cid;
    aln.pos = static_cast<uint32_t>(slice_s + r_start_slice);
    aln.score = trimmed_sc;
    aln.cigar = sc.tmp_ops;
    finalize_alignment_stats(aln, q_oriented, contig_seq);
    return aln;
}

// Banded global Gotoh DP between two anchors.
inline int32_t align_global_banded(
    std::string_view q,
    std::string_view r,
    int band_w,
    const AlignParams& p,
    AlignScratch& sc,
    std::vector<CigarOp>& out_ops
) {
    const int qlen = static_cast<int>(q.size());
    const int rlen = static_cast<int>(r.size());
    const int gap_open_step = p.gapo + p.gape;

    if (qlen == 0 && rlen == 0) return 0;
    if (qlen == 0) {
        push_cigar_op(out_ops, static_cast<uint32_t>(rlen), 'D');
        return -(p.gapo + rlen * p.gape);
    }
    if (rlen == 0) {
        push_cigar_op(out_ops, static_cast<uint32_t>(qlen), 'I');
        return -(p.gapo + qlen * p.gape);
    }
    if (qlen == rlen) {
        int mm = 0;
        int32_t s = 0;
        for (int i = 0; i < qlen; ++i) {
            int bs = base_score(q[i], r[i], p);
            s += bs;
            if (q[i] != r[i]) ++mm;
        }
        if (mm <= 1) {
            push_cigar_op(out_ops, static_cast<uint32_t>(qlen), 'M');
            return s;
        }
    }

    const int eff_w = std::max(band_w, std::abs(rlen - qlen) + 16);
    const int32_t kNegInf = -100000000;

    sc.row_lo.resize(qlen + 1);
    sc.row_hi.resize(qlen + 1);
    sc.row_off.resize(qlen + 1);
    size_t total_cells = 0;
    int max_row_w = 0;
    for (int i = 0; i <= qlen; ++i) {
        int lo = std::max(0, std::min(i, i + rlen - qlen) - eff_w);
        int hi = std::min(rlen, std::max(i, i + rlen - qlen) + eff_w);
        sc.row_lo[i] = lo;
        sc.row_hi[i] = hi;
        sc.row_off[i] = total_cells;
        int rw = hi - lo + 1;
        if (rw > max_row_w) max_row_w = rw;
        total_cells += static_cast<size_t>(rw);
    }

    if (static_cast<int>(sc.h_prev.size()) < max_row_w) {
        sc.h_prev.resize(max_row_w);
        sc.h_cur.resize(max_row_w);
        sc.e_cur.resize(max_row_w);
        sc.f_prev.resize(max_row_w);
        sc.f_cur.resize(max_row_w);
    }
    if (sc.bt.size() < total_cells) {
        sc.bt.resize(total_cells);
    }

    int plo = sc.row_lo[0];
    int phi = sc.row_hi[0];
    for (int j = plo; j <= phi; ++j) {
        sc.h_prev[j - plo] = (j == 0) ? 0 : -(p.gapo + j * p.gape);
        sc.f_prev[j - plo] = kNegInf;
    }

    for (int i = 1; i <= qlen; ++i) {
        int lo = sc.row_lo[i];
        int hi = sc.row_hi[i];
        size_t off = sc.row_off[i];
        char qa = q[i - 1];
        for (int j = lo; j <= hi; ++j) {
            int col = j - lo;
            if (j == 0) {
                sc.h_cur[col] = -(p.gapo + i * p.gape);
                sc.f_cur[col] = sc.h_cur[col];
                sc.e_cur[col] = kNegInf;
                sc.bt[off + col] = static_cast<uint8_t>(2 | ((i > 1 ? 1 : 0) << 3));
                continue;
            }
            int32_t fval = kNegInf;
            uint8_t fext = 0;
            if (j >= plo && j <= phi) {
                int pcol = j - plo;
                int32_t fo = sc.h_prev[pcol] - gap_open_step;
                int32_t fe = sc.f_prev[pcol] - p.gape;
                if (fe > fo) { fval = fe; fext = 1; } else { fval = fo; }
            }
            sc.f_cur[col] = fval;

            int32_t eval = kNegInf;
            uint8_t eext = 0;
            if (col > 0) {
                int32_t eo = sc.h_cur[col - 1] - gap_open_step;
                int32_t ee = sc.e_cur[col - 1] - p.gape;
                if (ee > eo) { eval = ee; eext = 1; } else { eval = eo; }
            }
            sc.e_cur[col] = eval;

            int32_t mval = kNegInf;
            if (j - 1 >= plo && j - 1 <= phi) {
                int32_t hv = sc.h_prev[(j - 1) - plo];
                if (hv > kNegInf / 2) {
                    mval = hv + base_score(qa, r[j - 1], p);
                }
            }

            int32_t hval = mval;
            uint8_t hdir = 0;
            if (eval > hval) { hval = eval; hdir = 1; }
            if (fval > hval) { hval = fval; hdir = 2; }
            sc.h_cur[col] = hval;
            sc.bt[off + col] = static_cast<uint8_t>(hdir | (eext << 2) | (fext << 3));
        }
        std::swap(sc.h_prev, sc.h_cur);
        std::swap(sc.f_prev, sc.f_cur);
        plo = lo;
        phi = hi;
    }

    int32_t final_sc = sc.h_prev[rlen - plo];
    sc.tmp_ops.clear();
    trace_gotoh_forward(sc, qlen, rlen, false, sc.tmp_ops);
    for (const auto& op : sc.tmp_ops) {
        push_cigar_op(out_ops, op.len, op.op);
    }
    return final_sc;
}

// Banded Z-drop extension starting anchored at (0, 0).
inline int32_t align_extend_zdrop(
    std::string_view q,
    std::string_view r,
    int band_w,
    const AlignParams& p,
    AlignScratch& sc,
    int& used_q,
    int& used_r,
    std::vector<CigarOp>& out_ops
) {
    out_ops.clear();
    used_q = 0;
    used_r = 0;
    const int qlen = static_cast<int>(q.size());
    const int rlen = static_cast<int>(r.size());
    if (qlen == 0 || rlen == 0) return 0;

    const int gap_open_step = p.gapo + p.gape;
    const int32_t kNegInf = -100000000;
    const int max_i = std::min(qlen, rlen + band_w);

    sc.row_lo.resize(max_i + 1);
    sc.row_hi.resize(max_i + 1);
    sc.row_off.resize(max_i + 1);
    const int max_row_w = 2 * band_w + 4;
    if (static_cast<int>(sc.h_prev.size()) < max_row_w) {
        sc.h_prev.resize(max_row_w);
        sc.h_cur.resize(max_row_w);
        sc.e_cur.resize(max_row_w);
        sc.f_prev.resize(max_row_w);
        sc.f_cur.resize(max_row_w);
    }
    sc.bt.clear();
    sc.bt.reserve(static_cast<size_t>(std::min(max_i + 1, 512)) * max_row_w);

    int plo = 0;
    int phi = std::min(rlen, band_w);
    sc.row_lo[0] = plo;
    sc.row_hi[0] = phi;
    sc.row_off[0] = 0;
    sc.bt.resize(phi - plo + 1, 0);
    for (int j = plo; j <= phi; ++j) {
        sc.h_prev[j - plo] = (j == 0) ? 0 : -(p.gapo + j * p.gape);
        sc.f_prev[j - plo] = kNegInf;
    }

    int32_t best_sc = 0;
    int best_i = 0, best_j = 0;
    int diag_shift = 0;

    for (int i = 1; i <= max_i; ++i) {
        int lo = std::max(0, i + diag_shift - band_w);
        int hi = std::min(rlen, i + diag_shift + band_w);
        if (lo > hi) break;
        size_t off = sc.bt.size();
        sc.row_lo[i] = lo;
        sc.row_hi[i] = hi;
        sc.row_off[i] = off;
        sc.bt.resize(off + static_cast<size_t>(hi - lo + 1), 0);

        char qa = q[i - 1];
        int32_t row_max = kNegInf;
        int row_best_j = lo;

        for (int j = lo; j <= hi; ++j) {
            int col = j - lo;
            if (j == 0) {
                sc.h_cur[col] = -(p.gapo + i * p.gape);
                sc.f_cur[col] = sc.h_cur[col];
                sc.e_cur[col] = kNegInf;
                sc.bt[off + col] = static_cast<uint8_t>(2 | ((i > 1 ? 1 : 0) << 3));
                if (sc.h_cur[col] > row_max) { row_max = sc.h_cur[col]; row_best_j = j; }
                continue;
            }
            int32_t fval = kNegInf;
            uint8_t fext = 0;
            if (j >= plo && j <= phi) {
                int pcol = j - plo;
                int32_t fo = sc.h_prev[pcol] - gap_open_step;
                int32_t fe = sc.f_prev[pcol] - p.gape;
                if (fe > fo) { fval = fe; fext = 1; } else { fval = fo; }
            }
            sc.f_cur[col] = fval;

            int32_t eval = kNegInf;
            uint8_t eext = 0;
            if (col > 0) {
                int32_t eo = sc.h_cur[col - 1] - gap_open_step;
                int32_t ee = sc.e_cur[col - 1] - p.gape;
                if (ee > eo) { eval = ee; eext = 1; } else { eval = eo; }
            }
            sc.e_cur[col] = eval;

            int32_t mval = kNegInf;
            if (j - 1 >= plo && j - 1 <= phi) {
                int32_t hv = sc.h_prev[(j - 1) - plo];
                if (hv > kNegInf / 2) {
                    mval = hv + base_score(qa, r[j - 1], p);
                }
            }

            int32_t hval = mval;
            uint8_t hdir = 0;
            if (eval > hval) { hval = eval; hdir = 1; }
            if (fval > hval) { hval = fval; hdir = 2; }
            sc.h_cur[col] = hval;
            sc.bt[off + col] = static_cast<uint8_t>(hdir | (eext << 2) | (fext << 3));

            if (hval > row_max) {
                row_max = hval;
                row_best_j = j;
            }
        }
        std::swap(sc.h_prev, sc.h_cur);
        std::swap(sc.f_prev, sc.f_cur);
        plo = lo;
        phi = hi;

        int32_t cand_sc = row_max + (i == qlen ? p.end_bonus : 0);
        if (cand_sc > best_sc) {
            best_sc = cand_sc;
            best_i = i;
            best_j = row_best_j;
        }
        if (i == best_i) {
            diag_shift = best_j - best_i;
        }
        int diff_d = std::abs((best_i - i) - (best_j - row_best_j));
        if (best_sc - row_max > p.zdrop + p.gape * diff_d) {
            break;
        }
    }

    if (best_i > 0 && best_j > 0) {
        trace_gotoh_forward(sc, best_i, best_j, false, out_ops);
        used_q = best_i;
        used_r = best_j;
        while (!out_ops.empty() && out_ops.back().op != 'M') {
            if (out_ops.back().op == 'I') { used_q -= static_cast<int>(out_ops.back().len); }
            else if (out_ops.back().op == 'D') { used_r -= static_cast<int>(out_ops.back().len); }
            out_ops.pop_back();
        }
    }
    return best_sc;
}

}  // namespace kestrel
