#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "gzip_reader.hpp"
#include "index.hpp"
#include "mapper.hpp"
#include "seq.hpp"

namespace {

using namespace kestrel;

struct ManifestRow {
    std::string sample;
    Tech tech = Tech::Illumina;
    std::vector<std::string> files;
};

std::string dirname_of(const std::string& path) {
    size_t pos = path.find_last_of('/');
    if (pos == std::string::npos) return ".";
    if (pos == 0) return "/";
    return path.substr(0, pos);
}

std::string join_path(const std::string& dir, const std::string& rel) {
    if (!rel.empty() && rel[0] == '/') return rel;
    if (dir == ".") return rel;
    if (dir.back() == '/') return dir + rel;
    return dir + "/" + rel;
}

std::vector<ManifestRow> load_manifest(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open manifest: " + path);
    std::string dir = dirname_of(path);
    std::string line;
    if (!std::getline(in, line)) {
        throw std::runtime_error("Empty manifest: " + path);
    }
    std::vector<ManifestRow> rows;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        size_t t1 = line.find('\t');
        if (t1 == std::string::npos) throw std::runtime_error("Malformed manifest row: " + line);
        size_t t2 = line.find('\t', t1 + 1);
        if (t2 == std::string::npos) throw std::runtime_error("Malformed manifest row: " + line);
        ManifestRow row;
        row.sample = line.substr(0, t1);
        std::string tech_s = line.substr(t1 + 1, t2 - t1 - 1);
        std::string files_s = line.substr(t2 + 1);
        if (tech_s == "illumina") row.tech = Tech::Illumina;
        else if (tech_s == "ont") row.tech = Tech::Ont;
        else if (tech_s == "hifi") row.tech = Tech::Hifi;
        else throw std::runtime_error("Unsupported technology: " + tech_s);

        size_t start = 0;
        while (start <= files_s.size()) {
            size_t comma = files_s.find(',', start);
            std::string f = (comma == std::string::npos) ? files_s.substr(start)
                                                         : files_s.substr(start, comma - start);
            if (!f.empty()) row.files.push_back(join_path(dir, f));
            if (comma == std::string::npos) break;
            start = comma + 1;
        }
        if (row.tech == Tech::Illumina && row.files.size() != 2) {
            throw std::runtime_error("Illumina manifest row must specify R1,R2");
        }
        if (row.tech != Tech::Illumina && row.files.size() != 1) {
            throw std::runtime_error("ONT/HiFi manifest row must specify one file");
        }
        rows.push_back(std::move(row));
    }
    if (rows.empty()) throw std::runtime_error("No data rows in manifest: " + path);
    return rows;
}

void write_sam_header(std::ofstream& out, const Reference& ref) {
    out << "@HD\tVN:1.6\tSO:unsorted\n";
    for (uint32_t i = 0; i < ref.num_contigs(); ++i) {
        out << "@SQ\tSN:" << ref.names[i] << "\tLN:" << ref.contig_len(i) << "\n";
    }
    out << "@PG\tID:kestrelmap\tPN:KestrelMap\tVN:0.1.0\n";
}

void run_illumina_row(
    const ManifestRow& row,
    const Reference& ref,
    const MinimizerIndex& idx,
    const MapperConfig& cfg,
    int threads,
    std::ofstream& out
) {
    ReadMapper mapper(ref, idx, cfg);
    FastqReader r1_reader(row.files[0], true);
    FastqReader r2_reader(row.files[1], true);

    constexpr size_t kBatchSize = 512;
    const size_t kCalCount = 2000;

    // Pre-read calibration prefix deterministically
    std::vector<std::pair<FastqRecord, FastqRecord>> cal_pairs;
    cal_pairs.reserve(kCalCount);
    while (cal_pairs.size() < kCalCount) {
        FastqRecord a, b;
        bool ok1 = r1_reader.next(a);
        bool ok2 = r2_reader.next(b);
        if (!ok1 && !ok2) break;
        if (ok1 != ok2) throw std::runtime_error("Mismatched R1/R2 read counts");
        cal_pairs.emplace_back(std::move(a), std::move(b));
    }
    InsertModel ins = mapper.calibrate_insert(cal_pairs);

    size_t cal_pos = 0;
    bool input_eof = false;
    auto read_batch = [&](std::vector<std::pair<FastqRecord, FastqRecord>>& batch) -> bool {
        batch.clear();
        batch.reserve(kBatchSize);
        while (batch.size() < kBatchSize && cal_pos < cal_pairs.size()) {
            batch.push_back(std::move(cal_pairs[cal_pos++]));
        }
        while (batch.size() < kBatchSize && !input_eof) {
            FastqRecord a, b;
            bool ok1 = r1_reader.next(a);
            bool ok2 = r2_reader.next(b);
            if (!ok1 && !ok2) {
                input_eof = true;
                break;
            }
            if (ok1 != ok2) throw std::runtime_error("Mismatched R1/R2 read counts");
            batch.emplace_back(std::move(a), std::move(b));
        }
        return !batch.empty();
    };

    // Process waves of batches in parallel and flush strictly in input order (100% deterministic!)
    const size_t wave_batches = static_cast<size_t>(std::max(1, threads * 2));
    std::vector<std::vector<std::pair<FastqRecord, FastqRecord>>> batches(wave_batches);
    std::vector<std::string> outputs(wave_batches);

    while (true) {
        size_t n_loaded = 0;
        for (size_t b = 0; b < wave_batches; ++b) {
            if (!read_batch(batches[b])) break;
            outputs[b].clear();
            outputs[b].reserve(batches[b].size() * 340);
            ++n_loaded;
        }
        if (n_loaded == 0) break;

        if (threads <= 1 || n_loaded == 1) {
            WorkerScratch ws;
            std::string tmp_seq;
            for (size_t b = 0; b < n_loaded; ++b) {
                for (const auto& pr : batches[b]) {
                    Alignment a1, a2;
                    bool proper = false;
                    mapper.map_pair(pr.first, pr.second, ins, ws, a1, a2, proper);
                    format_sam_record(outputs[b], pr.first, a1, true, true, proper, &a2, ref, tmp_seq);
                    format_sam_record(outputs[b], pr.second, a2, true, false, proper, &a1, ref, tmp_seq);
                }
            }
        } else {
            std::atomic<size_t> next_b{0};
            auto worker = [&]() {
                WorkerScratch ws;
                std::string tmp_seq;
                while (true) {
                    size_t b = next_b.fetch_add(1, std::memory_order_relaxed);
                    if (b >= n_loaded) break;
                    for (const auto& pr : batches[b]) {
                        Alignment a1, a2;
                        bool proper = false;
                        mapper.map_pair(pr.first, pr.second, ins, ws, a1, a2, proper);
                        format_sam_record(outputs[b], pr.first, a1, true, true, proper, &a2, ref, tmp_seq);
                        format_sam_record(outputs[b], pr.second, a2, true, false, proper, &a1, ref, tmp_seq);
                    }
                }
            };
            int nt = std::min(threads, static_cast<int>(n_loaded));
            std::vector<std::thread> pool;
            pool.reserve(nt);
            for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
        }

        for (size_t b = 0; b < n_loaded; ++b) {
            out.write(outputs[b].data(), static_cast<std::streamsize>(outputs[b].size()));
        }
    }
}

void run_long_row(
    const ManifestRow& row,
    const Reference& ref,
    const MinimizerIndex& idx,
    const MapperConfig& cfg,
    int threads,
    std::ofstream& out
) {
    ReadMapper mapper(ref, idx, cfg);
    FastqReader reader(row.files[0], false);

    constexpr size_t kBatchSize = 32;
    const size_t wave_batches = static_cast<size_t>(std::min(64, std::max(1, threads * 2)));
    std::vector<std::vector<FastqRecord>> batches(wave_batches);
    std::vector<std::string> outputs(wave_batches);
    bool input_eof = false;

    while (true) {
        size_t n_loaded = 0;
        for (size_t b = 0; b < wave_batches; ++b) {
            batches[b].clear();
            batches[b].reserve(kBatchSize);
            while (batches[b].size() < kBatchSize && !input_eof) {
                FastqRecord rec;
                if (!reader.next(rec)) {
                    input_eof = true;
                    break;
                }
                batches[b].push_back(std::move(rec));
            }
            if (batches[b].empty()) break;
            outputs[b].clear();
            ++n_loaded;
        }
        if (n_loaded == 0) break;

        if (threads <= 1 || n_loaded == 1) {
            WorkerScratch ws;
            std::string tmp_seq;
            for (size_t b = 0; b < n_loaded; ++b) {
                for (const auto& rec : batches[b]) {
                    Alignment a = mapper.map_long(rec, ws);
                    format_sam_record(outputs[b], rec, a, false, true, false, nullptr, ref, tmp_seq);
                }
            }
        } else {
            std::atomic<size_t> next_b{0};
            auto worker = [&]() {
                WorkerScratch ws;
                std::string tmp_seq;
                while (true) {
                    size_t b = next_b.fetch_add(1, std::memory_order_relaxed);
                    if (b >= n_loaded) break;
                    for (const auto& rec : batches[b]) {
                        Alignment a = mapper.map_long(rec, ws);
                        format_sam_record(outputs[b], rec, a, false, true, false, nullptr, ref, tmp_seq);
                    }
                }
            };
            int nt = std::min(threads, static_cast<int>(n_loaded));
            std::vector<std::thread> pool;
            pool.reserve(nt);
            for (int t = 0; t < nt; ++t) pool.emplace_back(worker);
            for (auto& th : pool) th.join();
        }

        for (size_t b = 0; b < n_loaded; ++b) {
            out.write(outputs[b].data(), static_cast<std::streamsize>(outputs[b].size()));
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 5) {
            std::cerr << "Usage: " << argv[0] << " <ref.fa> <manifest.tsv> <out.sam> <threads>\n";
            return 2;
        }
        const std::string ref_path = argv[1];
        const std::string manifest_path = argv[2];
        const std::string out_path = argv[3];
        int threads = std::max(1, std::stoi(argv[4]));

        auto rows = load_manifest(manifest_path);
        Reference ref = Reference::load_fasta(ref_path);

        std::ofstream out(out_path, std::ios::binary);
        if (!out) throw std::runtime_error("Cannot open output SAM: " + out_path);
        write_sam_header(out, ref);

        // Cache index by (k, w, use_syncmer, syncmer_s) if multiple rows share preset
        bool has_idx = false;
        IndexParams built_p{};
        MinimizerIndex idx;

        for (const auto& row : rows) {
            MapperConfig cfg = MapperConfig::for_tech(row.tech, ref.total_len());
            if (!has_idx || built_p.k != cfg.idx.k || built_p.w != cfg.idx.w ||
                built_p.use_syncmer != cfg.idx.use_syncmer || built_p.syncmer_s != cfg.idx.syncmer_s) {
                idx = MinimizerIndex{};
                idx.build(ref, cfg.idx, threads);
                built_p = cfg.idx;
                has_idx = true;
            }
            if (row.tech == Tech::Illumina) {
                run_illumina_row(row, ref, idx, cfg, threads, out);
            } else {
                run_long_row(row, ref, idx, cfg, threads, out);
            }
        }
        out.flush();
        if (!out) throw std::runtime_error("Write failed for output SAM: " + out_path);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "KestrelMap error: " << e.what() << "\n";
        return 1;
    }
}
