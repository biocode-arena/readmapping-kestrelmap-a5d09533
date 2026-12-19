#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "seq.hpp"

namespace kestrel {

// Pure C++17 streaming reader supporting plain files and RFC 1952/1951 gzip (incl. multi-member/BGZF).
class FastByteReader {
public:
    explicit FastByteReader(const std::string& path)
        : path_(path), file_(std::fopen(path.c_str(), "rb")),
          in_buf_(1 << 18), out_buf_(1 << 18) {
        if (!file_) {
            throw std::runtime_error("Cannot open input file: " + path);
        }
        // Peek first 2 bytes to detect gzip magic 0x1f 0x8b
        refill_in();
        if (in_end_ - in_pos_ >= 2 && in_buf_[in_pos_] == 0x1f && in_buf_[in_pos_ + 1] == 0x8b) {
            is_gzip_ = true;
            window_.assign(kWinSize, 0);
        } else {
            is_gzip_ = false;
        }
    }

    ~FastByteReader() {
        if (file_) std::fclose(file_);
    }

    FastByteReader(const FastByteReader&) = delete;
    FastByteReader& operator=(const FastByteReader&) = delete;

    // Reads one line stripped of trailing '\n' and optional '\r'. Returns false at EOF.
    bool getline(std::string& line) {
        line.clear();
        while (true) {
            if (out_pos_ >= out_end_) {
                if (!refill_out()) {
                    return !line.empty();
                }
            }
            const uint8_t* start = out_buf_.data() + out_pos_;
            const size_t avail = out_end_ - out_pos_;
            const void* nl = std::memchr(start, '\n', avail);
            if (nl) {
                size_t len = static_cast<const uint8_t*>(nl) - start;
                line.append(reinterpret_cast<const char*>(start), len);
                out_pos_ += len + 1;
                if (!line.empty() && line.back() == '\r') {
                    line.pop_back();
                }
                return true;
            }
            line.append(reinterpret_cast<const char*>(start), avail);
            out_pos_ = out_end_;
        }
    }

private:
    static constexpr size_t kWinSize = 32768;
    static constexpr size_t kWinMask = kWinSize - 1;
    static constexpr int kFastBits = 10;
    static constexpr int kFastMask = (1 << kFastBits) - 1;

    struct HuffTable {
        // fast[i] = (symbol << 5) | code_len (0 if unused / longer than kFastBits)
        std::array<uint32_t, 1 << kFastBits> fast{};
        std::array<int, 16> count{};
        std::array<int, 16> first_code{};
        std::array<int, 16> first_sym{};
        std::vector<uint16_t> symbols;
        int max_len = 0;

        void build(const int* lengths, int num_syms) {
            fast.fill(0);
            count.fill(0);
            max_len = 0;
            for (int i = 0; i < num_syms; ++i) {
                int l = lengths[i];
                if (l > 0) {
                    if (l > 15) throw std::runtime_error("DEFLATE Huffman code length > 15");
                    ++count[l];
                    if (l > max_len) max_len = l;
                }
            }
            if (max_len == 0) {
                symbols.clear();
                return;
            }
            int code = 0;
            int total = 0;
            for (int l = 1; l <= 15; ++l) {
                code <<= 1;
                first_code[l] = code;
                first_sym[l] = total;
                code += count[l];
                total += count[l];
            }
            // Validate non-oversubscribed (single-symbol length-1 incomplete tree is legal in DEFLATE)
            if (code > (1 << 15)) {
                throw std::runtime_error("DEFLATE oversubscribed Huffman tree");
            }
            symbols.assign(total, 0);
            std::array<int, 16> next_sym = first_sym;
            std::array<int, 16> next_code = first_code;
            for (int s = 0; s < num_syms; ++s) {
                int l = lengths[s];
                if (l > 0) {
                    int idx = next_sym[l]++;
                    symbols[idx] = static_cast<uint16_t>(s);
                    int c = next_code[l]++;
                    if (l <= kFastBits) {
                        // Reverse bits of l-bit code c
                        int rev = 0;
                        int tmp = c;
                        for (int b = 0; b < l; ++b) {
                            rev = (rev << 1) | (tmp & 1);
                            tmp >>= 1;
                        }
                        uint32_t entry = (static_cast<uint32_t>(s) << 5) | static_cast<uint32_t>(l);
                        int step = 1 << l;
                        for (int p = rev; p < (1 << kFastBits); p += step) {
                            fast[p] = entry;
                        }
                    }
                }
            }
        }
    };

    std::string path_;
    std::FILE* file_ = nullptr;
    std::vector<uint8_t> in_buf_;
    size_t in_pos_ = 0;
    size_t in_end_ = 0;
    bool file_eof_ = false;

    std::vector<uint8_t> out_buf_;
    size_t out_pos_ = 0;
    size_t out_end_ = 0;

    bool is_gzip_ = false;
    bool gz_eof_ = false;
    bool in_member_ = false;
    bool in_block_ = false;
    bool last_block_ = false;
    int block_type_ = 0;
    uint32_t stored_rem_ = 0;

    uint64_t bitbuf_ = 0;
    int bitcnt_ = 0;

    std::vector<uint8_t> window_;
    size_t win_pos_ = 0;

    HuffTable litlen_tab_;
    HuffTable dist_tab_;

    void refill_in() {
        if (in_pos_ < in_end_) {
            size_t rem = in_end_ - in_pos_;
            std::memmove(in_buf_.data(), in_buf_.data() + in_pos_, rem);
            in_pos_ = 0;
            in_end_ = rem;
        } else {
            in_pos_ = 0;
            in_end_ = 0;
        }
        if (file_eof_) return;
        size_t want = in_buf_.size() - in_end_;
        size_t got = std::fread(in_buf_.data() + in_end_, 1, want, file_);
        in_end_ += got;
        if (got < want) {
            if (std::ferror(file_)) {
                throw std::runtime_error("I/O error reading " + path_);
            }
            file_eof_ = true;
        }
    }

    int next_raw_byte() {
        if (in_pos_ >= in_end_) {
            refill_in();
            if (in_pos_ >= in_end_) return -1;
        }
        return in_buf_[in_pos_++];
    }

    uint8_t require_raw_byte() {
        int b = next_raw_byte();
        if (b < 0) throw std::runtime_error("Truncated gzip stream in " + path_);
        return static_cast<uint8_t>(b);
    }

    void ensure_bits(int n) {
        while (bitcnt_ < n) {
            int b = next_raw_byte();
            if (b < 0) {
                if (bitcnt_ == 0) {
                    throw std::runtime_error("Truncated DEFLATE bitstream in " + path_);
                }
                break;
            }
            bitbuf_ |= static_cast<uint64_t>(b) << bitcnt_;
            bitcnt_ += 8;
        }
    }

    uint32_t read_bits(int n) {
        if (n == 0) return 0;
        ensure_bits(n);
        if (bitcnt_ < n) {
            throw std::runtime_error("Truncated DEFLATE bitstream in " + path_);
        }
        uint32_t v = static_cast<uint32_t>(bitbuf_ & ((1ULL << n) - 1ULL));
        bitbuf_ >>= n;
        bitcnt_ -= n;
        return v;
    }

    void align_byte() {
        int drop = bitcnt_ & 7;
        bitbuf_ >>= drop;
        bitcnt_ -= drop;
    }

    uint8_t read_aligned_byte() {
        align_byte();
        if (bitcnt_ >= 8) {
            uint8_t v = static_cast<uint8_t>(bitbuf_ & 0xff);
            bitbuf_ >>= 8;
            bitcnt_ -= 8;
            return v;
        }
        return require_raw_byte();
    }

    int decode_huff(const HuffTable& tab) {
        if (bitcnt_ < 15) {
            while (bitcnt_ <= 56) {
                if (in_pos_ < in_end_) {
                    bitbuf_ |= static_cast<uint64_t>(in_buf_[in_pos_++]) << bitcnt_;
                    bitcnt_ += 8;
                } else {
                    refill_in();
                    if (in_pos_ >= in_end_) break;
                }
            }
        }
        uint32_t fast_e = tab.fast[bitbuf_ & kFastMask];
        if (fast_e != 0) {
            int l = static_cast<int>(fast_e & 31);
            if (l > bitcnt_) {
                throw std::runtime_error("Truncated DEFLATE symbol in " + path_);
            }
            bitbuf_ >>= l;
            bitcnt_ -= l;
            return static_cast<int>(fast_e >> 5);
        }
        // Slow path for codes > kFastBits (up to 15 bits)
        int code = 0;
        for (int l = 1; l <= tab.max_len; ++l) {
            if (bitcnt_ == 0) {
                int b = next_raw_byte();
                if (b < 0) throw std::runtime_error("Truncated DEFLATE slow code in " + path_);
                bitbuf_ |= static_cast<uint64_t>(b) << bitcnt_;
                bitcnt_ += 8;
            }
            code = (code << 1) | static_cast<int>(bitbuf_ & 1);
            bitbuf_ >>= 1;
            --bitcnt_;
            int c = tab.count[l];
            if (code - tab.first_code[l] < c) {
                return tab.symbols[tab.first_sym[l] + (code - tab.first_code[l])];
            }
        }
        throw std::runtime_error("Invalid DEFLATE Huffman code in " + path_);
    }

    bool start_gzip_member() {
        align_byte();
        int m1;
        if (bitcnt_ >= 8) {
            m1 = static_cast<int>(bitbuf_ & 0xff);
            bitbuf_ >>= 8;
            bitcnt_ -= 8;
        } else {
            m1 = next_raw_byte();
        }
        if (m1 < 0) {
            gz_eof_ = true;
            return false;
        }
        uint8_t m2 = read_aligned_byte();
        if (m1 != 0x1f || m2 != 0x8b) {
            throw std::runtime_error("Invalid gzip member header in " + path_);
        }
        uint8_t method = read_aligned_byte();
        if (method != 8) {
            throw std::runtime_error("Unsupported gzip compression method in " + path_);
        }
        uint8_t flg = read_aligned_byte();
        // Skip MTIME (4), XFL (1), OS (1)
        for (int i = 0; i < 6; ++i) read_aligned_byte();
        if (flg & 0x04) {  // FEXTRA
            uint16_t xlen = static_cast<uint16_t>(read_aligned_byte());
            xlen |= static_cast<uint16_t>(read_aligned_byte()) << 8;
            for (uint16_t i = 0; i < xlen; ++i) read_aligned_byte();
        }
        if (flg & 0x08) {  // FNAME
            while (read_aligned_byte() != 0) {}
        }
        if (flg & 0x10) {  // FCOMMENT
            while (read_aligned_byte() != 0) {}
        }
        if (flg & 0x02) {  // FHCRC
            read_aligned_byte();
            read_aligned_byte();
        }
        in_member_ = true;
        in_block_ = false;
        last_block_ = false;
        return true;
    }

    void finish_gzip_member() {
        // Consume 4-byte CRC32 + 4-byte ISIZE
        for (int i = 0; i < 8; ++i) read_aligned_byte();
        in_member_ = false;
        in_block_ = false;
    }

    void setup_fixed_huffman() {
        int litlen[288];
        for (int i = 0; i <= 143; ++i) litlen[i] = 8;
        for (int i = 144; i <= 255; ++i) litlen[i] = 9;
        for (int i = 256; i <= 279; ++i) litlen[i] = 7;
        for (int i = 280; i <= 287; ++i) litlen[i] = 8;
        int dist[32];
        for (int i = 0; i < 32; ++i) dist[i] = 5;
        litlen_tab_.build(litlen, 288);
        dist_tab_.build(dist, 32);
    }

    void setup_dynamic_huffman() {
        static constexpr int kOrder[19] = {
            16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
        };
        int hlit = static_cast<int>(read_bits(5)) + 257;
        int hdist = static_cast<int>(read_bits(5)) + 1;
        int hclen = static_cast<int>(read_bits(4)) + 4;
        if (hlit > 286 || hdist > 30) {
            throw std::runtime_error("Invalid DEFLATE dynamic header in " + path_);
        }
        int cl_lens[19] = {};
        for (int i = 0; i < hclen; ++i) {
            cl_lens[kOrder[i]] = static_cast<int>(read_bits(3));
        }
        HuffTable cl_tab;
        cl_tab.build(cl_lens, 19);

        int total = hlit + hdist;
        int lens[320] = {};
        int idx = 0;
        while (idx < total) {
            int sym = decode_huff(cl_tab);
            if (sym < 16) {
                lens[idx++] = sym;
            } else if (sym == 16) {
                if (idx == 0) throw std::runtime_error("Invalid DEFLATE repeat code 16");
                int rep = 3 + static_cast<int>(read_bits(2));
                int val = lens[idx - 1];
                if (idx + rep > total) throw std::runtime_error("DEFLATE code length overflow");
                for (int r = 0; r < rep; ++r) lens[idx++] = val;
            } else if (sym == 17) {
                int rep = 3 + static_cast<int>(read_bits(3));
                if (idx + rep > total) throw std::runtime_error("DEFLATE code length overflow");
                for (int r = 0; r < rep; ++r) lens[idx++] = 0;
            } else if (sym == 18) {
                int rep = 11 + static_cast<int>(read_bits(7));
                if (idx + rep > total) throw std::runtime_error("DEFLATE code length overflow");
                for (int r = 0; r < rep; ++r) lens[idx++] = 0;
            } else {
                throw std::runtime_error("Invalid DEFLATE code length symbol");
            }
        }
        if (lens[256] == 0) {
            throw std::runtime_error("DEFLATE missing end-of-block symbol");
        }
        litlen_tab_.build(lens, hlit);
        dist_tab_.build(lens + hlit, hdist);
    }

    bool refill_out() {
        out_pos_ = 0;
        out_end_ = 0;
        if (!is_gzip_) {
            if (in_pos_ < in_end_) {
                size_t n = std::min(out_buf_.size(), in_end_ - in_pos_);
                std::memcpy(out_buf_.data(), in_buf_.data() + in_pos_, n);
                in_pos_ += n;
                out_end_ = n;
                return true;
            }
            if (file_eof_) return false;
            size_t got = std::fread(out_buf_.data(), 1, out_buf_.size(), file_);
            if (got == 0) {
                if (std::ferror(file_)) throw std::runtime_error("I/O error reading " + path_);
                file_eof_ = true;
                return false;
            }
            out_end_ = got;
            return true;
        }

        static constexpr int kLenBase[29] = {
            3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258
        };
        static constexpr int kLenExtra[29] = {
            0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0
        };
        static constexpr int kDistBase[30] = {
            1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,
            2049,3073,4097,6145,8193,12289,16385,24577
        };
        static constexpr int kDistExtra[30] = {
            0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13
        };

        // Leave 258 bytes headroom so a max-length backreference fits without mid-copy flush
        const size_t safe_cap = out_buf_.size() - 258;
        while (out_end_ < safe_cap && !gz_eof_) {
            if (!in_member_) {
                if (!start_gzip_member()) break;
            }
            if (!in_block_) {
                last_block_ = (read_bits(1) != 0);
                block_type_ = static_cast<int>(read_bits(2));
                if (block_type_ == 0) {
                    uint16_t len = static_cast<uint16_t>(read_aligned_byte());
                    len |= static_cast<uint16_t>(read_aligned_byte()) << 8;
                    uint16_t nlen = static_cast<uint16_t>(read_aligned_byte());
                    nlen |= static_cast<uint16_t>(read_aligned_byte()) << 8;
                    if (static_cast<uint16_t>(len ^ nlen) != 0xffff) {
                        throw std::runtime_error("Invalid DEFLATE stored block length in " + path_);
                    }
                    stored_rem_ = len;
                } else if (block_type_ == 1) {
                    setup_fixed_huffman();
                } else if (block_type_ == 2) {
                    setup_dynamic_huffman();
                } else {
                    throw std::runtime_error("Invalid DEFLATE block type in " + path_);
                }
                in_block_ = true;
            }

            if (block_type_ == 0) {
                while (stored_rem_ > 0 && out_end_ < safe_cap) {
                    uint8_t b = read_aligned_byte();
                    out_buf_[out_end_++] = b;
                    window_[win_pos_] = b;
                    win_pos_ = (win_pos_ + 1) & kWinMask;
                    --stored_rem_;
                }
                if (stored_rem_ == 0) {
                    in_block_ = false;
                    if (last_block_) finish_gzip_member();
                }
            } else {
                while (out_end_ < safe_cap) {
                    int sym = decode_huff(litlen_tab_);
                    if (sym < 256) {
                        uint8_t b = static_cast<uint8_t>(sym);
                        out_buf_[out_end_++] = b;
                        window_[win_pos_] = b;
                        win_pos_ = (win_pos_ + 1) & kWinMask;
                    } else if (sym == 256) {
                        in_block_ = false;
                        if (last_block_) finish_gzip_member();
                        break;
                    } else {
                        int lidx = sym - 257;
                        if (lidx < 0 || lidx >= 29) {
                            throw std::runtime_error("Invalid DEFLATE length symbol in " + path_);
                        }
                        int length = kLenBase[lidx] + static_cast<int>(read_bits(kLenExtra[lidx]));
                        int dsym = decode_huff(dist_tab_);
                        if (dsym < 0 || dsym >= 30) {
                            throw std::runtime_error("Invalid DEFLATE distance symbol in " + path_);
                        }
                        int dist = kDistBase[dsym] + static_cast<int>(read_bits(kDistExtra[dsym]));
                        size_t src_pos = (win_pos_ - static_cast<size_t>(dist)) & kWinMask;
                        for (int i = 0; i < length; ++i) {
                            uint8_t b = window_[src_pos];
                            src_pos = (src_pos + 1) & kWinMask;
                            out_buf_[out_end_++] = b;
                            window_[win_pos_] = b;
                            win_pos_ = (win_pos_ + 1) & kWinMask;
                        }
                    }
                }
            }
        }
        return out_end_ > 0;
    }
};

class FastqReader {
public:
    FastqReader(const std::string& path, bool strip_mate_suffix)
        : reader_(path), path_(path), strip_mate_(strip_mate_suffix) {}

    bool next(FastqRecord& rec) {
        std::string header, plus;
        if (!reader_.getline(header)) return false;
        while (header.empty()) {
            if (!reader_.getline(header)) return false;
        }
        if (header[0] != '@') {
            throw std::runtime_error("Malformed FASTQ header in " + path_);
        }
        if (!reader_.getline(rec.seq) || !reader_.getline(plus) || !reader_.getline(rec.qual)) {
            throw std::runtime_error("Truncated FASTQ record in " + path_);
        }
        size_t end = header.find_first_of(" \t");
        if (end == std::string::npos) end = header.size();
        size_t name_len = (end > 1) ? end - 1 : 0;
        if (strip_mate_ && name_len >= 2 && header[end - 2] == '/' &&
            (header[end - 1] == '1' || header[end - 1] == '2')) {
            name_len -= 2;
        }
        rec.qname.assign(header.data() + 1, name_len);
        for (char& c : rec.seq) {
            c = TABLES.upper[static_cast<uint8_t>(c)];
        }
        return true;
    }

private:
    FastByteReader reader_;
    std::string path_;
    bool strip_mate_;
};

}  // namespace kestrel
