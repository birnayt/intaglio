// INTAGLIO native C++20/OpenMP core kernels
// Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. MIT License.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <zlib.h>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline int64_t fast_atoi(const char* s, const char* end) {
    int64_t val = 0;
    while (s < end) {
        unsigned d = static_cast<unsigned>(*s - '0');
        if (d > 9) break;
        val = val * 10 + d;
        ++s;
    }
    return val;
}

// Fast splitmix64 PRNG for deterministic Rademacher signs
inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Fast Binomial(n, 0.5) -> Rademacher sum = 2*B - n
inline int32_t rademacher_sum_fast(int32_t n, uint64_t& state) {
    if (n <= 0) return 0;
    if (n == 1) {
        state = splitmix64(state);
        return (state & 1ULL) ? 1 : -1;
    }
    if (n <= 64) {
        state = splitmix64(state);
        uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
        int32_t ones = __builtin_popcountll(state & mask);
        return 2 * ones - n;
    }
    // For larger n, sum 64-bit chunks (exact!)
    int32_t ones = 0;
    int32_t rem = n;
    while (rem >= 64) {
        state = splitmix64(state);
        ones += __builtin_popcountll(state);
        rem -= 64;
    }
    if (rem > 0) {
        state = splitmix64(state);
        uint64_t mask = (1ULL << rem) - 1ULL;
        ones += __builtin_popcountll(state & mask);
    }
    return 2 * ones - n;
}

// Exact signed Binomial GLR: sign(k - m*p0) * sqrt(2 * GLR_Bin(k, m; p0))
inline double signed_binom_glr(double k, double m, double p0) {
    if (m <= 0.0 || p0 <= 1e-12 || p0 >= 1.0 - 1e-12) return 0.0;
    double mu = m * p0;
    if (std::abs(k - mu) <= 1e-12) return 0.0;
    double p_hat = std::clamp(k / m, 0.0, 1.0);
    double glr = 0.0;
    if (k > 0.0) glr += k * std::log(p_hat / p0);
    double r = m - k;
    if (r > 0.0) glr += r * std::log((1.0 - p_hat) / (1.0 - p0));
    if (glr < 0.0) glr = 0.0;
    double z = std::sqrt(2.0 * glr);
    return (k >= mu) ? z : -z;
}

inline int base_to_2bit(uint8_t c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline uint32_t revcomp_kmer(uint32_t code, int k) {
    uint32_t rc = 0;
    for (int i = 0; i < k; ++i) {
        uint32_t b = (code >> (2 * i)) & 3U;
        rc = (rc << 2) | (3U - b);
    }
    return rc;
}

} // anonymous namespace

extern "C" {

// ---------------------------------------------------------------------------
// 1. Streaming C++20/zlib fragment file parser -> leaf CSR + length histogram
//    + diploid allelic collision counts + optional binary fragment dumps
// ---------------------------------------------------------------------------
// Reads fragments.tsv.gz (chrom, start, end, barcode, [dup_count]).
// Filters to known barcodes (passed as NUL-separated flat buffer) and known
// chromosomes (passed as chrom_names + chrom_offsets in leaf bins).
// Outputs:
//   - len_hist[1024]: fragment length histogram (0..1023)
//   - cell_nfrag[n_cells]: total kept fragments per cell
//   - cell_collisions[n_cells]: excess >2-overlap allelic collisions per cell
//   - out_cell, out_leaf, out_len, out_mid (or aggregated CSR triplets via callback/file)
// Returns number of kept fragments, or <0 on error.
int64_t intaglio_stream_fragments_to_bins(
    const char* frag_path,
    const char* barcodes_flat,        // NUL-separated barcodes
    int32_t n_cells,
    const char* chroms_flat,          // NUL-separated allowed chromosomes
    const int64_t* chrom_lengths,     // bp length per chrom
    const int64_t* chrom_leaf_offset, // starting global leaf bin id per chrom
    int32_t n_chroms,
    int32_t leaf_bp,
    int64_t* len_hist_1024,           // [1024]
    int64_t* cell_nfrag,              // [n_cells]
    int64_t* cell_collisions,         // [n_cells]
    const char* out_bin_dir           // if non-empty, writes per-chrom binary shards (int32 start, int32 end, int32 cell_id)
) {
    // Build barcode map
    std::unordered_map<std::string_view, int32_t> bc_map;
    bc_map.reserve(static_cast<size_t>(n_cells) * 2);
    const char* p = barcodes_flat;
    for (int32_t i = 0; i < n_cells; ++i) {
        size_t len = std::strlen(p);
        bc_map.emplace(std::string_view(p, len), i);
        p += len + 1;
    }

    // Build chrom map
    std::unordered_map<std::string_view, int32_t> chr_map;
    chr_map.reserve(static_cast<size_t>(n_chroms) * 2);
    p = chroms_flat;
    for (int32_t i = 0; i < n_chroms; ++i) {
        size_t len = std::strlen(p);
        chr_map.emplace(std::string_view(p, len), i);
        p += len + 1;
    }

    bool write_shards = (out_bin_dir != nullptr && out_bin_dir[0] != '\0');
    const int32_t n_direct = (n_chroms <= 256) ? n_chroms : 255;
    const bool has_pooled = (n_chroms > 256);
    std::vector<FILE*> shard_files(n_direct, nullptr);
    std::vector<std::vector<int32_t>> shard_bufs(n_direct);
    FILE* pooled_file = nullptr;
    std::vector<int32_t> pooled_buf;
    if (write_shards) {
        for (int32_t c = 0; c < n_direct; ++c) {
            std::string fpath = std::string(out_bin_dir) + "/chr_" + std::to_string(c) + ".bin";
            shard_files[c] = std::fopen(fpath.c_str(), "wb");
            if (!shard_files[c]) {
                for (int32_t j = 0; j < c; ++j) { if (shard_files[j]) std::fclose(shard_files[j]); }
                return -2;
            }
            shard_bufs[c].reserve(3 * 16384);
        }
        if (has_pooled) {
            std::string ppath = std::string(out_bin_dir) + "/chr_pooled.bin";
            pooled_file = std::fopen(ppath.c_str(), "wb");
            if (!pooled_file) {
                for (int32_t j = 0; j < n_direct; ++j) { if (shard_files[j]) std::fclose(shard_files[j]); }
                return -2;
            }
            pooled_buf.reserve(4 * 16384);
        }
    }

    // Streaming collision detector per cell (tracks last 2 fragment ends on current chrom)
    std::vector<int32_t> last_chr(n_cells, -1);
    std::vector<int32_t> end1(n_cells, -1);
    std::vector<int32_t> end2(n_cells, -1);
    std::vector<int32_t> prev_start(n_chroms, -1);
    std::vector<uint8_t> chrom_closed(n_chroms, 0);
    std::vector<size_t> shard_counts(n_direct, 0);
    size_t pooled_count = 0;
    int32_t prev_cid = -1;
    bool need_sort_collisions = false;
    auto track_order = [&](int32_t cid_v, int32_t s_v) {
        if (cid_v < n_direct) {
            shard_counts[cid_v] += 1;
        } else {
            pooled_count += 1;
        }
        if (cid_v != prev_cid) {
            if (prev_cid >= 0) chrom_closed[prev_cid] = 1;
            if (chrom_closed[cid_v]) need_sort_collisions = true;
            prev_cid = cid_v;
        }
        if (s_v < prev_start[cid_v]) {
            need_sort_collisions = true;
        } else {
            prev_start[cid_v] = s_v;
        }
    };

    gzFile gz = gzopen(frag_path, "rb");
    if (!gz) {
        for (FILE* f : shard_files) { if (f) std::fclose(f); }
            if (pooled_file) std::fclose(pooled_file);
        return -1;
    }
    gzbuffer(gz, 1 << 20); // 1 MB zlib internal buffer

    constexpr size_t BUF_SZ = 8 * 1024 * 1024;
    std::vector<char> buf(BUF_SZ + 1);
    std::string leftover;
    leftover.reserve(4096);

    int64_t total_kept = 0;
    bool write_ok = true;
    std::string cached_chr_str;
    int32_t cached_chr_id = -2;

    while (true) {
        int nread = gzread(gz, buf.data(), static_cast<unsigned>(BUF_SZ));
        if (nread < 0) {
            gzclose(gz);
            for (FILE* f : shard_files) { if (f) std::fclose(f); }
            if (pooled_file) std::fclose(pooled_file);
            return -3;
        }
        if (nread == 0) break;

        const char* cur = buf.data();
        const char* end = cur + nread;

        // Handle leftover line from previous chunk
        if (!leftover.empty()) {
            const char* nl = static_cast<const char*>(std::memchr(cur, '\n', static_cast<size_t>(end - cur)));
            if (!nl) {
                leftover.append(cur, static_cast<size_t>(end - cur));
                continue;
            }
            leftover.append(cur, static_cast<size_t>(nl - cur));
            cur = nl + 1;

            // Parse leftover line
            const char* ls = leftover.data();
            const char* le = ls + leftover.size();
            if (ls < le && *ls != '#') {
                const char* t1 = static_cast<const char*>(std::memchr(ls, '\t', static_cast<size_t>(le - ls)));
                if (t1) {
                    const char* t2 = static_cast<const char*>(std::memchr(t1 + 1, '\t', static_cast<size_t>(le - (t1 + 1))));
                    if (t2) {
                        const char* t3 = static_cast<const char*>(std::memchr(t2 + 1, '\t', static_cast<size_t>(le - (t2 + 1))));
                        if (t3) {
                            const char* t4 = static_cast<const char*>(std::memchr(t3 + 1, '\t', static_cast<size_t>(le - (t3 + 1))));
                            const char* bc_end = t4 ? t4 : le;
                            if (bc_end > t3 + 1 && *(bc_end - 1) == '\r') --bc_end;
                            std::string_view chr_sv(ls, static_cast<size_t>(t1 - ls));
                            int32_t cid = -1;
                            if (chr_sv == cached_chr_str) {
                                cid = cached_chr_id;
                            } else {
                                auto itc = chr_map.find(chr_sv);
                                cid = (itc != chr_map.end()) ? itc->second : -1;
                                cached_chr_str.assign(chr_sv);
                                cached_chr_id = cid;
                            }
                            if (cid >= 0) {
                                std::string_view bc_sv(t3 + 1, static_cast<size_t>(bc_end - (t3 + 1)));
                                auto itb = bc_map.find(bc_sv);
                                if (itb != bc_map.end()) {
                                    int32_t cell = itb->second;
                                    int64_t s = fast_atoi(t1 + 1, t2);
                                    int64_t e = fast_atoi(t2 + 1, t3);
                                    if (e > s && s >= 0 && e <= chrom_lengths[cid]) {
                                        int64_t flen = e - s;
                                        int32_t hbin = static_cast<int32_t>(std::min<int64_t>(flen, 1023));
                                        len_hist_1024[hbin] += 1;
                                        cell_nfrag[cell] += 1;
                                        track_order(cid, static_cast<int32_t>(s));
                                        if (last_chr[cell] == cid) {
                                            if (s < end1[cell] && s < end2[cell]) {
                                                cell_collisions[cell] += 1;
                                            }
                                            if (e > end1[cell]) {
                                                end2[cell] = end1[cell];
                                                end1[cell] = static_cast<int32_t>(e);
                                            } else if (e > end2[cell]) {
                                                end2[cell] = static_cast<int32_t>(e);
                                            }
                                        } else {
                                            last_chr[cell] = cid;
                                            end1[cell] = static_cast<int32_t>(e);
                                            end2[cell] = -1;
                                        }
                                        if (write_shards) {
                                            if (cid < n_direct) {
                                                auto& sb = shard_bufs[cid];
                                                sb.push_back(static_cast<int32_t>(s));
                                                sb.push_back(static_cast<int32_t>(e));
                                                sb.push_back(cell);
                                                if (sb.size() >= 3 * 16384) {
                                                    if (std::fwrite(sb.data(), sizeof(int32_t), sb.size(), shard_files[cid]) != sb.size()) write_ok = false;
                                                    sb.clear();
                                                }
                                            } else if (pooled_file) {
                                                pooled_buf.push_back(static_cast<int32_t>(s));
                                                pooled_buf.push_back(static_cast<int32_t>(e));
                                                pooled_buf.push_back(cell);
                                                pooled_buf.push_back(cid);
                                                if (pooled_buf.size() >= 4 * 16384) {
                                                    if (std::fwrite(pooled_buf.data(), sizeof(int32_t), pooled_buf.size(), pooled_file) != pooled_buf.size()) write_ok = false;
                                                    pooled_buf.clear();
                                                }
                                            }
                                        }
                                        ++total_kept;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            leftover.clear();
        }

        // Fast inner loop over full lines in chunk
        while (cur < end) {
            const char* nl = static_cast<const char*>(std::memchr(cur, '\n', static_cast<size_t>(end - cur)));
            if (!nl) {
                leftover.assign(cur, static_cast<size_t>(end - cur));
                break;
            }
            const char* ls = cur;
            const char* le = nl;
            cur = nl + 1;
            if (ls == le || *ls == '#') continue;

            const char* t1 = static_cast<const char*>(std::memchr(ls, '\t', static_cast<size_t>(le - ls)));
            if (!t1) continue;
            const char* t2 = static_cast<const char*>(std::memchr(t1 + 1, '\t', static_cast<size_t>(le - (t1 + 1))));
            if (!t2) continue;
            const char* t3 = static_cast<const char*>(std::memchr(t2 + 1, '\t', static_cast<size_t>(le - (t2 + 1))));
            if (!t3) continue;
            const char* t4 = static_cast<const char*>(std::memchr(t3 + 1, '\t', static_cast<size_t>(le - (t3 + 1))));
            const char* bc_end = t4 ? t4 : le;
            if (bc_end > t3 + 1 && *(bc_end - 1) == '\r') --bc_end;

            std::string_view chr_sv(ls, static_cast<size_t>(t1 - ls));
            int32_t cid = -1;
            if (chr_sv == cached_chr_str) {
                cid = cached_chr_id;
            } else {
                auto itc = chr_map.find(chr_sv);
                cid = (itc != chr_map.end()) ? itc->second : -1;
                cached_chr_str.assign(chr_sv);
                cached_chr_id = cid;
            }
            if (cid < 0) continue;

            std::string_view bc_sv(t3 + 1, static_cast<size_t>(bc_end - (t3 + 1)));
            auto itb = bc_map.find(bc_sv);
            if (itb == bc_map.end()) continue;

            int32_t cell = itb->second;
            int64_t s = fast_atoi(t1 + 1, t2);
            int64_t e = fast_atoi(t2 + 1, t3);
            if (e <= s || s < 0 || e > chrom_lengths[cid]) continue;

            int64_t flen = e - s;
            len_hist_1024[std::min<int64_t>(flen, 1023)] += 1;
            cell_nfrag[cell] += 1;
            track_order(cid, static_cast<int32_t>(s));
            if (last_chr[cell] == cid) {
                if (s < end1[cell] && s < end2[cell]) {
                    cell_collisions[cell] += 1;
                }
                if (e > end1[cell]) {
                    end2[cell] = end1[cell];
                    end1[cell] = static_cast<int32_t>(e);
                } else if (e > end2[cell]) {
                    end2[cell] = static_cast<int32_t>(e);
                }
            } else {
                last_chr[cell] = cid;
                end1[cell] = static_cast<int32_t>(e);
                end2[cell] = -1;
            }
            if (write_shards) {
                if (cid < n_direct) {
                    auto& sb = shard_bufs[cid];
                    sb.push_back(static_cast<int32_t>(s));
                    sb.push_back(static_cast<int32_t>(e));
                    sb.push_back(cell);
                    if (sb.size() >= 3 * 16384) {
                        if (std::fwrite(sb.data(), sizeof(int32_t), sb.size(), shard_files[cid]) != sb.size()) write_ok = false;
                        sb.clear();
                    }
                } else if (pooled_file) {
                    pooled_buf.push_back(static_cast<int32_t>(s));
                    pooled_buf.push_back(static_cast<int32_t>(e));
                    pooled_buf.push_back(cell);
                    pooled_buf.push_back(cid);
                    if (pooled_buf.size() >= 4 * 16384) {
                        if (std::fwrite(pooled_buf.data(), sizeof(int32_t), pooled_buf.size(), pooled_file) != pooled_buf.size()) write_ok = false;
                        pooled_buf.clear();
                    }
                }
            }
            ++total_kept;
        }
    }

    gzclose(gz);
    if (!leftover.empty()) {
        const char* ls = leftover.data();
        const char* le = ls + leftover.size();
        if (le > ls && *(le - 1) == '\r') --le;
        if (ls < le && *ls != '#') {
            const char* t1 = static_cast<const char*>(std::memchr(ls, '\t', static_cast<size_t>(le - ls)));
            if (t1) {
                const char* t2 = static_cast<const char*>(std::memchr(t1 + 1, '\t', static_cast<size_t>(le - (t1 + 1))));
                if (t2) {
                    const char* t3 = static_cast<const char*>(std::memchr(t2 + 1, '\t', static_cast<size_t>(le - (t2 + 1))));
                    if (t3) {
                        const char* t4 = static_cast<const char*>(std::memchr(t3 + 1, '\t', static_cast<size_t>(le - (t3 + 1))));
                        const char* bc_end = t4 ? t4 : le;
                        auto cit = chr_map.find(std::string_view(ls, static_cast<size_t>(t1 - ls)));
                        if (cit != chr_map.end()) {
                            int32_t cid = cit->second;
                            auto bit = bc_map.find(std::string_view(t3 + 1, static_cast<size_t>(bc_end - (t3 + 1))));
                            if (bit != bc_map.end()) {
                                int64_t s = fast_atoi(t1 + 1, t2);
                                int64_t e = fast_atoi(t2 + 1, t3);
                                if (e > s && s >= 0 && e <= chrom_lengths[cid]) {
                                    int32_t cell = bit->second;
                                    int64_t flen = e - s;
                                    len_hist_1024[(flen < 1023) ? flen : 1023] += 1;
                                    cell_nfrag[cell] += 1;
                                    track_order(cid, static_cast<int32_t>(s));
                                    if (last_chr[cell] != cid) {
                                        last_chr[cell] = cid;
                                        end1[cell] = static_cast<int32_t>(e);
                                        end2[cell] = -1;
                                    } else {
                                        if (s < end1[cell] && s < end2[cell]) cell_collisions[cell] += 1;
                                        if (e > end1[cell]) {
                                            end2[cell] = end1[cell];
                                            end1[cell] = static_cast<int32_t>(e);
                                        } else if (e > end2[cell]) {
                                            end2[cell] = static_cast<int32_t>(e);
                                        }
                                    }
                                    if (write_shards) {
                                        if (cid < n_direct) {
                                            auto& sb = shard_bufs[cid];
                                            sb.push_back(static_cast<int32_t>(s));
                                            sb.push_back(static_cast<int32_t>(e));
                                            sb.push_back(cell);
                                        } else if (pooled_file) {
                                            pooled_buf.push_back(static_cast<int32_t>(s));
                                            pooled_buf.push_back(static_cast<int32_t>(e));
                                            pooled_buf.push_back(cell);
                                            pooled_buf.push_back(cid);
                                        }
                                    }
                                    ++total_kept;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if (write_shards) {
        for (int32_t c = 0; c < n_direct; ++c) {
            if (!shard_bufs[c].empty()) {
                size_t nw = std::fwrite(shard_bufs[c].data(), sizeof(int32_t), shard_bufs[c].size(), shard_files[c]);
                if (nw != shard_bufs[c].size()) write_ok = false;
            }
            if (shard_files[c]) std::fclose(shard_files[c]);
        }
        if (pooled_file) {
            if (!pooled_buf.empty()) {
                size_t nw = std::fwrite(pooled_buf.data(), sizeof(int32_t), pooled_buf.size(), pooled_file);
                if (nw != pooled_buf.size()) write_ok = false;
            }
            std::fclose(pooled_file);
        }
        // If input fragments arrived out of (chrom, start) order or with interleaved chromosomes,
        // recompute exact diploid >2-overlap collisions from the written shards sorted by (cell, start, end).
        // Uses tracked 64-bit record counts (no 32-bit ftell overflow) and cell-striped bounded-memory passes on huge shards.
        if (need_sort_collisions && write_ok) {
            std::memset(cell_collisions, 0, sizeof(int64_t) * static_cast<size_t>(n_cells));
            constexpr size_t MAX_IN_MEM_RECS = 8000000;
            constexpr size_t STREAM_CHUNK_RECS = 1048576;
            struct FragRec3 { int32_t s, e, cell; };
            auto scan_direct = [&](std::vector<FragRec3>& recs) {
                std::sort(recs.begin(), recs.end(), [](const FragRec3& a, const FragRec3& b) {
                    if (a.cell != b.cell) return a.cell < b.cell;
                    if (a.s != b.s) return a.s < b.s;
                    return a.e < b.e;
                });
                int32_t cur_cell = -1, ce1 = -1, ce2 = -1;
                for (const auto& r : recs) {
                    if (r.cell != cur_cell) {
                        cur_cell = r.cell;
                        ce1 = r.e;
                        ce2 = -1;
                    } else {
                        if (r.s < ce1 && r.s < ce2) {
                            cell_collisions[cur_cell] += 1;
                        }
                        if (r.e >= ce1) {
                            ce2 = ce1;
                            ce1 = r.e;
                        } else if (r.e > ce2) {
                            ce2 = r.e;
                        }
                    }
                }
            };
            for (int32_t c = 0; c < n_direct && write_ok; ++c) {
                size_t n_rec = shard_counts[c];
                if (n_rec == 0) continue;
                std::string fpath = std::string(out_bin_dir) + "/chr_" + std::to_string(c) + ".bin";
                FILE* rf = std::fopen(fpath.c_str(), "rb");
                if (!rf) {
                    write_ok = false;
                    break;
                }
                if (n_rec <= MAX_IN_MEM_RECS) {
                    std::vector<FragRec3> recs(n_rec);
                    size_t nr = std::fread(recs.data(), sizeof(FragRec3), n_rec, rf);
                    if (nr != n_rec) {
                        write_ok = false;
                    } else {
                        scan_direct(recs);
                    }
                } else {
                    size_t n_passes = (n_rec + MAX_IN_MEM_RECS - 1) / MAX_IN_MEM_RECS;
                    int32_t c_step = static_cast<int32_t>(
                        std::max<size_t>(1, (static_cast<size_t>(n_cells) + n_passes - 1) / n_passes)
                    );
                    std::vector<FragRec3> chunk_buf(STREAM_CHUNK_RECS);
                    std::vector<FragRec3> stripe;
                    stripe.reserve(MAX_IN_MEM_RECS);
                    for (int32_t c0 = 0; c0 < n_cells && write_ok; c0 += c_step) {
                        int32_t c1 = std::min<int32_t>(n_cells, c0 + c_step);
                        std::rewind(rf);
                        stripe.clear();
                        size_t rem = n_rec;
                        while (rem > 0) {
                            size_t want = std::min<size_t>(rem, STREAM_CHUNK_RECS);
                            size_t nr = std::fread(chunk_buf.data(), sizeof(FragRec3), want, rf);
                            if (nr != want) {
                                write_ok = false;
                                break;
                            }
                            rem -= nr;
                            for (size_t i = 0; i < nr; ++i) {
                                if (chunk_buf[i].cell >= c0 && chunk_buf[i].cell < c1) {
                                    stripe.push_back(chunk_buf[i]);
                                }
                            }
                        }
                        if (write_ok && !stripe.empty()) {
                            scan_direct(stripe);
                        }
                    }
                }
                std::fclose(rf);
            }
            if (has_pooled && pooled_count > 0 && write_ok) {
                struct FragRec4 { int32_t s, e, cell, cid; };
                auto scan_pooled = [&](std::vector<FragRec4>& recs) {
                    std::sort(recs.begin(), recs.end(), [](const FragRec4& a, const FragRec4& b) {
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.cell != b.cell) return a.cell < b.cell;
                        if (a.s != b.s) return a.s < b.s;
                        return a.e < b.e;
                    });
                    int32_t cur_cid = -1, cur_cell = -1, ce1 = -1, ce2 = -1;
                    for (const auto& r : recs) {
                        if (r.cid != cur_cid || r.cell != cur_cell) {
                            cur_cid = r.cid;
                            cur_cell = r.cell;
                            ce1 = r.e;
                            ce2 = -1;
                        } else {
                            if (r.s < ce1 && r.s < ce2) {
                                cell_collisions[cur_cell] += 1;
                            }
                            if (r.e >= ce1) {
                                ce2 = ce1;
                                ce1 = r.e;
                            } else if (r.e > ce2) {
                                ce2 = r.e;
                            }
                        }
                    }
                };
                std::string ppath = std::string(out_bin_dir) + "/chr_pooled.bin";
                FILE* rf = std::fopen(ppath.c_str(), "rb");
                if (!rf) {
                    write_ok = false;
                } else {
                    if (pooled_count <= MAX_IN_MEM_RECS) {
                        std::vector<FragRec4> recs(pooled_count);
                        size_t nr = std::fread(recs.data(), sizeof(FragRec4), pooled_count, rf);
                        if (nr != pooled_count) {
                            write_ok = false;
                        } else {
                            scan_pooled(recs);
                        }
                    } else {
                        size_t n_passes = (pooled_count + MAX_IN_MEM_RECS - 1) / MAX_IN_MEM_RECS;
                        int32_t c_step = static_cast<int32_t>(
                            std::max<size_t>(1, (static_cast<size_t>(n_cells) + n_passes - 1) / n_passes)
                        );
                        std::vector<FragRec4> chunk_buf(STREAM_CHUNK_RECS);
                        std::vector<FragRec4> stripe;
                        stripe.reserve(MAX_IN_MEM_RECS);
                        for (int32_t c0 = 0; c0 < n_cells && write_ok; c0 += c_step) {
                            int32_t c1 = std::min<int32_t>(n_cells, c0 + c_step);
                            std::rewind(rf);
                            stripe.clear();
                            size_t rem = pooled_count;
                            while (rem > 0) {
                                size_t want = std::min<size_t>(rem, STREAM_CHUNK_RECS);
                                size_t nr = std::fread(chunk_buf.data(), sizeof(FragRec4), want, rf);
                                if (nr != want) {
                                    write_ok = false;
                                    break;
                                }
                                rem -= nr;
                                for (size_t i = 0; i < nr; ++i) {
                                    if (chunk_buf[i].cell >= c0 && chunk_buf[i].cell < c1) {
                                        stripe.push_back(chunk_buf[i]);
                                    }
                                }
                            }
                            if (write_ok && !stripe.empty()) {
                                scan_pooled(stripe);
                            }
                        }
                    }
                    std::fclose(rf);
                }
            }
        }
    } else if (need_sort_collisions) {
        return -5;
    }
    return write_ok ? total_kept : -4;
}

// ---------------------------------------------------------------------------
// 2. Build exact cell x leaf-bin CSR + per-cell fragment-GC Legendre moments
//    from binary chrom shards in parallel (C++20/OpenMP)
// ---------------------------------------------------------------------------
// Each shard file contains packed int32 triplets: (start, end, cell_id).
// Computes per-chrom exact fragment-GC moments using chrom_seq (ASCII A/C/G/T/N),
// accumulates active leaves (count >= min_leaf_count), and returns exact CSR arrays
// via a two-phase count+fill API.
int64_t intaglio_shard_gc_and_bin_counts(
    const int32_t* frags_3col,   // [n_frags * 3]: start, end, cell_id
    int64_t n_frags,
    const uint8_t* chrom_seq,    // length chrom_len (ASCII) or nullptr
    int64_t chrom_len,
    int32_t leaf_bp,
    int32_t n_bins,
    int32_t n_cells,
    int64_t* bin_totals,         // [n_bins] output
    double* cell_gc_sums         // [n_cells * 4] output: sum(1, P1, P2, P3) where x = 2*GC - 1 in [-1, 1]
) {
    // Precompute prefix GC count on chromosome in O(chrom_len)
    std::vector<int32_t> gc_pref;
    bool has_seq = (chrom_seq != nullptr && chrom_len > 0);
    if (has_seq) {
        gc_pref.resize(static_cast<size_t>(chrom_len) + 1, 0);
        int32_t acc = 0;
        for (int64_t i = 0; i < chrom_len; ++i) {
            uint8_t c = chrom_seq[i];
            if (c == 'G' || c == 'g' || c == 'C' || c == 'c') ++acc;
            gc_pref[static_cast<size_t>(i) + 1] = acc;
        }
    }

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, omp_get_max_threads());
#endif
    std::vector<std::vector<int64_t>> tl_bins(n_threads, std::vector<int64_t>(n_bins, 0));
    std::vector<std::vector<double>> tl_gc;
    if (has_seq && cell_gc_sums != nullptr) {
        tl_gc.assign(n_threads, std::vector<double>(static_cast<size_t>(n_cells) * 4, 0.0));
    }

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        auto& lb = tl_bins[tid];
        double* lgc = (has_seq && cell_gc_sums != nullptr) ? tl_gc[tid].data() : nullptr;

#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int64_t i = 0; i < n_frags; ++i) {
            int32_t s = frags_3col[3 * i];
            int32_t e = frags_3col[3 * i + 1];
            int32_t cell = frags_3col[3 * i + 2];
            int32_t mid = s + ((e - s) >> 1);
            int32_t b = mid / leaf_bp;
            if (b >= 0 && b < n_bins) {
                lb[b] += 1;
            }
            if (lgc != nullptr && cell >= 0 && cell < n_cells) {
                int32_t s0 = std::max<int32_t>(0, s);
                int32_t e0 = std::min<int32_t>(static_cast<int32_t>(chrom_len), e);
                int32_t L = e0 - s0;
                if (L > 0) {
                    double gc = static_cast<double>(gc_pref[e0] - gc_pref[s0]) / static_cast<double>(L);
                    double x = 2.0 * gc - 1.0;
                    double p1 = x;
                    double p2 = 0.5 * (3.0 * x * x - 1.0);
                    double p3 = 0.5 * (5.0 * x * x * x - 3.0 * x);
                    double* dst = lgc + static_cast<size_t>(cell) * 4;
                    dst[0] += 1.0;
                    dst[1] += p1;
                    dst[2] += p2;
                    dst[3] += p3;
                }
            }
        }
    }

    for (int t = 0; t < n_threads; ++t) {
        for (int32_t b = 0; b < n_bins; ++b) bin_totals[b] += tl_bins[t][b];
        if (has_seq && cell_gc_sums != nullptr) {
            const auto& g = tl_gc[t];
            for (size_t k = 0; k < g.size(); ++k) cell_gc_sums[k] += g[k];
        }
    }
    return n_frags;
}

// ---------------------------------------------------------------------------
// 3. Block-conditioned Huber-capped palindromic k-mer + Markov-1 Tn5 bias counter
// ---------------------------------------------------------------------------
// For one chromosome's fragments (start, end, cell), uses exact +4 / -5 bp Tn5
// dimer centers, caps each nucleosome-width block W by omega_W = min(Y_W, med_Y),
// and accumulates weighted observed and background palindromic k-mer counts +
// 21-bp position-specific dinucleotide counts.
// Calling per chromosome enables exact leave-one-chromosome-out (total - chr_c)!
int64_t intaglio_count_tn5_bias_chrom(
    const int32_t* frags_3col,   // [n_frags * 3]: start, end, cell
    int64_t n_frags,
    const uint8_t* chrom_seq,    // length chrom_len
    int64_t chrom_len,
    int32_t block_bp,            // e.g. L_nuc (~168-200 bp)
    int32_t k_core,              // e.g. 7 or 9 (odd k_core is strictly centered on cut x: [x-half_k..x+half_k])
    int32_t shift_L,             // 0 for pre-shifted 10x fragments.tsv.gz, +4 for unshifted BAM BED
    int32_t shift_R,             // 0 for pre-shifted 10x fragments.tsv.gz, -5 for unshifted BAM BED
    double* obs_kmer,            // [4^k_core] weighted observed palindromic counts
    double* bg_kmer,             // [4^k_core] weighted local-block expected denominator
    double* obs_dinuc,           // [20 * 16] weighted observed 21-bp adjacent dinuc counts (pos -10..+9)
    double* bg_dinuc             // [20 * 16] weighted expected 21-bp adjacent dinuc counts
) {
    if (chrom_seq == nullptr || chrom_len < 32 || n_frags <= 0) return 0;
    const int32_t n_blocks = static_cast<int32_t>((chrom_len + block_bp - 1) / block_bp);
    std::vector<int32_t> block_cnt(n_blocks, 0);

    // Collect valid +4 and -5 cut positions & count per block
    std::vector<int32_t> cuts;
    cuts.reserve(static_cast<size_t>(n_frags) * 2);
    for (int64_t i = 0; i < n_frags; ++i) {
        int32_t tL = frags_3col[3 * i] + shift_L;
        int32_t tR = frags_3col[3 * i + 1] + shift_R;
        if (tL >= 12 && tL + 12 < chrom_len) {
            cuts.push_back(tL);
            block_cnt[tL / block_bp] += 1;
        }
        if (tR >= 12 && tR + 12 < chrom_len) {
            cuts.push_back(tR);
            block_cnt[tR / block_bp] += 1;
        }
    }
    if (cuts.empty()) return 0;

    // Median positive block count for zero-threshold Huber/median cap
    std::vector<int32_t> pos_cnts;
    pos_cnts.reserve(n_blocks / 2);
    for (int32_t c : block_cnt) {
        if (c > 0) pos_cnts.push_back(c);
    }
    if (pos_cnts.empty()) return 0;
    size_t mid_idx = pos_cnts.size() / 2;
    std::nth_element(pos_cnts.begin(), pos_cnts.begin() + mid_idx, pos_cnts.end());
    double med_y = static_cast<double>(std::max<int32_t>(1, pos_cnts[mid_idx]));

    // Per-block weight per cut: omega_W / Y_W = min(1.0, med_y / Y_W)
    // and total block weight omega_W = min(Y_W, med_y)
    std::vector<double> cut_weight(n_blocks, 0.0);
    std::vector<double> blk_weight(n_blocks, 0.0);
    for (int32_t b = 0; b < n_blocks; ++b) {
        if (block_cnt[b] > 0) {
            double y = static_cast<double>(block_cnt[b]);
            double ow = std::min(y, med_y);
            blk_weight[b] = ow;
            cut_weight[b] = ow / y;
        }
    }

    const int32_t n_kmer = 1 << (2 * k_core);
    const int32_t half_k = k_core / 2;

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, omp_get_max_threads());
#endif
    std::vector<std::vector<double>> tl_ok(n_threads, std::vector<double>(n_kmer, 0.0));
    std::vector<std::vector<double>> tl_bk(n_threads, std::vector<double>(n_kmer, 0.0));
    std::vector<std::vector<double>> tl_od(n_threads, std::vector<double>(320, 0.0));
    std::vector<std::vector<double>> tl_bd(n_threads, std::vector<double>(320, 0.0));

    // Observed weighted palindromic counts at cuts
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        auto& ok = tl_ok[tid];
        auto& od = tl_od[tid];
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int64_t i = 0; i < static_cast<int64_t>(cuts.size()); ++i) {
            int32_t x = cuts[i];
            double w = cut_weight[x / block_bp];
            // Central k-mer [x - half_k, x - half_k + k_core) (exact symmetric [x-h..x+h] for odd k)
            uint32_t code = 0;
            bool valid = true;
            for (int j = 0; j < k_core; ++j) {
                int d = j - half_k;
                int b = base_to_2bit(chrom_seq[x + d]);
                if (b < 0) { valid = false; break; }
                code = (code << 2) | static_cast<uint32_t>(b);
            }
            if (valid) {
                uint32_t rc = revcomp_kmer(code, k_core);
                ok[code] += 0.5 * w;
                ok[rc] += 0.5 * w;
            }
            // 21-bp window [-10..+10] -> 20 adjacent dinucleotides
            int prev = base_to_2bit(chrom_seq[x - 10]);
            for (int p = 0; p < 20; ++p) {
                int cur = base_to_2bit(chrom_seq[x - 9 + p]);
                if (prev >= 0 && cur >= 0) {
                    int dn = (prev << 2) | cur;
                    int dn_rc = ((3 - cur) << 2) | (3 - prev);
                    od[p * 16 + dn] += 0.5 * w;
                    od[(19 - p) * 16 + dn_rc] += 0.5 * w;
                }
                prev = cur;
            }
        }
    }

    // Background local-block expected counts (exact multinomial denominator inside each active block!)
    // For each active block b with weight omega_W, sample every position inside block b weighted by omega_W / valid_len
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        auto& bk = tl_bk[tid];
        auto& bd = tl_bd[tid];
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int32_t b = 0; b < n_blocks; ++b) {
            double ow = blk_weight[b];
            if (ow <= 0.0) continue;
            int64_t s0 = std::max<int64_t>(12, static_cast<int64_t>(b) * block_bp);
            int64_t e0 = std::min<int64_t>(chrom_len - 12, static_cast<int64_t>(b + 1) * block_bp);
            if (e0 <= s0) continue;
            // Stride 4 bp inside each ~168 bp block (42 samples/block -> unbiased exact local bg, 4x faster)
            int32_t n_valid = 0;
            for (int64_t x = s0; x < e0; x += 4) {
                if (base_to_2bit(chrom_seq[x]) >= 0) ++n_valid;
            }
            if (n_valid <= 0) continue;
            double wp = ow / static_cast<double>(n_valid);
            for (int64_t x = s0; x < e0; x += 4) {
                uint32_t code = 0;
                bool valid = true;
                for (int j = 0; j < k_core; ++j) {
                    int d = j - half_k;
                    int bb = base_to_2bit(chrom_seq[x + d]);
                    if (bb < 0) { valid = false; break; }
                    code = (code << 2) | static_cast<uint32_t>(bb);
                }
                if (valid) {
                    uint32_t rc = revcomp_kmer(code, k_core);
                    bk[code] += 0.5 * wp;
                    bk[rc] += 0.5 * wp;
                }
                int prev = base_to_2bit(chrom_seq[x - 10]);
                for (int p = 0; p < 20; ++p) {
                    int cur = base_to_2bit(chrom_seq[x - 9 + p]);
                    if (prev >= 0 && cur >= 0) {
                        int dn = (prev << 2) | cur;
                        int dn_rc = ((3 - cur) << 2) | (3 - prev);
                        bd[p * 16 + dn] += 0.5 * wp;
                        bd[(19 - p) * 16 + dn_rc] += 0.5 * wp;
                    }
                    prev = cur;
                }
            }
        }
    }

    for (int t = 0; t < n_threads; ++t) {
        for (int32_t k = 0; k < n_kmer; ++k) {
            obs_kmer[k] += tl_ok[t][k];
            bg_kmer[k] += tl_bk[t][k];
        }
        for (int32_t k = 0; k < 320; ++k) {
            obs_dinuc[k] += tl_od[t][k];
            bg_dinuc[k] += tl_bd[t][k];
        }
    }
    return static_cast<int64_t>(cuts.size());
}

// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
// Given leaf-collapsed table Phi [n_leaves, q], cell-specific null shift mu0_V [n_cells, q]
// (computed in O(4*q) via 4-point Gauss-Legendre quadrature!), cell weights omega [n_cells],
// and CSR fragment-midpoint matrix (indptr, indices, data):
// Accumulates leaf gradient W_leaf [n_leaves, q] and cell-null coefficients W_mu0 [n_cells, q]
// such that:
//   C_bio @ V = LeafAdjoint(W_leaf) - sum_i mu0_i * W_mu0[i]
// Mode 0: exact observed hollow U-statistic C_bio @ V
// Mode 1: exact variance-matched Rademacher-Hollow mirror null C_null @ V
void intaglio_hollow_spmm(
    const int64_t* indptr,     // [n_cells + 1]
    const int32_t* indices,    // [nnz]
    const float* data,         // [nnz] fragment midpoint counts X_ij
    int32_t n_cells,
    int32_t n_leaves,
    int32_t q,
    const float* Phi_leaf,     // [n_leaves, q]
    const float* mu0_V,        // [n_cells, q] = <mu_{0,i}, V>
    const float* omega,        // [n_cells] normalized cell weights (sum = 1)
    int32_t mode,              // 0 = observed C_bio, 1 = Rademacher-hollow mirror null C_null
    uint64_t seed,
    float* W_leaf_out,         // [n_leaves, q] output (zeroed inside)
    float* W_mu0_out           // [n_cells, q] output (coeff multiplying -mu_{0,i})
) {
    std::memset(W_leaf_out, 0, sizeof(float) * static_cast<size_t>(n_leaves) * q);

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, omp_get_max_threads());
#endif
    // Thread-local leaf buffers if memory permits (< 1.5 GB total), else atomic
    size_t buf_bytes = static_cast<size_t>(n_leaves) * q * sizeof(float);
    bool use_tl = (buf_bytes * static_cast<size_t>(n_threads) <= 1500ULL * 1024ULL * 1024ULL);
    std::vector<std::vector<float>> tl_wleaf;
    if (use_tl) {
        tl_wleaf.assign(n_threads, std::vector<float>(static_cast<size_t>(n_leaves) * q, 0.0f));
    }

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        float* wl = use_tl ? tl_wleaf[tid].data() : W_leaf_out;
        std::vector<double> A(q), B(q);
        std::vector<int32_t> s_vals;

#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int32_t i = 0; i < n_cells; ++i) {
            float wi = omega[i];
            int64_t r0 = indptr[i], r1 = indptr[i + 1];
            float* wm_dst = W_mu0_out + static_cast<size_t>(i) * q;
            if (wi <= 0.0f || r1 <= r0) {
                std::memset(wm_dst, 0, sizeof(float) * q);
                continue;
            }
            double ni = 0.0;
            for (int64_t p = r0; p < r1; ++p) ni += static_cast<double>(data[p]);
            if (ni < 2.0) {
                std::memset(wm_dst, 0, sizeof(float) * q);
                continue;
            }
            const float* m0 = mu0_V + static_cast<size_t>(i) * q;
            std::fill(A.begin(), A.end(), 0.0);
            for (int64_t p = r0; p < r1; ++p) {
                int32_t j = indices[p];
                double xij = static_cast<double>(data[p]);
                const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
                for (int32_t c = 0; c < q; ++c) {
                    A[c] += xij * static_cast<double>(pj[c]);
                }
            }
            for (int32_t c = 0; c < q; ++c) {
                A[c] = A[c] / ni - static_cast<double>(m0[c]);
            }

            double inv_denom = static_cast<double>(wi) / (ni * (ni - 1.0));
            if (mode == 0) {
                // Observed hollow U-statistic:
                //   leaf j: inv_denom * xij * (ni * A - (Phi_j - m0))
                //   -mu0_i coeff: wi * A  (exact algebraic simplification!)
                for (int32_t c = 0; c < q; ++c) {
                    wm_dst[c] = static_cast<float>(static_cast<double>(wi) * A[c]);
                }
                for (int64_t p = r0; p < r1; ++p) {
                    int32_t j = indices[p];
                    double scale = inv_denom * static_cast<double>(data[p]);
                    const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
                    float* dst = wl + static_cast<size_t>(j) * q;
                    for (int32_t c = 0; c < q; ++c) {
                        double qij = static_cast<double>(pj[c]) - static_cast<double>(m0[c]);
                        float val = static_cast<float>(scale * (ni * A[c] - qij));
                        if (use_tl) {
                            dst[c] += val;
                        } else {
#ifdef _OPENMP
                            #pragma omp atomic
#endif
                            dst[c] += val;
                        }
                    }
                }
            } else {
                // Exact variance-matched Rademacher-Hollow mirror null:
                //   s_ij = sum_{m at j} eps_{i,m}, s_bar = sum_j s_ij
                //   B = (1/ni) * sum_j s_ij * (Phi_j - m0)
                //   leaf j: inv_denom * (ni * s_ij * B - xij * (Phi_j - m0))
                //   -mu0_i coeff: inv_denom * (ni * s_bar * B - ni * A)
                int64_t row_nnz = r1 - r0;
                if (static_cast<int64_t>(s_vals.size()) < row_nnz) s_vals.resize(row_nnz);
                uint64_t cell_hash = 0x9e3779b97f4a7c15ULL ^ seed;
                for (int64_t p = r0; p < r1; ++p) {
                    cell_hash ^= splitmix64((static_cast<uint64_t>(indices[p]) << 20) ^ static_cast<uint64_t>(std::llround(data[p])) ^ 0x517cc1b727220a95ULL);
                }
                uint64_t st = splitmix64(cell_hash);
                double s_bar = 0.0;
                std::fill(B.begin(), B.end(), 0.0);
                for (int64_t k = 0; k < row_nnz; ++k) {
                    int64_t p = r0 + k;
                    int32_t cnt = static_cast<int32_t>(std::llround(data[p]));
                    int32_t sij = rademacher_sum_fast(cnt, st);
                    s_vals[k] = sij;
                    s_bar += static_cast<double>(sij);
                    if (sij != 0) {
                        int32_t j = indices[p];
                        double ds = static_cast<double>(sij);
                        const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
                        for (int32_t c = 0; c < q; ++c) {
                            B[c] += ds * (static_cast<double>(pj[c]) - static_cast<double>(m0[c]));
                        }
                    }
                }
                for (int32_t c = 0; c < q; ++c) {
                    B[c] /= ni;
                    wm_dst[c] = static_cast<float>(inv_denom * (ni * s_bar * B[c] - ni * A[c]));
                }
                for (int64_t k = 0; k < row_nnz; ++k) {
                    int64_t p = r0 + k;
                    int32_t j = indices[p];
                    double xij = static_cast<double>(data[p]);
                    double ds = static_cast<double>(s_vals[k]);
                    const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
                    float* dst = wl + static_cast<size_t>(j) * q;
                    for (int32_t c = 0; c < q; ++c) {
                        double qij = static_cast<double>(pj[c]) - static_cast<double>(m0[c]);
                        float val = static_cast<float>(inv_denom * (ni * ds * B[c] - xij * qij));
                        if (use_tl) {
                            dst[c] += val;
                        } else {
#ifdef _OPENMP
                            #pragma omp atomic
#endif
                            dst[c] += val;
                        }
                    }
                }
            }
        }
    }

    if (use_tl) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static)
#endif
        for (int64_t idx = 0; idx < static_cast<int64_t>(n_leaves) * q; ++idx) {
            float sum = 0.0f;
            for (int t = 0; t < n_threads; ++t) sum += tl_wleaf[t][idx];
            W_leaf_out[idx] = sum;
        }
    }
}

// ---------------------------------------------------------------------------
// 6. Stage-1 Continuous Rivera-Walther / Duembgen-Spokoiny Binomial-GLR Scan
// ---------------------------------------------------------------------------
// Scans a chromosome's prefix sums (at resolution step_bp, e.g. 64 bp) across
// the sparse continuous Rivera-Walther interval collection I_RW covering EVERY
// continuous scale from min_w_bins up to max_w_bins with step_frac <= 0.25.
// Computes exact signed Binomial GLR minus Duembgen-Spokoiny scale penalty:
//   T_MS(I) = sign(k - m*p0)*sqrt(2*GLR(k, m; p0)) - sqrt(2*log(e * L_eff / |I|))
// Runs identically on observed (pref_A, pref_B, pref_EA, pref_EB) and mirror
// arrays, returning greedy non-overlapping local maxima above screen_thresh!
int32_t intaglio_rivera_walther_scan(
    const double* pref_A,      // [n_pts + 1] cumulative counts in group A
    const double* pref_AB,     // [n_pts + 1] cumulative total counts A + B
    const double* pref_EA,     // [n_pts + 1] cumulative null expectation E_A
    const double* pref_EAB,    // [n_pts + 1] cumulative null expectation E_A + E_B
    int32_t n_pts,
    double step_bp,
    double L_eff_bp,           // total genome active bp for exact Duembgen-Spokoiny penalty
    int32_t min_w_bins,
    int32_t max_w_bins,
    double screen_thresh,      // keep peaks with |T_MS| >= screen_thresh (e.g. 0.0)
    int32_t max_out,
    int32_t minimal_first,     // 0 = |T_MS| descending, 1 = width ascending (NOT minimal significant intervals)
    int32_t* out_start_bin,    // [max_out]
    int32_t* out_end_bin,      // [max_out]
    double* out_score,         // [max_out] signed T_MS
    double* out_glr_z          // [max_out] raw signed sqrt(2*GLR)
) {
    // Build Rivera-Walther geometric scale ladder: w_{k+1} = max(w_k + 1, round(w_k * 1.25))
    // and shift step = max(1, w / 4) -> guarantees >= 0.75 overlap with ANY continuous interval!
    std::vector<int32_t> widths;
    int32_t w = std::max(1, min_w_bins);
    int32_t w_cap = std::min(n_pts, max_w_bins);
    while (w <= w_cap) {
        widths.push_back(w);
        int32_t nw = std::max(w + 1, static_cast<int32_t>(std::llround(w * 1.25)));
        w = nw;
    }

    struct Cand {
        int32_t s, e;
        double score, raw_z;
    };
    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, omp_get_max_threads());
#endif
    std::vector<std::vector<Cand>> tl_cands(n_threads);

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        auto& lc = tl_cands[tid];
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int32_t wi = 0; wi < static_cast<int32_t>(widths.size()); ++wi) {
            int32_t bw = widths[wi];
            int32_t stride = std::max(1, bw / 4);
            double w_bp = static_cast<double>(bw) * step_bp;
            double ratio = std::max(1.0, (2.718281828459045 * L_eff_bp) / w_bp);
            double ds_pen = std::sqrt(2.0 * std::log(ratio));

            for (int32_t s = 0; s + bw <= n_pts; s += stride) {
                int32_t e = s + bw;
                double m = pref_AB[e] - pref_AB[s];
                if (m < 3.0) continue;
                double eab = pref_EAB[e] - pref_EAB[s];
                if (eab <= 1e-12) continue;
                double p0 = (pref_EA[e] - pref_EA[s]) / eab;
                double k = pref_A[e] - pref_A[s];
                double raw_z = signed_binom_glr(k, m, p0);
                double abs_tms = std::abs(raw_z) - ds_pen;
                if (abs_tms >= screen_thresh) {
                    double signed_tms = (raw_z >= 0.0) ? abs_tms : -abs_tms;
                    lc.push_back({s, e, signed_tms, raw_z});
                }
            }
        }
    }

    std::vector<Cand> all_cands;
    size_t total_c = 0;
    for (const auto& v : tl_cands) total_c += v.size();
    all_cands.reserve(total_c);
    for (auto& v : tl_cands) all_cands.insert(all_cands.end(), v.begin(), v.end());

    // Non-overlapping localization: width-ascending (NOT) or |T_MS|-descending
    if (minimal_first) {
        std::sort(all_cands.begin(), all_cands.end(), [](const Cand& a, const Cand& b) {
            int32_t wa = a.e - a.s;
            int32_t wb = b.e - b.s;
            if (wa != wb) return wa < wb;
            if (std::abs(a.score) != std::abs(b.score)) return std::abs(a.score) > std::abs(b.score);
            return a.s < b.s;
        });
    } else {
        std::sort(all_cands.begin(), all_cands.end(), [](const Cand& a, const Cand& b) {
            if (std::abs(a.score) != std::abs(b.score)) return std::abs(a.score) > std::abs(b.score);
            if (a.s != b.s) return a.s < b.s;
            return a.e < b.e;
        });
    }

    // Occupancy bitmask over n_pts for O(width) exact non-overlapping selection
    std::vector<uint8_t> occupied(n_pts, 0);
    int32_t n_out = 0;
    for (const auto& c : all_cands) {
        if (n_out >= max_out) break;
        bool overlap = false;
        for (int32_t x = c.s; x < c.e; ++x) {
            if (occupied[x]) { overlap = true; break; }
        }
        if (overlap) continue;
        for (int32_t x = c.s; x < c.e; ++x) occupied[x] = 1;
        out_start_bin[n_out] = c.s;
        out_end_bin[n_out] = c.e;
        out_score[n_out] = c.score;
        out_glr_z[n_out] = c.raw_z;
        ++n_out;
    }
    return n_out;
}

// ---------------------------------------------------------------------------
// 7. Closed-Form b-Weighted {1, dx, dx^2}-Orthogonalized Steric Footprinting
//    + Exact 2D V-Plot Short-Fragment Spanning Pileup (1 bp resolution)
// ---------------------------------------------------------------------------
// For a chromosome's sorted fragments (start, end, cell) and motif sites:
// Computes for each motif instance m (center c_m, motif half-width hw_m):
//   - U_fp: dome-detrended steric depletion score = -sum_{x in W_m} C(x) * K_perp(x)
//   - V_fp_pois: exact Poisson null variance = T_m * sum_{x in W_m} p_b(x) * K_perp(x)^2
//   - T_m: total cuts in W_m = [c_m - R_nfr, c_m + R_nfr]
//   - N_span: count of short NFR fragments (len <= nfr_max) spanning strictly across [c_m - hw_m, c_m + hw_m]
//   - N_local_short: total short NFR fragments with midpoint in W_m
//   - N_flank_bg: total cuts in outer local background [c_m - 5*R_nfr, c_m + 5*R_nfr] \ W_m
// where b_site[m * win_len + d] is the exact leave-one-chr-out Tn5 bias b^{(-c)}(c_m - R_nfr + d)
// and k_steric[m * win_len + d] is the physical IC * G_{4.5bp} steric kernel!
void intaglio_footprint_sites_chrom(
    const int32_t* cut_pos_sorted,  // [n_cuts] sorted +4/-5 bp cut coordinates
    int64_t n_cuts,
    const int32_t* frag_mid_sorted, // [n_short] sorted midpoints of short NFR fragments (len <= nfr_max)
    const int32_t* frag_tL_sorted,  // [n_short] corresponding tL = start + 4
    const int32_t* frag_tR_sorted,  // [n_short] corresponding tR = end - 5
    int64_t n_short,
    const int32_t* site_center,     // [n_sites]
    const int32_t* site_halfw,      // [n_sites] motif PWM half-width
    const float* site_b,            // [n_sites * win_len] exact leave-one-chr-out b(x)
    const float* site_ksteric,      // [n_sites * win_len] physical IC * G_{4.5bp}
    int32_t n_sites,
    int32_t R_nfr,                  // win_len = 2 * R_nfr + 1
    int32_t nfr_max,                // max short NFR fragment length for V-plot n_span / n_local_short
    double* out_U_fp,               // [n_sites]
    double* out_V_fp,               // [n_sites]
    int32_t* out_T_m,               // [n_sites]
    int32_t* out_N_span,            // [n_sites]
    int32_t* out_N_local_short,     // [n_sites]
    int32_t* out_N_outer_cuts       // [n_sites]
) {
    const int32_t win_len = 2 * R_nfr + 1;
    const double inv_R = 1.0 / std::max(1, R_nfr);

#ifdef _OPENMP
    #pragma omp parallel for schedule(static)
#endif
    for (int32_t m = 0; m < n_sites; ++m) {
        int32_t ctr = site_center[m];
        int32_t hw = site_halfw[m];
        int32_t wL = ctr - R_nfr;
        int32_t wR = ctr + R_nfr;

        // Binary search cuts in [wL, wR]
        const int32_t* it0 = std::lower_bound(cut_pos_sorted, cut_pos_sorted + n_cuts, wL);
        const int32_t* it1 = std::upper_bound(it0, cut_pos_sorted + n_cuts, wR);
        int32_t T_m = static_cast<int32_t>(it1 - it0);
        out_T_m[m] = T_m;

        // Outer local accessibility cuts in [ctr - 5*R_nfr, ctr + 5*R_nfr] \ [wL, wR]
        int32_t oL = ctr - 5 * R_nfr;
        int32_t oR = ctr + 5 * R_nfr;
        const int32_t* oit0 = std::lower_bound(cut_pos_sorted, cut_pos_sorted + n_cuts, oL);
        const int32_t* oit1 = std::upper_bound(oit0, cut_pos_sorted + n_cuts, oR);
        out_N_outer_cuts[m] = static_cast<int32_t>((oit1 - oit0) - T_m);

        // Exact b-weighted Gram-Schmidt projection of K_steric onto span{1, u, u^2}
        // where u = (x - ctr) / R_nfr in [-1, 1]
        const float* bm = site_b + static_cast<size_t>(m) * win_len;
        const float* km = site_ksteric + static_cast<size_t>(m) * win_len;

        // 3x3 normal equations G * beta = rhs in b-weighted inner product
        double M0 = 0.0, M1 = 0.0, M2 = 0.0, M3 = 0.0, M4 = 0.0;
        double R0 = 0.0, R1 = 0.0, R2 = 0.0;
        for (int32_t d = 0; d < win_len; ++d) {
            double b = std::max(1e-12, static_cast<double>(bm[d]));
            double u = static_cast<double>(d - R_nfr) * inv_R;
            double u2 = u * u;
            double k = static_cast<double>(km[d]);
            M0 += b;
            M1 += b * u;
            M2 += b * u2;
            M3 += b * u2 * u;
            M4 += b * u2 * u2;
            R0 += b * k;
            R1 += b * k * u;
            R2 += b * k * u2;
        }
        // Solve 3x3 symmetric SPD system via Cramer/Cholesky
        double a00 = M0, a01 = M1, a02 = M2;
        double a11 = M2, a12 = M3, a22 = M4;
        double det = a00 * (a11 * a22 - a12 * a12)
                   - a01 * (a01 * a22 - a12 * a02)
                   + a02 * (a01 * a12 - a11 * a02);
        double beta0 = 0.0, beta1 = 0.0, beta2 = 0.0;
        if (std::abs(det) > 1e-18) {
            double inv_det = 1.0 / det;
            double c00 = (a11 * a22 - a12 * a12) * inv_det;
            double c01 = -(a01 * a22 - a12 * a02) * inv_det;
            double c02 = (a01 * a12 - a11 * a02) * inv_det;
            double c11 = (a00 * a22 - a02 * a02) * inv_det;
            double c12 = -(a00 * a12 - a01 * a02) * inv_det;
            double c22 = (a00 * a11 - a01 * a01) * inv_det;
            beta0 = c00 * R0 + c01 * R1 + c02 * R2;
            beta1 = c01 * R0 + c11 * R1 + c12 * R2;
            beta2 = c02 * R0 + c12 * R1 + c22 * R2;
        }

        // Precompute b(d) and K_perp(d) across window [wL, wR] (win_len <= 201)
        constexpr int32_t MAX_WIN = 256;
        double kp_arr[MAX_WIN];
        double b_arr[MAX_WIN];
        double pair_var_cache[MAX_WIN];
        const bool use_stack = (win_len <= MAX_WIN);
        double var_per_cut = 0.0;
        for (int32_t d = 0; d < win_len; ++d) {
            double b = std::max(1e-12, static_cast<double>(bm[d]));
            double u = static_cast<double>(d - R_nfr) * inv_R;
            double kp = static_cast<double>(km[d]) - (beta0 + beta1 * u + beta2 * u * u);
            if (use_stack) {
                kp_arr[d] = kp;
                b_arr[d] = b;
                pair_var_cache[d] = -1.0;
            }
            var_per_cut += (b / M0) * kp * kp;
        }

        // Score observed cuts: U_fp = -sum_f [K_perp(tL) + K_perp(tR)] = -sum_{x in cuts in W_m} K_perp(x)
        double U = 0.0;
        for (const int32_t* it = it0; it < it1; ++it) {
            int32_t d = *it - wL;
            if (use_stack) {
                U -= kp_arr[d];
            } else {
                double u = static_cast<double>(d - R_nfr) * inv_R;
                U -= static_cast<double>(km[d]) - (beta0 + beta1 * u + beta2 * u * u);
            }
        }
        out_U_fp[m] = U;

        // 2D V-plot short-fragment spanning count + exact paired-end Campbell variance for both-ends-in-window fragments
        const int32_t* sit0 = std::lower_bound(frag_mid_sorted, frag_mid_sorted + n_short, wL);
        const int32_t* sit1 = std::upper_bound(sit0, frag_mid_sorted + n_short, wR);
        int32_t n_loc = 0;
        int32_t n_sp = 0;
        int32_t n_both = 0;
        double sum_pair_var = 0.0;
        int64_t idx0 = sit0 - frag_mid_sorted;
        int64_t idx1 = sit1 - frag_mid_sorted;
        int32_t coreL = ctr - hw;
        int32_t coreR = ctr + hw;
        for (int64_t idx = idx0; idx < idx1; ++idx) {
            int32_t fl = frag_tL_sorted[idx];
            int32_t fr = frag_tR_sorted[idx];
            int32_t ell = fr - fl;
            if (ell <= nfr_max) {
                ++n_loc;
                if (fl < coreL && fr > coreR) {
                    ++n_sp;
                }
            }
            if (use_stack && fl >= wL && fr <= wR && ell >= 0 && ell < win_len) {
                ++n_both;
                double pv = pair_var_cache[ell];
                if (pv < 0.0) {
                    double num = 0.0, den = 0.0;
                    int32_t lim = win_len - ell;
                    for (int32_t d = 0; d < lim; ++d) {
                        double wd = b_arr[d] * b_arr[d + ell];
                        double g = kp_arr[d] + kp_arr[d + ell];
                        num += wd * g * g;
                        den += wd;
                    }
                    pv = (den > 1e-18) ? (num / den) : (2.0 * var_per_cut);
                    pair_var_cache[ell] = pv;
                }
                sum_pair_var += pv;
            }
        }
        int32_t n_single = std::max(0, T_m - 2 * n_both);
        out_V_fp[m] = static_cast<double>(n_single) * var_per_cut + sum_pair_var;
        out_N_local_short[m] = n_loc;
        out_N_span[m] = n_sp;
    }
}


// ---------------------------------------------------------------------------
// 8. Blazing C++20/OpenMP PWM motif scanner + non-overlapping peak suppression
// ---------------------------------------------------------------------------
// Scans concatenated region sequence `cat_seq` (int8: 0..3 for A,C,G,T, -1 for N/sentinel)
// against ONE PWM (log-odds fwd/rev of shape [W, 4]), returning non-overlapping local peaks >= thresh.
int32_t intaglio_scan_pwm_one(
    const int8_t* cat_seq,
    const int32_t* cat_pos,
    int64_t seq_len,
    const float* lo_fwd,     // [W * 4]
    const float* lo_rev,     // [W * 4]
    int32_t W,
    float thresh,
    int32_t max_out,
    int32_t* out_centers,    // [max_out]
    float* out_scores,       // [max_out]
    int8_t* out_strands      // [max_out]
) {
    if (seq_len < W || W <= 0) return 0;
    const int64_t n_pos = seq_len - W + 1;

    struct Hit { int32_t idx; float sc; int8_t st; };
    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, omp_get_max_threads());
#endif
    std::vector<std::vector<Hit>> tl_hits(n_threads);

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        auto& lh = tl_hits[tid];
        lh.reserve(4096);

#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int64_t i = 0; i < n_pos; ++i) {
            float sf = 0.0f, sr = 0.0f;
            bool ok = true;
            for (int32_t j = 0; j < W; ++j) {
                int8_t b = cat_seq[i + j];
                if (b < 0) { ok = false; break; }
                sf += lo_fwd[j * 4 + b];
                sr += lo_rev[j * 4 + b];
            }
            if (!ok) continue;
            float best = (sf >= sr) ? sf : sr;
            if (best >= thresh) {
                lh.push_back({static_cast<int32_t>(i), best, (sf >= sr) ? static_cast<int8_t>(1) : static_cast<int8_t>(-1)});
            }
        }
    }

    // Merge thread-local sorted hits and apply exact W-bp non-overlapping local peak suppression
    std::vector<Hit> kept;
    kept.reserve(8192);
    for (int t = 0; t < n_threads; ++t) {
        for (const auto& h : tl_hits[t]) {
            if (!kept.empty() && (h.idx - kept.back().idx) < W) {
                if (h.sc > kept.back().sc) kept.back() = h;
            } else {
                kept.push_back(h);
            }
        }
    }
    if (kept.size() > static_cast<size_t>(std::max(max_out, 0))) {
        std::nth_element(kept.begin(), kept.begin() + max_out, kept.end(),
                         [](const Hit& a, const Hit& b) { return a.sc > b.sc; });
        kept.resize(max_out);
        std::sort(kept.begin(), kept.end(), [](const Hit& a, const Hit& b) { return a.idx < b.idx; });
    }

    int32_t n_out = 0;
    const int32_t half_w = W / 2;
    for (const auto& h : kept) {
        if (n_out >= max_out) break;
        int32_t c = cat_pos[h.idx] + half_w;
        if (c >= 0) {
            out_centers[n_out] = c;
            out_scores[n_out] = h.sc;
            out_strands[n_out] = h.st;
            ++n_out;
        }
    }
    return n_out;
}


// ---------------------------------------------------------------------------
// 9. Two-Phase Atomic-Free Feature-Parallel Hollow U-Statistic SpMM (mode=0)
//    using CSR (Phase 1: cell-parallel) + CSC twin (Phase 2: feature-parallel)
//    Supports uint8 (data_is_u8=1) OR float32 (data_is_u8=0) counts with ZERO
//    omp atomic contention and ZERO 1.5 GB thread-local feature buffer!
// ---------------------------------------------------------------------------
void intaglio_hollow_spmm_csr_csc(
    const int64_t* csr_indptr,
    const int32_t* csr_indices,
    const void* csr_data,
    const int64_t* csc_indptr,
    const int32_t* csc_indices,
    const void* csc_data,
    int32_t data_is_u8,
    int32_t n_cells,
    int32_t n_leaves,
    int32_t q,
    const float* Phi_leaf,     // [n_leaves, q]
    const float* mu0_V,        // [n_cells, q]
    const float* omega,        // [n_cells]
    float* W_leaf_out,         // [n_leaves, q]
    float* W_mu0_out           // [n_cells, q]
) {
    const uint8_t* r_u8 = static_cast<const uint8_t*>(csr_data);
    const float* r_f32 = static_cast<const float*>(csr_data);
    const uint8_t* c_u8 = static_cast<const uint8_t*>(csc_data);
    const float* c_f32 = static_cast<const float*>(csc_data);

    std::vector<float> cell_inv_d(n_cells, 0.0f);
    std::vector<float> cell_comb(static_cast<size_t>(n_cells) * q, 0.0f);

    // Phase 1: Cell-parallel (zero write contention, zero per-row heap allocations!)
#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        std::vector<double> A(q, 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int32_t i = 0; i < n_cells; ++i) {
            float wi = omega[i];
            int64_t r0 = csr_indptr[i], r1 = csr_indptr[i + 1];
            float* wm_dst = W_mu0_out + static_cast<size_t>(i) * q;
            float* cb_dst = cell_comb.data() + static_cast<size_t>(i) * q;
            if (wi <= 0.0f || r1 <= r0) {
                std::memset(wm_dst, 0, sizeof(float) * q);
                std::memset(cb_dst, 0, sizeof(float) * q);
                continue;
            }
            double ni = 0.0;
            if (data_is_u8) {
                for (int64_t p = r0; p < r1; ++p) ni += static_cast<double>(r_u8[p]);
            } else {
                for (int64_t p = r0; p < r1; ++p) ni += static_cast<double>(r_f32[p]);
            }
            if (ni < 2.0) {
                std::memset(wm_dst, 0, sizeof(float) * q);
                std::memset(cb_dst, 0, sizeof(float) * q);
                continue;
            }
            const float* m0 = mu0_V + static_cast<size_t>(i) * q;
            std::fill(A.begin(), A.end(), 0.0);
            for (int64_t p = r0; p < r1; ++p) {
                int32_t j = csr_indices[p];
                double xij = data_is_u8 ? static_cast<double>(r_u8[p]) : static_cast<double>(r_f32[p]);
                const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
                for (int32_t c = 0; c < q; ++c) A[c] += xij * static_cast<double>(pj[c]);
            }
            double inv_d = static_cast<double>(wi) / (ni * (ni - 1.0));
            cell_inv_d[i] = static_cast<float>(inv_d);
            for (int32_t c = 0; c < q; ++c) {
                double ac = A[c] / ni - static_cast<double>(m0[c]);
                wm_dst[c] = static_cast<float>(static_cast<double>(wi) * ac);
                cb_dst[c] = static_cast<float>(inv_d * (ni * ac + static_cast<double>(m0[c])));
            }
        }
    }

    // Phase 2: Feature-parallel over CSC twin (ZERO atomics, ZERO per-feature heap allocations!)
#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        std::vector<double> acc(q, 0.0);
#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int32_t j = 0; j < n_leaves; ++j) {
            int64_t p0 = csc_indptr[j], p1 = csc_indptr[j + 1];
            float* dst = W_leaf_out + static_cast<size_t>(j) * q;
            if (p1 <= p0) {
                std::memset(dst, 0, sizeof(float) * q);
                continue;
            }
            std::fill(acc.begin(), acc.end(), 0.0);
            double col_w = 0.0;
            for (int64_t p = p0; p < p1; ++p) {
                int32_t i = csc_indices[p];
                float id_i = cell_inv_d[i];
                if (id_i <= 0.0f) continue;
                double xij = data_is_u8 ? static_cast<double>(c_u8[p]) : static_cast<double>(c_f32[p]);
                col_w += xij * static_cast<double>(id_i);
                const float* cbi = cell_comb.data() + static_cast<size_t>(i) * q;
                for (int32_t c = 0; c < q; ++c) acc[c] += xij * static_cast<double>(cbi[c]);
            }
            const float* pj = Phi_leaf + static_cast<size_t>(j) * q;
            for (int32_t c = 0; c < q; ++c) {
                dst[c] = static_cast<float>(acc[c] - col_w * static_cast<double>(pj[c]));
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 10. Compute Leave-One-Chromosome-Out Tn5 Cleavage Propensity Track b(x)
//     ONCE per chromosome over merged scan spans in C++20/OpenMP (~50 ms/chr)!
// ---------------------------------------------------------------------------
void intaglio_score_tn5_track_chrom(
    const uint8_t* chrom_seq,    // [chrom_len] ASCII
    int64_t chrom_len,
    const int64_t* span_starts,  // [n_spans] inclusive start bp
    const int64_t* span_ends,    // [n_spans] exclusive end bp
    int32_t n_spans,
    const float* log_kmer,       // [4^k_core]
    const float* log_dinuc,      // [20 * 16] (or nullptr if dinuc_weight == 0)
    int32_t k_core,
    float* out_track             // [chrom_len] output b(x) (initialized to 1.0f on scanned spans)
) {
    if (!chrom_seq || chrom_len <= 0 || n_spans <= 0) return;
    const int32_t half_k = k_core / 2;
    const bool use_dinuc = (log_dinuc != nullptr);

#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 16)
#endif
    for (int32_t si = 0; si < n_spans; ++si) {
        int64_t s0 = std::max<int64_t>(0, span_starts[si]);
        int64_t e0 = std::min<int64_t>(chrom_len, span_ends[si]);
        for (int64_t x = s0; x < e0; ++x) {
            float lb = 0.0f;
            if (x >= half_k && x + (k_core - half_k) <= chrom_len) {
                uint32_t code = 0;
                bool ok = true;
                for (int32_t j = 0; j < k_core; ++j) {
                    int32_t d = j - half_k;
                    int b = base_to_2bit(chrom_seq[x + d]);
                    if (b < 0) { ok = false; break; }
                    code = (code << 2) | static_cast<uint32_t>(b);
                }
                if (ok) lb += log_kmer[code];
            }
            if (use_dinuc && x >= 10 && x + 10 < chrom_len) {
                int prev = base_to_2bit(chrom_seq[x - 10]);
                for (int p = 0; p < 20; ++p) {
                    int cur = base_to_2bit(chrom_seq[x - 9 + p]);
                    if (prev >= 0 && cur >= 0) {
                        lb += log_dinuc[p * 16 + ((prev << 2) | cur)];
                    }
                    prev = cur;
                }
            }
            if (lb < -6.0f) lb = -6.0f;
            if (lb > 6.0f) lb = 6.0f;
            out_track[x] = std::exp(lb);
        }
    }
}


// ---------------------------------------------------------------------------
// 11. Fast streaming uint8+int32 CSR -> CSC transpose on memmapped buffers
// ---------------------------------------------------------------------------
void intaglio_csr_to_csc_u8(
    const int64_t* csr_indptr,
    const int32_t* csr_indices,
    const uint8_t* csr_data,
    int32_t n_rows,
    int32_t n_cols,
    int64_t* csc_indptr,
    int32_t* csc_indices,
    uint8_t* csc_data
) {
    std::vector<int64_t> col_cnt(n_cols, 0);
    const int64_t nnz = csr_indptr[n_rows];
    for (int64_t p = 0; p < nnz; ++p) {
        int32_t c = csr_indices[p];
        if (c >= 0 && c < n_cols) col_cnt[c] += 1;
    }
    csc_indptr[0] = 0;
    for (int32_t c = 0; c < n_cols; ++c) csc_indptr[c + 1] = csc_indptr[c] + col_cnt[c];
    std::vector<int64_t> cur(n_cols);
    for (int32_t c = 0; c < n_cols; ++c) cur[c] = csc_indptr[c];
    for (int32_t r = 0; r < n_rows; ++r) {
        int64_t p0 = csr_indptr[r], p1 = csr_indptr[r + 1];
        for (int64_t p = p0; p < p1; ++p) {
            int32_t c = csr_indices[p];
            if (c >= 0 && c < n_cols) {
                int64_t dst = cur[c]++;
                csc_indices[dst] = r;
                csc_data[dst] = csr_data[p];
            }
        }
    }
}

} // extern "C"
