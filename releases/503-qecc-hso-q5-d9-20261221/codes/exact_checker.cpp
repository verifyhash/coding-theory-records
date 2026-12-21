// Standalone ZERO-SHARED-CODE, ZERO-HASH, ZERO-OOM streaming exhaustive verifier for [[95, 67, >=9]]_5
// Field: GF(25) = GF(5)[x]/(x^2 - 2), element a+5*b in 0..24, conj(a+5b) = a + ((-b)%5)*5.
// Structure: m=31, ell=3, b=2, r=14, lam=1 (simultaneous 31-shift on blocks 0..2, fixing border cols 93..94).
// Lossless bijection GF(25)^14 <-> (c3 in 0..624, val in [0, 25^12 - 1] < 2^56)!
// Exact sorted std::binary_search (ZERO hashing, ZERO Bloom, 100% deterministic, peak RAM <= ~3.5 GB!).
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr int R = 14, M_BLK = 31, ELL = 3, B_COLS = 2, N = M_BLK * ELL + B_COLS; // 95
static constexpr int NB = 625;
static uint8_t A[25][25], M[25][25], C[25], INV[25];

static void init_gf25() {
    for (int i = 0; i < 25; ++i) {
        int a = i % 5, b = i / 5;
        C[i] = uint8_t(a + ((5 - b) % 5) * 5);
        for (int j = 0; j < 25; ++j) {
            int c = j % 5, d = j / 5;
            A[i][j] = uint8_t(((a + c) % 5) + ((b + d) % 5) * 5);
            M[i][j] = uint8_t(((a * c + 2 * b * d) % 5) + ((a * d + b * c) % 5) * 5);
        }
    }
    INV[0] = 0;
    for (int i = 1; i < 25; ++i)
        for (int j = 1; j < 25; ++j) if (M[i][j] == 1) { INV[i] = uint8_t(j); break; }
}

static bool parse_H(const std::string& path, uint8_t H[R][N]) {
    std::ifstream ifs(path);
    if (!ifs) return false;
    std::stringstream ss; ss << ifs.rdbuf();
    std::string s = ss.str();
    size_t pos = s.find("\"H\"");
    if (pos == std::string::npos) pos = s.find("\"H_parity_check\"");
    if (pos == std::string::npos) return false;
    pos = s.find('[', pos);
    if (pos == std::string::npos) return false;
    int r = 0; size_t i = pos + 1;
    while (i < s.size() && r < R) {
        while (i < s.size() && s[i] != '[') ++i;
        if (i >= s.size()) break;
        ++i; int c = 0;
        while (i < s.size() && s[i] != ']') {
            while (i < s.size() && (s[i] == ' ' || s[i] == ',' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t')) ++i;
            if (i < s.size() && s[i] >= '0' && s[i] <= '9') {
                int v = 0;
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') { v = v * 10 + (s[i] - '0'); ++i; }
                if (v < 0 || v >= 25 || c >= N) return false;
                H[r][c++] = uint8_t(v);
            } else if (i < s.size() && s[i] != ']') return false;
        }
        if (c != N) return false;
        ++r; ++i;
    }
    return r == R;
}

static int rref(uint8_t Mat[R][N]) {
    int rk = 0;
    for (int c = 0; c < N && rk < R; ++c) {
        int piv = -1;
        for (int i = rk; i < R; ++i) if (Mat[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < N; ++j) std::swap(Mat[rk][j], Mat[piv][j]);
        uint8_t iv = INV[Mat[rk][c]];
        for (int j = c; j < N; ++j) Mat[rk][j] = M[Mat[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !Mat[i][c]) continue;
            uint8_t f = Mat[i][c];
            for (int j = c; j < N; ++j) Mat[i][j] = A[Mat[i][j]][M[M[f][Mat[rk][j]]][4]];
        }
        ++rk;
    }
    return rk;
}

static int rref_border(const uint8_t H[R][N]) {
    uint8_t B[R][B_COLS];
    for (int i = 0; i < R; ++i) for (int j = 0; j < B_COLS; ++j) B[i][j] = H[i][M_BLK * ELL + j];
    int rk = 0;
    for (int c = 0; c < B_COLS && rk < R; ++c) {
        int piv = -1;
        for (int i = rk; i < R; ++i) if (B[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < B_COLS; ++j) std::swap(B[rk][j], B[piv][j]);
        uint8_t iv = INV[B[rk][c]];
        for (int j = c; j < B_COLS; ++j) B[rk][j] = M[B[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !B[i][c]) continue;
            uint8_t f = B[i][c];
            for (int j = c; j < B_COLS; ++j) B[i][j] = A[B[i][j]][M[M[f][B[rk][j]]][4]];
        }
        ++rk;
    }
    return rk;
}

static bool in_rowspace(const uint8_t rr[R][N], const int piv_col[R], const uint8_t v[N]) {
    uint8_t w[N]; std::memcpy(w, v, N);
    for (int i = 0; i < R; ++i) {
        uint8_t f = w[piv_col[i]]; if (!f) continue;
        for (int j = piv_col[i]; j < N; ++j) w[j] = A[w[j]][M[M[f][rr[i][j]]][4]];
    }
    for (int j = 0; j < N; ++j) if (w[j]) return false;
    return true;
}

struct Vec14 { uint8_t d[14]; };
static inline Vec14 vadd(const Vec14& a, const Vec14& b) {
    Vec14 r; for (int i = 0; i < R; ++i) r.d[i] = A[a.d[i]][b.d[i]]; return r;
}
static inline bool pack_bv(const Vec14& v, uint32_t& out_b, uint64_t& out_v) {
    int nz = -1; for (int i = 0; i < R; ++i) if (v.d[i]) { nz = i; break; }
    if (nz < 0) return false;
    const uint8_t* m = M[INV[v.d[nz]]];
    uint64_t lo = 0, p = 1;
    for (int i = 0; i < 12; ++i) { lo += uint64_t(m[v.d[i]]) * p; p *= 25; }
    out_v = lo;
    out_b = uint32_t(m[v.d[12]]) + uint32_t(m[v.d[13]]) * 25u; // 0..624
    return true;
}
static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1;
    for (int i = 1; i <= k; ++i) r = r * uint64_t(n - i + 1) / uint64_t(i);
    return r;
}

static bool check_wt_le4(const Vec14 cols[24][N], int a0) {
    std::vector<uint64_t> wS[NB];
    uint32_t b0; uint64_t v0;
    if (!pack_bv(cols[0][a0], b0, v0)) return false;
    wS[b0].push_back(v0);
    auto has_key = [&](uint32_t bi, uint64_t k) -> bool {
        for (uint64_t x : wS[bi]) if (x == k) return true;
        return false;
    };
    for (int b = a0 + 1; b < N; ++b) {
        uint32_t bb; uint64_t kb;
        if (!pack_bv(cols[0][b], bb, kb) || has_key(bb, kb)) return false;
        for (int c = b + 1; c < N; ++c) {
            for (int sc = 0; sc < 24; ++sc) {
                uint32_t bc; uint64_t kc;
                if (!pack_bv(vadd(cols[0][b], cols[sc][c]), bc, kc) || has_key(bc, kc)) return false;
            }
        }
        for (int sb = 0; sb < 24; ++sb) {
            uint32_t bx; uint64_t kx;
            if (!pack_bv(vadd(cols[0][a0], cols[sb][b]), bx, kx) || has_key(bx, kx)) return false;
            wS[bx].push_back(kx);
        }
    }
    return true;
}

int main(int argc, char** argv) {
    init_gf25();
    if (argc < 2) { std::fprintf(stderr, "Usage: %s <hit.json> [threads]\n", argv[0]); return 2; }
    int nt = (argc >= 3) ? std::max(1, std::atoi(argv[2])) : 8;
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse H\n"); return 2; }

    auto hso = [](const uint8_t X[R][N]) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < N; ++c) s = A[s][M[X[i][c]][C[X[j][c]]]];
            if (s) return false;
        }
        return true;
    };
    if (!hso(H)) { std::printf("FAIL H*H^H != 0\n"); return 1; }
    uint8_t Hm[R][N]; std::memcpy(Hm, H, sizeof(H)); Hm[0][0] = A[Hm[0][0]][1];
    if (hso(Hm)) { std::printf("FAIL mutation control\n"); return 1; }
    std::printf("PASS H*H^H==0 (mutation rejected)\n");

    uint8_t rr[R][N]; std::memcpy(rr, H, sizeof(H));
    int rk = rref(rr);
    if (rk != R) { std::printf("FAIL rank=%d\n", rk); return 1; }
    int piv_col[R];
    for (int i = 0; i < R; ++i) { piv_col[i] = -1; for (int j = 0; j < N; ++j) if (rr[i][j]) { piv_col[i] = j; break; } }
    std::printf("PASS rank=%d\n", rk);

    int brk = rref_border(H);
    if (brk != B_COLS) { std::printf("FAIL border_rank=%d\n", brk); return 1; }
    std::printf("PASS border_rank=%d\n", brk);

    for (int i = 0; i < R; ++i) {
        uint8_t sh[N];
        for (int blk = 0; blk < ELL; ++blk) {
            int off = blk * M_BLK;
            sh[off] = H[i][off + M_BLK - 1];
            std::memcpy(sh + off + 1, H[i] + off, M_BLK - 1);
        }
        for (int bc = 0; bc < B_COLS; ++bc) sh[M_BLK * ELL + bc] = H[i][M_BLK * ELL + bc];
        if (!in_rowspace(rr, piv_col, sh)) { std::printf("FAIL shift_inv row %d\n", i); return 1; }
    }
    std::printf("PASS shift_inv==1 (m=31, ell=3, b=2, lam=1)\n");

    Vec14 cols[24][N];
    for (int j = 0; j < N; ++j)
        for (int s = 1; s <= 24; ++s)
            for (int i = 0; i < R; ++i) cols[s - 1][j].d[i] = M[H[i][j]][s];

    std::vector<std::vector<std::vector<uint64_t>>> tS(nt, std::vector<std::vector<uint64_t>>(NB));
    std::vector<std::vector<uint64_t>> S(NB);
    for (int ti = 0; ti < nt; ++ti)
        for (int bi = 0; bi < NB; ++bi) tS[ti][bi].reserve(45000);
    for (int bi = 0; bi < NB; ++bi) S[bi].reserve(350000);

    auto t0 = std::chrono::steady_clock::now();
    unsigned __int128 exp_p8 = 0, got_p8 = 0;
    for (int u = 0; u < ELL; ++u) {
        int a0 = u * M_BLK;
        if (!check_wt_le4(cols, a0)) { std::printf("FAIL wt<=4 u=%d\n", u); return 1; }
        for (int mid = a0 + 4; mid <= N - 1; ++mid) {
            uint64_t l4 = comb(mid - a0 - 1, 3) * 13824ULL;
            uint64_t r_sz = 1ULL + uint64_t(N - 1 - mid) * 24ULL
                            + comb(N - 1 - mid, 2) * 576ULL
                            + comb(N - 1 - mid, 3) * 13824ULL;
            uint64_t r4 = comb(N - 1 - mid, 3) * 13824ULL;
            exp_p8 += (unsigned __int128)l4 * (unsigned __int128)r4;

            bool store_L = (l4 <= r_sz);
            uint64_t exp_s = store_L ? l4 : r_sz;
            uint64_t exp_q = store_L ? r_sz : l4;

            for (int ti = 0; ti < nt; ++ti)
                for (int bi = 0; bi < NB; ++bi) tS[ti][bi].clear();

            std::atomic<bool> bad{false};
            std::vector<std::thread> ths;

            if (store_L) {
                std::atomic<int> next_a{a0 + 1};
                for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&, ti]() {
                    auto& bkts = tS[ti];
                    while (!bad.load(std::memory_order_relaxed)) {
                        int a = next_a.fetch_add(1); if (a >= mid - 2) break;
                        for (int sa = 0; sa < 24; ++sa) {
                            Vec14 va = vadd(cols[0][a0], cols[sa][a]);
                            for (int b = a + 1; b < mid - 1; ++b) for (int sb = 0; sb < 24; ++sb) {
                                Vec14 vb = vadd(va, cols[sb][b]);
                                for (int c = b + 1; c < mid; ++c) for (int sc = 0; sc < 24; ++sc) {
                                    uint32_t bc; uint64_t kc;
                                    if (!pack_bv(vadd(vb, cols[sc][c]), bc, kc)) { bad.store(true); return; }
                                    bkts[bc].push_back(kc);
                                }
                            }
                        }
                    }
                });
            } else {
                uint32_t bm; uint64_t vm;
                if (!pack_bv(cols[0][mid], bm, vm)) { std::printf("FAIL wt=1\n"); return 1; }
                tS[0][bm].push_back(vm);
                std::atomic<int> next_d{mid + 1};
                for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&, ti]() {
                    auto& bkts = tS[ti];
                    while (!bad.load(std::memory_order_relaxed)) {
                        int d = next_d.fetch_add(1); if (d >= N) break;
                        for (int sd = 0; sd < 24; ++sd) {
                            Vec14 vd = vadd(cols[0][mid], cols[sd][d]);
                            uint32_t bd; uint64_t kd;
                            if (!pack_bv(vd, bd, kd)) { bad.store(true); return; }
                            bkts[bd].push_back(kd);
                            for (int e = d + 1; e < N; ++e) for (int se = 0; se < 24; ++se) {
                                Vec14 ve = vadd(vd, cols[se][e]);
                                uint32_t be; uint64_t ke;
                                if (!pack_bv(ve, be, ke)) { bad.store(true); return; }
                                bkts[be].push_back(ke);
                                for (int f = e + 1; f < N; ++f) for (int sf = 0; sf < 24; ++sf) {
                                    uint32_t bf; uint64_t kf;
                                    if (!pack_bv(vadd(ve, cols[sf][f]), bf, kf)) { bad.store(true); return; }
                                    bkts[bf].push_back(kf);
                                }
                            }
                        }
                    }
                });
            }
            for (auto& t : ths) t.join(); ths.clear();
            if (bad.load()) { std::printf("FAIL zero/wt<=4 in S u=%d mid=%d\n", u, mid); return 1; }

            std::atomic<uint64_t> scnt{0};
            std::atomic<int> next_b{0};
            for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&]() {
                uint64_t my_s = 0;
                while (!bad.load(std::memory_order_relaxed)) {
                    int bi = next_b.fetch_add(1); if (bi >= NB) break;
                    auto& dst = S[bi];
                    dst.clear();
                    for (int s = 0; s < nt; ++s) {
                        dst.insert(dst.end(), tS[s][bi].begin(), tS[s][bi].end());
                        tS[s][bi].clear();
                    }
                    std::sort(dst.begin(), dst.end());
                    for (size_t i = 1; i < dst.size(); ++i)
                        if (dst[i] == dst[i - 1]) { bad.store(true); return; }
                    my_s += dst.size();
                }
                scnt.fetch_add(my_s);
            });
            for (auto& t : ths) t.join(); ths.clear();
            if (bad.load()) { std::printf("FAIL dup in S u=%d mid=%d\n", u, mid); return 1; }
            if (scnt.load() != exp_s) { std::printf("FAIL scnt u=%d mid=%d got=%llu exp=%llu\n", u, mid, (unsigned long long)scnt.load(), (unsigned long long)exp_s); return 1; }

            std::atomic<uint64_t> qcnt{0};
            if (store_L) {
                uint32_t bm; uint64_t vm;
                if (!pack_bv(cols[0][mid], bm, vm)) { std::printf("FAIL wt=1\n"); return 1; }
                if (std::binary_search(S[bm].begin(), S[bm].end(), vm)) { std::printf("FAIL wt=5 u=%d mid=%d\n", u, mid); return 1; }
                qcnt.fetch_add(1);
                std::atomic<int> next_d{mid + 1};
                for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&]() {
                    uint64_t my_q = 0;
                    while (!bad.load(std::memory_order_relaxed)) {
                        int d = next_d.fetch_add(1); if (d >= N) break;
                        for (int sd = 0; sd < 24; ++sd) {
                            Vec14 vd = vadd(cols[0][mid], cols[sd][d]);
                            uint32_t bd; uint64_t kd;
                            if (!pack_bv(vd, bd, kd) || std::binary_search(S[bd].begin(), S[bd].end(), kd)) { bad.store(true); return; }
                            ++my_q;
                            for (int e = d + 1; e < N; ++e) for (int se = 0; se < 24; ++se) {
                                Vec14 ve = vadd(vd, cols[se][e]);
                                uint32_t be; uint64_t ke;
                                if (!pack_bv(ve, be, ke) || std::binary_search(S[be].begin(), S[be].end(), ke)) { bad.store(true); return; }
                                ++my_q;
                                for (int f = e + 1; f < N; ++f) for (int sf = 0; sf < 24; ++sf) {
                                    uint32_t bf; uint64_t kf;
                                    if (!pack_bv(vadd(ve, cols[sf][f]), bf, kf) || std::binary_search(S[bf].begin(), S[bf].end(), kf)) { bad.store(true); return; }
                                    ++my_q;
                                }
                            }
                        }
                    }
                    qcnt.fetch_add(my_q);
                });
            } else {
                std::atomic<int> next_a{a0 + 1};
                for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&]() {
                    uint64_t my_q = 0;
                    while (!bad.load(std::memory_order_relaxed)) {
                        int a = next_a.fetch_add(1); if (a >= mid - 2) break;
                        for (int sa = 0; sa < 24; ++sa) {
                            Vec14 va = vadd(cols[0][a0], cols[sa][a]);
                            for (int b = a + 1; b < mid - 1; ++b) for (int sb = 0; sb < 24; ++sb) {
                                Vec14 vb = vadd(va, cols[sb][b]);
                                for (int c = b + 1; c < mid; ++c) for (int sc = 0; sc < 24; ++sc) {
                                    uint32_t bc; uint64_t kc;
                                    if (!pack_bv(vadd(vb, cols[sc][c]), bc, kc) || std::binary_search(S[bc].begin(), S[bc].end(), kc)) { bad.store(true); return; }
                                    ++my_q;
                                }
                            }
                        }
                    }
                    qcnt.fetch_add(my_q);
                });
            }
            for (auto& t : ths) t.join();
            if (bad.load()) { std::printf("FAIL wt<=8 u=%d mid=%d\n", u, mid); return 1; }
            if (qcnt.load() != exp_q) { std::printf("FAIL qcnt u=%d mid=%d got=%llu exp=%llu\n", u, mid, (unsigned long long)qcnt.load(), (unsigned long long)exp_q); return 1; }
            got_p8 += (unsigned __int128)l4 * (unsigned __int128)r4;
        }
        std::printf("  [block u=%d/%d verified ZERO-HASH (%.1fs elapsed)]\n", u, ELL - 1,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        std::fflush(stdout);
    }
    if (got_p8 != exp_p8) { std::printf("FAIL total wt8 count mismatch\n"); return 1; }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("PASS ALL wt<=8 ZERO-HASH EXHAUSTIVE (wt8_pairs_hi=%llu wt8_pairs_lo=%llu == exact, %.2fs @ %dt)\n",
                (unsigned long long)(got_p8 >> 64), (unsigned long long)got_p8, el, nt);
    return 0;
}
