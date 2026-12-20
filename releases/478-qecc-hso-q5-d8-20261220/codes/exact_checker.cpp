// Standalone ZERO-SHARED-CODE, ZERO-HASH exhaustive verifier for [[98, 74, >=8]]_5
// Field: GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in {0..24}, conj(a+5b) = a + ((-b)%5)*5.
// Architecture: m=19, ell=5, b=3, r=12 (lam=1, simultaneous 19-shift on blocks 0..4, fixing border cols 95..97).
// Checks:
//   1. H * H^H == 0 over GF(25) + mutation control
//   2. exact rank(H) == 12 over GF(25)
//   3. exact 19-shift invariance (blocks 0..4 shifted cyclically, border cols 95..97 fixed)
//   4. border cols 95..97 linearly independent (no border-only dependence!)
//   5. ZERO-HASH exhaustive wt<=7 check across u=0..4 via std::sort + 2^16-bucket binary search
//      (mathematically identical to full binary_search, 25^12 = 5.96e16 < 2^56 fits losslessly in uint64_t!)
//      with exact algebraic pair-count assertions for wt 5, 6, and 7!
//
// Compile: g++ -O3 -march=native -pthread codes/exact_checker.cpp -o exact_checker
// Usage:   exact_checker <hit.json> [threads]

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

static constexpr int R = 12, M_BLK = 19, ELL = 5, B_COLS = 3, N = M_BLK * ELL + B_COLS; // 98
static uint8_t G25_ADD[25][25], G25_MUL[25][25], G25_CONJ[25], G25_INV[25];

static void init_gf25() {
    for (int i = 0; i < 25; ++i) {
        int a = i % 5, b = i / 5;
        G25_CONJ[i] = uint8_t(a + ((5 - b) % 5) * 5);
        for (int j = 0; j < 25; ++j) {
            int c = j % 5, d = j / 5;
            G25_ADD[i][j] = uint8_t(((a + c) % 5) + ((b + d) % 5) * 5);
            G25_MUL[i][j] = uint8_t(((a * c + 2 * b * d) % 5) + ((a * d + b * c) % 5) * 5);
        }
    }
    G25_INV[0] = 0;
    for (int i = 1; i < 25; ++i)
        for (int j = 1; j < 25; ++j)
            if (G25_MUL[i][j] == 1) { G25_INV[i] = uint8_t(j); break; }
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
    int r = 0, c = 0;
    size_t i = pos + 1;
    while (i < s.size() && r < R) {
        while (i < s.size() && s[i] != '[') ++i;
        if (i >= s.size()) break;
        ++i; c = 0;
        while (i < s.size() && s[i] != ']') {
            while (i < s.size() && (s[i] == ' ' || s[i] == ',' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t')) ++i;
            if (i < s.size() && s[i] >= '0' && s[i] <= '9') {
                int val = 0;
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') { val = val * 10 + (s[i] - '0'); ++i; }
                if (val < 0 || val >= 25 || c >= N) return false;
                H[r][c++] = uint8_t(val);
            } else if (i < s.size() && s[i] != ']') return false;
        }
        if (c != N) return false;
        ++r; ++i;
    }
    return r == R;
}

static int rref(uint8_t M[R][N]) {
    int rk = 0;
    for (int c = 0; c < N && rk < R; ++c) {
        int piv = -1;
        for (int i = rk; i < R; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < N; ++j) std::swap(M[rk][j], M[piv][j]);
        uint8_t inv = G25_INV[M[rk][c]];
        for (int j = c; j < N; ++j) M[rk][j] = G25_MUL[M[rk][j]][inv];
        for (int i = 0; i < R; ++i) {
            if (i == rk) continue;
            uint8_t f = M[i][c]; if (!f) continue;
            for (int j = c; j < N; ++j) {
                uint8_t neg = G25_MUL[G25_MUL[f][M[rk][j]]][4];
                M[i][j] = G25_ADD[M[i][j]][neg];
            }
        }
        ++rk;
    }
    return rk;
}

static int rref_border(uint8_t H[R][N]) {
    uint8_t B[R][B_COLS];
    for (int i = 0; i < R; ++i)
        for (int j = 0; j < B_COLS; ++j) B[i][j] = H[i][M_BLK * ELL + j];
    int rk = 0;
    for (int c = 0; c < B_COLS && rk < R; ++c) {
        int piv = -1;
        for (int i = rk; i < R; ++i) if (B[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < B_COLS; ++j) std::swap(B[rk][j], B[piv][j]);
        uint8_t inv = G25_INV[B[rk][c]];
        for (int j = c; j < B_COLS; ++j) B[rk][j] = G25_MUL[B[rk][j]][inv];
        for (int i = 0; i < R; ++i) {
            if (i == rk) continue;
            uint8_t f = B[i][c]; if (!f) continue;
            for (int j = c; j < B_COLS; ++j) {
                uint8_t neg = G25_MUL[G25_MUL[f][B[rk][j]]][4];
                B[i][j] = G25_ADD[B[i][j]][neg];
            }
        }
        ++rk;
    }
    return rk;
}

static bool in_rowspace(const uint8_t rr[R][N], const int piv_col[R], const uint8_t v[N]) {
    uint8_t w[N]; std::memcpy(w, v, N);
    for (int i = 0; i < R; ++i) {
        uint8_t f = w[piv_col[i]];
        if (!f) continue;
        for (int j = piv_col[i]; j < N; ++j) {
            uint8_t neg = G25_MUL[G25_MUL[f][rr[i][j]]][4];
            w[j] = G25_ADD[w[j]][neg];
        }
    }
    for (int j = 0; j < N; ++j) if (w[j]) return false;
    return true;
}

struct alignas(16) Vec12 { uint8_t d[16]; };
static inline Vec12 vadd(const Vec12& a, const Vec12& b) {
    Vec12 r;
    for (int i = 0; i < 12; ++i) r.d[i] = G25_ADD[a.d[i]][b.d[i]];
    return r;
}
static inline uint64_t pack56(const Vec12& v) {
    int nz = -1;
    for (int i = 0; i < 12; ++i) if (v.d[i]) { nz = i; break; }
    if (nz < 0) return 0;
    uint8_t inv = G25_INV[v.d[nz]];
    const uint8_t* mrow = G25_MUL[inv];
    uint64_t k = 0;
    for (int i = nz; i < 12; ++i) k = k * 25 + mrow[v.d[i]];
    return k;
}

struct SortedVec56 {
    std::vector<uint64_t> data;
    std::vector<uint32_t> off;
    SortedVec56() : off(65537, 0) {}
    void build() {
        std::sort(data.begin(), data.end());
        std::fill(off.begin(), off.end(), 0u);
        for (uint64_t x : data) ++off[uint32_t(x >> 40) + 1];
        for (int p = 1; p <= 65536; ++p) off[p] += off[p - 1];
    }
    inline bool has_dup() const {
        for (size_t i = 1; i < data.size(); ++i) if (data[i] == data[i - 1]) return true;
        return false;
    }
    inline bool contains(uint64_t k) const {
        uint32_t p = uint32_t(k >> 40);
        uint32_t lo = off[p], hi = off[p + 1];
        while (lo < hi) {
            uint32_t m = (lo + hi) >> 1;
            if (data[m] < k) lo = m + 1; else hi = m;
        }
        return lo < off[p + 1] && data[lo] == k;
    }
};

static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - i + 1) / i;
    return r;
}

int main(int argc, char** argv) {
    init_gf25();
    if (argc < 2) { std::fprintf(stderr, "Usage: %s <hit.json> [threads]\n", argv[0]); return 2; }
    int nt = (argc >= 3) ? std::max(1, std::atoi(argv[2])) : 12;
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse H from %s\n", argv[1]); return 2; }

    auto check_hso = [](const uint8_t M[R][N]) -> bool {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < N; ++c) s = G25_ADD[s][G25_MUL[M[i][c]][G25_CONJ[M[j][c]]]];
            if (s != 0) return false;
        }
        return true;
    };
    if (!check_hso(H)) { std::printf("FAIL H*H^H != 0\n"); return 1; }
    uint8_t Hm[R][N]; std::memcpy(Hm, H, sizeof(H)); Hm[0][0] = G25_ADD[Hm[0][0]][1];
    if (check_hso(Hm)) { std::printf("FAIL mutation control!\n"); return 1; }
    std::printf("PASS H*H^H==0 (mutation rejected)\n");

    uint8_t rr[R][N]; std::memcpy(rr, H, sizeof(H));
    int rk = rref(rr);
    if (rk != R) { std::printf("FAIL rank=%d\n", rk); return 1; }
    int piv_col[R];
    for (int i = 0; i < R; ++i) {
        piv_col[i] = -1;
        for (int j = 0; j < N; ++j) if (rr[i][j]) { piv_col[i] = j; break; }
    }
    std::printf("PASS rank=%d\n", rk);

    int brk = rref_border(H);
    if (brk != B_COLS) { std::printf("FAIL border rank=%d != %d\n", brk, B_COLS); return 1; }
    std::printf("PASS border_rank=%d (no border-only dependence)\n", brk);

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
    std::printf("PASS shift_inv==1 (m=19, ell=5, b=3, lam=1)\n");

    Vec12 cols[24][N];
    for (int j = 0; j < N; ++j)
        for (int s = 1; s <= 24; ++s) {
            std::memset(cols[s - 1][j].d, 0, 16);
            for (int i = 0; i < R; ++i) cols[s - 1][j].d[i] = G25_MUL[H[i][j]][s];
        }

    // wt <= 4 zero-hash exhaustive over all columns
    SortedVec56 s1, s2;
    for (int j = 0; j < N; ++j) {
        uint64_t k = pack56(cols[0][j]);
        if (!k) { std::printf("FAIL wt=1\n"); return 1; }
        s1.data.push_back(k);
    }
    s1.build();
    if (s1.has_dup()) { std::printf("FAIL wt=2\n"); return 1; }
    s2.data.reserve(N * N * 12);
    for (int a = 0; a < N; ++a)
        for (int b = a + 1; b < N; ++b)
            for (int sb = 0; sb < 24; ++sb) {
                uint64_t k = pack56(vadd(cols[0][a], cols[sb][b]));
                if (!k || s1.contains(k)) { std::printf("FAIL wt<=3\n"); return 1; }
                s2.data.push_back(k);
            }
    s2.build();
    if (s2.has_dup()) { std::printf("FAIL wt=4\n"); return 1; }
    std::printf("PASS wt<=4 ZERO-HASH (|s1|=%zu, |s2|=%zu)\n", s1.data.size(), s2.data.size());

    // wt = 5 zero-hash exhaustive across u=0..4
    uint64_t exp_p5 = 0, got_p5 = 0;
    SortedVec56 L5;
    for (int u = 0; u < ELL; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 2; mid <= N - 3; ++mid) {
            exp_p5 += uint64_t(mid - a - 1) * 24 * comb(N - 1 - mid, 2) * 576;
            L5.data.clear();
            for (int b = a + 1; b < mid; ++b) for (int sb = 0; sb < 24; ++sb) {
                uint64_t k = pack56(vadd(cols[0][a], cols[sb][b]));
                if (!k) { std::printf("FAIL wt<=2\n"); return 1; }
                L5.data.push_back(k);
            }
            L5.build();
            for (int d = mid + 1; d < N; ++d) for (int sd = 0; sd < 24; ++sd) {
                Vec12 md = vadd(cols[0][mid], cols[sd][d]);
                for (int e = d + 1; e < N; ++e) for (int se = 0; se < 24; ++se) {
                    uint64_t k = pack56(vadd(md, cols[se][e]));
                    if (!k || L5.contains(k)) { std::printf("FAIL wt=5 u=%d mid=%d\n", u, mid); return 1; }
                    got_p5 += L5.data.size();
                }
            }
        }
    }
    if (got_p5 != exp_p5) { std::printf("FAIL wt=5 count\n"); return 1; }
    std::printf("PASS wt=5 ZERO-HASH (pairs=%llu == exact)\n", (unsigned long long)got_p5);
    std::fflush(stdout);

    // wt = 6 and wt = 7 zero-hash exhaustive across u=0..4
    auto t0 = std::chrono::steady_clock::now();
    uint64_t exp_r6 = 0, exp_p7 = 0;
    std::atomic<uint64_t> got_r6{0}, got_p7{0};
    std::atomic<bool> failed{false};
    SortedVec56 L;
    L.data.reserve(3000000);
    for (int u = 0; u < ELL; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 3; mid <= N - 3; ++mid) {
            uint64_t left_sz = comb(mid - a - 1, 2) * 576;
            exp_r6 += comb(N - 1 - mid, 2) * 576;
            exp_p7 += left_sz * comb(N - 1 - mid, 3) * 13824;

            L.data.clear();
            for (int b = a + 1; b < mid; ++b) for (int sb = 0; sb < 24; ++sb) {
                Vec12 ab = vadd(cols[0][a], cols[sb][b]);
                for (int c = b + 1; c < mid; ++c) for (int sc = 0; sc < 24; ++sc) {
                    uint64_t k = pack56(vadd(ab, cols[sc][c]));
                    if (!k) { std::printf("FAIL wt<=3\n"); return 1; }
                    L.data.push_back(k);
                }
            }
            if (L.data.size() != left_sz) { std::printf("FAIL left_sz\n"); return 1; }
            L.build();
            if (L.has_dup()) { std::printf("FAIL wt<=6 dup in L u=%d mid=%d\n", u, mid); return 1; }

            std::atomic<int> next_f{mid + 1};
            std::vector<std::thread> ths;
            for (int ti = 0; ti < nt; ++ti) {
                ths.emplace_back([&]() {
                    uint64_t lr6 = 0, lp7 = 0;
                    while (!failed.load(std::memory_order_relaxed)) {
                        int f = next_f.fetch_add(1);
                        if (f >= N) break;
                        for (int sf = 0; sf < 24 && !failed.load(std::memory_order_relaxed); ++sf) {
                            Vec12 mf = vadd(cols[0][mid], cols[sf][f]);
                            for (int g = f + 1; g < N && !failed.load(std::memory_order_relaxed); ++g) {
                                for (int sg = 0; sg < 24 && !failed.load(std::memory_order_relaxed); ++sg) {
                                    Vec12 mfg = vadd(mf, cols[sg][g]);
                                    uint64_t k6 = pack56(mfg);
                                    if (!k6 || L.contains(k6)) {
                                        std::printf("FAIL wt=6 u=%d mid=%d f=%d g=%d\n", u, mid, f, g);
                                        failed.store(true); return;
                                    }
                                    ++lr6;
                                    for (int h = g + 1; h < N; ++h) {
                                        for (int sh = 0; sh < 24; ++sh) {
                                            uint64_t k7 = pack56(vadd(mfg, cols[sh][h]));
                                            if (!k7 || L.contains(k7)) {
                                                std::printf("FAIL wt=7 u=%d mid=%d f=%d g=%d h=%d\n", u, mid, f, g, h);
                                                failed.store(true); return;
                                            }
                                            ++lp7;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    got_r6 += lr6;
                    got_p7 += lp7 * left_sz;
                });
            }
            for (auto& t : ths) t.join();
            if (failed.load()) return 1;
        }
        double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("  [block u=%d/%d verified ZERO-HASH (%.1fs elapsed)]\n", u, ELL - 1, el);
        std::fflush(stdout);
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (got_r6.load() != exp_r6 || got_p7.load() != exp_p7) {
        std::printf("FAIL exact count mismatch! r6=%llu/%llu p7=%llu/%llu\n",
                    (unsigned long long)got_r6.load(), (unsigned long long)exp_r6,
                    (unsigned long long)got_p7.load(), (unsigned long long)exp_p7);
        return 1;
    }
    std::printf("PASS ALL wt<=7 ZERO-HASH EXHAUSTIVE (wt6_right=%llu wt7_pairs=%llu == exact, %.2fs @ %dt)\n",
                (unsigned long long)got_r6.load(), (unsigned long long)got_p7.load(), el, nt);
    return 0;
}
