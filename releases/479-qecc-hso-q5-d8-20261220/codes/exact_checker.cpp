// Standalone ZERO-SHARED-CODE, ZERO-HASH exhaustive verifier for [[83, 61, >=8]]_5 (+2 JUMP!)
// Field: GF(25) = GF(5)[x]/(x^2 - 2), element a + 5*b in {0..24}, conj(a+5b) = a + ((-b)%5)*5.
// Checks: H*H^H==0 (+mut), rank==11, shift_inv (m=41,ell=2,b=1,lam=1), ALL wt<=7 ZERO-HASH exhaustive!
// Compile: g++ -O3 -march=native -pthread codes/exact_checker.cpp -o exact_checker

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

static constexpr int R = 11, N = 83, M_BLK = 41;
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
        for (int j = 1; j < 25; ++j) if (G25_MUL[i][j] == 1) { G25_INV[i] = uint8_t(j); break; }
}
static bool parse_H(const std::string& path, uint8_t H[R][N]) {
    std::ifstream ifs(path); if (!ifs) return false;
    std::stringstream ss; ss << ifs.rdbuf(); std::string s = ss.str();
    size_t pos = s.find("\"H\""); if (pos == std::string::npos) pos = s.find("\"H_parity_check\""); if (pos == std::string::npos) return false;
    pos = s.find('[', pos); if (pos == std::string::npos) return false;
    int r = 0, c = 0; size_t i = pos + 1;
    while (i < s.size() && r < R) {
        while (i < s.size() && s[i] != '[') ++i;
        if (i >= s.size()) break;
        ++i; c = 0;
        while (i < s.size() && s[i] != ']') {
            while (i < s.size() && (s[i]==' '||s[i]==','||s[i]=='\n'||s[i]=='\r'||s[i]=='\t')) ++i;
            if (i < s.size() && s[i]>='0' && s[i]<='9') {
                int v = 0; while (i < s.size() && s[i]>='0' && s[i]<='9') { v = v*10 + (s[i]-'0'); ++i; }
                if (v < 0 || v >= 25 || c >= N) return false;
                H[r][c++] = uint8_t(v);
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
        int piv = -1; for (int i = rk; i < R; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < N; ++j) std::swap(M[rk][j], M[piv][j]);
        uint8_t inv = G25_INV[M[rk][c]];
        for (int j = c; j < N; ++j) M[rk][j] = G25_MUL[M[rk][j]][inv];
        for (int i = 0; i < R; ++i) {
            if (i == rk) continue; uint8_t f = M[i][c]; if (!f) continue;
            for (int j = c; j < N; ++j) M[i][j] = G25_ADD[M[i][j]][G25_MUL[G25_MUL[f][M[rk][j]]][4]];
        }
        ++rk;
    }
    return rk;
}
static bool in_rowspace(const uint8_t rr[R][N], const int piv_col[R], const uint8_t v[N]) {
    uint8_t w[N]; std::memcpy(w, v, N);
    for (int i = 0; i < R; ++i) {
        uint8_t f = w[piv_col[i]]; if (!f) continue;
        for (int j = piv_col[i]; j < N; ++j) w[j] = G25_ADD[w[j]][G25_MUL[G25_MUL[f][rr[i][j]]][4]];
    }
    for (int j = 0; j < N; ++j) if (w[j]) return false;
    return true;
}
struct Vec11 { uint8_t d[11]; };
static inline Vec11 vadd(const Vec11& a, const Vec11& b) {
    Vec11 r; for (int i = 0; i < 11; ++i) r.d[i] = G25_ADD[a.d[i]][b.d[i]]; return r;
}
// 25^11 = 2,384,185,791,015,625 < 2^52 (shift 36 -> bucket in [0, 34696] < 65536!)
static inline uint64_t pack52(const Vec11& v) {
    int nz = -1; for (int i = 0; i < 11; ++i) if (v.d[i]) { nz = i; break; }
    if (nz < 0) return 0;
    const uint8_t* m = G25_MUL[G25_INV[v.d[nz]]];
    uint64_t k = 0; for (int i = nz; i < 11; ++i) k = k * 25 + m[v.d[i]];
    return k;
}
struct SortedVec52 {
    std::vector<uint64_t> data;
    std::vector<uint32_t> off;
    SortedVec52() : off(65537, 0) {}
    void build() {
        std::sort(data.begin(), data.end());
        std::fill(off.begin(), off.end(), 0u);
        for (uint64_t x : data) ++off[uint32_t(x >> 36) + 1];
        for (int p = 1; p <= 65536; ++p) off[p] += off[p - 1];
    }
    inline bool has_dup() const {
        for (size_t i = 1; i < data.size(); ++i) if (data[i] == data[i - 1]) return true;
        return false;
    }
    inline bool contains(uint64_t k) const {
        uint32_t p = uint32_t(k >> 36);
        uint32_t lo = off[p], hi = off[p + 1];
        while (lo < hi) { uint32_t m = (lo + hi) >> 1; if (data[m] < k) lo = m + 1; else hi = m; }
        return lo < off[p + 1] && data[lo] == k;
    }
};
static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1; for (int i = 1; i <= k; ++i) r = r * (n - i + 1) / i; return r;
}
int main(int argc, char** argv) {
    init_gf25();
    if (argc < 2) return 2;
    int nt = (argc >= 3) ? std::max(1, std::atoi(argv[2])) : 12;
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse\n"); return 2; }
    auto check_hso = [](const uint8_t M[R][N]) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0; for (int c = 0; c < N; ++c) s = G25_ADD[s][G25_MUL[M[i][c]][G25_CONJ[M[j][c]]]];
            if (s) return false;
        }
        return true;
    };
    if (!check_hso(H)) { std::printf("FAIL H*H^H!=0\n"); return 1; }
    uint8_t Hm[R][N]; std::memcpy(Hm, H, sizeof(H)); Hm[0][0] = G25_ADD[Hm[0][0]][1];
    if (check_hso(Hm)) { std::printf("FAIL mut\n"); return 1; }
    std::printf("PASS H*H^H==0 (mutation rejected)\n");
    uint8_t rr[R][N]; std::memcpy(rr, H, sizeof(H));
    int rk = rref(rr); if (rk != R) { std::printf("FAIL rank=%d\n", rk); return 1; }
    int piv_col[R]; for (int i = 0; i < R; ++i) { piv_col[i] = -1; for (int j = 0; j < N; ++j) if (rr[i][j]) { piv_col[i] = j; break; } }
    std::printf("PASS rank=%d\n", rk);
    for (int i = 0; i < R; ++i) {
        uint8_t sh[N];
        for (int blk = 0; blk < 2; ++blk) {
            int off = blk * M_BLK; sh[off] = H[i][off + M_BLK - 1];
            std::memcpy(sh + off + 1, H[i] + off, M_BLK - 1);
        }
        sh[82] = H[i][82];
        if (!in_rowspace(rr, piv_col, sh)) { std::printf("FAIL shift_inv row %d\n", i); return 1; }
    }
    std::printf("PASS shift_inv==1 (m=41, ell=2, b=1, lam=1)\n");
    Vec11 cols[24][N];
    for (int j = 0; j < N; ++j) for (int s = 1; s <= 24; ++s)
        for (int i = 0; i < R; ++i) cols[s - 1][j].d[i] = G25_MUL[H[i][j]][s];
    SortedVec52 s1, s2;
    for (int j = 0; j < N; ++j) { uint64_t k = pack52(cols[0][j]); if (!k) return 1; s1.data.push_back(k); }
    s1.build(); if (s1.has_dup()) { std::printf("FAIL wt=2\n"); return 1; }
    for (int a = 0; a < N; ++a) for (int b = a+1; b < N; ++b) for (int sb = 0; sb < 24; ++sb) {
        uint64_t k = pack52(vadd(cols[0][a], cols[sb][b])); if (!k || s1.contains(k)) { std::printf("FAIL wt<=3\n"); return 1; }
        s2.data.push_back(k);
    }
    s2.build(); if (s2.has_dup()) { std::printf("FAIL wt=4\n"); return 1; }
    std::printf("PASS wt<=4 ZERO-HASH (|s1|=%zu, |s2|=%zu)\n", s1.data.size(), s2.data.size());
    uint64_t exp_p5 = 0, got_p5 = 0;
    for (int u = 0; u < 2; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 2; mid <= N - 3; ++mid) exp_p5 += uint64_t(mid - a - 1) * 24 * comb(N - 1 - mid, 2) * 576;
    }
    SortedVec52 L5;
    for (int u = 0; u < 2; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 2; mid <= N - 3; ++mid) {
            L5.data.clear();
            for (int b = a+1; b < mid; ++b) for (int sb = 0; sb < 24; ++sb) {
                uint64_t k = pack52(vadd(cols[0][a], cols[sb][b])); if (!k) return 1; L5.data.push_back(k);
            }
            L5.build();
            for (int d = mid+1; d < N; ++d) for (int sd = 0; sd < 24; ++sd) {
                Vec11 md = vadd(cols[0][mid], cols[sd][d]);
                for (int e = d+1; e < N; ++e) for (int se = 0; se < 24; ++se) {
                    uint64_t k = pack52(vadd(md, cols[se][e]));
                    if (!k || L5.contains(k)) { std::printf("FAIL wt=5\n"); return 1; }
                    got_p5 += L5.data.size();
                }
            }
        }
    }
    if (got_p5 != exp_p5) { std::printf("FAIL wt=5 count\n"); return 1; }
    std::printf("PASS wt=5 ZERO-HASH (pairs=%llu == exact)\n", (unsigned long long)got_p5);
    auto t0 = std::chrono::steady_clock::now();
    uint64_t exp_r6 = 0, exp_p7 = 0;
    std::atomic<uint64_t> got_r6{0}, got_p7{0};
    std::atomic<bool> failed{false};
    SortedVec52 L; L.data.reserve(2000000);
    for (int u = 0; u < 2; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 3; mid <= N - 3; ++mid) {
            uint64_t lsz = comb(mid - a - 1, 2) * 576;
            exp_r6 += comb(N - 1 - mid, 2) * 576;
            exp_p7 += lsz * comb(N - 1 - mid, 3) * 13824;
            L.data.clear();
            for (int b = a+1; b < mid; ++b) for (int sb = 0; sb < 24; ++sb) {
                Vec11 ab = vadd(cols[0][a], cols[sb][b]);
                for (int c = b+1; c < mid; ++c) for (int sc = 0; sc < 24; ++sc) {
                    uint64_t k = pack52(vadd(ab, cols[sc][c])); if (!k) return 1; L.data.push_back(k);
                }
            }
            L.build();
            if (L.has_dup()) { std::printf("FAIL wt<=6(L) u=%d mid=%d\n", u, mid); return 1; }
            std::atomic<int> next_f{mid + 1};
            std::vector<std::thread> ths;
            for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&]() {
                uint64_t lr6 = 0, lp7 = 0;
                while (!failed.load(std::memory_order_relaxed)) {
                    int f = next_f.fetch_add(1); if (f >= N) break;
                    for (int sf = 0; sf < 24 && !failed.load(std::memory_order_relaxed); ++sf) {
                        Vec11 mf = vadd(cols[0][mid], cols[sf][f]);
                        for (int g = f+1; g < N && !failed.load(std::memory_order_relaxed); ++g) {
                            for (int sg = 0; sg < 24 && !failed.load(std::memory_order_relaxed); ++sg) {
                                Vec11 mfg = vadd(mf, cols[sg][g]);
                                uint64_t k6 = pack52(mfg);
                                if (!k6 || L.contains(k6)) { std::printf("FAIL wt=6 u=%d mid=%d\n", u, mid); failed.store(true); return; }
                                ++lr6;
                                for (int h = g+1; h < N; ++h) for (int sh = 0; sh < 24; ++sh) {
                                    uint64_t k7 = pack52(vadd(mfg, cols[sh][h]));
                                    if (!k7 || L.contains(k7)) { std::printf("FAIL wt=7 u=%d mid=%d\n", u, mid); failed.store(true); return; }
                                    ++lp7;
                                }
                            }
                        }
                    }
                }
                got_r6 += lr6; got_p7 += lp7 * lsz;
            });
            for (auto& t : ths) t.join();
            if (failed.load()) return 1;
        }
        std::printf("  [block u=%d/1 verified ZERO-HASH (%.1fs)]\n", u,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        std::fflush(stdout);
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (got_r6.load() != exp_r6 || got_p7.load() != exp_p7) { std::printf("FAIL exact count\n"); return 1; }
    std::printf("PASS ALL wt<=7 ZERO-HASH EXHAUSTIVE (wt6_right=%llu wt7_pairs=%llu == exact, %.2fs @ %dt)\n",
                (unsigned long long)got_r6.load(), (unsigned long long)got_p7.load(), el, nt);
    return 0;
}
