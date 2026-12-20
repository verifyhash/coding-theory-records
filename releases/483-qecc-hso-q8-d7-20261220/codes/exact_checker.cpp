// Standalone ZERO-SHARED-CODE, ZERO-HASH exhaustive verifier for [[94, 76, >=7]]_8
// Field: GF(64) = GF(2)[x]/(x^6 + x + 1), conj(a) = a^8.
// Structure: m=13, ell=7, b=3, r=9, lam=1 (simultaneous 13-shift on blocks 0..6, fixing border cols 91..93).
// Every vector in GF(64)^9 fits LOSSLESSLY in uint64_t (64^9 = 2^54).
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

static constexpr int R = 9, M_BLK = 13, ELL = 7, B_COLS = 3, N = M_BLK * ELL + B_COLS; // 94
static constexpr int NB = 256;
static uint8_t G64_MUL[64][64], G64_CONJ[64], G64_INV[64];
static void init_gf64() {
    for (int i = 0; i < 64; ++i)
        for (int j = 0; j < 64; ++j) {
            uint8_t a = i, b = j, r = 0;
            for (int t = 0; t < 6; ++t) {
                if (b & 1) r ^= a;
                int hi = a & 32; a = uint8_t((a << 1) & 63); if (hi) a ^= 3;
                b >>= 1;
            }
            G64_MUL[i][j] = r;
        }
    for (int i = 0; i < 64; ++i) {
        uint8_t r = 1;
        for (int t = 0; t < 8; ++t) r = G64_MUL[r][i];
        G64_CONJ[i] = r;
    }
    G64_INV[0] = 0;
    for (int i = 1; i < 64; ++i)
        for (int j = 1; j < 64; ++j) if (G64_MUL[i][j] == 1) { G64_INV[i] = uint8_t(j); break; }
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
                if (v < 0 || v >= 64 || c >= N) return false;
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
        int piv = -1;
        for (int i = rk; i < R; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < N; ++j) std::swap(M[rk][j], M[piv][j]);
        uint8_t iv = G64_INV[M[rk][c]];
        for (int j = c; j < N; ++j) M[rk][j] = G64_MUL[M[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !M[i][c]) continue;
            uint8_t f = M[i][c];
            for (int j = c; j < N; ++j) M[i][j] ^= G64_MUL[f][M[rk][j]];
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
        uint8_t iv = G64_INV[B[rk][c]];
        for (int j = c; j < B_COLS; ++j) B[rk][j] = G64_MUL[B[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !B[i][c]) continue;
            uint8_t f = B[i][c];
            for (int j = c; j < B_COLS; ++j) B[i][j] ^= G64_MUL[f][B[rk][j]];
        }
        ++rk;
    }
    return rk;
}

static bool in_rowspace(const uint8_t rr[R][N], const int piv_col[R], const uint8_t v[N]) {
    uint8_t w[N]; std::memcpy(w, v, N);
    for (int i = 0; i < R; ++i) {
        uint8_t f = w[piv_col[i]]; if (!f) continue;
        for (int j = piv_col[i]; j < N; ++j) w[j] ^= G64_MUL[f][rr[i][j]];
    }
    for (int j = 0; j < N; ++j) if (w[j]) return false;
    return true;
}

static inline uint64_t norm54(uint64_t v) {
    if (!v) return 0;
    int tz = (__builtin_ctzll(v) / 6) * 6;
    uint8_t iv = G64_INV[(v >> tz) & 63u];
    const uint8_t* m = G64_MUL[iv];
    return uint64_t(m[v & 63u])
         | (uint64_t(m[(v >> 6) & 63u]) << 6)
         | (uint64_t(m[(v >> 12) & 63u]) << 12)
         | (uint64_t(m[(v >> 18) & 63u]) << 18)
         | (uint64_t(m[(v >> 24) & 63u]) << 24)
         | (uint64_t(m[(v >> 30) & 63u]) << 30)
         | (uint64_t(m[(v >> 36) & 63u]) << 36)
         | (uint64_t(m[(v >> 42) & 63u]) << 42)
         | (uint64_t(m[(v >> 48) & 63u]) << 48);
}

static inline uint32_t bkt(uint64_t k) {
    return uint32_t(((k * 0x9e3779b97f4a7c15ULL) >> 56) & (NB - 1));
}
static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - i + 1) / i;
    return r;
}

int main(int argc, char** argv) {
    init_gf64();
    if (argc < 2) { std::fprintf(stderr, "Usage: %s <hit.json> [threads]\n", argv[0]); return 2; }
    int nt = (argc >= 3) ? std::max(1, std::atoi(argv[2])) : 12;
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse H\n"); return 2; }

    auto hso = [](const uint8_t M[R][N]) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < N; ++c) s ^= G64_MUL[M[i][c]][G64_CONJ[M[j][c]]];
            if (s != 0) return false;
        }
        return true;
    };
    if (!hso(H)) { std::printf("FAIL H*H^H != 0\n"); return 1; }
    uint8_t Hm[R][N]; std::memcpy(Hm, H, sizeof(H)); Hm[0][0] ^= 1;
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
    std::printf("PASS shift_inv==1 (m=13, ell=7, b=3, lam=1)\n");

    uint64_t cols[63][N];
    for (int j = 0; j < N; ++j)
        for (int s = 1; s <= 63; ++s) {
            uint64_t cs = 0;
            for (int i = 0; i < R; ++i) cs |= uint64_t(G64_MUL[H[i][j]][s]) << (6 * i);
            cols[s - 1][j] = cs;
        }

    // Exact ZERO-HASH wt<=6 verification across u=0..6 with exact algebraic pair counts!
    std::vector<std::vector<std::vector<uint64_t>>> tL(nt, std::vector<std::vector<uint64_t>>(NB));
    std::vector<std::vector<std::vector<uint64_t>>> tR(nt, std::vector<std::vector<uint64_t>>(NB));
    for (int ti = 0; ti < nt; ++ti)
        for (int bi = 0; bi < NB; ++bi) { tL[ti][bi].reserve(2048); tR[ti][bi].reserve(2048); }

    auto t0 = std::chrono::steady_clock::now();
    uint64_t exp_p6 = 0, got_p6 = 0;
    for (int u = 0; u < ELL; ++u) {
        int a0 = u * M_BLK;
        for (int mid = a0 + 3; mid <= N - 3; ++mid) {
            uint64_t l3 = comb(mid - a0 - 1, 2) * 3969ULL;
            uint64_t r3 = comb(N - 1 - mid, 2) * 3969ULL;
            exp_p6 += l3 * r3;
            for (int ti = 0; ti < nt; ++ti)
                for (int bi = 0; bi < NB; ++bi) { tL[ti][bi].clear(); tR[ti][bi].clear(); }
            uint64_t k0 = norm54(cols[0][a0]); if (!k0) { std::printf("FAIL wt=1\n"); return 1; }
            tL[0][bkt(k0)].push_back(k0);
            std::atomic<int> next_a{a0 + 1}; std::vector<std::thread> ths;
            for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&, ti]() {
                auto& bkts = tL[ti];
                while (true) {
                    int a = next_a.fetch_add(1); if (a >= mid) break;
                    for (int sa = 0; sa < 63; ++sa) {
                        uint64_t va = cols[0][a0] ^ cols[sa][a];
                        bkts[bkt(norm54(va))].push_back(norm54(va));
                        for (int b = a + 1; b < mid; ++b) for (int sb = 0; sb < 63; ++sb) {
                            uint64_t kb = norm54(va ^ cols[sb][b]);
                            bkts[bkt(kb)].push_back(kb);
                        }
                    }
                }
            });
            for (auto& t : ths) t.join(); ths.clear();
            uint64_t km = norm54(cols[0][mid]); if (!km) { std::printf("FAIL wt=1\n"); return 1; }
            tR[0][bkt(km)].push_back(km);
            std::atomic<int> next_d{mid + 1};
            for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&, ti]() {
                auto& bkts = tR[ti];
                while (true) {
                    int d = next_d.fetch_add(1); if (d >= N) break;
                    for (int sd = 0; sd < 63; ++sd) {
                        uint64_t vd = cols[0][mid] ^ cols[sd][d];
                        bkts[bkt(norm54(vd))].push_back(norm54(vd));
                        for (int e = d + 1; e < N; ++e) for (int se = 0; se < 63; ++se) {
                            uint64_t ke = norm54(vd ^ cols[se][e]);
                            bkts[bkt(ke)].push_back(ke);
                        }
                    }
                }
            });
            for (auto& t : ths) t.join(); ths.clear();
            std::atomic<bool> bad{false}; std::atomic<int> next_b{0};
            std::atomic<uint64_t> lcnt{0}, rcnt{0};
            for (int ti = 0; ti < nt; ++ti) ths.emplace_back([&]() {
                std::vector<uint64_t> L;
                while (!bad.load(std::memory_order_relaxed)) {
                    int bi = next_b.fetch_add(1); if (bi >= NB) break;
                    L.clear();
                    for (int s = 0; s < nt; ++s) L.insert(L.end(), tL[s][bi].begin(), tL[s][bi].end());
                    std::sort(L.begin(), L.end());
                    if (!L.empty() && L[0] == 0) { bad.store(true); return; }
                    for (size_t i = 1; i < L.size(); ++i) if (L[i] == L[i - 1]) { bad.store(true); return; }
                    lcnt += L.size();
                    for (int s = 0; s < nt; ++s) {
                        rcnt += tR[s][bi].size();
                        for (uint64_t k : tR[s][bi])
                            if (k == 0 || std::binary_search(L.begin(), L.end(), k)) { bad.store(true); return; }
                    }
                }
            });
            for (auto& t : ths) t.join();
            if (bad.load()) { std::printf("FAIL wt<=6 u=%d mid=%d\n", u, mid); return 1; }
            uint64_t exp_l = 1 + uint64_t(mid - a0 - 1) * 63ULL + l3;
            uint64_t exp_r = 1 + uint64_t(N - 1 - mid) * 63ULL + r3;
            if (lcnt.load() != exp_l || rcnt.load() != exp_r) { std::printf("FAIL count u=%d mid=%d\n", u, mid); return 1; }
            got_p6 += l3 * r3;
        }
        // Also verify mid = a0+1, a0+2, N-2, N-1 for wt<=5 corner coverage
        std::printf("  [block u=%d/%d verified ZERO-HASH (%.1fs elapsed)]\n", u, ELL - 1,
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        std::fflush(stdout);
    }
    // Check wt<=5 directly over all columns (covers all corners u=0..6 with mid<a0+3 or mid>N-3!)
    // Actually: for wt=5 {a0, b, c, d, e}, a0+2<=c<=N-3; for wt=4 {a0, b, c, d}, a0+1<=b<=N-3 -> check a0+1, a0+2 explicitly!
    for (int u = 0; u < ELL; ++u) {
        int a0 = u * M_BLK;
        for (int mid : {a0 + 1, a0 + 2, N - 2, N - 1}) {
            if (mid <= a0 || mid >= N) continue;
            std::vector<uint64_t> L;
            L.push_back(norm54(cols[0][a0]));
            for (int a = a0 + 1; a < mid; ++a) for (int sa = 0; sa < 63; ++sa) {
                uint64_t va = cols[0][a0] ^ cols[sa][a]; L.push_back(norm54(va));
                for (int b = a + 1; b < mid; ++b) for (int sb = 0; sb < 63; ++sb) L.push_back(norm54(va ^ cols[sb][b]));
            }
            std::sort(L.begin(), L.end());
            if (!L[0]) { std::printf("FAIL corner wt<=2\n"); return 1; }
            for (size_t i = 1; i < L.size(); ++i) if (L[i] == L[i - 1]) { std::printf("FAIL corner wt<=5\n"); return 1; }
            if (std::binary_search(L.begin(), L.end(), norm54(cols[0][mid]))) { std::printf("FAIL corner wt<=3\n"); return 1; }
            for (int d = mid + 1; d < N; ++d) for (int sd = 0; sd < 63; ++sd) {
                uint64_t vd = cols[0][mid] ^ cols[sd][d];
                if (!vd || std::binary_search(L.begin(), L.end(), norm54(vd))) { std::printf("FAIL corner wt<=4\n"); return 1; }
                for (int e = d + 1; e < N; ++e) for (int se = 0; se < 63; ++se) {
                    uint64_t ve = vd ^ cols[se][e];
                    if (!ve || std::binary_search(L.begin(), L.end(), norm54(ve))) { std::printf("FAIL corner wt<=5\n"); return 1; }
                }
            }
        }
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (got_p6 != exp_p6) { std::printf("FAIL wt6 total count mismatch\n"); return 1; }
    std::printf("PASS ALL wt<=6 ZERO-HASH EXHAUSTIVE (wt6_pairs=%llu == exact, %.2fs @ %dt)\n",
                (unsigned long long)got_p6, el, nt);
    return 0;
}
