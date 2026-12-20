// Standalone ZERO-SHARED-CODE, ZERO-HASH exhaustive verifier for [[68, 52, >=6]]_4
// Field: GF(16) = GF(2)[x]/(x^4 + x + 1), conj(u) = u^4!
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static constexpr int R = 8, N = 68, M_BLK = 17;
static uint8_t G16_MUL[16][16], G16_CONJ[16], G16_INV[16];
static void init_gf16() {
    auto pm = [](int a, int b) {
        int r = 0;
        for (int i = 0; i < 4; ++i) if ((b >> i) & 1) r ^= (a << i);
        for (int i = 6; i >= 4; --i) if ((r >> i) & 1) r ^= (0x13 << (i - 4));
        return uint8_t(r);
    };
    for (int i = 0; i < 16; ++i) {
        for (int j = 0; j < 16; ++j) G16_MUL[i][j] = pm(i, j);
        uint8_t x = uint8_t(i);
        // conj below
        
    }
    for (int i = 0; i < 16; ++i) { uint8_t x = G16_MUL[i][i]; G16_CONJ[i] = G16_MUL[x][x]; }
    G16_INV[0] = 0;
    for (int i = 1; i < 16; ++i)
        for (int j = 1; j < 16; ++j) if (G16_MUL[i][j] == 1) { G16_INV[i] = uint8_t(j); break; }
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
                if (v < 0 || v >= 16 || c >= N) return false;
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
        uint8_t inv = G16_INV[M[rk][c]];
        for (int j = c; j < N; ++j) M[rk][j] = G16_MUL[M[rk][j]][inv];
        for (int i = 0; i < R; ++i) {
            if (i == rk) continue; uint8_t f = M[i][c]; if (!f) continue;
            for (int j = c; j < N; ++j) M[i][j] ^= G16_MUL[f][M[rk][j]];
        }
        ++rk;
    }
    return rk;
}
static bool in_rowspace(const uint8_t rr[R][N], const int piv_col[R], const uint8_t v[N]) {
    uint8_t w[N]; std::memcpy(w, v, N);
    for (int i = 0; i < R; ++i) {
        uint8_t f = w[piv_col[i]]; if (!f) continue;
        for (int j = piv_col[i]; j < N; ++j) w[j] ^= G16_MUL[f][rr[i][j]];
    }
    for (int j = 0; j < N; ++j) if (w[j]) return false;
    return true;
}
static inline uint32_t pack32(uint32_t x) {
    if (!x) return 0;
    int nz = __builtin_ctz(x) >> 2;
    const uint8_t* m = G16_MUL[G16_INV[(x >> (nz * 4)) & 15u]];
    uint32_t r = 0; for (int i = nz; i < 8; ++i) r |= uint32_t(m[(x >> (i * 4)) & 15u]) << (i * 4);
    return r;
}
static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1; for (int i = 1; i <= k; ++i) r = r * (n - i + 1) / i; return r;
}
int main(int argc, char** argv) {
    init_gf16();
    if (argc < 2) return 2;
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse\n"); return 2; }
    auto check_hso = [](const uint8_t M[R][N]) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0; for (int c = 0; c < N; ++c) s ^= G16_MUL[M[i][c]][G16_CONJ[M[j][c]]];
            if (s) return false;
        }
        return true;
    };
    if (!check_hso(H)) { std::printf("FAIL H*H^H!=0\n"); return 1; }
    uint8_t Hm[R][N]; std::memcpy(Hm, H, sizeof(H)); Hm[0][0] ^= 1;
    if (check_hso(Hm)) { std::printf("FAIL mut\n"); return 1; }
    std::printf("PASS H*H^H==0 (mutation rejected)\n");
    uint8_t rr[R][N]; std::memcpy(rr, H, sizeof(H));
    int rk = rref(rr); if (rk != R) { std::printf("FAIL rank=%d\n", rk); return 1; }
    int piv_col[R]; for (int i = 0; i < R; ++i) { piv_col[i] = -1; for (int j = 0; j < N; ++j) if (rr[i][j]) { piv_col[i] = j; break; } }
    std::printf("PASS rank=%d\n", rk);
    for (int i = 0; i < R; ++i) {
        uint8_t sh[N];
        for (int blk = 0; blk < 4; ++blk) {
            int off = blk * M_BLK; sh[off] = H[i][off + M_BLK - 1];
            std::memcpy(sh + off + 1, H[i] + off, M_BLK - 1);
        }
        if (!in_rowspace(rr, piv_col, sh)) { std::printf("FAIL shift_inv row %d\n", i); return 1; }
    }
    std::printf("PASS shift_inv==1 (m=17, ell=4, b=0, lam=1)\n");
    uint32_t cols[15][N];
    for (int j = 0; j < N; ++j) {
        uint32_t b = 0; for (int i = 0; i < R; ++i) b |= uint32_t(H[i][j]) << (i * 4);
        if (!b) { std::printf("FAIL wt=1\n"); return 1; }
        for (int s = 1; s <= 15; ++s) {
            uint32_t sv = 0; for (int i = 0; i < R; ++i) sv |= uint32_t(G16_MUL[(b >> (i*4)) & 15u][s]) << (i*4);
            cols[s - 1][j] = sv;
        }
    }
    // Check wt<=4
    std::vector<uint32_t> s1, s2;
    for (int j = 0; j < N; ++j) s1.push_back(pack32(cols[0][j]));
    std::sort(s1.begin(), s1.end());
    for (size_t i = 1; i < s1.size(); ++i) if (s1[i]==s1[i-1]) { std::printf("FAIL wt=2\n"); return 1; }
    for (int a = 0; a < N; ++a) for (int b = a+1; b < N; ++b) for (int sb = 0; sb < 15; ++sb) {
        uint32_t k = pack32(cols[0][a] ^ cols[sb][b]);
        if (!k || std::binary_search(s1.begin(), s1.end(), k)) { std::printf("FAIL wt<=3\n"); return 1; }
        s2.push_back(k);
    }
    std::sort(s2.begin(), s2.end());
    for (size_t i = 1; i < s2.size(); ++i) if (s2[i]==s2[i-1]) { std::printf("FAIL wt=4\n"); return 1; }
    std::printf("PASS wt<=4 ZERO-HASH (|s1|=%zu, |s2|=%zu)\n", s1.size(), s2.size());

    // Exact wt=5 ZERO-HASH using 2+3 sorted vector!
    auto t0 = std::chrono::steady_clock::now();
    uint64_t exp_p5 = 0, got_p5 = 0;
    std::vector<uint32_t> L;
    for (int u = 0; u < 4; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 2; mid <= N - 3; ++mid) {
            uint64_t lsz = uint64_t(mid - a - 1) * 15;
            exp_p5 += lsz * comb(N - 1 - mid, 2) * 225;
            L.clear();
            for (int b = a+1; b < mid; ++b) for (int sb = 0; sb < 15; ++sb) {
                uint32_t k = pack32(cols[0][a] ^ cols[sb][b]); if (!k) { std::printf("FAIL wt=2\n"); return 1; }
                L.push_back(k);
            }
            std::sort(L.begin(), L.end());
            for (int d = mid+1; d < N; ++d) for (int sd = 0; sd < 15; ++sd) {
                uint32_t md = cols[0][mid] ^ cols[sd][d];
                for (int e = d+1; e < N; ++e) for (int se = 0; se < 15; ++se) {
                    uint32_t k = pack32(md ^ cols[se][e]);
                    if (!k || std::binary_search(L.begin(), L.end(), k)) {
                        std::printf("FAIL wt=5 u=%d mid=%d d=%d e=%d\n", u, mid, d, e); return 1;
                    }
                    got_p5 += lsz;
                }
            }
        }
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (got_p5 != exp_p5) { std::printf("FAIL wt=5 count\n"); return 1; }
    std::printf("PASS ALL wt<=5 ZERO-HASH EXHAUSTIVE (wt5_pairs=%llu == exact, %.2fs)\n", (unsigned long long)got_p5, el);
    return 0;
}
