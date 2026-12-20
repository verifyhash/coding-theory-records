// Standalone ZERO-SHARED-CODE, ZERO-HASH exhaustive verifier for [[70, 54, >=6]]_4
// Field: GF(16) = GF(2)[x]/(x^4 + x + 1), conj(a) = a^4.
// Structure: m=17, ell=4, b=2, r=8, lam=1 (simultaneous 17-shift on blocks 0..3, fixing border cols 68..69).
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

static constexpr int R = 8, M_BLK = 17, ELL = 4, B_COLS = 2, N = M_BLK * ELL + B_COLS; // 70
static uint8_t G16_MUL[16][16], G16_CONJ[16], G16_INV[16];
static void init_gf16() {
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j < 16; ++j) {
            uint8_t a = i, b = j, r = 0;
            for (int t = 0; t < 4; ++t) {
                if (b & 1) r ^= a;
                int hi = a & 8; a = uint8_t((a << 1) & 15); if (hi) a ^= 3;
                b >>= 1;
            }
            G16_MUL[i][j] = r;
        }
    for (int i = 0; i < 16; ++i) {
        uint8_t r = 1;
        for (int t = 0; t < 4; ++t) r = G16_MUL[r][i];
        G16_CONJ[i] = r;
    }
    G16_INV[0] = 0;
    for (int i = 1; i < 16; ++i)
        for (int j = 1; j < 16; ++j) if (G16_MUL[i][j] == 1) { G16_INV[i] = uint8_t(j); break; }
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
        int piv = -1;
        for (int i = rk; i < R; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < N; ++j) std::swap(M[rk][j], M[piv][j]);
        uint8_t iv = G16_INV[M[rk][c]];
        for (int j = c; j < N; ++j) M[rk][j] = G16_MUL[M[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !M[i][c]) continue;
            uint8_t f = M[i][c];
            for (int j = c; j < N; ++j) M[i][j] ^= G16_MUL[f][M[rk][j]];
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
        uint8_t iv = G16_INV[B[rk][c]];
        for (int j = c; j < B_COLS; ++j) B[rk][j] = G16_MUL[B[rk][j]][iv];
        for (int i = 0; i < R; ++i) {
            if (i == rk || !B[i][c]) continue;
            uint8_t f = B[i][c];
            for (int j = c; j < B_COLS; ++j) B[i][j] ^= G16_MUL[f][B[rk][j]];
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

static inline uint32_t norm32(uint32_t v) {
    if (!v) return 0;
    int tz = __builtin_ctz(v) & ~3;
    uint8_t iv = G16_INV[(v >> tz) & 15u];
    const uint8_t* m = G16_MUL[iv];
    return uint32_t(m[v & 15u]) | (uint32_t(m[(v >> 4) & 15u]) << 4)
         | (uint32_t(m[(v >> 8) & 15u]) << 8) | (uint32_t(m[(v >> 12) & 15u]) << 12)
         | (uint32_t(m[(v >> 16) & 15u]) << 16) | (uint32_t(m[(v >> 20) & 15u]) << 20)
         | (uint32_t(m[(v >> 24) & 15u]) << 24) | (uint32_t(m[(v >> 28) & 15u]) << 28);
}

static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - i + 1) / i;
    return r;
}

int main(int argc, char** argv) {
    init_gf16();
    if (argc < 2) { std::fprintf(stderr, "Usage: %s <hit.json>\n", argv[0]); return 2; }
    uint8_t H[R][N];
    if (!parse_H(argv[1], H)) { std::printf("FAIL parse H\n"); return 2; }

    auto hso = [](const uint8_t M[R][N]) {
        for (int i = 0; i < R; ++i) for (int j = 0; j < R; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < N; ++c) s ^= G16_MUL[M[i][c]][G16_CONJ[M[j][c]]];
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
    std::printf("PASS shift_inv==1 (m=17, ell=4, b=2, lam=1)\n");

    uint32_t cols[15][N];
    for (int j = 0; j < N; ++j)
        for (int s = 1; s <= 15; ++s) {
            uint32_t cs = 0;
            for (int i = 0; i < R; ++i) cs |= uint32_t(G16_MUL[H[i][j]][s]) << (4 * i);
            cols[s - 1][j] = cs;
        }

    // Zero-hash exhaustive wt<=5 across all u=0..3 via sorted uint32_t binary_search
    auto t0 = std::chrono::steady_clock::now();
    std::vector<uint32_t> s1;
    for (int j = 0; j < N; ++j) {
        uint32_t k = norm32(cols[0][j]);
        if (!k) { std::printf("FAIL wt=1\n"); return 1; }
        s1.push_back(k);
    }
    std::sort(s1.begin(), s1.end());
    for (size_t i = 1; i < s1.size(); ++i) if (s1[i] == s1[i - 1]) { std::printf("FAIL wt=2\n"); return 1; }

    std::vector<uint32_t> L; L.reserve(2048);
    uint64_t exp_p5 = 0, got_p5 = 0, exp_r4 = 0, got_r4 = 0;
    for (int u = 0; u < ELL; ++u) {
        int a = u * M_BLK;
        for (int mid = a + 1; mid <= N - 1; ++mid) {
            uint64_t lsz = uint64_t(mid - a - 1) * 15;
            exp_r4 += uint64_t(N - 1 - mid) * 15;
            exp_p5 += lsz * comb(N - 1 - mid, 2) * 225;
            L.clear();
            L.push_back(norm32(cols[0][a]));
            for (int b = a + 1; b < mid; ++b)
                for (int sb = 0; sb < 15; ++sb) {
                    uint32_t k = norm32(cols[0][a] ^ cols[sb][b]);
                    if (!k) { std::printf("FAIL wt=2\n"); return 1; }
                    L.push_back(k);
                }
            std::sort(L.begin(), L.end());
            for (size_t i = 1; i < L.size(); ++i) if (L[i] == L[i - 1]) { std::printf("FAIL wt<=4\n"); return 1; }
            if (std::binary_search(L.begin(), L.end(), norm32(cols[0][mid]))) { std::printf("FAIL wt<=3\n"); return 1; }
            for (int d = mid + 1; d < N; ++d)
                for (int sd = 0; sd < 15; ++sd) {
                    uint32_t cd = cols[0][mid] ^ cols[sd][d];
                    uint32_t kd = norm32(cd);
                    if (!kd || std::binary_search(L.begin(), L.end(), kd)) { std::printf("FAIL wt<=4\n"); return 1; }
                    ++got_r4;
                    for (int f = d + 1; f < N; ++f)
                        for (int sf = 0; sf < 15; ++sf) {
                            uint32_t kf = norm32(cd ^ cols[sf][f]);
                            if (!kf || std::binary_search(L.begin(), L.end(), kf)) { std::printf("FAIL wt=5\n"); return 1; }
                            got_p5 += lsz;
                        }
                }
        }
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (got_r4 != exp_r4 || got_p5 != exp_p5) { std::printf("FAIL count mismatch\n"); return 1; }
    std::printf("PASS ALL wt<=5 ZERO-HASH EXHAUSTIVE (wt4_right=%llu wt5_pairs=%llu == exact, %.2fs)\n",
                (unsigned long long)got_r4, (unsigned long long)got_p5, el);
    return 0;
}
