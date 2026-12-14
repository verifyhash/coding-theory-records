// Standalone Zero-Symmetry C++20 Exact Verifier for VerifyHash Release #241 (GF(4) HSO Wave 5)
// Build: g++ -O3 -march=native -fopenmp -std=c++20 verify_exact.cpp -o verify_exact
// Run:   ./verify_exact
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static const uint8_t MUL4[4][4] = {
    {0, 0, 0, 0}, {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}
};
static const uint8_t INV4[4]  = {0, 1, 3, 2};
static const uint8_t CONJ4[4] = {0, 1, 3, 2};

struct Mat {
    int r, n;
    uint8_t col[80][32];
    uint64_t syn1[80], syn2[80], syn3[80];
    void build() {
        for (int c = 0; c < n; c++) {
            uint32_t lo = 0, hi = 0;
            for (int i = 0; i < r; i++) {
                if (col[c][i] & 1) lo |= (1U << i);
                if (col[c][i] & 2) hi |= (1U << i);
            }
            uint32_t xh = lo ^ hi;
            syn1[c] = (uint64_t)lo | ((uint64_t)hi << 32);
            syn2[c] = (uint64_t)hi | ((uint64_t)xh << 32);
            syn3[c] = (uint64_t)xh | ((uint64_t)lo << 32);
        }
    }
};

static bool verify_hso(const Mat& G) {
    for (int i = 0; i < G.r; i++)
        for (int j = i; j < G.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < G.n; c++)
                s ^= MUL4[G.col[c][i]][CONJ4[G.col[c][j]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(const vector<vector<uint8_t>>& rows) {
    auto A = rows;
    int m = (int)A.size(), n = (int)A[0].size(), rk = 0;
    for (int c = 0; c < n && rk < m; c++) {
        int piv = -1;
        for (int i = rk; i < m; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rk], A[piv]);
        uint8_t inv = INV4[A[rk][c]];
        for (int j = c; j < n; j++) A[rk][j] = MUL4[A[rk][j]][inv];
        for (int i = rk + 1; i < m; i++) {
            if (!A[i][c]) continue;
            uint8_t f = A[i][c];
            for (int j = c; j < n; j++) A[i][j] ^= MUL4[f][A[rk][j]];
        }
        rk++;
    }
    return rk;
}

static inline uint64_t norm_syn(uint64_t s) {
    uint32_t lo = (uint32_t)s, hi = (uint32_t)(s >> 32);
    uint32_t nz = lo | hi;
    if (!nz) return 0ULL;
    int p = __builtin_ctz(nz);
    uint32_t f = ((lo >> p) & 1U) | (((hi >> p) & 1U) << 1);
    if (f == 1) return s;
    if (f == 2) return (uint64_t)(lo ^ hi) | ((uint64_t)lo << 32);
    return (uint64_t)hi | ((uint64_t)(lo ^ hi) << 32);
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static long long comb_ll(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    long long r = 1;
    for (int i = 1; i <= k; i++) r = r * (n - i + 1) / i;
    return r;
}

static bool exact_mitm_d_gt(const Mat& G, int w_max) {
    int t = w_max / 2;
    long long est = 0, p3 = 1;
    for (int w = 1; w <= t; w++) { est += comb_ll(G.n, w) * p3; p3 *= 3; }
    size_t sz = 1024;
    while (sz < (size_t)est * 2) sz <<= 1;
    vector<uint64_t> ht(sz, 0ULL);
    uint64_t mask = sz - 1;
    auto ins = [&](uint64_t key) -> bool {
        if (key == 0ULL) return false;
        uint64_t idx = splitmix64(key) & mask;
        while (true) {
            uint64_t cur = ht[idx];
            if (cur == 0ULL) { ht[idx] = key; return true; }
            if (cur == key) return false;
            idx = (idx + 1) & mask;
        }
    };
    auto contains = [&](uint64_t key) -> bool {
        if (key == 0ULL) return true;
        uint64_t idx = splitmix64(key) & mask;
        while (true) {
            uint64_t cur = ht[idx];
            if (cur == 0ULL) return false;
            if (cur == key) return true;
            idx = (idx + 1) & mask;
        }
    };
    bool ok = true;
    auto fill = [&](auto&& self, int depth, int start_c, uint64_t syn, bool st) -> void {
        if (!ok) return;
        if (st && !ins(norm_syn(syn))) { ok = false; return; }
        if (depth == t) return;
        for (int c = start_c; c < G.n && ok; c++) {
            self(self, depth + 1, c + 1, syn ^ G.syn1[c], true);
            if (st && ok) {
                self(self, depth + 1, c + 1, syn ^ G.syn2[c], true);
                if (ok) self(self, depth + 1, c + 1, syn ^ G.syn3[c], true);
            }
        }
    };
    fill(fill, 0, 0, 0ULL, false);
    if (!ok) return false;
    if (w_max % 2 == 0) return true;

    int qw = t + 1;
    atomic<bool> hit(false);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int c0 = 0; c0 <= G.n - qw; c0++) {
        if (hit.load(memory_order_relaxed)) continue;
        auto qdfs = [&](auto&& self, int depth, int start_c, uint64_t syn) -> void {
            if (hit.load(memory_order_relaxed)) return;
            if (depth == qw) {
                if (contains(norm_syn(syn))) hit.store(true, memory_order_relaxed);
                return;
            }
            int lim = G.n - (qw - depth);
            for (int c = start_c; c <= lim; c++) {
                self(self, depth + 1, c + 1, syn ^ G.syn1[c]);
                self(self, depth + 1, c + 1, syn ^ G.syn2[c]);
                self(self, depth + 1, c + 1, syn ^ G.syn3[c]);
            }
        };
        qdfs(qdfs, 1, c0 + 1, G.syn1[c0]);
    }
    return !hit.load();
}

static pair<int, uint64_t> exact_macwilliams(const Mat& G) {
    int r = G.r, n = G.n;
    uint64_t rlo0[16] = {}, rhi0[16] = {}, rlo1[16] = {}, rhi1[16] = {};
    for (int i = 0; i < r; i++) {
        for (int c = 0; c < n; c++) {
            uint8_t v = G.col[c][i];
            if (c < 64) {
                if (v & 1) rlo0[i] |= (1ULL << c);
                if (v & 2) rhi0[i] |= (1ULL << c);
            } else {
                if (v & 1) rlo1[i] |= (1ULL << (c - 64));
                if (v & 2) rhi1[i] |= (1ULL << (c - 64));
            }
        }
    }
    vector<uint64_t> A(n + 1, 0);
    A[0] = 1;
    int split = min(3, r), ntasks = 1 << (2 * split);
    #pragma omp parallel
    {
        vector<uint64_t> Aloc(n + 1, 0);
        #pragma omp for schedule(dynamic, 1)
        for (int mask = 0; mask < ntasks; mask++) {
            uint64_t lo0 = 0, hi0 = 0, lo1 = 0, hi1 = 0;
            bool started = false, valid = true;
            for (int i = 0; i < split; i++) {
                int c = (mask >> (2 * i)) & 3;
                if (c == 0) continue;
                if (!started) { if (c != 1) { valid = false; break; } started = true; }
                uint64_t a0 = rlo0[i], b0 = rhi0[i], a1 = rlo1[i], b1 = rhi1[i];
                if (c == 1) { lo0 ^= a0; hi0 ^= b0; lo1 ^= a1; hi1 ^= b1; }
                else if (c == 2) { lo0 ^= b0; hi0 ^= a0 ^ b0; lo1 ^= b1; hi1 ^= a1 ^ b1; }
                else { lo0 ^= a0 ^ b0; hi0 ^= a0; lo1 ^= a1 ^ b1; hi1 ^= a1; }
            }
            if (!valid) continue;
            auto dfs = [&](auto&& self, int idx, uint64_t l0, uint64_t h0, uint64_t l1, uint64_t h1, bool st) -> void {
                if (idx == r) {
                    if (st) Aloc[__builtin_popcountll(l0 | h0) + __builtin_popcountll(l1 | h1)] += 3;
                    return;
                }
                self(self, idx + 1, l0, h0, l1, h1, st);
                uint64_t a0 = rlo0[idx], b0 = rhi0[idx], a1 = rlo1[idx], b1 = rhi1[idx];
                self(self, idx + 1, l0 ^ a0, h0 ^ b0, l1 ^ a1, h1 ^ b1, true);
                if (st) {
                    self(self, idx + 1, l0 ^ b0, h0 ^ a0 ^ b0, l1 ^ b1, h1 ^ a1 ^ b1, true);
                    self(self, idx + 1, l0 ^ a0 ^ b0, h0 ^ a0, l1 ^ a1 ^ b1, h1 ^ a1, true);
                }
            };
            dfs(dfs, split, lo0, hi0, lo1, hi1, started);
        }
        #pragma omp critical
        for (int i = 0; i <= n; i++) A[i] += Aloc[i];
    }
    long long C[82][82] = {};
    for (int i = 0; i <= n; i++) {
        C[i][0] = 1;
        for (int j = 1; j <= i; j++) C[i][j] = C[i-1][j-1] + C[i-1][j];
    }
    long long pow3[16]; pow3[0] = 1;
    for (int i = 1; i < 16; i++) pow3[i] = pow3[i-1] * 3;
    __int128 denom = (__int128)1 << (2 * r);
    for (int k = 1; k <= min(n, 15); k++) {
        __int128 sum = 0;
        for (int i = 0; i <= n; i++) {
            if (!A[i]) continue;
            __int128 K = 0;
            for (int j = 0; j <= k; j++) {
                if (j <= i && k - j <= n - i) {
                    __int128 term = (__int128)pow3[k - j] * C[i][j] * C[n - i][k - j];
                    if (j & 1) K -= term; else K += term;
                }
            }
            sum += (__int128)A[i] * K;
        }
        if (sum != 0) return {k, (uint64_t)(sum / denom)};
    }
    return {16, 0};
}

int main() {
    struct Spec { string file; int n, k, r, d; long long expected_Ad; };
    vector<Spec> specs = {
        {"codes/gf4_hso_38_6_d9.txt", 38, 6, 16, 9, -1LL},
        {"codes/gf4_hso_38_14_d7.txt", 38, 14, 12, 7, 1809LL},
        {"codes/gf4_hso_44_12_d9.txt", 44, 12, 16, 9, -1LL},
        {"codes/gf4_hso_47_27_d6.txt", 47, 27, 10, 6, 10395LL},
        {"codes/gf4_hso_58_36_d6.txt", 58, 36, 11, 6, 7980LL},
        {"codes/gf4_hso_59_37_d6.txt", 59, 37, 11, 6, 7695LL},
        {"codes/gf4_hso_61_39_d6.txt", 61, 39, 11, 6, 10455LL},
        {"codes/gf4_hso_62_34_d7.txt", 62, 34, 14, 7, 5220LL},
    };
    auto t0 = chrono::steady_clock::now();
    for (auto& sp : specs) {
        ifstream in(sp.file);
        if (!in) { cerr << "Missing " << sp.file << "\n"; return 1; }
        vector<vector<uint8_t>> rows;
        string ln;
        while (getline(in, ln)) {
            if (ln.empty() || ln[0] == '#') continue;
            istringstream iss(ln);
            vector<uint8_t> row;
            int v;
            while (iss >> v) row.push_back((uint8_t)v);
            if (!row.empty()) rows.push_back(move(row));
        }
        Mat G;
        G.r = (int)rows.size(); G.n = (int)rows[0].size();
        assert(G.r == sp.r && G.n == sp.n && sp.n - 2 * sp.r == sp.k);
        memset(G.col, 0, sizeof(G.col));
        for (int i = 0; i < G.r; i++)
            for (int c = 0; c < G.n; c++) G.col[c][i] = rows[i][c];
        G.build();
        assert(verify_hso(G));
        assert(compute_rank(rows) == sp.r);
        assert(exact_mitm_d_gt(G, sp.d - 1));
        assert(!exact_mitm_d_gt(G, sp.d));
        string mw = "";
        if (sp.r <= 14) {
            auto [md, ad] = exact_macwilliams(G);
            assert(md == sp.d && (long long)ad == sp.expected_Ad);
            mw = " | MacWilliams A_" + to_string(sp.d) + "=" + to_string(ad);
        }
        // Fail-closed mutation control
        Mat Gm = G; Gm.col[0][0] ^= 1;
        assert(!verify_hso(Gm));
        cout << "  [C++20 PASS] [[" << sp.n << "," << sp.k << "," << sp.d << "]]_2 (r=" << sp.r
             << ") | HSO=OK rk=" << sp.r << " MITM=EXACT" << mw << " | mut=FAIL_OK\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "ALL " << specs.size() << " GF(4) QUANTUM STABILIZER CODES 100% ZERO-SYMMETRY CERTIFIED IN "
         << fixed << setprecision(2) << dt << "s.\n";
    return 0;
}
