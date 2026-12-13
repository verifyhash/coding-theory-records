// Standalone Zero-Symmetry Exact GF(9) HSO & Dual Minimum Distance Verifier (Release 184)
// Independently certifies ALL 8 codes in codes/index.json without assuming ANY symmetry:
//   1. Exact Hermitian self-orthogonality G * G^dagger = 0 over GF(9) = F_3[i]/(i^2 + 1)
//   2. Full rank rank_{GF(9)}(G) = r
//   3. Zero-symmetry exact meet-in-the-middle proof that NO nonzero v in C^{perp_H} has wt(v) < d_exact
//   4. Explicit witness codeword v* in C^{perp_H} \ C of exact weight d_exact (proving d(C^{perp_H}) == d_exact)
//   5. Two fail-closed negative mutation controls (perturbed HSO & rank-deficient matrix).
// Build & run: g++ -O3 -std=c++20 -pthread verify_dperp_exact.cpp -o verify_dperp_exact && ./verify_dperp_exact

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

static uint8_t ADD9[9][9], SUB9[9][9], MUL9[9][9], CONJ9[9], INV9[9];
static uint8_t IDX_TO_NIB[9], NIB_TO_IDX[16], BYTE_MUL9[9][256];

static void init_gf9() {
    for (int x = 0; x < 9; ++x) {
        int ax = x % 3, bx = x / 3;
        CONJ9[x] = (uint8_t)(ax + 3 * ((3 - bx) % 3));
        IDX_TO_NIB[x] = (uint8_t)(ax | (bx << 2));
        for (int y = 0; y < 9; ++y) {
            int ay = y % 3, by = y / 3;
            ADD9[x][y] = (uint8_t)(((ax + ay) % 3) + 3 * ((bx + by) % 3));
            SUB9[x][y] = (uint8_t)(((ax + 3 - ay) % 3) + 3 * ((bx + 3 - by) % 3));
            int ra = (ax * ay - bx * by) % 3; if (ra < 0) ra += 3;
            int rb = (ax * by + bx * ay) % 3; if (rb < 0) rb += 3;
            MUL9[x][y] = (uint8_t)(ra + 3 * rb);
        }
    }
    INV9[0] = 0;
    for (int x = 1; x < 9; ++x)
        for (int y = 1; y < 9; ++y)
            if (MUL9[x][y] == 1) { INV9[x] = (uint8_t)y; break; }
    memset(NIB_TO_IDX, 0, sizeof(NIB_TO_IDX));
    for (int x = 0; x < 9; ++x) NIB_TO_IDX[IDX_TO_NIB[x]] = (uint8_t)x;
    memset(BYTE_MUL9, 0, sizeof(BYTE_MUL9));
    for (int c = 0; c < 9; ++c)
        for (int x0 = 0; x0 < 9; ++x0)
            for (int x1 = 0; x1 < 9; ++x1) {
                uint8_t b = (uint8_t)(IDX_TO_NIB[x0] | (IDX_TO_NIB[x1] << 4));
                BYTE_MUL9[c][b] = (uint8_t)(IDX_TO_NIB[MUL9[c][x0]] | (IDX_TO_NIB[MUL9[c][x1]] << 4));
            }
}

static inline uint64_t add_swar(uint64_t a, uint64_t b) {
    uint64_t x = a ^ b;
    uint64_t m11 = (x & (x >> 1)) & 0x5555555555555555ULL;
    x ^= m11 | (m11 << 1);
    uint64_t y = a & b;
    uint64_t sw = ((y & 0x5555555555555555ULL) << 1) | ((y & 0xAAAAAAAAAAAAAAAAULL) >> 1);
    return x | sw;
}

static inline uint64_t scale_swar(uint64_t w, uint8_t c, int r) {
    const uint8_t* tbl = BYTE_MUL9[c];
    uint64_t res = 0;
    int nb = (r + 1) >> 1;
    for (int i = 0; i < nb; ++i) res |= ((uint64_t)tbl[(w >> (8 * i)) & 0xFF]) << (8 * i);
    return res;
}

static inline uint64_t canon_swar(uint64_t w, int r) {
    if (!w) return 0;
    int pos = __builtin_ctzll(w) & ~3;
    uint8_t lead = NIB_TO_IDX[(w >> pos) & 0xF];
    return (lead == 1) ? w : scale_swar(w, INV9[lead], r);
}

struct FlatSet64 {
    uint32_t mask;
    vector<uint64_t> keys;
    explicit FlatSet64(uint32_t p2) : mask(p2 - 1), keys(p2, 0ULL) {}
    static inline uint32_t h64(uint64_t k) {
        k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; return (uint32_t)k;
    }
    inline bool insert_check(uint64_t k) {
        uint32_t idx = h64(k) & mask;
        while (keys[idx] != 0ULL) {
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
        keys[idx] = k;
        return false;
    }
    inline bool contains(uint64_t k) const {
        uint32_t idx = h64(k) & mask;
        while (keys[idx] != 0ULL) {
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
        return false;
    }
};

static bool check_hso(const vector<vector<uint8_t>>& G) {
    int r = (int)G.size(), n = (int)G[0].size();
    for (int i = 0; i < r; ++i)
        for (int j = i; j < r; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < n; ++c) s = ADD9[s][MUL9[G[i][c]][CONJ9[G[j][c]]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(const vector<vector<uint8_t>>& G) {
    int r = (int)G.size(), n = (int)G[0].size();
    auto M = G;
    int rk = 0;
    for (int c = 0; c < n && rk < r; ++c) {
        int p = -1;
        for (int row = rk; row < r; ++row) if (M[row][c]) { p = row; break; }
        if (p < 0) continue;
        swap(M[rk], M[p]);
        uint8_t iv = INV9[M[rk][c]];
        for (int j = c; j < n; ++j) M[rk][j] = MUL9[M[rk][j]][iv];
        for (int row = 0; row < r; ++row) {
            if (row == rk || !M[row][c]) continue;
            uint8_t f = M[row][c];
            for (int j = c; j < n; ++j) M[row][j] = SUB9[M[row][j]][MUL9[f][M[rk][j]]];
        }
        rk++;
    }
    return rk;
}

static bool in_rowspace(const vector<vector<uint8_t>>& G, const vector<uint8_t>& v) {
    int r = (int)G.size(), n = (int)G[0].size();
    auto M = G;
    M.push_back(v);
    return compute_rank(M) == compute_rank(G);
}

// 100% ZERO-SYMMETRY exact proof that no nonzero v in C^{perp_H} has weight < target_d (supports target_d <= 8)
static bool prove_dperp_zero_sym(const vector<vector<uint8_t>>& G, int target_d, int nthreads) {
    int r = (int)G.size(), n = (int)G[0].size();
    uint64_t sc[64][9];
    for (int j = 0; j < n; ++j) {
        uint64_t col = 0;
        for (int i = 0; i < r; ++i) col |= ((uint64_t)IDX_TO_NIB[CONJ9[G[i][j]]]) << (4 * i);
        if (!col) return false;
        sc[j][0] = 0; sc[j][1] = col;
        for (int c = 2; c < 9; ++c) sc[j][c] = scale_swar(col, (uint8_t)c, r);
    }

    // Exact w <= 4 via full w<=2 table
    uint32_t w2_sz = 1u << 16;
    while (w2_sz < (uint32_t)(n * n * 16)) w2_sz <<= 1;
    FlatSet64 w2_set(w2_sz);
    for (int i = 0; i < n; ++i)
        if (w2_set.insert_check(canon_swar(sc[i][1], r))) return false;
    for (int i = 0; i < n; ++i) {
        uint64_t ci = sc[i][1];
        for (int j = i + 1; j < n; ++j)
            for (int c = 1; c < 9; ++c) {
                uint64_t s = add_swar(ci, sc[j][c]);
                if (!s || w2_set.insert_check(canon_swar(s, r))) return false;
            }
    }
    if (target_d <= 5) return true;

    // Exact w = 5 and w = 6 via FULL (zero-symmetry!) w3 table + w2 lookup
    uint64_t est_w3 = (uint64_t)n * (n - 1) * (n - 2) / 6ULL * 64ULL;
    uint32_t w3_sz = 1u << 18;
    while (w3_sz < est_w3 * 3ULL) w3_sz <<= 1;
    FlatSet64 w3_set(w3_sz);
    for (int i1 = 0; i1 < n; ++i1) {
        uint64_t c1 = sc[i1][1];
        for (int i2 = i1 + 1; i2 < n; ++i2)
            for (int a2 = 1; a2 < 9; ++a2) {
                uint64_t s12 = add_swar(c1, sc[i2][a2]);
                for (int i3 = i2 + 1; i3 < n; ++i3)
                    for (int a3 = 1; a3 < 9; ++a3) {
                        uint64_t s = add_swar(s12, sc[i3][a3]);
                        if (!s) return false;
                        uint64_t ck = canon_swar(s, r);
                        if (w2_set.contains(ck)) return false; // w = 5!
                        if (target_d >= 7 && w3_set.insert_check(ck)) return false; // w = 6!
                    }
            }
    }
    if (target_d <= 7) return true;

    // Exact w = 7 via FULL (zero-symmetry!) parallel w4 scan against full w3_set!
    atomic<bool> bad{false};
    atomic<int> next_i1{0};
    auto worker = [&]() {
        while (!bad.load(memory_order_relaxed)) {
            int i1 = next_i1.fetch_add(1);
            if (i1 >= n) break;
            uint64_t c1 = sc[i1][1];
            for (int i2 = i1 + 1; i2 < n && !bad.load(memory_order_relaxed); ++i2)
                for (int a2 = 1; a2 < 9; ++a2) {
                    uint64_t s12 = add_swar(c1, sc[i2][a2]);
                    for (int i3 = i2 + 1; i3 < n; ++i3)
                        for (int a3 = 1; a3 < 9; ++a3) {
                            uint64_t s123 = add_swar(s12, sc[i3][a3]);
                            for (int i4 = i3 + 1; i4 < n; ++i4)
                                for (int a4 = 1; a4 < 9; ++a4) {
                                    uint64_t s = add_swar(s123, sc[i4][a4]);
                                    if (w3_set.contains(canon_swar(s, r))) {
                                        bad.store(true);
                                        return;
                                    }
                                }
                        }
                }
        }
    };
    vector<thread> pool;
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    return !bad.load();
}

static string read_file(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << "\n"; exit(1); }
    stringstream ss; ss << f.rdbuf(); return ss.str();
}

static int parse_int_field(const string& s, const string& key) {
    size_t p = s.find("\"" + key + "\"");
    if (p == string::npos) { cerr << "Missing key " << key << "\n"; exit(1); }
    p = s.find(':', p);
    return stoi(s.substr(p + 1));
}

static vector<vector<uint8_t>> parse_2d_array(const string& s, const string& key) {
    size_t p = s.find("\"" + key + "\"");
    if (p == string::npos) { cerr << "Missing array " << key << "\n"; exit(1); }
    p = s.find('[', p);
    vector<vector<uint8_t>> res;
    int depth = 0;
    vector<uint8_t> cur;
    int num = -1;
    for (size_t i = p; i < s.size(); ++i) {
        char c = s[i];
        if (c == '[') { depth++; if (depth == 2) cur.clear(); }
        else if (c >= '0' && c <= '9') { num = (num < 0 ? 0 : num * 10) + (c - '0'); }
        else {
            if (num >= 0) { cur.push_back((uint8_t)num); num = -1; }
            if (c == ']') {
                if (depth == 2) res.push_back(cur);
                depth--;
                if (depth == 0) break;
            }
        }
    }
    return res;
}

static vector<string> parse_index_files(const string& s) {
    vector<string> files;
    size_t pos = 0;
    while ((pos = s.find("\"file\"", pos)) != string::npos) {
        size_t q1 = s.find('"', pos + 6);
        size_t q2 = s.find('"', q1 + 1);
        files.push_back(s.substr(q1 + 1, q2 - q1 - 1));
        pos = q2 + 1;
    }
    return files;
}

int main() {
    init_gf9();
    auto t_start = chrono::steady_clock::now();
    int nthr = max(1, (int)thread::hardware_concurrency());
    if (nthr > 16) nthr = 16;

    string idx_txt = read_file("codes/index.json");
    auto files = parse_index_files(idx_txt);
    if (files.size() != 8) { cerr << "Expected 8 files in codes/index.json\n"; return 1; }

    vector<vector<uint8_t>> first_G;

    for (const auto& fn : files) {
        auto t0 = chrono::steady_clock::now();
        string txt = read_file(fn);
        int n = parse_int_field(txt, "n");
        int k = parse_int_field(txt, "k");
        int r = parse_int_field(txt, "r");
        int d = parse_int_field(txt, "d_exact");
        auto G = parse_2d_array(txt, "G");
        auto wit = parse_2d_array(txt, "witness_dual_codeword");

        if ((int)G.size() != r || (int)G[0].size() != n || n - 2 * r != k) {
            cerr << "[FAIL] Dimension mismatch in " << fn << "\n"; return 2;
        }
        if (!check_hso(G)) { cerr << "[FAIL] HSO check failed in " << fn << "\n"; return 2; }
        if (compute_rank(G) != r) { cerr << "[FAIL] Rank check failed in " << fn << "\n"; return 2; }

        // Verify witness codeword v* in C^{perp_H} \ C of exact weight d
        if ((int)wit.size() != d) { cerr << "[FAIL] Witness weight mismatch in " << fn << "\n"; return 2; }
        vector<uint8_t> v(n, 0);
        for (const auto& pair : wit) v[pair[0]] = pair[1];
        for (int i = 0; i < r; ++i) {
            uint8_t ip = 0;
            for (int c = 0; c < n; ++c) ip = ADD9[ip][MUL9[G[i][c]][CONJ9[v[c]]]];
            if (ip != 0) { cerr << "[FAIL] Witness not H-orthogonal in " << fn << "\n"; return 2; }
        }
        if (in_rowspace(G, v)) { cerr << "[FAIL] Witness lies in C in " << fn << "\n"; return 2; }

        // Zero-symmetry exact MITM proof of d(C^{perp_H}) >= d
        if (!prove_dperp_zero_sym(G, d, nthr)) {
            cerr << "[FAIL] Found dual codeword of weight < " << d << " in " << fn << "\n"; return 2;
        }
        if (first_G.empty()) first_G = G;

        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("  [PASS] %-22s | [[%2d, %2d, %d]]_3 (r=%2d) | rank=%d/%d HSO=OK wt-%d witness=OK | zero-sym exact MITM d_perp>=%d (%.3fs)\n",
               fn.c_str(), n, k, d, r, r, r, d, d, dt);
    }

    // Negative control 1: Perturb G -> must fail HSO
    auto G_bad1 = first_G;
    G_bad1[0][0] = ADD9[G_bad1[0][0]][1];
    if (check_hso(G_bad1)) { cerr << "[FAIL] Negative control 1 (HSO break) was not rejected!\n"; return 3; }

    // Negative control 2: Duplicate row -> must fail full rank
    auto G_bad2 = first_G;
    G_bad2.back() = G_bad2[0];
    if (compute_rank(G_bad2) == (int)G_bad2.size()) { cerr << "[FAIL] Negative control 2 (rank drop) was not rejected!\n"; return 3; }

    double total_dt = chrono::duration<double>(chrono::steady_clock::now() - t_start).count();
    printf("[VERIFY PASS] ALL 8/8 GF(9) HSO CODES ZERO-SYMMETRY EXACTLY VERIFIED (exact d^perp == d) + 2/2 NEGATIVE CONTROLS PASS (%.3fs)\n", total_dt);
    return 0;
}
