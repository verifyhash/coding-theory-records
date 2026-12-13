// verify_dperp_exact.cpp
// Standalone zero-dependency, zero-symmetry exact C++20 verifier for Release #186:
// Certifies all 9 GF(16)-linear HSO codes [n, r]_16 -> pure [[n, n-2r, d]]_4:
//   1. Exact G * G^dagger = 0 over GF(16) = F_2[alpha]/(alpha^4 + alpha + 1)
//   2. Exact rank_{GF(16)}(G) = r
//   3. Zero-symmetry exhaustive MITM proof that C^{perp_H} contains NO nonzero codeword of weight < d
//   4. Exact verification of the bundled weight-d witness v* in C^{perp_H} \ C
//   5. Two fail-closed negative mutation controls (W=d dependency detection + HSO break detection).
//
// Compile & run:
//   g++ -O3 -std=c++20 -pthread verify_dperp_exact.cpp -o verify_dperp_exact && ./verify_dperp_exact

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

static uint8_t MUL16[16][16], INV16[16], CONJ16[16], BYTE_MUL16[16][256];

static void init_gf16() {
    for (int a = 0; a < 16; ++a) {
        for (int b = 0; b < 16; ++b) {
            int r = 0, aa = a, bb = b;
            for (int k = 0; k < 4; ++k) {
                if (bb & 1) r ^= aa;
                int hi = aa & 8;
                aa = (aa << 1) & 15;
                if (hi) aa ^= 3;
                bb >>= 1;
            }
            MUL16[a][b] = (uint8_t)r;
        }
    }
    INV16[0] = 0;
    for (int a = 1; a < 16; ++a)
        for (int b = 1; b < 16; ++b)
            if (MUL16[a][b] == 1) { INV16[a] = (uint8_t)b; break; }
    for (int a = 0; a < 16; ++a) {
        uint8_t a2 = MUL16[a][a];
        CONJ16[a] = MUL16[a2][a2];
    }
    for (int c = 0; c < 16; ++c)
        for (int x0 = 0; x0 < 16; ++x0)
            for (int x1 = 0; x1 < 16; ++x1)
                BYTE_MUL16[c][x0 | (x1 << 4)] = (uint8_t)(MUL16[c][x0] | (MUL16[c][x1] << 4));
}

static inline uint64_t scale_swar(uint64_t a, uint8_t c, int r) {
    if (c == 0) return 0;
    if (c == 1) return a;
    const uint8_t* tbl = BYTE_MUL16[c];
    uint64_t res = 0;
    int nb = (r + 1) >> 1;
    for (int b = 0; b < nb; ++b)
        res |= ((uint64_t)tbl[(a >> (8 * b)) & 0xFF]) << (8 * b);
    return res;
}

static inline uint64_t canon_swar(uint64_t v, int r) {
    if (!v) return 0;
    int tz = __builtin_ctzll(v) & ~3;
    uint8_t lead = (uint8_t)((v >> tz) & 15);
    if (lead == 1) return v;
    return scale_swar(v, INV16[lead], r);
}

static int rank_gf16(vector<vector<uint8_t>> M) {
    int rows = (int)M.size(), cols = (int)M[0].size(), rk = 0;
    for (int c = 0; c < cols && rk < rows; ++c) {
        int piv = -1;
        for (int i = rk; i < rows; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(M[rk], M[piv]);
        uint8_t inv_v = INV16[M[rk][c]];
        for (int j = c; j < cols; ++j) M[rk][j] = MUL16[M[rk][j]][inv_v];
        for (int i = rk + 1; i < rows; ++i) {
            uint8_t f = M[i][c];
            if (f) for (int j = c; j < cols; ++j) M[i][j] ^= MUL16[f][M[rk][j]];
        }
        rk++;
    }
    return rk;
}

static bool check_hso(const vector<vector<uint8_t>>& G) {
    int r = (int)G.size(), n = (int)G[0].size();
    for (int i = 0; i < r; ++i)
        for (int j = i; j < r; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < n; ++c) s ^= MUL16[G[i][c]][CONJ16[G[j][c]]];
            if (s != 0) return false;
        }
    return true;
}

struct FlatSet64 {
    uint32_t mask;
    vector<uint64_t> keys;
    explicit FlatSet64(uint32_t pow2) : mask(pow2 - 1), keys(pow2, 0) {}
    static inline uint32_t h64(uint64_t k) {
        k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33;
        return (uint32_t)k;
    }
    inline bool insert_check(uint64_t k) {
        uint32_t idx = h64(k) & mask;
        while (keys[idx] != 0) {
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
        keys[idx] = k;
        return false;
    }
    inline bool contains(uint64_t k) const {
        uint32_t idx = h64(k) & mask;
        while (keys[idx] != 0) {
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
        return false;
    }
};

struct CodeObj {
    string id;
    int n, kq, r, d;
    vector<vector<uint8_t>> G;
    vector<int> wit_supp, wit_vals;
};

static bool load_code_json(const string& path, CodeObj& c) {
    ifstream in(path);
    if (!in) return false;
    string s((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
    auto get_int = [&](const string& key) {
        auto pos = s.find("\"" + key + "\"");
        pos = s.find(":", pos);
        return atoi(s.c_str() + pos + 1);
    };
    auto get_str = [&](const string& key) {
        auto pos = s.find("\"" + key + "\"");
        pos = s.find(":", pos);
        auto q1 = s.find("\"", pos + 1);
        auto q2 = s.find("\"", q1 + 1);
        return s.substr(q1 + 1, q2 - q1 - 1);
    };
    auto get_vec = [&](const string& key) {
        vector<int> out;
        auto pos = s.find("\"" + key + "\"");
        auto lb = s.find("[", pos);
        auto rb = s.find("]", lb);
        stringstream ss(s.substr(lb + 1, rb - lb - 1));
        string tok;
        while (getline(ss, tok, ',')) out.push_back(atoi(tok.c_str()));
        return out;
    };
    c.id = get_str("code_id");
    c.n = get_int("n");
    c.kq = get_int("k_quantum");
    c.r = get_int("r_hso");
    c.d = get_int("d_exact");
    c.wit_supp = get_vec("witness_support");
    c.wit_vals = get_vec("witness_values");
    auto gpos = s.find("\"G\"");
    gpos = s.find("[", gpos);
    c.G.clear();
    size_t p = gpos + 1;
    while (p < s.size() && (int)c.G.size() < c.r) {
        auto lb = s.find("[", p);
        if (lb == string::npos) break;
        auto rb = s.find("]", lb);
        if (rb == string::npos) break;
        stringstream ss(s.substr(lb + 1, rb - lb - 1));
        string tok;
        vector<uint8_t> row;
        while (getline(ss, tok, ',')) row.push_back((uint8_t)atoi(tok.c_str()));
        if ((int)row.size() == c.n) c.G.push_back(move(row));
        p = rb + 1;
    }
    return (int)c.G.size() == c.r;
}

// Exhaustive ZERO-SYMMETRY check: returns true iff C^{perp_H} has NO nonzero codeword of weight <= max_w
static bool has_no_dual_weight_le(const vector<vector<uint8_t>>& G, int max_w) {
    int r = (int)G.size(), n = (int)G[0].size();
    uint64_t sc[64][16];
    for (int j = 0; j < n; ++j) {
        uint64_t col = 0;
        for (int i = 0; i < r; ++i) col |= ((uint64_t)CONJ16[G[i][j]]) << (4 * i);
        if (!col) return false;
        sc[j][0] = 0; sc[j][1] = col;
        for (int c = 2; c < 16; ++c) sc[j][c] = scale_swar(col, (uint8_t)c, r);
    }
    int half = max_w / 2;
    int high = max_w - half;
    uint64_t est = 16;
    if (half >= 1) est += (uint64_t)n;
    if (half >= 2) est += (uint64_t)n * (n - 1) / 2 * 15ULL;
    if (half >= 3) est += (uint64_t)n * (n - 1) * (n - 2) / 6 * 225ULL;
    uint32_t sz = 1024;
    while (sz < est * 3ULL) sz <<= 1;
    FlatSet64 fs(sz);

    for (int i = 0; i < n; ++i)
        if (fs.insert_check(canon_swar(sc[i][1], r))) return false;
    if (half >= 2) {
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                for (int c = 1; c < 16; ++c) {
                    uint64_t s = sc[i][1] ^ sc[j][c];
                    if (!s || fs.insert_check(canon_swar(s, r))) return false;
                }
    }
    if (half >= 3) {
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                for (int c1 = 1; c1 < 16; ++c1) {
                    uint64_t s12 = sc[i][1] ^ sc[j][c1];
                    for (int l = j + 1; l < n; ++l)
                        for (int c2 = 1; c2 < 16; ++c2) {
                            uint64_t s = s12 ^ sc[l][c2];
                            if (!s || fs.insert_check(canon_swar(s, r))) return false;
                        }
                }
    }
    if (high <= half) return true;

    atomic<bool> found_dep{false};
    int nthr = max(1u, min(12u, thread::hardware_concurrency()));
    vector<thread> ths;
    if (high == 3) {
        for (int t = 0; t < nthr; ++t) {
            ths.emplace_back([&, t]() {
                for (int i = t; i < n && !found_dep.load(memory_order_relaxed); i += nthr)
                    for (int j = i + 1; j < n && !found_dep.load(memory_order_relaxed); ++j)
                        for (int c1 = 1; c1 < 16; ++c1) {
                            uint64_t s12 = sc[i][1] ^ sc[j][c1];
                            for (int l = j + 1; l < n; ++l)
                                for (int c2 = 1; c2 < 16; ++c2) {
                                    uint64_t s = s12 ^ sc[l][c2];
                                    if (!s || fs.contains(canon_swar(s, r))) { found_dep.store(true); return; }
                                }
                        }
            });
        }
    } else if (high == 4) {
        for (int t = 0; t < nthr; ++t) {
            ths.emplace_back([&, t]() {
                for (int i = t; i < n && !found_dep.load(memory_order_relaxed); i += nthr)
                    for (int j = i + 1; j < n && !found_dep.load(memory_order_relaxed); ++j)
                        for (int c1 = 1; c1 < 16; ++c1) {
                            uint64_t s12 = sc[i][1] ^ sc[j][c1];
                            for (int l = j + 1; l < n && !found_dep.load(memory_order_relaxed); ++l)
                                for (int c2 = 1; c2 < 16; ++c2) {
                                    uint64_t s123 = s12 ^ sc[l][c2];
                                    for (int p = l + 1; p < n; ++p)
                                        for (int c3 = 1; c3 < 16; ++c3) {
                                            uint64_t s = s123 ^ sc[p][c3];
                                            if (!s || fs.contains(canon_swar(s, r))) { found_dep.store(true); return; }
                                        }
                                }
                        }
            });
        }
    }
    for (auto& th : ths) th.join();
    return !found_dep.load();
}

int main() {
    init_gf16();
    const char* files[9] = {
        "codes/q4_16_4_d6.json", "codes/q4_17_3_d7.json", "codes/q4_21_9_d6.json",
        "codes/q4_22_4_d8.json", "codes/q4_22_6_d7.json", "codes/q4_23_13_d5.json",
        "codes/q4_26_8_d8.json", "codes/q4_27_11_d7.json", "codes/q4_28_12_d7.json"
    };
    auto t_all = chrono::steady_clock::now();
    CodeObj first_code;
    for (int idx = 0; idx < 9; ++idx) {
        auto t0 = chrono::steady_clock::now();
        CodeObj c;
        if (!load_code_json(files[idx], c)) { cerr << "Failed to load " << files[idx] << "\n"; return 1; }
        if (idx == 5) first_code = c; // q4_23_13_d5 for fast mutation control
        if (!check_hso(c.G)) { cerr << "HSO failed: " << c.id << "\n"; return 2; }
        if (rank_gf16(c.G) != c.r || c.kq != c.n - 2 * c.r) { cerr << "Rank failed: " << c.id << "\n"; return 3; }
        if (!has_no_dual_weight_le(c.G, c.d - 1)) { cerr << "Dual distance < d: " << c.id << "\n"; return 4; }
        // Verify witness v* in C^{perp_H} \ C
        vector<uint8_t> v(c.n, 0);
        int wt = 0;
        for (size_t j = 0; j < c.wit_supp.size(); ++j) { v[c.wit_supp[j]] = (uint8_t)c.wit_vals[j]; wt++; }
        if (wt != c.d) { cerr << "Witness weight mismatch: " << c.id << "\n"; return 5; }
        for (int i = 0; i < c.r; ++i) {
            uint8_t s = 0;
            for (int j = 0; j < c.n; ++j) s ^= MUL16[c.G[i][j]][CONJ16[v[j]]];
            if (s != 0) { cerr << "Witness not in C^{perp_H}: " << c.id << "\n"; return 6; }
        }
        auto M = c.G; M.push_back(v);
        if (rank_gf16(M) != c.r + 1) { cerr << "Witness in C: " << c.id << "\n"; return 7; }
        double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("[OK] %-12s: HSO [%2d,%2d]_16 -> pure [[%2d,%2d,%d]]_4 (zero-sym exact: wt<%d=NONE; witness in C^perp_H\\C wt=%d; %.3fs)\n",
               c.id.c_str(), c.n, c.r, c.n, c.kq, c.d, c.d, c.d, el);
    }
    // Fail-closed mutation control 1: W = d on q4_23_13_d5 MUST find a dependency
    if (has_no_dual_weight_le(first_code.G, first_code.d)) {
        cerr << "Mutation control 1 FAILED (should find weight-d dependency)\n";
        return 8;
    }
    // Fail-closed mutation control 2: corrupting G[0][0] MUST break HSO
    auto G_bad = first_code.G;
    G_bad[0][0] ^= 1;
    if (check_hso(G_bad)) {
        cerr << "Mutation control 2 FAILED (should detect HSO break)\n";
        return 9;
    }
    double tot = chrono::duration<double>(chrono::steady_clock::now() - t_all).count();
    printf("[OK] 2/2 fail-closed mutation controls (W=d dependency detection, HSO break detection) passed.\n");
    printf("ALL 9/9 CODES ZERO-SYMMETRY EXACTLY CERTIFIED IN %.3fs\n", tot);
    return 0;
}
