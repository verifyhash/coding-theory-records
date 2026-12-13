// Independent zero-dependency, zero-symmetry exact C++20 dual-distance verifier
// for Release #181: GF(64)-linear Hermitian self-orthogonal codes [[n, k, d]]_8.
// Build & run:
//   g++ -O3 -std=c++20 -pthread -o verify_dperp_exact verify_dperp_exact.cpp
//   ./verify_dperp_exact
#include <algorithm>
#include <atomic>
#include <cassert>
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

// Exact GF(64) = F_2[w] / (w^6 + w^4 + w^3 + w + 1), Conway polynomial 0x5B
static constexpr uint8_t GF_POLY = 0x5B;
static uint8_t MUL64[64][64], INV64[64], CONJ64[64];
static uint16_t MUL2[64][4096];

static uint8_t gf_mul_raw(uint8_t a, uint8_t b) {
    uint8_t r = 0;
    while (b) {
        if (b & 1) r ^= a;
        a = uint8_t(a << 1);
        if (a & 64) a ^= GF_POLY;
        b >>= 1;
    }
    return r;
}

static uint8_t gf_pow(uint8_t a, int e) {
    uint8_t r = 1;
    while (e > 0) {
        if (e & 1) r = MUL64[r][a];
        a = MUL64[a][a];
        e >>= 1;
    }
    return r;
}

static void init_gf64() {
    for (int x = 0; x < 64; ++x)
        for (int y = 0; y < 64; ++y)
            MUL64[x][y] = gf_mul_raw(uint8_t(x), uint8_t(y));
    INV64[0] = 0;
    for (int x = 1; x < 64; ++x) {
        for (int y = 1; y < 64; ++y)
            if (MUL64[x][y] == 1) { INV64[x] = uint8_t(y); break; }
        assert(INV64[x] != 0);
    }
    for (int x = 0; x < 64; ++x) CONJ64[x] = gf_pow(uint8_t(x), 8);
    // Verify Conway polynomial and primitive order 63
    uint8_t p = 1;
    bool seen[64] = {};
    for (int i = 0; i < 63; ++i) { seen[p] = true; p = MUL64[p][2]; }
    assert(p == 1);
    int cnt = 0; for (int x = 1; x < 64; ++x) cnt += seen[x];
    assert(cnt == 63);
    assert((gf_pow(2, 6) ^ gf_pow(2, 4) ^ gf_pow(2, 3) ^ 2 ^ 1) == 0);
    for (int x = 0; x < 64; ++x) assert(CONJ64[CONJ64[x]] == x);
    for (int c = 0; c < 64; ++c)
        for (int lo = 0; lo < 64; ++lo)
            for (int hi = 0; hi < 64; ++hi)
                MUL2[c][(hi << 6) | lo] = uint16_t((uint16_t(MUL64[c][hi]) << 6) | MUL64[c][lo]);
}

static int rank_gf64(vector<vector<uint8_t>> M) {
    int r = int(M.size()), n = int(M[0].size());
    int rk = 0;
    for (int col = 0; col < n && rk < r; ++col) {
        int sel = -1;
        for (int i = rk; i < r; ++i) if (M[i][col]) { sel = i; break; }
        if (sel < 0) continue;
        swap(M[sel], M[rk]);
        uint8_t inv = INV64[M[rk][col]];
        for (int c = col; c < n; ++c) M[rk][c] = MUL64[M[rk][c]][inv];
        for (int i = 0; i < r; ++i) {
            if (i == rk || !M[i][col]) continue;
            uint8_t f = M[i][col];
            for (int c = col; c < n; ++c) M[i][c] ^= MUL64[f][M[rk][c]];
        }
        ++rk;
    }
    return rk;
}

static bool check_hso(const vector<vector<uint8_t>>& G) {
    int r = int(G.size()), n = int(G[0].size());
    for (int i = 0; i < r; ++i)
        for (int j = i; j < r; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < n; ++c) s ^= MUL64[G[i][c]][CONJ64[G[j][c]]];
            if (s != 0) return false;
        }
    return true;
}

static bool verify_witness(const vector<vector<uint8_t>>& G, const vector<int>& sup, const vector<int>& vals) {
    int r = int(G.size()), n = int(G[0].size());
    if (sup.empty() || sup.size() != vals.size()) return false;
    vector<bool> used(n, false);
    for (size_t t = 0; t < sup.size(); ++t) {
        if (sup[t] < 0 || sup[t] >= n || used[sup[t]] || vals[t] <= 0 || vals[t] >= 64) return false;
        used[sup[t]] = true;
    }
    for (int i = 0; i < r; ++i) {
        uint8_t s = 0;
        for (size_t t = 0; t < sup.size(); ++t) s ^= MUL64[G[i][sup[t]]][CONJ64[vals[t]]];
        if (s != 0) return false;
    }
    return true;
}

static inline uint64_t pack_norm_u64(uint64_t v, int r) {
    if (!v) return 0;
    uint8_t lead = uint8_t(v & 63ULL);
    if (!lead) {
        int lane = __builtin_ctzll(v) / 6;
        lead = uint8_t((v >> (lane * 6)) & 63ULL);
    }
    const uint16_t* __restrict__ m2 = MUL2[INV64[lead]];
    uint64_t out = m2[v & 4095ULL];
    if (r > 2) out |= uint64_t(m2[(v >> 12) & 4095ULL]) << 12;
    if (r > 4) out |= uint64_t(m2[(v >> 24) & 4095ULL]) << 24;
    if (r > 6) out |= uint64_t(m2[(v >> 36) & 4095ULL]) << 36;
    if (r > 8) out |= uint64_t(m2[(v >> 48) & 4095ULL]) << 48;
    return out;
}

static inline uint64_t hash64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31; return x;
}

struct ExactHashSet {
    vector<uint64_t> keys;
    vector<uint64_t> bloom;
    uint32_t mask;
    bool use_bloom;
    static constexpr uint32_t BMASK = (1U << 27) - 1;
    ExactHashSet(size_t pow2, bool with_bloom = false)
        : keys(pow2, 0), mask(uint32_t(pow2 - 1)), use_bloom(with_bloom) {
        if (with_bloom) bloom.assign(1ULL << 21, 0ULL);
    }
    inline void bloom_add(uint64_t h) {
        uint32_t b1 = uint32_t(h) & BMASK;
        uint32_t b2 = uint32_t(h >> 27) & BMASK;
        bloom[b1 >> 6] |= (1ULL << (b1 & 63));
        bloom[b2 >> 6] |= (1ULL << (b2 & 63));
    }
    inline bool bloom_may(uint64_t h) const {
        uint32_t b1 = uint32_t(h) & BMASK;
        if (!((bloom[b1 >> 6] >> (b1 & 63)) & 1ULL)) return false;
        uint32_t b2 = uint32_t(h >> 27) & BMASK;
        return ((bloom[b2 >> 6] >> (b2 & 63)) & 1ULL) != 0;
    }
    inline bool insert_check(uint64_t k) {
        uint64_t h = hash64(k);
        if (use_bloom) bloom_add(h);
        uint32_t idx = uint32_t(h) & mask;
        while (true) {
            if (keys[idx] == 0) { keys[idx] = k; return false; }
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
    }
    inline bool contains(uint64_t k) const {
        uint64_t h = hash64(k);
        if (use_bloom && !bloom_may(h)) return false;
        uint32_t idx = uint32_t(h) & mask;
        while (true) {
            if (keys[idx] == 0) return false;
            if (keys[idx] == k) return true;
            idx = (idx + 1) & mask;
        }
    }
};

static bool verify_all_r_subsets_mds(const vector<vector<uint8_t>>& G, uint64_t& checked) {
    int r = int(G.size()), n = int(G[0].size());
    vector<int> idx(r);
    for (int i = 0; i < r; ++i) idx[i] = i;
    checked = 0;
    while (true) {
        vector<vector<uint8_t>> sub(r, vector<uint8_t>(r));
        for (int i = 0; i < r; ++i)
            for (int j = 0; j < r; ++j) sub[i][j] = G[i][idx[j]];
        if (rank_gf64(sub) < r) return false;
        ++checked;
        int pos = r - 1;
        while (pos >= 0 && idx[pos] == n - r + pos) --pos;
        if (pos < 0) break;
        ++idx[pos];
        for (int j = pos + 1; j < r; ++j) idx[j] = idx[j - 1] + 1;
    }
    return true;
}

static int exact_dperp_zero_sym(const vector<vector<uint8_t>>& G, int d_exp, int threads) {
    int r = int(G.size()), n = int(G[0].size());
    uint64_t cols[40], col_mul[40][64];
    for (int j = 0; j < n; ++j) {
        uint64_t cv = 0;
        for (int i = 0; i < r; ++i) cv |= uint64_t(G[i][j]) << (6 * i);
        cols[j] = cv;
        col_mul[j][0] = 0;
        for (int c = 1; c < 64; ++c) {
            const uint16_t* m2 = MUL2[c];
            uint64_t out = m2[cv & 4095ULL];
            if (r > 2) out |= uint64_t(m2[(cv >> 12) & 4095ULL]) << 12;
            if (r > 4) out |= uint64_t(m2[(cv >> 24) & 4095ULL]) << 24;
            if (r > 6) out |= uint64_t(m2[(cv >> 36) & 4095ULL]) << 36;
            if (r > 8) out |= uint64_t(m2[(cv >> 48) & 4095ULL]) << 48;
            col_mul[j][c] = out;
        }
    }
    ExactHashSet ht1(1ULL << 12);
    for (int i = 0; i < n; ++i) {
        uint64_t k = pack_norm_u64(cols[i], r);
        if (k == 0) return 1;
        if (ht1.insert_check(k)) return 2;
    }
    if (d_exp <= 2) return 2;
    ExactHashSet ht2(1ULL << 18);
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            for (int a = 1; a < 64; ++a) {
                uint64_t k = pack_norm_u64(cols[i] ^ col_mul[j][a], r);
                if (ht1.contains(k)) return 3;
                if (ht2.insert_check(k)) return 4;
            }
    if (d_exp <= 5) return 5;
    size_t ht3_sz = (n <= 22) ? (1ULL << 24) : (1ULL << 25);
    ExactHashSet ht3(ht3_sz, n > 22);
    for (int i = 0; i < n; ++i) {
        uint64_t ci = cols[i];
        for (int j = i + 1; j < n; ++j) {
            const uint64_t* cmj = col_mul[j];
            for (int a = 1; a < 64; ++a) {
                uint64_t v = ci ^ cmj[a];
                for (int k = j + 1; k < n; ++k) {
                    const uint64_t* cmk = col_mul[k];
                    for (int b = 1; b < 64; ++b) {
                        uint64_t key = pack_norm_u64(v ^ cmk[b], r);
                        if (ht2.contains(key)) return 5;
                        if (d_exp >= 7 && ht3.insert_check(key)) return 6;
                    }
                }
            }
        }
    }
    if (d_exp <= 7) return d_exp;

    vector<pair<int, int>> tasks;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) tasks.emplace_back(i, j);
    atomic<size_t> next_t{0};
    atomic<bool> hit7{false};
    auto worker = [&]() {
        while (!hit7.load(memory_order_relaxed)) {
            size_t tidx = next_t.fetch_add(1, memory_order_relaxed);
            if (tidx >= tasks.size()) break;
            int i = tasks[tidx].first, j = tasks[tidx].second;
            uint64_t ci = cols[i];
            const uint64_t* cmj = col_mul[j];
            for (int a = 1; a < 64 && !hit7.load(memory_order_relaxed); ++a) {
                uint64_t v = ci ^ cmj[a];
                for (int k = j + 1; k < n; ++k) {
                    const uint64_t* cmk = col_mul[k];
                    for (int b = 1; b < 64; ++b) {
                        uint64_t v2 = v ^ cmk[b];
                        for (int l = k + 1; l < n; ++l) {
                            const uint64_t* cml = col_mul[l];
                            for (int c = 1; c < 64; ++c) {
                                if (ht3.contains(pack_norm_u64(v2 ^ cml[c], r))) { hit7.store(true); return; }
                            }
                        }
                    }
                }
            }
        }
    };
    vector<thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    return hit7.load() ? 7 : 8;
}

// Minimal JSON field extractor for codes/*.json
static int extract_int(const string& txt, const string& key) {
    size_t pos = txt.find("\"" + key + "\"");
    assert(pos != string::npos);
    pos = txt.find(':', pos);
    return atoi(txt.c_str() + pos + 1);
}

static vector<int> extract_int_array(const string& txt, const string& key) {
    size_t pos = txt.find("\"" + key + "\"");
    assert(pos != string::npos);
    pos = txt.find('[', pos);
    size_t end = txt.find(']', pos);
    string sub = txt.substr(pos + 1, end - pos - 1);
    for (char& ch : sub) if (ch == ',') ch = ' ';
    istringstream iss(sub);
    vector<int> out;
    int v;
    while (iss >> v) out.push_back(v);
    return out;
}

static vector<vector<uint8_t>> extract_G(const string& txt, int r, int n) {
    size_t pos = txt.find("\"G\"");
    assert(pos != string::npos);
    pos = txt.find('[', pos);
    vector<vector<uint8_t>> G(r, vector<uint8_t>(n, 0));
    size_t cur = pos + 1;
    for (int i = 0; i < r; ++i) {
        size_t lb = txt.find('[', cur);
        size_t rb = txt.find(']', lb);
        string sub = txt.substr(lb + 1, rb - lb - 1);
        for (char& ch : sub) if (ch == ',') ch = ' ';
        istringstream iss(sub);
        for (int j = 0; j < n; ++j) {
            int v; iss >> v; G[i][j] = uint8_t(v);
        }
        cur = rb + 1;
    }
    return G;
}

int main() {
    init_gf64();
    int threads = max(1, int(thread::hardware_concurrency()));
    if (threads > 8) threads = 8;
    vector<string> files = {
        "codes/q8_13_3_d6.json",
        "codes/q8_14_2_d7.json",
        "codes/q8_15_5_d6.json",
        "codes/q8_19_3_d8.json",
        "codes/q8_20_4_d8.json",
        "codes/q8_31_13_d8.json",
    };
    auto t_all = chrono::steady_clock::now();
    vector<vector<uint8_t>> first_G;
    int first_d = 0;

    for (const auto& f : files) {
        auto t0 = chrono::steady_clock::now();
        ifstream in(f);
        if (!in) { cerr << "Cannot open " << f << "\n"; return 1; }
        string txt((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
        int n = extract_int(txt, "n");
        int r = extract_int(txt, "k_hso");
        int k_q = extract_int(txt, "k_quant");
        int d = extract_int(txt, "d_perp");
        assert(k_q == n - 2 * r);
        auto G = extract_G(txt, r, n);
        auto sup = extract_int_array(txt, "support");
        auto vals = extract_int_array(txt, "values");

        if (rank_gf64(G) != r) { cerr << "FAIL rank on " << f << "\n"; return 2; }
        if (!check_hso(G)) { cerr << "FAIL HSO on " << f << "\n"; return 2; }
        if (int(sup.size()) != d || !verify_witness(G, sup, vals)) { cerr << "FAIL witness on " << f << "\n"; return 3; }

        string detail;
        if (d == r + 1) {
            uint64_t cnt = 0;
            if (!verify_all_r_subsets_mds(G, cnt)) { cerr << "FAIL MDS exhaustive on " << f << "\n"; return 3; }
            detail = "exhaustive all " + to_string(cnt) + " " + to_string(r) + "-subsets";
        } else {
            int dp = exact_dperp_zero_sym(G, d, threads);
            if (dp < d) { cerr << "FAIL zero-sym d_perp on " << f << ": got " << dp << "\n"; return 3; }
            detail = "zero-sym exact MITM d_perp>=" + to_string(dp);
        }
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        printf("  [PASS] %-24s | [[%2d, %2d, %d]]_8 (r=%d) | rank=%d/%d HSO=OK wt-%d witness=OK | %s (%.2fs)\n",
               f.c_str(), n, k_q, d, r, r, r, d, detail.c_str(), dt);
        fflush(stdout);
        if (first_G.empty()) { first_G = G; first_d = d; }
    }

    // Fail-closed negative mutation controls
    auto G_mut1 = first_G;
    G_mut1.back().back() ^= 1;
    if (check_hso(G_mut1)) { cerr << "FAIL negative control 1\n"; return 4; }
    auto G_mut2 = first_G;
    for (auto& row : G_mut2) row[1] = row[0];
    if (exact_dperp_zero_sym(G_mut2, first_d, 2) != 2) { cerr << "FAIL negative control 2\n"; return 5; }

    double tot = chrono::duration<double>(chrono::steady_clock::now() - t_all).count();
    printf("ALL %zu/%zu GF(64) HSO CODES ZERO-SYMMETRY EXACTLY VERIFIED (exact d^perp == d) + 2/2 NEGATIVE CONTROLS PASS (%.2fs)\n",
           files.size(), files.size(), tot);
    return 0;
}
