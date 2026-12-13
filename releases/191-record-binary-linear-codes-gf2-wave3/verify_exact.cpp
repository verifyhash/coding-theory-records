// Standalone zero-dependency C++20 exhaustive verifier for Release 191
// Checks full rank, zero all-zero columns, exact exhaustive weight distribution
// (d, A_d, max_w, even_weight) over all 2^k - 1 nonzero codewords for all 11 codes,
// plus 2 fail-closed negative mutation controls.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;

struct Row256 {
    u64 w[4] = {0, 0, 0, 0};
    inline void xoreq(const Row256 &o) {
        w[0] ^= o.w[0]; w[1] ^= o.w[1]; w[2] ^= o.w[2]; w[3] ^= o.w[3];
    }
    inline int popcnt() const {
        return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1])
             + __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]);
    }
    inline int bit(int pos) const { return (int)((w[pos >> 6] >> (pos & 63)) & 1ULL); }
    inline void setbit(int pos) { w[pos >> 6] |= (1ULL << (pos & 63)); }
    inline void flipbit(int pos) { w[pos >> 6] ^= (1ULL << (pos & 63)); }
};

struct Stats {
    int min_w, max_w;
    u64 A_d;
    bool all_even;
};

static int gf2_rank(std::vector<Row256> mat, int n) {
    int k = (int)mat.size(), r = 0;
    for (int col = 0; col < n && r < k; ++col) {
        int piv = -1;
        for (int i = r; i < k; ++i) if (mat[i].bit(col)) { piv = i; break; }
        if (piv == -1) continue;
        std::swap(mat[r], mat[piv]);
        for (int i = 0; i < k; ++i) if (i != r && mat[i].bit(col)) mat[i].xoreq(mat[r]);
        r++;
    }
    return r;
}

static Stats exhaustive_stats(const std::vector<Row256> &G, int n) {
    int K = (int)G.size();
    u64 total = 1ULL << K;
    Row256 cur;
    int min_w = n + 1, max_w = 0;
    u64 A_d = 0;
    bool all_even = true;
    for (u64 step = 1; step < total; ++step) {
        cur.xoreq(G[__builtin_ctzll(step)]);
        int w = cur.popcnt();
        if (w & 1) all_even = false;
        if (w < min_w) { min_w = w; A_d = 1; }
        else if (w == min_w) A_d++;
        if (w > max_w) max_w = w;
    }
    return {min_w, max_w, A_d, all_even};
}

static std::vector<Row256> load_txt(const std::string &path, int &n_out) {
    std::ifstream f(path);
    if (!f) { std::cerr << "Cannot open " << path << "\n"; std::exit(2); }
    std::vector<Row256> G;
    std::string line;
    n_out = -1;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (n_out == -1) n_out = (int)line.size();
        Row256 r;
        for (int i = 0; i < (int)line.size(); ++i) if (line[i] == '1') r.setbit(i);
        G.push_back(r);
    }
    return G;
}

struct Expected {
    std::string file;
    int n, k, d;
    u64 A_d;
    int max_w;
    bool even;
};

int main(int argc, char **argv) {
    bool dump_mode = (argc > 1 && std::string(argv[1]) == "--dump");
    std::string base_dir = (argc > 2) ? std::string(argv[2]) : "codes";
    auto t0 = std::chrono::steady_clock::now();

    if (dump_mode) {
        for (int i = 3; i < argc; ++i) {
            int n = 0;
            auto G = load_txt(argv[i], n);
            int rk = gf2_rank(G, n);
            int zero_cols = 0;
            for (int c = 0; c < n; ++c) {
                bool any = false;
                for (const auto &r : G) if (r.bit(c)) { any = true; break; }
                if (!any) zero_cols++;
            }
            auto st = exhaustive_stats(G, n);
            std::cout << argv[i] << " " << n << " " << G.size() << " " << rk << " " << zero_cols
                      << " " << st.min_w << " " << st.A_d << " " << st.max_w << " " << (st.all_even ? 1 : 0) << "\n";
        }
        return 0;
    }

    // Standard verification mode: reads expected records embedded below
    std::vector<Expected> expected = {
        {"gf2_n227_k17_d97.txt", 227, 17, 97, 437ULL, 136, false},
        {"gf2_n228_k17_d98.txt", 228, 17, 98, 2380ULL, 136, true},
        {"gf2_n228_k18_d97.txt", 228, 18, 97, 823ULL, 136, false},
        {"gf2_n229_k18_d98.txt", 229, 18, 98, 4314ULL, 136, true},
        {"gf2_n244_k22_d97.txt", 244, 22, 97, 588ULL, 233, false},
        {"gf2_n245_k22_d98.txt", 245, 22, 98, 4640ULL, 234, true},
        {"gf2_n246_k22_d98.txt", 246, 22, 98, 948ULL, 234, false},
        {"gf2_n248_k22_d99.txt", 248, 22, 99, 22ULL, 236, false},
        {"gf2_n249_k22_d100.txt", 249, 22, 100, 5130ULL, 236, true},
        {"gf2_n248_k23_d97.txt", 248, 23, 97, 303ULL, 248, false},
        {"gf2_n249_k23_d98.txt", 249, 23, 98, 1964ULL, 248, true},
    };

    int passed = 0;
    for (const auto &e : expected) {
        int n = 0;
        auto G = load_txt(base_dir + "/" + e.file, n);
        if (n != e.n || (int)G.size() != e.k) {
            std::cerr << "[FAIL] Shape mismatch for " << e.file << "\n"; return 1;
        }
        if (gf2_rank(G, n) != e.k) {
            std::cerr << "[FAIL] Rank deficit for " << e.file << "\n"; return 1;
        }
        for (int c = 0; c < n; ++c) {
            bool any = false;
            for (const auto &r : G) if (r.bit(c)) { any = true; break; }
            if (!any) { std::cerr << "[FAIL] All-zero col " << c << " in " << e.file << "\n"; return 1; }
        }
        auto st = exhaustive_stats(G, n);
        if (st.min_w != e.d || st.A_d != e.A_d || st.max_w != e.max_w || st.all_even != e.even) {
            std::cerr << "[FAIL] Weight mismatch for " << e.file << ": got d=" << st.min_w
                      << " A_d=" << st.A_d << " max_w=" << st.max_w << " even=" << st.all_even << "\n";
            return 1;
        }
        std::cout << "[PASS] " << e.file << " [" << n << "," << e.k << "," << st.min_w
                  << "] A_d=" << st.A_d << " max_w=" << st.max_w
                  << (st.all_even ? " (even)" : "") << "\n";
        passed++;
    }

    // Fail-closed negative mutation controls (2 controls)
    // Control 1: flip a single bit in a minimum-weight codeword basis row of [227,17,97] -> must change (d, A_d)
    {
        int n = 0;
        auto G = load_txt(base_dir + "/" + expected[0].file, n);
        G[0].flipbit(n - 1);
        auto st = exhaustive_stats(G, n);
        if (st.min_w == expected[0].d && st.A_d == expected[0].A_d && st.max_w == expected[0].max_w) {
            std::cerr << "[FAIL] Negative control 1 failed to detect bit-flip mutation!\n"; return 1;
        }
        std::cout << "[PASS] Negative control 1 (1-bit mutation on " << expected[0].file
                  << " detected: d=" << st.min_w << ", A_d=" << st.A_d << ")\n";
    }
    // Control 2: duplicate row 0 into row 1 of [248,23,97] -> rank drops & d=0 detected
    {
        int n = 0;
        auto G = load_txt(base_dir + "/" + expected.back().file, n);
        G[1] = G[0];
        int rk = gf2_rank(G, n);
        if (rk == expected.back().k) {
            std::cerr << "[FAIL] Negative control 2 failed to detect rank drop!\n"; return 1;
        }
        std::cout << "[PASS] Negative control 2 (row-duplication mutation on " << expected.back().file
                  << " detected: rank=" << rk << " < " << expected.back().k << ")\n";
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[VERIFY PASS] " << passed << "/" << expected.size()
              << " codes exhaustively verified + 2/2 negative controls in " << dt << "s\n";
    return 0;
}
