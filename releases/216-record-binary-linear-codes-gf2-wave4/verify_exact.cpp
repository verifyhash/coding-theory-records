// Standalone zero-dependency C++20 exhaustive verifier for Release 216
// (18 record binary linear codes over GF(2), k in {15, 16, 17, 18}).
//
// Compile & run:
//   g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

struct CodeSpec {
    const char* file;
    int n, k, d;
    uint64_t A_d;
    int max_w;
    bool all_even;
    bool mod8;
};

static const CodeSpec SPECS[] = {
    {"codes/gf2_n232_k15_d103.txt", 232, 15, 103, 2236,  136, false, false},
    {"codes/gf2_n233_k15_d104.txt", 233, 15, 104, 5056,  136, true,  true },
    {"codes/gf2_n233_k16_d103.txt", 233, 16, 103, 4016,  136, false, false},
    {"codes/gf2_n234_k16_d104.txt", 234, 16, 104, 9072,  136, true,  true },
    {"codes/gf2_n180_k17_d73.txt",  180, 17,  73, 153,   177, false, false},
    {"codes/gf2_n181_k17_d74.txt",  181, 17,  74, 348,   178, false, false},
    {"codes/gf2_n183_k17_d75.txt",  183, 17,  75, 239,   180, false, false},
    {"codes/gf2_n184_k17_d76.txt",  184, 17,  76, 867,   182, true,  false},
    {"codes/gf2_n229_k17_d99.txt",  229, 17,  99, 2710,  136, false, false},
    {"codes/gf2_n230_k17_d100.txt", 230, 17, 100, 6178,  136, true,  false},
    {"codes/gf2_n232_k17_d101.txt", 232, 17, 101, 4176,  136, false, false},
    {"codes/gf2_n233_k17_d102.txt", 233, 17, 102, 9540,  136, true,  false},
    {"codes/gf2_n230_k18_d99.txt",  230, 18,  99, 4729,  136, false, false},
    {"codes/gf2_n231_k18_d100.txt", 231, 18, 100, 10956, 136, true,  false},
    {"codes/gf2_n233_k18_d101.txt", 233, 18, 101, 7328,  136, false, false},
    {"codes/gf2_n234_k18_d102.txt", 234, 18, 102, 16868, 136, true,  false},
    {"codes/gf2_n243_k18_d105.txt", 243, 18, 105, 3506,  144, false, false},
    {"codes/gf2_n244_k18_d106.txt", 244, 18, 106, 8102,  144, true,  false},
};

static int gf2_rank(std::vector<std::vector<uint64_t>> M, int k, int n) {
    int nw = (n + 63) / 64;
    int r = 0;
    for (int c = 0; c < n && r < k; ++c) {
        int piv = -1;
        for (int i = r; i < k; ++i) {
            if ((M[i][c >> 6] >> (c & 63)) & 1ULL) { piv = i; break; }
        }
        if (piv == -1) continue;
        std::swap(M[r], M[piv]);
        for (int i = 0; i < k; ++i) {
            if (i != r && ((M[i][c >> 6] >> (c & 63)) & 1ULL)) {
                for (int w = 0; w < nw; ++w) M[i][w] ^= M[r][w];
            }
        }
        r++;
    }
    return r;
}

int main() {
    int n_codes = (int)(sizeof(SPECS) / sizeof(SPECS[0]));
    for (int idx = 0; idx < n_codes; ++idx) {
        const auto& s = SPECS[idx];
        std::ifstream f(s.file);
        if (!f) { std::fprintf(stderr, "FAIL: cannot open %s\n", s.file); return 1; }
        int nw = (s.n + 63) / 64;
        std::vector<std::vector<uint64_t>> G;
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            if ((int)line.size() != s.n) { std::fprintf(stderr, "FAIL: bad row length in %s\n", s.file); return 1; }
            std::vector<uint64_t> row(nw, 0);
            for (int c = 0; c < s.n; ++c) {
                if (line[c] == '1') row[c >> 6] |= (1ULL << (c & 63));
                else if (line[c] != '0') { std::fprintf(stderr, "FAIL: bad char in %s\n", s.file); return 1; }
            }
            G.push_back(std::move(row));
        }
        if ((int)G.size() != s.k) { std::fprintf(stderr, "FAIL: row count in %s\n", s.file); return 1; }
        if (gf2_rank(G, s.k, s.n) != s.k) { std::fprintf(stderr, "FAIL: rank < k in %s\n", s.file); return 1; }

        // Check zero all-zero columns
        for (int c = 0; c < s.n; ++c) {
            bool any = false;
            for (int r = 0; r < s.k; ++r) if ((G[r][c >> 6] >> (c & 63)) & 1ULL) { any = true; break; }
            if (!any) { std::fprintf(stderr, "FAIL: zero column %d in %s\n", c, s.file); return 1; }
        }

        // Exhaustive 2^k - 1 Gray-code enumeration
        std::vector<uint64_t> cw(nw, 0);
        int dmin = s.n + 1, maxw = 0;
        uint64_t Ad = 0;
        bool all_even = true, all_mod8 = true;
        uint64_t total = 1ULL << s.k;
        for (uint64_t m = 1; m < total; ++m) {
            int bit = __builtin_ctzll(m);
            int w = 0;
            for (int j = 0; j < nw; ++j) {
                cw[j] ^= G[bit][j];
                w += __builtin_popcountll(cw[j]);
            }
            if (w & 1) all_even = false;
            if (w & 7) all_mod8 = false;
            if (w < dmin) { dmin = w; Ad = 1; }
            else if (w == dmin) { Ad++; }
            if (w > maxw) maxw = w;
        }

        if (dmin != s.d || Ad != s.A_d || maxw != s.max_w || all_even != s.all_even || all_mod8 != s.mod8) {
            std::fprintf(stderr, "FAIL: mismatch on %s: got d=%d A_d=%llu max_w=%d even=%d mod8=%d\n",
                         s.file, dmin, (unsigned long long)Ad, maxw, all_even ? 1 : 0, all_mod8 ? 1 : 0);
            return 1;
        }
        std::printf("[PASS] [%3d, %2d, %3d]_2 | A_d=%6llu max_w=%3d even=%d mod8=%d | %s\n",
                    s.n, s.k, dmin, (unsigned long long)Ad, maxw, all_even ? 1 : 0, all_mod8 ? 1 : 0, s.file);
    }
    std::printf("\nALL %d/%d CODES EXHAUSTIVELY VERIFIED IN C++20!\n", n_codes, n_codes);
    return 0;
}
