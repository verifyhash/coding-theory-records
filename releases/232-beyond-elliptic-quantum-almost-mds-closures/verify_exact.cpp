// Independent unreduced exhaustive combinatorial verifier (standard C++20, zero dependencies).
// Build & run: g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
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

struct Field {
    int q, q2;
    uint8_t add[64][64], sub[64][64], mul[64][64], inv[64], conj[64];

    void init(int q_in) {
        q = q_in;
        q2 = q * q;
        memset(add, 0, sizeof(add));
        memset(sub, 0, sizeof(sub));
        memset(mul, 0, sizeof(mul));
        memset(inv, 0, sizeof(inv));
        memset(conj, 0, sizeof(conj));
        if (q == 4) {
            for (int a = 0; a < 16; a++) {
                for (int b = 0; b < 16; b++) {
                    add[a][b] = sub[a][b] = (uint8_t)(a ^ b);
                    int res = 0, aa = a, bb = b;
                    for (int bit = 0; bit < 4; bit++) {
                        if (bb & 1) res ^= aa;
                        aa <<= 1;
                        if (aa & 16) aa ^= 0b10011;
                        bb >>= 1;
                    }
                    mul[a][b] = (uint8_t)res;
                }
            }
        } else {
            int c1 = 1, c0 = (q == 5) ? 3 : 4;
            for (int a = 0; a < q2; a++) {
                int a0 = a % q, a1 = a / q;
                for (int b = 0; b < q2; b++) {
                    int b0 = b % q, b1 = b / q;
                    add[a][b] = (uint8_t)(((a0 + b0) % q) + q * ((a1 + b1) % q));
                    sub[a][b] = (uint8_t)(((a0 - b0 + q) % q) + q * ((a1 - b1 + q) % q));
                    int r0 = (a0 * b0 + a1 * b1 * c0) % q;
                    int r1 = (a0 * b1 + a1 * b0 + a1 * b1 * c1) % q;
                    mul[a][b] = (uint8_t)(r0 + q * r1);
                }
            }
        }
        for (int a = 1; a < q2; a++) {
            for (int b = 1; b < q2; b++)
                if (mul[a][b] == 1) { inv[a] = (uint8_t)b; break; }
            uint8_t pw = 1;
            for (int e = 0; e < q; e++) pw = mul[pw][a];
            conj[a] = pw;
        }
    }

    int rank_matrix(const std::vector<std::vector<uint8_t>>& G) const {
        auto M = G;
        int nrows = (int)M.size(), ncols = (int)M[0].size(), r = 0;
        for (int col = 0; col < ncols && r < nrows; col++) {
            int piv = -1;
            for (int i = r; i < nrows; i++) if (M[i][col]) { piv = i; break; }
            if (piv < 0) continue;
            if (piv != r) std::swap(M[r], M[piv]);
            uint8_t iv = inv[M[r][col]];
            for (int i = r + 1; i < nrows; i++) {
                if (!M[i][col]) continue;
                uint8_t sc = mul[M[i][col]][iv];
                for (int j = col; j < ncols; j++) M[i][j] = sub[M[i][j]][mul[sc][M[r][j]]];
            }
            r++;
        }
        return r;
    }

    bool is_hso(const std::vector<std::vector<uint8_t>>& G) const {
        int r = (int)G.size(), n = (int)G[0].size();
        for (int i = 0; i < r; i++)
            for (int j = 0; j < r; j++) {
                uint8_t s = 0;
                for (int c = 0; c < n; c++) s = add[s][mul[G[i][c]][conj[G[j][c]]]];
                if (s != 0) return false;
            }
        return true;
    }

    bool col_rank4(const uint8_t G[5][80], int c0, int c1, int c2, int c3) const {
        uint8_t a[5][4];
        for (int i = 0; i < 5; i++) {
            a[i][0] = G[i][c0]; a[i][1] = G[i][c1]; a[i][2] = G[i][c2]; a[i][3] = G[i][c3];
        }
        for (int col = 0; col < 4; col++) {
            int piv = -1;
            for (int row = col; row < 5; row++) if (a[row][col]) { piv = row; break; }
            if (piv < 0) return false;
            if (piv != col) for (int j = col; j < 4; j++) std::swap(a[col][j], a[piv][j]);
            uint8_t iv = inv[a[col][col]];
            for (int row = col + 1; row < 5; row++) {
                uint8_t f = a[row][col];
                if (!f) continue;
                uint8_t sc = mul[f][iv];
                for (int j = col + 1; j < 4; j++) a[row][j] = sub[a[row][j]][mul[sc][a[col][j]]];
            }
        }
        return true;
    }
};

struct Spec { const char* path; int q; int n; int k; };

int main() {
    const Spec specs[] = {
        {"codes/q4_27_17_d5.txt", 4, 27, 17},
        {"codes/q5_41_31_d5.txt", 5, 41, 31},
        {"codes/q5_48_38_d5.txt", 5, 48, 38},
        {"codes/q5_49_39_d5.txt", 5, 49, 39},
        {"codes/q7_65_55_d5.txt", 7, 65, 55},
        {"codes/q7_66_56_d5.txt", 7, 66, 56},
        {"codes/q7_72_62_d5.txt", 7, 72, 62},
        {"codes/q7_74_64_d5.txt", 7, 74, 64},
    };
    auto t0 = std::chrono::steady_clock::now();
    uint64_t total_subsets = 0;

    for (const auto& sp : specs) {
        Field F;
        F.init(sp.q);
        std::ifstream ifs(sp.path);
        if (!ifs) { fprintf(stderr, "Cannot open %s\n", sp.path); return 1; }
        std::vector<std::vector<uint8_t>> G;
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            std::vector<uint8_t> row;
            int v;
            while (iss >> v) row.push_back((uint8_t)v);
            if (!row.empty()) G.push_back(row);
        }
        if ((int)G.size() != 5 || (int)G[0].size() != sp.n) {
            fprintf(stderr, "Bad dimensions for %s\n", sp.path); return 1;
        }
        if (F.rank_matrix(G) != 5 || !F.is_hso(G)) {
            fprintf(stderr, "Rank/HSO failed for %s\n", sp.path); return 1;
        }
        uint8_t M[5][80]{};
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < sp.n; j++) M[i][j] = G[i][j];

        uint64_t checked = 0;
        for (int a = 0; a < sp.n; a++)
            for (int b = a + 1; b < sp.n; b++)
                for (int c = b + 1; c < sp.n; c++)
                    for (int d = c + 1; d < sp.n; d++) {
                        if (!F.col_rank4(M, a, b, c, d)) {
                            fprintf(stderr, "Dependent 4-subset (%d,%d,%d,%d) in %s\n", a, b, c, d, sp.path);
                            return 1;
                        }
                        checked++;
                    }
        total_subsets += checked;

        // Fail-closed mutation control on last entry
        G[4][sp.n - 1] = F.add[G[4][sp.n - 1]][1];
        if (F.is_hso(G)) {
            fprintf(stderr, "Mutation control unexpectedly remained HSO for %s\n", sp.path);
            return 1;
        }
        printf("[EXACT PASS] [[%2d, %2d, 5]]_%d | rank=5 HSO=0 | all %llu 4-subsets full rank | mut_reject=OK\n",
               sp.n, sp.k, sp.q, (unsigned long long)checked);
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("\nALL 8 CODES EXHAUSTIVELY CERTIFIED (%llu unreduced 4-subsets) in %.2fs.\n",
           (unsigned long long)total_subsets, el);
    return 0;
}
