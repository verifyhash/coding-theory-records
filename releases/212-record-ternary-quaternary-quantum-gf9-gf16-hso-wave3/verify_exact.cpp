// Standalone C++20 Zero-Symmetry Exhaustive Verifier for VerifyHash Release #212
// Verifies exact GF(9) and GF(16) field arithmetic, rank(G) = r, Hermitian self-orthogonality
// G * G^dagger = 0, explicit pure weight-d dual witnesses, ALL 236,365,008 unreduced
// C(n, d-1) column subsets across all 18 codes (zero symmetry shortcuts), and 2 fail-closed
// negative mutation controls.
//
// Build & run:
//   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static uint8_t ADD9[9][9], SUB9[9][9], MUL9[9][9], INV9[9], CONJ9[9];
static uint8_t MUL16[16][16], INV16[16], CONJ16[16];

static void init_fields() {
    for (int a = 0; a < 9; a++) {
        int a0 = a % 3, a1 = a / 3;
        CONJ9[a] = (uint8_t)(a0 + 3 * ((3 - a1) % 3));
        for (int b = 0; b < 9; b++) {
            int b0 = b % 3, b1 = b / 3;
            ADD9[a][b] = (uint8_t)(((a0 + b0) % 3) + 3 * ((a1 + b1) % 3));
            SUB9[a][b] = (uint8_t)(((a0 - b0 + 3) % 3) + 3 * ((a1 - b1 + 3) % 3));
            int c0 = ((a0 * b0 - a1 * b1) % 3 + 3) % 3;
            int c1 = (a0 * b1 + a1 * b0) % 3;
            MUL9[a][b] = (uint8_t)(c0 + 3 * c1);
        }
    }
    INV9[0] = 0;
    for (int a = 1; a < 9; a++)
        for (int b = 1; b < 9; b++)
            if (MUL9[a][b] == 1) INV9[a] = (uint8_t)b;

    for (int a = 0; a < 16; a++) {
        for (int b = 0; b < 16; b++) {
            int r = 0, aa = a, bb = b;
            for (int t = 0; t < 4; t++) {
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
    for (int a = 1; a < 16; a++)
        for (int b = 1; b < 16; b++)
            if (MUL16[a][b] == 1) INV16[a] = (uint8_t)b;
    for (int a = 0; a < 16; a++) {
        uint8_t a2 = MUL16[a][a];
        CONJ16[a] = MUL16[a2][a2];
    }
}

struct FieldOps {
    int q2;
    inline uint8_t add(uint8_t a, uint8_t b) const { return q2 == 9 ? ADD9[a][b] : (uint8_t)(a ^ b); }
    inline uint8_t sub(uint8_t a, uint8_t b) const { return q2 == 9 ? SUB9[a][b] : (uint8_t)(a ^ b); }
    inline uint8_t mul(uint8_t a, uint8_t b) const { return q2 == 9 ? MUL9[a][b] : MUL16[a][b]; }
    inline uint8_t inv(uint8_t a) const { return q2 == 9 ? INV9[a] : INV16[a]; }
    inline uint8_t conj(uint8_t a) const { return q2 == 9 ? CONJ9[a] : CONJ16[a]; }
};

struct Mat {
    int q2, r, n;
    uint8_t col[68][24];
};

static Mat load_mat(const string& path, int q2, int r, int n) {
    Mat G; G.q2 = q2; G.r = r; G.n = n;
    memset(G.col, 0, sizeof(G.col));
    ifstream in(path);
    if (!in) { cerr << "Cannot open " << path << "\n"; exit(1); }
    string line;
    int row = 0;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        stringstream ss(line);
        for (int c = 0; c < n; c++) {
            int v; ss >> v;
            assert(0 <= v && v < q2);
            G.col[c][row] = (uint8_t)v;
        }
        row++;
    }
    assert(row == r);
    return G;
}

static bool verify_hso(const Mat& G) {
    FieldOps F{G.q2};
    for (int i = 0; i < G.r; i++) {
        for (int j = i; j < G.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < G.n; c++) s = F.add(s, F.mul(G.col[c][i], F.conj(G.col[c][j])));
            if (s != 0) return false;
        }
    }
    return true;
}

static int compute_rank(const Mat& G, const vector<uint8_t>* extra_row = nullptr) {
    FieldOps F{G.q2};
    int rows = G.r + (extra_row ? 1 : 0);
    vector<vector<uint8_t>> A(rows, vector<uint8_t>(G.n, 0));
    for (int i = 0; i < G.r; i++)
        for (int c = 0; c < G.n; c++) A[i][c] = G.col[c][i];
    if (extra_row) A[G.r] = *extra_row;
    int rk = 0;
    for (int c = 0; c < G.n && rk < rows; c++) {
        int piv = -1;
        for (int i = rk; i < rows; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rk], A[piv]);
        uint8_t inv = F.inv(A[rk][c]);
        for (int j = c; j < G.n; j++) A[rk][j] = F.mul(A[rk][j], inv);
        for (int i = rk + 1; i < rows; i++) {
            if (!A[i][c]) continue;
            uint8_t f = A[i][c];
            for (int j = c; j < G.n; j++) A[i][j] = F.sub(A[i][j], F.mul(f, A[rk][j]));
        }
        rk++;
    }
    return rk;
}

struct ZeroSymChecker {
    const Mat* G;
    FieldOps F;
    int r, n;
    uint8_t basis[18][24];
    int piv_row[18];
    long long leaves = 0;

    inline bool try_insert(int depth, int col_idx) {
        uint8_t v[24];
        memcpy(v, G->col[col_idx], r);
        for (int d = 0; d < depth; d++) {
            uint8_t f = v[piv_row[d]];
            if (f) {
                const uint8_t* b = basis[d];
                for (int i = 0; i < r; i++) v[i] = F.sub(v[i], F.mul(f, b[i]));
            }
        }
        int pr = -1;
        for (int i = 0; i < r; i++) if (v[i]) { pr = i; break; }
        if (pr < 0) return false;
        uint8_t inv = F.inv(v[pr]);
        uint8_t* dst = basis[depth];
        for (int i = 0; i < r; i++) dst[i] = F.mul(v[i], inv);
        piv_row[depth] = pr;
        return true;
    }

    bool dfs(int depth, int start_c, int target_s, const atomic<bool>& failed) {
        if (depth == target_s) { leaves++; return true; }
        if (depth <= 2 && failed.load(memory_order_relaxed)) return false;
        int limit = n - (target_s - depth);
        for (int c = start_c; c <= limit; c++) {
            if (!try_insert(depth, c)) return false;
            if (!dfs(depth + 1, c + 1, target_s, failed)) return false;
        }
        return true;
    }
};

static pair<bool, long long> check_all_subsets(const Mat& G, int s) {
    atomic<bool> failed(false);
    long long total_leaves = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_leaves)
    for (int c0 = 0; c0 <= G.n - s; c0++) {
        if (failed.load(memory_order_relaxed)) continue;
        ZeroSymChecker chk;
        chk.G = &G; chk.F = FieldOps{G.q2}; chk.r = G.r; chk.n = G.n;
        if (!chk.try_insert(0, c0) || !chk.dfs(1, c0 + 1, s, failed)) {
            failed.store(true, memory_order_relaxed);
        }
        total_leaves += chk.leaves;
    }
    return {!failed.load(), total_leaves};
}

struct CodeSpec {
    const char* file;
    int q2, q0, n, k, r, d;
    long long expected_subsets;
    vector<pair<int,int>> witness;
};

int main() {
    init_fields();
    vector<CodeSpec> specs = {
        {"codes/gf9_hso_23_3_d8.txt", 9, 3, 23, 3, 10, 8, 245157LL, {{6, 1}, {7, 3}, {8, 5}, {9, 1}, {11, 5}, {18, 5}, {19, 8}, {21, 1}}},
        {"codes/gf9_hso_33_5_d10.txt", 9, 3, 33, 5, 14, 10, 38567100LL, {{12, 2}, {13, 6}, {14, 6}, {17, 1}, {18, 3}, {19, 3}, {21, 2}, {23, 2}, {26, 1}, {28, 1}}},
        {"codes/gf9_hso_35_9_d9.txt", 9, 3, 35, 9, 13, 9, 23535820LL, {{2, 5}, {3, 2}, {4, 7}, {5, 1}, {6, 6}, {11, 1}, {15, 3}, {17, 3}, {20, 1}}},
        {"codes/gf16_hso_26_4_d9.txt", 16, 4, 26, 4, 11, 9, 1562275LL, {{2, 12}, {3, 8}, {4, 5}, {5, 2}, {6, 12}, {8, 7}, {10, 2}, {12, 11}, {20, 1}}},
        {"codes/gf16_hso_26_10_d7.txt", 16, 4, 26, 10, 8, 7, 230230LL, {{7, 8}, {8, 12}, {9, 4}, {10, 1}, {11, 14}, {18, 4}, {23, 1}}},
        {"codes/gf16_hso_26_16_d5.txt", 16, 4, 26, 16, 5, 5, 14950LL, {{2, 8}, {3, 7}, {4, 14}, {6, 6}, {23, 1}}},
        {"codes/gf16_hso_27_1_d11.txt", 16, 4, 27, 1, 13, 11, 8436285LL, {{10, 4}, {11, 3}, {12, 3}, {15, 12}, {16, 6}, {17, 3}, {19, 10}, {20, 1}, {22, 11}, {24, 6}, {26, 1}}},
        {"codes/gf16_hso_27_5_d9.txt", 16, 4, 27, 5, 11, 9, 2220075LL, {{0, 6}, {1, 7}, {2, 1}, {3, 6}, {4, 7}, {5, 1}, {6, 6}, {7, 7}, {8, 1}}},
        {"codes/gf16_hso_28_6_d9.txt", 16, 4, 28, 6, 11, 9, 3108105LL, {{1, 4}, {2, 10}, {3, 9}, {4, 3}, {5, 11}, {6, 3}, {7, 12}, {13, 1}, {17, 1}}},
        {"codes/gf16_hso_31_21_d5.txt", 16, 4, 31, 21, 5, 5, 31465LL, {{1, 5}, {2, 11}, {3, 12}, {5, 3}, {9, 1}}},
        {"codes/gf16_hso_36_16_d8.txt", 16, 4, 36, 16, 10, 8, 8347680LL, {{6, 9}, {7, 9}, {8, 14}, {9, 3}, {11, 5}, {15, 8}, {19, 1}, {23, 1}}},
        {"codes/gf16_hso_39_15_d9.txt", 16, 4, 39, 15, 12, 9, 61523748LL, {{15, 13}, {16, 7}, {17, 6}, {18, 4}, {19, 15}, {23, 10}, {28, 3}, {34, 13}, {37, 1}}},
        {"codes/gf16_hso_53_41_d5.txt", 16, 4, 53, 41, 6, 5, 292825LL, {{0, 13}, {1, 15}, {2, 7}, {3, 4}, {6, 1}}},
        {"codes/gf16_hso_55_39_d6.txt", 16, 4, 55, 39, 8, 6, 3478761LL, {{3, 1}, {4, 13}, {5, 14}, {6, 12}, {16, 13}, {48, 1}}},
        {"codes/gf16_hso_56_40_d6.txt", 16, 4, 56, 40, 8, 6, 3819816LL, {{0, 1}, {1, 7}, {2, 7}, {3, 6}, {5, 6}, {9, 1}}},
        {"codes/gf16_hso_57_37_d7.txt", 16, 4, 57, 37, 10, 7, 36288252LL, {{2, 1}, {3, 11}, {4, 6}, {5, 10}, {17, 9}, {39, 6}, {47, 1}}},
        {"codes/gf16_hso_57_41_d6.txt", 16, 4, 57, 41, 8, 6, 4187106LL, {{1, 1}, {2, 7}, {3, 7}, {4, 6}, {6, 6}, {10, 1}}},
        {"codes/gf16_hso_58_38_d7.txt", 16, 4, 58, 38, 10, 7, 40475358LL, {{3, 1}, {4, 6}, {5, 1}, {8, 1}, {15, 6}, {16, 6}, {18, 1}}},
    };

    auto t0 = chrono::steady_clock::now();
    long long grand_total = 0;
    Mat first_g9, first_g16;
    bool got9 = false, got16 = false;

    for (const auto& sp : specs) {
        Mat G = load_mat(sp.file, sp.q2, sp.r, sp.n);
        if (sp.q2 == 9 && !got9) { first_g9 = G; got9 = true; }
        if (sp.q2 == 16 && !got16) { first_g16 = G; got16 = true; }

        assert(compute_rank(G) == sp.r);
        assert(verify_hso(G));

        // Verify explicit pure weight-d dual witness v* in C^{perp_H} \ C
        FieldOps F{sp.q2};
        assert((int)sp.witness.size() == sp.d);
        vector<uint8_t> v(sp.n, 0);
        for (auto [idx, val] : sp.witness) {
            assert(0 <= idx && idx < sp.n && 1 <= val && val < sp.q2 && v[idx] == 0);
            v[idx] = (uint8_t)val;
        }
        for (int i = 0; i < sp.r; i++) {
            uint8_t acc = 0;
            for (auto [idx, val] : sp.witness) acc = F.add(acc, F.mul(G.col[idx][i], F.conj((uint8_t)val)));
            assert(acc == 0);
        }
        assert(compute_rank(G, &v) == sp.r + 1);

        // Exhaustive zero-symmetry independence over ALL C(n, d-1) column subsets
        auto [ok, leaves] = check_all_subsets(G, sp.d - 1);
        assert(ok && leaves == sp.expected_subsets);
        grand_total += leaves;
        cout << "[PASS ZERO-SYM] [[" << sp.n << "," << sp.k << "," << sp.d << "]]_" << sp.q0
             << " | HSO=0 rk=" << sp.r << " | pure witness wt=" << sp.d
             << " | ALL " << leaves << " (" << (sp.d - 1) << ")-subsets INDEP\n" << flush;
    }

    // Two mandatory fail-closed negative mutation controls
    Mat bad9 = first_g9;
    bad9.col[bad9.n - 1][bad9.r - 1] = ADD9[bad9.col[bad9.n - 1][bad9.r - 1]][1];
    assert(!verify_hso(bad9));

    Mat bad16 = first_g16;
    bad16.col[bad16.n - 1][bad16.r - 1] ^= 1;
    assert(!verify_hso(bad16));

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "\n[PASS] 2/2 negative mutation controls rejected.\n";
    cout << "ALL " << specs.size() << " CODES 100% ZERO-SYMMETRY CERTIFIED ("
         << grand_total << " unreduced subsets in " << fixed << setprecision(2) << dt << "s).\n";
    return 0;
}
