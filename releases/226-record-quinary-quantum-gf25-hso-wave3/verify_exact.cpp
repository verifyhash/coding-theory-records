// Standalone C++20 Zero-Symmetry Exhaustive Verifier for VerifyHash Release #226
// Verifies exact GF(25) = F_5[w]/(w^2 + 4w + 2) field arithmetic, rank(G) = r,
// Hermitian self-orthogonality G * G^dagger = 0, explicit pure weight-d dual witnesses,
// ALL 47,091,868 unreduced C(n, d-1) column subsets across all 14 codes
// (zero symmetry shortcuts), and 2 fail-closed negative mutation controls.
//
// Build & run:
//   g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static uint8_t ADD25[25][25], SUB25[25][25], MUL25[25][25], INV25[25], CONJ25[25];

static void init_gf25() {
    for (int a = 0; a < 25; a++) {
        int a0 = a % 5, a1 = a / 5;
        for (int b = 0; b < 25; b++) {
            int b0 = b % 5, b1 = b / 5;
            ADD25[a][b] = (uint8_t)(((a0 + b0) % 5) + 5 * ((a1 + b1) % 5));
            SUB25[a][b] = (uint8_t)(((a0 - b0 + 5) % 5) + 5 * ((a1 - b1 + 5) % 5));
            int c0 = (a0 * b0 + 3 * a1 * b1) % 5;
            int c1 = (a0 * b1 + a1 * b0 + a1 * b1) % 5;
            MUL25[a][b] = (uint8_t)(c0 + 5 * c1);
        }
    }
    INV25[0] = 0;
    for (int a = 1; a < 25; a++)
        for (int b = 1; b < 25; b++)
            if (MUL25[a][b] == 1) INV25[a] = (uint8_t)b;
    for (int a = 0; a < 25; a++) {
        uint8_t a2 = MUL25[a][a];
        uint8_t a4 = MUL25[a2][a2];
        CONJ25[a] = MUL25[a4][a];
    }
}

struct Mat {
    int r, n;
    uint8_t col[64][20];
};

static Mat load_mat(const string& path, int r, int n) {
    Mat G; G.r = r; G.n = n;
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
            assert(0 <= v && v < 25);
            G.col[c][row] = (uint8_t)v;
        }
        row++;
    }
    assert(row == r);
    return G;
}

static bool verify_hso(const Mat& G) {
    for (int i = 0; i < G.r; i++)
        for (int j = i; j < G.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < G.n; c++)
                s = ADD25[s][MUL25[G.col[c][i]][CONJ25[G.col[c][j]]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(const Mat& G, const vector<uint8_t>* extra_row = nullptr) {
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
        uint8_t inv = INV25[A[rk][c]];
        for (int j = c; j < G.n; j++) A[rk][j] = MUL25[A[rk][j]][inv];
        for (int i = rk + 1; i < rows; i++) {
            if (!A[i][c]) continue;
            uint8_t f = A[i][c];
            for (int j = c; j < G.n; j++) A[i][j] = SUB25[A[i][j]][MUL25[f][A[rk][j]]];
        }
        rk++;
    }
    return rk;
}

struct ZeroSymChecker {
    const Mat* G;
    int r, n;
    uint8_t basis[16][20];
    int piv_row[16];
    long long leaves = 0;

    inline bool try_insert(int depth, int col_idx) {
        uint8_t v[20];
        memcpy(v, G->col[col_idx], r);
        for (int d = 0; d < depth; d++) {
            uint8_t f = v[piv_row[d]];
            if (f) {
                const uint8_t* b = basis[d];
                for (int i = 0; i < r; i++) v[i] = SUB25[v[i]][MUL25[f][b[i]]];
            }
        }
        int pr = -1;
        for (int i = 0; i < r; i++) if (v[i]) { pr = i; break; }
        if (pr < 0) return false;
        uint8_t inv = INV25[v[pr]];
        uint8_t* dst = basis[depth];
        for (int i = 0; i < r; i++) dst[i] = MUL25[v[i]][inv];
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

struct Spec {
    string file;
    int n, k, r, d;
    long long expected_subsets;
    vector<pair<int,int>> witness;
};

int main() {
    init_gf25();
    auto t0 = chrono::steady_clock::now();

    vector<Spec> specs = {
        {"codes/gf25_hso_19_7_d6.txt", 19, 7, 6, 6, 11628LL, {{3, 8}, {4, 13}, {5, 23}, {6, 4}, {8, 16}, {10, 1}}},
        {"codes/gf25_hso_20_6_d7.txt", 20, 6, 7, 7, 38760LL, {{3, 4}, {4, 15}, {5, 13}, {6, 15}, {7, 16}, {8, 7}, {13, 1}}},
        {"codes/gf25_hso_23_11_d6.txt", 23, 11, 6, 6, 33649LL, {{3, 5}, {4, 20}, {5, 21}, {6, 4}, {7, 6}, {16, 1}}},
        {"codes/gf25_hso_25_13_d6.txt", 25, 13, 6, 6, 53130LL, {{3, 12}, {4, 12}, {5, 11}, {6, 14}, {7, 24}, {17, 1}}},
        {"codes/gf25_hso_28_10_d8.txt", 28, 10, 9, 8, 1184040LL, {{3, 14}, {4, 20}, {5, 22}, {6, 13}, {7, 5}, {9, 24}, {15, 19}, {21, 1}}},
        {"codes/gf25_hso_32_10_d9.txt", 32, 10, 11, 9, 10518300LL, {{15, 6}, {16, 3}, {17, 1}, {18, 4}, {21, 12}, {22, 23}, {28, 6}, {29, 17}, {31, 1}}},
        {"codes/gf25_hso_33_17_d7.txt", 33, 17, 8, 7, 1107568LL, {{6, 3}, {7, 24}, {8, 7}, {9, 11}, {10, 15}, {13, 4}, {23, 1}}},
        {"codes/gf25_hso_34_12_d9.txt", 34, 12, 11, 9, 18156204LL, {{19, 22}, {21, 24}, {22, 19}, {23, 4}, {26, 1}, {27, 24}, {30, 11}, {31, 2}, {33, 1}}},
        {"codes/gf25_hso_34_14_d8.txt", 34, 14, 10, 8, 5379616LL, {{0, 4}, {1, 1}, {2, 4}, {3, 1}, {4, 4}, {5, 1}, {6, 4}, {7, 1}}},
        {"codes/gf25_hso_37_17_d8.txt", 37, 17, 10, 8, 10295472LL, {{2, 6}, {3, 4}, {4, 14}, {5, 23}, {6, 8}, {7, 16}, {9, 23}, {11, 1}}},
        {"codes/gf25_hso_37_27_d5.txt", 37, 27, 5, 5, 66045LL, {{2, 4}, {3, 8}, {4, 8}, {5, 19}, {6, 1}}},
        {"codes/gf25_hso_38_28_d5.txt", 38, 28, 5, 5, 73815LL, {{0, 19}, {1, 6}, {2, 8}, {3, 1}, {4, 1}}},
        {"codes/gf25_hso_39_29_d5.txt", 39, 29, 5, 5, 82251LL, {{1, 10}, {2, 13}, {3, 5}, {5, 1}, {34, 1}}},
        {"codes/gf25_hso_40_30_d5.txt", 40, 30, 5, 5, 91390LL, {{0, 5}, {1, 20}, {2, 18}, {4, 24}, {37, 1}}},
    };

    long long grand_total = 0;
    Mat first_mat;
    bool have_first = false;

    for (const auto& sp : specs) {
        Mat G = load_mat(sp.file, sp.r, sp.n);
        if (!have_first) { first_mat = G; have_first = true; }
        assert(sp.n - 2 * sp.r == sp.k);
        assert(compute_rank(G) == sp.r);
        assert(verify_hso(G));

        // Verify explicit pure weight-d dual witness
        assert((int)sp.witness.size() == sp.d);
        vector<uint8_t> v(sp.n, 0);
        for (auto [pos, val] : sp.witness) {
            assert(0 <= pos && pos < sp.n && 1 <= val && val < 25 && v[pos] == 0);
            v[pos] = (uint8_t)val;
        }
        for (int i = 0; i < sp.r; i++) {
            uint8_t acc = 0;
            for (auto [pos, val] : sp.witness)
                acc = ADD25[acc][MUL25[G.col[pos][i]][CONJ25[val]]];
            assert(acc == 0);
        }
        assert(compute_rank(G, &v) == sp.r + 1);

        // Zero-symmetry exhaustive check of ALL C(n, d-1) column subsets
        int s = sp.d - 1;
        atomic<bool> failed(false);
        long long total_leaves = 0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_leaves)
        for (int c0 = 0; c0 <= G.n - s; c0++) {
            if (failed.load(memory_order_relaxed)) continue;
            ZeroSymChecker chk;
            chk.G = &G; chk.r = G.r; chk.n = G.n;
            if (!chk.try_insert(0, c0) || !chk.dfs(1, c0 + 1, s, failed)) {
                failed.store(true, memory_order_relaxed);
            }
            total_leaves += chk.leaves;
        }
        assert(!failed.load());
        assert(total_leaves == sp.expected_subsets);
        grand_total += total_leaves;
        cout << "  [CERT] [[" << sp.n << "," << sp.k << "," << sp.d << "]]_5 | "
             << total_leaves << " unreduced subsets + pure wt-" << sp.d << " witness\n" << flush;
    }

    // 2 fail-closed negative mutation controls
    Mat G_mut = first_mat;
    G_mut.col[G_mut.n - 1][G_mut.r - 1] = ADD25[G_mut.col[G_mut.n - 1][G_mut.r - 1]][1];
    assert(!verify_hso(G_mut));
    Mat G_rk = first_mat;
    for (int c = 0; c < G_rk.n; c++) G_rk.col[c][G_rk.r - 1] = G_rk.col[c][0];
    assert(compute_rank(G_rk) < G_rk.r);

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "\nALL 14 CODES CERTIFIED (" << grand_total << " unreduced subsets, 2/2 mutation controls rejected) in "
         << fixed << setprecision(2) << dt << "s.\n";
    return 0;
}
