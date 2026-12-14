// Standalone ZERO-SYMMETRY, ZERO-SHORTCUT C++20 Verifier for Release #195 (GF(64) HSO Codes)
// Build: g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static uint8_t MUL64[64][64], INV64[64], CONJ64[64], EXP64[128], LOG64[64];

static void init_gf64() {
    const int POLY = 0x5b; // a^6 + a^4 + a^3 + a + 1 (Conway polynomial)
    int x = 1;
    LOG64[0] = 255;
    for (int i = 0; i < 63; i++) {
        EXP64[i] = EXP64[i + 63] = (uint8_t)x;
        LOG64[x] = (uint8_t)i;
        x <<= 1;
        if (x & 64) x ^= POLY;
    }
    for (int a = 0; a < 64; a++) {
        INV64[a] = a ? EXP64[63 - LOG64[a]] : 0;
        CONJ64[a] = a ? EXP64[(LOG64[a] * 8) % 63] : 0;
        for (int b = 0; b < 64; b++)
            MUL64[a][b] = (a && b) ? EXP64[LOG64[a] + LOG64[b]] : 0;
    }
}

struct Mat {
    int r, n;
    uint8_t col[40][16];
};

static Mat load_mat(const string& path, int r, int n) {
    ifstream in(path);
    if (!in) { cerr << "Cannot open " << path << "\n"; exit(1); }
    Mat G; G.r = r; G.n = n;
    memset(G.col, 0, sizeof(G.col));
    string line;
    int row = 0;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        stringstream ss(line);
        for (int c = 0; c < n; c++) { int v; ss >> v; G.col[c][row] = (uint8_t)v; }
        row++;
    }
    assert(row == r);
    return G;
}

static bool verify_hso(const Mat& G) {
    for (int i = 0; i < G.r; i++)
        for (int j = i; j < G.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < G.n; c++) s ^= MUL64[G.col[c][i]][CONJ64[G.col[c][j]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(const Mat& G) {
    uint8_t a[16][40];
    for (int i = 0; i < G.r; i++)
        for (int c = 0; c < G.n; c++) a[i][c] = G.col[c][i];
    int rk = 0;
    for (int c = 0; c < G.n && rk < G.r; c++) {
        int p = -1;
        for (int i = rk; i < G.r; i++) if (a[i][c]) { p = i; break; }
        if (p < 0) continue;
        if (p != rk) for (int j = c; j < G.n; j++) swap(a[p][j], a[rk][j]);
        uint8_t inv = INV64[a[rk][c]];
        for (int i = rk + 1; i < G.r; i++) {
            if (!a[i][c]) continue;
            uint8_t f = MUL64[a[i][c]][inv];
            for (int j = c; j < G.n; j++) a[i][j] ^= MUL64[f][a[rk][j]];
        }
        rk++;
    }
    return rk;
}

static uint64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    uint64_t r = 1;
    for (int i = 1; i <= k; i++) r = r * (n - i + 1) / i;
    return r;
}

// 100% ZERO-SYMMETRY exhaustive check of ALL C(n, s) subsets of columns of G
static pair<bool, uint64_t> check_all_s_zero_sym(const Mat& G, int s) {
    int r = G.r, n = G.n;
    vector<pair<int,int>> jobs;
    for (int c0 = 0; c0 <= n - s; c0++)
        for (int c1 = c0 + 1; c1 <= n - s + 1; c1++)
            jobs.push_back({c0, c1});

    atomic<bool> dep(false);
    uint64_t checked = 0;

    #pragma omp parallel reduction(+:checked)
    {
        uint8_t basis[16][16];
        int piv[16];

        auto insert_col = [&](int depth, int col_idx) -> bool {
            uint8_t v[16];
            memcpy(v, G.col[col_idx], r);
            for (int d = 0; d < depth; d++) {
                uint8_t f = v[piv[d]];
                if (f) {
                    const uint8_t* b = basis[d];
                    for (int i = 0; i < r; i++) v[i] ^= MUL64[f][b[i]];
                }
            }
            int pr = -1;
            for (int i = 0; i < r; i++) if (v[i]) { pr = i; break; }
            if (pr < 0) return false;
            uint8_t inv = INV64[v[pr]];
            uint8_t* dst = basis[depth];
            for (int i = 0; i < r; i++) dst[i] = MUL64[v[i]][inv];
            piv[depth] = pr;
            return true;
        };

        function<void(int, int)> dfs = [&](int depth, int start_c) {
            if (dep.load(memory_order_relaxed)) return;
            if (depth == s) { checked++; return; }
            int lim = n - (s - depth);
            for (int c = start_c; c <= lim; c++) {
                if (dep.load(memory_order_relaxed)) return;
                if (!insert_col(depth, c)) { dep.store(true, memory_order_relaxed); return; }
                dfs(depth + 1, c + 1);
            }
        };

        #pragma omp for schedule(dynamic, 1)
        for (size_t ji = 0; ji < jobs.size(); ji++) {
            if (dep.load(memory_order_relaxed)) continue;
            if (!insert_col(0, jobs[ji].first) || !insert_col(1, jobs[ji].second)) {
                dep.store(true, memory_order_relaxed);
                continue;
            }
            dfs(2, jobs[ji].second + 1);
        }
    }
    return {!dep.load(), checked};
}

int main() {
    init_gf64();
    struct Spec { const char* file; int n, k, r, d; };
    vector<Spec> specs = {
        {"codes/gf64_hso_23_7_d8.txt",  23,  7,  8,  8},
        {"codes/gf64_hso_27_1_d12.txt", 27,  1, 13, 12},
        {"codes/gf64_hso_30_10_d9.txt", 30, 10, 10,  9},
        {"codes/gf64_hso_33_13_d9.txt", 33, 13, 10,  9},
        {"codes/gf64_hso_35_11_d10.txt",35, 11, 12, 10},
    };

    auto t0 = chrono::steady_clock::now();
    uint64_t grand = 0;
    for (auto& sp : specs) {
        Mat G = load_mat(sp.file, sp.r, sp.n);
        assert(compute_rank(G) == sp.r);
        assert(verify_hso(G));
        auto [ok_dm1, cnt] = check_all_s_zero_sym(G, sp.d - 1);
        uint64_t exp_cnt = comb(sp.n, sp.d - 1);
        assert(ok_dm1 && cnt == exp_cnt);
        auto [ok_d, _] = check_all_s_zero_sym(G, sp.d);
        assert(!ok_d); // confirms exact d^perp == sp.d
        grand += cnt;
        cout << "[VERIFY PASS] [[" << sp.n << "," << sp.k << "," << sp.d << "]]_8"
             << " | rank=" << sp.r << " HSO=OK"
             << " | exact d^perp=" << sp.d
             << " | zero-sym subsets=" << cnt << "\n" << flush;
    }

    // Two mandatory fail-closed negative controls
    Mat G0 = load_mat(specs[0].file, specs[0].r, specs[0].n);
    Mat G_bad_hso = G0; G_bad_hso.col[0][0] ^= 1;
    assert(!verify_hso(G_bad_hso));
    Mat G_bad_d = G0;
    for (int i = 0; i < G0.r; i++) G_bad_d.col[1][i] = G_bad_d.col[0][i];
    auto [ok_bad, _c] = check_all_s_zero_sym(G_bad_d, 2);
    assert(!ok_bad);
    cout << "[NEGATIVE CONTROLS PASS] 2/2 mutated matrices rejected cleanly.\n";

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "[ALL PASS] 5/5 codes verified zero-symmetry (" << grand << " subsets) in "
         << fixed << setprecision(3) << dt << "s.\n";
    return 0;
}
