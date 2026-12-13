// Standalone Zero-Dependency Zero-Symmetry C++20 Verifier for all 16 GF(25) HSO Quantum Codes
// Build & run: g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
// (Also compiles without -fopenmp as a single-threaded C++20 binary.)
// Verifies ALL 16 explicit codes with ZERO symmetry assumptions over all C(n, d-1) column subsets
// (including all 54,627,300 11-subsets of q5_30_2_d12), exact rank, exact HSO, exact weight-d
// dual codeword witness, and 2/2 mandatory fail-closed mutation controls.
#include <bits/stdc++.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;

static uint8_t ADD25[25][25], SUB25[25][25], MUL25[25][25], INV25[25], CONJ25[25];
static uint8_t EXP25[96];
static int8_t  LOG25[25];

static void init_gf25() {
    for (int a = 0; a < 25; a++) {
        int a0 = a % 5, a1 = a / 5;
        for (int b = 0; b < 25; b++) {
            int b0 = b % 5, b1 = b / 5;
            ADD25[a][b] = ((a0 + b0) % 5) + 5 * ((a1 + b1) % 5);
            SUB25[a][b] = ((a0 - b0 + 5) % 5) + 5 * ((a1 - b1 + 5) % 5);
            int c0 = (a0 * b0 + 3 * a1 * b1) % 5;
            int c1 = (a0 * b1 + a1 * b0 + a1 * b1) % 5;
            MUL25[a][b] = c0 + 5 * c1;
        }
    }
    LOG25[0] = -1; uint8_t cur = 1;
    for (int i = 0; i < 24; i++) {
        EXP25[i] = EXP25[i + 24] = EXP25[i + 48] = EXP25[i + 72] = cur;
        LOG25[cur] = i; cur = MUL25[cur][5];
    }
    INV25[0] = 0; CONJ25[0] = 0;
    for (int a = 1; a < 25; a++) {
        INV25[a] = EXP25[(24 - LOG25[a]) % 24];
        CONJ25[a] = EXP25[(LOG25[a] * 5) % 24];
    }
}

struct Code {
    string id;
    int r, n, k, d;
    vector<vector<uint8_t>> G;
    vector<pair<int, uint8_t>> wit;
};

static Code load_code_json(const string& path) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open " << path << endl; exit(1); }
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    auto get_int = [&](const string& key) -> int {
        size_t pos = s.find("\"" + key + "\"");
        assert(pos != string::npos);
        pos = s.find(':', pos) + 1;
        return stoi(s.substr(pos));
    };
    auto get_str = [&](const string& key) -> string {
        size_t pos = s.find("\"" + key + "\"");
        assert(pos != string::npos);
        pos = s.find('"', s.find(':', pos)) + 1;
        size_t end = s.find('"', pos);
        return s.substr(pos, end - pos);
    };
    Code C;
    C.id = get_str("id");
    C.r = get_int("r"); C.n = get_int("n"); C.k = get_int("k"); C.d = get_int("d");
    auto parse_2d = [&](const string& key) {
        size_t pos = s.find("\"" + key + "\"");
        assert(pos != string::npos);
        pos = s.find('[', pos);
        vector<vector<int>> mat;
        int depth = 0, num = -1;
        vector<int> cur;
        for (size_t i = pos; i < s.size(); i++) {
            char ch = s[i];
            if (ch == '[') { depth++; if (depth == 2) cur.clear(); }
            else if (ch >= '0' && ch <= '9') { num = (num < 0) ? (ch - '0') : (num * 10 + (ch - '0')); }
            else {
                if (num >= 0) { cur.push_back(num); num = -1; }
                if (ch == ']') {
                    if (depth == 2) mat.push_back(cur);
                    depth--;
                    if (depth == 0) break;
                }
            }
        }
        return mat;
    };
    auto gm = parse_2d("generator_matrix");
    assert((int)gm.size() == C.r);
    for (auto& row : gm) {
        assert((int)row.size() == C.n);
        vector<uint8_t> r8(C.n);
        for (int j = 0; j < C.n; j++) r8[j] = (uint8_t)row[j];
        C.G.push_back(r8);
    }
    auto wm = parse_2d("min_weight_dual_witness");
    for (auto& p : wm) C.wit.push_back({p[0], (uint8_t)p[1]});
    return C;
}

static bool verify_hso(const vector<vector<uint8_t>>& G) {
    int r = (int)G.size(), n = (int)G[0].size();
    for (int i = 0; i < r; i++)
        for (int j = i; j < r; j++) {
            uint8_t sum = 0;
            for (int c = 0; c < n; c++) sum = ADD25[sum][MUL25[G[i][c]][CONJ25[G[j][c]]]];
            if (sum) return false;
        }
    return true;
}

static int compute_rank(vector<vector<uint8_t>> A) {
    int rows = (int)A.size(), cols = (int)A[0].size(), rk = 0;
    for (int c = 0; c < cols && rk < rows; c++) {
        int piv = -1;
        for (int i = rk; i < rows; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rk], A[piv]);
        uint8_t invp = INV25[A[rk][c]];
        for (int i = rk + 1; i < rows; i++) {
            uint8_t f = A[i][c]; if (!f) continue;
            f = MUL25[f][invp];
            for (int j = c + 1; j < cols; j++) A[i][j] = SUB25[A[i][j]][MUL25[f][A[rk][j]]];
        }
        rk++;
    }
    return rk;
}

static bool verify_dual_witness(const Code& C) {
    if ((int)C.wit.size() != C.d) return false;
    vector<uint8_t> w(C.n, 0);
    for (auto [pos, val] : C.wit) {
        if (pos < 0 || pos >= C.n || val < 1 || val >= 25 || w[pos]) return false;
        w[pos] = val;
    }
    for (int i = 0; i < C.r; i++) {
        uint8_t sum = 0;
        for (auto [pos, val] : C.wit) sum = ADD25[sum][MUL25[C.G[i][pos]][CONJ25[val]]];
        if (sum) return false;
    }
    auto ext = C.G; ext.push_back(w);
    int rk = compute_rank(ext);
    return (C.k > 0) ? (rk == C.r + 1) : (rk == C.r);
}

static bool check_all_subsets_indep(const vector<vector<uint8_t>>& G, int s, long long& checked) {
    int k = (int)G.size(), n = (int)G[0].size();
    uint8_t col[44][16];
    for (int j = 0; j < n; j++)
        for (int i = 0; i < k; i++) col[j][i] = G[i][j];
    if (s == 1) {
        checked = n;
        for (int j = 0; j < n; j++) {
            bool nz = false;
            for (int i = 0; i < k; i++) if (col[j][i]) { nz = true; break; }
            if (!nz) return false;
        }
        return true;
    }
    vector<pair<int, int>> pairs;
    for (int j0 = 0; j0 <= n - s; j0++)
        for (int j1 = j0 + 1; j1 <= n - s + 1; j1++)
            pairs.push_back({j0, j1});

    atomic<bool> dep_found(false);
    long long total_checked = 0;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_checked)
    for (size_t idx = 0; idx < pairs.size(); idx++) {
        if (dep_found.load(memory_order_relaxed)) continue;
        auto [j0, j1] = pairs[idx];
        uint8_t ns[16][16][16];
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++) ns[0][i][j] = (i == j) ? 1 : 0;

        auto step_col = [&](int d, int j) -> bool {
            int dim = k - d; const uint8_t* cj = col[j];
            uint8_t dots[16]; int piv = -1;
            for (int v = 0; v < dim; v++) {
                uint8_t sum = 0; const uint8_t* nv = ns[d][v];
                for (int r = 0; r < k; r++) sum = ADD25[sum][MUL25[nv[r]][cj[r]]];
                dots[v] = sum; if (sum && piv < 0) piv = v;
            }
            if (piv < 0) return false;
            if (d + 1 == s) return true;
            uint8_t invp = INV25[dots[piv]]; const uint8_t* pv = ns[d][piv];
            int out = 0;
            for (int v = 0; v < dim; v++) {
                if (v == piv) continue;
                uint8_t dv = dots[v]; uint8_t* dst = ns[d + 1][out++]; const uint8_t* src = ns[d][v];
                if (!dv) memcpy(dst, src, k);
                else {
                    uint8_t f = MUL25[dv][invp];
                    for (int r = 0; r < k; r++) dst[r] = SUB25[src[r]][MUL25[f][pv[r]]];
                }
            }
            return true;
        };

        if (!step_col(0, j0)) { dep_found.store(true); continue; }
        if (!step_col(1, j1)) { dep_found.store(true); continue; }
        if (s == 2) { total_checked++; continue; }

        function<void(int, int)> dfs = [&](int d, int start) {
            if (dep_found.load(memory_order_relaxed)) return;
            if (d == s - 1) {
                int dim = k - d;
                for (int j = start; j < n; j++) {
                    total_checked++;
                    const uint8_t* cj = col[j]; bool nonzero = false;
                    for (int v = 0; v < dim; v++) {
                        uint8_t sum = 0; const uint8_t* nv = ns[d][v];
                        for (int r = 0; r < k; r++) sum = ADD25[sum][MUL25[nv[r]][cj[r]]];
                        if (sum) { nonzero = true; break; }
                    }
                    if (!nonzero) { dep_found.store(true); return; }
                }
                return;
            }
            int rem = s - 1 - d;
            for (int j = start; j <= n - 1 - rem; j++) {
                if (!step_col(d, j)) { dep_found.store(true); return; }
                dfs(d + 1, j + 1);
                if (dep_found.load(memory_order_relaxed)) return;
            }
        };
        dfs(2, j1 + 1);
    }
    checked = total_checked;
    return !dep_found.load();
}

int main() {
    init_gf25();
    vector<string> ids = {
        "q5_19_5_d7", "q5_20_0_d10", "q5_20_4_d8",
        "q5_23_3_d9", "q5_23_5_d8", "q5_24_2_d10", "q5_24_4_d9",
        "q5_29_3_d11", "q5_29_5_d10", "q5_29_13_d7",
        "q5_30_2_d12", "q5_30_4_d11", "q5_30_6_d10", "q5_30_12_d8",
        "q5_36_14_d9", "q5_36_20_d7"
    };
    auto t_all = chrono::steady_clock::now();
    Code first_code;
    long long grand_total = 0;
    for (size_t i = 0; i < ids.size(); i++) {
        Code C = load_code_json("codes/" + ids[i] + ".json");
        if (i == 0) first_code = C;
        auto t0 = chrono::steady_clock::now();
        assert(C.k == C.n - 2 * C.r);
        assert(compute_rank(C.G) == C.r);
        assert(verify_hso(C.G));
        assert(verify_dual_witness(C));
        long long checked = 0;
        assert(check_all_subsets_indep(C.G, C.d - 1, checked));
        grand_total += checked;
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cout << "[PASS] " << left << setw(12) << C.id << " [[" << C.n << "," << C.k << "," << C.d
             << "]]_5 | rank=" << C.r << " | HSO=0 | wt(w)=" << C.d
             << " | 0-sym checked " << checked << " subsets in " << fixed << setprecision(3) << dt << "s\n";
    }
    // 2 mandatory must-fail mutation controls
    auto G_bad = first_code.G;
    G_bad[0][0] = ADD25[G_bad[0][0]][1];
    assert(!verify_hso(G_bad));
    auto G_bad2 = first_code.G;
    for (int r = 0; r < first_code.r; r++) G_bad2[r][0] = 0;
    long long tmp = 0;
    assert(!check_all_subsets_indep(G_bad2, 1, tmp));
    double total_dt = chrono::duration<double>(chrono::steady_clock::now() - t_all).count();
    cout << "[PASS] 2/2 must-fail mutation controls rejected cleanly.\n";
    cout << "ALL 16 CODES 100% ZERO-SYMMETRY VERIFIED (" << grand_total << " subsets) in "
         << fixed << setprecision(3) << total_dt << "s.\n";
    return 0;
}
