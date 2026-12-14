// Standalone C++20 100% Zero-Symmetry Exhaustive Verifier for GF(49) HSO Quantum Codes
// Build: g++ -O3 -std=c++20 -fopenmp verify_exact.cpp -o verify_exact && ./verify_exact
// Field: GF(49) = F_7[i] / (i^2 + 1), a0 + 7*a1 <-> a0 + a1*i, conj(a0 + a1*i) = a0 - a1*i.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

static uint8_t ADD49[49][49], SUB49[49][49], MUL49[49][49], INV49[49], CONJ49[49];

static void init_gf49() {
    for (int a = 0; a < 49; a++) {
        int a0 = a % 7, a1 = a / 7;
        CONJ49[a] = (uint8_t)(a0 + 7 * ((7 - a1) % 7));
        for (int b = 0; b < 49; b++) {
            int b0 = b % 7, b1 = b / 7;
            ADD49[a][b] = (uint8_t)(((a0 + b0) % 7) + 7 * ((a1 + b1) % 7));
            SUB49[a][b] = (uint8_t)(((a0 - b0 + 7) % 7) + 7 * ((a1 - b1 + 7) % 7));
            int c0 = ((a0 * b0 - a1 * b1) % 7 + 7) % 7;
            int c1 = (a0 * b1 + a1 * b0) % 7;
            MUL49[a][b] = (uint8_t)(c0 + 7 * c1);
        }
    }
    INV49[0] = 0;
    for (int a = 1; a < 49; a++) {
        int a0 = a % 7, a1 = a / 7;
        int nv = (a0 * a0 + a1 * a1) % 7, inv_nv = 1;
        for (int x = 1; x < 7; x++) if ((x * nv) % 7 == 1) { inv_nv = x; break; }
        INV49[a] = MUL49[CONJ49[a]][inv_nv];
    }
}

struct Code {
    string id;
    int n, k, r, d;
    uint8_t col[40][16];
    vector<pair<int, int>> wit;
};

static bool verify_hso(const Code& C) {
    for (int i = 0; i < C.r; i++)
        for (int j = i; j < C.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < C.n; c++)
                s = ADD49[s][MUL49[C.col[c][i]][CONJ49[C.col[c][j]]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(const Code& C) {
    uint8_t A[16][40];
    for (int i = 0; i < C.r; i++)
        for (int c = 0; c < C.n; c++) A[i][c] = C.col[c][i];
    int rk = 0;
    for (int c = 0; c < C.n && rk < C.r; c++) {
        int piv = -1;
        for (int i = rk; i < C.r; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < C.n; j++) swap(A[rk][j], A[piv][j]);
        uint8_t invp = INV49[A[rk][c]];
        for (int i = rk + 1; i < C.r; i++) {
            uint8_t f = A[i][c]; if (!f) continue;
            f = MUL49[f][invp];
            for (int j = c + 1; j < C.n; j++) A[i][j] = SUB49[A[i][j]][MUL49[f][A[rk][j]]];
        }
        rk++;
    }
    return rk;
}

static bool verify_witness(const Code& C) {
    if ((int)C.wit.size() != C.d) return false;
    for (int i = 0; i < C.r; i++) {
        uint8_t s = 0;
        for (auto [pos, val] : C.wit)
            s = ADD49[s][MUL49[C.col[pos][i]][CONJ49[val]]];
        if (s != 0) return false;
    }
    return true;
}

static bool all_s_indep_zerosym(const Code& C, int s, long long& checked) {
    int k = C.r, n = C.n;
    atomic<bool> dep(false);
    long long tot = 0;
    vector<pair<int, int>> pairs;
    for (int j0 = 0; j0 <= n - s; j0++)
        for (int j1 = j0 + 1; j1 <= n - s + 1; j1++)
            pairs.push_back({j0, j1});

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:tot)
    for (size_t idx = 0; idx < pairs.size(); idx++) {
        if (dep.load(memory_order_relaxed)) continue;
        auto [j0, j1] = pairs[idx];
        uint8_t ns[16][16][16];
        for (int i = 0; i < k; i++)
            for (int j = 0; j < k; j++) ns[0][i][j] = (i == j) ? 1 : 0;

        auto step_col = [&](int d, int j) -> bool {
            int dim = k - d; const uint8_t* cj = C.col[j];
            uint8_t dots[16]; int piv = -1;
            for (int v = 0; v < dim; v++) {
                uint8_t sum = 0; const uint8_t* nv = ns[d][v];
                for (int r = 0; r < k; r++) sum = ADD49[sum][MUL49[nv[r]][cj[r]]];
                dots[v] = sum; if (sum && piv < 0) piv = v;
            }
            if (piv < 0) return false;
            if (d + 1 == s) return true;
            uint8_t invp = INV49[dots[piv]]; const uint8_t* pv = ns[d][piv];
            int out = 0;
            for (int v = 0; v < dim; v++) {
                if (v == piv) continue;
                uint8_t dv = dots[v]; uint8_t* dst = ns[d + 1][out++]; const uint8_t* src = ns[d][v];
                if (!dv) memcpy(dst, src, k);
                else {
                    uint8_t f = MUL49[dv][invp];
                    for (int r = 0; r < k; r++) dst[r] = SUB49[src[r]][MUL49[f][pv[r]]];
                }
            }
            return true;
        };

        if (!step_col(0, j0)) { dep.store(true); continue; }
        if (!step_col(1, j1)) { dep.store(true); continue; }
        if (s == 2) { tot++; continue; }

        function<void(int, int)> dfs = [&](int d, int start) {
            if (dep.load(memory_order_relaxed)) return;
            int lim = n - (s - d);
            if (d + 1 == s) {
                int dim = k - d;
                for (int j = start; j <= lim; j++) {
                    const uint8_t* cj = C.col[j];
                    bool nz = false;
                    for (int v = 0; v < dim; v++) {
                        uint8_t sum = 0; const uint8_t* nv = ns[d][v];
                        for (int r = 0; r < k; r++) sum = ADD49[sum][MUL49[nv[r]][cj[r]]];
                        if (sum) { nz = true; break; }
                    }
                    tot++;
                    if (!nz) { dep.store(true); return; }
                }
                return;
            }
            for (int j = start; j <= lim; j++) {
                if (dep.load(memory_order_relaxed)) return;
                if (!step_col(d, j)) { dep.store(true); return; }
                dfs(d + 1, j + 1);
            }
        };
        dfs(2, j1 + 1);
    }
    checked = tot;
    return !dep.load();
}

static string read_all(const string& p) {
    ifstream f(p); return string((istreambuf_iterator<char>(f)), {});
}
static int extract_int(const string& s, const string& key) {
    auto p = s.find("\"" + key + "\"");
    p = s.find(":", p);
    return stoi(s.substr(p + 1));
}
static vector<vector<int>> extract_2d(const string& s, const string& key) {
    auto p = s.find("\"" + key + "\"");
    p = s.find("[", p);
    vector<vector<int>> out;
    int depth = 0;
    vector<int> cur;
    string num;
    for (size_t i = p; i < s.size(); i++) {
        char ch = s[i];
        if (ch == '[') { depth++; if (depth == 2) cur.clear(); }
        else if (ch == ']') {
            if (!num.empty()) { cur.push_back(stoi(num)); num.clear(); }
            if (depth == 2) out.push_back(cur);
            depth--;
            if (depth == 0) break;
        } else if (isdigit(ch)) num.push_back(ch);
        else if (!num.empty()) { cur.push_back(stoi(num)); num.clear(); }
    }
    return out;
}

int main() {
    init_gf49();
    vector<string> ids;
    for (auto& e : filesystem::directory_iterator("codes")) {
        string fn = e.path().filename().string();
        if (fn.rfind("q7_", 0) == 0 && fn.ends_with(".json")) ids.push_back(e.path().string());
    }
    sort(ids.begin(), ids.end());
    long long grand_total = 0;
    auto t0 = chrono::steady_clock::now();
    for (auto& path : ids) {
        string s = read_all(path);
        Code C;
        C.id = filesystem::path(path).stem().string();
        C.n = extract_int(s, "n"); C.k = extract_int(s, "k");
        C.r = extract_int(s, "r"); C.d = extract_int(s, "d");
        auto G = extract_2d(s, "generator_matrix");
        auto W = extract_2d(s, "min_weight_dual_witness");
        assert((int)G.size() == C.r && (int)G[0].size() == C.n);
        for (int i = 0; i < C.r; i++)
            for (int c = 0; c < C.n; c++) C.col[c][i] = (uint8_t)G[i][c];
        for (auto& pr : W) C.wit.push_back({pr[0], pr[1]});

        assert(compute_rank(C) == C.r);
        assert(verify_hso(C));
        assert(verify_witness(C));
        long long checked = 0;
        auto tc = chrono::steady_clock::now();
        bool ok = all_s_indep_zerosym(C, C.d - 1, checked);
        double dt = chrono::duration<double>(chrono::steady_clock::now() - tc).count();
        assert(ok);
        grand_total += checked;
        cout << "  [PASS 0-SYM] " << left << setw(13) << C.id << " [[" << C.n << "," << C.k << "," << C.d
             << "]]_7 | rk=" << C.r << " HSO=0 wit=" << C.d << " | subsets=" << checked
             << " (" << fixed << setprecision(2) << dt << "s)\n" << flush;
    }
    double tot_t = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "ALL " << ids.size() << " CODES 100% ZERO-SYMMETRY VERIFIED (" << grand_total
         << " subsets in " << fixed << setprecision(2) << tot_t << "s).\n";
    return 0;
}
