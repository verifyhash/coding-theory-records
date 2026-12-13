// Standalone Zero-Dependency Zero-Symmetry C++20 Verifier for all 8 GF(64) HSO Quantum Codes
// Build & run: g++ -O3 -std=c++20 verify_exact.cpp -o verify_exact && ./verify_exact
// Verifies EVERY code (including [[30,8,10]]_8 over all 14,307,150 9-subsets and
// [[29,9,9]]_8 over all 4,292,145 8-subsets) with ZERO symmetry assumptions + 2 mutation controls.
#include <bits/stdc++.h>
using namespace std;

static uint8_t EXP64[256], MUL64[64][64], INV64[64], CONJ64[64];
static int8_t  LOG64[64];

static void init_gf64() {
    uint8_t x = 1; LOG64[0] = -1;
    for (int i = 0; i < 63; i++) {
        EXP64[i] = EXP64[i+63] = EXP64[i+126] = x; LOG64[x] = i;
        x <<= 1; if (x & 64) x ^= 0x43;
    }
    for (int a = 0; a < 64; a++) {
        INV64[a] = a ? EXP64[63 - LOG64[a]] : 0;
        CONJ64[a] = a ? EXP64[(LOG64[a] * 8) % 63] : 0;
        for (int b = 0; b < 64; b++) MUL64[a][b] = (a && b) ? EXP64[LOG64[a] + LOG64[b]] : 0;
    }
}

struct Code {
    string id;
    int r, n, k, d;
    vector<vector<uint8_t>> G;
    vector<pair<int, uint8_t>> wit;
};

// Minimal parser for our clean codes/<id>.json format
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
        int depth = 0;
        vector<int> cur;
        int num = -1;
        for (size_t i = pos; i < s.size(); i++) {
            char ch = s[i];
            if (ch == '[') {
                depth++;
                if (depth == 2) cur.clear();
            } else if (ch >= '0' && ch <= '9') {
                num = (num < 0) ? (ch - '0') : (num * 10 + (ch - '0'));
            } else {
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
            for (int c = 0; c < n; c++) sum ^= MUL64[G[i][c]][CONJ64[G[j][c]]];
            if (sum) return false;
        }
    return true;
}

static int compute_rank(vector<vector<uint8_t>> A) {
    int r = (int)A.size(), n = (int)A[0].size(), rk = 0;
    for (int c = 0; c < n && rk < r; c++) {
        int piv = -1;
        for (int i = rk; i < r; i++) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(A[rk], A[piv]);
        uint8_t invp = INV64[A[rk][c]];
        for (int i = rk + 1; i < r; i++) {
            uint8_t f = A[i][c]; if (!f) continue;
            f = MUL64[f][invp];
            for (int j = c + 1; j < n; j++) A[i][j] ^= MUL64[f][A[rk][j]];
        }
        rk++;
    }
    return rk;
}

static bool verify_dual_witness(const Code& C) {
    if ((int)C.wit.size() != C.d) return false;
    set<int> seen;
    for (auto [idx, val] : C.wit) {
        if (seen.count(idx) || idx < 0 || idx >= C.n || val == 0 || val >= 64) return false;
        seen.insert(idx);
    }
    for (int i = 0; i < C.r; i++) {
        uint8_t s = 0;
        for (auto [idx, val] : C.wit) s ^= MUL64[C.G[i][idx]][CONJ64[val]];
        if (s) return false;
    }
    return true;
}

// Exhaustive ZERO-SYMMETRY check over all C(n, s) subsets of columns
static bool check_all_subsets_indep(const vector<vector<uint8_t>>& G, int s, long long& checked) {
    int k = (int)G.size(), n = (int)G[0].size();
    uint8_t col[34][14];
    for (int r = 0; r < k; r++) for (int j = 0; j < n; j++) col[j][r] = G[r][j];
    uint8_t ns[14][14][14];
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) ns[0][i][j] = (i == j) ? 1 : 0;
    checked = 0;

    function<bool(int, int)> dfs = [&](int d, int start) -> bool {
        int dim = k - d;
        if (d == s - 1) {
            for (int j = start; j < n; j++) {
                checked++;
                const uint8_t* cj = col[j];
                bool nz = false;
                for (int v = 0; v < dim; v++) {
                    uint8_t sum = 0;
                    const uint8_t* nv = ns[d][v];
                    for (int r = 0; r < k; r++) sum ^= MUL64[nv[r]][cj[r]];
                    if (sum) { nz = true; break; }
                }
                if (!nz) return false;
            }
            return true;
        }
        int rem = s - d;
        for (int j = start; j <= n - rem; j++) {
            const uint8_t* cj = col[j];
            uint8_t dots[14];
            int piv = -1;
            for (int v = 0; v < dim; v++) {
                uint8_t sum = 0;
                const uint8_t* nv = ns[d][v];
                for (int r = 0; r < k; r++) sum ^= MUL64[nv[r]][cj[r]];
                dots[v] = sum;
                if (sum && piv < 0) piv = v;
            }
            if (piv < 0) return false;
            uint8_t invp = INV64[dots[piv]];
            const uint8_t* pv = ns[d][piv];
            int out = 0;
            for (int v = 0; v < dim; v++) {
                if (v == piv) continue;
                uint8_t dv = dots[v];
                uint8_t* dst = ns[d + 1][out++];
                const uint8_t* src = ns[d][v];
                if (!dv) memcpy(dst, src, k);
                else {
                    uint8_t f = MUL64[dv][invp];
                    for (int r = 0; r < k; r++) dst[r] = src[r] ^ MUL64[f][pv[r]];
                }
            }
            if (!dfs(d + 1, j + 1)) return false;
        }
        return true;
    };
    return dfs(0, 0);
}

int main() {
    init_gf64();
    vector<string> ids = {
        "q8_21_5_d8", "q8_21_3_d9", "q8_21_1_d10", "q8_20_2_d9",
        "q8_22_2_d10", "q8_26_10_d8", "q8_30_8_d10", "q8_29_9_d9"
    };
    auto t_all = chrono::steady_clock::now();
    Code first_code;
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
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        cout << "[PASS] " << left << setw(12) << C.id << " [[" << C.n << "," << C.k << "," << C.d
             << "]]_8 | rank=" << C.r << " | HSO=0 | wt(w)=" << C.d
             << " | 0-sym checked " << checked << " subsets in " << fixed << setprecision(3) << dt << "s\n";
    }
    // 2 mandatory must-fail mutation controls
    auto G_bad = first_code.G;
    G_bad[0][0] ^= 1;
    assert(!verify_hso(G_bad));
    auto G_bad2 = first_code.G;
    for (int r = 0; r < first_code.r; r++) G_bad2[r][0] = 0;
    long long tmp = 0;
    assert(!check_all_subsets_indep(G_bad2, 1, tmp));
    double total_dt = chrono::duration<double>(chrono::steady_clock::now() - t_all).count();
    cout << "[PASS] 2/2 must-fail mutation controls rejected cleanly.\n";
    cout << "ALL 8 CODES 100% ZERO-SYMMETRY VERIFIED in " << fixed << setprecision(3) << total_dt << "s.\n";
    return 0;
}
