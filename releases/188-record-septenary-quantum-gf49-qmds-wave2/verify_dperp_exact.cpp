// Standalone zero-symmetry exact dual-distance verifier for Release #188 (GF(49) HSO codes).
// Compile: g++ -O3 -std=c++20 -o verify_dperp_exact verify_dperp_exact.cpp
// Run:     ./verify_dperp_exact
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

// GF(49) = F_7[w] / (w^2 + 6w + 3), w^2 = w + 4 mod 7, encoding v = a0 + 7*a1
static uint8_t ADD[49][49], SUB[49][49], MUL[49][49], INV[49], CONJ[49];

static void init_gf49() {
    for (int x = 0; x < 49; ++x) {
        int a0 = x % 7, a1 = x / 7;
        CONJ[x] = uint8_t(((a0 + a1) % 7) + 7 * ((7 - a1) % 7));
        for (int y = 0; y < 49; ++y) {
            int b0 = y % 7, b1 = y / 7;
            ADD[x][y] = uint8_t(((a0 + b0) % 7) + 7 * ((a1 + b1) % 7));
            SUB[x][y] = uint8_t(((a0 - b0 + 7) % 7) + 7 * ((a1 - b1 + 7) % 7));
            int c0 = (a0 * b0 + 4 * a1 * b1) % 7;
            int c1 = (a0 * b1 + a1 * b0 + a1 * b1) % 7;
            MUL[x][y] = uint8_t(c0 + 7 * c1);
        }
    }
    INV[0] = 0;
    for (int x = 1; x < 49; ++x)
        for (int y = 1; y < 49; ++y)
            if (MUL[x][y] == 1) { INV[x] = uint8_t(y); break; }
}

struct CodeData {
    string id;
    int n, r, k, d;
    vector<vector<uint8_t>> G;
    vector<uint8_t> witness;
};

static vector<int> parse_int_list(const string& s, size_t& pos) {
    vector<int> res;
    while (pos < s.size() && s[pos] != '[') ++pos;
    assert(pos < s.size() && s[pos] == '[');
    ++pos;
    while (pos < s.size()) {
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == ',' || s[pos] == '\n' || s[pos] == '\r' || s[pos] == '\t')) ++pos;
        if (s[pos] == ']') { ++pos; break; }
        int v = 0;
        while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') { v = v * 10 + (s[pos] - '0'); ++pos; }
        res.push_back(v);
    }
    return res;
}

static int parse_int_field(const string& s, const string& key) {
    size_t p = s.find("\"" + key + "\"");
    assert(p != string::npos);
    p = s.find(':', p) + 1;
    while (s[p] == ' ') ++p;
    int v = 0;
    while (p < s.size() && s[p] >= '0' && s[p] <= '9') { v = v * 10 + (s[p] - '0'); ++p; }
    return v;
}

static CodeData load_code_json(const string& path, const string& id) {
    ifstream in(path);
    assert(in.good());
    stringstream ss; ss << in.rdbuf();
    string s = ss.str();
    CodeData cd;
    cd.id = id;
    cd.n = parse_int_field(s, "n");
    cd.r = parse_int_field(s, "r");
    cd.k = parse_int_field(s, "k");
    cd.d = parse_int_field(s, "d_perp");
    size_t gp = s.find("\"generator_matrix\"");
    assert(gp != string::npos);
    gp = s.find('[', gp) + 1;
    for (int i = 0; i < cd.r; ++i) {
        auto row = parse_int_list(s, gp);
        assert(int(row.size()) == cd.n);
        vector<uint8_t> brow(cd.n);
        for (int j = 0; j < cd.n; ++j) brow[j] = uint8_t(row[j]);
        cd.G.push_back(brow);
    }
    size_t wp = s.find("\"dual_min_weight_witness\"");
    assert(wp != string::npos);
    auto w = parse_int_list(s, wp);
    assert(int(w.size()) == cd.n);
    cd.witness.resize(cd.n);
    for (int j = 0; j < cd.n; ++j) cd.witness[j] = uint8_t(w[j]);
    return cd;
}

static bool check_hso(const vector<vector<uint8_t>>& G, int r, int n) {
    for (int i = 0; i < r; ++i)
        for (int j = i; j < r; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < n; ++c) s = ADD[s][MUL[G[i][c]][CONJ[G[j][c]]]];
            if (s != 0) return false;
        }
    return true;
}

static int compute_rank(vector<vector<uint8_t>> M, int r, int n) {
    int rk = 0;
    for (int c = 0; c < n && rk < r; ++c) {
        int piv = -1;
        for (int i = rk; i < r; ++i) if (M[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        swap(M[rk], M[piv]);
        uint8_t iv = INV[M[rk][c]];
        for (int j = c; j < n; ++j) M[rk][j] = MUL[M[rk][j]][iv];
        for (int i = rk + 1; i < r; ++i) {
            if (!M[i][c]) continue;
            uint8_t f = M[i][c];
            for (int j = c; j < n; ++j) M[i][j] = SUB[M[i][j]][MUL[f][M[rk][j]]];
        }
        ++rk;
    }
    return rk;
}

static bool check_witness(const vector<vector<uint8_t>>& G, int r, int n, const vector<uint8_t>& w, int d) {
    int wt = 0;
    for (int c = 0; c < n; ++c) if (w[c]) ++wt;
    if (wt != d) return false;
    for (int i = 0; i < r; ++i) {
        uint8_t s = 0;
        for (int c = 0; c < n; ++c) s = ADD[s][MUL[G[i][c]][CONJ[w[c]]]];
        if (s != 0) return false;
    }
    return true;
}

static constexpr int MAXR = 12;
static constexpr int MAXN = 32;

struct Basis {
    uint8_t vec[MAXR][MAXR];
    int piv[MAXR];
};

// Exhaustive ZERO-SYMMETRY check over ALL C(n, w_target) unordered column subsets!
// Returns number of linearly dependent subsets of size <= w_target (0 iff d_perp >= w_target + 1).
struct ExactChecker {
    int r, n, w_target;
    uint8_t cols[MAXN][MAXR];
    uint64_t subsets_checked = 0;
    uint64_t dep_found = 0;

    void dfs(int start, int depth, const Basis& b) {
        int need = w_target - depth;
        for (int c = start; c <= n - need; ++c) {
            uint8_t v[MAXR];
            memcpy(v, cols[c], r);
            for (int k = 0; k < depth; ++k) {
                uint8_t f = v[b.piv[k]];
                if (!f) continue;
                const uint8_t* mf = MUL[f];
                const uint8_t* bk = b.vec[k];
                for (int i = 0; i < r; ++i) v[i] = SUB[v[i]][mf[bk[i]]];
            }
            int p = -1;
            for (int i = 0; i < r; ++i) if (v[i]) { p = i; break; }
            if (p < 0) {
                ++dep_found;
                return;
            }
            if (depth + 1 == w_target) {
                ++subsets_checked;
            } else {
                Basis nb = b;
                uint8_t iv = INV[v[p]];
                const uint8_t* mi = MUL[iv];
                for (int i = 0; i < r; ++i) nb.vec[depth][i] = mi[v[i]];
                nb.piv[depth] = p;
                dfs(c + 1, depth + 1, nb);
                if (dep_found) return;
            }
        }
    }

    uint64_t verify_no_dep_up_to(const vector<vector<uint8_t>>& G, int r_, int n_, int w_) {
        r = r_; n = n_; w_target = w_;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < r; ++i)
                cols[j][i] = G[i][j];
        subsets_checked = 0;
        dep_found = 0;
        Basis b;
        dfs(0, 0, b);
        return dep_found;
    }
};

int main() {
    init_gf49();
    auto t0 = chrono::steady_clock::now();

    vector<pair<string, string>> targets = {
        {"codes/q7_15_5_d6.json", "q7_15_5_d6"},
        {"codes/q7_20_2_d9.json", "q7_20_2_d9"},
    };

    vector<CodeData> loaded;
    for (auto& [path, id] : targets) {
        CodeData cd = load_code_json(path, id);
        assert(compute_rank(cd.G, cd.r, cd.n) == cd.r);
        assert(check_hso(cd.G, cd.r, cd.n));
        assert(check_witness(cd.G, cd.r, cd.n, cd.witness, cd.d));
        ExactChecker ec;
        uint64_t dep = ec.verify_no_dep_up_to(cd.G, cd.r, cd.n, cd.d - 1);
        assert(dep == 0);
        printf("[PASS] %s [[%d, %d, %d]]_7: rank=%d, G*G^dagger=0, witness_wt=%d, ZERO dependent subsets across ALL %llu unordered %d-subsets (zero symmetry).\n",
               cd.id.c_str(), cd.n, cd.k, cd.d, cd.r, cd.d, (unsigned long long)ec.subsets_checked, cd.d - 1);
        loaded.push_back(cd);
    }

    // Fail-closed negative mutation control 1: perturb G[0][0] -> HSO must fail
    {
        auto Gm = loaded[0].G;
        Gm[0][0] = ADD[Gm[0][0]][1];
        assert(!check_hso(Gm, loaded[0].r, loaded[0].n));
        printf("[PASS] Mutation control 1: perturbed G[0][0] rejected by exact HSO check.\n");
    }
    // Fail-closed negative mutation control 2: replace col 1 with col 0 -> zero-symmetry subset checker must detect dependence
    {
        auto Gm = loaded[1].G;
        for (int i = 0; i < loaded[1].r; ++i) Gm[i][1] = Gm[i][0];
        ExactChecker ec;
        uint64_t dep = ec.verify_no_dep_up_to(Gm, loaded[1].r, loaded[1].n, loaded[1].d - 1);
        assert(dep > 0);
        printf("[PASS] Mutation control 2: duplicate column rejected by zero-symmetry subset checker.\n");
    }

    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("ALL EXACT ZERO-SYMMETRY CHECKS PASSED in %.4fs.\n", dt);
    return 0;
}
