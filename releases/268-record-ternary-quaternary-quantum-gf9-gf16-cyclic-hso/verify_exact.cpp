#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Standalone zero-dependency C++20 zero-symmetry exhaustive verifier for Release #268.
// Independently checks all 73 explicit generator matrices in codes/:
//   1. Exact Hermitian self-orthogonality G * G^dagger = 0 over GF(9) or GF(16)
//   2. Full rank rank(G) = r
//   3. Zero-symmetry exhaustive DFS verifying every (d-1)-subset of columns is linearly independent
//      (proving d(C^{perp_H}) >= d with zero symmetry or parent-code assumptions)
//   4. Fail-closed mutation control (perturbing one entry breaks G * G^dagger = 0)

struct Field {
    int q, q2;
    uint8_t add[16][16], sub[16][16], mul[16][16], inv[16], conj[16];
    void init(int q_in) {
        memset(this, 0, sizeof(*this));
        q = q_in; q2 = q * q;
        if (q == 3) {
            for (int i = 0; i < 9; i++) {
                int a0 = i % 3, a1 = i / 3;
                for (int j = 0; j < 9; j++) {
                    int b0 = j % 3, b1 = j / 3;
                    add[i][j] = ((a0 + b0) % 3) + 3 * ((a1 + b1) % 3);
                    sub[i][j] = ((a0 - b0 + 3) % 3) + 3 * ((a1 - b1 + 3) % 3);
                    int r0 = (a0 * b0 + a1 * b1) % 3;
                    int r1 = (a0 * b1 + a1 * b0 + a1 * b1) % 3;
                    mul[i][j] = r0 + 3 * r1;
                }
            }
        } else {
            for (int i = 0; i < 16; i++) {
                for (int j = 0; j < 16; j++) {
                    add[i][j] = sub[i][j] = (uint8_t)(i ^ j);
                    int p = 0, a = i, b = j;
                    for (int bit = 0; bit < 4; bit++) {
                        if (b & 1) p ^= a;
                        a <<= 1;
                        if (a & 16) a ^= 0x13;
                        b >>= 1;
                    }
                    mul[i][j] = (uint8_t)p;
                }
            }
        }
        for (int a = 1; a < q2; a++) {
            for (int b = 1; b < q2; b++) if (mul[a][b] == 1) inv[a] = b;
            uint8_t pw = 1;
            for (int e = 0; e < q; e++) pw = mul[pw][a];
            conj[a] = pw;
        }
    }

    bool verify_hso(const std::vector<std::vector<uint8_t>>& G) const {
        int r = (int)G.size(), n = (int)G[0].size();
        for (int a = 0; a < r; a++)
            for (int b = a; b < r; b++) {
                uint8_t s = 0;
                for (int j = 0; j < n; j++) s = add[s][mul[G[a][j]][conj[G[b][j]]]];
                if (s != 0) return false;
            }
        return true;
    }

    int matrix_rank(const std::vector<std::vector<uint8_t>>& G) const {
        auto M = G;
        int r = (int)M.size(), n = (int)M[0].size(), rk = 0;
        for (int col = 0; col < n && rk < r; col++) {
            int piv = -1;
            for (int i = rk; i < r; i++) if (M[i][col]) { piv = i; break; }
            if (piv == -1) continue;
            std::swap(M[rk], M[piv]);
            uint8_t iv = inv[M[rk][col]];
            for (int c = col; c < n; c++) M[rk][c] = mul[M[rk][c]][iv];
            for (int i = rk + 1; i < r; i++) {
                if (!M[i][col]) continue;
                uint8_t f = M[i][col];
                for (int c = col; c < n; c++) M[i][c] = sub[M[i][c]][mul[f][M[rk][c]]];
            }
            rk++;
        }
        return rk;
    }

    bool verify_dperp_exact(const std::vector<std::vector<uint8_t>>& G, int d, uint64_t& leaves) const {
        int r = (int)G.size(), n = (int)G[0].size(), dm1 = d - 1;
        if (r > 8 || dm1 > 8) return false;
        std::vector<std::array<uint8_t, 8>> cols(n);
        for (int j = 0; j < n; j++) {
            cols[j].fill(0);
            for (int i = 0; i < r; i++) cols[j][i] = G[i][j];
        }
        std::array<std::array<uint8_t, 8>, 8> basis{};
        std::array<int, 8> piv_row{};
        leaves = 0;
        auto dfs = [&](auto&& self, int start, int depth) -> bool {
            int need = dm1 - depth;
            if (depth == dm1 - 1) {
                for (int j = start; j < n; j++) {
                    auto v = cols[j];
                    for (int b = 0; b < depth; b++) {
                        uint8_t f = v[piv_row[b]];
                        if (f) for (int i = 0; i < r; i++) v[i] = sub[v[i]][mul[f][basis[b][i]]];
                    }
                    bool nz = false;
                    for (int i = 0; i < r; i++) if (v[i]) { nz = true; break; }
                    if (!nz) return false;
                    leaves++;
                }
                return true;
            }
            for (int j = start; j <= n - need; j++) {
                auto v = cols[j];
                for (int b = 0; b < depth; b++) {
                    uint8_t f = v[piv_row[b]];
                    if (f) for (int i = 0; i < r; i++) v[i] = sub[v[i]][mul[f][basis[b][i]]];
                }
                int pr = -1;
                for (int i = 0; i < r; i++) if (v[i]) { pr = i; break; }
                if (pr == -1) return false;
                uint8_t iv = inv[v[pr]];
                for (int i = 0; i < r; i++) basis[depth][i] = mul[v[i]][iv];
                piv_row[depth] = pr;
                if (!self(self, j + 1, depth + 1)) return false;
            }
            return true;
        };
        return dfs(dfs, 0, 0);
    }
};

static uint64_t nCr(int n, int k) {
    uint64_t r = 1;
    for (int i = 1; i <= k; i++) r = r * (n - k + i) / i;
    return r;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    Field F9, F16; F9.init(3); F16.init(4);

    struct Spec { int q, n, r, d; std::string fn; };
    std::vector<Spec> specs;
    for (int n = 69; n <= 72; n++) specs.push_back({3, n, 6, 5, "codes/gf9_n" + std::to_string(n) + "_r6_d5.txt"});
    for (int n = 65; n <= 100; n++) specs.push_back({4, n, 7, 6, "codes/gf16_n" + std::to_string(n) + "_r7_d6.txt"});
    for (int n = 66; n <= 100; n++) {
        if (n == 67 || n == 91) continue;
        specs.push_back({4, n, 6, 5, "codes/gf16_n" + std::to_string(n) + "_r6_d5.txt"});
    }

    uint64_t total_subsets = 0;
    std::vector<std::vector<uint8_t>> last_G;
    int last_q = 4;

    for (const auto& sp : specs) {
        std::ifstream in(sp.fn);
        if (!in) { fprintf(stderr, "FAIL: cannot open %s\n", sp.fn.c_str()); return 1; }
        std::string line;
        std::vector<std::vector<uint8_t>> G;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::vector<uint8_t> row;
            const char* p = line.c_str();
            char* end = nullptr;
            while (*p) {
                while (*p == ' ' || *p == '\t') p++;
                if (!*p) break;
                long v = strtol(p, &end, 10);
                row.push_back((uint8_t)v);
                p = end;
            }
            if (!row.empty()) G.push_back(std::move(row));
        }
        if ((int)G.size() != sp.r || (int)G[0].size() != sp.n) {
            fprintf(stderr, "FAIL: shape mismatch in %s\n", sp.fn.c_str()); return 1;
        }
        const Field& F = (sp.q == 3) ? F9 : F16;
        if (!F.verify_hso(G)) { fprintf(stderr, "FAIL: HSO failed in %s\n", sp.fn.c_str()); return 1; }
        if (F.matrix_rank(G) != sp.r) { fprintf(stderr, "FAIL: rank failed in %s\n", sp.fn.c_str()); return 1; }
        uint64_t leaves = 0;
        if (!F.verify_dperp_exact(G, sp.d, leaves)) {
            fprintf(stderr, "FAIL: d_perp < %d in %s\n", sp.d, sp.fn.c_str()); return 1;
        }
        uint64_t expected = nCr(sp.n, sp.d - 1);
        if (leaves != expected) {
            fprintf(stderr, "FAIL: subset count mismatch in %s (%llu vs %llu)\n",
                    sp.fn.c_str(), (unsigned long long)leaves, (unsigned long long)expected);
            return 1;
        }
        total_subsets += leaves;
        last_G = std::move(G);
        last_q = sp.q;
    }

    // Fail-closed mutation control
    const Field& Fl = (last_q == 3) ? F9 : F16;
    last_G[0][0] = Fl.add[last_G[0][0]][1];
    if (Fl.verify_hso(last_G)) {
        fprintf(stderr, "FAIL: mutation control did not break HSO!\n");
        return 1;
    }

    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("[EXACT PASS] ALL %zu/73 codes CERTIFIED: %llu unreduced (d-1)-subsets checked, mutation control PASSED in %.2fs\n",
           specs.size(), (unsigned long long)total_subsets, el);
    return 0;
}
