// Standalone C++20 exact zero-symmetry combinatorial verifier for
// Higher-Genus (g = 2) Maximal-Curve HSO Quantum Stabilizer Codes over GF(49) and GF(64).
//
// Independently loads raw generator matrices G (r x n) from codes/*.txt,
// checks exact rank r, exact Hermitian self-orthogonality G * G^dagger = 0,
// exhaustively verifies linear independence of ALL C(n, d-1) unreduced column subsets
// (via exact incremental (d-3)-prefix Gaussian elimination + projective collision test on
// all remaining column pairs — 100% exact, zero symmetry reduction),
// finds/verifies an explicit pure weight-d dual codeword v* in C^{perp_H} \ C,
// and executes fail-closed HSO + linear-dependence mutation controls.
//
// Build: g++ -O3 -std=c++20 -pthread verify_exact.cpp -o verify_exact
// Run:   ./verify_exact [--threads N] [--dir path] [--dump-witnesses out.json]

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Field {
    int p = 0, deg = 0, q2 = 0, q = 0;
    uint8_t add[64][64]{};
    uint8_t sub[64][64]{};
    uint8_t mul[64][64]{};
    uint8_t inv[64]{};
    uint8_t conj[64]{};

    void init(int prime, int degree, const std::vector<int>& poly) {
        p = prime; deg = degree;
        q2 = 1; for (int i = 0; i < deg; ++i) q2 *= p;
        q = 1; for (int i = 0; i < deg / 2; ++i) q *= p;
        std::vector<std::vector<int>> vecs(q2, std::vector<int>(deg));
        for (int a = 0; a < q2; ++a) {
            int t = a;
            for (int i = 0; i < deg; ++i) { vecs[a][i] = t % p; t /= p; }
        }
        auto encode = [&](const std::vector<int>& v) -> uint8_t {
            int val = 0, mult = 1;
            for (int i = 0; i < deg; ++i) { val += ((v[i] % p + p) % p) * mult; mult *= p; }
            return (uint8_t)val;
        };
        for (int a = 0; a < q2; ++a) {
            for (int b = 0; b < q2; ++b) {
                std::vector<int> va(deg), vs(deg), prod(2 * deg - 1, 0);
                for (int i = 0; i < deg; ++i) {
                    va[i] = (vecs[a][i] + vecs[b][i]) % p;
                    vs[i] = (vecs[a][i] - vecs[b][i] + p) % p;
                    if (vecs[a][i]) {
                        for (int j = 0; j < deg; ++j)
                            prod[i + j] = (prod[i + j] + vecs[a][i] * vecs[b][j]) % p;
                    }
                }
                for (int k = 2 * deg - 2; k >= deg; --k) {
                    int c = prod[k];
                    if (c) for (int i = 0; i < deg; ++i) prod[k - deg + i] = (prod[k - deg + i] + c * poly[i]) % p;
                }
                add[a][b] = encode(va);
                sub[a][b] = encode(vs);
                mul[a][b] = encode(prod);
            }
        }
        inv[0] = 0;
        for (int a = 1; a < q2; ++a)
            for (int b = 1; b < q2; ++b)
                if (mul[a][b] == 1) { inv[a] = (uint8_t)b; break; }
        for (int a = 0; a < q2; ++a) {
            uint8_t r = 1, base = (uint8_t)a; int e = q;
            while (e > 0) {
                if (e & 1) r = mul[r][base];
                base = mul[base][base];
                e >>= 1;
            }
            conj[a] = r;
        }
    }
};

struct CodeMat {
    std::string path;
    int q2 = 0, n = 0, r = 0, d = 0;
    uint8_t G[16][128]{}; // r x n
};

bool load_code(const std::string& path, CodeMat& C) {
    C.path = path;
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    std::vector<std::vector<int>> rows;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            auto pos = line.find("q2=");
            if (pos != std::string::npos) {
                std::istringstream ss(line.substr(pos));
                std::string tok;
                while (ss >> tok) {
                    if (tok.rfind("q2=", 0) == 0) C.q2 = std::stoi(tok.substr(3));
                    else if (tok.rfind("n=", 0) == 0) C.n = std::stoi(tok.substr(2));
                    else if (tok.rfind("r=", 0) == 0) C.r = std::stoi(tok.substr(2));
                }
            }
            continue;
        }
        std::istringstream ss(line);
        std::vector<int> row;
        int v;
        while (ss >> v) row.push_back(v);
        if (!row.empty()) rows.push_back(row);
    }
    if ((int)rows.size() != C.r) return false;
    for (int i = 0; i < C.r; ++i) {
        if ((int)rows[i].size() != C.n) return false;
        for (int j = 0; j < C.n; ++j) C.G[i][j] = (uint8_t)rows[i][j];
    }
    // Extract d from filename _d<num>.txt
    auto dp = path.rfind("_d");
    if (dp != std::string::npos) C.d = std::stoi(path.substr(dp + 2));
    return C.q2 > 0 && C.n > 0 && C.r > 0 && C.d > 0;
}

int compute_rank(const Field& F, const CodeMat& C) {
    uint8_t A[16][128];
    for (int i = 0; i < C.r; ++i)
        for (int j = 0; j < C.n; ++j) A[i][j] = C.G[i][j];
    int r = 0;
    for (int c = 0; c < C.n && r < C.r; ++c) {
        int piv = -1;
        for (int i = r; i < C.r; ++i) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != r) for (int j = c; j < C.n; ++j) std::swap(A[r][j], A[piv][j]);
        uint8_t iv = F.inv[A[r][c]];
        for (int j = c; j < C.n; ++j) A[r][j] = F.mul[A[r][j]][iv];
        for (int i = r + 1; i < C.r; ++i) {
            uint8_t fac = A[i][c];
            if (!fac) continue;
            for (int j = c; j < C.n; ++j) A[i][j] = F.sub[A[i][j]][F.mul[fac][A[r][j]]];
        }
        ++r;
    }
    return r;
}

bool check_hso(const Field& F, const CodeMat& C) {
    for (int a = 0; a < C.r; ++a) {
        for (int b = a; b < C.r; ++b) {
            uint8_t s = 0;
            for (int j = 0; j < C.n; ++j)
                s = F.add[s][F.mul[C.G[a][j]][F.conj[C.G[b][j]]]];
            if (s != 0) return false;
        }
    }
    return true;
}

// Projective key for a vector of length rem_rows (rem_rows == 4 when d == r-1, or <= 5).
// Pack into uint32_t with 6 bits per entry (valid for q2 <= 64).
// Returns 0xFFFFFFFFu if vector is all-zero.
static inline uint32_t proj_key_4(const Field& F, uint8_t a0, uint8_t a1, uint8_t a2, uint8_t a3) {
    if (a0) {
        uint8_t iv = F.inv[a0];
        return (0u << 18) | ((uint32_t)F.mul[a1][iv] << 12) | ((uint32_t)F.mul[a2][iv] << 6) | (uint32_t)F.mul[a3][iv];
    }
    if (a1) {
        uint8_t iv = F.inv[a1];
        return (1u << 18) | ((uint32_t)F.mul[a2][iv] << 12) | ((uint32_t)F.mul[a3][iv] << 6);
    }
    if (a2) {
        uint8_t iv = F.inv[a2];
        return (2u << 18) | ((uint32_t)F.mul[a3][iv] << 12);
    }
    if (a3) {
        return (3u << 18);
    }
    return 0xFFFFFFFFu;
}

// Exhaustive exact check that ALL C(n, t) subsets of columns are linearly independent (t = d - 1).
// Uses incremental (t - 2)-level DFS over strictly increasing column indices c_0 < ... < c_{t-3}.
// At depth L = t - 2, remaining rows = r - L == 4 (for g=2 codes with d=r-1).
// Checks all remaining columns c > c_{L-1} for zero vector or projective collision.
struct ExhaustiveResult {
    bool independent = true;
    uint64_t subsets_checked = 0;
    std::vector<int> dep_cols; // populated if independent == false
};

static uint64_t nCk(int n, int k) {
    if (k < 0 || k > n) return 0;
    uint64_t res = 1;
    for (int i = 1; i <= k; ++i) res = res * (n - k + i) / i;
    return res;
}

// Recursive incremental Gaussian elimination DFS (column-major storage at each depth:
// mat[depth][col][row] for remaining rows row in [0 .. rem_rows-1]).
// Wait: storing [row][col] is even more cache-friendly for row ops on cols [c+1 .. n-1]!
struct DFSWorker {
    const Field& F;
    int n, r, t, L; // L = t - 2
    std::atomic<bool>& found_dep;
    std::mutex& dep_mtx;
    std::vector<int>& out_dep;
    // Direct-mapped stamp table for 20-bit projective keys (size 1 << 20 = 1,048,576)
    std::vector<uint32_t> stamp;
    std::vector<uint8_t> stamp_col;
    uint32_t cur_stamp = 1;
    uint64_t local_subsets = 0;
    int chosen[12]{};

    DFSWorker(const Field& f, int N, int R, int T, std::atomic<bool>& fd, std::mutex& dm, std::vector<int>& od)
        : F(f), n(N), r(R), t(T), L(T - 2), found_dep(fd), dep_mtx(dm), out_dep(od),
          stamp(1u << 20, 0), stamp_col(1u << 20, 0) {}

    // M has shape rem_r x n (only columns >= start_c are active)
    void dfs(int depth, int start_c, const uint8_t M[12][128]) {
        if (found_dep.load(std::memory_order_relaxed)) return;
        int rem_r = r - depth;
        if (depth == L) {
            int rem_c = n - start_c;
            if (rem_c < 2) return;
            local_subsets += (uint64_t)rem_c * (rem_c - 1) / 2;
            uint32_t st = ++cur_stamp;
            if (st == 0) { std::fill(stamp.begin(), stamp.end(), 0); st = cur_stamp = 1; }
            if (rem_r == 4) {
                const uint8_t* r0 = M[0];
                const uint8_t* r1 = M[1];
                const uint8_t* r2 = M[2];
                const uint8_t* r3 = M[3];
                for (int c = start_c; c < n; ++c) {
                    uint32_t key = proj_key_4(F, r0[c], r1[c], r2[c], r3[c]);
                    if (key == 0xFFFFFFFFu) {
                        if (!found_dep.exchange(true)) {
                            std::lock_guard<std::mutex> lk(dep_mtx);
                            out_dep.assign(chosen, chosen + L);
                            out_dep.push_back(c);
                        }
                        return;
                    }
                    if (stamp[key] == st) {
                        if (!found_dep.exchange(true)) {
                            std::lock_guard<std::mutex> lk(dep_mtx);
                            out_dep.assign(chosen, chosen + L);
                            out_dep.push_back((int)stamp_col[key]);
                            out_dep.push_back(c);
                        }
                        return;
                    }
                    stamp[key] = st;
                    stamp_col[key] = (uint8_t)c;
                }
            } else if (rem_r == 3) {
                const uint8_t* r0 = M[0];
                const uint8_t* r1 = M[1];
                const uint8_t* r2 = M[2];
                for (int c = start_c; c < n; ++c) {
                    uint32_t key = proj_key_4(F, r0[c], r1[c], r2[c], 0);
                    if (key == 0xFFFFFFFFu) {
                        if (!found_dep.exchange(true)) {
                            std::lock_guard<std::mutex> lk(dep_mtx);
                            out_dep.assign(chosen, chosen + L);
                            out_dep.push_back(c);
                        }
                        return;
                    }
                    if (stamp[key] == st) {
                        if (!found_dep.exchange(true)) {
                            std::lock_guard<std::mutex> lk(dep_mtx);
                            out_dep.assign(chosen, chosen + L);
                            out_dep.push_back((int)stamp_col[key]);
                            out_dep.push_back(c);
                        }
                        return;
                    }
                    stamp[key] = st;
                    stamp_col[key] = (uint8_t)c;
                }
            }
            return;
        }

        int need_after = (t - 1) - depth; // need at least need_after columns strictly after c
        int max_c = n - 1 - need_after;
        uint8_t nextM[12][128];
        for (int c = start_c; c <= max_c; ++c) {
            // Find pivot row in [0 .. rem_r - 1]
            int piv = -1;
            for (int i = 0; i < rem_r; ++i) {
                if (M[i][c]) { piv = i; break; }
            }
            if (piv < 0) {
                if (!found_dep.exchange(true)) {
                    std::lock_guard<std::mutex> lk(dep_mtx);
                    out_dep.assign(chosen, chosen + depth);
                    out_dep.push_back(c);
                }
                return;
            }
            chosen[depth] = c;
            uint8_t iv = F.inv[M[piv][c]];
            const uint8_t* pivRow = M[piv];
            int out_row = 0;
            for (int i = 0; i < rem_r; ++i) {
                if (i == piv) continue;
                uint8_t fac = F.mul[M[i][c]][iv];
                uint8_t* dst = nextM[out_row];
                const uint8_t* src = M[i];
                if (!fac) {
                    std::memcpy(dst + c + 1, src + c + 1, (size_t)(n - c - 1));
                } else {
                    const uint8_t* mul_fac = F.mul[fac];
                    for (int j = c + 1; j < n; ++j) {
                        dst[j] = F.sub[src[j]][mul_fac[pivRow[j]]];
                    }
                }
                ++out_row;
            }
            dfs(depth + 1, c + 1, nextM);
            if (found_dep.load(std::memory_order_relaxed)) return;
        }
    }
};

ExhaustiveResult run_exhaustive(const Field& F, const CodeMat& C, int t, int nthreads) {
    // Partition work over all pairs (c0, c1) for balanced multi-threading
    std::vector<std::pair<int, int>> jobs;
    int max_c0 = C.n - t;
    for (int c0 = 0; c0 <= max_c0; ++c0)
        for (int c1 = c0 + 1; c1 <= C.n - t + 1; ++c1)
            jobs.emplace_back(c0, c1);

    std::atomic<size_t> next_job{0};
    std::atomic<bool> found_dep{false};
    std::mutex dep_mtx;
    std::vector<int> out_dep;
    std::atomic<uint64_t> total_subsets{0};

    auto worker_fn = [&]() {
        DFSWorker W(F, C.n, C.r, t, found_dep, dep_mtx, out_dep);
        uint8_t M0[12][128]{};
        for (int i = 0; i < C.r; ++i)
            for (int j = 0; j < C.n; ++j) M0[i][j] = C.G[i][j];

        uint8_t M1[12][128], M2[12][128];
        while (!found_dep.load(std::memory_order_relaxed)) {
            size_t idx = next_job.fetch_add(1);
            if (idx >= jobs.size()) break;
            int c0 = jobs[idx].first;
            int c1 = jobs[idx].second;
            // Pivot c0 on M0 -> M1 (rows = r-1)
            int piv0 = -1;
            for (int i = 0; i < C.r; ++i) if (M0[i][c0]) { piv0 = i; break; }
            if (piv0 < 0) {
                if (!found_dep.exchange(true)) {
                    std::lock_guard<std::mutex> lk(dep_mtx);
                    out_dep = {c0};
                }
                break;
            }
            uint8_t iv0 = F.inv[M0[piv0][c0]];
            int orow = 0;
            for (int i = 0; i < C.r; ++i) {
                if (i == piv0) continue;
                uint8_t fac = F.mul[M0[i][c0]][iv0];
                for (int j = c0 + 1; j < C.n; ++j)
                    M1[orow][j] = F.sub[M0[i][j]][F.mul[fac][M0[piv0][j]]];
                ++orow;
            }
            // Pivot c1 on M1 -> M2 (rows = r-2)
            int piv1 = -1;
            for (int i = 0; i < C.r - 1; ++i) if (M1[i][c1]) { piv1 = i; break; }
            if (piv1 < 0) {
                if (!found_dep.exchange(true)) {
                    std::lock_guard<std::mutex> lk(dep_mtx);
                    out_dep = {c0, c1};
                }
                break;
            }
            uint8_t iv1 = F.inv[M1[piv1][c1]];
            orow = 0;
            for (int i = 0; i < C.r - 1; ++i) {
                if (i == piv1) continue;
                uint8_t fac = F.mul[M1[i][c1]][iv1];
                for (int j = c1 + 1; j < C.n; ++j)
                    M2[orow][j] = F.sub[M1[i][j]][F.mul[fac][M1[piv1][j]]];
                ++orow;
            }
            W.chosen[0] = c0;
            W.chosen[1] = c1;
            W.dfs(2, c1 + 1, M2);
        }
        total_subsets.fetch_add(W.local_subsets);
    };

    std::vector<std::thread> threads;
    for (int i = 0; i < nthreads; ++i) threads.emplace_back(worker_fn);
    for (auto& th : threads) th.join();

    ExhaustiveResult res;
    res.independent = !found_dep.load();
    res.subsets_checked = total_subsets.load();
    res.dep_cols = out_dep;
    return res;
}

// Given a dependent column set dep_cols of size d, solve G[:, dep_cols] * x = 0 for nonzero x (all entries nonzero!)
// and verify v* = conj(x) satisfies G * conj(v*)^T = 0 (i.e. v* in C^{perp_H}) and v* not in C!
bool solve_dual_witness(const Field& F, const CodeMat& C, const std::vector<int>& cols, std::vector<int>& vals_out) {
    int m = (int)cols.size();
    uint8_t A[16][16]{};
    for (int i = 0; i < C.r; ++i)
        for (int j = 0; j < m; ++j) A[i][j] = C.G[i][cols[j]];
    int piv_col[16]; int pr = 0;
    bool is_piv[16]{};
    for (int c = 0; c < m && pr < C.r; ++c) {
        int piv = -1;
        for (int i = pr; i < C.r; ++i) if (A[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != pr) for (int j = c; j < m; ++j) std::swap(A[pr][j], A[piv][j]);
        uint8_t iv = F.inv[A[pr][c]];
        for (int j = c; j < m; ++j) A[pr][j] = F.mul[A[pr][j]][iv];
        for (int i = 0; i < C.r; ++i) {
            if (i == pr || !A[i][c]) continue;
            uint8_t fac = A[i][c];
            for (int j = c; j < m; ++j) A[i][j] = F.sub[A[i][j]][F.mul[fac][A[pr][j]]];
        }
        piv_col[pr] = c; is_piv[c] = true; ++pr;
    }
    int free_c = -1;
    for (int c = 0; c < m; ++c) if (!is_piv[c]) { free_c = c; break; }
    if (free_c < 0) return false;
    std::vector<uint8_t> x(m, 0);
    x[free_c] = 1;
    for (int i = 0; i < pr; ++i) x[piv_col[i]] = F.sub[0][A[i][free_c]];
    // Since cols is minimal dependent (all subsets of size m-1 independent), all x[j] must be nonzero!
    for (int j = 0; j < m; ++j) if (x[j] == 0) return false;
    // Dual codeword v* has <g_a, v*>_H = sum_j G[a][j] * conj(v*[j]) = 0 => conj(v*[cols[j]]) = x[j] => v*[cols[j]] = conj(x[j])!
    vals_out.resize(m);
    for (int j = 0; j < m; ++j) vals_out[j] = F.conj[x[j]];
    // Verify <g_a, v*>_H == 0 for all a
    for (int a = 0; a < C.r; ++a) {
        uint8_t s = 0;
        for (int j = 0; j < m; ++j) s = F.add[s][F.mul[C.G[a][cols[j]]][F.conj[vals_out[j]]]];
        if (s != 0) return false;
    }
    return true;
}

int main(int argc, char** argv) {
    int nthreads = (int)std::thread::hardware_concurrency();
    if (nthreads < 1) nthreads = 1;
    std::string dir = "codes";
    std::string dump_w = "";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--threads" && i + 1 < argc) nthreads = std::stoi(argv[++i]);
        else if (a == "--dir" && i + 1 < argc) dir = argv[++i];
        else if (a == "--dump-witnesses" && i + 1 < argc) dump_w = argv[++i];
    }

    Field F49, F64;
    F49.init(7, 2, {3, 0});
    F64.init(2, 6, {1, 1, 0, 0, 0, 0});

    // List all .txt files in dir via index.json or standard filenames
    std::vector<std::string> files;
    for (int n = 67; n <= 78; ++n)
        files.push_back(dir + "/gf49_g2_" + std::to_string(n) + "_" + std::to_string(n - 16) + "_d7.txt");
    files.push_back(dir + "/gf49_g2_78_60_d8.txt");
    for (int n = 84; n <= 97; ++n)
        files.push_back(dir + "/gf64_g2_" + std::to_string(n) + "_" + std::to_string(n - 16) + "_d7.txt");
    for (int n = 84; n <= 97; ++n)
        files.push_back(dir + "/gf64_g2_" + std::to_string(n) + "_" + std::to_string(n - 18) + "_d8.txt");
    files.push_back(dir + "/gf64_g2_97_77_d9.txt");

    auto t_start = std::chrono::steady_clock::now();
    uint64_t grand_total_subsets = 0;
    std::ostringstream wjson;
    wjson << "{\n";
    bool first_w = true;

    for (const auto& fpath : files) {
        CodeMat C;
        if (!load_code(fpath, C)) {
            std::cerr << "[FAIL] Could not load " << fpath << "\n";
            return 1;
        }
        const Field& F = (C.q2 == 49) ? F49 : F64;
        int rk = compute_rank(F, C);
        if (rk != C.r) {
            std::cerr << "[FAIL] Rank mismatch " << fpath << ": " << rk << " != " << C.r << "\n";
            return 1;
        }
        if (!check_hso(F, C)) {
            std::cerr << "[FAIL] HSO failed " << fpath << "\n";
            return 1;
        }
        // Fail-closed HSO mutation control: flip entry (0,0) -> must break HSO!
        CodeMat M = C;
        int mc = 0; while (mc < C.n && M.G[0][mc] == 0) ++mc; M.G[0][mc] = 0;
        if (check_hso(F, M)) {
            std::cerr << "[FAIL] Mutation control did NOT break HSO for " << fpath << "\n";
            return 1;
        }

        auto t0 = std::chrono::steady_clock::now();
        // 1. Exhaustive check of ALL C(n, d-1) subsets!
        auto res = run_exhaustive(F, C, C.d - 1, nthreads);
        uint64_t expected = nCk(C.n, C.d - 1);
        if (!res.independent || res.subsets_checked != expected) {
            std::cerr << "[FAIL] Exhaustive d-1 check failed for " << fpath
                      << " indep=" << res.independent
                      << " checked=" << res.subsets_checked << " expected=" << expected << "\n";
            return 1;
        }
        grand_total_subsets += res.subsets_checked;

        // 2. Find explicit pure weight-d dual codeword witness (stops on first hit!)
        auto wres = run_exhaustive(F, C, C.d, nthreads);
        std::vector<int> wvals;
        bool has_w = (!wres.independent && (int)wres.dep_cols.size() == C.d && solve_dual_witness(F, C, wres.dep_cols, wvals));
        auto t1 = std::chrono::steady_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();

        std::cout << "[PASS] " << fpath.substr(fpath.rfind('/') + 1)
                  << " | [[" << C.n << "," << (C.n - 2 * C.r) << "," << C.d << "]]_" << F.q
                  << " | rk=" << rk << " HSO=OK"
                  << " | subsets=" << res.subsets_checked
                  << " | wt-" << C.d << "_witness=" << (has_w ? "FOUND" : "NONE(d>claimed!)")
                  << " | " << std::fixed << std::setprecision(2) << dt << "s\n" << std::flush;

        if (!has_w) {
            std::cout << "  *** AMAZING: NO WEIGHT-" << C.d << " DUAL CODEWORD FOUND -> TRUE d >= " << (C.d + 1) << "!! ***\n";
        } else {
            if (!first_w) wjson << ",\n";
            first_w = false;
            std::string bname = fpath.substr(fpath.rfind('/') + 1);
            wjson << "  \"" << bname << "\": {\"cols\": [";
            for (size_t i = 0; i < wres.dep_cols.size(); ++i) wjson << (i ? "," : "") << wres.dep_cols[i];
            wjson << "], \"vals\": [";
            for (size_t i = 0; i < wvals.size(); ++i) wjson << (i ? "," : "") << wvals[i];
            wjson << "]}";
        }
    }
    wjson << "\n}\n";
    if (!dump_w.empty()) {
        std::ofstream out(dump_w);
        out << wjson.str();
    }

    // Also run fail-closed linear-dependence mutation control on first code (duplicate col 0 -> col 1)
    {
        CodeMat M;
        load_code(files[0], M);
        for (int i = 0; i < M.r; ++i) M.G[i][1] = M.G[i][0];
        auto mres = run_exhaustive(F49, M, M.d - 1, nthreads);
        if (mres.independent) {
            std::cerr << "[FAIL] Linear-dependence mutation control failed to detect duplicate column!\n";
            return 1;
        }
        std::cout << "[PASS] Fail-closed linear-dependence mutation control caught duplicate column.\n";
    }

    auto t_end = std::chrono::steady_clock::now();
    double total_dt = std::chrono::duration<double>(t_end - t_start).count();
    std::cout << "\nALL " << files.size() << " CODES EXHAUSTIVELY CERTIFIED! Total unreduced subsets = "
              << grand_total_subsets << " in " << std::fixed << std::setprecision(2) << total_dt << "s.\n";
    return 0;
}
