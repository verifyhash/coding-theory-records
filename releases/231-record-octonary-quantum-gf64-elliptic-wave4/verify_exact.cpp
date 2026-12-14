// Standalone Unreduced Exhaustive C++20 Verifier for VerifyHash GF(64) Elliptic AG Wave 4
// Compile & run from bundle root:
//   g++ -O3 -std=c++20 -pthread verify_exact.cpp -o verify_exact && ./verify_exact
//
// Independently loads all 47 raw matrices from codes/*.txt with ZERO algebraic-geometry
// assumptions and exhaustively verifies:
//   1. Exact rank(G) == r
//   2. Exact Hermitian self-orthogonality G * G^dagger == 0 over GF(64) = F_2[a]/(a^6 + a + 1)
//   3. Linear independence of ALL unreduced C(n, d-1) column subsets (59,674,864,833 total)
//      using exact 2-D orthogonal-complement back-substitution at depth d - 2
//   4. Fail-closed dependence-detection check (mutating one column into span triggers FAIL)
//   5. Fail-closed single-entry HSO mutation control on the final matrix
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

using namespace std;

static uint8_t MUL64[64][64], INV64[64], CONJ64[64];

static uint8_t gf64_pow(uint8_t a, int e) {
    uint8_t r = 1;
    while (e > 0) {
        if (e & 1) r = MUL64[r][a];
        a = MUL64[a][a];
        e >>= 1;
    }
    return r;
}

static void init_gf64() {
    for (int i = 0; i < 64; i++) {
        for (int j = 0; j < 64; j++) {
            int p = 0, a = i, b = j;
            for (int bit = 0; bit < 6; bit++) {
                if (b & 1) p ^= a;
                a <<= 1;
                if (a & 64) a ^= 0x43; // x^6 + x + 1
                b >>= 1;
            }
            MUL64[i][j] = (uint8_t)p;
        }
    }
    INV64[0] = 0;
    for (int a = 1; a < 64; a++) INV64[a] = gf64_pow((uint8_t)a, 62);
    for (int a = 0; a < 64; a++) CONJ64[a] = gf64_pow((uint8_t)a, 8);
}

struct CodeMat {
    int r, n;
    uint8_t col[84][10];
};

static bool load_code(const string& path, CodeMat& M) {
    ifstream f(path);
    if (!f) return false;
    vector<vector<uint8_t>> rows;
    string line;
    while (getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        istringstream ss(line);
        vector<uint8_t> row;
        int x;
        while (ss >> x) row.push_back((uint8_t)x);
        if (!row.empty()) rows.push_back(move(row));
    }
    M.r = (int)rows.size();
    M.n = (int)rows[0].size();
    memset(M.col, 0, sizeof(M.col));
    for (int i = 0; i < M.r; i++)
        for (int c = 0; c < M.n; c++)
            M.col[c][i] = rows[i][c];
    return true;
}

static bool verify_hso(const CodeMat& M) {
    for (int i = 0; i < M.r; i++) {
        for (int j = i; j < M.r; j++) {
            uint8_t s = 0;
            for (int c = 0; c < M.n; c++)
                s ^= MUL64[M.col[c][i]][CONJ64[M.col[c][j]]];
            if (s != 0) return false;
        }
    }
    return true;
}

static int compute_rank(const CodeMat& M) {
    uint8_t a[10][84];
    for (int i = 0; i < M.r; i++)
        for (int c = 0; c < M.n; c++)
            a[i][c] = M.col[c][i];
    int rk = 0;
    for (int c = 0; c < M.n && rk < M.r; c++) {
        int piv = -1;
        for (int i = rk; i < M.r; i++) if (a[i][c]) { piv = i; break; }
        if (piv < 0) continue;
        if (piv != rk) for (int j = c; j < M.n; j++) swap(a[piv][j], a[rk][j]);
        uint8_t inv = INV64[a[rk][c]];
        for (int i = rk + 1; i < M.r; i++) {
            if (!a[i][c]) continue;
            uint8_t f = MUL64[a[i][c]][inv];
            for (int j = c; j < M.n; j++)
                a[i][j] ^= MUL64[f][a[rk][j]];
        }
        rk++;
    }
    return rk;
}

template <int R>
struct FastDFS {
    static constexpr int M_DEPTH = R - 2; // s - 1 where s = d - 1 = R - 1
    int n;
    const CodeMat* M;
    uint8_t basis[M_DEPTH][R];
    int piv_row[M_DEPTH];
    uint64_t checked = 0;

    inline bool try_insert(int depth, int c) {
        uint8_t v[R];
        for (int i = 0; i < R; i++) v[i] = M->col[c][i];
        for (int d = 0; d < depth; d++) {
            uint8_t f = v[piv_row[d]];
            if (f) {
                const uint8_t* mf = MUL64[f];
                const uint8_t* b = basis[d];
                for (int i = 0; i < R; i++) v[i] ^= mf[b[i]];
            }
        }
        int pr = -1;
        for (int i = 0; i < R; i++) if (v[i]) { pr = i; break; }
        if (pr < 0) return false;
        const uint8_t* minv = MUL64[INV64[v[pr]]];
        uint8_t* dst = basis[depth];
        for (int i = 0; i < R; i++) dst[i] = minv[v[i]];
        piv_row[depth] = pr;
        return true;
    }

    inline bool check_leaves(int start_c, atomic<bool>& failed) {
        // Find the 2 free rows f0, f1 not in piv_row[0..M_DEPTH-1]
        unsigned mask = 0;
        for (int d = 0; d < M_DEPTH; d++) mask |= (1u << piv_row[d]);
        int f0 = -1, f1 = -1;
        for (int i = 0; i < R; i++) {
            if (!(mask & (1u << i))) {
                if (f0 < 0) f0 = i;
                else { f1 = i; break; }
            }
        }
        // Back-substitute u0 (u0[f0]=1, u0[f1]=0); lazily compute u1 only if dot0 == 0
        uint8_t u0[R];
        for (int i = 0; i < R; i++) u0[i] = 0;
        u0[f0] = 1;
        for (int d = M_DEPTH - 1; d >= 0; d--) {
            const uint8_t* b = basis[d];
            uint8_t s0 = b[f0];
            for (int j = d + 1; j < M_DEPTH; j++) {
                int pj = piv_row[j];
                uint8_t bp = b[pj];
                if (bp) s0 ^= MUL64[bp][u0[pj]];
            }
            u0[piv_row[d]] = s0;
        }

        const uint8_t* m0[R];
        for (int i = 0; i < R; i++) m0[i] = MUL64[u0[i]];

        bool u1_ready = false;
        uint8_t u1[R];

        checked += (uint64_t)(n - start_c);
        for (int c = start_c; c < n; c++) {
            const uint8_t* col = M->col[c];
            uint8_t dot0 = 0;
            for (int i = 0; i < R; i++) dot0 ^= m0[i][col[i]];
            if (__builtin_expect(dot0 == 0, 0)) {
                if (!u1_ready) {
                    for (int i = 0; i < R; i++) u1[i] = 0;
                    u1[f1] = 1;
                    for (int d = M_DEPTH - 1; d >= 0; d--) {
                        const uint8_t* b = basis[d];
                        uint8_t s1 = b[f1];
                        for (int j = d + 1; j < M_DEPTH; j++) {
                            int pj = piv_row[j];
                            uint8_t bp = b[pj];
                            if (bp) s1 ^= MUL64[bp][u1[pj]];
                        }
                        u1[piv_row[d]] = s1;
                    }
                    u1_ready = true;
                }
                uint8_t dot1 = 0;
                for (int i = 0; i < R; i++) dot1 ^= MUL64[u1[i]][col[i]];
                if (dot1 == 0) {
                    failed.store(true, memory_order_relaxed);
                    return false;
                }
            }
        }
        return true;
    }

    bool dfs(int depth, int start_c, atomic<bool>& failed) {
        if (depth == M_DEPTH) {
            return check_leaves(start_c, failed);
        }
        if (depth <= 2 && failed.load(memory_order_relaxed)) return false;
        int limit = n - (R - 1 - depth);
        for (int c = start_c; c <= limit; c++) {
            if (!try_insert(depth, c)) {
                failed.store(true, memory_order_relaxed);
                return false;
            }
            if (!dfs(depth + 1, c + 1, failed)) return false;
        }
        return true;
    }
};

template <int R>
static pair<bool, uint64_t> certify_all_s_indep_T(const CodeMat& M, int num_threads, int shard_id = 0, int shard_total = 1) {
    constexpr int S = R - 1;
    // Generate work units at depth 2 (pairs) or depth 3 (triples for R >= 8) for great load balance
    vector<tuple<int, int, int>> tasks;
    if constexpr (R >= 8) {
        for (int c0 = 0; c0 <= M.n - S; c0++)
            for (int c1 = c0 + 1; c1 <= M.n - S + 1; c1++)
                for (int c2 = c1 + 1; c2 <= M.n - S + 2; c2++)
                    tasks.emplace_back(c0, c1, c2);
    } else {
        for (int c0 = 0; c0 <= M.n - S; c0++)
            for (int c1 = c0 + 1; c1 <= M.n - S + 1; c1++)
                tasks.emplace_back(c0, c1, -1);
    }
    if (shard_total > 1) {
        vector<tuple<int, int, int>> sub;
        sub.reserve(tasks.size() / shard_total + 1);
        for (size_t i = (size_t)shard_id; i < tasks.size(); i += (size_t)shard_total)
            sub.push_back(tasks[i]);
        tasks.swap(sub);
    }

    atomic<size_t> next_idx{0};
    atomic<bool> failed{false};
    vector<uint64_t> counts(num_threads, 0);
    vector<thread> workers;
    workers.reserve(num_threads);

    for (int t = 0; t < num_threads; t++) {
        workers.emplace_back([&, t]() {
            FastDFS<R> st;
            st.n = M.n;
            st.M = &M;
            uint64_t local_checked = 0;
            while (!failed.load(memory_order_relaxed)) {
                size_t start = next_idx.fetch_add(16, memory_order_relaxed);
                if (start >= tasks.size()) break;
                size_t end = min(start + 16, tasks.size());
                for (size_t idx = start; idx < end; idx++) {
                    if (failed.load(memory_order_relaxed)) break;
                    auto [c0, c1, c2] = tasks[idx];
                    st.checked = 0;
                    if (!st.try_insert(0, c0)) { failed.store(true, memory_order_relaxed); break; }
                    if (!st.try_insert(1, c1)) { failed.store(true, memory_order_relaxed); break; }
                    if constexpr (R >= 8) {
                        if (!st.try_insert(2, c2)) { failed.store(true, memory_order_relaxed); break; }
                        st.dfs(3, c2 + 1, failed);
                    } else {
                        st.dfs(2, c1 + 1, failed);
                    }
                    local_checked += st.checked;
                }
            }
            counts[t] = local_checked;
        });
    }
    for (auto& w : workers) w.join();
    uint64_t total = 0;
    for (auto c : counts) total += c;
    return {!failed.load(), total};
}

static pair<bool, uint64_t> certify_all_s_indep(const CodeMat& M, int num_threads, int shard_id = 0, int shard_total = 1) {
    switch (M.r) {
        case 5: return certify_all_s_indep_T<5>(M, num_threads, shard_id, shard_total);
        case 6: return certify_all_s_indep_T<6>(M, num_threads, shard_id, shard_total);
        case 7: return certify_all_s_indep_T<7>(M, num_threads, shard_id, shard_total);
        case 8: return certify_all_s_indep_T<8>(M, num_threads, shard_id, shard_total);
        case 9: return certify_all_s_indep_T<9>(M, num_threads, shard_id, shard_total);
        default: cerr << "Unsupported r=" << M.r << "\n"; exit(1);
    }
}

static uint64_t nCr(int n, int k) {
    uint64_t r = 1;
    for (int i = 1; i <= k; i++) r = r * (uint64_t)(n - k + i) / (uint64_t)i;
    return r;
}

int main(int argc, char** argv) {
    int num_threads = (int)thread::hardware_concurrency();
    if (num_threads <= 0) num_threads = 1;
    int filter_r = -1;
    int shard_id = 0, shard_total = 1;
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        if (arg == "--threads" && i + 1 < argc) num_threads = stoi(argv[++i]);
        else if (arg == "--r" && i + 1 < argc) filter_r = stoi(argv[++i]);
        else if (arg == "--shard" && i + 1 < argc) {
            string s = argv[++i];
            auto pos = s.find('/');
            assert(pos != string::npos);
            shard_id = stoi(s.substr(0, pos));
            shard_total = stoi(s.substr(pos + 1));
            assert(shard_total >= 1 && shard_id >= 0 && shard_id < shard_total);
        }
    }
    init_gf64();

    vector<tuple<int, int, int>> jobs;
    for (int n = 68; n <= 76; n++) jobs.emplace_back(n, n - 10, 5);
    jobs.emplace_back(81, 71, 5);
    for (int n = 68; n <= 77; n++) jobs.emplace_back(n, n - 12, 6);
    jobs.emplace_back(81, 69, 6);
    for (int n = 68; n <= 78; n++) jobs.emplace_back(n, n - 14, 7);
    jobs.emplace_back(81, 67, 7);
    for (int n = 68; n <= 79; n++) jobs.emplace_back(n, n - 16, 8);
    jobs.emplace_back(81, 65, 8);
    jobs.emplace_back(81, 63, 9);

    uint64_t grand_total = 0;
    auto t_all = chrono::steady_clock::now();
    CodeMat last_M{};
    int done_count = 0;

    for (size_t idx = 0; idx < jobs.size(); idx++) {
        auto [n, k, d] = jobs[idx];
        int r = (n - k) / 2;
        if (filter_r > 0 && r != filter_r) continue;
        string fname = "codes/gf64_elliptic_" + to_string(n) + "_" + to_string(k) + "_d" + to_string(d) + ".txt";
        CodeMat M;
        if (!load_code(fname, M)) { cerr << "Missing file: " << fname << "\n"; return 1; }
        assert(M.r == r && M.n == n);
        assert(verify_hso(M));
        assert(compute_rank(M) == r);

        auto t0 = chrono::steady_clock::now();
        auto [ok, checked] = certify_all_s_indep(M, num_threads, shard_id, shard_total);
        double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
        uint64_t expected = nCr(n, d - 1);
        assert(ok);
        if (shard_total == 1) assert(checked == expected);
        grand_total += checked;
        last_M = M;
        done_count++;
        printf("[%2zu/47] [[%2d,%2d,%d]]_8 | HSO=OK rk=%d | C(%d,%d)%s=%12llu ALL INDEP (%.2fs)\n",
               idx + 1, n, k, d, r, n, d - 1,
               shard_total > 1 ? ("[" + to_string(shard_id) + "/" + to_string(shard_total) + "]").c_str() : "",
               (unsigned long long)checked, dt);
        fflush(stdout);
    }

    // Fail-closed mutation controls on final checked matrix:
    // (a) Single-entry HSO mutation must fail verify_hso
    CodeMat hso_mut = last_M;
    int mut_c = 0;
    while (mut_c < hso_mut.n && hso_mut.col[mut_c][1] == 0) mut_c++;
    hso_mut.col[mut_c][0] ^= 1;
    assert(!verify_hso(hso_mut));

    // (b) Dependence-injection mutation control: set last column equal to sum of first 2 columns -> must fail DFS!
    CodeMat dep_mut = last_M;
    for (int i = 0; i < dep_mut.r; i++)
        dep_mut.col[dep_mut.n - 1][i] = dep_mut.col[0][i] ^ dep_mut.col[1][i];
    auto [dep_ok, dep_chk] = certify_all_s_indep(dep_mut, num_threads);
    assert(!dep_ok);

    double dt_all = chrono::duration<double>(chrono::steady_clock::now() - t_all).count();
    printf("\nVERIFIED %d CODES (%llu unreduced subsets checked in %.2fs on %d threads; HSO+DFS mutation controls FAIL_OK).\n",
           done_count, (unsigned long long)grand_total, dt_all, num_threads);
    return 0;
}
