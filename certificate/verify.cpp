// Exhaustive continuous-gap enclosure for c(2,n,4).
// Standard C++17 plus signed 128-bit integer products (GCC/Clang).
// Arguments: parameter file and optional n.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using i64 = int64_t;
using Wide = __int128_t;
constexpr i64 S = 10000000000LL;
constexpr int INF = 100000000;
constexpr int MAX_M = 1048576;
constexpr i64 RADIUS = S / 100; // box verified by check.py and parameters.py
void check(bool ok, const char *msg) {
    if (!ok)
        throw runtime_error(msg);
}
i64 divup(Wide a, i64 b) { return static_cast<i64>((a + b - 1) / b); }
i64 up(i64 a, i64 b) { return divup(Wide(a) * b, S); }
i64 down(i64 a, i64 b) { return static_cast<i64>(Wide(a) * b / S); }

// Bounds S*2*(1-cos(sqrt(z)*t))/z at fixed-point arguments.
// Taylor terms through j=10 for lower, j=9 for upper.
// 0<=z<=3, 0<=t<=1.5, so successive absolute terms decrease.
pair<i64, i64> H(i64 z, i64 t) {
    check(z >= 0 && z <= 3 * S && t >= 0 && 2 * t <= 3 * S, "H range");
    i64 l = down(t, t), r = up(t, t), lo = l, hi = r;
    for (int j = 2; j <= 10; j++) {
        int den = 2 * j * (2 * j - 1);
        l = down(down(down(l, z), t), t) / den;
        r = divup(up(up(up(r, z), t), t), den);
        if (j % 2 == 0) {
            lo -= r;
            if (j < 10)
                hi -= l;
        } else {
            lo += l;
            hi += r;
        }
    }
    return {lo, hi};
}
struct Problem {
    int n;
    i64 zlo, zhi, Lhi;
    vector<vector<i64>> refs;
    bool read(istream &in) {
        int k;
        if (!(in >> n >> zlo >> zhi >> Lhi >> k))
            return false;
        check(n >= 5 && n < 61 && k >= 0 && k <= 4 && 0 <= zlo && zlo <= zhi &&
                  zhi <= 3 * S && Lhi <= 100 * S,
              "header");
        refs.assign(k, vector<i64>(n));
        for (auto &v : refs)
            for (i64 &j : v)
                check(bool(in >> j) && 0 <= j && j <= S, "reference");
        return true;
    }
};
struct Grid {
    int m;
    vector<i64> h;
    i64 goal;
    Grid(int m_, const Problem &p) : m(m_), h(3 * m / 2 + 1), goal(3 * H(p.zhi, S).first) {
        for (int i = 0; i <= 3 * m / 2; i++) {
            h[i] = H(p.zlo, divup(Wide(i) * S, m)).second;
            if (i)
                h[i] = max(h[i], h[i - 1]);
        }
    }
    // Inputs are zero-based bins, so endpoints are (index+1)/m.
    bool ok(int a, int b, int c) const {
        ++a;
        ++b;
        ++c;
        int sum = a + b + c;
        if (2 * sum >= 3 * m)
            return true;
        return h[a] + h[b] + h[c] + h[a + b] + h[b + c] + h[sum] >= goal;
    }
};
struct State {
    int a, b, f = INF, r = INF;
};
struct Layer {
    vector<State> v; // sorted by (a,b)
    vector<int> tr;  // sorted by (b,a)
    vector<int> pos; // bucket starts by b
    void index(int m) {
        pos.assign(m + 1, 0);
        tr.resize(v.size());
        for (auto &c : v)
            ++pos[c.b];
        for (int j = 1; j <= m; j++)
            pos[j] += pos[j - 1];
        for (int i = (int)v.size() - 1; i >= 0; i--)
            tr[--pos[v[i].b]] = i;
    }
};
using Path = vector<Layer>;
struct Stats {
    i64 nodes = 0, nonempty = 0, states = 0, retained = 0, local = 0;
};
struct Search {
    const Problem &p;
    int n;
    vector<Grid> grids;
    vector<Stats> stats;

    Search(const Problem &p_) : p(p_), n(p.n), stats(25) {
        grids.reserve(22);
        check(n >= 5 && n % 3 != 0, "finite case");
    }

    int binsum(int m, int P, int Q) const {
        return max(P + Q, (n >= 7 ? (m + 4) / 5 : 0)) - 2;
    }
    // At n=13, use a second bisection into g4<=.64 and g4>=.64
    // to separate the two reflected minimizers.
    bool sideOK(int side, int k, int a, int m) const {
        if (k != 4 || side == 0)
            return true;
        return side < 0 ? 25 * a <= 16 * m : 25 * (a + 1) >= 16 * m;
    }
    // Subdivide retained cells in lexicographic order.
    void refine(Layer &dst, const Layer &src, int m, int P, int Q, int k, int side) {
        const int low = binsum(m, P, Q);
        const auto &v = src.v;
        size_t i = 0;
        while (i < v.size()) {
            size_t end = i + 1;
            while (end < v.size() && v[end].a == v[i].a)
                ++end;
            for (int e = 0; e < 2; e++) {
                int a = 2 * v[i].a + e;
                if (!sideOK(side, k, a, m))
                    continue;
                if (k == 2 && (a < P || a + Q < low))
                    continue;
                for (size_t t = i; t < end; t++)
                    for (int z = 0; z < 2; z++) {
                        int b = 2 * v[t].b + z;
                        if (a + b < low || !sideOK(side, k + 1, b, m))
                            continue;
                        if (k == n - 2 && (b < Q || b + P < low))
                            continue;
                        dst.v.push_back({a, b});
                    }
            }
            i = end;
        }
        dst.index(m);
    }
    // Minimum prefix ending in (a,b) extends some (t,a).
    // A nondecreasing feasibility predicate permits a suffix scan.
    static void prefix(Layer &dst, const Layer &src, const Grid &G) {
        int last = -1, ptr = 0, end = 0, best = INF;
        for (auto &c : dst.v) {
            int a = c.a;
            if (a != last) {
                last = a;
                ptr = src.pos[a + 1];
                end = src.pos[a];
                best = INF;
            }
            while (ptr > end) {
                auto &u = src.v[src.tr[ptr - 1]];
                if (!G.ok(u.a, a, c.b))
                    break;
                best = min(best, u.f);
                --ptr;
            }
            c.f = best + c.b;
        }
    }
    // Minimum suffix beginning in (a,b) extends toward (b,t).
    static void suffix(Layer &dst, const Layer &src, const Grid &G) {
        int pos = 0;
        for (int b = 0; b < G.m; b++) {
            int start = pos, best = INF;
            while (pos < (int)src.v.size() && src.v[pos].a == b)
                ++pos;
            int ptr = pos;
            for (int j = dst.pos[b]; j < dst.pos[b + 1]; j++) {
                auto &c = dst.v[dst.tr[j]];
                while (ptr > start) {
                    const auto &u = src.v[ptr - 1];
                    if (!G.ok(c.a, b, u.b))
                        break;
                    best = min(best, u.r);
                    --ptr;
                }
                c.r = best + c.a;
            }
        }
    }
    bool prune(Path &w, const Grid &G, int P, int Q, int budget, Stats &record) {
        auto &first = w.front();
        auto &last = w.back();
        for (auto &c : first.v)
            if (G.ok(P, Q, c.a) && G.ok(Q, c.a, c.b))
                c.f = c.a + c.b;
        for (int k = 1; k < (int)w.size(); k++)
            prefix(w[k], w[k - 1], G);
        int best = INF;
        for (auto &c : last.v)
            if (G.ok(c.a, c.b, P) && G.ok(c.b, P, Q)) {
                c.r = c.a + c.b;
                best = min(best, c.f);
            }
        if (best > budget)
            return false;
        for (int k = (int)w.size() - 2; k >= 0; --k)
            suffix(w[k], w[k + 1], G);
        for (auto &row : w) {
            auto &v = row.v;
            v.erase(remove_if(v.begin(), v.end(),
                              [&](const State &c) { return c.f + c.r - c.a - c.b > budget; }),
                    v.end());
            if (v.empty())
                return false;
            record.retained += v.size();
            vector<int>().swap(row.pos);
            vector<int>().swap(row.tr);
        }
        return true;
    }
    bool local(const Path &w, int m, int P, int Q) const {
        // The references are floors to S units, within 2/S of the exact values.
        for (const auto &ref : p.refs) {
            auto near = [&](int k, int a) {
                return a * S >= (ref[k] + 2 - RADIUS) * m &&
                       (a + 1) * S <= (ref[k] - 2 + RADIUS) * m;
            };
            if (!near(0, P) || !near(1, Q))
                continue;
            bool valid = true;
            for (int k = 2; k <= n - 2 && valid; k++)
                for (auto &c : w[k - 2].v) {
                    if (!near(k, c.a) || !near(k + 1, c.b)) {
                        valid = false;
                        break;
                    }
                }
            if (valid)
                return true;
        }
        return false;
    }
    void node(int lev, int P, int Q, const Path &parent, int side) {
        int m = 1 << lev;
        if (P > Q || (P + Q) * i64(n) * S > 2 * p.Lhi * m)
            return;
        check(m <= MAX_M, "inconclusive: grid limit reached");
        if (n == 13 && m == 128 && side == 0) {
            node(lev, P, Q, parent, -1);
            node(lev, P, Q, parent, 1);
            return;
        }
        if ((int)grids.size() < lev)
            grids.emplace_back(m, p);
        auto &G = grids[lev - 1];
        Stats &record = stats[lev];
        ++record.nodes;
        // Include the equality case, including exactly integral budgets.
        int budget = int(p.Lhi * m / S) - P - Q;
        Path w(n - 3);
        for (int k = 2; k <= n - 2; k++) {
            refine(w[k - 2], parent[k - 2], m, P, Q, k, side);
            if (w[k - 2].v.empty())
                return;
            record.states += w[k - 2].v.size();
        }
        if (!prune(w, G, P, Q, budget, record))
            return;
        ++record.nonempty;
        if (local(w, m, P, Q)) {
            ++record.local;
            return;
        }
        branch(lev, P, Q, w, side);
    }
    void branch(int lev, int P, int Q, const Path &parent, int side) {
        for (int i = 2 * P; i <= 2 * P + 1; i++)
            for (int j = 2 * Q; j <= 2 * Q + 1; j++)
                node(lev + 1, i, j, parent, side);
    }
    void run() {
        Path root(n - 3);
        for (auto &l : root)
            l.v.push_back({0, 0});
        branch(0, 0, 0, root, 0);
        i64 all = 0, localct = 0, nodes = 0;
        int last = 0;
        for (int j = 1; j < (int)stats.size() && stats[j].nodes; j++) {
            auto r = stats[j];
            all += r.states;
            localct += r.local;
            nodes += r.nodes;
            last = 1 << j;
            cout << "level " << n << " " << last << " " << r.nodes << " " << r.nonempty << " "
                 << r.states << " " << r.retained << " " << r.local << "\n";
        }
        cout << "PASS n=" << n << " max_grid=" << last << " nodes=" << nodes
             << " states=" << all << " local=" << localct << endl;
    }
};
int main(int argc, char **argv) {
    try {
        check(argc == 2 || argc == 3, "usage: verify parameters.txt [n]");
        ifstream f(argv[1]);
        check(bool(f), "input file");
        Problem p;
        int runs = 0;
        while (p.read(f)) {
            if (argc == 3 && stoi(argv[2]) != p.n)
                continue;
            Search(p).run();
            ++runs;
        }
        check(runs == (argc == 2 ? 37 : 1), "missing case");
        return 0;
    } catch (const exception &e) {
        cerr << "FAILED: " << e.what() << endl;
        return 1;
    }
}
