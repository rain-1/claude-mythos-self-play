// Exhaustive search: polygonal chains of NSEG segments, every segment on a line through >= 2
// points of {0,1,2}^3, visiting all 27 points exactly once (MO 499505).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <omp.h>
using namespace std;
int n, NSEG, DCAP = 99;
int npt[300], pid[300][3]; double pt[300][3];
double S[300][300];
struct Ex { double b; int j; };
vector<Ex> ex[300];
const unsigned FULL = (1u << 27) - 1;
struct Sol { int line[16]; double a[16]; double end; };
long long nodes_total = 0;
unsigned full3[64]; int nfull3 = 0;
const size_t TB = 1ull << 28; unsigned long long *tab;
static inline unsigned long long keyof(int k, int i, double a, unsigned vis, int def, int p3) {
    long long aq = llround(a * 5040.0) + (1ll << 16);
    if (aq < 0 || aq >= (1ll << 17)) { fprintf(stderr, "param out of range\n"); exit(1); }
    return ((unsigned long long)vis) | ((unsigned long long)i << 27) | ((unsigned long long)k << 35) | ((unsigned long long)aq << 39) | ((unsigned long long)def << 56) | ((unsigned long long)p3 << 60) | (1ull << 63);
}
static inline size_t hsh(unsigned long long x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x & (TB - 1); }
static inline int c3(unsigned vis) { int c = 0; for (int q = 0; q < nfull3; q++) if (!(full3[q] & vis)) c++; return c; }

static inline unsigned cover(int i, double a, double b) { // points with param in (a,b] resp. [b,a)
    unsigned m = 0;
    if (b > a) { for (int k = 0; k < npt[i]; k++) if (pt[i][k] > a + 1e-9 && pt[i][k] < b + 1e-9) m |= 1u << pid[i][k]; }
    else       { for (int k = 0; k < npt[i]; k++) if (pt[i][k] < a - 1e-9 && pt[i][k] > b - 1e-9) m |= 1u << pid[i][k]; }
    return m;
}
void dfs(int k, int i, double a, unsigned vis, int def, int p3, Sol &cur, vector<Sol> &out, long long &nodes) {
    unsigned long long key = keyof(k, i, a, vis, def, p3); size_t h = hsh(key);
    if (tab[h] == key) return;
    size_t before = out.size();
    nodes++;
    cur.line[k] = i; cur.a[k] = a;
    int rem = 27 - __builtin_popcount(vis);
    if (k == NSEG - 1) { // last segment: free end
        for (int dir = -1; dir <= 1; dir += 2) {
            unsigned m = 0; double e = a; bool ok = true;
            // walk outward from a
            int order[3]; int c = 0;
            for (int q = 0; q < npt[i]; q++) order[c++] = q;
            if (dir < 0) reverse(order, order + c);
            for (int q = 0; q < c; q++) {
                double t = pt[i][order[q]];
                if ((t - a) * dir <= 1e-9) continue;
                unsigned bit = 1u << pid[i][order[q]];
                if (vis & bit) break;
                m |= bit; e = t;
                if ((vis | m) == FULL) break;
            }
            int cc = __builtin_popcount(m);
            if (cc == 3 && p3) ok = false;
            if (def + (cc < 2 ? 2 - cc : 0) > DCAP) ok = false;
            if (ok && (vis | m) == FULL) { cur.end = e; out.push_back(cur); }
        }
        if (out.size() == before) tab[h] = key;
        return;
    }
    for (const Ex &x : ex[i]) {
        if (fabs(x.b - a) < 1e-9) continue;
        unsigned m = cover(i, a, x.b);
        if (m & vis) continue;
        unsigned v2 = vis | m;
        int r2 = 27 - __builtin_popcount(v2);
        int sg = NSEG - 1 - k;
        int cc = __builtin_popcount(m);
        if (cc == 3 && p3) continue;
        int d2 = def + (cc < 2 ? 2 - cc : 0);
        if (d2 > DCAP) continue;
        int n3 = (cc == 3);
        if (r2 > 3 * sg) continue;
        if (r2 > 2 * sg) { int c = c3(v2); int hs = n3 ? sg / 2 : (sg + 1) / 2; if (r2 > 2 * sg + (c < hs ? c : hs)) continue; }
        dfs(k + 1, x.j, S[x.j][i], v2, d2, n3, cur, out, nodes);
    }
    if (out.size() == before) tab[h] = key;
}
int main(int argc, char **argv) {
    NSEG = argc > 1 ? atoi(argv[1]) : 13; if (argc > 2) DCAP = atoi(argv[2]);
    FILE *f = fopen("tables.txt", "r");
    if (fscanf(f, "%d", &n) != 1) return 1;
    for (int i = 0; i < n; i++) { fscanf(f, "%d", &npt[i]); for (int k = 0; k < npt[i]; k++) fscanf(f, "%d %lf", &pid[i][k], &pt[i][k]); }
    char buf[64];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { fscanf(f, "%63s", buf); S[i][j] = atof(buf); if (buf[0] == 'n') S[i][j] = NAN; }
    for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) if (j != i && !std::isnan(S[i][j])) ex[i].push_back({S[i][j], j}); }
    tab = (unsigned long long *)calloc(TB, 8);
    for (int i = 0; i < n; i++) if (npt[i] == 3) full3[nfull3++] = (1u << pid[i][0]) | (1u << pid[i][1]) | (1u << pid[i][2]);
    // first-level tasks: line i, exit (b,j), the first m grid points met walking back from b on one side
    struct Task { int i; double a, b; int j; };
    vector<Task> tasks;
    vector<int> reps; { FILE *g = fopen("reps.txt", "r"); int v; while (fscanf(g, "%d", &v) == 1) reps.push_back(v); fclose(g); }
    for (int i : reps) for (const Ex &x : ex[i]) for (int dir = -1; dir <= 1; dir += 2) {
        // start lies on the side dir of b; covered = grid points between
        vector<double> ts;
        for (int k = 0; k < npt[i]; k++) if ((pt[i][k] - x.b) * dir >= -1e-9) ts.push_back(pt[i][k]);
        sort(ts.begin(), ts.end(), [&](double u, double v) { return (u - x.b) * dir < (v - x.b) * dir; });
        for (size_t m = 0; m <= ts.size(); m++) {
            double a = (m == 0) ? x.b + dir * 1e-3 : ts[m - 1] + dir * 1e-3; // m = 0: nothing covered
            if (m == 0) continue; // a first segment that covers nothing is never needed
            tasks.push_back({i, a, x.b, x.j});
        }
    }
    fprintf(stderr, "%zu tasks\n", tasks.size());
    vector<Sol> all;
    #pragma omp parallel for schedule(dynamic, 8)
    for (size_t t = 0; t < tasks.size(); t++) {
        vector<Sol> out; Sol cur; long long nodes = 0;
        Task &T = tasks[t];
        unsigned m = cover(T.i, T.a, T.b);
        cur.line[0] = T.i; cur.a[0] = T.a;
        int cc = __builtin_popcount(m); int d0 = cc < 2 ? 2 - cc : 0;
        if (27 - cc <= 3 * (NSEG - 1) && d0 <= DCAP)
            dfs(1, T.j, S[T.j][T.i], m, d0, cc == 3, cur, out, nodes);
        #pragma omp critical
        { nodes_total += nodes; for (auto &s : out) all.push_back(s); }
    }
    fprintf(stderr, "nodes %lld solutions %zu\n", nodes_total, all.size());
    for (auto &s : all) { for (int k = 0; k < NSEG; k++) printf("%d %.6f ", s.line[k], s.a[k]); printf("%.6f\n", s.end); }
}
