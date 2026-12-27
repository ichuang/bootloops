// IT1 S1 hand-off line: relay belief propagation that lists every valid correction it finds.
//
// The message-passing leg is the serial min-sum leg with per-variable memory of BE1's frozen decoder
// (preset dmem_relay_px1: alpha 1, cap as in the source, first leg gamma 0.10 and 80 iterations, later legs
// 60 iterations with gammas drawn from [-0.14, 0.76] by the same splitmix64 stream). With LEGS large and STOP = 1 the
// first valid correction is the frozen decoder's answer whenever the frozen decoder does not fall back.
//
// Usage: s1h_relay MATRIX.txt LEGS STOP [CAP]   (syndromes on stdin, one line "d d d ..." per shot; empty line allowed)
// MATRIX.txt: "nc nv" then per mechanism: "llr free k d1 .. dk"; free = 1 marks mechanisms that the matching stage re-solves.
// Output per shot: "S <legs run> <number of distinct corrections>" then per distinct correction (distinct on the not-free part)
// "<leg> <times found> v v v ..." listing ALL mechanisms of its cheapest member.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31);
}
static const uint64_t SEEDV = 0x517cc1b727220a95ULL;
static inline double U01(uint64_t x) { return (double)(x >> 11) * (1.0 / 9007199254740992.0); }
int nc, nv;
vector<float> llr; vector<int> freev, vp, vc, cp, cv;
int main(int argc, char **argv) {
    if (argc < 4) { cerr << "usage\n"; return 2; }
    ifstream f(argv[1]); int legs = atoi(argv[2]), stop = atoi(argv[3]); float cap = argc > 4 ? atof(argv[4]) : 1000.0f;
    f >> nc >> nv; llr.resize(nv); freev.resize(nv); vp.assign(nv + 1, 0);
    vector<vector<int>> rows(nc);
    for (int v = 0; v < nv; ++v) { double l; int k; f >> l >> freev[v] >> k; llr[v] = (float)l; for (int i = 0; i < k; ++i) { int d; f >> d; vc.push_back(d); rows[d].push_back(v); } vp[v + 1] = vc.size(); }
    if (!f) { cerr << "bad matrix\n"; return 2; }
    cp.assign(nc + 1, 0); int maxdeg = 1;
    for (int c = 0; c < nc; ++c) { for (int v : rows[c]) cv.push_back(v); cp[c + 1] = cv.size(); maxdeg = max(maxdeg, (int)rows[c].size()); }
    vector<float> c2v(cv.size()), post(nv), prev(nv), plam(nv), g(nv), rv(maxdeg);
    vector<uint8_t> syn(nc); vector<int> act; string line;
    while (getline(cin, line)) {
        fill(syn.begin(), syn.end(), 0); istringstream is(line); int d, nd = 0; while (is >> d) { syn[d] ^= 1; ++nd; }
        prev = llr; map<vector<int>, array<double, 2>> found; map<vector<int>, pair<int, vector<int>>> best; int nvalid = 0, r = 0;
        if (!nd) { found[{}] = {0.0, 1.0}; best[{}] = {0, {}}; nvalid = stop; }
        for (; r < legs && nvalid < stop; ++r) {
            if (r == 0) fill(g.begin(), g.end(), 0.10f);
            else { uint64_t mix = SEEDV ^ ((uint64_t)r * 0x9e3779b97f4a7c15ULL);
                for (int v = 0; v < nv; ++v) { double u = U01(splitmix64(mix ^ (uint64_t)(v + 1))); g[v] = -0.14f + (0.76f - -0.14f) * (float)u; } }
            fill(c2v.begin(), c2v.end(), 0.f); fill(plam.begin(), plam.end(), 0.f); fill(post.begin(), post.end(), 0.f);
            int iters = r == 0 ? 80 : 60;
            for (int it = 0; it < iters; ++it) {
                for (int v = 0; v < nv; ++v) { float pv = min(max(prev[v], -cap), cap); float lam = (1.0f - g[v]) * llr[v] + g[v] * pv; lam = min(max(lam, -cap), cap); post[v] += (lam - plam[v]); plam[v] = lam; }
                for (int c = 0; c < nc; ++c) {
                    int b = cp[c], deg = cp[c + 1] - b; if (!deg) continue;
                    int st = syn[c] ? -1 : 1, am1 = -1; float m1 = 1e30f, m2 = 1e30f;
                    for (int i = 0; i < deg; ++i) { float m = post[cv[b + i]] - c2v[b + i]; m = min(max(m, -cap), cap); rv[i] = m; if (m < 0.f) st = -st; float a = fabs(m); if (a < m1) { m2 = m1; m1 = a; am1 = i; } else if (a < m2) m2 = a; }
                    for (int i = 0; i < deg; ++i) { int s = rv[i] < 0.f ? -st : st; float raw = (float)s * (i == am1 ? m2 : m1); raw = min(max(raw, -cap), cap); post[cv[b + i]] += (raw - c2v[b + i]); c2v[b + i] = raw; }
                }
                for (int v = 0; v < nv; ++v) prev[v] = min(max(post[v], -cap), cap);
                act.clear(); int uns = nd;
                for (int v = 0; v < nv; ++v) if (post[v] < 0.f) { act.push_back(v); for (int e = vp[v]; e < vp[v + 1]; ++e) { int c = vc[e]; syn[c] ^= 1; uns += syn[c] ? 1 : -1; } }
                for (int v : act) for (int e = vp[v]; e < vp[v + 1]; ++e) syn[vc[e]] ^= 1;
                if (!uns) {
                    double cost = 0; vector<int> key; for (int v : act) { cost += llr[v]; if (!freev[v]) key.push_back(v); }
                    auto q = found.find(key);
                    if (q == found.end()) { found[key] = {cost, 1.0}; best[key] = {r, act}; }
                    else { q->second[1] += 1; if (cost < q->second[0]) { q->second[0] = cost; best[key].second = act; } }
                    ++nvalid; break;
                }
            }
        }
        printf("S %d %zu\n", r, found.size());
        for (auto &kv : best) { printf("%d %d", kv.second.first, (int)found[kv.first][1]); for (int v : kv.second.second) printf(" %d", v); printf("\n"); }
        fflush(stdout);
    }
}
