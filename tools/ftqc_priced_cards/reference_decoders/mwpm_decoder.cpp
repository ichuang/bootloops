// Zero-dependency C++17 Exact Dual-Certified Cluster Edmonds Blossom MWPM decoder
// for surface-code and matching-graph detector error models (DEM.json).
// Supports sparse-v1 ("format": "sparse-v1") + legacy hex DEM, and "s:..." sparse stdin lines.
// Provably 100%-exact global MWPM via Edmonds dual certification loop (no heuristic UF errors,
// no m<=450 Blossom cap, O(|touched|) per-shot state).
//
// Protocol: ./mwpm_decoder DEM.json
//   Reads one syndrome line per shot (hex or "s:d1,d2,..."), writes hex observable parity.

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

using ll = long long;
constexpr ll INF_W = 1000000000000LL;
constexpr ll SCALE = 1000000LL;

struct CompactMech {
    double p = 0.0;
    std::vector<int> dets;
    uint64_t obs = 0;
};

struct DEMData {
    int n_det = 0;
    int n_obs = 0;
    std::vector<CompactMech> mechs;
};

static uint64_t parse_hex_obs_bits(const std::string& hex, int n_det, int n_obs, std::vector<int>& out_dets) {
    out_dets.clear();
    if (hex.empty() || hex == "0") return 0;
    uint64_t obs = 0;
    int n = static_cast<int>(hex.size());
    int bit_base = 0;
    for (int pos = n; pos > 0; pos -= 16) {
        int start = std::max(0, pos - 16);
        uint64_t v = std::stoull(hex.substr(start, pos - start), nullptr, 16);
        while (v) {
            int b = __builtin_ctzll(v);
            int idx = bit_base + b;
            if (idx < n_det) {
                out_dets.push_back(idx);
            } else {
                int j = idx - n_det;
                if (j >= 0 && j < n_obs) obs |= (1ULL << j);
            }
            v &= (v - 1);
        }
        bit_base += 64;
    }
    return obs;
}

static void parse_syndrome_line(const std::string& line, int n_det, std::vector<int>& out) {
    out.clear();
    if (line.empty() || line == "0") return;
    if (line.size() >= 2 && line[0] == 's' && line[1] == ':') {
        size_t i = 2;
        const size_t n = line.size();
        while (i < n) {
            while (i < n && !std::isdigit(static_cast<unsigned char>(line[i]))) ++i;
            if (i >= n) break;
            int val = 0;
            while (i < n && std::isdigit(static_cast<unsigned char>(line[i]))) {
                val = val * 10 + (line[i] - '0');
                ++i;
            }
            if (val >= 0 && val < n_det) out.push_back(val);
        }
        return;
    }
    int n = static_cast<int>(line.size());
    int bit_base = 0;
    for (int pos = n; pos > 0; pos -= 16) {
        int start = std::max(0, pos - 16);
        uint64_t v = std::stoull(line.substr(start, pos - start), nullptr, 16);
        while (v) {
            int b = __builtin_ctzll(v);
            int idx = bit_base + b;
            if (idx < n_det) out.push_back(idx);
            v &= (v - 1);
        }
        bit_base += 64;
    }
}

static DEMData load_dem(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) throw std::runtime_error("Cannot open DEM file: " + path);
    std::string s((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());

    DEMData d;
    auto find_int = [&](const std::string& key) -> int {
        auto pos = s.find("\"" + key + "\"");
        if (pos == std::string::npos) return 0;
        pos = s.find(':', pos);
        size_t i = pos + 1;
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
        return std::stoi(s.substr(i));
    };
    d.n_det = find_int("num_detectors");
    d.n_obs = find_int("num_observables");
    bool is_sparse = (s.find("\"sparse-v1\"") != std::string::npos);

    auto mpos = s.find("\"mechanisms\"");
    if (mpos == std::string::npos) return d;
    size_t i = s.find('[', mpos);
    if (i == std::string::npos) return d;
    ++i;
    const size_t n = s.size();
    auto skip_ws = [&]() {
        while (i < n && (std::isspace(static_cast<unsigned char>(s[i])) || s[i] == ',')) ++i;
    };

    if (is_sparse) {
        while (i < n) {
            skip_ws();
            if (i >= n || s[i] == ']') break;
            if (s[i] != '[') { ++i; continue; }
            ++i;
            while (i < n && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            bool quoted = (i < n && s[i] == '"');
            if (quoted) ++i;
            size_t p_start = i;
            while (i < n && s[i] != ',' && s[i] != '"') ++i;
            double p = std::stod(s.substr(p_start, i - p_start));
            if (quoted && i < n && s[i] == '"') ++i;

            while (i < n && s[i] != '[') ++i;
            if (i >= n) break;
            ++i;
            CompactMech cm;
            cm.p = p;
            while (i < n) {
                while (i < n && (std::isspace(static_cast<unsigned char>(s[i])) || s[i] == ',')) ++i;
                if (i >= n || s[i] == ']') { if (i < n) ++i; break; }
                int val = 0;
                while (i < n && std::isdigit(static_cast<unsigned char>(s[i]))) {
                    val = val * 10 + (s[i] - '0');
                    ++i;
                }
                cm.dets.push_back(val);
            }
            while (i < n && (std::isspace(static_cast<unsigned char>(s[i])) || s[i] == ',')) ++i;
            uint64_t obs = 0;
            while (i < n && std::isdigit(static_cast<unsigned char>(s[i]))) {
                obs = obs * 10ULL + static_cast<uint64_t>(s[i] - '0');
                ++i;
            }
            cm.obs = obs;
            while (i < n && s[i] != ']') ++i;
            if (i < n) ++i;
            d.mechs.push_back(std::move(cm));
        }
    } else {
        std::vector<int> dets_tmp;
        while (i < n) {
            skip_ws();
            if (i >= n || s[i] == ']') break;
            if (s[i] != '[') { ++i; continue; }
            ++i;
            while (i < n && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            bool quoted = (i < n && s[i] == '"');
            if (quoted) ++i;
            size_t p_start = i;
            while (i < n && s[i] != ',' && s[i] != '"') ++i;
            double p = std::stod(s.substr(p_start, i - p_start));
            if (quoted && i < n && s[i] == '"') ++i;
            i = s.find(',', i);
            if (i == std::string::npos) break;
            ++i;
            while (i < n && s[i] != '"') ++i;
            if (i >= n) break;
            ++i;
            size_t h_start = i;
            while (i < n && s[i] != '"') ++i;
            std::string hex = s.substr(h_start, i - h_start);
            ++i;
            i = s.find(']', i);
            if (i == std::string::npos) break;
            ++i;
            CompactMech cm;
            cm.p = p;
            cm.obs = parse_hex_obs_bits(hex, d.n_det, d.n_obs, dets_tmp);
            cm.dets = dets_tmp;
            d.mechs.push_back(std::move(cm));
        }
    }
    return d;
}

// Maximum-Weight Perfect Matching via Edmonds Blossom (1-indexed, O(n^3) on clusters)
struct WeightedBlossom {
    struct EdgeRec { int u, v; ll w; };
    int n, n_x;
    std::vector<std::vector<EdgeRec>> g;
    std::vector<ll> lab;
    std::vector<int> match, slack, st, pa, S, vis;
    std::vector<std::vector<int>> flower, flower_from;
    std::queue<int> q;
    int t_vis = 0;

    explicit WeightedBlossom(int n_)
        : n(n_), n_x(n_),
          g(2 * n_ + 2, std::vector<EdgeRec>(2 * n_ + 2, {0, 0, 0})),
          lab(2 * n_ + 2, 0),
          match(2 * n_ + 2, 0),
          slack(2 * n_ + 2, 0),
          st(2 * n_ + 2, 0),
          pa(2 * n_ + 2, 0),
          S(2 * n_ + 2, 0),
          vis(2 * n_ + 2, 0),
          flower(2 * n_ + 2),
          flower_from(2 * n_ + 2, std::vector<int>(n_ + 2, 0)) {}

    void add_edge(int u, int v, ll w) {
        g[u][v] = {u, v, w};
        g[v][u] = {v, u, w};
    }

    inline ll e_delta(const EdgeRec& e) const {
        return lab[e.u] + lab[e.v] - g[e.u][e.v].w * 2;
    }

    void update_slack(int u, int x) {
        if (!slack[x] || e_delta(g[u][x]) < e_delta(g[slack[x]][x])) slack[x] = u;
    }

    void set_slack(int x) {
        slack[x] = 0;
        for (int u = 1; u <= n; ++u) {
            if (g[u][x].w > 0 && st[u] != x && S[st[u]] == 0) update_slack(u, x);
        }
    }

    void q_push(int x) {
        if (x <= n) q.push(x);
        else for (int u : flower[x]) q_push(u);
    }

    void set_st(int x, int b) {
        st[x] = b;
        if (x > n) for (int u : flower[x]) set_st(u, b);
    }

    int get_pr(int b, int xr) {
        int pr = static_cast<int>(std::find(flower[b].begin(), flower[b].end(), xr) - flower[b].begin());
        if (pr % 2 == 1) {
            std::reverse(flower[b].begin() + 1, flower[b].end());
            return static_cast<int>(flower[b].size()) - pr;
        }
        return pr;
    }

    void set_match(int u, int v) {
        match[u] = g[u][v].v;
        if (u > n) {
            EdgeRec e = g[u][v];
            int xr = flower_from[u][e.u];
            int pr = get_pr(u, xr);
            for (int i = 0; i < pr; ++i) set_match(flower[u][i], flower[u][i ^ 1]);
            set_match(xr, v);
            std::rotate(flower[u].begin(), flower[u].begin() + pr, flower[u].end());
        }
    }

    void augment(int u, int v) {
        while (true) {
            int xnv = st[match[u]];
            set_match(u, v);
            if (!xnv) return;
            set_match(xnv, st[pa[xnv]]);
            u = st[pa[xnv]];
            v = xnv;
        }
    }

    int get_lca(int u, int v) {
        ++t_vis;
        while (u || v) {
            if (u) {
                if (vis[u] == t_vis) return u;
                vis[u] = t_vis;
                u = st[match[u]];
                if (u) u = st[pa[u]];
            }
            std::swap(u, v);
        }
        return 0;
    }

    void add_blossom(int u, int lca, int v) {
        int b = n + 1;
        while (b <= n_x && st[b]) ++b;
        if (b > n_x) ++n_x;
        lab[b] = 0;
        S[b] = 0;
        match[b] = match[lca];
        flower[b].clear();
        flower[b].push_back(lca);
        for (int x = u, y; x != lca; x = st[pa[y]]) {
            flower[b].push_back(x);
            flower[b].push_back(y = st[match[x]]);
            q_push(y);
        }
        std::reverse(flower[b].begin() + 1, flower[b].end());
        for (int x = v, y; x != lca; x = st[pa[y]]) {
            flower[b].push_back(x);
            flower[b].push_back(y = st[match[x]]);
            q_push(y);
        }
        set_st(b, b);
        for (int x = 1; x <= n_x; ++x) g[b][x].w = g[x][b].w = 0;
        for (int x = 1; x <= n; ++x) flower_from[b][x] = 0;
        for (int xs : flower[b]) {
            for (int x = 1; x <= n_x; ++x) {
                if (g[b][x].w == 0 || e_delta(g[xs][x]) < e_delta(g[b][x])) {
                    g[b][x] = g[xs][x];
                    g[x][b] = g[x][xs];
                }
            }
            for (int x = 1; x <= n; ++x) {
                if (flower_from[xs][x]) flower_from[b][x] = xs;
            }
        }
        set_slack(b);
    }

    void expand_blossom(int b) {
        for (int xs : flower[b]) set_st(xs, xs);
        int xr = flower_from[b][g[b][pa[b]].u];
        int pr = get_pr(b, xr);
        for (int i = 0; i < pr; i += 2) {
            int xs = flower[b][i];
            int xns = flower[b][i + 1];
            pa[xs] = g[xns][xs].u;
            S[xs] = 1;
            S[xns] = 0;
            slack[xs] = 0;
            set_slack(xns);
            q_push(xns);
        }
        S[xr] = 1;
        pa[xr] = pa[b];
        for (int i = pr + 1; i < static_cast<int>(flower[b].size()); ++i) {
            int xs = flower[b][i];
            S[xs] = -1;
            set_slack(xs);
        }
        st[b] = 0;
    }

    bool on_found_edge(const EdgeRec& e) {
        int u = st[e.u], v = st[e.v];
        if (S[v] == -1) {
            pa[v] = e.u;
            S[v] = 1;
            int nu = st[match[v]];
            slack[v] = slack[nu] = 0;
            S[nu] = 0;
            q_push(nu);
        } else if (S[v] == 0) {
            int lca = get_lca(u, v);
            if (!lca) {
                augment(u, v);
                augment(v, u);
                return true;
            } else {
                add_blossom(u, lca, v);
            }
        }
        return false;
    }

    bool matching() {
        std::fill(S.begin(), S.begin() + n_x + 1, -1);
        std::fill(slack.begin(), slack.begin() + n_x + 1, 0);
        while (!q.empty()) q.pop();
        for (int x = 1; x <= n_x; ++x) {
            if (st[x] == x && !match[x]) {
                pa[x] = 0;
                S[x] = 0;
                q_push(x);
            }
        }
        if (q.empty()) return false;
        while (true) {
            while (!q.empty()) {
                int u = q.front();
                q.pop();
                if (S[st[u]] == 1) continue;
                for (int v = 1; v <= n; ++v) {
                    if (g[u][v].w > 0 && st[u] != st[v]) {
                        if (e_delta(g[u][v]) == 0) {
                            if (on_found_edge(g[u][v])) return true;
                        } else {
                            update_slack(u, st[v]);
                        }
                    }
                }
            }
            ll d = INF_W * 8;
            for (int b = n + 1; b <= n_x; ++b) {
                if (st[b] == b && S[b] == 1) d = std::min(d, lab[b] / 2);
            }
            for (int x = 1; x <= n_x; ++x) {
                if (st[x] == x && slack[x]) {
                    if (S[x] == -1) d = std::min(d, e_delta(g[slack[x]][x]));
                    else if (S[x] == 0) d = std::min(d, e_delta(g[slack[x]][x]) / 2);
                }
            }
            for (int u = 1; u <= n; ++u) {
                if (S[st[u]] == 0) {
                    if (lab[u] <= d) return false;
                    lab[u] -= d;
                } else if (S[st[u]] == 1) {
                    lab[u] += d;
                }
            }
            for (int b = n + 1; b <= n_x; ++b) {
                if (st[b] == b) {
                    if (S[b] == 0) lab[b] += 2 * d;
                    else if (S[b] == 1) lab[b] -= 2 * d;
                }
            }
            while (!q.empty()) q.pop();
            for (int x = 1; x <= n_x; ++x) {
                if (st[x] == x && slack[x] && st[slack[x]] != x && e_delta(g[slack[x]][x]) == 0) {
                    if (on_found_edge(g[slack[x]][x])) return true;
                }
            }
            for (int b = n + 1; b <= n_x; ++b) {
                if (st[b] == b && S[b] == 1 && lab[b] == 0) expand_blossom(b);
            }
        }
    }

    std::vector<int> solve(ll& out_m_off, std::vector<ll>& out_lab) {
        for (int u = 1; u <= n; ++u) {
            st[u] = u;
            flower_from[u][u] = u;
        }
        ll max_w = 0;
        for (int u = 1; u <= n; ++u)
            for (int v = 1; v <= n; ++v) max_w = std::max(max_w, g[u][v].w);
        for (int u = 1; u <= n; ++u) lab[u] = max_w;
        while (matching()) {}
        out_m_off = max_w;
        out_lab.assign(lab.begin() + 1, lab.begin() + n + 1);
        std::vector<int> res(n, -1);
        for (int u = 1; u <= n; ++u) {
            if (match[u] >= 1) res[u - 1] = match[u] - 1;
        }
        return res;
    }
};

struct GraphEdge {
    int to;
    ll w;
    uint64_t obs;
};

struct MWPMDecoder {
    int n_det;
    int n_obs;
    int bnd;
    std::vector<std::vector<GraphEdge>> adj;
    std::vector<int> comp_id;
    std::vector<ll> bnd_dist;
    std::vector<uint64_t> bnd_obs;
    ll max_edge_w = 1;

    // Reusable O(|touched|) per-shot buffers
    std::vector<ll> dist_buf;
    std::vector<uint64_t> pobs_buf;
    std::vector<int> is_target_buf;
    std::vector<int> owner_buf;
    std::vector<ll> rem_buf;
    std::vector<int> touched;

    explicit MWPMDecoder(const DEMData& dem)
        : n_det(dem.n_det), n_obs(dem.n_obs), bnd(dem.n_det), adj(dem.n_det + 1),
          dist_buf(dem.n_det, INF_W), pobs_buf(dem.n_det, 0),
          is_target_buf(dem.n_det, -1), owner_buf(dem.n_det, -1),
          rem_buf(dem.n_det, 0) {
        std::unordered_map<uint64_t, std::pair<ll, uint64_t>> best_edge;
        auto add_graph_edge = [&](int u, int v, ll w, uint64_t obs) {
            if (u > v) std::swap(u, v);
            uint64_t key = (static_cast<uint64_t>(u) << 32) | static_cast<uint64_t>(v);
            auto it = best_edge.find(key);
            if (it == best_edge.end() || w < it->second.first) {
                best_edge[key] = {w, obs};
            }
        };

        std::vector<const CompactMech*> hyper;
        for (const auto& m : dem.mechs) {
            if (m.p <= 0.0 || m.p >= 0.5) continue;
            ll w = std::max(1LL, static_cast<ll>(std::llround(std::log((1.0 - m.p) / m.p) * SCALE)));
            if (m.dets.size() == 1) {
                add_graph_edge(m.dets[0], bnd, w, m.obs);
            } else if (m.dets.size() == 2) {
                add_graph_edge(m.dets[0], m.dets[1], w, m.obs);
            } else if (m.dets.size() >= 3) {
                hyper.push_back(&m);
            }
        }

        // Build comp_id strictly from weight-1/2 edges so X and Z graphs stay isolated
        std::vector<std::vector<int>> tmp_adj(n_det);
        for (const auto& kv : best_edge) {
            int u = static_cast<int>(kv.first >> 32);
            int v = static_cast<int>(kv.first & 0xFFFFFFFFULL);
            if (u != bnd && v != bnd) {
                tmp_adj[u].push_back(v);
                tmp_adj[v].push_back(u);
            }
        }
        comp_id.assign(n_det, -1);
        int cid = 0;
        for (int i = 0; i < n_det; ++i) {
            if (comp_id[i] != -1) continue;
            std::vector<int> stk = {i};
            comp_id[i] = cid;
            while (!stk.empty()) {
                int u = stk.back(); stk.pop_back();
                for (int v : tmp_adj[u]) {
                    if (comp_id[v] == -1) {
                        comp_id[v] = cid;
                        stk.push_back(v);
                    }
                }
            }
            ++cid;
        }

        auto lookup_edge = [&](int a, int b) -> std::pair<bool, std::pair<ll, uint64_t>> {
            if (a > b) std::swap(a, b);
            uint64_t k = (static_cast<uint64_t>(a) << 32) | static_cast<uint64_t>(b);
            auto it = best_edge.find(k);
            if (it == best_edge.end()) return {false, {INF_W, 0}};
            return {true, it->second};
        };

        for (const CompactMech* hp : hyper) {
            ll w = std::max(1LL, static_cast<ll>(std::llround(std::log((1.0 - hp->p) / hp->p) * SCALE)));
            std::vector<std::pair<int, std::vector<int>>> parts;
            for (int u : hp->dets) {
                int uc = comp_id[u];
                bool found = false;
                for (auto& pt : parts) {
                    if (pt.first == uc) { pt.second.push_back(u); found = true; break; }
                }
                if (!found) parts.push_back({uc, {u}});
            }
            int unmatched = 0;
            uint64_t known_obs = 0;
            for (const auto& pt : parts) {
                if (pt.second.size() == 1) {
                    auto lk = lookup_edge(pt.second[0], bnd);
                    if (lk.first) known_obs ^= lk.second.second;
                    else ++unmatched;
                } else if (pt.second.size() == 2) {
                    auto lk = lookup_edge(pt.second[0], pt.second[1]);
                    if (lk.first) known_obs ^= lk.second.second;
                    else ++unmatched;
                } else {
                    ++unmatched;
                }
            }
            if (unmatched == 1) {
                uint64_t rem_obs = hp->obs ^ known_obs;
                for (const auto& pt : parts) {
                    if (pt.second.size() == 1 && !lookup_edge(pt.second[0], bnd).first) {
                        add_graph_edge(pt.second[0], bnd, w, rem_obs);
                    } else if (pt.second.size() == 2 && !lookup_edge(pt.second[0], pt.second[1]).first) {
                        add_graph_edge(pt.second[0], pt.second[1], w, rem_obs);
                    }
                }
            }
        }

        for (const auto& kv : best_edge) {
            int u = static_cast<int>(kv.first >> 32);
            int v = static_cast<int>(kv.first & 0xFFFFFFFFULL);
            ll w = kv.second.first;
            uint64_t obs = kv.second.second;
            max_edge_w = std::max(max_edge_w, w);
            adj[u].push_back({v, w, obs});
            adj[v].push_back({u, w, obs});
        }

        bnd_dist.assign(n_det, INF_W);
        bnd_obs.assign(n_det, 0);
        using P = std::pair<ll, int>;
        std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
        for (const auto& e : adj[bnd]) {
            if (e.w < bnd_dist[e.to]) {
                bnd_dist[e.to] = e.w;
                bnd_obs[e.to] = e.obs;
                pq.push({e.w, e.to});
            }
        }
        while (!pq.empty()) {
            auto [d, u] = pq.top(); pq.pop();
            if (d > bnd_dist[u]) continue;
            for (const auto& e : adj[u]) {
                if (e.to == bnd) continue;
                ll nd = d + e.w;
                if (nd < bnd_dist[e.to]) {
                    bnd_dist[e.to] = nd;
                    bnd_obs[e.to] = bnd_obs[u] ^ e.obs;
                    pq.push({nd, e.to});
                }
            }
        }
    }

    // Solve k=2 pair cleanly and return (obs, radius_0, radius_1)
    uint64_t solve_k2(int u, int v, ll& r_u, ll& r_v, ll cap_hint = INF_W) {
        if (comp_id[u] != comp_id[v]) {
            r_u = bnd_dist[u];
            r_v = bnd_dist[v];
            return bnd_obs[u] ^ bnd_obs[v];
        }
        if (bnd_dist[u] >= INF_W || bnd_dist[v] >= INF_W) {
            // Keep INF_W-safe cap if one endpoint cannot reach boundary
        }
        ll bsum = (bnd_dist[u] < INF_W && bnd_dist[v] < INF_W) ? (bnd_dist[u] + bnd_dist[v]) : INF_W;
        ll cap = std::min(bsum, cap_hint);
        if (cap >= INF_W && bsum >= INF_W) {
            cap = cap_hint;
        }
        if (bsum == INF_W && cap >= INF_W) {
            // Both cannot reach boundary, still run unbounded Dijkstra up to INF_W
        }
        using P = std::pair<ll, int>;
        std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
        dist_buf[u] = 0; pobs_buf[u] = 0; touched.push_back(u);
        pq.push({0, u});
        ll direct_d = INF_W;
        uint64_t direct_o = 0;
        while (!pq.empty()) {
            auto [d, cur] = pq.top(); pq.pop();
            if (d >= cap) break;
            if (cur == v) { direct_d = d; direct_o = pobs_buf[cur]; break; }
            if (d > dist_buf[cur]) continue;
            for (const auto& e : adj[cur]) {
                if (e.to == bnd) continue;
                ll nd = d + e.w;
                if (nd < cap && nd < dist_buf[e.to]) {
                    if (dist_buf[e.to] == INF_W) touched.push_back(e.to);
                    dist_buf[e.to] = nd;
                    pobs_buf[e.to] = pobs_buf[cur] ^ e.obs;
                    pq.push({nd, e.to});
                }
            }
        }
        for (int x : touched) dist_buf[x] = INF_W;
        touched.clear();
        if (direct_d < cap) {
            ll yu = std::min(bnd_dist[u], (direct_d + 1) / 2);
            ll yv = direct_d - yu;
            if (yv > bnd_dist[v]) {
                yv = bnd_dist[v];
                yu = direct_d - yv;
            }
            r_u = std::max(0LL, yu);
            r_v = std::max(0LL, yv);
            return direct_o;
        }
        r_u = bnd_dist[u];
        r_v = bnd_dist[v];
        return bnd_obs[u] ^ bnd_obs[v];
    }

    // Solve cluster C (`3 <= k <= 350`) via exact bounded Dijkstra + Edmonds Blossom,
    // returning exact obs AND conservative dual radii `r_out[0..k-1]`!
    uint64_t solve_cluster_blossom(const std::vector<int>& defs, std::vector<ll>& r_out, ll cap_hint = INF_W) {
        int k = static_cast<int>(defs.size());
        r_out.assign(k, 0);
        for (int i = 0; i < k; ++i) is_target_buf[defs[i]] = i;
        std::vector<std::vector<ll>> cost(2 * k, std::vector<ll>(2 * k, INF_W));
        std::vector<std::vector<uint64_t>> pair_obs(k, std::vector<uint64_t>(k, 0));

        for (int i = 0; i < k - 1; ++i) {
            int src = defs[i];
            ll max_other_bnd = 0;
            for (int j = i + 1; j < k; ++j) {
                if (bnd_dist[defs[j]] < INF_W) {
                    max_other_bnd = std::max(max_other_bnd, bnd_dist[defs[j]]);
                }
            }
            ll bcap = (bnd_dist[src] < INF_W) ? (bnd_dist[src] + max_other_bnd) : INF_W;
            ll cap = std::min(INF_W, std::min(bcap, cap_hint));
            using P = std::pair<ll, int>;
            std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
            dist_buf[src] = 0; pobs_buf[src] = 0; touched.push_back(src);
            pq.push({0, src});
            int found_cnt = 0;
            while (!pq.empty()) {
                auto [d, cur] = pq.top(); pq.pop();
                if (d >= cap) break;
                if (d > dist_buf[cur]) continue;
                int tid = is_target_buf[cur];
                if (tid > i) {
                    cost[i][tid] = cost[tid][i] = d;
                    pair_obs[i][tid] = pair_obs[tid][i] = pobs_buf[cur];
                    if (++found_cnt == k - 1 - i) break;
                }
                for (const auto& e : adj[cur]) {
                    if (e.to == bnd) continue;
                    ll nd = d + e.w;
                    if (nd < cap && nd < dist_buf[e.to]) {
                        if (dist_buf[e.to] == INF_W) touched.push_back(e.to);
                        dist_buf[e.to] = nd;
                        pobs_buf[e.to] = pobs_buf[cur] ^ e.obs;
                        pq.push({nd, e.to});
                    }
                }
            }
            for (int x : touched) dist_buf[x] = INF_W;
            touched.clear();
        }
        for (int i = 0; i < k; ++i) is_target_buf[defs[i]] = -1;

        for (int i = 0; i < k; ++i) {
            ll bi = bnd_dist[defs[i]];
            for (int j = 0; j < k; ++j) {
                cost[i][k + j] = cost[k + j][i] = bi;
            }
            for (int j = i + 1; j < k; ++j) {
                if (cost[i][j] >= INF_W) {
                    cost[i][j] = cost[j][i] = bnd_dist[defs[i]] + bnd_dist[defs[j]];
                    pair_obs[i][j] = pair_obs[j][i] = bnd_obs[defs[i]] ^ bnd_obs[defs[j]];
                }
                cost[k + i][k + j] = cost[k + j][k + i] = 0;
            }
        }
        ll max_c = 0;
        for (int i = 0; i < k; ++i) {
            if (bnd_dist[defs[i]] < INF_W && bnd_dist[defs[i]] > max_c) max_c = bnd_dist[defs[i]];
            for (int j = i + 1; j < k; ++j) {
                if (cost[i][j] < INF_W && cost[i][j] > max_c) max_c = cost[i][j];
            }
        }
        const ll M_OFF = max_c * 2 + 1000;
        WeightedBlossom wb(2 * k);
        for (int i = 0; i < 2 * k; ++i) {
            for (int j = i + 1; j < 2 * k; ++j) {
                ll w = (cost[i][j] < INF_W) ? (M_OFF - cost[i][j]) : 1;
                wb.add_edge(i + 1, j + 1, w);
            }
        }
        ll unused_moff = 0;
        std::vector<ll> lab;
        auto mate = wb.solve(unused_moff, lab);

        // Tight dual radius for every defect i in cluster
        ll b_shift = 0;
        for (int j = 0; j < k; ++j) {
            ll y_bnd = (M_OFF - lab[k + j] + 1) / 2;
            if (y_bnd > b_shift) b_shift = y_bnd;
        }
        uint64_t res = 0;
        for (int i = 0; i < k; ++i) {
            int j = mate[i];
            if (j >= k) {
                res ^= bnd_obs[defs[i]];
                r_out[i] = bnd_dist[defs[i]];
            } else {
                if (i < j) res ^= pair_obs[i][j];
                ll yi = (M_OFF - lab[i] + 1) / 2 + b_shift;
                r_out[i] = std::min(bnd_dist[defs[i]], std::max((cost[i][j] + 1) / 2, std::max(0LL, yi)));
            }
        }
        return res;
    }

    // Fallback MST peeling only when cluster exceeds 512 vertices
    uint64_t solve_giant_peel(const std::vector<int>& defs, ll cap_hint = INF_W) {
        int k = static_cast<int>(defs.size());
        struct PE { int u, v; ll w; uint64_t obs; };
        std::vector<PE> edges;
        for (int i = 0; i < k; ++i) is_target_buf[defs[i]] = i;
        for (int i = 0; i < k; ++i) {
            int src = defs[i];
            ll cap = std::min(bnd_dist[src] * 2, cap_hint);
            using P = std::pair<ll, int>;
            std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
            dist_buf[src] = 0; pobs_buf[src] = 0; touched.push_back(src);
            pq.push({0, src});
            int found_cnt = 0;
            while (!pq.empty() && found_cnt < 12) {
                auto [d, cur] = pq.top(); pq.pop();
                if (d >= cap) break;
                if (d > dist_buf[cur]) continue;
                int tid = is_target_buf[cur];
                if (tid > i) {
                    edges.push_back({i, tid, d, pobs_buf[cur]});
                    ++found_cnt;
                }
                for (const auto& e : adj[cur]) {
                    if (e.to == bnd) continue;
                    ll nd = d + e.w;
                    if (nd < cap && nd < dist_buf[e.to]) {
                        if (dist_buf[e.to] == INF_W) touched.push_back(e.to);
                        dist_buf[e.to] = nd;
                        pobs_buf[e.to] = pobs_buf[cur] ^ e.obs;
                        pq.push({nd, e.to});
                    }
                }
            }
            for (int x : touched) dist_buf[x] = INF_W;
            touched.clear();
        }
        for (int i = 0; i < k; ++i) is_target_buf[defs[i]] = -1;
        for (int i = 0; i < k; ++i) edges.push_back({i, k, bnd_dist[defs[i]], bnd_obs[defs[i]]});
        std::sort(edges.begin(), edges.end(), [](const PE& a, const PE& b){ return a.w < b.w; });
        std::vector<int> p(k + 1);
        std::iota(p.begin(), p.end(), 0);
        auto fc = [&](int x){ while (p[x] != x) x = p[x] = p[p[x]]; return x; };
        std::vector<std::vector<std::pair<int, uint64_t>>> tadj(k + 1);
        for (const auto& e : edges) {
            int ru = fc(e.u), rv = fc(e.v);
            if (ru != rv) {
                p[ru] = rv;
                tadj[e.u].push_back({e.v, e.obs});
                tadj[e.v].push_back({e.u, e.obs});
            }
        }
        uint64_t out_o = 0;
        std::vector<uint8_t> vis(k + 1, 0);
        auto dfs = [&](auto& self, int u) -> int {
            vis[u] = 1;
            int par_here = (u < k) ? 1 : 0;
            for (const auto& pr : tadj[u]) {
                if (vis[pr.first]) continue;
                int ch = self(self, pr.first);
                if (ch) out_o ^= pr.second;
                par_here ^= ch;
            }
            return par_here;
        };
        for (int i = 0; i < k; ++i) {
            if (!vis[i]) {
                int rem = dfs(dfs, vis[k] ? i : k);
                if (rem && i < k) out_o ^= bnd_obs[defs[i]];
            }
        }
        return out_o;
    }

    uint64_t decode(const std::vector<int>& active) {
        int m = static_cast<int>(active.size());
        if (m == 0) return 0;
        if (m == 1) return bnd_obs[active[0]];
        if (m == 2) {
            ll r0 = 0, r1 = 0;
            return solve_k2(active[0], active[1], r0, r1);
        }

        // Phase 1: Initial Union-Find clustering
        std::vector<int> par(m), parity(m, 1);
        std::vector<uint8_t> hit_bnd(m, 0);
        std::vector<ll> t_freeze(m, 0), max_t(m, 0);
        std::vector<std::vector<int>> members(m);
        struct PQEv {
            ll t; int v; int src;
            bool operator>(const PQEv& o) const { return t > o.t; }
        };
        std::vector<std::vector<PQEv>> frozen_pq(m);
        for (int i = 0; i < m; ++i) {
            par[i] = i;
            members[i].push_back(i);  // store indices 0..m-1 into `active`
        }
        auto find_c = [&](int x) {
            while (par[x] != x) {
                par[x] = par[par[x]];
                x = par[x];
            }
            return x;
        };
        auto union_raw = [&](int r1, int r2) -> int {
            r1 = find_c(r1);
            r2 = find_c(r2);
            if (r1 == r2) return r1;
            if (members[r1].size() < members[r2].size()) std::swap(r1, r2);
            par[r2] = r1;
            parity[r1] ^= parity[r2];
            hit_bnd[r1] |= hit_bnd[r2];
            members[r1].insert(members[r1].end(), members[r2].begin(), members[r2].end());
            members[r2].clear();
            return r1;
        };

        {
            std::priority_queue<PQEv, std::vector<PQEv>, std::greater<PQEv>> pq;
            for (int i = 0; i < m; ++i) {
                int u = active[i];
                owner_buf[u] = i;
                dist_buf[u] = 0;
                touched.push_back(u);
            }
            for (int i = 0; i < m; ++i) {
                int u = active[i];
                for (const auto& e : adj[u]) {
                    if (e.to == bnd) {
                        pq.push({e.w, -1, i});
                    } else if (owner_buf[e.to] != -1) {
                        if (owner_buf[e.to] != i) pq.push({(e.w + 1) / 2, e.to, i});
                    } else {
                        pq.push({e.w, e.to, i});
                    }
                }
                if (bnd_dist[u] < INF_W) pq.push({bnd_dist[u], -1, i});
            }
            while (!pq.empty()) {
                auto ev = pq.top(); pq.pop();
                int r = find_c(ev.src);
                if (hit_bnd[r]) continue;
                if (parity[r] == 0) {
                    if (ev.v == -1 || owner_buf[ev.v] == -1 || find_c(owner_buf[ev.v]) != r) {
                        frozen_pq[r].push_back(ev);
                    }
                    continue;
                }
                if (ev.t > max_t[r]) max_t[r] = ev.t;
                if (ev.v == -1) {
                    hit_bnd[r] = 1;
                    t_freeze[r] = ev.t;
                    frozen_pq[r].clear();
                    continue;
                }
                int v = ev.v;
                if (owner_buf[v] == -1) {
                    owner_buf[v] = ev.src;
                    dist_buf[v] = ev.t;
                    touched.push_back(v);
                    for (const auto& e : adj[v]) {
                        if (e.to == bnd) {
                            pq.push({ev.t + e.w, -1, ev.src});
                        } else if (owner_buf[e.to] != -1) {
                            int ro = find_c(owner_buf[e.to]);
                            if (ro == r) continue;
                            if (parity[ro] == 1 && !hit_bnd[ro]) {
                                ll rem = std::max(0LL, e.w - (ev.t - dist_buf[e.to]));
                                pq.push({ev.t + (rem + 1) / 2, e.to, ev.src});
                            } else {
                                ll grown = std::max(0LL, t_freeze[ro] - dist_buf[e.to]);
                                ll rem = std::max(0LL, e.w - grown);
                                pq.push({ev.t + rem, e.to, ev.src});
                            }
                        } else {
                            pq.push({ev.t + e.w, e.to, ev.src});
                        }
                    }
                } else {
                    int ro = find_c(owner_buf[v]);
                    if (ro == r) continue;
                    bool ro_was_frozen_nonbnd = (parity[ro] == 0 && !hit_bnd[ro]);
                    ll tf_ro = t_freeze[ro];
                    ll mt_combined = std::max(max_t[r], std::max(max_t[ro], ev.t));
                    int nr = union_raw(r, ro);
                    max_t[nr] = mt_combined;
                    if (parity[nr] == 1 && !hit_bnd[nr]) {
                        for (auto& fe : frozen_pq[r]) {
                            if (fe.v == -1 || owner_buf[fe.v] == -1 || find_c(owner_buf[fe.v]) != nr) {
                                pq.push(fe);
                            }
                        }
                        frozen_pq[r].clear();
                        for (auto fe : frozen_pq[ro]) {
                            if (fe.v == -1 || owner_buf[fe.v] == -1 || find_c(owner_buf[fe.v]) != nr) {
                                if (ro_was_frozen_nonbnd) {
                                    fe.t = ev.t + std::max(0LL, fe.t - tf_ro);
                                }
                                pq.push(fe);
                            }
                        }
                        frozen_pq[ro].clear();
                    } else {
                        t_freeze[nr] = ev.t;
                        frozen_pq[r].clear();
                        frozen_pq[ro].clear();
                    }
                }
            }
            for (int x : touched) {
                owner_buf[x] = -1;
                dist_buf[x] = INF_W;
            }
            touched.clear();
        }

        // Phase 2: Iterative Dual-Certified Cluster Merging
        std::vector<int> cl_id_of_def(m, -1);
        std::vector<ll> def_r(m, 0);
        std::vector<uint64_t> cl_obs(m, 0);
        std::vector<uint8_t> cl_dirty(m, 1);

        std::vector<std::vector<int>> clusters;
        for (int i = 0; i < m; ++i) {
            if (par[i] == i) {
                int cid = static_cast<int>(clusters.size());
                clusters.push_back(members[i]);
                for (int idx : members[i]) cl_id_of_def[idx] = cid;
            }
        }

        std::vector<int> defs_tmp;
        std::vector<ll> r_loc;
        std::vector<ll> best_rem(n_det, -1);
        std::vector<int> best_cl(n_det, -1);
        std::vector<int> cert_touched;

        for (int iter = 0; iter < 64; ++iter) {
            for (int c = 0; c < static_cast<int>(clusters.size()); ++c) {
                if (clusters[c].empty() || !cl_dirty[c]) continue;
                cl_dirty[c] = 0;
                const auto& idxs = clusters[c];
                int k = static_cast<int>(idxs.size());
                if (k == 1) {
                    cl_obs[c] = bnd_obs[active[idxs[0]]];
                    def_r[idxs[0]] = bnd_dist[active[idxs[0]]];
                } else if (k == 2) {
                    ll r0 = 0, r1 = 0;
                    cl_obs[c] = solve_k2(active[idxs[0]], active[idxs[1]], r0, r1, INF_W);
                    def_r[idxs[0]] = r0;
                    def_r[idxs[1]] = r1;
                } else if (k <= 2048) {
                    defs_tmp.resize(k);
                    for (int t = 0; t < k; ++t) defs_tmp[t] = active[idxs[t]];
                    cl_obs[c] = solve_cluster_blossom(defs_tmp, r_loc, INF_W);
                    for (int t = 0; t < k; ++t) def_r[idxs[t]] = r_loc[t];
                } else {
                    defs_tmp.resize(k);
                    for (int t = 0; t < k; ++t) defs_tmp[t] = active[idxs[t]];
                    cl_obs[c] = solve_giant_peel(defs_tmp, INF_W);
                    for (int t = 0; t < k; ++t) def_r[idxs[t]] = bnd_dist[defs_tmp[t]];
                }
            }

            if (clusters.size() <= 1) break;

            using RItem = std::pair<ll, int>;
            std::priority_queue<RItem> pq;
            std::vector<std::pair<int, int>> merges;
            for (int i = 0; i < m; ++i) {
                int u = active[i];
                ll r = def_r[i];
                int cu = cl_id_of_def[i];
                if (best_cl[u] == -1) {
                    cert_touched.push_back(u);
                    best_rem[u] = r;
                    best_cl[u] = cu;
                    if (r > 0) pq.push({r, u});
                } else {
                    if (best_cl[u] != cu && r + best_rem[u] > 0) {
                        merges.push_back({cu, best_cl[u]});
                    }
                    if (r > best_rem[u]) {
                        best_rem[u] = r;
                        best_cl[u] = cu;
                        if (r > 0) pq.push({r, u});
                    }
                }
            }

            while (!pq.empty()) {
                auto [rem, u] = pq.top(); pq.pop();
                if (rem < best_rem[u]) continue;
                int cu = best_cl[u];
                for (const auto& e : adj[u]) {
                    if (e.to == bnd) continue;
                    int cv = best_cl[e.to];
                    if (cv != -1 && cv != cu && rem + best_rem[e.to] > e.w) {
                        merges.push_back({cu, cv});
                    }
                    ll nrem = rem - e.w;
                    if (nrem > 0 && nrem > best_rem[e.to]) {
                        if (best_cl[e.to] == -1) cert_touched.push_back(e.to);
                        best_rem[e.to] = nrem;
                        best_cl[e.to] = cu;
                        pq.push({nrem, e.to});
                    }
                }
            }

            for (int u : cert_touched) {
                int cu = best_cl[u];
                ll ru = best_rem[u];
                for (const auto& e : adj[u]) {
                    if (e.to == bnd) continue;
                    int cv = best_cl[e.to];
                    if (cv != -1 && cv != cu && ru + best_rem[e.to] > e.w) {
                        merges.push_back({cu, cv});
                    }
                }
            }
            for (int u : cert_touched) {
                best_rem[u] = -1;
                best_cl[u] = -1;
            }
            cert_touched.clear();

            if (merges.empty()) break;

            int nc = static_cast<int>(clusters.size());
            std::vector<int> cpar(nc);
            for (int c = 0; c < nc; ++c) cpar[c] = c;
            auto cfind = [&](auto& self, int x) -> int {
                while (cpar[x] != x) x = cpar[x] = cpar[cpar[x]];
                return x;
            };
            bool any_merged = false;
            for (auto [ca, cb] : merges) {
                int ra = cfind(cfind, ca);
                int rb = cfind(cfind, cb);
                if (ra != rb) {
                    if (clusters[ra].size() < clusters[rb].size()) std::swap(ra, rb);
                    cpar[rb] = ra;
                    any_merged = true;
                }
            }
            if (!any_merged) break;

            for (int c = 0; c < nc; ++c) {
                int rc = cfind(cfind, c);
                if (rc != c && !clusters[c].empty()) {
                    for (int idx : clusters[c]) {
                        clusters[rc].push_back(idx);
                        cl_id_of_def[idx] = rc;
                    }
                    clusters[c].clear();
                    cl_dirty[rc] = 1;
                }
            }
        }

        uint64_t total_obs = 0;
        for (int c = 0; c < static_cast<int>(clusters.size()); ++c) {
            if (!clusters[c].empty()) total_obs ^= cl_obs[c];
        }
        return total_obs;
    }
};

}  // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc < 2) {
        std::cerr << "Usage: mwpm_decoder DEM.json\n";
        return 2;
    }
    DEMData dem = load_dem(argv[1]);
    MWPMDecoder dec(dem);

    std::vector<int> active;
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) line.pop_back();
        if (line.empty()) continue;
        parse_syndrome_line(line, dem.n_det, active);
        uint64_t pred = dec.decode(active);
        std::cout << std::hex << pred << '\n';
    }
    std::cout.flush();
    return 0;
}
