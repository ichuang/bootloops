// Standalone zero-dependency test & parity benchmark CLI for tesseract_core.hpp.
// Compiles cleanly with: g++ -O2 -ffp-contract=off -std=c++17 tesseract_core_cli.cpp -o tesseract_core_cli
// Supports:
//   --dem-json <path>    (sparse-v1 DEM.json)
//   --dets-b8 <path>     (Stim b8 detection events)
//   --obs-b8 <path>      (Stim b8 observable flips)
//   --mode <ts-sp|ts-short|ts-sp-k2|custom>
//   --order-method <index|bfs>
//   --beam <B> --pqlimit <L> --orders <K> --sparsify-k <S> --quant-scale <Q>
//   --shot-begin <A> --shot-end <B> --workers <W>
//   --p0-weight1 [--p0-max-probes N]
//   --out-tsv <path> --summary-json <path>

#include "tesseract_core.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace bootloops_tesseract;
using Clock = std::chrono::steady_clock;

namespace {

// Minimal streaming sparse-v1 DEM.json loader (zero external deps)
struct LoadedDem {
    size_t n_det = 0;
    size_t n_obs = 0;
    std::vector<Mechanism> mechs;
};

LoadedDem load_dem_json(const std::string &path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open DEM JSON: " + path);
    std::string buf((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());

    auto find_int = [&](const char *key) -> size_t {
        size_t pos = buf.find(key);
        if (pos == std::string::npos) throw std::runtime_error(std::string("Missing key: ") + key);
        pos = buf.find(':', pos);
        return std::stoull(buf.c_str() + pos + 1);
    };

    LoadedDem out;
    out.n_det = find_int("\"num_detectors\"");
    out.n_obs = find_int("\"num_observables\"");

    size_t pos = buf.find("\"mechanisms\"");
    if (pos == std::string::npos) throw std::runtime_error("Missing mechanisms array");
    pos = buf.find('[', pos);
    const char *p = buf.c_str() + pos + 1;
    const char *end = buf.c_str() + buf.size();

    auto skip_ws = [&]() {
        while (p < end && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t' || *p == ',')) ++p;
    };

    while (p < end) {
        skip_ws();
        if (p >= end || *p == ']') break;
        if (*p == '[') {
            // sparse-v1 format: ["prob_str", [det0, det1, ...], obs_mask_or_hex_or_list]
            ++p;
            Mechanism m;
            m.orig_index = out.mechs.size();
            skip_ws();
            if (*p == '"') {
                ++p;
                char *nxt = nullptr;
                m.probability = std::strtod(p, &nxt);
                p = nxt;
                while (p < end && *p != '"') ++p;
                if (p < end) ++p;
            } else {
                char *nxt = nullptr;
                m.probability = std::strtod(p, &nxt);
                p = nxt;
            }
            skip_ws();
            if (p < end && *p == '[') {
                ++p;
                while (p < end && *p != ']') {
                    skip_ws();
                    if (*p == ']') break;
                    char *nxt = nullptr;
                    long v = std::strtol(p, &nxt, 10);
                    m.detectors.push_back(static_cast<int>(v));
                    p = nxt;
                }
                if (p < end && *p == ']') ++p;
            }
            skip_ws();
            if (p < end && *p == '[') {
                ++p;
                while (p < end && *p != ']') {
                    skip_ws();
                    if (*p == ']') break;
                    char *nxt = nullptr;
                    long v = std::strtol(p, &nxt, 10);
                    m.observables.push_back(static_cast<int>(v));
                    p = nxt;
                }
                if (p < end && *p == ']') ++p;
            } else if (p < end && *p == '"') {
                ++p;
                const char *hs = p;
                while (p < end && *p != '"') ++p;
                std::string hex(hs, p - hs);
                if (p < end) ++p;
                size_t bit = 0;
                for (auto it = hex.rbegin(); it != hex.rend(); ++it) {
                    int v = 0;
                    char c = *it;
                    if (c >= '0' && c <= '9') v = c - '0';
                    else if (c >= 'a' && c <= 'f') v = 10 + (c - 'a');
                    else if (c >= 'A' && c <= 'F') v = 10 + (c - 'A');
                    for (int b = 0; b < 4; ++b, ++bit) {
                        if ((v >> b) & 1) m.observables.push_back(static_cast<int>(bit));
                    }
                }
            } else if (p < end) {
                char *nxt = nullptr;
                unsigned long long mask = std::strtoull(p, &nxt, 10);
                p = nxt;
                for (int b = 0; b < 64 && mask; ++b) {
                    if (mask & 1ULL) m.observables.push_back(b);
                    mask >>= 1;
                }
            }
            while (p < end && *p != ']') ++p;
            if (p < end && *p == ']') ++p;
            out.mechs.push_back(std::move(m));
            continue;
        }
        if (*p != '{') { ++p; continue; }
        ++p;
        Mechanism m;
        m.orig_index = out.mechs.size();
        while (p < end && *p != '}') {
            skip_ws();
            if (p >= end || *p == '}') break;
            if (*p != '"') { ++p; continue; }
            ++p;
            const char *ks = p;
            while (p < end && *p != '"') ++p;
            std::string key(ks, p - ks);
            if (p < end) ++p;
            while (p < end && *p != ':') ++p;
            if (p < end) ++p;
            skip_ws();
            if (key == "prob" || key == "p") {
                char *nxt = nullptr;
                m.probability = std::strtod(p, &nxt);
                p = nxt;
            } else if (key == "dets" || key == "detectors") {
                if (*p == '[') ++p;
                while (p < end && *p != ']') {
                    skip_ws();
                    if (*p == ']') break;
                    char *nxt = nullptr;
                    long v = std::strtol(p, &nxt, 10);
                    m.detectors.push_back(static_cast<int>(v));
                    p = nxt;
                }
                if (p < end && *p == ']') ++p;
            } else if (key == "obs" || key == "observables") {
                if (*p == '[') {
                    ++p;
                    while (p < end && *p != ']') {
                        skip_ws();
                        if (*p == ']') break;
                        char *nxt = nullptr;
                        long v = std::strtol(p, &nxt, 10);
                        m.observables.push_back(static_cast<int>(v));
                        p = nxt;
                    }
                    if (p < end && *p == ']') ++p;
                } else if (*p == '"') {
                    // Hex observable mask string
                    ++p;
                    const char *hs = p;
                    while (p < end && *p != '"') ++p;
                    std::string hex(hs, p - hs);
                    if (p < end) ++p;
                    size_t bit = 0;
                    for (auto it = hex.rbegin(); it != hex.rend(); ++it) {
                        int v = 0;
                        char c = *it;
                        if (c >= '0' && c <= '9') v = c - '0';
                        else if (c >= 'a' && c <= 'f') v = 10 + (c - 'a');
                        else if (c >= 'A' && c <= 'F') v = 10 + (c - 'A');
                        for (int b = 0; b < 4; ++b, ++bit) {
                            if ((v >> b) & 1) m.observables.push_back(static_cast<int>(bit));
                        }
                    }
                } else {
                    // Integer bitmask
                    char *nxt = nullptr;
                    unsigned long long mask = std::strtoull(p, &nxt, 10);
                    p = nxt;
                    for (int b = 0; b < 64 && mask; ++b) {
                        if (mask & 1ULL) m.observables.push_back(b);
                        mask >>= 1;
                    }
                }
            } else {
                // Skip unknown value
                if (*p == '"') {
                    ++p;
                    while (p < end && *p != '"') { if (*p == '\\') ++p; ++p; }
                    if (p < end) ++p;
                } else if (*p == '[') {
                    int dep = 1; ++p;
                    while (p < end && dep > 0) { if (*p == '[') ++dep; else if (*p == ']') --dep; ++p; }
                } else {
                    while (p < end && *p != ',' && *p != '}') ++p;
                }
            }
        }
        if (p < end && *p == '}') ++p;
        out.mechs.push_back(std::move(m));
    }
    return out;
}

std::string obs_vec_to_hex(const std::vector<int> &obs, size_t n_obs) {
    if (n_obs == 0) return "0";
    std::vector<uint8_t> bits(n_obs, 0);
    for (int k : obs) {
        if (k >= 0 && static_cast<size_t>(k) < n_obs) bits[k] ^= 1;
    }
    size_t n_hex = (n_obs + 3) / 4;
    std::string out(n_hex, '0');
    static const char *HEX = "0123456789abcdef";
    for (size_t nib = 0; nib < n_hex; ++nib) {
        int val = 0;
        for (size_t b = 0; b < 4; ++b) {
            size_t idx = nib * 4 + b;
            if (idx < n_obs && bits[idx]) val |= (1 << b);
        }
        out[n_hex - 1 - nib] = HEX[val];
    }
    size_t nz = out.find_first_not_of('0');
    return (nz == std::string::npos) ? "0" : out.substr(nz);
}

struct B8Shots {
    size_t n_shots = 0;
    std::vector<std::vector<int>> dets;
    std::vector<std::string> obs_hex;
};

B8Shots load_b8(const std::string &dp, const std::string &op, size_t n_det, size_t n_obs, size_t max_s) {
    size_t ds = (n_det + 7) / 8;
    size_t os = (n_obs + 7) / 8;
    std::ifstream df(dp, std::ios::binary | std::ios::ate);
    std::ifstream of(op, std::ios::binary | std::ios::ate);
    if (!df || !of) throw std::runtime_error("Cannot open b8 files");
    size_t n_all = static_cast<size_t>(df.tellg()) / ds;
    df.seekg(0); of.seekg(0);
    size_t n = (max_s > 0 && max_s < n_all) ? max_s : n_all;
    std::vector<uint8_t> db(n * ds), ob(n * os);
    df.read(reinterpret_cast<char *>(db.data()), static_cast<std::streamsize>(db.size()));
    if (os > 0) of.read(reinterpret_cast<char *>(ob.data()), static_cast<std::streamsize>(ob.size()));

    B8Shots res;
    res.n_shots = n;
    res.dets.resize(n);
    res.obs_hex.resize(n);
    std::vector<int> obits;
    for (size_t s = 0; s < n; ++s) {
        auto &hits = res.dets[s];
        const uint8_t *dp_s = &db[s * ds];
        for (size_t bi = 0; bi < ds; ++bi) {
            uint8_t b = dp_s[bi];
            while (b) {
                int bit = __builtin_ctz(static_cast<unsigned>(b));
                size_t d = bi * 8 + static_cast<size_t>(bit);
                if (d < n_det) hits.push_back(static_cast<int>(d));
                b &= static_cast<uint8_t>(b - 1);
            }
        }
        obits.clear();
        if (os > 0) {
            const uint8_t *op_s = &ob[s * os];
            for (size_t k = 0; k < n_obs; ++k) {
                if ((op_s[k >> 3] >> (k & 7)) & 1u) obits.push_back(static_cast<int>(k));
            }
        }
        res.obs_hex[s] = obs_vec_to_hex(obits, n_obs);
    }
    return res;
}

int64_t pct(const std::vector<int64_t> &s, double q) {
    if (s.empty()) return 0;
    size_t i = static_cast<size_t>(q * static_cast<double>(s.size() - 1) + 0.5);
    return s[std::min(i, s.size() - 1)];
}

} // namespace

int main(int argc, char **argv) {
    try {
        std::string dem_json, dets_b8, obs_b8, out_tsv, summary_json;
        std::string mode = "ts-sp";
        std::string order_method = "index";
        int beam = -1, orders = -1, sparsify_k = 3, workers = 1;
        size_t pqlimit = 0, shot_begin = 0, shot_end = 0;
        double quant_scale = 0.0;
        bool run_p0 = false;
        int p0_max = 2000;

        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&](const std::string &f) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + f);
                return argv[++i];
            };
            if (a == "--dem-json") dem_json = need(a);
            else if (a == "--dets-b8") dets_b8 = need(a);
            else if (a == "--obs-b8") obs_b8 = need(a);
            else if (a == "--out-tsv") out_tsv = need(a);
            else if (a == "--summary-json") summary_json = need(a);
            else if (a == "--mode") mode = need(a);
            else if (a == "--order-method") order_method = need(a);
            else if (a == "--beam") beam = std::stoi(need(a));
            else if (a == "--pqlimit") pqlimit = std::stoull(need(a));
            else if (a == "--orders") orders = std::stoi(need(a));
            else if (a == "--sparsify-k") sparsify_k = std::stoi(need(a));
            else if (a == "--quant-scale") quant_scale = std::stod(need(a));
            else if (a == "--shot-begin") shot_begin = std::stoull(need(a));
            else if (a == "--shot-end") shot_end = std::stoull(need(a));
            else if (a == "--workers") workers = std::max(1, std::stoi(need(a)));
            else if (a == "--p0-weight1") run_p0 = true;
            else if (a == "--p0-max-probes") p0_max = std::stoi(need(a));
            else throw std::runtime_error("Unknown arg: " + a);
        }

        auto t0 = Clock::now();
        LoadedDem ldem = load_dem_json(dem_json);
        TesseractCoreConfig cfg;
        cfg.det_beam = (beam > 0) ? beam : 15;
        cfg.pqlimit = (pqlimit > 0) ? pqlimit : 200000;
        cfg.num_det_orders = (orders > 0) ? static_cast<size_t>(orders) : 16;
        cfg.order_method = (order_method == "bfs") ? DetOrderMethod::BFS : DetOrderMethod::IndexAlternating;
        cfg.cost_quant_scale = quant_scale;
        if (mode == "ts-short") {
            cfg.sparsify_errors = false;
        } else if (mode == "ts-sp") {
            cfg.sparsify_errors = true;
            cfg.sparsify_base_degree = sparsify_k;
        } else if (mode == "ts-sp-k2") {
            cfg.sparsify_errors = true;
            cfg.sparsify_base_degree = 2;
        }

        TesseractCore dec;
        dec.init(ldem.n_det, ldem.n_obs, ldem.mechs, cfg);
        int64_t init_us = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - t0).count();

        if (run_p0) {
            // Distinct single-mechanism syndromes, highest-prob obs wins
            std::map<std::vector<int>, std::pair<double, std::vector<int>>> best;
            for (const auto &m : dec.errors) {
                auto it = best.find(m.detectors);
                if (it == best.end() || m.probability > it->second.first) {
                    best[m.detectors] = {m.probability, m.observables};
                }
            }
            size_t n_probes = 0, clean_fail = 0, corrupt_fail = 0;
            for (const auto &kv : best) {
                if (static_cast<int>(n_probes) >= p0_max) break;
                auto r = dec.decode(kv.first);
                std::string pred = obs_vec_to_hex(r.flipped_observables, ldem.n_obs);
                std::string exp = obs_vec_to_hex(kv.second.second, ldem.n_obs);
                if (r.low_confidence || pred != exp) ++clean_fail;
                std::vector<int> c_obs = kv.second.second;
                auto it0 = std::find(c_obs.begin(), c_obs.end(), 0);
                if (it0 != c_obs.end()) c_obs.erase(it0);
                else c_obs.push_back(0);
                std::string c_exp = obs_vec_to_hex(c_obs, ldem.n_obs);
                if (r.low_confidence || pred != c_exp) ++corrupt_fail;
                ++n_probes;
            }
            std::ostringstream oss;
            oss << "{\n"
                << "  \"schema\": \"ts1-p0-receipt-v1\",\n"
                << "  \"decoder\": \"tesseract_core_hpp\",\n"
                << "  \"mode\": \"" << mode << "\",\n"
                << "  \"n_probes\": " << n_probes << ",\n"
                << "  \"clean_fail\": " << clean_fail << ",\n"
                << "  \"corrupt_fail\": " << corrupt_fail << ",\n"
                << "  \"p0_clean_pass\": " << (clean_fail == 0 ? "true" : "false") << ",\n"
                << "  \"p0_corrupt_caught\": " << (corrupt_fail == n_probes ? "true" : "false") << ",\n"
                << "  \"init_us\": " << init_us << "\n"
                << "}\n";
            if (!summary_json.empty()) { std::ofstream sf(summary_json); sf << oss.str(); }
            std::cout << oss.str();
            return (clean_fail == 0 && corrupt_fail == n_probes) ? 0 : 1;
        }

        B8Shots data = load_b8(dets_b8, obs_b8, ldem.n_det, ldem.n_obs, shot_end);
        size_t s0 = std::min(shot_begin, data.n_shots);
        size_t s1 = (shot_end > 0 && shot_end < data.n_shots) ? shot_end : data.n_shots;
        size_t n_run = s1 - s0;

        // Warmup before CoW fork
        (void)dec.decode({});

        int W = std::min<int>(workers, static_cast<int>(std::max<size_t>(1, n_run)));
        std::string base_tmp = (!summary_json.empty() ? summary_json : out_tsv) + ".wpart";
        std::vector<pid_t> pids;
        if (W > 1) {
            std::cout.flush();
            std::cerr.flush();
            for (int w = 0; w < W; ++w) {
                pid_t pid = fork();
                if (pid < 0) throw std::runtime_error("fork failed");
                if (pid == 0) {
                    std::ofstream wstat(base_tmp + "_" + std::to_string(w) + ".stat");
                    std::ofstream wtsv;
                    if (!out_tsv.empty()) wtsv.open(base_tmp + "_" + std::to_string(w) + ".tsv");
                    for (size_t idx = s0 + static_cast<size_t>(w); idx < s1; idx += static_cast<size_t>(W)) {
                        auto ts = Clock::now();
                        auto r = dec.decode(data.dets[idx]);
                        int64_t dt = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - ts).count();
                        std::string pred = obs_vec_to_hex(r.flipped_observables, ldem.n_obs);
                        bool wrong = (pred != data.obs_hex[idx]);
                        wstat << idx << '\t' << (wrong ? 1 : 0) << '\t' << (r.low_confidence ? 1 : 0) << '\t' << dt << '\n';
                        if (wtsv.is_open()) {
                            wtsv << idx << '\t' << pred << '\t' << data.obs_hex[idx] << '\t'
                                 << dt << '\t' << (r.low_confidence ? 1 : 0) << '\t'
                                 << r.predicted_errors.size() << "\t-\n";
                        }
                    }
                    wstat.flush(); wstat.close();
                    if (wtsv.is_open()) { wtsv.flush(); wtsv.close(); }
                    _exit(0);
                }
                pids.push_back(pid);
            }
            for (pid_t pid : pids) {
                int st = 0;
                waitpid(pid, &st, 0);
                if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) throw std::runtime_error("worker failed");
            }
        }

        size_t n_done = 0, err_raw = 0, low_c = 0, err_strict = 0;
        int64_t tot_us = 0;
        std::vector<int64_t> times;
        times.reserve(n_run);
        std::vector<std::pair<size_t, std::string>> tsv_rows;

        if (W > 1) {
            for (int w = 0; w < W; ++w) {
                std::string sp = base_tmp + "_" + std::to_string(w) + ".stat";
                std::ifstream sf(sp);
                size_t sid; int wr, lc; int64_t dt;
                while (sf >> sid >> wr >> lc >> dt) {
                    ++n_done; err_raw += wr; low_c += lc; err_strict += (wr || lc);
                    tot_us += dt; times.push_back(dt);
                }
                std::remove(sp.c_str());
                if (!out_tsv.empty()) {
                    std::string tp = base_tmp + "_" + std::to_string(w) + ".tsv";
                    std::ifstream tf(tp);
                    std::string ln;
                    while (std::getline(tf, ln)) {
                        if (ln.empty()) continue;
                        tsv_rows.emplace_back(std::stoull(ln.substr(0, ln.find('\t'))), std::move(ln));
                    }
                    std::remove(tp.c_str());
                }
            }
            if (!out_tsv.empty()) {
                std::sort(tsv_rows.begin(), tsv_rows.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
                std::ofstream ot(out_tsv);
                ot << "shot_idx\tpred_hex\ttruth_hex\ttime_us\tlow_conf\tn_errs\terr_ids\n";
                for (const auto &kv : tsv_rows) ot << kv.second << '\n';
            }
        } else {
            std::ofstream ot;
            if (!out_tsv.empty()) {
                ot.open(out_tsv);
                ot << "shot_idx\tpred_hex\ttruth_hex\ttime_us\tlow_conf\tn_errs\terr_ids\n";
            }
            for (size_t idx = s0; idx < s1; ++idx) {
                auto ts = Clock::now();
                auto r = dec.decode(data.dets[idx]);
                int64_t dt = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - ts).count();
                std::string pred = obs_vec_to_hex(r.flipped_observables, ldem.n_obs);
                bool wrong = (pred != data.obs_hex[idx]);
                ++n_done; err_raw += wrong; low_c += r.low_confidence; err_strict += (wrong || r.low_confidence);
                tot_us += dt; times.push_back(dt);
                if (ot.is_open()) {
                    ot << idx << '\t' << pred << '\t' << data.obs_hex[idx] << '\t'
                       << dt << '\t' << (r.low_confidence ? 1 : 0) << '\t'
                       << r.predicted_errors.size() << "\t-\n";
                }
            }
        }
        std::sort(times.begin(), times.end());
        struct rusage ru {};
        getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
        int64_t rss_kb = static_cast<int64_t>(ru.ru_maxrss / 1024);
#else
        int64_t rss_kb = static_cast<int64_t>(ru.ru_maxrss);
#endif
        std::ostringstream oss;
        oss << "{\n"
            << "  \"schema\": \"ts1-decode-summary-v1\",\n"
            << "  \"decoder\": \"tesseract_core_hpp\",\n"
            << "  \"mode\": \"" << mode << "\",\n"
            << "  \"workers\": " << W << ",\n"
            << "  \"n_det\": " << ldem.n_det << ",\n"
            << "  \"n_obs\": " << ldem.n_obs << ",\n"
            << "  \"shots\": " << n_done << ",\n"
            << "  \"errors_raw\": " << err_raw << ",\n"
            << "  \"low_confidence\": " << low_c << ",\n"
            << "  \"errors_strict\": " << err_strict << ",\n"
            << "  \"init_us\": " << init_us << ",\n"
            << "  \"total_us\": " << tot_us << ",\n"
            << "  \"mean_us\": " << (n_done ? tot_us / static_cast<int64_t>(n_done) : 0) << ",\n"
            << "  \"p50_us\": " << pct(times, 0.50) << ",\n"
            << "  \"p95_us\": " << pct(times, 0.95) << ",\n"
            << "  \"p99_us\": " << pct(times, 0.99) << ",\n"
            << "  \"max_us\": " << (times.empty() ? 0 : times.back()) << ",\n"
            << "  \"peak_rss_kb\": " << rss_kb << "\n"
            << "}\n";
        if (!summary_json.empty()) { std::ofstream sf(summary_json); sf << oss.str(); }
        std::cout << oss.str();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
