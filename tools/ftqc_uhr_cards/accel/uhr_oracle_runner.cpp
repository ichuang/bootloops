#include "uhr_solver_core.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace {

// Fast xoshiro256++ PRNG per-shot / per-worker
struct Xoshiro256pp {
    uint64_t s[4];
    explicit Xoshiro256pp(uint64_t seed) {
        uint64_t z = seed;
        for (int i = 0; i < 4; ++i) {
            z = uhr_accel::splitmix64(z);
            s[i] = z;
        }
    }
    static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t res = rotl(s[0] + s[3], 23) + s[0];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform01() {
        return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct ProbGroup {
    double p = 0.0;
    double inv_log1mp = 0.0;
    std::vector<int> mech_ids;
};

} // namespace

int main(int argc, char **argv) {
    std::string dem_path;
    std::string rounds_path;
    std::string ps_mask_hex = "0";
    std::string dump_path;
    uint64_t dump_n = 0;
    uint64_t shots = 1000;
    int threads = 1;
    uhr_accel::SolverOptions opts;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&](const std::string &flag) -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
            return argv[++i];
        };
        if (a == "--dem") dem_path = need(a);
        else if (a == "--rounds") rounds_path = need(a);
        else if (a == "--shots") shots = std::stoull(need(a));
        else if (a == "--seed") opts.seed = std::stoull(need(a));
        else if (a == "--threads") threads = std::max(1, std::stoi(need(a)));
        else if (a == "--ps-mask-hex") ps_mask_hex = need(a);
        else if (a == "--windowed") opts.windowed = true;
        else if (a == "--w-active") opts.w_active = std::stoi(need(a));
        else if (a == "--w-buf") opts.w_buf = std::stoi(need(a));
        else if (a == "--bp-iters") opts.bp_iters = std::stoi(need(a));
        else if (a == "--legs") opts.n_legs = std::stoi(need(a));
        else if (a == "--alpha-nms") opts.alpha_nms = std::stof(need(a));
        else if (a == "--osd-cs") opts.osd_cs_cand = std::stoi(need(a));
        else if (a == "--all-legs") opts.all_legs = true;
        else if (a == "--flood-bp") opts.serial_bp = false;
        else if (a == "--dump-path") dump_path = need(a);
        else if (a == "--dump-n") dump_n = std::stoull(need(a));
        else {
            std::cerr << "Unknown flag: " << a << "\n";
            return 2;
        }
    }

    if (dem_path.empty()) {
        std::cerr << "Usage: uhr_oracle_runner --dem <path> --shots <N> [--threads T] ...\n";
        return 2;
    }

    auto t0 = std::chrono::steady_clock::now();
    try {
        auto dem = uhr_accel::load_dem_file(dem_path, rounds_path);
        auto wins = uhr_accel::build_window_schedule(dem, opts);

        std::vector<uint8_t> ps_mask;
        uhr_accel::parse_hex_syndrome(ps_mask_hex, dem.n_dets, ps_mask);
        std::vector<int> ps_dets;
        for (int d = 0; d < dem.n_dets; ++d) {
            if (ps_mask[d]) ps_dets.push_back(d);
        }

        // Group mechanisms by rounded/exact probability for fast geometric skip sampling
        std::vector<int> idx(dem.n_mechs);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int a, int b) { return dem.probs[a] < dem.probs[b]; });
        std::vector<ProbGroup> groups;
        for (int k = 0; k < dem.n_mechs; ++k) {
            int m = idx[k];
            double p = dem.probs[m];
            if (p <= 0.0) continue;
            if (groups.empty() || std::abs(p - groups.back().p) > 1e-15) {
                ProbGroup pg;
                pg.p = p;
                pg.inv_log1mp = 1.0 / std::log1p(-p);
                pg.mech_ids.push_back(m);
                groups.push_back(std::move(pg));
            } else {
                groups.back().mech_ids.push_back(m);
            }
        }

        std::atomic<uint64_t> tot_accepted{0};
        std::atomic<uint64_t> tot_fails{0};
        std::mutex dump_mtx;
        std::vector<std::string> dumped_lines;

        auto worker = [&](int tid, uint64_t s_begin, uint64_t s_end) {
            std::vector<uint8_t> syn(dem.n_dets, 0);
            std::vector<uint64_t> true_obs(dem.n_obs_words, 0ULL);
            uhr_accel::SolverWorkspace wb;
            uint64_t acc_loc = 0, fail_loc = 0;

            for (uint64_t sh = s_begin; sh < s_end; ++sh) {
                Xoshiro256pp rng(opts.seed ^ (sh * 0x9e3779b97f4a7c15ULL + static_cast<uint64_t>(tid) + 1ULL));
                std::fill(syn.begin(), syn.end(), 0);
                std::fill(true_obs.begin(), true_obs.end(), 0ULL);

                for (const auto &pg : groups) {
                    int n_g = static_cast<int>(pg.mech_ids.size());
                    int pos = -1;
                    while (true) {
                        double u = rng.uniform01();
                        if (u <= 0.0) {
                            pos += 1;
                        } else {
                            // 1 - u in (0, 1], floor(log(1-u) / log(1-p))
                            double skip = std::floor(std::log1p(-u) * pg.inv_log1mp);
                            if (skip >= static_cast<double>(n_g)) break;
                            pos += 1 + static_cast<int>(skip);
                        }
                        if (pos >= n_g) break;
                        int m = pg.mech_ids[pos];
                        for (int ep = dem.v_ptr[m]; ep < dem.v_ptr[m + 1]; ++ep) {
                            syn[dem.v_checks[ep]] ^= 1;
                        }
                        for (int w = 0; w < dem.n_obs_words; ++w) {
                            true_obs[w] ^= dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words + w];
                        }
                    }
                }

                bool rejected = false;
                for (int d : ps_dets) {
                    if (syn[d]) { rejected = true; break; }
                }
                if (rejected) continue;
                acc_loc++;

                auto pred = uhr_accel::decode_shot_windows(dem, wins, syn, opts, wb);
                if (pred != true_obs) fail_loc++;
                if (!dump_path.empty() && sh < dump_n) {
                    // Format syn + true_obs + pred in hex cleanly
                    int n_hd = std::max(1, (dem.n_dets + 3) >> 2);
                    static const char *HEX = "0123456789abcdef";
                    std::string syn_h(n_hd, '0');
                    for (int h = 0; h < n_hd; ++h) {
                        int val = 0;
                        for (int b = 0; b < 4; ++b) {
                            int bit = (h << 2) + b;
                            if (bit < dem.n_dets && syn[bit]) val |= (1 << b);
                        }
                        syn_h[n_hd - 1 - h] = HEX[val];
                    }
                    std::string row = syn_h + " " + uhr_accel::format_hex_obs(true_obs, dem.n_obs) + " " + uhr_accel::format_hex_obs(pred, dem.n_obs);
                    std::lock_guard<std::mutex> lk(dump_mtx);
                    dumped_lines.push_back(std::move(row));
                }
            }
            tot_accepted.fetch_add(acc_loc, std::memory_order_relaxed);
            tot_fails.fetch_add(fail_loc, std::memory_order_relaxed);
        };

        int n_thr = std::min<uint64_t>(threads, std::max<uint64_t>(1, shots));
        std::vector<std::thread> pool;
        uint64_t base_chunk = shots / static_cast<uint64_t>(n_thr);
        uint64_t rem_chunk = shots % static_cast<uint64_t>(n_thr);
        uint64_t cur_s = 0;
        for (int t = 0; t < n_thr; ++t) {
            uint64_t take = base_chunk + (static_cast<uint64_t>(t) < rem_chunk ? 1ULL : 0ULL);
            pool.emplace_back(worker, t, cur_s, cur_s + take);
            cur_s += take;
        }
        for (auto &th : pool) th.join();
        if (!dump_path.empty()) {
            std::ofstream dout(dump_path);
            for (const auto &ln : dumped_lines) dout << ln << "\n";
        }

        auto t1 = std::chrono::steady_clock::now();
        auto wall_ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();

        std::cout << "{\"shots\":" << shots
                  << ",\"accepted\":" << tot_accepted.load()
                  << ",\"fails\":" << tot_fails.load()
                  << ",\"n_dets\":" << dem.n_dets
                  << ",\"n_obs\":" << dem.n_obs
                  << ",\"n_mechs\":" << dem.n_mechs
                  << ",\"n_windows\":" << wins.size()
                  << ",\"delta_t_max\":" << dem.delta_t_max
                  << ",\"wall_ms\":" << wall_ms << "}\n";
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
