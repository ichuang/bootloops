#include "uhr_solver_core.hpp"
#include <atomic>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

static void print_usage() {
    std::cerr << "Usage: uhr_oracle_runner --dem <path> [--rounds <path>] --shots <N> "
              << "[--threads T] [--mode telescope|relay|mwpm] [--seed N] [--windowed] "
              << "[--w-active N] [--w-buf N] [--bp-iters N] [--n-legs N] [--s-stop N] "
              << "[--osd-cs-cand N] [--bnb-max-vars N] [--mwpm-k-near N] [--all-legs] "
              << "[--ps-mask-hex HEX] [--dump-path PATH]\n";
}

int main(int argc, char **argv) {
    try {
        std::string dem_path;
        std::string rounds_path;
        std::string ps_mask_hex;
        std::string dump_path;
        uint64_t shots = 0;
        int n_threads = 1;
        uhr_accel::SolverOptions opts;

        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto need_val = [&](const std::string &flag) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
                return argv[++i];
            };
            if (arg == "--dem") dem_path = need_val(arg);
            else if (arg == "--rounds") rounds_path = need_val(arg);
            else if (arg == "--shots") shots = std::stoull(need_val(arg));
            else if (arg == "--threads") n_threads = std::max(1, std::stoi(need_val(arg)));
            else if (arg == "--mode") opts.mode = need_val(arg);
            else if (arg == "--seed") opts.seed = std::stoull(need_val(arg));
            else if (arg == "--windowed") opts.windowed = true;
            else if (arg == "--w-active") opts.w_active = std::stoi(need_val(arg));
            else if (arg == "--w-buf") opts.w_buf = std::stoi(need_val(arg));
            else if (arg == "--bp-iters") opts.bp_iters = std::stoi(need_val(arg));
            else if (arg == "--n-legs") opts.n_legs = std::stoi(need_val(arg));
            else if (arg == "--s-stop") opts.s_stop = std::stoi(need_val(arg));
            else if (arg == "--osd-cs-cand") opts.osd_cs_cand = std::stoi(need_val(arg));
            else if (arg == "--bnb-max-vars") opts.bnb_max_vars = std::stoi(need_val(arg));
            else if (arg == "--mwpm-k-near") opts.mwpm_k_near = std::stoi(need_val(arg));
            else if (arg == "--all-legs") opts.all_legs = true;
            else if (arg == "--no-sector-project") opts.sector_project = false;
            else if (arg == "--ps-mask-hex") ps_mask_hex = need_val(arg);
            else if (arg == "--dump-path") dump_path = need_val(arg);
            else if (arg == "--ndets" || arg == "--nobs") { (void)need_val(arg); }
            else if (arg == "-h" || arg == "--help") {
                print_usage();
                return 0;
            } else {
                throw std::runtime_error("Unknown argument: " + arg);
            }
        }
        if (dem_path.empty() || shots == 0) {
            print_usage();
            return 2;
        }
        if (opts.mode != "telescope" && opts.mode != "relay" && opts.mode != "mwpm") {
            throw std::runtime_error("Unsupported --mode: " + opts.mode);
        }

        const auto t0 = std::chrono::steady_clock::now();
        uhr_accel::SparseDem dem = uhr_accel::load_dem_file(dem_path, rounds_path);
        uhr_accel::DecodedState state = uhr_accel::prepare_decoder_state(dem, opts);

        std::vector<uint8_t> ps_mask;
        bool has_ps = !ps_mask_hex.empty();
        if (has_ps) {
            uhr_accel::parse_hex_syndrome(ps_mask_hex, dem.n_dets, ps_mask);
        }
        std::vector<int> ps_dets;
        if (has_ps) {
            for (int d = 0; d < dem.n_dets; ++d) {
                if (ps_mask[d]) ps_dets.push_back(d);
            }
        }

        // Convert probabilities to exact uint64 thresholds for fast branch-free SplitMix64 sampling
        std::vector<uint64_t> thresh_u64(dem.n_mechs, 0ULL);
        for (int m = 0; m < dem.n_mechs; ++m) {
            double p = std::min(1.0, std::max(0.0, dem.probs[m]));
            if (p >= 1.0) {
                thresh_u64[m] = std::numeric_limits<uint64_t>::max();
            } else if (p > 0.0) {
                thresh_u64[m] = static_cast<uint64_t>(p * 18446744073709551616.0);
            }
        }

        struct ThreadStats {
            uint64_t accepted = 0;
            uint64_t rejected = 0;
            uint64_t errors = 0;
            uint64_t s0_hits = 0;
            uint64_t s1_hits = 0;
            uint64_t s2_hits = 0;
            uint64_t s3_improved = 0;
            std::vector<uint64_t> obs_errors;
            std::vector<std::string> dump_lines;
        };

        const int actual_threads = std::min<uint64_t>(static_cast<uint64_t>(n_threads), shots);
        std::vector<ThreadStats> stats(actual_threads);
        for (auto &ts : stats) ts.obs_errors.assign(dem.n_obs, 0ULL);

        std::atomic<uint64_t> next_shot{0};
        const bool do_dump = !dump_path.empty();

        auto worker = [&](int tid) {
            uhr_accel::SolverWorkspace wb;
            std::vector<uint8_t> syn(dem.n_dets, 0);
            std::vector<uint64_t> true_obs(dem.n_obs_words, 0ULL);
            auto &st = stats[tid];

            while (true) {
                const uint64_t s_beg = next_shot.fetch_add(64, std::memory_order_relaxed);
                if (s_beg >= shots) break;
                const uint64_t s_end = std::min<uint64_t>(shots, s_beg + 64);

                for (uint64_t shot_idx = s_beg; shot_idx < s_end; ++shot_idx) {
                    std::fill(syn.begin(), syn.end(), 0);
                    std::fill(true_obs.begin(), true_obs.end(), 0ULL);

                    uint64_t rng = uhr_accel::splitmix64(opts.seed ^ (shot_idx * 0xD1B54A32D192ED03ULL));
                    for (int m = 0; m < dem.n_mechs; ++m) {
                        rng += 0x9e3779b97f4a7c15ULL;
                        uint64_t r = uhr_accel::splitmix64(rng);
                        if (r < thresh_u64[m]) {
                            for (int dp = dem.v_ptr[m]; dp < dem.v_ptr[m + 1]; ++dp) {
                                syn[dem.v_checks[dp]] ^= 1;
                            }
                            const uint64_t *ow = &dem.obs_words[static_cast<size_t>(m) * dem.n_obs_words];
                            for (int w = 0; w < dem.n_obs_words; ++w) true_obs[w] ^= ow[w];
                        }
                    }

                    bool ps_reject = false;
                    for (int pd : ps_dets) {
                        if (syn[pd]) {
                            ps_reject = true;
                            break;
                        }
                    }

                    if (ps_reject) {
                        st.rejected++;
                        continue;
                    }
                    st.accepted++;

                    std::vector<uint64_t> dec_obs = uhr_accel::decode_shot(dem, state, syn, opts, wb);
                    bool any_err = false;
                    for (int o = 0; o < dem.n_obs; ++o) {
                        int w = o >> 6;
                        int b = o & 63;
                        if (((dec_obs[w] ^ true_obs[w]) >> b) & 1ULL) {
                            st.obs_errors[o]++;
                            any_err = true;
                        }
                    }
                    if (any_err) st.errors++;

                    if (do_dump) {
                        std::string syn_hex((dem.n_dets + 3) / 4, '0');
                        static const char *HEX = "0123456789abcdef";
                        const int nch = static_cast<int>(syn_hex.size());
                        for (int ci = 0; ci < nch; ++ci) {
                            int val = 0;
                            for (int b = 0; b < 4; ++b) {
                                int bit = (ci << 2) + b;
                                if (bit < dem.n_dets && syn[bit]) val |= (1 << b);
                            }
                            syn_hex[nch - 1 - ci] = HEX[val];
                        }
                        st.dump_lines.push_back(syn_hex + " " + uhr_accel::format_hex_obs(true_obs, dem.n_obs) +
                                                " " + uhr_accel::format_hex_obs(dec_obs, dem.n_obs));
                    }
                }
            }
            st.s0_hits = wb.stat_s0_hits;
            st.s1_hits = wb.stat_s1_hits;
            st.s2_hits = wb.stat_s2_hits;
            st.s3_improved = wb.stat_s3_improved;
        };

        std::vector<std::thread> pool;
        pool.reserve(actual_threads);
        for (int t = 0; t < actual_threads; ++t) pool.emplace_back(worker, t);
        for (auto &th : pool) th.join();

        uint64_t tot_acc = 0, tot_rej = 0, tot_err = 0;
        uint64_t tot_s0 = 0, tot_s1 = 0, tot_s2 = 0, tot_s3 = 0;
        std::vector<uint64_t> tot_obs_err(dem.n_obs, 0ULL);
        for (const auto &st : stats) {
            tot_acc += st.accepted;
            tot_rej += st.rejected;
            tot_err += st.errors;
            tot_s0 += st.s0_hits;
            tot_s1 += st.s1_hits;
            tot_s2 += st.s2_hits;
            tot_s3 += st.s3_improved;
            for (int o = 0; o < dem.n_obs; ++o) tot_obs_err[o] += st.obs_errors[o];
        }

        if (do_dump) {
            std::ofstream fout(dump_path);
            if (!fout) throw std::runtime_error("Cannot open dump file: " + dump_path);
            for (const auto &st : stats) {
                for (const auto &ln : st.dump_lines) fout << ln << "\n";
            }
        }

        const auto t1 = std::chrono::steady_clock::now();
        const uint64_t wall_ms = static_cast<uint64_t>(
            std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count());

        // Strict integer JSON output (no IEEE float literals emitted!)
        std::cout << "{"
                  << "\"mode\": \"" << opts.mode << "\", "
                  << "\"seed\": " << opts.seed << ", "
                  << "\"windowed\": " << (opts.windowed ? "true" : "false") << ", "
                  << "\"n_dets\": " << dem.n_dets << ", "
                  << "\"n_obs\": " << dem.n_obs << ", "
                  << "\"n_mechs\": " << dem.n_mechs << ", "
                  << "\"proj_dets\": " << (state.use_projected_dem ? state.proj_dem.n_dets : dem.n_dets) << ", "
                  << "\"proj_mechs\": " << (state.use_projected_dem ? state.proj_dem.n_mechs : dem.n_mechs) << ", "
                  << "\"shots\": " << shots << ", "
                  << "\"accepted\": " << tot_acc << ", "
                  << "\"rejected\": " << tot_rej << ", "
                  << "\"logical_errors\": " << tot_err << ", "
                  << "\"s0_hits\": " << tot_s0 << ", "
                  << "\"s1_hits\": " << tot_s1 << ", "
                  << "\"s2_hits\": " << tot_s2 << ", "
                  << "\"s3_improved\": " << tot_s3 << ", "
                  << "\"wall_ms\": " << wall_ms << ", "
                  << "\"obs_errors\": [";
        for (int o = 0; o < dem.n_obs; ++o) {
            if (o > 0) std::cout << ", ";
            std::cout << tot_obs_err[o];
        }
        std::cout << "]";
        if (opts.mode == "mwpm") {
            std::cout << ", \"mwpm_unsplit_count\": " << state.mwpm_graph.unsplit_count
                      << ", \"mwpm_split_count\": " << state.mwpm_graph.split_count;
        }
        std::cout << "}\n";
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
