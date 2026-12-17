// Backward-compatible entrypoint forwarding directly to uhr_solver_core.hpp in relay mode by default.
#include "uhr_solver_core.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char **argv) {
    try {
        std::string dem_path;
        std::string rounds_path;
        uhr_accel::SolverOptions opts;
        opts.mode = "relay";

        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            auto need_val = [&](const std::string &flag) -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
                return argv[++i];
            };
            if (arg == "--dem") dem_path = need_val(arg);
            else if (arg == "--rounds") rounds_path = need_val(arg);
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
            else if (arg == "--ndets" || arg == "--nobs") { (void)need_val(arg); }
            else if (arg == "--all-legs") opts.all_legs = true;
            else if (arg == "--no-sector-project") opts.sector_project = false;
            else throw std::runtime_error("Unknown argument: " + arg);
        }
        if (dem_path.empty()) {
            std::cerr << "Usage: uhr_bposd_relay --dem <path> [--rounds <path>] [--windowed] ...\n";
            return 2;
        }
        uhr_accel::SparseDem dem = uhr_accel::load_dem_file(dem_path, rounds_path);
        uhr_accel::DecodedState state = uhr_accel::prepare_decoder_state(dem, opts);
        uhr_accel::SolverWorkspace wb;
        std::vector<uint8_t> syn;
        std::string line;
        while (std::getline(std::cin, line)) {
            if (line.empty()) continue;
            if (line == "QUIT" || line == "EOF") break;
            uhr_accel::parse_hex_syndrome(line, dem.n_dets, syn);
            std::vector<uint64_t> obs = uhr_accel::decode_shot(dem, state, syn, opts, wb);
            std::cout << uhr_accel::format_hex_obs(obs, dem.n_obs) << "\n";
            std::cout.flush();
        }
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
