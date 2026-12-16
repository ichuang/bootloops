#include "uhr_solver_core.hpp"

#include <cstring>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::string dem_path;
    std::string rounds_path;
    int cli_ndets = -1;
    int cli_nobs = -1;
    uhr_accel::SolverOptions opts;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&](const std::string &flag) -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("Missing value for " + flag);
            return argv[++i];
        };
        if (a == "--dem") dem_path = need(a);
        else if (a == "--rounds") rounds_path = need(a);
        else if (a == "--ndets") cli_ndets = std::stoi(need(a));
        else if (a == "--nobs") cli_nobs = std::stoi(need(a));
        else if (a == "--seed") opts.seed = std::stoull(need(a));
        else if (a == "--windowed") opts.windowed = true;
        else if (a == "--w-active") opts.w_active = std::stoi(need(a));
        else if (a == "--w-buf") opts.w_buf = std::stoi(need(a));
        else if (a == "--bp-iters") opts.bp_iters = std::stoi(need(a));
        else if (a == "--legs") opts.n_legs = std::stoi(need(a));
        else if (a == "--alpha-nms") opts.alpha_nms = std::stof(need(a));
        else if (a == "--osd-cs") opts.osd_cs_cand = std::stoi(need(a));
        else if (a == "--all-legs") opts.all_legs = true;
        else if (a == "--flood-bp") opts.serial_bp = false;
        else {
            std::cerr << "Unknown argument: " << a << "\n";
            return 2;
        }
    }

    if (dem_path.empty()) {
        std::cerr << "Usage: uhr_bposd_relay --dem <path> [--rounds <path>] [--windowed] ...\n";
        return 2;
    }

    try {
        auto dem = uhr_accel::load_dem_file(dem_path, rounds_path);
        if (cli_ndets >= 0 && cli_ndets != dem.n_dets) {
            std::cerr << "ndets mismatch: CLI=" << cli_ndets << " DEM=" << dem.n_dets << "\n";
            return 3;
        }
        if (cli_nobs >= 0 && cli_nobs != dem.n_obs) {
            std::cerr << "nobs mismatch: CLI=" << cli_nobs << " DEM=" << dem.n_obs << "\n";
            return 3;
        }
        auto wins = uhr_accel::build_window_schedule(dem, opts);

        std::string line;
        std::vector<uint8_t> syn;
        uhr_accel::SolverWorkspace wb;
        while (std::getline(std::cin, line)) {
            bool all_ws = true;
            for (char ch : line) {
                if (ch != ' ' && ch != '\t' && ch != '\r' && ch != '\n') { all_ws = false; break; }
            }
            if (all_ws) continue;
            uhr_accel::parse_hex_syndrome(line, dem.n_dets, syn);
            auto pred = uhr_accel::decode_shot_windows(dem, wins, syn, opts, wb);
            std::cout << uhr_accel::format_hex_obs(pred, dem.n_obs) << "\n";
        }
        std::cout.flush();
    } catch (const std::exception &ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
