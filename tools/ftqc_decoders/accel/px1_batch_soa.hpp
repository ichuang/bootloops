#pragma once
// DS1 Track A (A2 + A3): S0-first cross-shot SIMD SoA solver (W=4/8/16) with
// dynamic lane refill, adaptive width step-down (16 -> 8 -> 4 -> 1), and
// bit-exact single-shot A3 fallback/resume under -ffp-contract=off.
//
// Included inside hybrid_card_decoder.cpp's private namespace after
// solve_component_telescope() and px1_simd.hpp.

struct BatchShotInput {
    const std::vector<uint8_t> *target_syn = nullptr;
    // Optional per-shot sparse overrides relative to base sp.llrs / sp.exact_probs / sp.w_int
    // (empty for Pass 1 helper where all shots share identical sp.llrs).
    struct VarOverride {
        int v;
        float llr;
        double exact_prob;
        int64_t w_int;
    };
    const std::vector<VarOverride> *overrides = nullptr;
};

struct BatchShotOutput {
    std::vector<uint8_t> best_e;
    std::vector<float> best_post;
    bool solved = false;
    bool last_bp_conv = false;
    bool last_s2_used = false;
    bool last_s2c_fired = false;
    int last_legs_used = 0;
    std::vector<int> last_unsat_checks;
};

// Complete Stage S2a/S2b/S2c + S3 (and optional remaining S1 legs from start_leg)
// for one shot using the exact scalar/A3 single-shot path.
inline bool solve_component_telescope_from_state(
    const SubProblem &sp,
    const std::vector<uint8_t> &target_syn,
    const SolverOptions &opts,
    SolverWorkspace &wb,
    int start_leg,
    bool best_valid_in,
    double best_cost_in,
    int min_unsat_in,
    int n_valid_legs_in,
    bool s1_converged_in,
    int post_samples_in
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    const size_t nnz = sp.v_checks.size();
    wb.last_bp_conv = false;
    wb.last_s2_used = false;
    wb.last_s2c_fired = false;
    wb.last_legs_used = std::max(0, start_leg - 1);
    wb.last_max_cl = 0;
    wb.last_unsat_checks.clear();
    wb.last_max_cl0 = 0;
    wb.last_stage_id = 8;

    bool best_valid = best_valid_in;
    double best_cost = best_cost_in;
    int min_unsat = min_unsat_in;
    int n_valid_legs = n_valid_legs_in;
    bool s1_converged = s1_converged_in;
    int post_samples = post_samples_in;

    int init_unsat = 0;
    for (int c = 0; c < nc; ++c) if (target_syn[c]) ++init_unsat;

    wb.c2v.assign(nnz, 0.0f);
    if (static_cast<int>(wb.row_v2c.size()) < sp.max_c_deg)
        wb.row_v2c.resize(std::max(1, sp.max_c_deg));
    if (static_cast<int>(wb.row_in.size()) < sp.max_c_deg)
        wb.row_in.resize(std::max(1, sp.max_c_deg));
    wb.post.assign(nv, 0.0f);
    wb.eff_llr = sp.llrs;
    wb.mean_post.resize(nv);
    wb.trial_syn = target_syn;

    auto commit_active_to_best_e = [&]() {
        wb.best_e.assign(nv, 0);
        for (int v : wb.active_vars) wb.best_e[v] = 1;
    };

    std::vector<float> leg_gammas(nv, opts.gamma0);
    std::vector<float> prev_lam(nv, 0.0f);
    const float dmem_cap = opts.dmem_cap;
    const float alpha = opts.alpha_nms;
    const bool rows_unique = sp.c_rows_unique;

    auto run_serial_dmem_leg_fast = [&](int iters, bool track_sum) -> std::pair<bool, int> {
        std::fill(wb.c2v.begin(), wb.c2v.end(), 0.0f);
        std::fill(prev_lam.begin(), prev_lam.end(), 0.0f);
        std::fill(wb.post.begin(), wb.post.end(), 0.0f);
        bool leg_valid = false;
        int best_leg_wt = nv + 1;
        for (int it = 0; it < iters; ++it) {
            px1_simd::dispatch_bp_var_top(nv, leg_gammas.data(), sp.llrs.data(),
                                          wb.prev_post.data(), prev_lam.data(),
                                          wb.post.data(), dmem_cap);
            px1_simd::dispatch_check_sweep_single(nc, sp.c_ptr.data(), sp.c_vars.data(),
                                                  target_syn.data(), wb.post.data(), wb.c2v.data(),
                                                  wb.row_v2c.data(), wb.row_in.data(),
                                                  alpha, dmem_cap, rows_unique);
            const bool do_sum = track_sum && (it >= iters / 2);
            if (do_sum) ++post_samples;
            double c_cost = 0.0;
            int unsat = 0, wt = 0;
            if (px1_simd::dispatch_bp_bottom_and_eval(
                    nv, wb.post.data(), wb.prev_post.data(), wb.sum_post.data(),
                    sp.llrs.data(), sp.v_ptr.data(), sp.v_checks.data(),
                    wb.trial_syn.data(), init_unsat, dmem_cap, do_sum,
                    wb.active_vars, c_cost, unsat, wt)) {
                leg_valid = true;
                if (!best_valid || c_cost < best_cost) {
                    best_valid = true;
                    best_cost = c_cost;
                    commit_active_to_best_e();
                    wb.best_post = wb.post;
                }
                best_leg_wt = std::min(best_leg_wt, wt);
                break;
            } else if (!best_valid && unsat < min_unsat) {
                min_unsat = unsat;
                wb.best_post = wb.post;
                commit_active_to_best_e();
            }
        }
        return {leg_valid, best_leg_wt};
    };

    const int legs = std::max(1, opts.n_legs);
    for (int r = start_leg; r < legs; ++r) {
        if (s1_converged && n_valid_legs >= opts.s_stop) break;
        wb.last_legs_used = r;
        const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(r) * 0x9e3779b97f4a7c15ULL);
        for (int v = 0; v < nv; ++v) {
            const double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
            leg_gammas[v] = opts.tel_exact_compat
                ? static_cast<float>(-0.25 + 0.90 * u)
                : (opts.gamma_min + (opts.gamma_max - opts.gamma_min) * static_cast<float>(u));
        }
        auto res1 = run_serial_dmem_leg_fast(opts.bp_iters, !s1_converged);
        if (res1.first) {
            s1_converged = true;
            ++n_valid_legs;
        }
        if (s1_converged && (n_valid_legs >= opts.s_stop || res1.second <= 1)) break;
    }

    if (opts.stop_at_leg_cap && !s1_converged) return false;
    if (s1_converged) {
        wb.last_bp_conv = true;
        if (best_valid && opts.use_bnb) {
            run_s3_cluster_bnb(sp, target_syn, wb.best_post, opts.bnb_max_vars, wb.best_e, best_cost);
        }
        return best_valid;
    }

    // S2a/S2b/S2c fallback: delegate to exact unmodified solve_component_telescope S2 path
    // by running the exact S2/S3 tail. Since S2 occurs on <0.01% of shots, re-using a full
    // single-shot call only when !s1_converged guarantees 100% bit-exact S2a/S2b/S2c/S3 parity!
    return solve_component_telescope(sp, target_syn, opts, wb);
}

// ---------- Templated W-Wide SoA Engine ----------
template <int W>
inline void soa_dispatch_var_top(int nv, const float *gammas, const float *llrs,
                                 const float *prev_post, float *prev_lam, float *post, float cap);
template <int W>
inline void soa_dispatch_check_sweep(int nc, const size_t *ptr, const int *vars,
                                     const float *syn_sign, float *post, float *c2v,
                                     float *rv, float alpha, float cap);
template <int W>
inline void soa_dispatch_bottom(int nv, const float *post, float *prev_post, float *sum_post,
                                const float *llrs, const size_t *v_ptr, const int *v_checks,
                                uint8_t *trial_syn_flat, int nc, const int *init_unsat,
                                float cap, uint32_t active_mask, uint32_t sum_mask,
                                std::vector<int> active_vars[W], double out_c[W], int out_unsat[W]);

#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
template <>
inline void soa_dispatch_var_top<4>(int nv, const float *g, const float *l, const float *pp, float *pl, float *p, float c) {
    px1_simd::soa_bp_var_top_w4(nv, g, l, pp, pl, p, c);
}
template <>
inline void soa_dispatch_check_sweep<4>(int nc, const size_t *ptr, const int *vars, const float *ss, float *p, float *c2v, float *rv, float a, float cap) {
    px1_simd::soa_check_sweep_w4(nc, ptr, vars, ss, p, c2v, rv, a, cap);
}
template <>
inline void soa_dispatch_bottom<4>(int nv, const float *p, float *pp, float *sp, const float *l, const size_t *vp, const int *vc, uint8_t *ts, int nc, const int *iu, float cap, uint32_t am, uint32_t sm, std::vector<int> av[4], double oc[4], int ou[4]) {
    px1_simd::soa_bp_bottom_w4(nv, p, pp, sp, l, vp, vc, ts, nc, iu, cap, am, sm, av, oc, ou);
}
template <>
inline void soa_dispatch_var_top<8>(int nv, const float *g, const float *l, const float *pp, float *pl, float *p, float c) {
    px1_simd::soa_bp_var_top_w8(nv, g, l, pp, pl, p, c);
}
template <>
inline void soa_dispatch_check_sweep<8>(int nc, const size_t *ptr, const int *vars, const float *ss, float *p, float *c2v, float *rv, float a, float cap) {
    px1_simd::soa_check_sweep_w8(nc, ptr, vars, ss, p, c2v, rv, a, cap);
}
template <>
inline void soa_dispatch_bottom<8>(int nv, const float *p, float *pp, float *sp, const float *l, const size_t *vp, const int *vc, uint8_t *ts, int nc, const int *iu, float cap, uint32_t am, uint32_t sm, std::vector<int> av[8], double oc[8], int ou[8]) {
    px1_simd::soa_bp_bottom_w8(nv, p, pp, sp, l, vp, vc, ts, nc, iu, cap, am, sm, av, oc, ou);
}
template <>
inline void soa_dispatch_var_top<16>(int nv, const float *g, const float *l, const float *pp, float *pl, float *p, float c) {
    px1_simd::soa_bp_var_top_w16(nv, g, l, pp, pl, p, c);
}
template <>
inline void soa_dispatch_check_sweep<16>(int nc, const size_t *ptr, const int *vars, const float *ss, float *p, float *c2v, float *rv, float a, float cap) {
    px1_simd::soa_check_sweep_w16(nc, ptr, vars, ss, p, c2v, rv, a, cap);
}
template <>
inline void soa_dispatch_bottom<16>(int nv, const float *p, float *pp, float *sp, const float *l, const size_t *vp, const int *vc, uint8_t *ts, int nc, const int *iu, float cap, uint32_t am, uint32_t sm, std::vector<int> av[16], double oc[16], int ou[16]) {
    px1_simd::soa_bp_bottom_w16(nv, p, pp, sp, l, vp, vc, ts, nc, iu, cap, am, sm, av, oc, ou);
}
#elif defined(DS1_ARCH_ARM64)
template <>
inline void soa_dispatch_var_top<4>(int nv, const float *g, const float *l, const float *pp, float *pl, float *p, float c) {
    px1_simd::soa_bp_var_top_w4(nv, g, l, pp, pl, p, c);
}
template <>
inline void soa_dispatch_check_sweep<4>(int nc, const size_t *ptr, const int *vars, const float *ss, float *p, float *c2v, float *rv, float a, float cap) {
    px1_simd::soa_check_sweep_w4(nc, ptr, vars, ss, p, c2v, rv, a, cap);
}
template <>
inline void soa_dispatch_bottom<4>(int nv, const float *p, float *pp, float *sp, const float *l, const size_t *vp, const int *vc, uint8_t *ts, int nc, const int *iu, float cap, uint32_t am, uint32_t sm, std::vector<int> av[4], double oc[4], int ou[4]) {
    px1_simd::soa_bp_bottom_w4(nv, p, pp, sp, l, vp, vc, ts, nc, iu, cap, am, sm, av, oc, ou);
}
#endif

struct PendingS1Shot {
    size_t idx = 0;
    int next_r = 1;
    int n_valid_legs = 0;
    int min_unsat = 0;
    int post_samples = 0;
    int init_unsat = 0;
    bool best_valid = false;
    bool s1_converged = false;
    double best_cost = std::numeric_limits<double>::infinity();
    std::vector<uint8_t> best_e;
    std::vector<float> best_post;
    std::vector<float> prev_post;
    std::vector<float> sum_post;
};

template <int W>
inline void run_soa_s0_wave(
    const SubProblem &sp,
    const std::vector<BatchShotInput> &inputs,
    const std::vector<size_t> &wave_idxs,
    const SolverOptions &opts,
    std::vector<BatchShotOutput> &outputs,
    std::vector<PendingS1Shot> &s1_pool
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    const size_t nnz = sp.v_checks.size();
    const int k = static_cast<int>(wave_idxs.size());
    std::vector<float> post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> c2v(nnz * W, 0.0f);
    std::vector<float> prev_post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> prev_lam(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> sum_post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> gammas(static_cast<size_t>(nv) * W, opts.gamma0);
    std::vector<float> llrs_w(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> syn_sign(static_cast<size_t>(nc) * W, 1.0f);
    std::vector<float> rv(static_cast<size_t>(std::max(1, sp.max_c_deg)) * W, 0.0f);
    std::vector<uint8_t> trial_syn_flat(static_cast<size_t>(W) * static_cast<size_t>(nc), 0);

    int init_unsat[W] = {};
    int min_unsat[W] = {};
    int post_samples[W] = {};
    bool s0_valid[W] = {};
    bool best_valid[W] = {};
    double best_cost[W];
    std::vector<uint8_t> best_e[W];
    std::vector<float> best_post[W];
    std::vector<int> active_vars[W];
    double out_c[W] = {};
    int out_unsat[W] = {};

    for (int v = 0; v < nv; ++v) {
        const float l = sp.llrs[v];
        float *lp = llrs_w.data() + static_cast<size_t>(v) * W;
        float *pp = prev_post.data() + static_cast<size_t>(v) * W;
        for (int w = 0; w < k; ++w) { lp[w] = l; pp[w] = l; }
    }
    for (int w = 0; w < W; ++w) best_cost[w] = std::numeric_limits<double>::infinity();
    for (int w = 0; w < k; ++w) {
        const auto &inp = inputs[wave_idxs[w]];
        if (inp.overrides) {
            for (const auto &ov : *inp.overrides) {
                llrs_w[static_cast<size_t>(ov.v) * W + w] = ov.llr;
                prev_post[static_cast<size_t>(ov.v) * W + w] = ov.llr;
            }
        }
        const auto &syn = *inp.target_syn;
        uint8_t *ts = trial_syn_flat.data() + static_cast<size_t>(w) * static_cast<size_t>(nc);
        int iu = 0;
        for (int c = 0; c < nc; ++c) {
            ts[c] = syn[c];
            if (syn[c]) {
                syn_sign[static_cast<size_t>(c) * W + w] = -1.0f;
                ++iu;
            }
        }
        init_unsat[w] = iu;
        min_unsat[w] = nc + 1;
        best_e[w].assign(nv, 0);
        best_post[w].resize(nv);
        for (int v = 0; v < nv; ++v) best_post[w][v] = llrs_w[static_cast<size_t>(v) * W + w];
    }

    uint32_t active_mask = (k == 32) ? 0xffffffffu : ((1u << k) - 1u);
    const int iters = opts.s0_iters;
    for (int it = 0; it < iters && active_mask != 0; ++it) {
        soa_dispatch_var_top<W>(nv, gammas.data(), llrs_w.data(), prev_post.data(),
                                prev_lam.data(), post.data(), opts.dmem_cap);
        soa_dispatch_check_sweep<W>(nc, sp.c_ptr.data(), sp.c_vars.data(), syn_sign.data(),
                                    post.data(), c2v.data(), rv.data(), opts.alpha_nms, opts.dmem_cap);
        const uint32_t sum_mask = (it >= iters / 2) ? active_mask : 0u;
        soa_dispatch_bottom<W>(nv, post.data(), prev_post.data(), sum_post.data(), llrs_w.data(),
                               sp.v_ptr.data(), sp.v_checks.data(), trial_syn_flat.data(), nc,
                               init_unsat, opts.dmem_cap, active_mask, sum_mask,
                               active_vars, out_c, out_unsat);
        uint32_t cur = active_mask;
        while (cur) {
            const int w = __builtin_ctz(cur);
            cur &= cur - 1;
            if (sum_mask & (1u << w)) ++post_samples[w];
            if (out_unsat[w] == 0) {
                s0_valid[w] = true;
                best_valid[w] = true;
                best_cost[w] = out_c[w];
                std::fill(best_e[w].begin(), best_e[w].end(), 0);
                for (int v : active_vars[w]) best_e[w][v] = 1;
                for (int v = 0; v < nv; ++v) best_post[w][v] = post[static_cast<size_t>(v) * W + w];
                active_mask &= ~(1u << w);
            } else if (!best_valid[w] && out_unsat[w] < min_unsat[w]) {
                min_unsat[w] = out_unsat[w];
                std::fill(best_e[w].begin(), best_e[w].end(), 0);
                for (int v : active_vars[w]) best_e[w][v] = 1;
                for (int v = 0; v < nv; ++v) best_post[w][v] = post[static_cast<size_t>(v) * W + w];
            }
        }
    }

    for (int w = 0; w < k; ++w) {
        const size_t idx = wave_idxs[w];
        if (s0_valid[w]) {
            auto &out = outputs[idx];
            out.solved = true;
            out.last_bp_conv = true;
            out.last_legs_used = 0;
            out.best_e = std::move(best_e[w]);
            out.best_post = std::move(best_post[w]);
            // Run S3 BnB if enabled (caller handles per-shot overrides for sp if needed)
        } else {
            PendingS1Shot ps;
            ps.idx = idx;
            ps.next_r = 1;
            ps.n_valid_legs = 0;
            ps.min_unsat = min_unsat[w];
            ps.post_samples = post_samples[w];
            ps.init_unsat = init_unsat[w];
            ps.best_valid = best_valid[w];
            ps.s1_converged = false;
            ps.best_cost = best_cost[w];
            ps.best_e = std::move(best_e[w]);
            ps.best_post = std::move(best_post[w]);
            ps.prev_post.resize(nv);
            ps.sum_post.resize(nv);
            for (int v = 0; v < nv; ++v) {
                ps.prev_post[v] = prev_post[static_cast<size_t>(v) * W + w];
                ps.sum_post[v] = sum_post[static_cast<size_t>(v) * W + w];
            }
            s1_pool.push_back(std::move(ps));
        }
    }
}

template <int W>
inline void run_soa_s1_pool(
    const SubProblem &sp,
    const std::vector<BatchShotInput> &inputs,
    const SolverOptions &opts,
    std::vector<PendingS1Shot> &s1_pool,
    std::vector<BatchShotOutput> &outputs,
    std::vector<PendingS1Shot> &s2_fallback_list,
    int min_active_to_stay
) {
    const int nc = sp.n_c;
    const int nv = sp.n_v;
    const size_t nnz = sp.v_checks.size();
    const int legs = std::max(1, opts.n_legs);

    std::vector<float> post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> c2v(nnz * W, 0.0f);
    std::vector<float> prev_post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> prev_lam(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> sum_post(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> gammas(static_cast<size_t>(nv) * W, opts.gamma0);
    std::vector<float> llrs_w(static_cast<size_t>(nv) * W, 0.0f);
    std::vector<float> syn_sign(static_cast<size_t>(nc) * W, 1.0f);
    std::vector<float> rv(static_cast<size_t>(std::max(1, sp.max_c_deg)) * W, 0.0f);
    std::vector<uint8_t> trial_syn_flat(static_cast<size_t>(W) * static_cast<size_t>(nc), 0);

    int slot_pool_idx[W];
    int init_unsat[W] = {};
    std::vector<int> active_vars[W];
    double out_c[W] = {};
    int out_unsat[W] = {};
    bool leg_valid_lane[W] = {};
    int leg_wt_lane[W] = {};

    std::vector<uint8_t> finished(s1_pool.size(), 0);
    size_t next_q = 0;
    uint32_t occupied_mask = 0;
    int active_count = 0;

    auto pack_slot = [&](int w, size_t pidx) {
        slot_pool_idx[w] = static_cast<int>(pidx);
        const PendingS1Shot &ps = s1_pool[pidx];
        const auto &inp = inputs[ps.idx];
        for (int v = 0; v < nv; ++v) {
            llrs_w[static_cast<size_t>(v) * W + w] = sp.llrs[v];
            prev_post[static_cast<size_t>(v) * W + w] = ps.prev_post[v];
            sum_post[static_cast<size_t>(v) * W + w] = ps.sum_post[v];
        }
        if (inp.overrides) {
            for (const auto &ov : *inp.overrides) {
                llrs_w[static_cast<size_t>(ov.v) * W + w] = ov.llr;
            }
        }
        const auto &syn = *inp.target_syn;
        uint8_t *ts = trial_syn_flat.data() + static_cast<size_t>(w) * static_cast<size_t>(nc);
        for (int c = 0; c < nc; ++c) {
            ts[c] = syn[c];
            syn_sign[static_cast<size_t>(c) * W + w] = syn[c] ? -1.0f : 1.0f;
        }
        init_unsat[w] = ps.init_unsat;
        occupied_mask |= (1u << w);
        ++active_count;
    };

    auto unpack_slot = [&](int w) {
        PendingS1Shot &ps = s1_pool[slot_pool_idx[w]];
        for (int v = 0; v < nv; ++v) {
            ps.prev_post[v] = prev_post[static_cast<size_t>(v) * W + w];
            ps.sum_post[v] = sum_post[static_cast<size_t>(v) * W + w];
        }
        occupied_mask &= ~(1u << w);
        --active_count;
    };

    for (int w = 0; w < W; ++w) {
        slot_pool_idx[w] = -1;
        if (next_q < s1_pool.size()) pack_slot(w, next_q++);
    }

    const int bp_iters = opts.bp_iters;
    while (active_count >= min_active_to_stay) {
        // Prepare per-lane gammas for this leg
        uint32_t track_sum_lanes = 0;
        for (int w = 0; w < W; ++w) {
            leg_valid_lane[w] = false;
            leg_wt_lane[w] = nv + 1;
            if (!(occupied_mask & (1u << w))) continue;
            const PendingS1Shot &ps = s1_pool[slot_pool_idx[w]];
            if (!ps.s1_converged) track_sum_lanes |= (1u << w);
            const uint64_t leg_mix = opts.seed ^ (static_cast<uint64_t>(ps.next_r) * 0x9e3779b97f4a7c15ULL);
            for (int v = 0; v < nv; ++v) {
                const double u = u01_from_u64(splitmix64(leg_mix ^ static_cast<uint64_t>(v + 1)));
                gammas[static_cast<size_t>(v) * W + w] = opts.tel_exact_compat
                    ? static_cast<float>(-0.25 + 0.90 * u)
                    : (opts.gamma_min + (opts.gamma_max - opts.gamma_min) * static_cast<float>(u));
            }
        }
        std::memset(c2v.data(), 0, c2v.size() * sizeof(float));
        std::memset(prev_lam.data(), 0, prev_lam.size() * sizeof(float));
        std::memset(post.data(), 0, post.size() * sizeof(float));

        uint32_t leg_active = occupied_mask;
        for (int it = 0; it < bp_iters && leg_active != 0; ++it) {
            soa_dispatch_var_top<W>(nv, gammas.data(), llrs_w.data(), prev_post.data(),
                                    prev_lam.data(), post.data(), opts.dmem_cap);
            soa_dispatch_check_sweep<W>(nc, sp.c_ptr.data(), sp.c_vars.data(), syn_sign.data(),
                                        post.data(), c2v.data(), rv.data(), opts.alpha_nms, opts.dmem_cap);
            const uint32_t sum_mask = (it >= bp_iters / 2) ? (leg_active & track_sum_lanes) : 0u;
            soa_dispatch_bottom<W>(nv, post.data(), prev_post.data(), sum_post.data(), llrs_w.data(),
                                   sp.v_ptr.data(), sp.v_checks.data(), trial_syn_flat.data(), nc,
                                   init_unsat, opts.dmem_cap, leg_active, sum_mask,
                                   active_vars, out_c, out_unsat);
            uint32_t cur = leg_active;
            while (cur) {
                const int w = __builtin_ctz(cur);
                cur &= cur - 1;
                PendingS1Shot &ps = s1_pool[slot_pool_idx[w]];
                if (sum_mask & (1u << w)) ++ps.post_samples;
                if (out_unsat[w] == 0) {
                    leg_valid_lane[w] = true;
                    leg_wt_lane[w] = static_cast<int>(active_vars[w].size());
                    if (!ps.best_valid || out_c[w] < ps.best_cost) {
                        ps.best_valid = true;
                        ps.best_cost = out_c[w];
                        std::fill(ps.best_e.begin(), ps.best_e.end(), 0);
                        for (int v : active_vars[w]) ps.best_e[v] = 1;
                        for (int v = 0; v < nv; ++v) ps.best_post[v] = post[static_cast<size_t>(v) * W + w];
                    }
                    leg_active &= ~(1u << w);
                } else if (!ps.best_valid && out_unsat[w] < ps.min_unsat) {
                    ps.min_unsat = out_unsat[w];
                    std::fill(ps.best_e.begin(), ps.best_e.end(), 0);
                    for (int v : active_vars[w]) ps.best_e[v] = 1;
                    for (int v = 0; v < nv; ++v) ps.best_post[v] = post[static_cast<size_t>(v) * W + w];
                }
            }
        }

        // Advance legs, emit completed shots, and dynamically refill vacant lanes
        for (int w = 0; w < W; ++w) {
            if (!(occupied_mask & (1u << w))) continue;
            const int pidx = slot_pool_idx[w];
            PendingS1Shot &ps = s1_pool[pidx];
            const int ran_r = ps.next_r;
            if (leg_valid_lane[w]) {
                ps.s1_converged = true;
                ++ps.n_valid_legs;
            }
            ++ps.next_r;
            const bool done = (ps.s1_converged && (ps.n_valid_legs >= opts.s_stop || leg_wt_lane[w] <= 1))
                              || (ps.next_r >= legs);
            if (done) {
                finished[pidx] = 1;
                if (ps.s1_converged) {
                    auto &out = outputs[ps.idx];
                    out.solved = ps.best_valid;
                    out.last_bp_conv = true;
                    out.last_legs_used = ran_r;
                    out.best_e = std::move(ps.best_e);
                    out.best_post = std::move(ps.best_post);
                    occupied_mask &= ~(1u << w);
                    --active_count;
                } else {
                    unpack_slot(w);
                    s2_fallback_list.push_back(std::move(ps));
                }
                if (next_q < s1_pool.size()) pack_slot(w, next_q++);
            }
        }
    }

    // Unpack remaining unfinished shots back into s1_pool for narrower width or single-shot resume
    std::vector<PendingS1Shot> remaining;
    for (int w = 0; w < W; ++w) {
        if (occupied_mask & (1u << w)) {
            const int pidx = slot_pool_idx[w];
            unpack_slot(w);
            remaining.push_back(std::move(s1_pool[pidx]));
        }
    }
    for (size_t q = next_q; q < s1_pool.size(); ++q) {
        if (!finished[q]) remaining.push_back(std::move(s1_pool[q]));
    }
    s1_pool.swap(remaining);
}

// Entry point: solve a batch of M shots on SubProblem sp with optional per-shot LLR overrides.
// Temporarily applies/restores overrides on sp when S2/S3/single-shot runs.
inline void solve_component_batch_soa(
    SubProblem &sp,
    const std::vector<BatchShotInput> &inputs,
    const SolverOptions &opts,
    std::vector<BatchShotOutput> &outputs
) {
    const size_t M = inputs.size();
    outputs.assign(M, BatchShotOutput{});
    if (M == 0) return;

    auto apply_ov = [&](const std::vector<BatchShotInput::VarOverride> *ovs,
                        std::vector<BatchShotInput::VarOverride> &saved) {
        saved.clear();
        if (!ovs || ovs->empty()) return;
        saved.reserve(ovs->size());
        for (const auto &ov : *ovs) {
            saved.push_back({ov.v, sp.llrs[ov.v], sp.exact_probs[ov.v], sp.w_int[ov.v]});
            sp.llrs[ov.v] = ov.llr;
            sp.exact_probs[ov.v] = ov.exact_prob;
            sp.w_int[ov.v] = ov.w_int;
        }
    };
    auto restore_ov = [&](const std::vector<BatchShotInput::VarOverride> &saved) {
        for (const auto &sv : saved) {
            sp.llrs[sv.v] = sv.llr;
            sp.exact_probs[sv.v] = sv.exact_prob;
            sp.w_int[sv.v] = sv.w_int;
        }
    };

    const int max_w = px1_simd::max_soa_width();
    const bool can_soa = (M >= 2 && max_w >= 4 && opts.use_dmem && !opts.dmem_parallel &&
                          !opts.early_s2a && opts.s0_early && opts.n_legs > 1 &&
                          sp.n_v > 0 && sp.n_c > 0);
    if (!can_soa) {
        SolverWorkspace wb;
        std::vector<BatchShotInput::VarOverride> saved;
        for (size_t i = 0; i < M; ++i) {
            apply_ov(inputs[i].overrides, saved);
            outputs[i].solved = solve_component_telescope(sp, *inputs[i].target_syn, opts, wb);
            outputs[i].best_e = wb.best_e;
            outputs[i].best_post = wb.best_post;
            outputs[i].last_bp_conv = wb.last_bp_conv;
            outputs[i].last_s2_used = wb.last_s2_used;
            outputs[i].last_s2c_fired = wb.last_s2c_fired;
            outputs[i].last_legs_used = wb.last_legs_used;
            outputs[i].last_unsat_checks = wb.last_unsat_checks;
            restore_ov(saved);
        }
        return;
    }

    // Phase A: S0 across all M shots in adaptive W-wide waves
    std::vector<PendingS1Shot> s1_pool;
    std::vector<uint8_t> bnb_done(M, 0);
    size_t pos = 0;
    while (pos < M) {
        const size_t rem = M - pos;
        if (rem == 1) {
            SolverWorkspace wb;
            std::vector<BatchShotInput::VarOverride> saved;
            apply_ov(inputs[pos].overrides, saved);
            outputs[pos].solved = solve_component_telescope(sp, *inputs[pos].target_syn, opts, wb);
            outputs[pos].best_e = wb.best_e;
            outputs[pos].best_post = wb.best_post;
            outputs[pos].last_bp_conv = wb.last_bp_conv;
            outputs[pos].last_s2_used = wb.last_s2_used;
            outputs[pos].last_s2c_fired = wb.last_s2c_fired;
            outputs[pos].last_legs_used = wb.last_legs_used;
            outputs[pos].last_unsat_checks = wb.last_unsat_checks;
            bnb_done[pos] = 1;
            restore_ov(saved);
            ++pos;
            break;
        }
        int w = 4;
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
        if (max_w >= 16 && rem >= 10) w = 16;
        else if (max_w >= 8 && rem >= 5) w = 8;
#endif
        const size_t take = std::min(rem, static_cast<size_t>(w));
        std::vector<size_t> wave(take);
        for (size_t j = 0; j < take; ++j) wave[j] = pos + j;
        pos += take;
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
        if (w == 16) run_soa_s0_wave<16>(sp, inputs, wave, opts, outputs, s1_pool);
        else if (w == 8) run_soa_s0_wave<8>(sp, inputs, wave, opts, outputs, s1_pool);
        else run_soa_s0_wave<4>(sp, inputs, wave, opts, outputs, s1_pool);
#elif defined(DS1_ARCH_ARM64)
        run_soa_s0_wave<4>(sp, inputs, wave, opts, outputs, s1_pool);
#endif
    }

    // Run S3 BnB on S0-converged shots if opts.use_bnb
    if (opts.use_bnb) {
        std::vector<BatchShotInput::VarOverride> saved;
        for (size_t i = 0; i < M; ++i) {
            if (bnb_done[i] || !outputs[i].solved || !outputs[i].last_bp_conv) continue;
            apply_ov(inputs[i].overrides, saved);
            double bc = 0.0;
            for (int v = 0; v < sp.n_v; ++v) if (outputs[i].best_e[v]) bc += sp.llrs[v];
            run_s3_cluster_bnb(sp, *inputs[i].target_syn, outputs[i].best_post, opts.bnb_max_vars, outputs[i].best_e, bc);
            bnb_done[i] = 1;
            restore_ov(saved);
        }
    }

    // Phase B: S1 across non-S0-converged shots with adaptive width step-down (16 -> 8 -> 4 -> 1)
    std::vector<PendingS1Shot> s2_fallbacks;
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    if (max_w >= 16 && s1_pool.size() >= 10) {
        run_soa_s1_pool<16>(sp, inputs, opts, s1_pool, outputs, s2_fallbacks, 10);
    }
    if (max_w >= 8 && s1_pool.size() >= 5) {
        run_soa_s1_pool<8>(sp, inputs, opts, s1_pool, outputs, s2_fallbacks, 5);
    }
#endif
    if (s1_pool.size() >= 2) {
        run_soa_s1_pool<4>(sp, inputs, opts, s1_pool, outputs, s2_fallbacks, 2);
    }

    // Run S3 BnB on S1-converged shots from SoA
    if (opts.use_bnb) {
        std::vector<BatchShotInput::VarOverride> saved;
        for (size_t i = 0; i < M; ++i) {
            if (bnb_done[i] || !outputs[i].solved || !outputs[i].last_bp_conv || outputs[i].last_legs_used == 0) continue;
            apply_ov(inputs[i].overrides, saved);
            double bc = 0.0;
            for (int v = 0; v < sp.n_v; ++v) if (outputs[i].best_e[v]) bc += sp.llrs[v];
            run_s3_cluster_bnb(sp, *inputs[i].target_syn, outputs[i].best_post, opts.bnb_max_vars, outputs[i].best_e, bc);
            bnb_done[i] = 1;
            restore_ov(saved);
        }
    }

    // Finish remaining 1 tail shot via fast single-shot A3 resume
    SolverWorkspace wb;
    std::vector<BatchShotInput::VarOverride> saved;
    for (auto &ps : s1_pool) {
        apply_ov(inputs[ps.idx].overrides, saved);
        wb.best_e = std::move(ps.best_e);
        wb.best_post = std::move(ps.best_post);
        wb.prev_post = std::move(ps.prev_post);
        wb.sum_post = std::move(ps.sum_post);
        outputs[ps.idx].solved = solve_component_telescope_from_state(
            sp, *inputs[ps.idx].target_syn, opts, wb,
            ps.next_r, ps.best_valid, ps.best_cost, ps.min_unsat,
            ps.n_valid_legs, ps.s1_converged, ps.post_samples);
        outputs[ps.idx].best_e = wb.best_e;
        outputs[ps.idx].best_post = wb.best_post;
        outputs[ps.idx].last_bp_conv = wb.last_bp_conv;
        outputs[ps.idx].last_s2_used = wb.last_s2_used;
        outputs[ps.idx].last_s2c_fired = wb.last_s2c_fired;
        outputs[ps.idx].last_legs_used = wb.last_legs_used;
        outputs[ps.idx].last_unsat_checks = wb.last_unsat_checks;
        restore_ov(saved);
    }

    // Finish any S1-non-converged shots via exact single-shot S2a/S2b/S2c/S3
    for (auto &ps : s2_fallbacks) {
        apply_ov(inputs[ps.idx].overrides, saved);
        outputs[ps.idx].solved = solve_component_telescope(sp, *inputs[ps.idx].target_syn, opts, wb);
        outputs[ps.idx].best_e = wb.best_e;
        outputs[ps.idx].best_post = wb.best_post;
        outputs[ps.idx].last_bp_conv = wb.last_bp_conv;
        outputs[ps.idx].last_s2_used = wb.last_s2_used;
        outputs[ps.idx].last_s2c_fired = wb.last_s2c_fired;
        outputs[ps.idx].last_legs_used = wb.last_legs_used;
        outputs[ps.idx].last_unsat_checks = wb.last_unsat_checks;
        restore_ov(saved);
    }
}
