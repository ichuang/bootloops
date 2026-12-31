#pragma once
// Portable runtime-dispatched SIMD kernels for DS1 (Track A: A2, A3, A6).
// Bit-exact with frozen scalar run_serial_dmem_leg under -ffp-contract=off.
//
// Obeys every X0 adversary invariant (EQ-2 & EQ-3):
//   - Ordered < 0.0f comparison (_CMP_LT_OQ / vcltq_f32), NEVER raw signbit on -0.0f.
//   - No FMA contraction; exact (1-g)*llr + g*pv, post + (lam - prev_lam), (alpha*s)*mag.
//   - Ordered clamp (GT_OQ / LT_OQ + blend) and ordered arg_min1 tracking in SoA.
//   - Exact active-lane masking for prev_post and sum_post on multi-leg convergence.
//   - Single-shot sweep caches incoming[deg] directly (never reconstructs rv + old).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#if defined(__FAST_MATH__)
#error "px1_simd.hpp requires strict IEEE-754 arithmetic (-ffp-contract=off, no -ffast-math)"
#endif

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define DS1_ARCH_X86 1
#elif defined(__aarch64__) || defined(__ARM_NEON)
#include <arm_neon.h>
#define DS1_ARCH_ARM64 1
#endif

namespace px1_simd {

// Build/startup FP-contraction self-test (intentionally placed BEFORE any FP_CONTRACT OFF
// pragma so builds omitting -ffp-contract=off fail loudly on FMA-capable CPUs).
// Witness: a = b = 1 + 2^-23 (0x3f800001), c = -(1 + 2^-22) (0xbf800002).
// Unfused binary32: fl(a*b) = 1 + 2^-22, fl(fl(a*b) + c) = +0.0f (0x00000000).
// Contracted FMA: fma(a, b, c) = 2^-46 (0x28800000).
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
inline uint32_t fp_contract_probe_default(float a, float b, float c) {
    float r = a * b + c;
    uint32_t bits = 0;
    std::memcpy(&bits, &r, sizeof(bits));
    return bits;
}

#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
__attribute__((noinline, target("fma")))
inline uint32_t fp_contract_probe_fma(float a, float b, float c) {
    float r = a * b + c;
    uint32_t bits = 0;
    std::memcpy(&bits, &r, sizeof(bits));
    return bits;
}
#endif

inline bool fp_contraction_detected() {
    constexpr uint32_t kA = 0x3f800001u;
    constexpr uint32_t kC = 0xbf800002u;
    float a = 0.0f, c = 0.0f;
    std::memcpy(&a, &kA, sizeof(a));
    std::memcpy(&c, &kC, sizeof(c));
    if (fp_contract_probe_default(a, a, c) != 0u) return true;
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("fma") && fp_contract_probe_fma(a, a, c) != 0u) return true;
#endif
    return false;
}

inline void assert_no_fp_contraction() {
    if (fp_contraction_detected()) {
        std::fprintf(stderr, "ERROR: FP_CONTRACT_ENABLED: build requires -ffp-contract=off\n");
        std::fflush(stderr);
        std::exit(2);
    }
}

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

inline thread_local uint64_t simd_groups = 0;

// ISA levels: 0=scalar, 1=sse2/neon(W=4), 2=avx2(W=8), 3=avx512f(W=16)
inline int detect_hw_isa() {
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("avx512f")) return 3;
    if (__builtin_cpu_supports("avx2")) return 2;
    return 1; // x86_64 always has SSE2
#elif defined(DS1_ARCH_ARM64)
    return 1;
#else
    return 0;
#endif
}

inline int active_isa() {
    static const int level = []() {
        const int hw = detect_hw_isa();
        const char *env = std::getenv("UHR_PBP3_SIMD");
        if (!env || !*env || std::strcmp(env, "auto") == 0) return hw;
        if (std::strcmp(env, "scalar") == 0 || std::strcmp(env, "0") == 0) return 0;
        if (std::strcmp(env, "sse") == 0 || std::strcmp(env, "neon") == 0 || std::strcmp(env, "w4") == 0)
            return std::min(hw, 1);
        if (std::strcmp(env, "avx2") == 0 || std::strcmp(env, "w8") == 0)
            return std::min(hw, 2);
        if (std::strcmp(env, "avx512") == 0 || std::strcmp(env, "w16") == 0)
            return std::min(hw, 3);
        return hw;
    }();
    return level;
}

inline int max_soa_width() {
    const int isa = active_isa();
    if (isa >= 3) return 16;
    if (isa >= 2) return 8;
    if (isa >= 1) return 4;
    return 1;
}

inline const char *active_isa_name() {
    const int isa = active_isa();
#if defined(DS1_ARCH_X86)
    if (isa >= 3) return "avx512";
    if (isa >= 2) return "avx2";
    if (isa >= 1) return "sse";
#elif defined(DS1_ARCH_ARM64)
    if (isa >= 1) return "neon";
#endif
    return "scalar";
}

// ---------- Scalar Reference Helpers (Exact Bit-for-Bit Semantics) ----------
inline void bp_var_top_scalar(int nv, const float *gammas, const float *llrs,
                              const float *prev_post, float *prev_lam, float *post, float cap) {
    for (int v = 0; v < nv; ++v) {
        const float g = gammas[v];
        float pv = prev_post[v];
        if (pv > cap) pv = cap;
        else if (pv < -cap) pv = -cap;
        float lam = (1.0f - g) * llrs[v] + g * pv;
        if (lam > cap) lam = cap;
        else if (lam < -cap) lam = -cap;
        post[v] += (lam - prev_lam[v]);
        prev_lam[v] = lam;
    }
}

inline void check_sweep_single_scalar(int nc, const size_t *ptr, const int *vars,
                                      const uint8_t *syn, float *post, float *c2v,
                                      float *rv, float alpha, float cap) {
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c];
        const size_t end = ptr[c + 1];
        if (beg == end) continue;
        const int deg = static_cast<int>(end - beg);
        int sign_tot = syn[c] ? -1 : 1;
        float min1 = 1e30f, min2 = 1e30f;
        int arg_min1 = -1;
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const int v = vars[cp];
            float msg = post[v] - c2v[cp];
            if (msg > cap) msg = cap;
            else if (msg < -cap) msg = -cap;
            rv[i] = msg;
            if (msg < 0.0f) sign_tot = -sign_tot;
            const float am = std::fabs(msg);
            if (am < min1) { min2 = min1; min1 = am; arg_min1 = i; }
            else if (am < min2) { min2 = am; }
        }
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const int v = vars[cp];
            const int s = (rv[i] < 0.0f) ? -sign_tot : sign_tot;
            const float mag = (i == arg_min1) ? min2 : min1;
            float raw_c2v = alpha * static_cast<float>(s) * mag;
            if (raw_c2v > cap) raw_c2v = cap;
            else if (raw_c2v < -cap) raw_c2v = -cap;
            const float old_c = c2v[cp];
            post[v] += (raw_c2v - old_c);
            c2v[cp] = raw_c2v;
        }
    }
}

inline bool bp_bottom_and_eval_scalar(int nv, const float *post, float *prev_post,
                                      float *sum_post, const float *llrs,
                                      const size_t *v_ptr, const int *v_checks,
                                      uint8_t *trial_syn, int init_unsat,
                                      float cap, bool do_sum,
                                      std::vector<int> &active_vars,
                                      double &out_c, int &out_unsat, int &out_wt) {
    out_c = 0.0;
    int cur_unsat = init_unsat;
    active_vars.clear();
    for (int v = 0; v < nv; ++v) {
        const float raw_p = post[v];
        float pv = raw_p;
        if (pv > cap) pv = cap;
        else if (pv < -cap) pv = -cap;
        prev_post[v] = pv;
        if (do_sum) {
            float sv = raw_p;
            if (sv > 24.0f) sv = 24.0f;
            else if (sv < -24.0f) sv = -24.0f;
            sum_post[v] += sv;
        }
        if (raw_p < 0.0f) {
            active_vars.push_back(v);
            out_c += llrs[v];
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) {
                const int c = v_checks[e];
                trial_syn[c] ^= 1;
                cur_unsat += trial_syn[c] ? 1 : -1;
            }
        }
    }
    for (int v : active_vars) {
        for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) trial_syn[v_checks[e]] ^= 1;
    }
    out_unsat = cur_unsat;
    out_wt = static_cast<int>(active_vars.size());
    return cur_unsat == 0;
}

// ============================================================================
// x86_64 Kernels: SSE2 (W=4), AVX2 (single-shot v2 + W=8 SoA), AVX-512 (single + W=16 SoA)
// ============================================================================
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))

// ---------- SSE2 W=4 SoA (runs on all x86_64; small 16B/var L3 footprint!) ----------
inline void soa_bp_var_top_w4(int nv, const float *gammas, const float *llrs,
                              const float *prev_post, float *prev_lam, float *post, float cap) {
    const __m128 v_one = _mm_set1_ps(1.0f);
    const __m128 v_hi = _mm_set1_ps(cap), v_lo = _mm_set1_ps(-cap);
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 4;
        const __m128 g = _mm_loadu_ps(gammas + off);
        __m128 pv = _mm_loadu_ps(prev_post + off);
        __m128 mhi = _mm_cmpgt_ps(pv, v_hi);
        pv = _mm_or_ps(_mm_and_ps(mhi, v_hi), _mm_andnot_ps(mhi, pv));
        __m128 mlo = _mm_cmplt_ps(pv, v_lo);
        pv = _mm_or_ps(_mm_and_ps(mlo, v_lo), _mm_andnot_ps(mlo, pv));
        const __m128 llr = _mm_loadu_ps(llrs + off);
        __m128 lam = _mm_add_ps(_mm_mul_ps(_mm_sub_ps(v_one, g), llr), _mm_mul_ps(g, pv));
        mhi = _mm_cmpgt_ps(lam, v_hi);
        lam = _mm_or_ps(_mm_and_ps(mhi, v_hi), _mm_andnot_ps(mhi, lam));
        mlo = _mm_cmplt_ps(lam, v_lo);
        lam = _mm_or_ps(_mm_and_ps(mlo, v_lo), _mm_andnot_ps(mlo, lam));
        const __m128 pl = _mm_loadu_ps(prev_lam + off);
        const __m128 p = _mm_loadu_ps(post + off);
        _mm_storeu_ps(post + off, _mm_add_ps(p, _mm_sub_ps(lam, pl)));
        _mm_storeu_ps(prev_lam + off, lam);
    }
}

inline void soa_check_sweep_w4(int nc, const size_t *ptr, const int *vars,
                               const float *syn_sign, float *post, float *c2v,
                               float *rv, float alpha, float cap) {
    const __m128 v_hi = _mm_set1_ps(cap), v_lo = _mm_set1_ps(-cap);
    const __m128 v_zero = _mm_setzero_ps();
    const __m128 v_signmask = _mm_set1_ps(-0.0f);
    const __m128 v_alpha = _mm_set1_ps(alpha);
    const __m128 v_inf = _mm_set1_ps(1e30f);
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        const int deg = static_cast<int>(end - beg);
        __m128 v_sign = _mm_loadu_ps(syn_sign + static_cast<size_t>(c) * 4);
        __m128 v_min1 = v_inf, v_min2 = v_inf;
        __m128i v_arg = _mm_set1_epi32(-1);
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const size_t voff = static_cast<size_t>(vars[cp]) * 4;
            const size_t eoff = cp * 4;
            __m128 msg = _mm_sub_ps(_mm_loadu_ps(post + voff), _mm_loadu_ps(c2v + eoff));
            __m128 mhi = _mm_cmpgt_ps(msg, v_hi);
            msg = _mm_or_ps(_mm_and_ps(mhi, v_hi), _mm_andnot_ps(mhi, msg));
            __m128 mlo = _mm_cmplt_ps(msg, v_lo);
            msg = _mm_or_ps(_mm_and_ps(mlo, v_lo), _mm_andnot_ps(mlo, msg));
            _mm_storeu_ps(rv + static_cast<size_t>(i) * 4, msg);
            __m128 lt0 = _mm_cmplt_ps(msg, v_zero);
            v_sign = _mm_xor_ps(v_sign, _mm_and_ps(lt0, v_signmask));
            __m128 am = _mm_andnot_ps(v_signmask, msg);
            __m128 lt1 = _mm_cmplt_ps(am, v_min1);
            __m128 lt2 = _mm_andnot_ps(lt1, _mm_cmplt_ps(am, v_min2));
            v_min2 = _mm_or_ps(_mm_and_ps(lt1, v_min1), _mm_andnot_ps(lt1, v_min2));
            v_min2 = _mm_or_ps(_mm_and_ps(lt2, am), _mm_andnot_ps(lt2, v_min2));
            v_min1 = _mm_or_ps(_mm_and_ps(lt1, am), _mm_andnot_ps(lt1, v_min1));
            __m128i lt1i = _mm_castps_si128(lt1);
            v_arg = _mm_or_si128(_mm_and_si128(lt1i, _mm_set1_epi32(i)), _mm_andnot_si128(lt1i, v_arg));
        }
        const bool fast_unit = (alpha == 1.0f) && (deg >= 2) &&
            (_mm_movemask_ps(_mm_cmple_ps(v_min2, v_hi)) == 0xf);
        if (fast_unit) {
            const __m128 v_sbit = _mm_and_ps(v_sign, v_signmask);
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 4;
                const size_t eoff = cp * 4;
                __m128 msg = _mm_loadu_ps(rv + static_cast<size_t>(i) * 4);
                __m128 lt0 = _mm_cmplt_ps(msg, v_zero);
                __m128 sbit = _mm_xor_ps(v_sbit, _mm_and_ps(lt0, v_signmask));
                __m128 eq = _mm_castsi128_ps(_mm_cmpeq_epi32(v_arg, _mm_set1_epi32(i)));
                __m128 mag = _mm_or_ps(_mm_and_ps(eq, v_min2), _mm_andnot_ps(eq, v_min1));
                __m128 raw = _mm_or_ps(mag, sbit);
                __m128 old_c = _mm_loadu_ps(c2v + eoff);
                __m128 p_old = _mm_loadu_ps(post + voff);
                _mm_storeu_ps(post + voff, _mm_add_ps(p_old, _mm_sub_ps(raw, old_c)));
                _mm_storeu_ps(c2v + eoff, raw);
            }
        } else {
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 4;
                const size_t eoff = cp * 4;
                __m128 msg = _mm_loadu_ps(rv + static_cast<size_t>(i) * 4);
                __m128 lt0 = _mm_cmplt_ps(msg, v_zero);
                __m128 sg = _mm_xor_ps(v_sign, _mm_and_ps(lt0, v_signmask));
                __m128 eq = _mm_castsi128_ps(_mm_cmpeq_epi32(v_arg, _mm_set1_epi32(i)));
                __m128 mag = _mm_or_ps(_mm_and_ps(eq, v_min2), _mm_andnot_ps(eq, v_min1));
                __m128 raw = _mm_mul_ps(_mm_mul_ps(v_alpha, sg), mag);
                __m128 mhi = _mm_cmpgt_ps(raw, v_hi);
                raw = _mm_or_ps(_mm_and_ps(mhi, v_hi), _mm_andnot_ps(mhi, raw));
                __m128 mlo = _mm_cmplt_ps(raw, v_lo);
                raw = _mm_or_ps(_mm_and_ps(mlo, v_lo), _mm_andnot_ps(mlo, raw));
                __m128 old_c = _mm_loadu_ps(c2v + eoff);
                __m128 p_old = _mm_loadu_ps(post + voff);
                _mm_storeu_ps(post + voff, _mm_add_ps(p_old, _mm_sub_ps(raw, old_c)));
                _mm_storeu_ps(c2v + eoff, raw);
            }
        }
    }
}

inline void soa_bp_bottom_w4(int nv, const float *post, float *prev_post, float *sum_post,
                             const float *llrs, const size_t *v_ptr, const int *v_checks,
                             uint8_t *trial_syn_flat, int nc, const int *init_unsat,
                             float cap, uint32_t active_mask, uint32_t sum_mask,
                             std::vector<int> active_vars[4], double out_c[4], int out_unsat[4]) {
    const __m128 v_hi = _mm_set1_ps(cap), v_lo = _mm_set1_ps(-cap);
    const __m128 v_s24 = _mm_set1_ps(24.0f), v_sm24 = _mm_set1_ps(-24.0f);
    const __m128 v_zero = _mm_setzero_ps();
    alignas(16) int32_t am_arr[4], sm_arr[4];
    for (int w = 0; w < 4; ++w) {
        am_arr[w] = (active_mask & (1u << w)) ? -1 : 0;
        sm_arr[w] = (sum_mask & (1u << w)) ? -1 : 0;
        out_c[w] = 0.0;
        out_unsat[w] = init_unsat[w];
        active_vars[w].clear();
    }
    const __m128 v_am = _mm_castsi128_ps(_mm_load_si128(reinterpret_cast<const __m128i *>(am_arr)));
    const __m128 v_sm = _mm_castsi128_ps(_mm_load_si128(reinterpret_cast<const __m128i *>(sm_arr)));
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 4;
        const __m128 raw_p = _mm_loadu_ps(post + off);
        __m128 pv = raw_p;
        __m128 mhi = _mm_cmpgt_ps(pv, v_hi);
        pv = _mm_or_ps(_mm_and_ps(mhi, v_hi), _mm_andnot_ps(mhi, pv));
        __m128 mlo = _mm_cmplt_ps(pv, v_lo);
        pv = _mm_or_ps(_mm_and_ps(mlo, v_lo), _mm_andnot_ps(mlo, pv));
        const __m128 old_pp = _mm_loadu_ps(prev_post + off);
        _mm_storeu_ps(prev_post + off, _mm_or_ps(_mm_and_ps(v_am, pv), _mm_andnot_ps(v_am, old_pp)));
        if (sum_mask) {
            __m128 sv = raw_p;
            __m128 shi = _mm_cmpgt_ps(sv, v_s24);
            sv = _mm_or_ps(_mm_and_ps(shi, v_s24), _mm_andnot_ps(shi, sv));
            __m128 slo = _mm_cmplt_ps(sv, v_sm24);
            sv = _mm_or_ps(_mm_and_ps(slo, v_sm24), _mm_andnot_ps(slo, sv));
            const __m128 cur_s = _mm_loadu_ps(sum_post + off);
            const __m128 sum_new = _mm_add_ps(cur_s, sv);
            _mm_storeu_ps(sum_post + off, _mm_or_ps(_mm_and_ps(v_sm, sum_new), _mm_andnot_ps(v_sm, cur_s)));
        }
        uint32_t m = static_cast<uint32_t>(_mm_movemask_ps(_mm_cmplt_ps(raw_p, v_zero))) & active_mask;
        if (__builtin_expect(m != 0, 0)) {
            const size_t ebeg = v_ptr[v], eend = v_ptr[v + 1];
            while (m) {
                const int w = __builtin_ctz(m);
                m &= m - 1;
                active_vars[w].push_back(v);
                out_c[w] += llrs[off + static_cast<size_t>(w)];
                uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
                int cu = out_unsat[w];
                for (size_t e = ebeg; e < eend; ++e) {
                    const int c = v_checks[e];
                    ts[c] ^= 1;
                    cu += ts[c] ? 1 : -1;
                }
                out_unsat[w] = cu;
            }
        }
    }
    for (int w = 0; w < 4; ++w) {
        if (!(active_mask & (1u << w))) continue;
        uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
        for (int v : active_vars[w]) {
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) ts[v_checks[e]] ^= 1;
        }
    }
}

// ---------- AVX2 Target Region (Single-Shot v2 + W=8 SoA) ----------
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to=function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif

inline float avx2_hmin8(__m256 x) {
    __m128 y = _mm_min_ps(_mm256_castps256_ps128(x), _mm256_extractf128_ps(x, 1));
    y = _mm_min_ps(y, _mm_movehl_ps(y, y));
    y = _mm_min_ss(y, _mm_shuffle_ps(y, y, _MM_SHUFFLE(1, 1, 1, 1)));
    return _mm_cvtss_f32(y);
}

inline void bp_var_top_avx2(int nv, const float *gammas, const float *llrs,
                            const float *prev_post, float *prev_lam, float *post, float cap) {
    const __m256 v_one = _mm256_set1_ps(1.0f);
    const __m256 v_hi = _mm256_set1_ps(cap), v_lo = _mm256_set1_ps(-cap);
    int v = 0;
    for (; v + 8 <= nv; v += 8) {
        const __m256 g = _mm256_loadu_ps(gammas + v);
        __m256 pv = _mm256_loadu_ps(prev_post + v);
        pv = _mm256_blendv_ps(pv, v_hi, _mm256_cmp_ps(pv, v_hi, _CMP_GT_OQ));
        pv = _mm256_blendv_ps(pv, v_lo, _mm256_cmp_ps(pv, v_lo, _CMP_LT_OQ));
        const __m256 llr = _mm256_loadu_ps(llrs + v);
        __m256 lam = _mm256_add_ps(_mm256_mul_ps(_mm256_sub_ps(v_one, g), llr), _mm256_mul_ps(g, pv));
        lam = _mm256_blendv_ps(lam, v_hi, _mm256_cmp_ps(lam, v_hi, _CMP_GT_OQ));
        lam = _mm256_blendv_ps(lam, v_lo, _mm256_cmp_ps(lam, v_lo, _CMP_LT_OQ));
        const __m256 pl = _mm256_loadu_ps(prev_lam + v);
        const __m256 p = _mm256_loadu_ps(post + v);
        _mm256_storeu_ps(post + v, _mm256_add_ps(p, _mm256_sub_ps(lam, pl)));
        _mm256_storeu_ps(prev_lam + v, lam);
    }
    for (; v < nv; ++v) {
        const float g = gammas[v];
        float pv = prev_post[v];
        if (pv > cap) pv = cap;
        else if (pv < -cap) pv = -cap;
        float lam = (1.0f - g) * llrs[v] + g * pv;
        if (lam > cap) lam = cap;
        else if (lam < -cap) lam = -cap;
        post[v] += (lam - prev_lam[v]);
        prev_lam[v] = lam;
    }
}

// EQ-3a v2: eliminates Pass-2 double gather (caches incoming[deg]), avoids Zen-3
// microcoded vpgatherdps via direct scalar-pack loads, removes 15-cycle stack
// store-forwarding stall via vextractps direct memory stores, hoists NaN/Inf and
// sign-parity checks to once per check row, and uses unit-alpha sign-OR fast path.
inline void check_sweep_single_avx2(int nc, const size_t *ptr, const int *vars,
                                    const uint8_t *syn, float *post, float *c2v,
                                    float *rv, float *row_in, float alpha, float cap) {
    if (!std::isfinite(alpha) || !std::isfinite(cap) || cap < 0.0f) {
        check_sweep_single_scalar(nc, ptr, vars, syn, post, c2v, rv, alpha, cap);
        return;
    }
    const __m256 high = _mm256_set1_ps(cap), low = _mm256_set1_ps(-cap);
    const __m256 zero = _mm256_setzero_ps();
    const __m256 signmask = _mm256_set1_ps(-0.0f);
    const __m256 maxfinite = _mm256_set1_ps(std::numeric_limits<float>::max());
    const __m256 v_alpha = _mm256_set1_ps(alpha);
    const __m256i bit_ids = _mm256_setr_epi32(1, 2, 4, 8, 16, 32, 64, 128);
    const bool fast_unit = (alpha == 1.0f);
    uint64_t row_groups = 0;
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        if (end - beg > static_cast<size_t>(std::numeric_limits<int>::max())) {
            check_sweep_single_scalar(1, ptr + c, vars, syn + c, post, c2v, rv, alpha, cap);
            continue;
        }
        const int deg = static_cast<int>(end - beg);
        if (deg < 8) {
            check_sweep_single_scalar(1, ptr + c, vars, syn + c, post, c2v, rv, alpha, cap);
            continue;
        }
        int sign_tot = syn[c] ? -1 : 1;
        int i = 0;
        __m256 lane_min1 = _mm256_set1_ps(1e30f), lane_min2 = lane_min1;
        __m256 bad_acc = zero;
        __m256 neg_xor = zero;
        for (; i + 8 <= deg; i += 8) {
            const size_t off = beg + static_cast<size_t>(i);
            const int *vp = vars + off;
            const __m256 incoming = _mm256_set_ps(
                post[vp[7]], post[vp[6]], post[vp[5]], post[vp[4]],
                post[vp[3]], post[vp[2]], post[vp[1]], post[vp[0]]);
            _mm256_storeu_ps(row_in + i, incoming);
            __m256 msg = _mm256_sub_ps(incoming, _mm256_loadu_ps(c2v + off));
            const __m256 absmsg = _mm256_andnot_ps(signmask, msg);
            bad_acc = _mm256_or_ps(bad_acc, _mm256_cmp_ps(absmsg, maxfinite, _CMP_NLE_UQ));
            msg = _mm256_blendv_ps(msg, high, _mm256_cmp_ps(msg, high, _CMP_GT_OQ));
            msg = _mm256_blendv_ps(msg, low, _mm256_cmp_ps(msg, low, _CMP_LT_OQ));
            _mm256_storeu_ps(rv + i, msg);
            const __m256 magnitude = _mm256_andnot_ps(signmask, msg);
            lane_min2 = _mm256_min_ps(lane_min2, _mm256_max_ps(lane_min1, magnitude));
            lane_min1 = _mm256_min_ps(lane_min1, magnitude);
            neg_xor = _mm256_xor_ps(neg_xor, _mm256_cmp_ps(msg, zero, _CMP_LT_OQ));
        }
        bool finite = (_mm256_testz_si256(_mm256_castps_si256(bad_acc), _mm256_castps_si256(bad_acc)) != 0);
        if (finite) {
            if (__builtin_parity(static_cast<unsigned>(_mm256_movemask_ps(neg_xor)))) sign_tot = -sign_tot;
            for (; i < deg; ++i) {
                const size_t off = beg + static_cast<size_t>(i);
                const float inc = post[vars[off]];
                row_in[i] = inc;
                float msg = inc - c2v[off];
                if (!std::isfinite(msg)) { finite = false; break; }
                if (msg > cap) msg = cap;
                else if (msg < -cap) msg = -cap;
                rv[i] = msg;
                if (msg < 0.0f) sign_tot = -sign_tot;
            }
        }
        if (!finite) {
            check_sweep_single_scalar(1, ptr + c, vars, syn + c, post, c2v, rv, alpha, cap);
            continue;
        }
        row_groups += static_cast<uint64_t>(deg >> 3);
        if (c + 1 < nc) {
            const size_t nbeg = ptr[c + 1], nend = ptr[c + 2];
            for (size_t pk = nbeg; pk < nend; ++pk) {
                _mm_prefetch(reinterpret_cast<const char *>(post + vars[pk]), _MM_HINT_T0);
            }
        }
        float min1 = avx2_hmin8(lane_min1);
        const unsigned winners = static_cast<unsigned>(_mm256_movemask_ps(
            _mm256_cmp_ps(lane_min1, _mm256_set1_ps(min1), _CMP_EQ_OQ)));
        const unsigned selected = 1u << __builtin_ctz(winners);
        const __m256 lane_mask = _mm256_castsi256_ps(
            _mm256_cmpeq_epi32(bit_ids, _mm256_set1_epi32(static_cast<int>(selected))));
        float min2 = avx2_hmin8(_mm256_blendv_ps(lane_min1, lane_min2, lane_mask));
        for (int k = (deg / 8) * 8; k < deg; ++k) {
            const float a = std::fabs(rv[k]);
            if (a < min1) { min2 = min1; min1 = a; }
            else if (a < min2) min2 = a;
        }
        const __m256 v_min1 = _mm256_set1_ps(min1), v_min2 = _mm256_set1_ps(min2);
        const __m256 v_sp = _mm256_set1_ps(static_cast<float>(sign_tot));
        const __m256 v_sn = _mm256_set1_ps(static_cast<float>(-sign_tot));
        const __m256 v_sbit = _mm256_and_ps(v_sp, signmask);
        auto store4_direct = [](float *dst, const int *idx, __m128 v) {
            int32_t b0 = _mm_extract_ps(v, 0);
            int32_t b1 = _mm_extract_ps(v, 1);
            int32_t b2 = _mm_extract_ps(v, 2);
            int32_t b3 = _mm_extract_ps(v, 3);
            std::memcpy(&dst[idx[0]], &b0, 4);
            std::memcpy(&dst[idx[1]], &b1, 4);
            std::memcpy(&dst[idx[2]], &b2, 4);
            std::memcpy(&dst[idx[3]], &b3, 4);
        };
        i = 0;
        for (; i + 8 <= deg; i += 8) {
            const size_t off = beg + static_cast<size_t>(i);
            const __m256 vmsg = _mm256_loadu_ps(rv + i);
            const __m256 lt = _mm256_cmp_ps(vmsg, zero, _CMP_LT_OQ);
            const __m256 abs_vmsg = _mm256_andnot_ps(signmask, vmsg);
            const __m256 eq = _mm256_cmp_ps(abs_vmsg, v_min1, _CMP_EQ_OQ);
            const __m256 mag = _mm256_blendv_ps(v_min1, v_min2, eq);
            __m256 raw;
            if (fast_unit) {
                raw = _mm256_or_ps(mag, _mm256_xor_ps(v_sbit, _mm256_and_ps(lt, signmask)));
            } else {
                const __m256 sg = _mm256_blendv_ps(v_sp, v_sn, lt);
                raw = _mm256_mul_ps(_mm256_mul_ps(v_alpha, sg), mag);
                raw = _mm256_blendv_ps(raw, high, _mm256_cmp_ps(raw, high, _CMP_GT_OQ));
                raw = _mm256_blendv_ps(raw, low, _mm256_cmp_ps(raw, low, _CMP_LT_OQ));
            }
            const __m256 old = _mm256_loadu_ps(c2v + off);
            const __m256 prior = _mm256_loadu_ps(row_in + i);
            const __m256 updated = _mm256_add_ps(prior, _mm256_sub_ps(raw, old));
            _mm256_storeu_ps(c2v + off, raw);
            const int *vp = vars + off;
            store4_direct(post, vp, _mm256_castps256_ps128(updated));
            store4_direct(post, vp + 4, _mm256_extractf128_ps(updated, 1));
        }
        for (; i < deg; ++i) {
            const size_t off = beg + static_cast<size_t>(i);
            const int v = vars[off], s = rv[i] < 0.0f ? -sign_tot : sign_tot;
            const float mag = std::fabs(rv[i]) == min1 ? min2 : min1;
            float raw = alpha * static_cast<float>(s) * mag;
            if (raw > cap) raw = cap;
            else if (raw < -cap) raw = -cap;
            const float old = c2v[off];
            post[v] = row_in[i] + (raw - old);
            c2v[off] = raw;
        }
    }
    simd_groups += row_groups;
}

inline bool bp_bottom_and_eval_avx2(int nv, const float *post, float *prev_post,
                                    float *sum_post, const float *llrs,
                                    const size_t *v_ptr, const int *v_checks,
                                    uint8_t *trial_syn, int init_unsat,
                                    float cap, bool do_sum,
                                    std::vector<int> &active_vars,
                                    double &out_c, int &out_unsat, int &out_wt) {
    const __m256 v_hi = _mm256_set1_ps(cap), v_lo = _mm256_set1_ps(-cap);
    const __m256 v_s24 = _mm256_set1_ps(24.0f), v_sm24 = _mm256_set1_ps(-24.0f);
    const __m256 v_zero = _mm256_setzero_ps();
    out_c = 0.0;
    int cur_unsat = init_unsat;
    active_vars.clear();
    int v = 0;
    for (; v + 8 <= nv; v += 8) {
        const __m256 raw_p = _mm256_loadu_ps(post + v);
        __m256 pv = _mm256_blendv_ps(raw_p, v_hi, _mm256_cmp_ps(raw_p, v_hi, _CMP_GT_OQ));
        pv = _mm256_blendv_ps(pv, v_lo, _mm256_cmp_ps(pv, v_lo, _CMP_LT_OQ));
        _mm256_storeu_ps(prev_post + v, pv);
        if (do_sum) {
            __m256 sv = _mm256_blendv_ps(raw_p, v_s24, _mm256_cmp_ps(raw_p, v_s24, _CMP_GT_OQ));
            sv = _mm256_blendv_ps(sv, v_sm24, _mm256_cmp_ps(sv, v_sm24, _CMP_LT_OQ));
            _mm256_storeu_ps(sum_post + v, _mm256_add_ps(_mm256_loadu_ps(sum_post + v), sv));
        }
        unsigned mask = static_cast<unsigned>(_mm256_movemask_ps(_mm256_cmp_ps(raw_p, v_zero, _CMP_LT_OQ)));
        if (__builtin_expect(mask != 0, 0)) {
            while (mask) {
                const int bit = __builtin_ctz(mask);
                mask &= mask - 1;
                const int idx = v + bit;
                active_vars.push_back(idx);
                out_c += llrs[idx];
                for (size_t e = v_ptr[idx]; e < v_ptr[idx + 1]; ++e) {
                    const int c = v_checks[e];
                    trial_syn[c] ^= 1;
                    cur_unsat += trial_syn[c] ? 1 : -1;
                }
            }
        }
    }
    for (; v < nv; ++v) {
        const float raw_p = post[v];
        float pv = raw_p;
        if (pv > cap) pv = cap;
        else if (pv < -cap) pv = -cap;
        prev_post[v] = pv;
        if (do_sum) {
            float sv = raw_p;
            if (sv > 24.0f) sv = 24.0f;
            else if (sv < -24.0f) sv = -24.0f;
            sum_post[v] += sv;
        }
        if (raw_p < 0.0f) {
            active_vars.push_back(v);
            out_c += llrs[v];
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) {
                const int c = v_checks[e];
                trial_syn[c] ^= 1;
                cur_unsat += trial_syn[c] ? 1 : -1;
            }
        }
    }
    for (int idx : active_vars) {
        for (size_t e = v_ptr[idx]; e < v_ptr[idx + 1]; ++e) trial_syn[v_checks[e]] ^= 1;
    }
    out_unsat = cur_unsat;
    out_wt = static_cast<int>(active_vars.size());
    return cur_unsat == 0;
}

// ---------- AVX2 W=8 SoA ----------
inline void soa_bp_var_top_w8(int nv, const float *gammas, const float *llrs,
                              const float *prev_post, float *prev_lam, float *post, float cap) {
    const __m256 v_one = _mm256_set1_ps(1.0f);
    const __m256 v_hi = _mm256_set1_ps(cap), v_lo = _mm256_set1_ps(-cap);
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 8;
        const __m256 g = _mm256_loadu_ps(gammas + off);
        __m256 pv = _mm256_loadu_ps(prev_post + off);
        pv = _mm256_blendv_ps(pv, v_hi, _mm256_cmp_ps(pv, v_hi, _CMP_GT_OQ));
        pv = _mm256_blendv_ps(pv, v_lo, _mm256_cmp_ps(pv, v_lo, _CMP_LT_OQ));
        const __m256 llr = _mm256_loadu_ps(llrs + off);
        __m256 lam = _mm256_add_ps(_mm256_mul_ps(_mm256_sub_ps(v_one, g), llr), _mm256_mul_ps(g, pv));
        lam = _mm256_blendv_ps(lam, v_hi, _mm256_cmp_ps(lam, v_hi, _CMP_GT_OQ));
        lam = _mm256_blendv_ps(lam, v_lo, _mm256_cmp_ps(lam, v_lo, _CMP_LT_OQ));
        const __m256 pl = _mm256_loadu_ps(prev_lam + off);
        const __m256 p = _mm256_loadu_ps(post + off);
        _mm256_storeu_ps(post + off, _mm256_add_ps(p, _mm256_sub_ps(lam, pl)));
        _mm256_storeu_ps(prev_lam + off, lam);
    }
}

inline void soa_check_sweep_w8(int nc, const size_t *ptr, const int *vars,
                               const float *syn_sign, float *post, float *c2v,
                               float *rv, float alpha, float cap) {
    const __m256 v_hi = _mm256_set1_ps(cap), v_lo = _mm256_set1_ps(-cap);
    const __m256 v_zero = _mm256_setzero_ps();
    const __m256 v_signmask = _mm256_set1_ps(-0.0f);
    const __m256 v_alpha = _mm256_set1_ps(alpha);
    const __m256 v_inf = _mm256_set1_ps(1e30f);
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        const int deg = static_cast<int>(end - beg);
        __m256 v_sign = _mm256_loadu_ps(syn_sign + static_cast<size_t>(c) * 8);
        __m256 v_min1 = v_inf, v_min2 = v_inf;
        __m256i v_arg = _mm256_set1_epi32(-1);
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const size_t voff = static_cast<size_t>(vars[cp]) * 8;
            const size_t eoff = cp * 8;
            __m256 msg = _mm256_sub_ps(_mm256_loadu_ps(post + voff), _mm256_loadu_ps(c2v + eoff));
            msg = _mm256_blendv_ps(msg, v_hi, _mm256_cmp_ps(msg, v_hi, _CMP_GT_OQ));
            msg = _mm256_blendv_ps(msg, v_lo, _mm256_cmp_ps(msg, v_lo, _CMP_LT_OQ));
            _mm256_storeu_ps(rv + static_cast<size_t>(i) * 8, msg);
            __m256 lt0 = _mm256_cmp_ps(msg, v_zero, _CMP_LT_OQ);
            v_sign = _mm256_xor_ps(v_sign, _mm256_and_ps(lt0, v_signmask));
            __m256 am = _mm256_andnot_ps(v_signmask, msg);
            __m256 lt1 = _mm256_cmp_ps(am, v_min1, _CMP_LT_OQ);
            __m256 lt2 = _mm256_andnot_ps(lt1, _mm256_cmp_ps(am, v_min2, _CMP_LT_OQ));
            v_min2 = _mm256_blendv_ps(v_min2, v_min1, lt1);
            v_min2 = _mm256_blendv_ps(v_min2, am, lt2);
            v_min1 = _mm256_blendv_ps(v_min1, am, lt1);
            v_arg = _mm256_blendv_epi8(v_arg, _mm256_set1_epi32(i), _mm256_castps_si256(lt1));
        }
        const bool fast_unit = (alpha == 1.0f) && (deg >= 2) &&
            (_mm256_movemask_ps(_mm256_cmp_ps(v_min2, v_hi, _CMP_LE_OQ)) == 0xff);
        if (fast_unit) {
            const __m256 v_sbit = _mm256_and_ps(v_sign, v_signmask);
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 8;
                const size_t eoff = cp * 8;
                __m256 msg = _mm256_loadu_ps(rv + static_cast<size_t>(i) * 8);
                __m256 lt0 = _mm256_cmp_ps(msg, v_zero, _CMP_LT_OQ);
                __m256 sbit = _mm256_xor_ps(v_sbit, _mm256_and_ps(lt0, v_signmask));
                __m256 eq = _mm256_castsi256_ps(_mm256_cmpeq_epi32(v_arg, _mm256_set1_epi32(i)));
                __m256 mag = _mm256_blendv_ps(v_min1, v_min2, eq);
                __m256 raw = _mm256_or_ps(mag, sbit);
                __m256 old_c = _mm256_loadu_ps(c2v + eoff);
                __m256 p_old = _mm256_loadu_ps(post + voff);
                _mm256_storeu_ps(post + voff, _mm256_add_ps(p_old, _mm256_sub_ps(raw, old_c)));
                _mm256_storeu_ps(c2v + eoff, raw);
            }
        } else {
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 8;
                const size_t eoff = cp * 8;
                __m256 msg = _mm256_loadu_ps(rv + static_cast<size_t>(i) * 8);
                __m256 lt0 = _mm256_cmp_ps(msg, v_zero, _CMP_LT_OQ);
                __m256 sg = _mm256_xor_ps(v_sign, _mm256_and_ps(lt0, v_signmask));
                __m256 eq = _mm256_castsi256_ps(_mm256_cmpeq_epi32(v_arg, _mm256_set1_epi32(i)));
                __m256 mag = _mm256_blendv_ps(v_min1, v_min2, eq);
                __m256 raw = _mm256_mul_ps(_mm256_mul_ps(v_alpha, sg), mag);
                raw = _mm256_blendv_ps(raw, v_hi, _mm256_cmp_ps(raw, v_hi, _CMP_GT_OQ));
                raw = _mm256_blendv_ps(raw, v_lo, _mm256_cmp_ps(raw, v_lo, _CMP_LT_OQ));
                __m256 old_c = _mm256_loadu_ps(c2v + eoff);
                __m256 p_old = _mm256_loadu_ps(post + voff);
                _mm256_storeu_ps(post + voff, _mm256_add_ps(p_old, _mm256_sub_ps(raw, old_c)));
                _mm256_storeu_ps(c2v + eoff, raw);
            }
        }
    }
}

inline void soa_bp_bottom_w8(int nv, const float *post, float *prev_post, float *sum_post,
                             const float *llrs, const size_t *v_ptr, const int *v_checks,
                             uint8_t *trial_syn_flat, int nc, const int *init_unsat,
                             float cap, uint32_t active_mask, uint32_t sum_mask,
                             std::vector<int> active_vars[8], double out_c[8], int out_unsat[8]) {
    const __m256 v_hi = _mm256_set1_ps(cap), v_lo = _mm256_set1_ps(-cap);
    const __m256 v_s24 = _mm256_set1_ps(24.0f), v_sm24 = _mm256_set1_ps(-24.0f);
    const __m256 v_zero = _mm256_setzero_ps();
    alignas(32) int32_t am_arr[8], sm_arr[8];
    for (int w = 0; w < 8; ++w) {
        am_arr[w] = (active_mask & (1u << w)) ? -1 : 0;
        sm_arr[w] = (sum_mask & (1u << w)) ? -1 : 0;
        out_c[w] = 0.0;
        out_unsat[w] = init_unsat[w];
        active_vars[w].clear();
    }
    const __m256 v_am = _mm256_castsi256_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(am_arr)));
    const __m256 v_sm = _mm256_castsi256_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(sm_arr)));
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 8;
        const __m256 raw_p = _mm256_loadu_ps(post + off);
        __m256 pv = _mm256_blendv_ps(raw_p, v_hi, _mm256_cmp_ps(raw_p, v_hi, _CMP_GT_OQ));
        pv = _mm256_blendv_ps(pv, v_lo, _mm256_cmp_ps(pv, v_lo, _CMP_LT_OQ));
        const __m256 old_pp = _mm256_loadu_ps(prev_post + off);
        _mm256_storeu_ps(prev_post + off, _mm256_blendv_ps(old_pp, pv, v_am));
        if (sum_mask) {
            __m256 sv = _mm256_blendv_ps(raw_p, v_s24, _mm256_cmp_ps(raw_p, v_s24, _CMP_GT_OQ));
            sv = _mm256_blendv_ps(sv, v_sm24, _mm256_cmp_ps(sv, v_sm24, _CMP_LT_OQ));
            const __m256 cur_s = _mm256_loadu_ps(sum_post + off);
            _mm256_storeu_ps(sum_post + off, _mm256_blendv_ps(cur_s, _mm256_add_ps(cur_s, sv), v_sm));
        }
        uint32_t m = static_cast<uint32_t>(_mm256_movemask_ps(_mm256_cmp_ps(raw_p, v_zero, _CMP_LT_OQ))) & active_mask;
        if (__builtin_expect(m != 0, 0)) {
            const size_t ebeg = v_ptr[v], eend = v_ptr[v + 1];
            while (m) {
                const int w = __builtin_ctz(m);
                m &= m - 1;
                active_vars[w].push_back(v);
                out_c[w] += llrs[off + static_cast<size_t>(w)];
                uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
                int cu = out_unsat[w];
                for (size_t e = ebeg; e < eend; ++e) {
                    const int c = v_checks[e];
                    ts[c] ^= 1;
                    cu += ts[c] ? 1 : -1;
                }
                out_unsat[w] = cu;
            }
        }
    }
    for (int w = 0; w < 8; ++w) {
        if (!(active_mask & (1u << w))) continue;
        uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
        for (int v : active_vars[w]) {
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) ts[v_checks[e]] ^= 1;
        }
    }
}

#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif

// ---------- AVX-512F Target Region (W=16 SoA + Single-Shot AVX-512) ----------
#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx512f"))), apply_to=function)
#else
#pragma GCC push_options
#pragma GCC target("avx512f")
#endif

inline void soa_bp_var_top_w16(int nv, const float *gammas, const float *llrs,
                               const float *prev_post, float *prev_lam, float *post, float cap) {
    const __m512 v_one = _mm512_set1_ps(1.0f);
    const __m512 v_hi = _mm512_set1_ps(cap), v_lo = _mm512_set1_ps(-cap);
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 16;
        const __m512 g = _mm512_loadu_ps(gammas + off);
        __m512 pv = _mm512_loadu_ps(prev_post + off);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_hi, _CMP_GT_OQ), v_hi);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_lo, _CMP_LT_OQ), v_lo);
        const __m512 llr = _mm512_loadu_ps(llrs + off);
        __m512 lam = _mm512_add_ps(_mm512_mul_ps(_mm512_sub_ps(v_one, g), llr), _mm512_mul_ps(g, pv));
        lam = _mm512_mask_mov_ps(lam, _mm512_cmp_ps_mask(lam, v_hi, _CMP_GT_OQ), v_hi);
        lam = _mm512_mask_mov_ps(lam, _mm512_cmp_ps_mask(lam, v_lo, _CMP_LT_OQ), v_lo);
        const __m512 pl = _mm512_loadu_ps(prev_lam + off);
        const __m512 p = _mm512_loadu_ps(post + off);
        _mm512_storeu_ps(post + off, _mm512_add_ps(p, _mm512_sub_ps(lam, pl)));
        _mm512_storeu_ps(prev_lam + off, lam);
    }
}

inline void soa_check_sweep_w16(int nc, const size_t *ptr, const int *vars,
                                const float *syn_sign, float *post, float *c2v,
                                float *rv, float alpha, float cap) {
    const __m512 v_hi = _mm512_set1_ps(cap), v_lo = _mm512_set1_ps(-cap);
    const __m512 v_zero = _mm512_setzero_ps();
    const __m512i v_signbits = _mm512_set1_epi32(static_cast<int>(0x80000000u));
    const __m512i v_absmask = _mm512_set1_epi32(0x7fffffff);
    const __m512 v_alpha = _mm512_set1_ps(alpha);
    const __m512 v_inf = _mm512_set1_ps(1e30f);
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        const int deg = static_cast<int>(end - beg);
        __m512i v_sign = _mm512_castps_si512(_mm512_loadu_ps(syn_sign + static_cast<size_t>(c) * 16));
        __m512 v_min1 = v_inf, v_min2 = v_inf;
        __m512i v_arg = _mm512_set1_epi32(-1);
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const size_t voff = static_cast<size_t>(vars[cp]) * 16;
            const size_t eoff = cp * 16;
            __m512 msg = _mm512_sub_ps(_mm512_loadu_ps(post + voff), _mm512_loadu_ps(c2v + eoff));
            msg = _mm512_mask_mov_ps(msg, _mm512_cmp_ps_mask(msg, v_hi, _CMP_GT_OQ), v_hi);
            msg = _mm512_mask_mov_ps(msg, _mm512_cmp_ps_mask(msg, v_lo, _CMP_LT_OQ), v_lo);
            _mm512_storeu_ps(rv + static_cast<size_t>(i) * 16, msg);
            const __mmask16 lt0 = _mm512_cmp_ps_mask(msg, v_zero, _CMP_LT_OQ);
            v_sign = _mm512_mask_xor_epi32(v_sign, lt0, v_sign, v_signbits);
            const __m512 am = _mm512_castsi512_ps(_mm512_and_si512(_mm512_castps_si512(msg), v_absmask));
            const __mmask16 lt1 = _mm512_cmp_ps_mask(am, v_min1, _CMP_LT_OQ);
            const __mmask16 lt2 = static_cast<__mmask16>(_mm512_cmp_ps_mask(am, v_min2, _CMP_LT_OQ) & (~lt1));
            v_min2 = _mm512_mask_mov_ps(v_min2, lt1, v_min1);
            v_min2 = _mm512_mask_mov_ps(v_min2, lt2, am);
            v_min1 = _mm512_mask_mov_ps(v_min1, lt1, am);
            v_arg = _mm512_mask_mov_epi32(v_arg, lt1, _mm512_set1_epi32(i));
        }
        const bool fast_unit = (alpha == 1.0f) && (deg >= 2) &&
            (_mm512_cmp_ps_mask(v_min2, v_hi, _CMP_LE_OQ) == 0xffff);
        if (fast_unit) {
            const __m512i v_sbit = _mm512_and_si512(v_sign, v_signbits);
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 16;
                const size_t eoff = cp * 16;
                const __m512 msg = _mm512_loadu_ps(rv + static_cast<size_t>(i) * 16);
                const __mmask16 lt0 = _mm512_cmp_ps_mask(msg, v_zero, _CMP_LT_OQ);
                const __m512i sbit = _mm512_mask_xor_epi32(v_sbit, lt0, v_sbit, v_signbits);
                const __mmask16 eq = _mm512_cmpeq_epi32_mask(v_arg, _mm512_set1_epi32(i));
                const __m512 mag = _mm512_mask_mov_ps(v_min1, eq, v_min2);
                const __m512 raw = _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(mag), sbit));
                const __m512 old_c = _mm512_loadu_ps(c2v + eoff);
                const __m512 p_old = _mm512_loadu_ps(post + voff);
                _mm512_storeu_ps(post + voff, _mm512_add_ps(p_old, _mm512_sub_ps(raw, old_c)));
                _mm512_storeu_ps(c2v + eoff, raw);
            }
        } else {
            for (int i = 0; i < deg; ++i) {
                const size_t cp = beg + static_cast<size_t>(i);
                const size_t voff = static_cast<size_t>(vars[cp]) * 16;
                const size_t eoff = cp * 16;
                const __m512 msg = _mm512_loadu_ps(rv + static_cast<size_t>(i) * 16);
                const __mmask16 lt0 = _mm512_cmp_ps_mask(msg, v_zero, _CMP_LT_OQ);
                const __m512 sg = _mm512_castsi512_ps(_mm512_mask_xor_epi32(v_sign, lt0, v_sign, v_signbits));
                const __mmask16 eq = _mm512_cmpeq_epi32_mask(v_arg, _mm512_set1_epi32(i));
                const __m512 mag = _mm512_mask_mov_ps(v_min1, eq, v_min2);
                __m512 raw = _mm512_mul_ps(_mm512_mul_ps(v_alpha, sg), mag);
                raw = _mm512_mask_mov_ps(raw, _mm512_cmp_ps_mask(raw, v_hi, _CMP_GT_OQ), v_hi);
                raw = _mm512_mask_mov_ps(raw, _mm512_cmp_ps_mask(raw, v_lo, _CMP_LT_OQ), v_lo);
                const __m512 old_c = _mm512_loadu_ps(c2v + eoff);
                const __m512 p_old = _mm512_loadu_ps(post + voff);
                _mm512_storeu_ps(post + voff, _mm512_add_ps(p_old, _mm512_sub_ps(raw, old_c)));
                _mm512_storeu_ps(c2v + eoff, raw);
            }
        }
    }
}

inline void soa_bp_bottom_w16(int nv, const float *post, float *prev_post, float *sum_post,
                              const float *llrs, const size_t *v_ptr, const int *v_checks,
                              uint8_t *trial_syn_flat, int nc, const int *init_unsat,
                              float cap, uint32_t active_mask, uint32_t sum_mask,
                              std::vector<int> active_vars[16], double out_c[16], int out_unsat[16]) {
    const __m512 v_hi = _mm512_set1_ps(cap), v_lo = _mm512_set1_ps(-cap);
    const __m512 v_s24 = _mm512_set1_ps(24.0f), v_sm24 = _mm512_set1_ps(-24.0f);
    const __m512 v_zero = _mm512_setzero_ps();
    const __mmask16 k_act = static_cast<__mmask16>(active_mask);
    const __mmask16 k_sum = static_cast<__mmask16>(sum_mask);
    for (int w = 0; w < 16; ++w) {
        out_c[w] = 0.0;
        out_unsat[w] = init_unsat[w];
        active_vars[w].clear();
    }
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 16;
        const __m512 raw_p = _mm512_loadu_ps(post + off);
        __m512 pv = _mm512_mask_mov_ps(raw_p, _mm512_cmp_ps_mask(raw_p, v_hi, _CMP_GT_OQ), v_hi);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_lo, _CMP_LT_OQ), v_lo);
        _mm512_mask_storeu_ps(prev_post + off, k_act, pv);
        if (sum_mask) {
            __m512 sv = _mm512_mask_mov_ps(raw_p, _mm512_cmp_ps_mask(raw_p, v_s24, _CMP_GT_OQ), v_s24);
            sv = _mm512_mask_mov_ps(sv, _mm512_cmp_ps_mask(sv, v_sm24, _CMP_LT_OQ), v_sm24);
            const __m512 cur_s = _mm512_loadu_ps(sum_post + off);
            _mm512_mask_storeu_ps(sum_post + off, k_sum, _mm512_add_ps(cur_s, sv));
        }
        uint32_t m = static_cast<uint32_t>(_mm512_cmp_ps_mask(raw_p, v_zero, _CMP_LT_OQ)) & active_mask;
        if (__builtin_expect(m != 0, 0)) {
            const size_t ebeg = v_ptr[v], eend = v_ptr[v + 1];
            while (m) {
                const int w = __builtin_ctz(m);
                m &= m - 1;
                active_vars[w].push_back(v);
                out_c[w] += llrs[off + static_cast<size_t>(w)];
                uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
                int cu = out_unsat[w];
                for (size_t e = ebeg; e < eend; ++e) {
                    const int c = v_checks[e];
                    ts[c] ^= 1;
                    cu += ts[c] ? 1 : -1;
                }
                out_unsat[w] = cu;
            }
        }
    }
    for (int w = 0; w < 16; ++w) {
        if (!(active_mask & (1u << w))) continue;
        uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
        for (int v : active_vars[w]) {
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) ts[v_checks[e]] ^= 1;
        }
    }
}

inline void bp_var_top_avx512(int nv, const float *gammas, const float *llrs,
                              const float *prev_post, float *prev_lam, float *post, float cap) {
    const __m512 v_one = _mm512_set1_ps(1.0f);
    const __m512 v_hi = _mm512_set1_ps(cap), v_lo = _mm512_set1_ps(-cap);
    int v = 0;
    for (; v + 16 <= nv; v += 16) {
        const __m512 g = _mm512_loadu_ps(gammas + v);
        __m512 pv = _mm512_loadu_ps(prev_post + v);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_hi, _CMP_GT_OQ), v_hi);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_lo, _CMP_LT_OQ), v_lo);
        const __m512 llr = _mm512_loadu_ps(llrs + v);
        __m512 lam = _mm512_add_ps(_mm512_mul_ps(_mm512_sub_ps(v_one, g), llr), _mm512_mul_ps(g, pv));
        lam = _mm512_mask_mov_ps(lam, _mm512_cmp_ps_mask(lam, v_hi, _CMP_GT_OQ), v_hi);
        lam = _mm512_mask_mov_ps(lam, _mm512_cmp_ps_mask(lam, v_lo, _CMP_LT_OQ), v_lo);
        const __m512 pl = _mm512_loadu_ps(prev_lam + v);
        const __m512 p = _mm512_loadu_ps(post + v);
        _mm512_storeu_ps(post + v, _mm512_add_ps(p, _mm512_sub_ps(lam, pl)));
        _mm512_storeu_ps(prev_lam + v, lam);
    }
    if (v < nv) {
        bp_var_top_scalar(nv - v, gammas + v, llrs + v, prev_post + v, prev_lam + v, post + v, cap);
    }
}

inline bool bp_bottom_and_eval_avx512(int nv, const float *post, float *prev_post,
                                      float *sum_post, const float *llrs,
                                      const size_t *v_ptr, const int *v_checks,
                                      uint8_t *trial_syn, int init_unsat,
                                      float cap, bool do_sum,
                                      std::vector<int> &active_vars,
                                      double &out_c, int &out_unsat, int &out_wt) {
    const __m512 v_hi = _mm512_set1_ps(cap), v_lo = _mm512_set1_ps(-cap);
    const __m512 v_s24 = _mm512_set1_ps(24.0f), v_sm24 = _mm512_set1_ps(-24.0f);
    const __m512 v_zero = _mm512_setzero_ps();
    out_c = 0.0;
    int cur_unsat = init_unsat;
    active_vars.clear();
    int v = 0;
    for (; v + 16 <= nv; v += 16) {
        const __m512 raw_p = _mm512_loadu_ps(post + v);
        __m512 pv = _mm512_mask_mov_ps(raw_p, _mm512_cmp_ps_mask(raw_p, v_hi, _CMP_GT_OQ), v_hi);
        pv = _mm512_mask_mov_ps(pv, _mm512_cmp_ps_mask(pv, v_lo, _CMP_LT_OQ), v_lo);
        _mm512_storeu_ps(prev_post + v, pv);
        if (do_sum) {
            __m512 sv = _mm512_mask_mov_ps(raw_p, _mm512_cmp_ps_mask(raw_p, v_s24, _CMP_GT_OQ), v_s24);
            sv = _mm512_mask_mov_ps(sv, _mm512_cmp_ps_mask(sv, v_sm24, _CMP_LT_OQ), v_sm24);
            _mm512_storeu_ps(sum_post + v, _mm512_add_ps(_mm512_loadu_ps(sum_post + v), sv));
        }
        unsigned mask = static_cast<unsigned>(_mm512_cmp_ps_mask(raw_p, v_zero, _CMP_LT_OQ));
        if (__builtin_expect(mask != 0, 0)) {
            while (mask) {
                const int bit = __builtin_ctz(mask);
                mask &= mask - 1;
                const int idx = v + bit;
                active_vars.push_back(idx);
                out_c += llrs[idx];
                for (size_t e = v_ptr[idx]; e < v_ptr[idx + 1]; ++e) {
                    const int c = v_checks[e];
                    trial_syn[c] ^= 1;
                    cur_unsat += trial_syn[c] ? 1 : -1;
                }
            }
        }
    }
    for (; v < nv; ++v) {
        const float raw_p = post[v];
        float pv = raw_p;
        if (pv > cap) pv = cap;
        else if (pv < -cap) pv = -cap;
        prev_post[v] = pv;
        if (do_sum) {
            float sv = raw_p;
            if (sv > 24.0f) sv = 24.0f;
            else if (sv < -24.0f) sv = -24.0f;
            sum_post[v] += sv;
        }
        if (raw_p < 0.0f) {
            active_vars.push_back(v);
            out_c += llrs[v];
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) {
                const int c = v_checks[e];
                trial_syn[c] ^= 1;
                cur_unsat += trial_syn[c] ? 1 : -1;
            }
        }
    }
    for (int idx : active_vars) {
        for (size_t e = v_ptr[idx]; e < v_ptr[idx + 1]; ++e) trial_syn[v_checks[e]] ^= 1;
    }
    out_unsat = cur_unsat;
    out_wt = static_cast<int>(active_vars.size());
    return cur_unsat == 0;
}

inline void check_sweep_single_avx512(int nc, const size_t *ptr, const int *vars,
                                      const uint8_t *syn, float *post, float *c2v,
                                      float *rv, float *row_in, float alpha, float cap) {
    if (!std::isfinite(alpha) || !std::isfinite(cap) || cap < 0.0f) {
        check_sweep_single_scalar(nc, ptr, vars, syn, post, c2v, rv, alpha, cap);
        return;
    }
    const __m512 high = _mm512_set1_ps(cap), low = _mm512_set1_ps(-cap);
    const __m512 zero = _mm512_setzero_ps();
    const __m512i absmask = _mm512_set1_epi32(0x7fffffff);
    const __m512i signbits = _mm512_set1_epi32(static_cast<int>(0x80000000u));
    const __m512 maxfinite = _mm512_set1_ps(std::numeric_limits<float>::max());
    const __m512 v_alpha = _mm512_set1_ps(alpha);
    const bool fast_unit = (alpha == 1.0f);
    uint64_t row_groups = 0;
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        if (end - beg > static_cast<size_t>(std::numeric_limits<int>::max())) {
            check_sweep_single_scalar(1, ptr + c, vars, syn + c, post, c2v, rv, alpha, cap);
            continue;
        }
        const int deg = static_cast<int>(end - beg);
        if (deg < 16) {
            check_sweep_single_avx2(1, ptr + c, vars, syn + c, post, c2v, rv, row_in, alpha, cap);
            continue;
        }
        int sign_tot = syn[c] ? -1 : 1;
        int i = 0;
        __m512 lane_min1 = _mm512_set1_ps(1e30f), lane_min2 = lane_min1;
        __mmask16 bad_acc = 0;
        __mmask16 neg_xor = 0;
        for (; i + 16 <= deg; i += 16) {
            const size_t off = beg + static_cast<size_t>(i);
            const __m512i indices = _mm512_loadu_si512(vars + off);
            const __m512 incoming = _mm512_i32gather_ps(indices, post, 4);
            _mm512_storeu_ps(row_in + i, incoming);
            __m512 msg = _mm512_sub_ps(incoming, _mm512_loadu_ps(c2v + off));
            const __m512 absmsg = _mm512_castsi512_ps(_mm512_and_si512(_mm512_castps_si512(msg), absmask));
            bad_acc = static_cast<__mmask16>(bad_acc | _mm512_cmp_ps_mask(absmsg, maxfinite, _CMP_NLE_UQ));
            msg = _mm512_mask_mov_ps(msg, _mm512_cmp_ps_mask(msg, high, _CMP_GT_OQ), high);
            msg = _mm512_mask_mov_ps(msg, _mm512_cmp_ps_mask(msg, low, _CMP_LT_OQ), low);
            _mm512_storeu_ps(rv + i, msg);
            const __m512 mag = _mm512_castsi512_ps(_mm512_and_si512(_mm512_castps_si512(msg), absmask));
            lane_min2 = _mm512_min_ps(lane_min2, _mm512_max_ps(lane_min1, mag));
            lane_min1 = _mm512_min_ps(lane_min1, mag);
            neg_xor = static_cast<__mmask16>(neg_xor ^ _mm512_cmp_ps_mask(msg, zero, _CMP_LT_OQ));
        }
        bool finite = (bad_acc == 0);
        if (finite) {
            if (__builtin_parity(static_cast<unsigned>(neg_xor))) sign_tot = -sign_tot;
            for (; i < deg; ++i) {
                const size_t off = beg + static_cast<size_t>(i);
                const float inc = post[vars[off]];
                row_in[i] = inc;
                float msg = inc - c2v[off];
                if (!std::isfinite(msg)) { finite = false; break; }
                if (msg > cap) msg = cap;
                else if (msg < -cap) msg = -cap;
                rv[i] = msg;
                if (msg < 0.0f) sign_tot = -sign_tot;
            }
        }
        if (!finite) {
            check_sweep_single_scalar(1, ptr + c, vars, syn + c, post, c2v, rv, alpha, cap);
            continue;
        }
        row_groups += static_cast<uint64_t>(deg >> 4);
        if (c + 1 < nc) {
            const size_t nbeg = ptr[c + 1], nend = ptr[c + 2];
            for (size_t pk = nbeg; pk < nend; ++pk) {
                _mm_prefetch(reinterpret_cast<const char *>(post + vars[pk]), _MM_HINT_T0);
            }
        }
        float min1 = _mm512_reduce_min_ps(lane_min1);
        const __mmask16 winners = _mm512_cmp_ps_mask(lane_min1, _mm512_set1_ps(min1), _CMP_EQ_OQ);
        const __mmask16 selected = static_cast<__mmask16>(1u << __builtin_ctz(static_cast<unsigned>(winners)));
        float min2 = _mm512_reduce_min_ps(_mm512_mask_mov_ps(lane_min1, selected, lane_min2));
        for (int k = (deg / 16) * 16; k < deg; ++k) {
            const float a = std::fabs(rv[k]);
            if (a < min1) { min2 = min1; min1 = a; }
            else if (a < min2) min2 = a;
        }
        const __m512 v_min1 = _mm512_set1_ps(min1), v_min2 = _mm512_set1_ps(min2);
        const __m512 v_sp = _mm512_set1_ps(static_cast<float>(sign_tot));
        const __m512 v_sn = _mm512_set1_ps(static_cast<float>(-sign_tot));
        const __m512i v_sbit = _mm512_set1_epi32(sign_tot < 0 ? static_cast<int>(0x80000000u) : 0);
        i = 0;
        for (; i + 16 <= deg; i += 16) {
            const size_t off = beg + static_cast<size_t>(i);
            const __m512i indices = _mm512_loadu_si512(vars + off);
            const __m512 vmsg = _mm512_loadu_ps(rv + i);
            const __mmask16 lt = _mm512_cmp_ps_mask(vmsg, zero, _CMP_LT_OQ);
            const __m512 abs_vmsg = _mm512_castsi512_ps(_mm512_and_si512(_mm512_castps_si512(vmsg), absmask));
            const __mmask16 eq = _mm512_cmp_ps_mask(abs_vmsg, v_min1, _CMP_EQ_OQ);
            const __m512 mag = _mm512_mask_mov_ps(v_min1, eq, v_min2);
            __m512 raw;
            if (fast_unit) {
                const __m512i sbit = _mm512_mask_xor_epi32(v_sbit, lt, v_sbit, signbits);
                raw = _mm512_castsi512_ps(_mm512_or_si512(_mm512_castps_si512(mag), sbit));
            } else {
                const __m512 sg = _mm512_mask_mov_ps(v_sp, lt, v_sn);
                raw = _mm512_mul_ps(_mm512_mul_ps(v_alpha, sg), mag);
                raw = _mm512_mask_mov_ps(raw, _mm512_cmp_ps_mask(raw, high, _CMP_GT_OQ), high);
                raw = _mm512_mask_mov_ps(raw, _mm512_cmp_ps_mask(raw, low, _CMP_LT_OQ), low);
            }
            const __m512 old = _mm512_loadu_ps(c2v + off);
            const __m512 prior = _mm512_loadu_ps(row_in + i);
            const __m512 updated = _mm512_add_ps(prior, _mm512_sub_ps(raw, old));
            _mm512_storeu_ps(c2v + off, raw);
            _mm512_i32scatter_ps(post, indices, updated, 4);
        }
        for (; i < deg; ++i) {
            const size_t off = beg + static_cast<size_t>(i);
            const int v = vars[off], s = rv[i] < 0.0f ? -sign_tot : sign_tot;
            const float mag = std::fabs(rv[i]) == min1 ? min2 : min1;
            float raw = alpha * static_cast<float>(s) * mag;
            if (raw > cap) raw = cap;
            else if (raw < -cap) raw = -cap;
            const float old = c2v[off];
            post[v] = row_in[i] + (raw - old);
            c2v[off] = raw;
        }
    }
    simd_groups += row_groups;
}

#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif

// ============================================================================
// ARM64 NEON Kernels (W=4 SoA + Single-Shot NEON bp_var & eval)
// ============================================================================
#elif defined(DS1_ARCH_ARM64)

inline void bp_var_top_neon(int nv, const float *gammas, const float *llrs,
                            const float *prev_post, float *prev_lam, float *post, float cap) {
    const float32x4_t v_one = vdupq_n_f32(1.0f);
    const float32x4_t v_hi = vdupq_n_f32(cap), v_lo = vdupq_n_f32(-cap);
    int v = 0;
    for (; v + 4 <= nv; v += 4) {
        const float32x4_t g = vld1q_f32(gammas + v);
        float32x4_t pv = vld1q_f32(prev_post + v);
        pv = vbslq_f32(vcgtq_f32(pv, v_hi), v_hi, pv);
        pv = vbslq_f32(vcltq_f32(pv, v_lo), v_lo, pv);
        const float32x4_t llr = vld1q_f32(llrs + v);
        float32x4_t lam = vaddq_f32(vmulq_f32(vsubq_f32(v_one, g), llr), vmulq_f32(g, pv));
        lam = vbslq_f32(vcgtq_f32(lam, v_hi), v_hi, lam);
        lam = vbslq_f32(vcltq_f32(lam, v_lo), v_lo, lam);
        const float32x4_t pl = vld1q_f32(prev_lam + v);
        const float32x4_t p = vld1q_f32(post + v);
        vst1q_f32(post + v, vaddq_f32(p, vsubq_f32(lam, pl)));
        vst1q_f32(prev_lam + v, lam);
    }
    if (v < nv) {
        bp_var_top_scalar(nv - v, gammas + v, llrs + v, prev_post + v, prev_lam + v, post + v, cap);
    }
}

inline uint32_t neon_movemask_u32(uint32x4_t mask) {
    static const uint32x4_t bits = {1u, 2u, 4u, 8u};
    return vaddvq_u32(vandq_u32(mask, bits));
}

inline void soa_bp_var_top_w4(int nv, const float *gammas, const float *llrs,
                              const float *prev_post, float *prev_lam, float *post, float cap) {
    bp_var_top_neon(nv * 4, gammas, llrs, prev_post, prev_lam, post, cap);
}

inline void soa_check_sweep_w4(int nc, const size_t *ptr, const int *vars,
                               const float *syn_sign, float *post, float *c2v,
                               float *rv, float alpha, float cap) {
    const float32x4_t v_hi = vdupq_n_f32(cap), v_lo = vdupq_n_f32(-cap);
    const float32x4_t v_zero = vdupq_n_f32(0.0f);
    const uint32x4_t v_signbits = vdupq_n_u32(0x80000000u);
    const float32x4_t v_alpha = vdupq_n_f32(alpha);
    const float32x4_t v_inf = vdupq_n_f32(1e30f);
    for (int c = 0; c < nc; ++c) {
        const size_t beg = ptr[c], end = ptr[c + 1];
        if (beg == end) continue;
        const int deg = static_cast<int>(end - beg);
        uint32x4_t v_sign = vreinterpretq_u32_f32(vld1q_f32(syn_sign + static_cast<size_t>(c) * 4));
        float32x4_t v_min1 = v_inf, v_min2 = v_inf;
        int32x4_t v_arg = vdupq_n_s32(-1);
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const size_t voff = static_cast<size_t>(vars[cp]) * 4;
            const size_t eoff = cp * 4;
            float32x4_t msg = vsubq_f32(vld1q_f32(post + voff), vld1q_f32(c2v + eoff));
            msg = vbslq_f32(vcgtq_f32(msg, v_hi), v_hi, msg);
            msg = vbslq_f32(vcltq_f32(msg, v_lo), v_lo, msg);
            vst1q_f32(rv + static_cast<size_t>(i) * 4, msg);
            uint32x4_t lt0 = vcltq_f32(msg, v_zero);
            v_sign = veorq_u32(v_sign, vandq_u32(lt0, v_signbits));
            float32x4_t am = vabsq_f32(msg);
            uint32x4_t lt1 = vcltq_f32(am, v_min1);
            uint32x4_t lt2 = vbicq_u32(vcltq_f32(am, v_min2), lt1);
            v_min2 = vbslq_f32(lt1, v_min1, v_min2);
            v_min2 = vbslq_f32(lt2, am, v_min2);
            v_min1 = vbslq_f32(lt1, am, v_min1);
            v_arg = vbslq_s32(lt1, vdupq_n_s32(i), v_arg);
        }
        for (int i = 0; i < deg; ++i) {
            const size_t cp = beg + static_cast<size_t>(i);
            const size_t voff = static_cast<size_t>(vars[cp]) * 4;
            const size_t eoff = cp * 4;
            float32x4_t msg = vld1q_f32(rv + static_cast<size_t>(i) * 4);
            uint32x4_t lt0 = vcltq_f32(msg, v_zero);
            float32x4_t sg = vreinterpretq_f32_u32(veorq_u32(v_sign, vandq_u32(lt0, v_signbits)));
            uint32x4_t eq = vceqq_s32(v_arg, vdupq_n_s32(i));
            float32x4_t mag = vbslq_f32(eq, v_min2, v_min1);
            float32x4_t raw = vmulq_f32(vmulq_f32(v_alpha, sg), mag);
            raw = vbslq_f32(vcgtq_f32(raw, v_hi), v_hi, raw);
            raw = vbslq_f32(vcltq_f32(raw, v_lo), v_lo, raw);
            float32x4_t old_c = vld1q_f32(c2v + eoff);
            float32x4_t p_old = vld1q_f32(post + voff);
            vst1q_f32(post + voff, vaddq_f32(p_old, vsubq_f32(raw, old_c)));
            vst1q_f32(c2v + eoff, raw);
        }
    }
}

inline void soa_bp_bottom_w4(int nv, const float *post, float *prev_post, float *sum_post,
                             const float *llrs, const size_t *v_ptr, const int *v_checks,
                             uint8_t *trial_syn_flat, int nc, const int *init_unsat,
                             float cap, uint32_t active_mask, uint32_t sum_mask,
                             std::vector<int> active_vars[4], double out_c[4], int out_unsat[4]) {
    const float32x4_t v_hi = vdupq_n_f32(cap), v_lo = vdupq_n_f32(-cap);
    const float32x4_t v_s24 = vdupq_n_f32(24.0f), v_sm24 = vdupq_n_f32(-24.0f);
    const float32x4_t v_zero = vdupq_n_f32(0.0f);
    uint32_t am_arr[4], sm_arr[4];
    for (int w = 0; w < 4; ++w) {
        am_arr[w] = (active_mask & (1u << w)) ? 0xffffffffu : 0u;
        sm_arr[w] = (sum_mask & (1u << w)) ? 0xffffffffu : 0u;
        out_c[w] = 0.0;
        out_unsat[w] = init_unsat[w];
        active_vars[w].clear();
    }
    const uint32x4_t v_am = vld1q_u32(am_arr);
    const uint32x4_t v_sm = vld1q_u32(sm_arr);
    for (int v = 0; v < nv; ++v) {
        const size_t off = static_cast<size_t>(v) * 4;
        const float32x4_t raw_p = vld1q_f32(post + off);
        float32x4_t pv = vbslq_f32(vcgtq_f32(raw_p, v_hi), v_hi, raw_p);
        pv = vbslq_f32(vcltq_f32(pv, v_lo), v_lo, pv);
        vst1q_f32(prev_post + off, vbslq_f32(v_am, pv, vld1q_f32(prev_post + off)));
        if (sum_mask) {
            float32x4_t sv = vbslq_f32(vcgtq_f32(raw_p, v_s24), v_s24, raw_p);
            sv = vbslq_f32(vcltq_f32(sv, v_sm24), v_sm24, sv);
            const float32x4_t cur_s = vld1q_f32(sum_post + off);
            vst1q_f32(sum_post + off, vbslq_f32(v_sm, vaddq_f32(cur_s, sv), cur_s));
        }
        uint32_t m = neon_movemask_u32(vcltq_f32(raw_p, v_zero)) & active_mask;
        if (__builtin_expect(m != 0, 0)) {
            const size_t ebeg = v_ptr[v], eend = v_ptr[v + 1];
            while (m) {
                const int w = __builtin_ctz(m);
                m &= m - 1;
                active_vars[w].push_back(v);
                out_c[w] += llrs[off + static_cast<size_t>(w)];
                uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
                int cu = out_unsat[w];
                for (size_t e = ebeg; e < eend; ++e) {
                    const int c = v_checks[e];
                    ts[c] ^= 1;
                    cu += ts[c] ? 1 : -1;
                }
                out_unsat[w] = cu;
            }
        }
    }
    for (int w = 0; w < 4; ++w) {
        if (!(active_mask & (1u << w))) continue;
        uint8_t *ts = trial_syn_flat + static_cast<size_t>(w) * static_cast<size_t>(nc);
        for (int v : active_vars[w]) {
            for (size_t e = v_ptr[v]; e < v_ptr[v + 1]; ++e) ts[v_checks[e]] ^= 1;
        }
    }
}

#endif // arch

// ---------- Runtime Dispatchers for Single-Shot A3 ----------
inline void dispatch_bp_var_top(int nv, const float *gammas, const float *llrs,
                                const float *prev_post, float *prev_lam, float *post, float cap) {
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    const int isa = active_isa();
    if (isa >= 3) { bp_var_top_avx512(nv, gammas, llrs, prev_post, prev_lam, post, cap); return; }
    if (isa >= 2) { bp_var_top_avx2(nv, gammas, llrs, prev_post, prev_lam, post, cap); return; }
#elif defined(DS1_ARCH_ARM64)
    if (active_isa() >= 1) { bp_var_top_neon(nv, gammas, llrs, prev_post, prev_lam, post, cap); return; }
#endif
    bp_var_top_scalar(nv, gammas, llrs, prev_post, prev_lam, post, cap);
}

inline void dispatch_check_sweep_single(int nc, const size_t *ptr, const int *vars,
                                        const uint8_t *syn, float *post, float *c2v,
                                        float *rv, float *row_in, float alpha, float cap,
                                        bool rows_unique) {
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    if (rows_unique) {
        const int isa = active_isa();
        if (isa >= 3) { check_sweep_single_avx512(nc, ptr, vars, syn, post, c2v, rv, row_in, alpha, cap); return; }
        if (isa >= 2) { check_sweep_single_avx2(nc, ptr, vars, syn, post, c2v, rv, row_in, alpha, cap); return; }
    }
#else
    (void)row_in;
    (void)rows_unique;
#endif
    check_sweep_single_scalar(nc, ptr, vars, syn, post, c2v, rv, alpha, cap);
}

inline bool dispatch_bp_bottom_and_eval(int nv, const float *post, float *prev_post,
                                        float *sum_post, const float *llrs,
                                        const size_t *v_ptr, const int *v_checks,
                                        uint8_t *trial_syn, int init_unsat,
                                        float cap, bool do_sum,
                                        std::vector<int> &active_vars,
                                        double &out_c, int &out_unsat, int &out_wt) {
#if defined(DS1_ARCH_X86) && (defined(__GNUC__) || defined(__clang__))
    const int isa = active_isa();
    if (isa >= 3) {
        return bp_bottom_and_eval_avx512(nv, post, prev_post, sum_post, llrs, v_ptr, v_checks,
                                         trial_syn, init_unsat, cap, do_sum, active_vars, out_c, out_unsat, out_wt);
    }
    if (isa >= 2) {
        return bp_bottom_and_eval_avx2(nv, post, prev_post, sum_post, llrs, v_ptr, v_checks,
                                       trial_syn, init_unsat, cap, do_sum, active_vars, out_c, out_unsat, out_wt);
    }
#endif
    return bp_bottom_and_eval_scalar(nv, post, prev_post, sum_post, llrs, v_ptr, v_checks,
                                     trial_syn, init_unsat, cap, do_sum, active_vars, out_c, out_unsat, out_wt);
}

} // namespace px1_simd
