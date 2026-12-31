#pragma once
// Ordered Relay-BP check updates. Adapted from DO5 SwiftPX compact-both
// (DO4 / DO3, BootLoops e0c8842731f1). MIT, copyright 2026 Anthropic, PBC.
// Preserve the repository LICENSE. The kernel is called only on distinct
// within-row destinations, with the scalar update retained for short rows.
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <vector>
#include <immintrin.h>
namespace px1_avx2 {
inline thread_local uint64_t groups = 0;
inline std::atomic<uint64_t> completed{0}, aliases{0};
inline std::atomic<const char *> backend_label{nullptr};
struct Count {
    uint64_t initial = groups;
    ~Count() { completed.fetch_add(groups - initial, std::memory_order_relaxed); }
};
inline bool available() {
    static const bool enabled = __builtin_cpu_supports("avx2") != 0;
    return enabled;
}
struct Report {
    ~Report() {
        if (std::uncaught_exceptions() || !std::getenv("UHR_RG_TIMING")) return;
        const char *bk = backend_label.load(std::memory_order_relaxed);
        if (!bk) bk = available() ? "avx2" : "scalar";
        std::cerr << "SWIFTPX backend=" << bk
                  << " groups=" << completed.load() << " alias_fallbacks=" << aliases.load() << '\n';
    }
};
inline bool unique(int nc,int nv,const size_t* ptr,const int* vars) {
    if(nc<0 || nv<0 || !ptr || (ptr[nc]>ptr[0] && !vars)) return false;
    std::vector<int> seen(static_cast<size_t>(nv),-1);
    for(int c=0;c<nc;++c) {
        if(ptr[c]>ptr[c+1]) return false;
        for(size_t p=ptr[c];p<ptr[c+1];++p) {
            const int v=vars[p];
            if(v<0 || v>=nv || seen[v]==c) return false;
            seen[v]=c;
        }
    }
    return true;
}

inline void scalar(int nc,const size_t* ptr,const int* vars,const uint8_t* syn,
                float* post,float* c2v,float* rv,float alpha,float cap) {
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

#if defined(__clang__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to=function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
static inline float do4_hmin8(__m256 x) {
    __m128 y=_mm_min_ps(_mm256_castps256_ps128(x),_mm256_extractf128_ps(x,1));
    y=_mm_min_ps(y,_mm_movehl_ps(y,y));
    y=_mm_min_ss(y,_mm_shuffle_ps(y,y,_MM_SHUFFLE(1,1,1,1)));
    return _mm_cvtss_f32(y);
}
inline void sweep(int nc, const size_t* ptr, const int* vars, const uint8_t* syn,
               float* post, float* c2v, float* rv, float alpha, float cap) {
    if (!std::isfinite(alpha) || !std::isfinite(cap) || cap < 0.0f) {
        scalar(nc, ptr, vars, syn, post, c2v, rv, alpha, cap);
        return;
    }
    const __m256 high=_mm256_set1_ps(cap), low=_mm256_set1_ps(-cap);
    const __m256 zero=_mm256_setzero_ps(), maxfinite=_mm256_set1_ps(std::numeric_limits<float>::max());
    for (int c=0;c<nc;++c) {
        const size_t beg=ptr[c], end=ptr[c+1];
        if (beg==end) continue;
        if (end-beg > size_t(std::numeric_limits<int>::max())) {
            scalar(1, ptr+c, vars, syn+c, post, c2v, rv, alpha, cap);
            continue;
        }
        const int deg=static_cast<int>(end-beg);
        // Rows shorter than a vector use the original ordered scalar sweep.
        if(deg<8) { scalar(1,ptr+c,vars,syn+c,post,c2v,rv,alpha,cap); continue; }
        int sign_tot=syn[c] ? -1 : 1;
        float min1=1e30f, min2=1e30f;
        int i=0;
        bool finite=true;
        __m256 lane_min1=_mm256_set1_ps(1e30f), lane_min2=lane_min1;
        // No posterior or edge mutation occurs until the complete row is scanned.
        for (;i+8<=deg;i+=8) {
            ++groups;
            const size_t off=beg+size_t(i);
            const __m256i indices=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(vars + off));
            const __m256 incoming=_mm256_i32gather_ps(post, indices, 4);
            __m256 msg=_mm256_sub_ps(incoming, _mm256_loadu_ps(c2v+off));
            const __m256 absmsg=_mm256_andnot_ps(_mm256_set1_ps(-0.0f), msg);
            if (!_mm256_testz_si256(_mm256_castps_si256(_mm256_cmp_ps(absmsg, maxfinite, _CMP_NLE_UQ)), _mm256_castps_si256(_mm256_cmp_ps(absmsg, maxfinite, _CMP_NLE_UQ)))) { finite=false; break; }
            msg = _mm256_blendv_ps(msg, high, _mm256_cmp_ps(msg, high, _CMP_GT_OQ));
            msg = _mm256_blendv_ps(msg, low, _mm256_cmp_ps(msg, low, _CMP_LT_OQ));
            _mm256_storeu_ps(rv + i, msg);
            // Each lane keeps its first and second minima, including ties.
            const __m256 magnitude=_mm256_andnot_ps(_mm256_set1_ps(-0.0f),msg);
            lane_min2=_mm256_min_ps(lane_min2,_mm256_max_ps(lane_min1,magnitude));
            lane_min1=_mm256_min_ps(lane_min1,magnitude);
            if (__builtin_parity(unsigned(_mm256_movemask_ps(_mm256_cmp_ps(msg, zero, _CMP_LT_OQ))))) sign_tot=-sign_tot;
        }
        if (finite) {
            for (;i<deg;++i) {
                float msg=post[vars[beg+size_t(i)]]-c2v[beg+size_t(i)];
                if (!std::isfinite(msg)) { finite=false; break; }
                if (msg>cap) msg=cap; else if (msg < -cap) msg=-cap;
                rv[i]=msg;
                if (msg<0.0f) sign_tot=-sign_tot;
            }
        }
        if (!finite) {
            scalar(1, ptr+c, vars, syn+c, post, c2v, rv, alpha, cap);
            continue;
        }
        // Exclude one occurrence of the minimum. If minima are tied, their
        // second-smallest magnitude equals the first, so edge identity is moot.
        min1=do4_hmin8(lane_min1);
        const unsigned winners=static_cast<unsigned>(_mm256_movemask_ps(
            _mm256_cmp_ps(lane_min1,_mm256_set1_ps(min1),_CMP_EQ_OQ)));
        const unsigned selected=1u << __builtin_ctz(winners);
        const __m256 lane_mask=_mm256_castsi256_ps(_mm256_cmpeq_epi32(
            _mm256_setr_epi32(1,2,4,8,16,32,64,128),_mm256_set1_epi32(static_cast<int>(selected))));
        min2=do4_hmin8(_mm256_blendv_ps(lane_min1,lane_min2,lane_mask));
        // The scalar tail follows every complete vector, so strict comparisons
        // preserve the earliest equal minimum in the original edge order.
        for(int k=(deg/8)*8;k<deg;++k) {
            float a=std::fabs(rv[k]);
            if(a<min1) { min2=min1; min1=a; }
            else if(a<min2) min2=a;
        }
        i=0;
        for (;i+8<=deg;i+=8) {
            const size_t off=beg+size_t(i);
            const __m256i indices=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(vars + off));
            const __m256 vmsg=_mm256_loadu_ps(rv+i);
            const __m256 lt = _mm256_cmp_ps(vmsg, zero, _CMP_LT_OQ);
            const __m256 sg = _mm256_blendv_ps(_mm256_set1_ps(float(sign_tot)), _mm256_set1_ps(float(-sign_tot)), lt);
            const __m256 abs_vmsg=_mm256_andnot_ps(_mm256_set1_ps(-0.0f),vmsg);
            const __m256 eq=_mm256_cmp_ps(abs_vmsg,_mm256_set1_ps(min1),_CMP_EQ_OQ);
            const __m256 mag = _mm256_blendv_ps(_mm256_set1_ps(min1), _mm256_set1_ps(min2), eq);
            __m256 raw = _mm256_mul_ps(_mm256_mul_ps(_mm256_set1_ps(alpha), sg), mag);
            raw = _mm256_blendv_ps(raw, high, _mm256_cmp_ps(raw, high, _CMP_GT_OQ));
            raw = _mm256_blendv_ps(raw, low, _mm256_cmp_ps(raw, low, _CMP_LT_OQ));
            const __m256 old = _mm256_loadu_ps(c2v + off);
            __m256 prior;
            prior=_mm256_i32gather_ps(post, indices, 4);
            const __m256 updated = _mm256_add_ps(prior, _mm256_sub_ps(raw, old));
            alignas(32) float values[8];
            _mm256_storeu_ps(values, updated);
            _mm256_storeu_ps(c2v + off, raw);
            for (int j=0;j<8;++j) post[vars[off+j]]=values[j];
        }
        for (;i<deg;++i) {
            const size_t off=beg+size_t(i);
            const int v=vars[off], s=rv[i]<0.0f ? -sign_tot : sign_tot;
            const float mag=std::fabs(rv[i])==min1 ? min2 : min1;
            float raw=alpha*static_cast<float>(s)*mag;
            if(raw>cap) raw=cap; else if(raw < -cap) raw=-cap;
            const float old=c2v[off];
            post[v]+=(raw-old);
            c2v[off]=raw;
        }
    }
}

#if defined(__clang__)
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif
} // namespace px1_avx2
