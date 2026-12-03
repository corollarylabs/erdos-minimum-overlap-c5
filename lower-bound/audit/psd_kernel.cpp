// psd_kernel.cpp -- audit kernel (mission 2668), written from scratch.
//
// Certifies, in exact integer arithmetic, that an integer symmetric matrix
//     G  (n = N, the whole zero-sum subspace, NO reflection block splitting)
// satisfies  G - shift*I  >=  -rho*I  for an explicit integer rho it prints.
//
// G is assembled from integer tables as
//     G[r][s] = Hn(i,j) - Hn(i,L) - Hn(L,j) + Hn(L,L) - sum_c floor(X_c / 2^sh_c)
// where i,j are the mesh nodes 0..N other than the centre node L = N/2
// (z_L = -sum of the others parameterises the zero-sum hyperplane),
//     Hn(i,j) = [i==j] dI[i] - wI[|i-j|] + sigma(i,j) * WI[max(a_i,a_j)],
//     a_i = min(i, N-i), sigma = +1 if i,j are on the same side of L else -1,
//     X_c = P_c[a_i]*Q_c[a_j] + Q_c[a_i]*P_c[a_j].
//
// Floating point is used ONLY to propose a triangular factor. Acceptance is
// the exact residual  E = 2^(2t) (G - shift I) - T T^T  in signed 128-bit
// integers, with rho = ceil(max absolute row sum of E / 2^(2t)).
// Since ||E||_2 <= max abs row sum (symmetric E), G - shift I >= -rho I.
//
// Usage: psd_kernel TABLEFILE [witness]
//   prints "PSD <rho> <t>"            exact certificate found
//          "NOTPSD <pivot>"           float factorisation broke down (no proof)
//          "WITNESS <pivot> y_0 ..."  (witness mode) candidate negative vector,
//                                     to be validated exactly by the caller
//          "BAD <reason>"             input outside the guarded ranges
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

typedef long long i64;
typedef __int128 i128;
typedef unsigned __int128 u128;

static inline size_t tri(size_t i) { return i * (i + 1) / 2; }
static inline u128 uabs(i128 v) { return v < 0 ? (u128)(-v) : (u128)v; }

static int bad(const char *why) {
    std::printf("BAD %s\n", why);
    return 3;
}

static std::string dec(u128 v) {
    if (v == 0) return "0";
    std::string s;
    while (v) { s.push_back(char('0' + (int)(v % 10))); v /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

struct CutT { int sh; std::vector<i64> P, Q; };

int main(int argc, char **argv) {
    if (argc < 2) return bad("usage");
    const bool witness = argc >= 3 && std::string(argv[2]) == "witness";
    std::ifstream in(argv[1]);
    int N, nc;
    i64 shift;
    if (!(in >> N >> shift >> nc)) return bad("header");
    if (N < 4 || N > 8192 || (N & 1)) return bad("N");
    if (nc < 0 || nc > 64) return bad("ncuts");
    const i64 LIM56 = 1LL << 56, LIM60 = 1LL << 60;
    if (shift <= -LIM56 || shift >= LIM56) return bad("shift");
    const int L = N / 2, n = N;
    std::vector<i64> dI(N + 1), wI(N + 1), WI(L + 1);
    auto rd = [&](std::vector<i64> &v, i64 lim) {
        for (auto &x : v) { if (!(in >> x) || x <= -lim || x >= lim) return false; }
        return true;
    };
    if (!rd(dI, LIM56) || !rd(wI, LIM56) || !rd(WI, LIM56)) return bad("table");
    if (WI[L] != 0) return bad("W(1) must be 0");
    std::vector<CutT> cuts(nc);
    for (auto &c : cuts) {
        c.P.resize(L + 1); c.Q.resize(L + 1);
        if (!(in >> c.sh) || c.sh < 1 || c.sh > 124) return bad("cut shift");
        if (!rd(c.P, LIM60) || !rd(c.Q, LIM60)) return bad("cut vector");
        // |P|,|Q| < 2^60  =>  |P Q' + Q P'| < 2^121: no i128 overflow.
    }
    std::string tail;
    if (in >> tail) return bad("trailing data");

    auto aidx = [&](int i) { return i <= L ? i : N - i; };
    auto Hn = [&](int i, int j) -> i128 {
        int a = std::max(aidx(i), aidx(j));
        i128 v = -(i128)wI[std::abs(i - j)];
        bool same = (i < L) == (j < L);  // a==L => WI[a]==0, side irrelevant
        v += same ? (i128)WI[a] : -(i128)WI[a];
        if (i == j) v += dI[i];
        return v;
    };
    auto node = [&](int r) { return r < L ? r : r + 1; };

    std::vector<i64> A(tri(n));
    const i128 HLL = Hn(L, L);
    bool range_ok = true;
    #pragma omp parallel for schedule(dynamic, 16)
    for (int r = 0; r < n; ++r) {
        const int i = node(r), ai = aidx(i);
        const i128 HiL = Hn(i, L);
        for (int s = 0; s <= r; ++s) {
            const int j = node(s), aj = aidx(j);
            i128 g = Hn(i, j) - HiL - Hn(L, j) + HLL;
            for (const auto &c : cuts) {
                i128 X = (i128)c.P[ai] * c.Q[aj] + (i128)c.Q[ai] * c.P[aj];
                g -= (X >> c.sh);  // arithmetic shift = floor (C++20)
            }
            if (r == s) g -= shift;
            if (uabs(g) >= ((u128)1 << 62)) {
                #pragma omp atomic write
                range_ok = false;
                g = 0;
            }
            A[tri(r) + s] = (i64)g;
        }
    }
    if (!range_ok) return bad("matrix entry out of range");

    // ---------- untrusted floating-point factor proposal (blocked) ----------
    std::vector<double> M(tri(n));
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < M.size(); ++k) M[k] = (double)A[k];
    const int BS = 96;
    std::vector<double> panel;
    for (int k0 = 0; k0 < n; k0 += BS) {
        const int k1 = std::min(n, k0 + BS), bw = k1 - k0;
        for (int j = k0; j < k1; ++j) {
            double *rj = &M[tri(j)];
            double s = rj[j];
            for (int k = k0; k < j; ++k) s -= rj[k] * rj[k];
            if (!(s > 0) || !std::isfinite(s)) {
                if (!witness) { std::printf("NOTPSD %d\n", j); return 1; }
                // x = (-L11^{-T} l, 1, 0,...): x^T A x equals the failed pivot.
                std::vector<double> y(j + 1);
                y[j] = 1.0;
                double mx = 1.0;
                for (int i = j - 1; i >= 0; --i) {
                    double t = -rj[i];
                    for (int k = i + 1; k < j; ++k) t -= M[tri(k) + i] * y[k];
                    y[i] = t / M[tri(i) + i];
                    if (!std::isfinite(y[i])) { std::printf("NOTPSD %d\n", j); return 1; }
                    mx = std::max(mx, std::fabs(y[i]));
                }
                std::printf("WITNESS %d", j);
                for (double v : y) std::printf(" %lld", (long long)std::llround(v / mx * 1099511627776.0));
                std::printf("\n");
                return 0;
            }
            const double root = std::sqrt(s);
            rj[j] = root;
            #pragma omp parallel for schedule(static) if (n - j > 512)
            for (int i = j + 1; i < n; ++i) {
                double *ri = &M[tri(i)];
                double t = ri[j];
                for (int k = k0; k < j; ++k) t -= ri[k] * rj[k];
                ri[j] = t / root;
            }
        }
        if (k1 == n) break;
        const int m = n - k1;
        panel.assign((size_t)m * bw, 0.0);
        #pragma omp parallel for schedule(static)
        for (int i = k1; i < n; ++i)
            for (int k = 0; k < bw; ++k) panel[(size_t)(i - k1) * bw + k] = M[tri(i) + k0 + k];
        #pragma omp parallel for schedule(dynamic, 8)
        for (int i = k1; i < n; ++i) {
            const double *pi = &panel[(size_t)(i - k1) * bw];
            double *ri = &M[tri(i)];
            for (int j = k1; j <= i; ++j) {
                const double *pj = &panel[(size_t)(j - k1) * bw];
                double t = 0;
                #pragma omp simd reduction(+ : t)
                for (int k = 0; k < bw; ++k) t += pi[k] * pj[k];
                ri[j] -= t;
            }
        }
    }
    if (witness) { std::printf("NOWITNESS\n"); return 1; }

    // ---------- exact acceptance ----------
    double mxL = 0;
    for (double v : M) mxL = std::max(mxL, std::fabs(v));
    if (!std::isfinite(mxL) || mxL <= 0) return bad("factor not finite");
    int t = 32;
    while (t >= 20 && !(std::ldexp(mxL, t) < 0x1p55)) --t;
    if (t < 20) return bad("factor too large for the guarded range");
    std::vector<i64> T(tri(n));
    bool tok = true;
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < T.size(); ++k) {
        double v = std::ldexp(M[k], t);
        if (!(std::fabs(v) < 0x1p55)) { 
            #pragma omp atomic write
            tok = false;
            v = 0; 
        }
        T[k] = std::llround(v);
    }
    if (!tok) return bad("factor entry out of range");
    for (i64 v : T) if (v <= -LIM56 || v >= LIM56) return bad("factor entry out of range");
    std::vector<double>().swap(M);
    // Guards: n <= 2^13, |T| < 2^56 => every partial dot product < 2^125.
    // |A| < 2^62, 2t <= 64 => |A 2^(2t)| < 2^126. Hence |E| < 2^127: exact.
    // ceil(|E| / 2^(2t-16)) < 2^103 (t >= 20); a row sum of n of them < 2^116.
    const int sh2 = 2 * t - 16;
    const u128 up = ((u128)1 << sh2) - 1;
    std::vector<u128> tot(n, 0);
    const int RB = 8;
    #pragma omp parallel
    {
        std::vector<u128> loc(n, 0);
        #pragma omp for schedule(dynamic, 1) nowait
        for (int g0 = 0; g0 < n; g0 += RB) {
            const int g1 = std::min(n, g0 + RB);
            for (int j = 0; j < g1; ++j) {
                const i64 *tj = &T[tri(j)];
                for (int i = std::max(j, g0); i < g1; ++i) {
                    const i64 *ti = &T[tri(i)];
                    i128 acc = 0;
                    for (int k = 0; k <= j; ++k) acc += (i128)ti[k] * tj[k];
                    i128 e = (i128)A[tri(i) + j] * ((i128)1 << (2 * t)) - acc;
                    u128 c = (uabs(e) + up) >> sh2;
                    loc[i] += c;
                    if (i != j) loc[j] += c;
                }
            }
        }
        #pragma omp critical
        for (int i = 0; i < n; ++i) tot[i] += loc[i];
    }
    u128 mx = 0;
    for (u128 v : tot) mx = std::max(mx, v);
    u128 rho = (mx + 65535) >> 16;
    std::printf("PSD %s %d\n", dec(rho).c_str(), t);
    return 0;
}
