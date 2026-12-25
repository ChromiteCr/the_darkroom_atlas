#ifndef ATLAS_MOMENTS_H
#define ATLAS_MOMENTS_H

// One expression for bath and transport. Only the Wasm SIMD transport
// build evaluates two columns at a time. Each lane is a separate binary64
// equilibrium, including the dry-film branch and convergence decision.
#if defined(ATLAS_PARALLEL_PH)
#include <wasm_simd128.h>
enum { LANES = 2 };
typedef double Row __attribute__((vector_size(16)));
typedef struct {
    Row ph, h, oh, beta, residual;
    Row fraction[N_FAMILIES][MAX_FORMS];
    Row mean[N_FAMILIES], variance[N_FAMILIES];
} Moments;
static inline Row both(double x) { return (Row){x, x}; }
static inline double lane(Row x, int k) { return x[k]; }
static inline Row exp_row(Row x) { return (Row){exp(x[0]), exp(x[1])}; }
#else
enum { LANES = 1 };
typedef double Row;
typedef Speciation Moments;
static inline Row both(double x) { return x; }
static inline double lane(Row x, int k) {
    (void)k;
    return x;
}
static inline Row exp_row(Row x) { return exp(x); }
#endif

static inline Row gelatin_excess(double gel, Row total, Row mean, Row ionized) {
    // Nearly protonated dry film. Subtract the two large totals first,
    // then count only the small deprotonated fraction. Otherwise one ulp
    // in TOTH can exceed a 1e-12 pH step.
    Row dry = (gel - total) - gel * ionized, wet = gel * mean - total;
#if defined(ATLAS_PARALLEL_PH)
    for (int k = 0; k < LANES; ++k)
        if (ionized[k] < 0.5 && gel > 0)
            wet[k] = dry[k];
    return wet;
#else
    return ionized < 0.5 && gel > 0 ? dry : wet;
#endif
}

// pH bracket and a maximum of 5 dissociations bound the largest power at
// 10^72.5. Avoid 16 exponentials per Newton iteration using a shared power basis.
#if defined(__clang__)
__attribute__((always_inline))
#endif
static inline void
batch_moments(const Equilibrium *eq, const Row c[NC], double gel, Row ph, Moments *s) {
    Row power[MAX_FORMS];
    power[0] = both(1);
    power[1] = exp_row(LN10 * ph);
    for (int j = 2; j < MAX_FORMS; ++j)
        power[j] = power[j - 1] * power[1];
    s->ph = ph;
    s->h = eq->inverse_gamma / power[1];
    s->oh = WATER_KW * eq->inverse_gamma * power[1];
    Row excess = s->h - s->oh, buffer = s->h + s->oh;
    // Fixed supported topology: 3, 2, 3, 6 and 2 forms. The generator
    // rejects other state counts and proton offsets. The pairwise identity
    // Var(n) = sum_{i<j} alpha_i alpha_j (i-j)^2 avoids cancellation.
#if defined(__clang__)
#pragma clang loop unroll(full)
#endif
    for (int f = 0; f < N_FAMILIES; ++f) {
        Row *alpha = s->fraction[f];
        Row mean, variance;
        Row a = power[1] * eq->weight[f][1];
        if (f == BORATE || f == GELATIN) {
            Row inv = 1.0 / (1.0 + a);
            alpha[0] = inv;
            alpha[1] = a * inv;
            mean = f == BORATE ? -alpha[1] : alpha[0];
            variance = alpha[0] * alpha[1];
        } else if (f == SULFITE || f == METOL) {
            Row b = power[2] * eq->weight[f][2];
            Row inv = 1.0 / (1.0 + a + b);
            alpha[0] = inv;
            alpha[1] = a * inv;
            alpha[2] = b * inv;
            mean = f == METOL ? alpha[0] - alpha[2] : 2.0 * alpha[0] + alpha[1];
            variance = alpha[1] * (alpha[0] + alpha[2]) + 4.0 * alpha[0] * alpha[2];
        } else {
            Row sum = both(0), first = both(0);
            for (int j = 0; j < 6; ++j) {
                alpha[j] = power[j] * eq->weight[f][j];
                sum += alpha[j];
                first -= alpha[j] * (double)j;
            }
            Row inv = 1.0 / sum;
            mean = first * inv;
            variance = both(0);
            for (int j = 0; j < 6; ++j) {
                alpha[j] *= inv;
                Row d = (double)j + mean;
                variance += alpha[j] * d * d;
            }
        }
        s->mean[f] = mean;
        s->variance[f] = variance;
        Row total = (f == GELATIN) ? both(gel) : c[f];
        buffer += total * variance;
        if (f != GELATIN)
            excess += total * mean;
        else
            excess += gelatin_excess(gel, c[TOTH], mean, alpha[1]);
    }
    s->residual = excess;
    s->beta = LN10 * buffer;
}

#endif
