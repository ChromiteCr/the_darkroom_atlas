// D1.5 tone-only strip. Variable-step semi-implicit BDF2 on a finite-volume grid.
// Each run evolves all 36 weighted columns against one finite, well-mixed tank.
#include "strip.h"
#include "model.h"
#include "film.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

enum { PROTON = TOTH, HYDROXIDE, DIFFUSANTS };
static const double LN10 = 2.302585092994045684;

typedef struct {
    double x[GRAINS], clock, dissolved, deposited, sulfonated;
} Grain;
typedef struct {
    double c[LEVELS][NC], ph[LEVELS];
    Grain grain[NZ], rate[NZ];
    double f[NZ][GRAINS], kappa[NZ], cost[NZ];
} Column;
typedef struct {
    Column column[COLUMNS];
    double tank[NC];
} Frame;
typedef struct {
    Bath bath;
    double hazards[BINS];
    Frame frame[3];
} Work;
typedef struct {
    int levels;
    double a, b, ratio;
    double bath[NC], carrier[DIFFUSANTS];
    // Face conductance already includes BDF time coefficient. The last row
    // is the Dirichlet boundary at half a liquid cell from the centre.
    double face[LEVELS][DIFFUSANTS];
    double factor[LEVELS][TOTH], upper[LEVELS][TOTH];
} Step;

size_t strip_size(void) { return sizeof(Work); }

static double positive(double x) {
    return 0.5 * (x + sqrt(x * x + CONCENTRATION_EPS * CONCENTRATION_EPS));
}

static void carriers(const double c[NC], const Speciation *s, double value[DIFFUSANTS]) {
    for (int f = 0; f < GELATIN; ++f)
        value[f] = c[f] * s->mean[f];
    value[PROTON] = s->h;
    value[HYDROXIDE] = -s->oh;
}

// Evaluate 1 - exp(-u) without cancellation. At u <= 0.075 the alternating
// Taylor remainder after degree 10 is at most u^11 / 11! (< 1.1e-20).
// Preserve binary64 through the transition and use expm1 near zero beyond
// this interval. For u > 0.5, subtraction no longer loses small signals.
static double initiated(double u) {
    if (u > 0.075)
        return u > 0.5 ? 1 - exp(-u) : -expm1(-u);
    double p = -1.0 / 3628800;
    p = 1.0 / 362880 + u * p;
    p = -1.0 / 40320 + u * p;
    p = 1.0 / 5040 + u * p;
    p = -1.0 / 720 + u * p;
    p = 1.0 / 120 + u * p;
    p = -1.0 / 24 + u * p;
    p = 1.0 / 6 + u * p;
    p = -0.5 + u * p;
    return u * (1 + u * p);
}

// Initiation is shared by the fixed latent populations. Weighting G'_n
// commutes with growth within a class. H (variance) has no path back to tone.
static int rates(const Work *w, Column *col, int m, int z, const double cpos[NC],
                 double metol_fraction, double sulfite_fraction) {
    Grain *v = &col->grain[z], *r = &col->rate[z];
    Surface surf = surface_at(&w->bath, cpos, metol_fraction, sulfite_fraction);
    col->kappa[z] = surf.kappa;
    col->cost[z] = surf.sulfite_cost;
    r->clock = surf.lambda;
    double e[BINS], active = 0, passive = 0, used = v->dissolved, dev_rate = 0;
    for (int n = 0; n < BINS; ++n)
        e[n] = initiated(v->clock * w->hazards[n]);
    double accum[GRAINS] = {0};
    for (int n = 0; n < BINS; ++n) {
        for (int k = 0; k < GRAINS; ++k)
            accum[k] += probability[m][z][n][k] * e[n];
    }
    for (int k = 0; k < GRAINS; ++k) {
        double f = col->f[z][k] = accum[k];
        if (!(v->x[k] >= 0 && v->x[k] <= f && f <= 1))
            return BALANCE;
        r->x[k] = surf.kappa * specific[k] * (f - v->x[k]);
        dev_rate += capacity[k] * r->x[k];
        active += surface_area[k] * v->x[k];
        passive += surface_area[k] * (1 - v->x[k]);
        used += capacity[k] * v->x[k];
    }
    if (!(used <= AG_CONCENTRATION))
        return EXHAUSTED;
    r->deposited = surf.deposition * active;
    r->dissolved = surf.dissolution * passive;
    r->sulfonated = surf.sulfite_cost * (dev_rate + r->deposited);
    return OK;
}

static int initialize(Work *w, Frame *curr, StripResult *out) {
    Bath *b = &w->bath;
    for (int n = 0; n < BINS; ++n)
        w->hazards[n] = hazard(b, cluster[n]);
    out->ph = b->spec.ph;
    out->ionic = b->ionic;
    out->charge = b->charge;
    out->ionic_residual = b->ionic_residual;
    memcpy(curr->tank, b->c, sizeof(b->c));
    double power = exp(LN10 * INITIAL_PH);
    double gel_bound = 1 / (1 + power * b->eq.weight[GELATIN][1]);
    double water = b->eq.inverse_gamma * (1 / power - WATER_KW * power);
    for (int m = 0; m < COLUMNS; ++m) {
        Column *col = &curr->column[m];
        for (int z = 0; z < LEVELS; ++z) {
            if (z <= NZ) {
                col->c[z][TOTH] = gelatin[z] * gel_bound + water;
                col->ph[z] = INITIAL_PH;
            } else {
                memcpy(col->c[z], b->c, sizeof(b->c));
                col->ph[z] = b->spec.ph;
            }
            if (z < NZ) {
                Speciation sp;
                double cpos[NC];
                for (int j = 0; j < TOTH; ++j)
                    cpos[j] = positive(0);
                cpos[TOTH] = col->c[z][TOTH];
                int status = speciate(&b->eq, cpos, gelatin[z], INITIAL_PH, &sp);
                if (!status)
                    status =
                        rates(w, col, m, z, cpos, sp.fraction[METOL][2], sp.fraction[SULFITE][2]);
                if (status)
                    return status;
            }
        }
    }
    return OK;
}

static int mix(Frame *curr) {
    for (int j = 0; j < NC; ++j) {
        double inventory = 0;
        for (int m = 0; m < COLUMNS; ++m)
            for (int z = AGITATED_LEVELS; z < LEVELS; ++z)
                inventory += thickness[z] * (curr->column[m].c[z][j] - curr->tank[j]);
        curr->tank[j] += (TANK_COEF / COLUMNS) * inventory / (1 + TANK_COEF * HELD_UM);
        if (!isfinite(curr->tank[j]) || (j != TOTH && curr->tank[j] < 0))
            return EXHAUSTED;
    }
    return OK;
}

static int coefficients(Step *p, const Work *w, const Frame *old, const Frame *curr, double t,
                        double h, double prev_h, int agit) {
    double r = prev_h ? h / prev_h : 0;
    p->ratio = r;
    p->a = h * (1 + r) / (1 + 2 * r);
    p->b = r * r / (1 + 2 * r);
    int l = p->levels = agit ? AGITATED_LEVELS : LEVELS;
    // Use D1's time-averaged swelling over the actual accepted interval.
    double swell = 1 + exp(-SWELL_RATE * t) * expm1(-SWELL_RATE * h) / (SWELL_RATE * h);
    double scale = 1 / (1 + VISCOSITY * w->bath.ionic);
    for (int j = 0; j < DIFFUSANTS; ++j) {
        double d = liquid[j] * scale;
        double g = d * gel_ratio[j] * swell;
        for (int z = 0; z < l; ++z) {
            double resistance = thickness[z] / (z <= NZ ? g : d);
            if (z + 1 < l)
                resistance += thickness[z + 1] / (z + 1 <= NZ ? g : d);
            p->face[z][j] = 2 * p->a / resistance;
        }
    }
    // Thomas factorization for each species is shared by all columns.
    for (int j = 0; j < TOTH; ++j) {
        double last = 0, u = 0;
        for (int z = 0; z < l; ++z) {
            double next = p->face[z][j];
            double inv = 1 / (thickness[z] + last * (1 - u) + next);
            p->factor[z][j] = inv;
            p->upper[z][j] = u = next * inv;
            last = next;
        }
    }
    for (int j = 0; j < NC; ++j)
        p->bath[j] = curr->tank[j] + r * (curr->tank[j] - old->tank[j]);
    Speciation sp;
    int status = speciate(&w->bath.eq, p->bath, 0, w->bath.spec.ph, &sp);
    if (status)
        return status;
    carriers(p->bath, &sp, p->carrier);
    return OK;
}

#if defined(__wasm_simd128__)
#define ATLAS_PARALLEL_PH
#endif
#include "moments.h"

_Static_assert(COLUMNS % 2 == 0 && 2 % LANES == 0, "transport needs complete batches");
static const double RESIDUAL_LIMIT = 4e-13;

#if defined(ATLAS_PARALLEL_PH)
static inline Row gather(const Column *col, int z, int j) {
    return (Row){col[0].c[z][j], col[1].c[z][j]};
}
static inline Row initial_ph(const Column *col, int z) { return (Row){col[0].ph[z], col[1].ph[z]}; }
static inline Row smooth(Row x) {
    return 0.5 *
           (x + (Row)wasm_f64x2_sqrt((v128_t)(x * x + CONCENTRATION_EPS * CONCENTRATION_EPS)));
}
static inline Row max_error(Row worst, Row residual, double dz) {
    Row error = (Row)wasm_f64x2_abs((v128_t)residual) / dz;
    return (Row)wasm_f64x2_max((v128_t)worst, (v128_t)error);
}
static inline Row correction(Row delta, Row worst) {
    Row step = (Row)wasm_f64x2_max(wasm_f64x2_splat(-1.),
                                   wasm_f64x2_min(wasm_f64x2_splat(1.), (v128_t)delta));
    // Freeze each independent root at its first passing iterate.
    for (int k = 0; k < LANES; ++k)
        if (worst[k] <= RESIDUAL_LIMIT)
            step[k] = 0;
    return step;
}
#else
static inline Row gather(const Column *col, int z, int j) { return col->c[z][j]; }
static inline Row initial_ph(const Column *col, int z) { return col->ph[z]; }
static inline Row smooth(Row x) { return positive(x); }
static inline Row max_error(Row worst, Row residual, double dz) {
    double error = fabs(residual) / dz;
    if (!isfinite(error))
        return INFINITY;
    return error > worst ? error : worst;
}
static inline Row correction(Row delta, Row worst) {
    (void)worst;
    return delta < -1 ? -1 : delta > 1 ? 1 : delta;
}
#endif

// Diffuse the mobile *bound* protons, H+ and -OH-, never the fixed gelatin.
// At fixed component totals the only unknown at each level is pH. The
// tridiagonal Newton Jacobian uses d(nbar)/dpH = -ln(10) variance.
static int proton_solve(const Work *w, const Step *p, int m, Column *col, double flux[NC],
                        StripResult *out) {
    int l = p->levels;
    Row ph[LEVELS], cpos[LEVELS][NC], raw[LEVELS][NC];
    for (int z = 0; z < l; ++z) {
        ph[z] = initial_ph(col, z);
        for (int j = 0; j < (z < NZ ? TOTH : GELATIN); ++j) {
            raw[z][j] = gather(col, z, j);
            cpos[z][j] = smooth(raw[z][j]);
        }
        cpos[z][TOTH] = gather(col, z, TOTH);
    }
    int active = LANES;
    for (int iter = 0; iter < 24; ++iter) {
        // Report active Newton iterations, excluding rechecks of frozen roots.
        out->iterations += active;
        Row residual[LEVELS], diag[LEVELS], upper[LEVELS], lower[LEVELS];
        Row value[LEVELS][DIFFUSANTS], deriv[LEVELS][DIFFUSANTS];
        Row excess[LEVELS], metol[NZ], sulfite[NZ];
        for (int z = 0; z < l; ++z) {
            Moments s;
            batch_moments(&w->bath.eq, cpos[z], gelatin[z], ph[z], &s);
            for (int f = 0; f < GELATIN; ++f) {
                value[z][f] = raw[z][f] * s.mean[f];
                deriv[z][f] = LN10 * raw[z][f] * s.variance[f];
            }
            value[z][PROTON] = s.h;
            value[z][HYDROXIDE] = -s.oh;
            deriv[z][PROTON] = LN10 * s.h;
            deriv[z][HYDROXIDE] = LN10 * s.oh;
            if (z < NZ) {
                metol[z] = s.fraction[METOL][2];
                sulfite[z] = s.fraction[SULFITE][2];
            }
            excess[z] = s.residual;
            residual[z] = thickness[z] * s.residual;
            diag[z] = thickness[z] * s.beta;
        }
        Row top = both(0), worst = both(0);
        for (int z = 0; z < l; ++z) {
            Row inflow = both(0), a = both(0), b = both(0);
#if defined(__clang__)
#pragma clang loop unroll(full)
#endif
            for (int j = 0; j < DIFFUSANTS; ++j) {
                if (j >= GELATIN && j < PROTON)
                    continue;
                double d = p->face[z][j];
                Row other = z + 1 < l ? value[z + 1][j] : both(p->carrier[j]);
                inflow += d * (other - value[z][j]);
                a += d * deriv[z][j];
                if (z + 1 < l)
                    b += d * deriv[z + 1][j];
            }
            residual[z] -= inflow;
            diag[z] += a;
            upper[z] = b;
            if (z + 1 < l) {
                residual[z + 1] += inflow;
                diag[z + 1] += b;
                lower[z + 1] = a;
            } else
                top = inflow;
            worst = max_error(worst, residual[z], thickness[z]);
        }
        active = 0;
        for (int k = 0; k < LANES; ++k) {
            if (!isfinite(lane(worst, k)))
                return EQUILIBRIUM;
            active += lane(worst, k) > RESIDUAL_LIMIT;
        }
        if (!active) {
            for (int k = 0; k < LANES; ++k) {
                out->max_proton_residual = fmax(out->max_proton_residual, lane(worst, k));
                flux[TOTH] += lane(top, k);
                for (int z = 0; z < l; ++z) {
                    col[k].ph[z] = lane(ph[z], k);
                    col[k].c[z][TOTH] = lane(cpos[z][TOTH] + excess[z], k);
                    if (z < NZ) {
                        double pos[NC];
                        for (int j = 0; j < NC; ++j)
                            pos[j] = lane(cpos[z][j], k);
                        int status = rates(w, &col[k], m + k, z, pos, lane(metol[z], k),
                                           lane(sulfite[z], k));
                        if (status)
                            return status;
                    }
                }
            }
            return OK;
        }
        for (int z = 0; z < l; ++z) {
            if (z) {
                diag[z] -= lower[z] * upper[z - 1];
                residual[z] += lower[z] * residual[z - 1];
            }
            for (int k = 0; k < LANES; ++k)
                if (!(lane(diag[z], k) > 0))
                    return EQUILIBRIUM;
            upper[z] /= diag[z];
            residual[z] /= diag[z];
        }
        Row delta = both(0);
        for (int z = l - 1; z >= 0; --z) {
            delta = residual[z] + upper[z] * delta;
            ph[z] += correction(delta, worst);
            for (int k = 0; k < LANES; ++k)
                if (!(lane(ph[z], k) >= 0 && lane(ph[z], k) <= 14.5))
                    return EQUILIBRIUM;
        }
    }
    return EQUILIBRIUM;
}

static double extrapolate(const Step *p, double value, double previous) {
    return p->a * (value + p->ratio * (value - previous));
}

static double advance(const Step *p, double now, double old, double rate, double old_rate) {
    return now + p->b * (now - old) + extrapolate(p, rate, old_rate);
}

static double development(const Grain *rate) {
    double total = 0;
    for (int k = 0; k < GRAINS; ++k)
        total += capacity[k] * rate->x[k];
    return total;
}

// Extrapolate sources together. Reactions and dissolved/deposited silver
// therefore have identical increments in both the solution and the grains.
static int reaction_step(const Step *p, int z, const Column *old, const Column *curr, Column *next,
                         double *depletion) {
    const Grain *a = &old->grain[z], *b = &curr->grain[z];
    const Grain *r = &old->rate[z], *s = &curr->rate[z];
    Grain *v = &next->grain[z];
    v->clock = advance(p, b->clock, a->clock, s->clock, r->clock);
    v->deposited = advance(p, b->deposited, a->deposited, s->deposited, r->deposited);
    v->dissolved = advance(p, b->dissolved, a->dissolved, s->dissolved, r->dissolved);
    v->sulfonated = advance(p, b->sulfonated, a->sulfonated, s->sulfonated, r->sulfonated);
    if (!(v->sulfonated >= b->sulfonated && v->clock >= b->clock && v->deposited >= b->deposited &&
          v->dissolved >= b->dissolved))
        return UNRESOLVED;
    for (int k = 0; k < GRAINS; ++k) {
        v->x[k] = advance(p, b->x[k], a->x[k], s->x[k], r->x[k]);
        if (!(v->x[k] >= b->x[k]))
            return UNRESOLVED;
    }
    double prev[NC], rate[NC];
    sources(old->cost[z], development(r), r->dissolved, r->deposited, prev);
    sources(curr->cost[z], development(s), s->dissolved, s->deposited, rate);
    for (int j = 0; j < NC; ++j) {
        double delta = extrapolate(p, rate[j], prev[j]);
        next->c[z][j] += delta;
        if (j == METOL)
            *depletion = fmax(*depletion, -delta / (curr->c[z][j] + CONCENTRATION_EPS));
    }
    return OK;
}

// Start Newton from this patch's pH plus the change estimated from
// the preceding pair of patches already solved at this step. Fog is stored last and
// starts from the darkest exposed patch's increment. No state or reaction
// rate is shared. Every column must satisfy its own full residual.
static double ph_guess(const Frame *curr, const Frame *next, int m, int z) {
    double ph = curr->column[m].ph[z];
    if (m < 2)
        return ph;
    // Use the same predictor in scalar and paired builds.
    int i = m == COLUMNS - 1 ? 0 : (m & ~1) - 1;
    double change = next->column[i].ph[z] - curr->column[i].ph[z];
    double guess = ph + change;
    if (i > 0)
        guess += (m - i) * (change - (next->column[i - 1].ph[z] - curr->column[i - 1].ph[z]));
    return guess >= 0 && guess <= 14.5 ? guess : ph;
}

static int trial(const Work *w, const Step *p, const Frame *old, const Frame *curr, Frame *next,
                 double tolerance, StripResult *out) {
    int l = p->levels;
    double flux[NC] = {0}, curvature = 0, depletion = 0;
    for (int first = 0; first < COLUMNS; first += 2) {
        for (int m = first; m < first + 2; ++m) {
            const Column *a = &old->column[m], *b = &curr->column[m];
            Column *col = &next->column[m];
            for (int z = 0; z < l; ++z) {
                col->ph[z] = ph_guess(curr, next, m, z);
                for (int j = 0; j < NC; ++j)
                    col->c[z][j] = b->c[z][j] + p->b * (b->c[z][j] - a->c[z][j]);
                if (z < NZ) {
                    int status = reaction_step(p, z, a, b, col, &depletion);
                    if (status)
                        return status;
                }
            }
            if (depletion > 0.5)
                return EXHAUSTED;
            for (int z = 0; z < l; ++z) {
                for (int j = 0; j < TOTH; ++j) {
                    double rhs = col->c[z][j] * thickness[z];
                    if (z)
                        rhs += p->face[z - 1][j] * col->c[z - 1][j];
                    col->c[z][j] = rhs * p->factor[z][j];
                }
            }
            for (int z = l - 1; z >= 0; --z) {
                const double *upper = z + 1 < l ? col->c[z + 1] : p->bath;
                for (int j = 0; j < TOTH; ++j) {
                    double v = col->c[z][j] += p->upper[z][j] * upper[j];
                    if (!(v >= 0) || !isfinite(v))
                        return EXHAUSTED;
                    if (v < out->min_concentration)
                        out->min_concentration = v;
                }
            }
            for (int j = 0; j < TOTH; ++j)
                flux[j] += p->face[l - 1][j] * (p->bath[j] - col->c[l - 1][j]);
        }
        // Reject a step after the same pair in both builds, including the
        // Newton work on rejected steps. Accumulate flux in column order.
        for (int m = first; m < first + 2; m += LANES) {
            int status = proton_solve(w, p, m, &next->column[m], flux, out);
            if (status)
                return status;
        }
        for (int m = first; m < first + 2; ++m) {
            const Column *a = &old->column[m], *b = &curr->column[m], *col = &next->column[m];
            for (int z = 0; z < NZ; ++z) {
                double estimate =
                    extrapolate(p, development(&b->rate[z]), development(&a->rate[z]));
                double defect =
                    fabs(estimate - p->a * development(&col->rate[z])) / AG_CONCENTRATION;
                curvature = fmax(curvature, defect);
                if (!(curvature <= tolerance))
                    return UNRESOLVED;
            }
        }
    }
    double scale = (TANK_COEF / COLUMNS) / (1 + (l < LEVELS ? TANK_COEF * HELD_UM : 0));
    for (int j = 0; j < NC; ++j) {
        next->tank[j] = curr->tank[j] + p->b * (curr->tank[j] - old->tank[j]) - scale * flux[j];
        if (!isfinite(next->tank[j]) || (j != TOTH && next->tank[j] < 0))
            return EXHAUSTED;
    }
    for (int m = 0; m < COLUMNS; ++m)
        for (int z = l; z < LEVELS; ++z) {
            memcpy(next->column[m].c[z], next->tank, sizeof(next->tank));
            next->column[m].ph[z] = w->bath.spec.ph;
        }
    out->max_depletion = fmax(out->max_depletion, depletion);
    out->max_curvature = fmax(out->max_curvature, curvature);
    return OK;
}

static void inventory(const Frame *f, double totals[NC]) {
    for (int j = 0; j < NC; ++j) {
        double amount = 0;
        for (int m = 0; m < COLUMNS; ++m)
            for (int z = 0; z < LEVELS; ++z)
                amount += thickness[z] * f->column[m].c[z][j];
        totals[j] = amount / COLUMNS;
    }
}

// The independent audit reconstructs the solution changes from the tank,
// the entire film/overcoat and the entire liquid inventory. Units mol/L um.
static int finish(const Frame *frame, const Bath *bath, const double initial[NC],
                  StripResult *out) {
    memcpy(out->bulk, frame->tank, sizeof(frame->tank));
    double dev = 0, diss = 0, pd = 0, sulfonated = 0;
    for (int m = 0; m < COLUMNS; ++m) {
        const Column *col = &frame->column[m];
        double growth = 0, density = BASE_AND_DYE, developed = 0, removed = 0, deposited = 0;
        double remaining = 0;
        for (int z = 0; z < NZ; ++z) {
            const Grain *v = &col->grain[z];
            growth += col->kappa[z] / NZ;
            sulfonated += v->sulfonated * thickness[z] / COLUMNS;
            removed += AG_FACTOR * thickness[z] * v->dissolved;
            deposited += AG_FACTOR * thickness[z] * v->deposited;
            remaining +=
                AG_FACTOR * thickness[z] * (AG_CONCENTRATION - development(v) - v->dissolved);
        }
        for (int k = 0; k < GRAINS; ++k) {
            double x = 0, f = 0;
            for (int z = 0; z < NZ; ++z) {
                x += col->grain[z].x[k] / NZ;
                f += col->f[z][k] / NZ;
            }
            out->min_fraction = fmin(out->min_fraction, x);
            out->max_fraction = fmax(out->max_fraction, x);
            developed += mass[k] * x;
            // D1 applies the stop after depth merging, leaving pre-stop
            // halide and physically deposited silver for the fix and wash.
            double stopped = f - (f - x) * exp(-specific[k] * growth * STOP);
            density += cp[k] * mass[k] * stopped;
        }
        out->silver[m] = developed + deposited;
        out->halide[m] = remaining;
        out->physical[m] = deposited;
        out->dissolved[m] = removed;
        density += CP_PHYS * deposited + CP_HALIDE * remaining;
        out->density[m] = density;
        if (!(remaining >= 0 && deposited >= 0 && removed >= 0 && density >= 0) ||
            !isfinite(density))
            return BALANCE;
        out->max_silver_error =
            fmax(out->max_silver_error, fabs(COATING - remaining - developed - removed));
        dev += developed / (AG_FACTOR * COLUMNS);
        diss += removed / (AG_FACTOR * COLUMNS);
        pd += deposited / (AG_FACTOR * COLUMNS);
    }
    if (!(out->density[COLUMNS - 1] <= out->density[0]))
        return UNRESOLVED;
    for (int m = 1; m < COLUMNS - 1; ++m)
        if (out->density[m] < out->density[m - 1])
            return UNRESOLVED;
    double delta[NC];
    inventory(frame, delta);
    for (int j = 0; j < NC; ++j)
        delta[j] += ((frame->tank[j] - bath->c[j]) / TANK_COEF) - initial[j];
    double electrons = dev + pd;
    out->residual[METOL] = 2 * delta[METOL] + electrons;
    out->residual[BROMIDE] = delta[BROMIDE] - (1 - IODIDE_FRACTION) * dev - diss;
    out->residual[IODIDE] = delta[IODIDE] - IODIDE_FRACTION * dev;
    out->residual[SILVER] = delta[SILVER] - diss + pd;
    out->residual[SULFITE] = delta[SULFITE] + LIGANDS * (diss - pd) + sulfonated;
    out->residual[DTPA] = delta[DTPA];
    out->residual[BORATE] = delta[BORATE];
    out->residual[TOTH] = delta[TOTH] - electrons + sulfonated;
    for (int j = 0; j < NC; ++j) {
        if (!isfinite(out->residual[j]))
            return BALANCE;
        out->max_balance = fmax(out->max_balance, fabs(out->residual[j]));
    }
    if (out->max_balance > 1e-7 || out->max_silver_error > 1e-12)
        return BALANCE;
    return OK;
}

// One interruptible unit per event. Each boundary already resets BDF
// history. Native and Wasm therefore execute exactly the same trajectory.
enum { MORE = 9 };
typedef struct {
    Work *work;
    Frame *old, *curr, *next;
    double initial[NC], max_step, tolerance;
    int seconds, event;
    StripResult *result;
} Cursor;

static int begin(Cursor *run, void *workspace, size_t bytes, const double *amounts, int count,
                 double temperature, int seconds, double max_step, double tolerance,
                 StripResult *out) {
    if (!workspace || bytes < sizeof(Work) || (uintptr_t)workspace % _Alignof(Work) || !out ||
        !(max_step >= 0.05 && max_step <= 30 && tolerance > 0 && tolerance <= 1))
        return INVALID;
    if (seconds != 360 && seconds != 480 && seconds != 600 && seconds != 720)
        return UNSUPPORTED;
    Work *w = workspace;
    memset(w, 0, sizeof(*w));
    memset(out, 0, sizeof(*out));
    out->min_fraction = out->min_concentration = 1;
    int status = prepare_bath(amounts, count, temperature, &w->bath);
    if (status)
        return status;
    Frame *old = &w->frame[0], *curr = &w->frame[1], *next = &w->frame[2];
    status = initialize(w, curr, out);
    if (status)
        return status;
    *run = (Cursor){.work = w,
                    .old = old,
                    .curr = curr,
                    .next = next,
                    .max_step = max_step,
                    .tolerance = tolerance,
                    .seconds = seconds,
                    .event = 0,
                    .result = out};
    inventory(curr, run->initial);
    return MORE;
}

static int advance_event(Cursor *run) {
    int status, event = run->event;
    Work *w = run->work;
    Frame *old = run->old, *curr = run->curr, *next = run->next;
    StripResult *out = run->result;
    double tolerance = run->tolerance, max_step = run->max_step;
    if (event >= EVENTS || event_end[event] > run->seconds)
        return UNSUPPORTED;
    double t = event ? event_end[event - 1] : 0;
    int agit = (int)agitated[event];
    ++out->discontinuities;
    if (agit && (status = mix(curr)))
        return status;
    // Discard BDF history at jumps. No step straddles an agitation edge.
    // Start dry film at 50 ms. For hydrated film, restart at one tenth
    // of the cap on mixing and three tenths on release. Keep the same
    // rejection, curvature and local half-supply tests at every attempt.
    double restart = fmin(5.0, max_step) / 10;
    // The full 720 s wedge reaches scan white. Preserve the original
    // smaller restarts there, including when replaying the refined cap.
    // At that duration the faster restarts changed clipping decisions.
    double h = run->seconds == 720 ? fmin(agit ? 0.05 : 0.5, max_step)
                                   : (event == 0 ? 0.05 : (agit ? restart : 3 * restart));
    double prev_h = 0;
    while (t < event_end[event]) {
        double left = event_end[event] - t;
        h = fmin(h, left);
        if (left > h && left < 1.3 * h)
            h = left / 2;
        Step step;
        status = coefficients(&step, w, old, curr, t, h, prev_h, agit);
        if (!status)
            status = trial(w, &step, old, curr, next, tolerance, out);
        if (status) {
            ++out->refinements;
            if (h < 1e-6 || out->refinements > 2000)
                return status;
            h *= 0.5;
            continue;
        }
        Frame *free_frame = old;
        old = curr;
        curr = next;
        next = free_frame;
        t = h == left ? event_end[event] : t + h;
        ++out->steps;
        if (out->steps > 20000)
            return UNRESOLVED;
        prev_h = h;
        h = fmin(max_step, h * 1.6);
    }
    run->old = old;
    run->curr = curr;
    run->next = next;
    ++run->event;
    if (t == run->seconds)
        return finish(curr, &w->bath, run->initial, out);
    return MORE;
}

int strip_solve(void *workspace, size_t bytes, const double *amounts, int count, double temperature,
                int seconds, double max_step, double tolerance, StripResult *out) {
    Cursor run;
    int status = begin(&run, workspace, bytes, amounts, count, temperature, seconds, max_step,
                       tolerance, out);
    while (status == MORE)
        status = advance_event(&run);
    return status;
}

#ifdef ATLAS_WASM
// One worker owns this instance. No allocation, files or host imports.
static Work storage;
static Cursor cursor;
static double formula[N_AMOUNTS];
static StripResult output;
static int state = INVALID;
_Static_assert(sizeof(StripResult) == 212 * sizeof(double), "unexpected result ABI");

double *strip_inputs(void) { return formula; }
// This maximum over accepted steps is nondecreasing. A prefix can rule out
// the primary screen early, but only strip_result can expose a complete run.
double strip_consumption(void) { return state == MORE || state == OK ? output.max_depletion : NAN; }
int strip_begin(int seconds, int refined) {
    state = INVALID;
    if (refined != 0 && refined != 1)
        return state;
    state = begin(&cursor, &storage, sizeof(storage), formula, N_AMOUNTS, TEMP_C, seconds,
                  refined ? REFINED_STEP : PORTABLE_STEP, PORTABLE_TOLERANCE, &output);
    return state;
}
int strip_advance(void) {
    if (state != MORE)
        return INVALID;
    state = advance_event(&cursor);
    return state;
}
const StripResult *strip_result(void) { return state == OK ? &output : NULL; }
#endif
