// Portable specialization of D1 sections 2.3 and 2.4. No recipe-indexed data.
#include "chemistry.h"
#include <math.h>
#include <string.h>

typedef struct {
    int count, charge, protons;
    double epsilon, pk[MAX_FORMS - 1];
} Acid;
#define ATLAS_ACID_DATA
#include "model.h"

static const double LN10 = 2.302585092994045684;

static void condition(Bath *b) {
    double root = sqrt(b->ionic);
    double debye = SIT_A * root / (1 + SIT_B * root);
    b->eq.inverse_gamma = exp(LN10 * debye);
    for (int f = 0; f < N_FAMILIES; ++f) {
        const Acid *a = &acids[f];
        b->eq.weight[f][0] = 1;
        double cum = 0;
        for (int j = 0; j < a->count - 1; ++j) {
            double pk = a->pk[j] + (2 * (a->charge - j) - 1) * debye + a->epsilon * b->cations;
            b->eq.pka[f][j] = pk;
            cum += pk;
            b->eq.weight[f][j + 1] = exp(-LN10 * cum);
        }
    }
}

// pH bracket and a maximum of 5 dissociations bound the largest power at
// 10^72.5. Avoid 16 exponentials per Newton iteration using a shared power basis.
void moments(const Equilibrium *eq, const double c[NC], double gel, double ph, Speciation *s) {
    double power[MAX_FORMS];
    power[0] = 1;
    power[1] = exp(LN10 * ph);
    for (int j = 2; j < MAX_FORMS; ++j)
        power[j] = power[j - 1] * power[1];
    s->ph = ph;
    s->h = eq->inverse_gamma / power[1];
    s->oh = WATER_KW * eq->inverse_gamma * power[1];
    double excess = s->h - s->oh, buffer = s->h + s->oh;
    // Fixed supported topology: 3, 2, 3, 6 and 2 forms. The generator
    // rejects other state counts and proton offsets. The pairwise identity
    // Var(n) = sum_{i<j} alpha_i alpha_j (i-j)^2 avoids cancellation.
    for (int f = 0; f < N_FAMILIES; ++f) {
        double *alpha = s->fraction[f];
        double mean, variance;
        double a = power[1] * eq->weight[f][1];
        if (f == BORATE || f == GELATIN) {
            double inv = 1 / (1 + a);
            alpha[0] = inv;
            alpha[1] = a * inv;
            mean = f == BORATE ? -alpha[1] : alpha[0];
            variance = alpha[0] * alpha[1];
        } else if (f == SULFITE || f == METOL) {
            double b = power[2] * eq->weight[f][2];
            double inv = 1 / (1 + a + b);
            alpha[0] = inv;
            alpha[1] = a * inv;
            alpha[2] = b * inv;
            mean = f == METOL ? alpha[0] - alpha[2] : 2 * alpha[0] + alpha[1];
            variance = alpha[1] * (alpha[0] + alpha[2]) + 4 * alpha[0] * alpha[2];
        } else {
            double sum = 0, first = 0;
            for (int j = 0; j < 6; ++j) {
                alpha[j] = power[j] * eq->weight[f][j];
                sum += alpha[j];
                first -= alpha[j] * j;
            }
            double inv = 1 / sum;
            mean = first * inv;
            variance = 0;
            for (int j = 0; j < 6; ++j) {
                alpha[j] *= inv;
                double d = j + mean;
                variance += alpha[j] * d * d;
            }
        }
        s->mean[f] = mean;
        s->variance[f] = variance;
        double total = (f == GELATIN) ? gel : c[f];
        buffer += total * variance;
        if (f != GELATIN)
            excess += total * mean;
        else if (alpha[1] < 0.5 && gel > 0) {
            // Nearly protonated dry film. Subtract the two large totals
            // first, then count only the small deprotonated fraction.
            // Otherwise one ulp in TOTH can exceed a 1e-12 pH step.
            excess += (gel - c[TOTH]) - gel * alpha[1];
        } else
            excess += gel * mean - c[TOTH];
    }
    s->residual = excess;
    s->beta = LN10 * buffer;
}

int speciate(const Equilibrium *eq, const double c[NC], double gelatin, double guess,
             Speciation *out) {
    double lo = 0, hi = 14.5;
    if (!isfinite(guess) || !isfinite(gelatin) || gelatin < 0)
        return INVALID;
    for (int i = 0; i < NC; ++i)
        if (!isfinite(c[i]) || (i != TOTH && c[i] < 0))
            return INVALID;
    double ph = fmin(hi, fmax(lo, guess));
    for (int iter = 0; iter < 64; ++iter) {
        moments(eq, c, gelatin, ph, out);
        if (!(out->beta > 0) || !isfinite(out->beta))
            return EQUILIBRIUM;
        double step = out->residual / out->beta;
        if (fabs(step) <= 1e-12 && fabs(out->residual) <= 1e-12)
            return OK;
        if (step > 0)
            lo = ph;
        else
            hi = ph;
        double trial = ph + step;
        ph = trial > lo && trial < hi ? trial : 0.5 * (lo + hi);
    }
    return EQUILIBRIUM;
}

static double ionic_strength(Bath *b) {
    const Speciation *s = &b->spec;
    double both = b->cations + 4 * b->sulfate + b->c[BROMIDE] + s->h + s->oh;
    // Independent electroneutrality including both strong ions and the sulfate
    // counterion. Proton excess and spectator charge are different quantities.
    double net = b->cations - 2 * b->sulfate - b->c[BROMIDE] + s->h - s->oh;
    for (int f = 0; f < GELATIN; ++f) {
        for (int j = 0; j < acids[f].count; ++j) {
            double z = acids[f].charge - j;
            double value = b->c[f] * s->fraction[f][j];
            net += value * z;
            both += value * z * z;
        }
    }
    b->charge = net;
    return 0.5 * both;
}

int prepare_bath(const double *g, int count, double temperature, Bath *b) {
    if (!b || !g || count != N_AMOUNTS || !isfinite(temperature))
        return INVALID;
    memset(b, 0, sizeof(*b));
    for (int i = 0; i < N_AMOUNTS; ++i)
        if (!isfinite(g[i]) || g[i] < 0)
            return INVALID;
    if (g[G_METOL] == 0 && g[G_HQ] == 0)
        return NO_AGENT;
    if (g[G_HQ] != 0 || g[G_OXIDE] != 0 || g[G_SULFITE] != STOCK_SULFITE ||
        g[G_BORAX] != STOCK_BORAX || g[G_DTPA] != STOCK_DTPA || temperature != TEMP_C)
        return UNSUPPORTED;
    if (g[G_METOL] < 1.5 || g[G_METOL] > 2.5 || g[G_KBR] > 0.250)
        return OUTSIDE_RANGE;

    double borax = g[G_BORAX] / MW_BORAX;
    b->sulfate = g[G_METOL] / MW_METOL;
    b->c[SULFITE] = g[G_SULFITE] / MW_SULFITE;
    b->c[BORATE] = 4 * borax;
    b->c[METOL] = 2 * b->sulfate;
    b->c[DTPA] = g[G_DTPA] / MW_DTPA;
    b->c[BROMIDE] = g[G_KBR] / MW_KBR;
    if (g[G_KBR] > 0 && b->c[BROMIDE] == 0)
        return INVALID;
    b->c[TOTH] = 2 * b->sulfate - 2 * borax;
    b->cations = 2 * borax + b->c[BROMIDE] + 2 * b->c[SULFITE];

    // Follow working_solution's fixed point, including the last re-solve at
    // the converged ionic strength. Local cells retain those mixed constants.
    b->ionic = b->cations;
    double guess = 7;
    int converged = 0;
    for (int i = 0; i <= 100; ++i) {
        condition(b);
        int status = speciate(&b->eq, b->c, 0, guess, &b->spec);
        if (status)
            return status;
        guess = b->spec.ph;
        double next = ionic_strength(b);
        b->ionic_residual = next - b->ionic;
        if (converged) {
            if (!(fabs(b->charge) < 1e-9 && fabs(b->ionic_residual) < IONIC_TOL))
                return EQUILIBRIUM;
            b->barrier = GEL_BARRIER / sqrt(b->ionic);
            return OK;
        }
        converged = fabs(b->ionic_residual) < IONIC_TOL;
        b->ionic = next;
    }
    return EQUILIBRIUM;
}

Surface surface(const Bath *b, const Speciation *sp, const double c[NC]) {
    // Hydroquinone is absent. There is one ETA, no regenerator and no
    // regeneration supply. The oxidized ETA still blocks adsorption sites.
    Surface r;
    r.active = sp->fraction[METOL][2] * c[METOL];
    r.free_sulfite = sp->fraction[SULFITE][2] * c[SULFITE];
    double loaded = K_ADS * r.active;
    double halide = K_BR * c[BROMIDE] + K_I * c[IODIDE];
    double sites = 1 + loaded * (1 + K_ET / K_DES) + halide;
    r.theta = loaded / sites;
    r.theta_halide = halide / sites;
    r.kappa = K_ET * r.theta;
    r.lambda = LAMBDA0 * r.theta * exp(-b->barrier - HALIDE_BARRIER * r.theta_halide);
    double br = c[BROMIDE];
    r.saturation =
        C_SAT_REF * pow(r.free_sulfite / 0.1, SO3_EXP) * pow(1e-3 / sqrt(br * br + 1e-10), BR_EXP);
    r.sulfite_cost = 0.5 * r.free_sulfite / (r.free_sulfite + SULFONATION);
    // Stable softplus, including the exhausted-sulfite limit.
    double width = 1e-3 * r.saturation, x = r.saturation - c[SILVER];
    double soft = width > 0 ? fmax(0, x) + width * log1p(exp(-fabs(x) / width)) : 0;
    r.dissolution = K_DISS * soft;
    r.deposition = K_PD * c[SILVER];
    return r;
}

double hazard(const Bath *b, double size) {
    if (size == 0)
        return FOG_RATIO;
    if (size >= N_SAT)
        return FOG_RATIO + pow(size / N_SAT, SIZE_EXP);
    double free_sulfite = b->c[SULFITE] * b->spec.fraction[SULFITE][2];
    return FOG_RATIO + exp(-LATENT_BARRIER * (N_SAT - size) - ATTRITION * free_sulfite);
}

void sources(double cost, double developed, double dissolved, double deposited, double delta[NC]) {
    double electrons = developed + deposited;
    double soluble = dissolved - deposited;
    delta[METOL] = -0.5 * electrons;
    delta[SULFITE] = -cost * electrons - LIGANDS * soluble;
    delta[BORATE] = delta[DTPA] = 0;
    delta[BROMIDE] = (1 - IODIDE_FRACTION) * developed + dissolved;
    delta[IODIDE] = IODIDE_FRACTION * developed;
    delta[SILVER] = soluble;
    delta[TOTH] = (1 - cost) * electrons;
}

int react(double c[NC], double cost, double developed, double dissolved, double deposited) {
    if (!(cost >= 0 && cost <= 0.5 && developed >= 0 && dissolved >= 0 && deposited >= 0))
        return INVALID;
    double delta[NC];
    sources(cost, developed, dissolved, deposited, delta);
    for (int i = 0; i < NC; ++i) {
        if (!isfinite(c[i] + delta[i]) || (i != TOTH && c[i] < 0))
            return INVALID;
        if (i != TOTH && c[i] + delta[i] < 0)
            return EXHAUSTED;
    }
    for (int i = 0; i < NC; ++i)
        c[i] += delta[i];
    return OK;
}
