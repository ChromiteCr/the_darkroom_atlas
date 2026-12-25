#ifndef ATLAS_CHEMISTRY_H
#define ATLAS_CHEMISTRY_H

// D1 calibration profile at 20 C. All solution concentrations are mol/L.
// TOTH is signed proton excess, never a nonnegative species concentration.
enum { SULFITE, BORATE, METOL, DTPA, BROMIDE, IODIDE, SILVER, TOTH, NC };
enum { GELATIN = 4, N_FAMILIES = 5, MAX_FORMS = 6 };
enum { G_METOL, G_KBR, G_HQ, G_SULFITE, G_BORAX, G_DTPA, G_OXIDE, N_AMOUNTS };
enum Status {
    OK,
    INVALID,
    NO_AGENT,
    UNSUPPORTED,
    OUTSIDE_RANGE,
    EQUILIBRIUM,
    EXHAUSTED,
    BALANCE,
    UNRESOLVED
};

typedef struct {
    double pka[N_FAMILIES][MAX_FORMS - 1];
    double weight[N_FAMILIES][MAX_FORMS]; // cumulative dissociation constants
    double inverse_gamma;
} Equilibrium;

typedef struct {
    double ph, h, oh, beta, residual;
    double fraction[N_FAMILIES][MAX_FORMS];
    double mean[N_FAMILIES], variance[N_FAMILIES];
} Speciation;

typedef struct {
    double c[NC], cations, sulfate, ionic, ionic_residual, charge, barrier;
    Equilibrium eq;
    Speciation spec;
} Bath;

typedef struct {
    double active, free_sulfite, theta, theta_halide, kappa, lambda;
    double saturation, sulfite_cost, dissolution, deposition;
} Surface;

// Complete stock formula in g/L in the order of the G_* enum.
int prepare_bath(const double *amounts, int count, double temperature, Bath *bath);
// Fixed-pH residual and Jacobian for the transport solve. Caller checks bounds.
void moments(const Equilibrium *eq, const double c[NC], double gel, double ph, Speciation *out);
int speciate(const Equilibrium *eq, const double c[NC], double gelatin, double guess,
             Speciation *out);
Surface surface_at(const Bath *b, const double c[NC], double metol_fraction,
                   double sulfite_fraction);
Surface surface(const Bath *bath, const Speciation *sp, const double c[NC]);
double hazard(const Bath *bath, double size);
void sources(double sulfite_cost, double developed, double dissolved, double deposited,
             double delta[NC]);
int react(double c[NC], double sulfite_cost, double developed, double dissolved, double deposited);

#endif
