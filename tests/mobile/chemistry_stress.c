#include "chemistry.h"
#include "model.h"
#include <math.h>
#include <assert.h>
#include <stdio.h>
int main(void) {
    double worst = 0., residual = 0.;
    for (int i = 0; i <= 128; i++)
        for (int j = 0; j <= 128; j++) {
            Bath bath;
            double g[N_AMOUNTS] = {1.5 + i / 128., j / 512., 0, 100, 1.53, .5, 0};
            assert(prepare_bath(g, N_AMOUNTS, 20, &bath) == OK);
            Surface s = surface(&bath, &bath.spec, bath.c);
            assert(s.theta + s.theta_halide <= 1. && s.kappa > 0 && s.lambda > 0);
            assert(isfinite(s.saturation));
            // Dry-film initialization, near-unit gelatin occupancy. A naive
            // subtraction loses more than a Newton step on some platforms.
            double power = exp(2.302585092994045684 * 5.5);
            const double gel = 0.181035236479;
            double bound = gel / (1 + power * bath.eq.weight[GELATIN][1]);
            double c[NC] = {5e-10, 5e-10,
                            5e-10, 5e-10,
                            5e-10, 5e-10,
                            5e-10, bound + bath.eq.inverse_gamma * (1 / power - WATER_KW * power)};
            Speciation sp;
            assert(speciate(&bath.eq, c, gel, 5.5, &sp) == OK);
            assert(fabs(sp.residual / sp.beta) <= 1e-12);
            worst = fmax(worst, fabs(bath.charge));
            residual = fmax(residual, fabs(bath.ionic_residual));
        }
    printf("16641 full-grid states, charge %.12g, ionic %.12g\n", worst, residual);
    return 0;
}
