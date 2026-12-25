#include "chemistry.h"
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
            worst = fmax(worst, fabs(bath.charge));
            residual = fmax(residual, fabs(bath.ionic_residual));
        }
    printf("16641 full-grid states, charge %.12g, ionic %.12g\n", worst, residual);
    return 0;
}
