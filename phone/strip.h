#ifndef ATLAS_STRIP_H
#define ATLAS_STRIP_H

#include "chemistry.h"
#include <stddef.h>

enum { COLUMNS = 36 };

// Per-column outputs are in the original physical order (fog last).
// All fields are binary64, including counters, for the portable ABI.
typedef struct {
    double density[COLUMNS], silver[COLUMNS], halide[COLUMNS], dissolved[COLUMNS];
    double physical[COLUMNS], bulk[NC], residual[NC];
    double ph, min_concentration, max_proton_residual, min_fraction, max_fraction;
    double max_balance, max_silver_error, max_depletion, max_curvature;
    double steps, refinements, discontinuities, iterations;
    double ionic, charge, ionic_residual;
} StripResult;

size_t strip_size(void);
int strip_solve(void *workspace, size_t bytes, const double *amounts, int count, double temperature,
                int seconds, double max_step, double tolerance, StripResult *result);
#endif
