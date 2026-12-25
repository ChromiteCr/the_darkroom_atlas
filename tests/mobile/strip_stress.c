// Independent production-size allocation, guard bytes and sanitizers.
#include "strip.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    size_t n = strip_size();
    unsigned char *workspace = malloc(n + 16);
    assert(workspace);
    memset(workspace + n, 0x5a, 16);
    double balance = 0;
    int count = 0;
    for (int i = 0; i <= 4; ++i)
        for (int j = 0; j <= 4; ++j) {
            double g[N_AMOUNTS] = {1.5 + i / 4., j / 16., 0, 100, 1.53, .5, 0};
            StripResult r;
            int seconds = 360 + 120 * ((i + j) % 4);
            assert(strip_solve(workspace, n, g, N_AMOUNTS, 20, seconds, 5, 2e-5, &r) == OK);
            assert(r.discontinuities == seconds / 30);
            assert(r.max_proton_residual <= 4e-13 && r.max_balance < 1e-7);
            assert(r.min_concentration >= 0 && r.min_fraction >= 0 && r.max_fraction <= 1);
            assert(r.bulk[METOL] < 2 * g[0] / 344.39 && r.bulk[BROMIDE] > g[1] / 119);
            for (int k = 0; k < 16; k++)
                assert(workspace[n + k] == 0x5a);
            ++count;
            balance = fmax(balance, r.max_balance);
        }
    free(workspace);
    printf("%d finite strips, maximum balance %.12g mol/L um\n", count, balance);
    return 0;
}
