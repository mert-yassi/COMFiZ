#define _POSIX_C_SOURCE 199309L // needed for clock_gettime
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

// One sampler per binary; BPTBC24_NR selects the Newton-Raphson reciprocal in SamplerZ.
#if (defined(SAMPLER_COMFIZ) + defined(SAMPLER_BPTBC24)) != 1
#error "define exactly one SAMPLER_ directive"
#endif

#ifdef SAMPLER_COMFIZ
#include "COMFiZ.h"
#define SAMPLER_NAME "COMFiZ"
#define SAMPLER_RUN  COMFiZ
#else
#include "secfpr.h"
#define SAMPLER_RUN  SamplerZ
#ifdef BPTBC24_NR
#define SAMPLER_NAME "BPTBC24+NR"
#else
#define SAMPLER_NAME "BPTBC24"
#endif
#endif
#include "gadgets.h"
#include "utils.h"

static double elapsed(struct timespec t0, struct timespec t1) {
    return (double)(t1.tv_sec - t0.tv_sec) * 1e6 + (double)(t1.tv_nsec - t0.tv_nsec) / 1e3;
}

// Median over BATCHES batches of the time per call in a batch of BATCH_SIZE calls.
int main(void) {
    static maskedb_t in1[BATCH_SIZE], in2[BATCH_SIZE];
    maskedb_t out1;
    struct timespec t0, t1;
    double runs[BATCHES];
    size_t b, j;

    for (b = 0; b < BATCHES; b++) {
        // binary64 inputs mu in [0, 10000) and sigma' in [sigma_min, sigma_max], masked
        // outside the timed region
        for (j = 0; j < BATCH_SIZE; j++) {
            MaskB(in1[j], (rand64()%0x40C3880000000000));
            MaskB(in2[j], ((rand64()%2443951759977325) + 0x3FF47201BF2577E7));
        }

        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t0);
        for (j = 0; j < BATCH_SIZE; j++)
            SAMPLER_RUN(out1, in1[j], in2[j]);
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t1);

        runs[b] = elapsed(t0, t1) / BATCH_SIZE;
    }
    printf("  %-14s %9.2fus   (order %u, median of %d batches of %d calls)\n",
           SAMPLER_NAME, calc_median(runs, BATCHES), (unsigned)MASKORDER, BATCHES, BATCH_SIZE);

    return 0;
}
