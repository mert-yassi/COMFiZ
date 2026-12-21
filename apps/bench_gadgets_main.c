#define _POSIX_C_SOURCE 199309L // needed for clock_gettime
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

// One gadget per binary.
#if (defined(BENCH_SECFXPINV) + defined(BENCH_SECFXPEXP) + defined(BENCH_SECFXPPOLYEXP) \
   + defined(BENCH_SECFXPPOLYEXPQ) + defined(BENCH_SECFXPBEREXP) + defined(BENCH_SECFPRINVNR) \
   + defined(BENCH_SECAPPROXEXP) + defined(BENCH_SECFPRBEREXP)) != 1
#error "define exactly one BENCH_ directive"
#endif

// A binary links one tree only, since both define the same primitives.
#if defined(BENCH_SECFPRINVNR) || defined(BENCH_SECAPPROXEXP) || defined(BENCH_SECFPRBEREXP)
#define BENCH_SIDE_FPR
#endif

#ifdef BENCH_SIDE_FPR
#include "secfpr.h"
#include "fpr_gadgets.h"
#include "fpr_modify.h"
#else
#include "COMFiZ_gadgets.h"
#endif
#include "gadgets.h"
#include "utils.h"

// Inputs: x in [0, ln 2) for the exponentials, x in [0, 61.66) for BerExp, sigma' in
// [sigma_min, sigma_max], ccs = sigma_min / sigma', and W_0 = ccs / K in Q62.
#define LN2_D       0.6931471805599453
#define SIGMA_MIN_D 1.2778336969128337
#define B_X_D       61.66
#define INV_K_D     1.207497067763072
#define TWO_P54     18014398509481984.0
#define TWO_P62     4611686018427387904.0
#define TWO_P63     9223372036854775808.0

// uniform in [0, 1)
static inline double unit(void) {
    return (double)(rand64() >> 11) / 9007199254740992.0;
}

static inline uint64_t sigma_bits(void) {
    return (rand64() % 2443951759977325UL) + 0x3FF47201BF2577E7UL;
}

static inline double ccs(uint64_t sigma) {
    double sigma_d;
    memcpy(&sigma_d, &sigma, sizeof(sigma_d));
    return SIGMA_MIN_D / sigma_d;
}

static double elapsed(struct timespec t0, struct timespec t1) {
    return (double)(t1.tv_sec - t0.tv_sec) * 1e6 + (double)(t1.tv_nsec - t0.tv_nsec) / 1e3;
}

// prepare(j) masks the inputs of call j outside the timed region; run(j) makes the call.
static maskedb_t out1;

#if defined(BENCH_SECFXPINV)
#define BENCH_NAME "SecFxpInv"
static maskedb_t a1[BATCH_SIZE];
static void prepare(size_t j) {
    MaskB(a1[j], sigma_bits());
}
static void run(size_t j) {
    SecFxpInv(out1, a1[j]);
}

#elif defined(BENCH_SECFPRINVNR)
#define BENCH_NAME "SecFprInvNR"
static maskedb_t a1[BATCH_SIZE];
static void prepare(size_t j) {
    MaskB(a1[j], sigma_bits());
}
static void run(size_t j) {
    SecFprInvNR(out1, a1[j]);
}

#elif defined(BENCH_SECFXPEXP)
#define BENCH_NAME "SecFxpExp"
static maskedb_t a1[BATCH_SIZE], a2[BATCH_SIZE];
static void prepare(size_t j) {
    const double ccs_d = ccs(sigma_bits());
    MaskB(a1[j], (uint64_t)(LN2_D * unit() * TWO_P62));
    MaskB(a2[j], (uint64_t)(ccs_d * INV_K_D * TWO_P62));
}
static void run(size_t j) {
    SecFxpExp(out1, a1[j], a2[j]);
}

#elif defined(BENCH_SECFXPPOLYEXP) || defined(BENCH_SECFXPPOLYEXPQ)
// Falcon's fixed-point ApproxExp, with the B2A of TCHES 2018 or CHES 2014
#ifdef BENCH_SECFXPPOLYEXP
#define BENCH_NAME "SecFxpPolyExp"
#define POLY_EXP   SecFxpPolyExp
#else
#define BENCH_NAME "SecFxpPolyExpQ"
#define POLY_EXP   SecFxpPolyExpQuad
#endif
static maskedb_t a1[BATCH_SIZE], a2[BATCH_SIZE];
static void prepare(size_t j) {
    const double ccs_d = ccs(sigma_bits());
    MaskB(a1[j], (uint64_t)(LN2_D * unit() * TWO_P62));
    MaskB(a2[j], (uint64_t)(ccs_d * TWO_P63));
}
static void run(size_t j) {
    POLY_EXP(out1, a1[j], a2[j]);
}

#elif defined(BENCH_SECAPPROXEXP)
#define BENCH_NAME "SecApproxExp"
static maskedb_t a1[BATCH_SIZE], a2[BATCH_SIZE];
static void prepare(size_t j) {
    const double ccs_d = ccs(sigma_bits());
    MaskB(a1[j], double_to_bits(LN2_D * unit()));
    MaskB(a2[j], double_to_bits(ccs_d));
}
static void run(size_t j) {
    SecApproxExp(out1, a1[j], a2[j]);
}

#elif defined(BENCH_SECFXPBEREXP)
#define BENCH_NAME "SecFxpBerExp"
static maskedb_t a1[BATCH_SIZE], a2[BATCH_SIZE];
static void prepare(size_t j) {
    const double ccs_d = ccs(sigma_bits());
    MaskB(a1[j], (uint64_t)(B_X_D * unit() * TWO_P54));
    MaskB(a2[j], (uint64_t)(ccs_d * INV_K_D * TWO_P62));
}
static void run(size_t j) {
    SecFxpBerExp(out1, a1[j], a2[j]);
}

#elif defined(BENCH_SECFPRBEREXP)
#define BENCH_NAME "SecFprBerExp"
static maskedb_t a1[BATCH_SIZE], a2[BATCH_SIZE], a3[BATCH_SIZE];
static void prepare(size_t j) {
    const double ccs_d = ccs(sigma_bits());
    MaskB(a1[j], double_to_bits(B_X_D * unit()));
    MaskB(a2[j], double_to_bits(ccs_d));
    MaskB(a3[j], rand64());
}
static void run(size_t j) {
    SecFprBerExp(out1, a1[j], a2[j], a3[j]);
}
#endif

// Median over BATCHES batches of the time per call, as in apps/main.c.
int main(void) {
    struct timespec t0, t1;
    double runs[BATCHES];
    size_t b, j;

    for (b = 0; b < BATCHES; b++) {
        for (j = 0; j < BATCH_SIZE; j++) prepare(j);

        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t0);
        for (j = 0; j < BATCH_SIZE; j++) run(j);
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t1);

        runs[b] = elapsed(t0, t1) / BATCH_SIZE;
    }
#if BATCH_SIZE == 1
    printf("  %-14s %9.2fus   (order %u, median of %d calls)\n",
           BENCH_NAME, calc_median(runs, BATCHES), (unsigned)MASKORDER, BATCHES);
#else
    printf("  %-14s %9.2fus   (order %u, median of %d batches of %d calls)\n",
           BENCH_NAME, calc_median(runs, BATCHES), (unsigned)MASKORDER, BATCHES, BATCH_SIZE);
#endif

    return 0;
}
