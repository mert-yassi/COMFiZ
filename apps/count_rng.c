// Random words drawn per call of each sampler and gadget, built by run_count_rng.sh
// with -DCOUNT_RNG. The masking of the inputs is not counted.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gadgets.h"
#include "utils.h"

#ifdef SAMPLER_COMFIZ
#include "COMFiZ.h"
#include "COMFiZ_gadgets.h"
#define SAMPLER COMFiZ
#define NAME    "COMFiZ"
#else
#include "secfpr.h"
#define SAMPLER SamplerZ
#ifdef BPTBC24_NR
#define NAME    "BPTBC24+NR"
#else
#define NAME    "BPTBC24"
#endif
#endif

// Input ranges of apps/main.c and apps/bench_gadgets_main.c
#define LN2_D       0.6931471805599453
#define SIGMA_MIN_D 1.2778336969128337
#define B_X_D       61.66
#define INV_K_D     1.207497067763072
#define TWO_P54     18014398509481984.0
#define TWO_P62     4611686018427387904.0

extern uint64_t rand64_calls;

static unsigned long calls = 1000;

static double unit(void) {
    return (double)(rand64() >> 11) / 9007199254740992.0;
}

static uint64_t sigma_bits(void) {
    return (rand64() % 2443951759977325UL) + 0x3FF47201BF2577E7UL;
}

static double ccs(uint64_t sigma) {
    double sigma_d;
    memcpy(&sigma_d, &sigma, sizeof(sigma_d));
    return SIGMA_MIN_D / sigma_d;
}

// words of one call, counted after the inputs are masked
#define COUNT(total, call) do { rand64_calls = 0; call; total += rand64_calls; } while (0)

static void report(const char *name, uint64_t total) {
    printf("  %-14s %12.2f words   (order %u, mean of %lu calls)\n",
           name, (double)total / (double)calls, (unsigned)MASKORDER, calls);
}

int main(int argc, char **argv) {
    uint64_t total = 0;
    unsigned long k;

    if (argc > 1) calls = strtoul(argv[1], NULL, 10);
    if (calls == 0) {
        fprintf(stderr, "Usage: %s [calls]\n", argv[0]);
        return EXIT_FAILURE;
    }

    for (k = 0; k < calls; k++) {
        maskedb_t mu, sigma, out;

        MaskB(mu, rand64() % 0x40C3880000000000);
        MaskB(sigma, sigma_bits());
        COUNT(total, SAMPLER(out, mu, sigma));
    }
    report(NAME, total);

#if defined(SAMPLER_COMFIZ)
    uint64_t e = 0, v = 0, b = 0;

    for (k = 0; k < calls; k++) {
        maskedb_t a1, a2, out;
        const double ccs_d = ccs(sigma_bits());

        MaskB(a1, (uint64_t)(LN2_D * unit() * TWO_P62));
        MaskB(a2, (uint64_t)(ccs_d * INV_K_D * TWO_P62));
        COUNT(e, SecFxpExp(out, a1, a2));

        MaskB(a1, sigma_bits());
        COUNT(v, SecFxpInv(out, a1));

        MaskB(a1, (uint64_t)(B_X_D * unit() * TWO_P54));
        MaskB(a2, (uint64_t)(ccs_d * INV_K_D * TWO_P62));
        COUNT(b, (void)SecFxpBerExp(out, a1, a2));
    }
    report("SecFxpExp", e);
    report("SecFxpInv", v);
    report("SecFxpBerExp", b);
#elif !defined(BPTBC24_NR)
    uint64_t e = 0, v = 0, b = 0;

    for (k = 0; k < calls; k++) {
        maskedb_t a1, a2, a3, out;
        const double ccs_d = ccs(sigma_bits());

        MaskB(a1, double_to_bits(LN2_D * unit()));
        MaskB(a2, double_to_bits(ccs_d));
        COUNT(e, SecApproxExp(out, a1, a2));

        MaskB(a1, sigma_bits());
        COUNT(v, SecFprInvNR(out, a1));

        MaskB(a1, double_to_bits(B_X_D * unit()));
        MaskB(a2, double_to_bits(ccs_d));
        MaskB(a3, rand64());
        COUNT(b, (void)SecFprBerExp(out, a1, a2, a3));
    }
    report("SecApproxExp", e);
    report("SecFprInvNR", v);
    report("SecFprBerExp", b);
#endif
    return EXIT_SUCCESS;
}
