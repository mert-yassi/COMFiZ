// COMFiZ with U_sigma and W_0 stored with the key, run by run_precomputed.sh. Head,
// Key and Loop are the parts of COMFiZ.c; Key runs outside the timed region.
#define _POSIX_C_SOURCE 199309L // needed for clock_gettime
#include <stdio.h>
#include <time.h>

#include "gadgets.h"
#include "utils.h"
#include "COMFiZ.h"
#include "COMFiZ_gadgets.h"

typedef struct {
    maskedb_t mu_f, Rmu_q54;
} head_t;

// stored with the key: U_sigma as two arithmetic words, and W_0
typedef struct {
    maskeda_t Usig_ah, Usig_al;
    maskedb_t W0_q62;
} sig_key_t;

static void Head(head_t *hd, maskedb_t mu_fpr) {
    SecFprToInt128(hd->mu_f, hd->Rmu_q54, mu_fpr);
}

static void Key(sig_key_t *k, maskedb_t sigma_fpr) {
    maskedb_t Usig_q62, Usig_bh, P_bh, P_bl;
    maskeda_t P_ah, P_al;
    size_t i;

    SecFxpInv(Usig_q62, sigma_fpr);

    for (i = 0; i < MASKSIZE; i++) Usig_bh[i] = 0;
    B2A128(k->Usig_ah, k->Usig_al, Usig_bh, Usig_q62, MASKSIZE);

    for (i = 0; i < MASKSIZE; i++) {
        uint64_t p_h, p_l;

        Mult128(&p_h, &p_l, k->Usig_al[i], ASTAR_Q62);
        P_ah[i] = p_h + k->Usig_ah[i] * ASTAR_Q62;
        P_al[i] = p_l;
    }
    A2B128(P_bh, P_bl, P_ah, P_al, MASKSIZE);
    for (i = 0; i < MASKSIZE; i++)
        k->W0_q62[i] = (P_bh[i] << 2) ^ (P_bl[i] >> 62);
}

static void Loop(maskedb_t sample, head_t *hd, sig_key_t *k) {
    maskedb_t accept;
    size_t i;

    while (1) {
        maskedb_t z, z_q54, T_q54, Thi_bh, G_q54, Ghi_bh, X_q54;
        maskedb_t Q_bh, Q_bl, E_bh, E_bl;
        maskeda_t T_ah, T_al, Q_ah, Q_al, G_ah, G_al, E_ah, E_al;
        maskeda_t Cz0_ah, Cz0_al;

        SecBaseSampler(z, Cz0_ah, Cz0_al);

        for (i = 0; i < MASKSIZE; i++) z_q54[i] = z[i] << 54;
        SecSub(T_q54, z_q54, hd->Rmu_q54, MASKSIZE);
        SecNeg(Thi_bh, T_q54, 63);
        B2A128(T_ah, T_al, Thi_bh, T_q54, MASKSIZE);
        SecMult128(Q_ah, Q_al, T_ah, T_al, k->Usig_ah, k->Usig_al);
        A2B128(Q_bh, Q_bl, Q_ah, Q_al, MASKSIZE);
        for (i = 0; i < MASKSIZE; i++)
            G_q54[i] = (Q_bh[i] << 2) ^ (Q_bl[i] >> 62);

        SecNeg(Ghi_bh, G_q54, 63);
        B2A128(G_ah, G_al, Ghi_bh, G_q54, MASKSIZE);
        SecSqr128(E_ah, E_al, G_ah, G_al);
        for (i = 0; i < MASKSIZE; i++) {
            const uint64_t borrow = (uint64_t)(E_al[i] < Cz0_al[i]);
            E_ah[i] = E_ah[i] - Cz0_ah[i] - borrow;
            E_al[i] = E_al[i] - Cz0_al[i];
        }
        A2B128(E_bh, E_bl, E_ah, E_al, MASKSIZE);
        for (i = 0; i < MASKSIZE; i++)
            X_q54[i] = (E_bh[i] << 9) ^ (E_bl[i] >> 55);

        if (SecFxpBerExp(accept, X_q54, k->W0_q62)) {
            SecAdd(sample, z, hd->mu_f, MASKSIZE);
            RefreshXOR_64(sample, sample, MASKSIZE);
            return;
        }
    }
}

// inputs as in apps/main.c
static void DrawInputs(maskedb_t mu, maskedb_t sigma) {
    MaskB(mu, (rand64() % 0x40C3880000000000));
    MaskB(sigma, ((rand64() % 2443951759977325) + 0x3FF47201BF2577E7));
}

static double elapsed(struct timespec t0, struct timespec t1) {
    return (double)(t1.tv_sec - t0.tv_sec) * 1e6 + (double)(t1.tv_nsec - t0.tv_nsec) / 1e3;
}

int main(void) {
    static maskedb_t mu[BATCH_SIZE];
    static sig_key_t k[BATCH_SIZE];
    maskedb_t sigma, out;
    head_t hd;
    struct timespec t0, t1;
    double runs[BATCHES];
    size_t b, j;

    for (b = 0; b < BATCHES; b++) {
        for (j = 0; j < BATCH_SIZE; j++) {
            DrawInputs(mu[j], sigma);
            Key(&k[j], sigma);
        }

        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t0);
        for (j = 0; j < BATCH_SIZE; j++) {
            Head(&hd, mu[j]);
            Loop(out, &hd, &k[j]);
        }
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t1);

        runs[b] = elapsed(t0, t1) / BATCH_SIZE;
    }
    printf("  %-14s %9.2fus   (order %u, median of %d batches of %d calls)\n",
           "COMFiZ-pre", calc_median(runs, BATCHES), (unsigned)MASKORDER, BATCHES, BATCH_SIZE);
    return 0;
}
