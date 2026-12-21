#include <stddef.h>
#include <stdint.h>

#include "COMFiZ.h"
#include "COMFiZ_gadgets.h"
#include "gadgets.h"
#include "utils.h"

void COMFiZ(maskedb_t sample, maskedb_t mu_fpr, maskedb_t sigma_fpr) {
    maskedb_t accept, mu_f, Rmu_q54, Usig_q62, Usig_bh, W0_q62;
    maskedb_t P_bh, P_bl;
    maskeda_t Usig_ah, Usig_al, P_ah, P_al;
    size_t i;

    // precomputation
    SecFprToInt128(mu_f, Rmu_q54, mu_fpr);
    SecFxpInv(Usig_q62, sigma_fpr);

    for (i = 0; i < MASKSIZE; i++) Usig_bh[i] = 0;
    B2A128(Usig_ah, Usig_al, Usig_bh, Usig_q62, MASKSIZE);

    for (i = 0; i < MASKSIZE; i++) {
        uint64_t p_h, p_l;

        Mult128(&p_h, &p_l, Usig_al[i], ASTAR_Q62);
        P_ah[i] = p_h + Usig_ah[i] * ASTAR_Q62;
        P_al[i] = p_l;
    }
    A2B128(P_bh, P_bl, P_ah, P_al, MASKSIZE);
    for (i = 0; i < MASKSIZE; i++)
        W0_q62[i] = (P_bh[i] << 2) ^ (P_bl[i] >> 62);

    while (1) {
        maskedb_t z, z_q54, T_q54, Thi_bh, G_q54, Ghi_bh, X_q54;
        maskedb_t Q_bh, Q_bl, E_bh, E_bl;
        maskeda_t T_ah, T_al, Q_ah, Q_al, G_ah, G_al, E_ah, E_al;
        maskeda_t Cz0_ah, Cz0_al;

        // proposal and scaling
        SecBaseSampler(z, Cz0_ah, Cz0_al);

        for (i = 0; i < MASKSIZE; i++) z_q54[i] = z[i] << 54;
        SecSub(T_q54, z_q54, Rmu_q54, MASKSIZE);
        SecNeg(Thi_bh, T_q54, 63);
        B2A128(T_ah, T_al, Thi_bh, T_q54, MASKSIZE);
        SecMult128(Q_ah, Q_al, T_ah, T_al, Usig_ah, Usig_al);
        A2B128(Q_bh, Q_bl, Q_ah, Q_al, MASKSIZE);
        for (i = 0; i < MASKSIZE; i++)
            G_q54[i] = (Q_bh[i] << 2) ^ (Q_bl[i] >> 62);

        // exponent construction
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

        // Bernoulli decision
        if (SecFxpBerExp(accept, X_q54, W0_q62)) {
            SecAdd(sample, z, mu_f, MASKSIZE);
            RefreshXOR_64(sample, sample, MASKSIZE);
            return;
        }
    }
}
