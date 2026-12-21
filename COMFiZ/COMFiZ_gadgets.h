#ifndef COMFIZ_GADGETS_H
#define COMFIZ_GADGETS_H

#include <stddef.h>
#include <stdint.h>

#include "gadgets.h"
#include "utils.h"

// alpha*: Q62 constant just below sigma_min / K, with W_0 = alpha* U_sigma / 2^62
#define ASTAR_Q62 0x62C0310A4F066350ULL

void SecNeg(maskedb_t out, maskedb_t in, unsigned pos);
void SecMux(maskedb_t out, maskedb_t x, maskedb_t y, maskedb_t cond);
void SecLessThan(maskedb_t out, maskedb_t a, maskedb_t b);
void SecVarShift(maskedb_t a, maskedb_t s);
void SecFprIrsh128(maskedb_t out_bh, maskedb_t out_bl, maskedb_t in_bh, maskedb_t in_bl, maskeda_t c_a);
void SecFprToInt128(maskedb_t mu_f, maskedb_t Rmu_q54, maskedb_t mu_fpr);
void SecCondAddSub(maskedb_t out, maskedb_t a, maskedb_t v, maskedb_t M);

void RandB(maskedb_t out);
void SecBaseSampler(maskedb_t z, maskeda_t Cz0_ah, maskeda_t Cz0_al);
void SecFxpInv(maskedb_t Usig_q62, maskedb_t sigma_fpr);
void SecFxpExp(maskedb_t Wn_q62, maskedb_t x_q62, maskedb_t W0_q62);
uint64_t SecFxpBerExp(maskedb_t accept, maskedb_t X_q54, maskedb_t W0_q62);

// Baselines for the CORDIC comparison only; COMFiZ itself does not call them.
void SecFxpPolyExp(maskedb_t prob_q62, maskedb_t x_q62, maskedb_t ccs_q63);
void SecFxpPolyExpQuad(maskedb_t prob_q62, maskedb_t x_q62, maskedb_t ccs_q63);

#endif
