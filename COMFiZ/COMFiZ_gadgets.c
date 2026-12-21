#include <stddef.h>
#include <stdint.h>

#include "COMFiZ_gadgets.h"
#include "gadgets.h"
#include "utils.h"

// L* = round(2^62 ln 2) and L*_inv = round(2^56 / ln 2)
static const uint64_t LSTAR_Q62     = 0x2C5C85FDF473DE6BULL;
static const uint64_t LSTAR_INV_Q56 = 0x0171547652B82FE1ULL;

// A_j = round(2^62 atanh(2^-j)) for j = 1..20; A_j = 2^(62 - j) for j = 21..60
static const uint64_t atanh_table[20] = {
    2533227465661617455ULL, 1177883693488034215ULL,
    579491617566063541ULL,  288606558191708983ULL,
    144162128078953545ULL,  72063458959086026ULL,
    36029530053560535ULL,   18014490136289835ULL,
    9007210708013329ULL,    4503601059027081ULL,
    2251799992642244ULL,    1125899929212246ULL,
    562949956217515ULL,     281474977060181ULL,
    140737488399019ULL,     70368744183125ULL,
    35184372089515ULL,      17592186044501ULL,
    8796093022219ULL,       4398046511105ULL
};

// SecBaseSampler table words P_k: bit k of tL_i, tH_i and tH_i + 1 in bits i,
// 18 + i and 36 + i, where RCDT_i = tH_i 2^36 + tL_i.
static const uint64_t BS_RCDT[36] = {
    0x003F41002FBE2E34ULL, 0x00009F7008616CB7ULL, 0x00005E101FA5487CULL,
    0x0000D9D03E54FFB4ULL, 0x00000E800BA0FCA4ULL, 0x00004A901AA4675CULL,
    0x00002F1003C546FCULL, 0x00000D30034DB4CEULL, 0x00004C6013185CB6ULL,
    0x00000910024420DAULL, 0x00002FC00BF06330ULL, 0x00003E400F907A7BULL,
    0x000038E00E38C433ULL, 0x000012200488B5E0ULL, 0x000015D00574E1CEULL,
    0x0000126004981026ULL, 0x00001090042479DFULL, 0x00000CB0032C6950ULL,
    0x000002D000B472F2ULL, 0x000009500254799FULL, 0x00000BF002FC357BULL,
    0x00000230008C61F7ULL, 0x0000035000D41562ULL, 0x0000004000102C88ULL,
    0x000007F001FC08FAULL, 0x0000025000943B5AULL, 0x000002F000BC3CABULL,
    0x000001B0006C2967ULL, 0x0000001000040A12ULL, 0x000001D0007416F3ULL,
    0x00000020000810BCULL, 0x0000008000200B39ULL, 0x000000200008160FULL,
    0x000000500014141FULL, 0x0000002000080EFAULL, 0x0000001000040792ULL,
};

// SecBaseSampler decoding words F_i ^ F_{i+1}, F_k = (-k, (k + 1) ^ (-k), C_k),
// with C_k = k^2 C* 2^47 as {hi, lo} and C* = round(2^62 / (2 sigma_max^2)).
static const uint64_t BS_DEC[18][4] = {
    {0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFCULL, 0x000004D3E2F060EEULL, 0xF082800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000179C6931E355ULL, 0x3288800000000000ULL},
    {0x0000000000000003ULL, 0x0000000000000004ULL, 0x0000383D71B2EBDDULL, 0xB69C800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000664CD5756689ULL, 0x7CBE800000000000ULL},
    {0x0000000000000007ULL, 0x0000000000000004ULL, 0x0000358F067F79BAULL, 0x7496800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000D57AC0B4D6CCULL, 0xAEE4800000000000ULL},
    {0x0000000000000003ULL, 0x000000000000000CULL, 0x0000414599CF2C25ULL, 0xDAA0800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0001D876CC1AB600ULL, 0x285A800000000000ULL},
    {0x000000000000000FULL, 0x000000000000000CULL, 0x0000B3F272169026ULL, 0x39EA800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x000065CE6BEB76CFULL, 0xEBB0800000000000ULL},
    {0x0000000000000003ULL, 0x0000000000000004ULL, 0x0003AAE2E6780DBAULL, 0x5F54800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000FF09E4AB5688ULL, 0xE4C6800000000000ULL},
    {0x0000000000000007ULL, 0x0000000000000004ULL, 0x000198CF77997BDBULL, 0x8F4E800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x00009DD910A5CB4CULL, 0xE5CC800000000000ULL},
    {0x0000000000000003ULL, 0x000000000000001CULL, 0x00078C03B54F04F1ULL, 0x4158800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x0000EDD88525DCF1ULL, 0xE032800000000000ULL},
    {0x000000000000001FULL, 0x000000000000001CULL, 0x0001A0D1C13D834DULL, 0x01D2800000000000ULL},
    {0x0000000000000001ULL, 0x0000000000000000ULL, 0x00036F180967C3D5ULL, 0xE678800000000000ULL},
};

// Falcon's ApproxExp coefficients (Q63), in Horner order, for the polynomial baseline.
static const uint64_t APPROXEXP_C[13] = {
    0x00000004741183A3ULL, 0x00000036548CFC06ULL, 0x0000024FDCBF140AULL,
    0x0000171D939DE045ULL, 0x0000D00CF58F6F84ULL, 0x000680681CF796E3ULL,
    0x002D82D8305B0FEAULL, 0x011111110E066FD0ULL, 0x0555555555070F00ULL,
    0x155555555581FF00ULL, 0x400000000002B400ULL, 0x7FFFFFFFFFFF4800ULL,
    0x8000000000000000ULL
};

static uint64_t CORDICAtanhQ62(unsigned i) {
    if (i <= 20) return atanh_table[i - 1];
    return 1ULL << (62 - i);
}

void SecNeg(maskedb_t out, maskedb_t in, unsigned pos) {
    size_t j;
    for (j = 0; j < MASKSIZE; j++) out[j] = 0ULL - ((in[j] >> pos) & 1ULL);
    RefreshXOR_64(out, out, MASKSIZE);
}

void SecMux(maskedb_t out, maskedb_t x, maskedb_t y, maskedb_t cond) {
    size_t j;
    maskedb_t mask, term;

    for (j = 0; j < MASKSIZE; j++) {
        mask[j] = 0ULL - (cond[j] & 1ULL);
    }
    SecAnd(term, mask, y, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) {
        out[j] = x[j] ^ term[j];
    }
    RefreshXOR_64(out, out, MASKSIZE);
}

// SecLessThan: bit 0 of out is one exactly when a < b, the carry out of b + ~a.
void SecLessThan(maskedb_t out, maskedb_t a, maskedb_t b) {
    uint64_t p[MASKSIZE], g[MASKSIZE], t[MASKSIZE], t2[MASKSIZE];
    maskedb_t abar;
    size_t i, j;
    int pow = 1;
    size_t log2km1 = 6;

    for (i = 0; i < MASKSIZE; i++) abar[i] = a[i];
    abar[0] = ~abar[0];

    for (i = 0; i < MASKSIZE; i++) p[i] = b[i] ^ abar[i];
    SecAnd(g, b, abar, MASKSIZE);

    for (j = 0; j < log2km1 - 1; j++) {
        for (i = 0; i < MASKSIZE; i++) t[i] = g[i] << pow;
        SecAnd(t2, t, p, MASKSIZE);
        for (i = 0; i < MASKSIZE; i++) {
            g[i] ^= t2[i];
            t2[i] = p[i] << pow;
        }
        RefreshXOR_64(t2, t2, MASKSIZE);
        SecAnd(t, p, t2, MASKSIZE);
        for (i = 0; i < MASKSIZE; i++) p[i] = t[i];
        pow *= 2;
    }

    for (i = 0; i < MASKSIZE; i++) t[i] = g[i] << pow;
    SecAnd(t2, t, p, MASKSIZE);
    for (i = 0; i < MASKSIZE; i++) g[i] ^= t2[i];

    for (i = 0; i < MASKSIZE; i++) out[i] = g[i] >> 63;
    RefreshXOR_64(out, out, MASKSIZE);
}

void SecVarShift(maskedb_t a, maskedb_t s) {
    size_t j;
    unsigned k;
    maskedb_t t, x;

    for (k = 0; k < 6; k++) {
        const unsigned n = 1U << k;
        SecNeg(t, s, k);
        for (j = 0; j < MASKSIZE; j++) {
            x[j] = a[j] ^ (a[j] >> n);
        }
        SecMux(a, a, x, t);
    }
}

static void RotateRight128(uint64_t *out_h, uint64_t *out_l, uint64_t in_h, uint64_t in_l, unsigned rot) {
    uint64_t h, l;

    rot &= 127U;
    if (rot == 0) {
        h = in_h;
        l = in_l;
    } else if (rot < 64) {
        h = (in_h >> rot) | (in_l << (64U - rot));
        l = (in_l >> rot) | (in_h << (64U - rot));
    } else if (rot == 64) {
        h = in_l;
        l = in_h;
    } else {
        const unsigned r = rot - 64U;
        h = (in_l >> r) | (in_h << (64U - r));
        l = (in_h >> r) | (in_l << (64U - r));
    }

    *out_h = h;
    *out_l = l;
}

void SecFprIrsh128(maskedb_t out_bh, maskedb_t out_bl, maskedb_t in_bh, maskedb_t in_bl, maskeda_t c_a) {
    maskedb_t x_bh, x_bl, m_bh, m_bl, sign;
    maskedb_t y_bh, y_bl, t_bh, t_bl, nm_bh, nm_bl;
    size_t i, j;
    unsigned len;

    for (j = 0; j < MASKSIZE; j++) {
        x_bh[j] = in_bh[j];
        x_bl[j] = in_bl[j];
        m_bh[j] = 0;
        m_bl[j] = 0;
    }
    m_bh[0] = 1ULL << 63;

    for (j = 0; j < MASKSIZE; j++) sign[j] = 0ULL - ((in_bh[j] >> 63) & 1ULL);

    for (i = 0; i < MASKSIZE; i++) {
        const unsigned rot = (unsigned)(c_a[i] & 127ULL);

        for (j = 0; j < MASKSIZE; j++) {
            RotateRight128(&x_bh[j], &x_bl[j], x_bh[j], x_bl[j], rot);
            RotateRight128(&m_bh[j], &m_bl[j], m_bh[j], m_bl[j], rot);
        }
        RefreshXOR_64(x_bh, x_bh, MASKSIZE);
        RefreshXOR_64(x_bl, x_bl, MASKSIZE);
        RefreshXOR_64(m_bh, m_bh, MASKSIZE);
        RefreshXOR_64(m_bl, m_bl, MASKSIZE);
    }

    for (len = 1; len <= 32; len <<= 1) {
        for (j = 0; j < MASKSIZE; j++) {
            m_bl[j] ^= (m_bl[j] >> len) ^ (m_bh[j] << (64U - len));
            m_bh[j] ^= m_bh[j] >> len;
        }
    }
    for (j = 0; j < MASKSIZE; j++) m_bl[j] ^= m_bh[j];

    SecAnd(y_bh, x_bh, m_bh, MASKSIZE);
    SecAnd(y_bl, x_bl, m_bl, MASKSIZE);

    for (j = 0; j < MASKSIZE; j++) {
        nm_bh[j] = m_bh[j];
        nm_bl[j] = m_bl[j];
    }
    nm_bh[0] = ~nm_bh[0];
    nm_bl[0] = ~nm_bl[0];

    SecAnd(t_bh, nm_bh, sign, MASKSIZE);
    SecAnd(t_bl, nm_bl, sign, MASKSIZE);

    SecOr(out_bh, y_bh, t_bh, MASKSIZE);
    SecOr(out_bl, y_bl, t_bl, MASKSIZE);
}

void SecFprToInt128(maskedb_t mu_f, maskedb_t Rmu_q54, maskedb_t mu_fpr) {
    maskedb_t m, e, e_bh, sign_bit, sign_mask, value_sign;
    maskedb_t q_bh, q_bl, zero, sat_bh, sat_bl, sat_bit, dif_bh, dif_bl;
    maskeda_t e_ah, e_al, c_ah, c_al, d_ah, d_al;
    size_t j;

    for (j = 0; j < MASKSIZE; j++) {
        m[j] = (mu_fpr[j] & 0x000FFFFFFFFFFFFFULL) << 10;
        e[j] = (mu_fpr[j] >> 52) & 0x7FFULL;
        e_bh[j] = 0;
    }
    SecNeg(sign_mask, mu_fpr, 63);

    m[0] ^= 1ULL << 62;

    B2A128(e_ah, e_al, e_bh, e, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) {
        uint64_t c_l = 0ULL - e_al[j];
        uint64_t c_h = ~e_ah[j] + (uint64_t)(e_al[j] == 0);

        if (j == 0) {
            const uint64_t s = c_l + 1095ULL;
            c_h += (uint64_t)(s < c_l);
            c_l = s;
        }
        c_ah[j] = c_h;
        c_al[j] = c_l;
    }

    for (j = 0; j < MASKSIZE; j++) {
        m[j] ^= sign_mask[j];
        sign_bit[j] = sign_mask[j] & 1ULL;
    }
    RefreshXOR_64(sign_bit, sign_bit, MASKSIZE);
    SecAdd(m, m, sign_bit, MASKSIZE);

    SecNeg(value_sign, m, 63);

    for (j = 0; j < MASKSIZE; j++) zero[j] = 0;
    SecFprIrsh128(q_bh, q_bl, m, zero, c_al);

    for (j = 0; j < MASKSIZE; j++) {
        uint64_t d_l = 0ULL - c_al[j];
        uint64_t d_h = ~c_ah[j] + (uint64_t)(c_al[j] == 0);

        if (j == 0) {
            const uint64_t s = d_l + 127ULL;
            d_h += (uint64_t)(s < d_l);
            d_l = s;
        }
        d_ah[j] = d_h;
        d_al[j] = d_l;
    }
    A2B128(sat_bh, sat_bl, d_ah, d_al, MASKSIZE);

    for (j = 0; j < MASKSIZE; j++) {
        sat_bit[j] = sat_bh[j] >> 63;
        dif_bh[j] = q_bh[j] ^ value_sign[j];
        dif_bl[j] = q_bl[j] ^ value_sign[j];
    }
    RefreshXOR_64(sat_bit, sat_bit, MASKSIZE);
    SecMux(q_bh, q_bh, dif_bh, sat_bit);
    SecMux(q_bl, q_bl, dif_bl, sat_bit);

    for (j = 0; j < MASKSIZE; j++) {
        Rmu_q54[j] = q_bl[j] & ((1ULL << 54) - 1ULL);
        mu_f[j] = (q_bl[j] >> 54) ^ (q_bh[j] << 10);
    }
    RefreshXOR_64(Rmu_q54, Rmu_q54, MASKSIZE);
    RefreshXOR_64(mu_f, mu_f, MASKSIZE);
}

void SecCondAddSub(maskedb_t out, maskedb_t a, maskedb_t v, maskedb_t M) {
    maskedb_t u, y;
    size_t i;

    for (i = 0; i < MASKSIZE; i++)
        u[i] = a[i] ^ M[i];

    SecAdd(y, u, v, MASKSIZE);

    for (i = 0; i < MASKSIZE; i++)
        out[i] = y[i] ^ M[i];
}

// RandB: uniform shares, so the shared value is uniform and never formed.
void RandB(maskedb_t out) {
    size_t j;
    for (j = 0; j < MASKSIZE; j++) out[j] = rand64();
}

#define BS_LO  0x000000000003FFFFULL  // bits 0..17
#define BS_HI  0x003FFFFFFFFC0000ULL  // bits 18..53

// SecBaseSampler: masked proposal z and its arithmetic correction C_z0.
void SecBaseSampler(maskedb_t z, maskeda_t Cz0_ah, maskeda_t Cz0_al) {
    maskedb_t uL, uH, beta, U, b, x, y, h, zneg, zdelta, C_bh, C_bl;
    size_t j;
    unsigned k, i;

    // u = uH 2^36 + uL from bits 0..35 of uL and uH, beta from bit 63 of uL
    RandB(uL);
    RandB(uH);
    for (j = 0; j < MASKSIZE; j++) beta[j] = uL[j] >> 63;

    // borrows of u - RCDT_i: b = (U_k & P_k) ^ P_k ^ SecAnd(U_k ^ ~P_k, b)
    for (k = 0; k < 36; k++) {
        const uint64_t P = BS_RCDT[k];

        for (j = 0; j < MASKSIZE; j++)
            U[j] = (BS_LO & (0ULL - ((uL[j] >> k) & 1ULL)))
                 ^ (BS_HI & (0ULL - ((uH[j] >> k) & 1ULL)));

        if (k == 0) {
            for (j = 0; j < MASKSIZE; j++) b[j] = 0;
        } else {
            for (j = 0; j < MASKSIZE; j++) x[j] = U[j];
            x[0] ^= ~P;
            SecAnd(b, x, b, MASKSIZE);
        }
        for (j = 0; j < MASKSIZE; j++) b[j] ^= U[j] & P;
        b[0] ^= P;
    }

    // h = bH0 ^ SecAnd(bL, Refresh(bH0 ^ bH1)) = 2^z0 - 1
    for (j = 0; j < MASKSIZE; j++) {
        x[j] = b[j] & BS_LO;
        y[j] = ((b[j] >> 18) ^ (b[j] >> 36)) & BS_LO;
    }
    RefreshXOR_64(y, y, MASKSIZE);
    SecAnd(h, x, y, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) h[j] ^= (b[j] >> 18) & BS_LO;

    // (zneg, zdelta, C_z0) = F_0 ^ XOR_i h_i (F_i ^ F_{i+1}), with F_0 = (0, 1, 0)
    for (j = 0; j < MASKSIZE; j++) {
        zneg[j] = zdelta[j] = C_bh[j] = C_bl[j] = 0;
        for (i = 0; i < 18; i++) {
            const uint64_t m = 0ULL - ((h[j] >> i) & 1ULL);

            zneg[j] ^= m & BS_DEC[i][0];
            zdelta[j] ^= m & BS_DEC[i][1];
            C_bh[j] ^= m & BS_DEC[i][2];
            C_bl[j] ^= m & BS_DEC[i][3];
        }
    }
    zdelta[0] ^= 1ULL;

    // z = z0 + 1 if beta = 1, and -z0 otherwise
    SecMux(z, zneg, zdelta, beta);
    B2A128(Cz0_ah, Cz0_al, C_bh, C_bl, MASKSIZE);
}

void SecFxpInv(maskedb_t Usig_q62, maskedb_t sigma_fpr) {
    size_t j;
    int i;
    maskedb_t Xsig_q62, Y_q62, T;

    for (j = 0; j < MASKSIZE; j++) {
        Xsig_q62[j] = sigma_fpr[j] & 0x000FFFFFFFFFFFFFULL;
        Y_q62[j] = 0;
        T[j] = 0;

        if (j == 0) {
            Xsig_q62[j] |= 0x0010000000000000ULL;
            Y_q62[j] = 1ULL << 62;
        }

        Xsig_q62[j] <<= 10;
    }

    SecSub(Y_q62, Y_q62, Xsig_q62, MASKSIZE);
    RefreshXOR_64(Y_q62, Y_q62, MASKSIZE);

    for (i = 1; i <= 62; i++) {
        maskedb_t Xsig_shift, M, digit;

        for (j = 0; j < MASKSIZE; j++) Xsig_shift[j] = Xsig_q62[j] >> i;
        SecNeg(M, Y_q62, 63);
        M[0] = ~M[0];

        for (j = 0; j < MASKSIZE; j++) {
            digit[j] = M[j] & 1ULL;
            T[j] = (T[j] << 1) ^ digit[j];
        }

        SecCondAddSub(Y_q62, Y_q62, Xsig_shift, M);
        RefreshXOR_64(Y_q62, Y_q62, MASKSIZE);
    }

    for (j = 0; j < MASKSIZE; j++) Usig_q62[j] = T[j] << 1;
    Usig_q62[0] ^= 1ULL;
    RefreshXOR_64(Usig_q62, Usig_q62, MASKSIZE);
}

// Shift indices of the hyperbolic CORDIC: 1..60 with 4, 13 and 40 repeated.
static const unsigned char CORDIC_SCHEDULE[63] = {
     1,  2,  3,  4,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 13, 14, 15, 16, 17, 18, 19, 20,
    21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 40,
    41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60
};

// SecFxpExp: masked hyperbolic CORDIC, Wn_q62 approximates ccs exp(-x).
void SecFxpExp(maskedb_t Wn_q62, maskedb_t x_q62, maskedb_t W0_q62) {
    size_t j;
    unsigned i;
    maskedb_t W, Z, D, W_shift, A_q62, M;

    RefreshXOR_64(W, W0_q62, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) Z[j] = x_q62[j];

    // first 22 iterations; M is all-one when the step subtracts
    for (i = 0; i < 22; i++) {
        SecNeg(M, Z, 63);
        M[0] = ~M[0];
        MaskB(A_q62, CORDICAtanhQ62(CORDIC_SCHEDULE[i]));
        SecCondAddSub(Z, Z, A_q62, M);
        for (j = 0; j < MASKSIZE; j++) W_shift[j] = W[j] >> CORDIC_SCHEDULE[i];
        RefreshXOR_64(W_shift, W_shift, MASKSIZE);
        SecCondAddSub(W, W, W_shift, M);
    }

    // direction word D: iteration i reads bit 85 - i
    for (j = 0; j < MASKSIZE; j++) {
        uint64_t over = 0ULL - (((Z[j] >> 42) ^ (Z[j] >> 63)) & 1ULL);
        D[j] = ((Z[j] >> 22) << 43) ^ ((Z[j] << 41) >> 21) ^ (over << 43);
    }
    D[0] ^= (1ULL << 63) ^ (1ULL << 42);

    for (i = 22; i < 63; i++) {
        for (j = 0; j < MASKSIZE; j++) W_shift[j] = W[j] >> CORDIC_SCHEDULE[i];
        RefreshXOR_64(W_shift, W_shift, MASKSIZE);
        SecNeg(M, D, 85 - i);
        SecCondAddSub(W, W, W_shift, M);
    }

    RefreshXOR_64(Wn_q62, W, MASKSIZE);
}

uint64_t SecFxpBerExp(maskedb_t accept, maskedb_t X_q54, maskedb_t W0_q62) {
    maskedb_t M, Xt_q56, Xt_bh, s;
    maskedb_t S_q62, m, Xt_q62, R_q62;
    maskedb_t W_q62, T, Tc, H, HTc;
    maskedb_t V0, V1, N, U, E0, E1;
    maskedb_t a, c0, c1, a_c0;
    maskedb_t P_bh, P_bl;
    maskeda_t Xt_ah, Xt_al, P_ah, P_al;
    uint64_t accept_value;
    size_t j;
    int k;

    // computation of s
    SecNeg(M, X_q54, 63);
    M[0] = ~M[0];

    SecAnd(Xt_q56, X_q54, M, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) Xt_q56[j] <<= 2;

    for (j = 0; j < MASKSIZE; j++) Xt_bh[j] = 0;
    B2A128(Xt_ah, Xt_al, Xt_bh, Xt_q56, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) {
        uint64_t p_h, p_l;
        Mult128(&p_h, &p_l, Xt_al[j], LSTAR_INV_Q56);
        P_ah[j] = p_h + Xt_ah[j] * LSTAR_INV_Q56;
        P_al[j] = p_l;
    }

    A2B128(P_bh, P_bl, P_ah, P_al, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) s[j] = P_bh[j] >> 48;

    // accumulation of S = s L*
    SecNeg(m, s, 0);
    for (j = 0; j < MASKSIZE; j++)
        S_q62[j] = m[j] & LSTAR_Q62;

    for (k = 1; k < 7; k++) {
        maskedb_t mL_q62;
        uint64_t Lk_q62 = LSTAR_Q62 << k;

        SecNeg(m, s, (unsigned)k);
        for (j = 0; j < MASKSIZE; j++)
            mL_q62[j] = m[j] & Lk_q62;

        SecAdd(S_q62, S_q62, mL_q62, MASKSIZE);
        RefreshXOR_64(S_q62, S_q62, MASKSIZE);
    }

    // exponent reduction, CORDIC and T T
    for (j = 0; j < MASKSIZE; j++)
        Xt_q62[j] = Xt_q56[j] << 6;
    SecSub(R_q62, Xt_q62, S_q62, MASKSIZE);

    SecFxpExp(W_q62, R_q62, W0_q62);

    for (j = 0; j < MASKSIZE; j++) T[j] = W_q62[j] << 2;
    SecNeg(H, W_q62, 62);
    for (j = 0; j < MASKSIZE; j++) Tc[j] = T[j];
    Tc[0] = ~Tc[0];
    SecAnd(HTc, H, Tc, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) T[j] ^= HTc[j];
    RefreshXOR_64(T, T, MASKSIZE);

    // exponent gate: V0 = (2^64 - 1) >> (s mod 64), V1 = 0 if bit 6 of s is set
    RefreshXOR_64(s, s, MASKSIZE);
    MaskB(V0, ~0ULL);
    SecVarShift(V0, s);

    RefreshXOR_64(s, s, MASKSIZE);
    SecNeg(N, s, 6);
    for (j = 0; j < MASKSIZE; j++) V1[j] = N[j];
    V1[0] = ~V1[0];

    // comparisons U < T, E0 <= V0, E1 <= V1, and acceptance
    RandB(U);
    SecLessThan(a, U, T);

    RandB(E0);
    SecLessThan(c0, V0, E0);
    c0[0] ^= 1ULL;

    RandB(E1);
    SecLessThan(c1, V1, E1);
    c1[0] ^= 1ULL;

    SecAnd(a_c0, a, c0, MASKSIZE);
    RefreshXOR_64(a_c0, a_c0, MASKSIZE);
    SecAnd(accept, a_c0, c1, MASKSIZE);

    RefreshXOR_64(accept, accept, MASKSIZE);

    UnmaskB(&accept_value, accept);

    return accept_value;
}

// Polynomial baseline of the CORDIC comparison, not used by COMFiZ

typedef void (*B2A128Fn)(maskeda_t, maskeda_t, maskedb_t, maskedb_t, size_t);

// y <- c - t on arithmetic shares mod 2^128: negate every share, add c to share 0.
static void ConstMinus128(maskeda_t yh, maskeda_t yl, maskeda_t th, maskeda_t tl, uint64_t c) {
    size_t j;
    for (j = 0; j < MASKSIZE; j++) {
        yl[j] = 0ULL - tl[j];
        yh[j] = ~th[j] + (uint64_t)(tl[j] == 0);
    }
    yh[0] += (uint64_t)(yl[0] + c < yl[0]);
    yl[0] += c;
}

// t <- floor(p / 2^63) mod 2^64, exact, through A2B128 and the given B2A
static void Trunc63(maskeda_t th, maskeda_t tl, maskeda_t ph, maskeda_t pl, B2A128Fn b2a) {
    maskedb_t bh, bl, zero;
    size_t j;
    A2B128(bh, bl, ph, pl, MASKSIZE);
    for (j = 0; j < MASKSIZE; j++) {
        bl[j] = (bh[j] << 1) ^ (bl[j] >> 63);
        zero[j] = 0;
    }
    b2a(th, tl, zero, bl, MASKSIZE);
}

// Falcon's ApproxExp (degree-12 Horner in Q63) on arithmetic shares mod 2^128;
// the output equals the unmasked ApproxExp bit for bit.
static void PolyExp(maskedb_t prob_q62, maskedb_t x_q62, maskedb_t ccs_q63, B2A128Fn b2a) {
    maskedb_t zb, zero, bh, bl;
    maskeda_t zh, zl, ch, cl, yh, yl, ph, pl, th, tl;
    size_t j;
    int u;

    for (j = 0; j < MASKSIZE; j++) {
        zb[j] = x_q62[j] << 1;
        zero[j] = 0;
    }
    b2a(zh, zl, zero, zb, MASKSIZE);
    b2a(ch, cl, zero, ccs_q63, MASKSIZE);

    // the first product is by the public C[0], so it is share-local
    for (j = 0; j < MASKSIZE; j++) {
        Mult128(&ph[j], &pl[j], zl[j], APPROXEXP_C[0]);
        ph[j] += zh[j] * APPROXEXP_C[0];
    }
    for (u = 1; u <= 12; u++) {
        if (u > 1) SecMult128(ph, pl, zh, zl, yh, yl);
        Trunc63(th, tl, ph, pl, b2a);
        ConstMinus128(yh, yl, th, tl, APPROXEXP_C[u]);
    }

    // ccs * y < 2^127, so its top word is (ccs * y) >> 64
    SecMult128(ph, pl, ch, cl, yh, yl);
    A2B128(bh, bl, ph, pl, MASKSIZE);
    RefreshXOR_64(prob_q62, bh, MASKSIZE);
}

// With the B2A of Bettale, Coron and Zeitoun (TCHES 2018), O(2^d)
void SecFxpPolyExp(maskedb_t prob_q62, maskedb_t x_q62, maskedb_t ccs_q63) {
    PolyExp(prob_q62, x_q62, ccs_q63, B2A128);
}

// With the B2A of Coron, Grosschadl and Vadnala (CHES 2014), O(d^2)
void SecFxpPolyExpQuad(maskedb_t prob_q62, maskedb_t x_q62, maskedb_t ccs_q63) {
    PolyExp(prob_q62, x_q62, ccs_q63, B2A128Quad);
}
