/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include "acados/ocp_nlp/ocp_nlp_reg_common.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "acados/utils/math.h"
#include "acados/utils/mem.h"
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blasfeo_api.h"



/************************************************
 * config
 ************************************************/

acados_size_t ocp_nlp_reg_config_calculate_size(void) { return sizeof(ocp_nlp_reg_config); }



void *ocp_nlp_reg_config_assign(void *raw_memory) { return raw_memory; }



/************************************************
 * dims
 ************************************************/

acados_size_t ocp_nlp_reg_dims_calculate_size(int N)
{
    acados_size_t size = sizeof(ocp_nlp_reg_dims);

    size += 5 * (N + 1) * sizeof(int);  // nx nu nbu nbx ng

    return size;
}



ocp_nlp_reg_dims *ocp_nlp_reg_dims_assign(int N, void *raw_memory)
{
    char *c_ptr = (char *) raw_memory;

    // dims
    ocp_nlp_reg_dims *dims = (ocp_nlp_reg_dims *) c_ptr;
    c_ptr += sizeof(ocp_nlp_reg_dims);
    // nx
    dims->nx = (int *) c_ptr;
    c_ptr += (N + 1) * sizeof(int);
    // nu
    dims->nu = (int *) c_ptr;
    c_ptr += (N + 1) * sizeof(int);
    // nbu
    dims->nbu = (int *) c_ptr;
    c_ptr += (N + 1) * sizeof(int);
    // nbx
    dims->nbx = (int *) c_ptr;
    c_ptr += (N + 1) * sizeof(int);
    // ng
    dims->ng = (int *) c_ptr;
    c_ptr += (N + 1) * sizeof(int);

    dims->N = N;

    // initialize to zero by default
    int ii;
    // nx
    for (ii = 0; ii <= N; ii++) dims->nx[ii] = 0;
    // nu
    for (ii = 0; ii <= N; ii++) dims->nu[ii] = 0;
    // nbx
    for (ii = 0; ii <= N; ii++) dims->nbx[ii] = 0;
    // nbu
    for (ii = 0; ii <= N; ii++) dims->nbu[ii] = 0;
    // ng
    for (ii = 0; ii <= N; ii++) dims->ng[ii] = 0;

    assert((char *) raw_memory + ocp_nlp_reg_dims_calculate_size(N) >= c_ptr);

    return dims;
}



void ocp_nlp_reg_dims_set(void *config_, ocp_nlp_reg_dims *dims, int stage, char *field, int *value)
{
    if (!strcmp(field, "nx"))
    {
        dims->nx[stage] = *value;
    }
    else if (!strcmp(field, "nu"))
    {
        dims->nu[stage] = *value;
    }
    else if (!strcmp(field, "nbu"))
    {
        dims->nbu[stage] = *value;
    }
    else if (!strcmp(field, "nbx"))
    {
        dims->nbx[stage] = *value;
    }
    else if (!strcmp(field, "ng"))
    {
        dims->ng[stage] = *value;
    }
    else
    {
        printf("\nerror: field %s not available in module ocp_nlp_reg_dims_set\n", field);
        exit(1);
    }

    return;
}



/************************************************
 * regularization help functions
 ************************************************/

static void symmetrize_lower_to_upper(int dim, double *A)
{
    for (int j = 0; j < dim; j++)
    {
        for (int i = j + 1; i < dim; i++)
        {
            A[i * dim + j] = A[j * dim + i];
        }
    }
}

static void transpose_square_inplace_reg(int dim, double *A)
{
    const int block = 8;
    for (int ii = 0; ii < dim; ii += block)
    {
        int imax = ii + block < dim ? ii + block : dim;
        for (int i = ii; i < imax; i++)
        {
            for (int j = i + 1; j < imax; j++)
            {
                double tmp = A[j * dim + i];
                A[j * dim + i] = A[i * dim + j];
                A[i * dim + j] = tmp;
            }
        }
        for (int jj = imax; jj < dim; jj += block)
        {
            int jmax = jj + block < dim ? jj + block : dim;
            for (int j = jj; j < jmax; j++)
            {
                for (int i = ii; i < imax; i++)
                {
                    double tmp = A[j * dim + i];
                    A[j * dim + i] = A[i * dim + j];
                    A[i * dim + j] = tmp;
                }
            }
        }
    }
}

// Compute lower-triangular Cholesky factor L of A (stored column-major in V) and
// check whether lambda_min(A) >= required_lb using exact bounds:
//   1. lambda_min(A) <= L_{kk}^2 for all k (aborts factorization early if diag <= required_lb)
//   2. lambda_min(A) = 1 / lambda_max(A^{-1}) >= 1 / tr(A^{-1}) = 1 / ||L^{-1}||_F^2
//      (aborts triangular inversion early once ||L^{-1}||_F^2 > max_normf_sq).
// Returns 1 if A is certified to satisfy lambda_min(A) >= required_lb; returns 0 otherwise.
static int cholesky_certifies_min_eig(int dim, double *A, double *V, double *e, double required_lb,
                                      double max_normf_sq)
{
    // copy lower triangle of A into V (column-major)
    for (int j = 0; j < dim; j++)
    {
        double *col_j = V + j * dim;
        for (int i = j; i < dim; i++)
        {
            col_j[i] = A[j * dim + i];
        }
    }

    // right-looking Cholesky factorization A = L L^T (unit-stride inner loops)
    for (int k = 0; k < dim; k++)
    {
        double *restrict col_k = V + k * dim;
        double diag = col_k[k];
        // For SPD A = L L^T, lambda_min(A) <= (A^{-1})_{kk}^{-1} <= L_{kk}^2
        if (!(diag > required_lb))
        {
            return 0;
        }
        double l_kk = sqrt(diag);
        double inv_l_kk = 1.0 / l_kk;
        col_k[k] = l_kk;
        for (int i = k + 1; i < dim; i++)
        {
            col_k[i] *= inv_l_kk;
        }
        for (int j = k + 1; j < dim; j++)
        {
            double *restrict col_j = V + j * dim;
            double l_jk = col_k[j];
            for (int i = j; i < dim; i++)
            {
                col_j[i] -= l_jk * col_k[i];
            }
        }
    }

    // compute ||L^{-1}||_F^2 column-by-column using e as scratch, aborting early if > max_normf_sq
    double sum_sq = 0.0;
    for (int j = 0; j < dim; j++)
    {
        double x_jj = 1.0 / V[j * dim + j];
        e[j] = x_jj;
        sum_sq += x_jj * x_jj;
        if (!(sum_sq <= max_normf_sq))
        {
            return 0;
        }
        for (int i = j + 1; i < dim; i++)
        {
            const double *restrict col_i = V + i * dim;
            double s = 0.0;
            for (int k = j; k < i; k++)
            {
                s += col_i[k] * e[k];
            }
            double x_ij = -s / col_i[i];
            e[i] = x_ij;
            sum_sq += x_ij * x_ij;
        }
        if (!(sum_sq <= max_normf_sq))
        {
            return 0;
        }
    }

    return sum_sq > 0.0 && sum_sq <= max_normf_sq;
}

// Reconstruct symmetric A = VT^T * diag(d) * VT, where row k of VT holds eigenvector k.
// Populates both lower and upper triangles of A (column-major).
static void acados_reconstruct_A_vt(int dim, double *A, double *VT, double *d)
{
    if (dim <= 0)
    {
        return;
    }

    if (dim <= 4)
    {
        for (int j = 0; j < dim; j++)
        {
            for (int i = j; i < dim; i++)
            {
                double sum = 0.0;
                for (int k = 0; k < dim; k++)
                {
                    sum += VT[k * dim + i] * d[k] * VT[k * dim + j];
                }
                A[j * dim + i] = sum;
            }
        }
        symmetrize_lower_to_upper(dim, A);
        return;
    }

    if (dim <= 10)
    {
        for (int j = 0; j < dim; j++)
        {
            double *restrict col = A + j * dim;
            for (int i = j; i < dim; i++)
            {
                col[i] = 0.0;
            }
        }
        int k = 0;
        for (; k + 3 < dim; k += 4)
        {
            const double *restrict v0 = VT + (k + 0) * dim;
            const double *restrict v1 = VT + (k + 1) * dim;
            const double *restrict v2 = VT + (k + 2) * dim;
            const double *restrict v3 = VT + (k + 3) * dim;
            double d0 = d[k + 0], d1 = d[k + 1], d2 = d[k + 2], d3 = d[k + 3];
            for (int j = 0; j < dim; j++)
            {
                double *restrict col = A + j * dim;
                double w0 = d0 * v0[j], w1 = d1 * v1[j], w2 = d2 * v2[j], w3 = d3 * v3[j];
                for (int i = j; i < dim; i++)
                {
                    col[i] += w0 * v0[i] + w1 * v1[i] + w2 * v2[i] + w3 * v3[i];
                }
            }
        }
        for (; k < dim; k++)
        {
            const double *restrict vk = VT + k * dim;
            double dk = d[k];
            for (int j = 0; j < dim; j++)
            {
                double *restrict col = A + j * dim;
                double wk = dk * vk[j];
                for (int i = j; i < dim; i++)
                {
                    col[i] += wk * vk[i];
                }
            }
        }
        symmetrize_lower_to_upper(dim, A);
        return;
    }

    size_t szW = blasfeo_memsize_dmat(dim, dim);
    size_t szC = blasfeo_memsize_dmat(dim, dim);
    char buf_stack[32768];
    char *buf =
        (szW + szC + 128 <= sizeof(buf_stack)) ? buf_stack : (char *) malloc(szW + szC + 128);
    char *ptr = buf;
    align_char_to(64, &ptr);
    struct blasfeo_dmat sW, sC;
    blasfeo_create_dmat(dim, dim, &sW, ptr);
    ptr += szW;
    blasfeo_create_dmat(dim, dim, &sC, ptr);

    double sc_stack[64];
    double *sc = (dim <= 64) ? sc_stack : (double *) malloc((size_t) dim * sizeof(double));
    int has_pos = 0;
    int has_neg = 0;
    for (int k = 0; k < dim; k++)
    {
        double ad = fabs(d[k]);
        sc[k] = sqrt(ad);
        if (d[k] > 0.0)
        {
            has_pos = 1;
        }
        else if (d[k] < 0.0)
        {
            has_neg = 1;
        }
    }

    if (has_neg && has_pos)
    {
        // Mixed-sign eigenvalues: accumulate positive and negative parts separately
        blasfeo_pack_dmat(dim, dim, VT, dim, &sW, 0, 0);
        for (int k = 0; k < dim; k++)
        {
            blasfeo_dcolsc(dim, d[k] > 0.0 ? sc[k] : 0.0, &sW, 0, k);
        }
        blasfeo_dsyrk_ln(dim, dim, 1.0, &sW, 0, 0, &sW, 0, 0, 0.0, &sC, 0, 0, &sC, 0, 0);

        blasfeo_pack_dmat(dim, dim, VT, dim, &sW, 0, 0);
        for (int k = 0; k < dim; k++)
        {
            blasfeo_dcolsc(dim, d[k] < 0.0 ? sc[k] : 0.0, &sW, 0, k);
        }
        blasfeo_dsyrk_ln(dim, dim, -1.0, &sW, 0, 0, &sW, 0, 0, 1.0, &sC, 0, 0, &sC, 0, 0);
    }
    else
    {
        double alpha = has_neg ? -1.0 : 1.0;
        blasfeo_pack_dmat(dim, dim, VT, dim, &sW, 0, 0);
        for (int k = 0; k < dim; k++)
        {
            blasfeo_dcolsc(dim, sc[k], &sW, 0, k);
        }
        blasfeo_dsyrk_ln(dim, dim, alpha, &sW, 0, 0, &sW, 0, 0, 0.0, &sC, 0, 0, &sC, 0, 0);
    }
    blasfeo_unpack_dmat(dim, dim, &sC, 0, 0, A, dim);
    symmetrize_lower_to_upper(dim, A);

    if (dim > 64)
    {
        free(sc);
    }
    if (buf != buf_stack)
    {
        free(buf);
    }
}

// Low-rank symmetric update: A += sum_{k: delta_k != 0} delta_k * v_k v_k^T
// where row k of VT holds unit eigenvector v_k. Reads and updates only the lower triangle of A.
static void acados_low_rank_update_A(int dim, double *A, double *VT, const double *d_new,
                                     const double *d_orig)
{
    for (int k = 0; k < dim; k++)
    {
        double delta = d_new[k] - d_orig[k];
        if (delta == 0.0)
        {
            continue;
        }
        const double *restrict vk = VT + k * dim;
        for (int j = 0; j < dim; j++)
        {
            double w = delta * vk[j];
            double *restrict col_j = A + j * dim;
            for (int i = j; i < dim; i++)
            {
                col_j[i] += w * vk[i];
            }
        }
    }
    symmetrize_lower_to_upper(dim, A);
}

// Shared core for projection and mirroring regularization.
// Uses exact Gershgorin and Cholesky inverse-norm certificates to skip eigendecomposition
// when A is already strictly positive definite above the regularization threshold, skips
// reconstruction when no eigenvalues are modified, and uses low-rank or BLASFEO dsyrk_ln
// reconstruction otherwise.
static void acados_regularize_core(int dim, double *A, double *V, double *d, double *e,
                                   int is_mirror, int adaptive, double param1, double min_eps)
{
    if (dim <= 0)
    {
        return;
    }

    // Fast O(dim^2) diagonal & Gershgorin scan on the same triangle as
    // acados_eigen_decomposition (column-major lower: A[col*dim + row], col <= row)
    double min_diag = A[0];
    double sum_diag = 0.0;
    double min_gersh = ACADOS_INFTY;
    for (int ii = 0; ii < dim; ii++)
    {
        double a_ii = A[ii * dim + ii];
        sum_diag += a_ii;
        if (a_ii < min_diag)
        {
            min_diag = a_ii;
        }
        double r_i = 0.0;
        for (int jj = 0; jj < ii; jj++)
        {
            r_i += fabs(A[jj * dim + ii]);
        }
        for (int jj = ii + 1; jj < dim; jj++)
        {
            r_i += fabs(A[ii * dim + jj]);
        }
        double lam_i = a_ii - r_i;
        if (lam_i < min_gersh)
        {
            min_gersh = lam_i;
        }
    }

    if (!adaptive)
    {
        double epsilon = param1;
        if (min_gersh >= epsilon)
        {
            symmetrize_lower_to_upper(dim, A);
            return;
        }
        // If any diagonal entry is already below epsilon, lambda_min(A) <= min_diag < epsilon
        // (for epsilon > 0) or < 0 (for mirroring with epsilon >= 0), so skip Cholesky.
        if (min_diag > 0.0 && (min_diag > epsilon || epsilon <= 0.0))
        {
            double req_lb = epsilon > 0.0 ? epsilon : 0.0;
            double max_normf_sq =
                (epsilon > 0.0) ? (1.0 / (epsilon * (1.0 + 1e-10))) : ACADOS_INFTY;
            if (cholesky_certifies_min_eig(dim, A, V, e, req_lb, max_normf_sq))
            {
                symmetrize_lower_to_upper(dim, A);
                return;
            }
        }
    }
    else
    {
        double max_cond_block = param1;
        if (min_gersh > 0.0 && min_gersh >= min_eps && min_gersh >= sum_diag / max_cond_block)
        {
            symmetrize_lower_to_upper(dim, A);
            return;
        }
        if (min_diag > 0.0)
        {
            double req_lb =
                MAX(min_eps * (1.0 + 1e-10), (sum_diag / max_cond_block) * (1.0 + 1e-10));
            double max_normf_sq = (req_lb > 0.0) ? (1.0 / req_lb) : ACADOS_INFTY;
            if (cholesky_certifies_min_eig(dim, A, V, e, req_lb, max_normf_sq))
            {
                symmetrize_lower_to_upper(dim, A);
                return;
            }
        }
    }

    // Eigendecomposition returning eigenvectors as rows of V (VT layout)
    acados_eigen_decomposition_vt(dim, A, V, d, e);

    double eps = param1;
    if (adaptive)
    {
        double max_eig = 0.0;
        for (int i = 0; i < dim; i++)
        {
            double val = is_mirror ? fabs(d[i]) : d[i];
            max_eig = MAX(max_eig, val);
        }
        eps = MAX(max_eig / param1, min_eps);
    }

    int modified = 0;
    for (int i = 0; i < dim; i++)
    {
        e[i] = d[i];
        if (is_mirror)
        {
            if (d[i] >= -eps && d[i] <= eps)
            {
                d[i] = eps;
            }
            else if (d[i] < 0.0)
            {
                d[i] = -d[i];
            }
        }
        else
        {
            if (d[i] < eps)
            {
                d[i] = eps;
            }
        }
        if (d[i] != e[i])
        {
            modified++;
        }
    }

    if (modified == 0)
    {
        symmetrize_lower_to_upper(dim, A);
        return;
    }

    if (modified <= dim / 4)
    {
        acados_low_rank_update_A(dim, A, V, d, e);
    }
    else
    {
        acados_reconstruct_A_vt(dim, A, V, d);
    }
}

// reconstruct A = V * d * V'
void acados_reconstruct_A(int dim, double *A, double *V, double *d)
{
    if (dim <= 0)
    {
        return;
    }

    if (dim <= 6)
    {
        for (int i = 0; i < dim; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                A[i * dim + j] = 0.0;
                for (int k = 0; k < dim; k++)
                {
                    A[i * dim + j] += V[i * dim + k] * d[k] * V[j * dim + k];
                }
                A[j * dim + i] = A[i * dim + j];
            }
        }
        return;
    }

    transpose_square_inplace_reg(dim, V);
    acados_reconstruct_A_vt(dim, A, V, d);
    transpose_square_inplace_reg(dim, V);
}



// mirroring regularization
void acados_mirror(int dim, double *A, double *V, double *d, double *e, double epsilon)
{
    acados_regularize_core(dim, A, V, d, e, 1, 0, epsilon, epsilon);
}

void acados_mirror_adaptive_eps(int dim, double *A, double *V, double *d, double *e,
                                double max_cond_block, double min_eps)
{
    acados_regularize_core(dim, A, V, d, e, 1, 1, max_cond_block, min_eps);
}

// projecting regularization
void acados_project(int dim, double *A, double *V, double *d, double *e, double epsilon)
{
    acados_regularize_core(dim, A, V, d, e, 0, 0, epsilon, epsilon);
}


void acados_project_adaptive_eps(int dim, double *A, double *V, double *d, double *e,
                                 double max_cond_block, double min_eps)
{
    acados_regularize_core(dim, A, V, d, e, 0, 1, max_cond_block, min_eps);
}
