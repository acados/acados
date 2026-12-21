/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// blasfeo
#include "blasfeo_d_aux.h"

// acados
#include "acados/ocp_qp/ocp_qp_common.h"
#include "acados/ocp_qp/ocp_qp_daqp.h"
#include "acados/dense_qp/dense_qp_daqp.h"
#include "acados/utils/math.h"
#include "acados/utils/mem.h"
#include "acados/utils/timing.h"
#include "acados/utils/types.h"

// hpipm (the seed of the sensitivities)
#include "hpipm/include/hpipm_d_ocp_qp_seed.h"

// daqp
#include "daqp/include/api.h"
#include "daqp/include/daqp.h"
#include "daqp/include/auxiliary.h"
#include "daqp/include/multistage.h"



/************************************************
 * opts
 ************************************************/

static void ocp_qp_daqp_sizes(const ocp_qp_dims *dims, acados_size_t *nd, acados_size_t *ni,
        int *nz, int *m, int *npi);

acados_size_t ocp_qp_daqp_opts_calculate_size(void *config_, void *dims_)
{
    acados_size_t size = 0;
    size += sizeof(ocp_qp_daqp_opts);
    size += sizeof(DAQPSettings);
    acados_size_t nd, ni;
    int nz, m, npi;
    ocp_qp_daqp_sizes(dims_, &nd, &ni, &nz, &m, &npi);
    size += m * sizeof(int);  // binary
    size += 8;
    return size;
}



void *ocp_qp_daqp_opts_assign(void *config_, void *dims_, void *raw_memory)
{
    char *c_ptr = (char *) raw_memory;

    ocp_qp_daqp_opts *opts = (ocp_qp_daqp_opts *) c_ptr;
    c_ptr += sizeof(ocp_qp_daqp_opts);

    align_char_to(8, &c_ptr);
    opts->daqp_opts = (DAQPSettings *) c_ptr;
    c_ptr += sizeof(DAQPSettings);

    acados_size_t nd, ni;
    int nz, npi;
    ocp_qp_daqp_sizes(dims_, &nd, &ni, &nz, &opts->m_binary, &npi);
    opts->binary = (int *) c_ptr;
    c_ptr += opts->m_binary * sizeof(int);

    assert((char *) raw_memory + ocp_qp_daqp_opts_calculate_size(config_, dims_) >= c_ptr);

    return (void *) opts;
}



void ocp_qp_daqp_opts_initialize_default(void *config_, void *dims_, void *opts_)
{
    ocp_qp_daqp_opts *opts = opts_;
    daqp_default_settings(opts->daqp_opts);
    opts->warm_start = 1;
    opts->print_level = 0;
    memset(opts->binary, 0, opts->m_binary * sizeof(int));
    opts->binary_horizon = -1;
    opts->tol_comp = 1e-8;
    opts->sensitivities = 0;
    opts->sens_tau = 0;
}



void ocp_qp_daqp_opts_update(void *config_, void *dims_, void *opts_)
{
    return;
}



void ocp_qp_daqp_opts_set(void *config_, void *opts_, const char *field, void *value)
{
    ocp_qp_daqp_opts *opts = opts_;
    if (!strcmp(field, "tol_stat") || !strcmp(field, "tol_eq"))
    {
        // stationarity and equality constraints are satisfied by the working set
    }
    else if (!strcmp(field, "tol_comp"))
    {
        // met by the working set up to rounding, which the refinement removes
        opts->tol_comp = *(double *) value;
    }
    else if (!strcmp(field, "tol_ineq"))
    {
        // At most the default of DAQP: a looser tolerance gains little for an
        // active-set method, but accepts violations of soft constraints that
        // the L1 penalty of an NLP solver weighs heavily
        double *tol = value;
        opts->daqp_opts->primal_tol = MIN(*tol, DAQP_DEFAULT_PRIM_TOL);
    }
    else if (!strcmp(field, "iter_max"))
    {
        int *iter_max = value;
        opts->daqp_opts->iter_limit = *iter_max;
    }
    else if (!strcmp(field, "warm_start"))
    {
        int *warm_start = value;
        opts->warm_start = *warm_start;
    }
    else if (!strcmp(field, "print_level"))
    {
        int *print_level = value;
        opts->print_level = *print_level;
    }
    else if (!strcmp(field, "binary"))
    {
        memcpy(opts->binary, value, opts->m_binary * sizeof(int));
    }
    else if (!strcmp(field, "rel_subopt"))
    {
        opts->daqp_opts->rel_subopt = *(double *) value;
    }
    else if (!strcmp(field, "abs_subopt"))
    {
        opts->daqp_opts->abs_subopt = *(double *) value;
    }
    else if (!strcmp(field, "binary_horizon"))
    {
        int binary_horizon = *(int *) value;
        if (binary_horizon < -1)
        {
            printf("\nerror: ocp_qp_daqp_opts_set: binary_horizon must be >= -1, got %d\n", binary_horizon);
            exit(1);
        }
        opts->binary_horizon = binary_horizon;
    }
    else if (!strcmp(field, "sensitivities"))
    {
        opts->sensitivities = *(int *) value;
    }
    else if (!strcmp(field, "tau_min"))
    {
        opts->sens_tau = *(double *) value;
    }
    else if (!strcmp(field, "update_fact_exit") || !strcmp(field, "t0_min") || !strcmp(field, "lam0_min"))
    {
        // (only used by HPIPM)
    }
    else
    {
        printf("\nerror: ocp_qp_daqp_opts_set: wrong field: %s\n", field);
        exit(1);
    }
}



void ocp_qp_daqp_opts_get(void *config_, void *opts_, const char *field, void *value)
{
    if (!strcmp(field, "t0_min") || !strcmp(field, "lam0_min"))
    {
        *(double *) value = 0.0;  // (only used by HPIPM)
        return;
    }
    printf("\nerror: ocp_qp_daqp_opts_get: not implemented for field %s\n", field);
    exit(1);
}



/************************************************
 * memory
 ************************************************/

// Number of arrays of pointers (to stage data) in DAQPMultistage that are used
#define OCP_QP_DAQP_NPTR 7

// Sizes of the data in the format of DAQP
static void ocp_qp_daqp_sizes(const ocp_qp_dims *dims, acados_size_t *nd, acados_size_t *ni,
        int *nz, int *m, int *npi)
{
    int N = dims->N;
    int *nx = dims->nx, *nu = dims->nu, *nb = dims->nb, *ng = dims->ng;
    *nd = 0; *ni = 0; *nz = 0; *m = 0; *npi = 0;
    for (int t = 0; t <= N; t++)
    {
        int nx1 = t < N ? nx[t+1] : 0, nut = t < N ? nu[t] : 0;
        *nd += nx1 + nx[t] + nut;  // b, q, r
        *nd += 2*nb[t] + 2*ng[t];  // lb, ub, lg, ug
        *ni += nb[t];  // idxb
        *nz += nx[t] + nut;
        *m += nb[t] + ng[t];
        *npi += nx1;
    }
}

// Size of the copies of the matrices (the dimensions of qp_in, so that the
// panels have the same layout)
static acados_size_t ocp_qp_daqp_copies_size(const ocp_qp_dims *dims)
{
    int N = dims->N;
    acados_size_t size = 3*(N+1)*sizeof(struct blasfeo_dmat);
    for (int t = 0; t <= N; t++)
    {
        int nux = (t < N ? dims->nu[t] : 0) + dims->nx[t];
        if (t < N)
            size += blasfeo_memsize_dmat(nux+1, dims->nx[t+1]);
        size += blasfeo_memsize_dmat(nux+1, nux);
        size += blasfeo_memsize_dmat(nux, dims->ng[t]);
    }
    return size + 64;
}


// Size of the memory of DAQP's multistage solver, with the number of variables n and soft constraints ns of its core
// workspace. Depends on the binaries and sensitivities in opts, which therefore have to be set before the solver is
// created
static acados_size_t ocp_qp_daqp_block_size(const ocp_qp_dims *dims, const ocp_qp_daqp_opts *opts, int *n, int *ns)
{
    DAQPMultistage ocp;
    memset(&ocp, 0, sizeof(ocp));
    ocp.N = dims->N; ocp.nx = dims->nx; ocp.nu = dims->nu; ocp.nb = dims->nb; ocp.ng = dims->ng;
    ocp.sensitivities = opts->sensitivities;
    *ns = 0;  // (each slack softens a single constraint)
    for (int t = 0; t <= dims->N; t++)
        *ns += dims->ns[t];
    *n = daqp_multistage_nvmax(&ocp);
    int nbin = 0;
    for (int i = 0; i < opts->m_binary; i++)
        nbin += opts->binary[i] != 0;
    return daqp_multistage_memsize(&ocp, *ns) + daqp_bnb_memsize(*n, nbin, *ns, opts->m_binary);
}



acados_size_t ocp_qp_daqp_memory_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_qp_dims *dims = dims_;
    int N = dims->N, nz, m, npi, n, ns;
    acados_size_t nd, ni;
    ocp_qp_daqp_sizes(dims, &nd, &ni, &nz, &m, &npi);

    acados_size_t size = 0;
    size += sizeof(ocp_qp_daqp_memory);
    size += ocp_qp_daqp_block_size(dims, opts_, &n, &ns);
    size += daqp_workspace_calculate_size(n, m, 0, ns, 0);
    size += (OCP_QP_DAQP_NPTR*(N+1)) * sizeof(double *);
    size += (N+1) * sizeof(int *);  // idxb
    size += (nd + nz + m + npi) * sizeof(double);
    if (((ocp_qp_daqp_opts *) opts_)->sensitivities)  // seed, dlam
        size += (OCP_QP_DAQP_NPTR*(N+1)) * sizeof(double *) + (nd + m) * sizeof(double);
    size += ocp_qp_daqp_copies_size(dims);
    size += 6 * m * sizeof(double);  // rho_l, rho_u, w_l, w_u, s_l, s_u
    size += n * sizeof(double);  // xold
    size += (ni + 4*(N+1) + m) * sizeof(int);  // idxb, nx, nu, nb, ng, sense
    size += 2*8;
    return size;
}



void *ocp_qp_daqp_memory_assign(void *config_, void *dims_, void *opts_, void *raw_memory)
{
    ocp_qp_dims *dims = dims_;
    int N = dims->N, nz, m, npi, n, ns;
    int *nx = dims->nx, *nu = dims->nu, *nb = dims->nb, *ng = dims->ng;
    acados_size_t nd, ni;
    ocp_qp_daqp_sizes(dims, &nd, &ni, &nz, &m, &npi);

    char *c_ptr = (char *) raw_memory;

    ocp_qp_daqp_memory *mem = (ocp_qp_daqp_memory *) c_ptr;
    c_ptr += sizeof(ocp_qp_daqp_memory);
    memset(mem, 0, sizeof(*mem));

    // DAQP (nothing is allocated by its multistage solver)
    mem->daqp_mem_size = ocp_qp_daqp_block_size(dims, opts_, &n, &ns);
    mem->daqp_mem = c_ptr;
    c_ptr += mem->daqp_mem_size;
    align_char_to(8, &c_ptr);
    mem->work = daqp_workspace_assign(n, m, 0, ns, 0, c_ptr);
    mem->u = mem->work->u;
    c_ptr += daqp_workspace_calculate_size(n, m, 0, ns, 0);

    // arrays of pointers
    DAQPMultistage *ocp = &mem->ocp;
    memset(ocp, 0, sizeof(*ocp));
    ocp->N = N;
    ocp->sensitivities = ((ocp_qp_daqp_opts *) opts_)->sensitivities;
    // (the matrices are BLASFEO matrices of qp_in: A, B, Q, S, R, C, D stay NULL)
    double ***fam[OCP_QP_DAQP_NPTR] = {&ocp->b, &ocp->q, &ocp->r, &ocp->lb, &ocp->ub, &ocp->lg, &ocp->ug};
    for (int k = 0; k < OCP_QP_DAQP_NPTR; k++)
    {
        *fam[k] = (double **) c_ptr;
        c_ptr += (N+1) * sizeof(double *);
    }
    ocp->idxb = (int **) c_ptr;
    c_ptr += (N+1) * sizeof(int *);

    // doubles
    for (int t = 0; t <= N; t++)
    {
        int nx1 = t < N ? nx[t+1] : 0, nut = t < N ? nu[t] : 0;
        ocp->b[t] = (double *) c_ptr; c_ptr += nx1 * sizeof(double);
        ocp->q[t] = (double *) c_ptr; c_ptr += nx[t] * sizeof(double);
        ocp->r[t] = (double *) c_ptr; c_ptr += nut * sizeof(double);
        ocp->lb[t] = (double *) c_ptr; c_ptr += nb[t] * sizeof(double);
        ocp->ub[t] = (double *) c_ptr; c_ptr += nb[t] * sizeof(double);
        ocp->lg[t] = (double *) c_ptr; c_ptr += ng[t] * sizeof(double);
        ocp->ug[t] = (double *) c_ptr; c_ptr += ng[t] * sizeof(double);
    }
    mem->z = (double *) c_ptr; c_ptr += nz * sizeof(double);
    mem->lam = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->pi = (double *) c_ptr; c_ptr += npi * sizeof(double);
    mem->rho_l = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->rho_u = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->w_l = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->w_u = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->s_l = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->s_u = (double *) c_ptr; c_ptr += m * sizeof(double);
    mem->xold = (double *) c_ptr; c_ptr += n * sizeof(double);
    if (ocp->sensitivities)
    {
        mem->dlam = (double *) c_ptr; c_ptr += m * sizeof(double);
        // the seed (only its vectors are read): laid out as the nd doubles of the data
        DAQPMultistage *sd = &mem->seed;
        double *seed = (double *) c_ptr; c_ptr += nd * sizeof(double);
        double ***fas[OCP_QP_DAQP_NPTR] = {&sd->b, &sd->q, &sd->r, &sd->lb, &sd->ub, &sd->lg, &sd->ug};
        for (int k = 0; k < OCP_QP_DAQP_NPTR; k++)
        {
            *fas[k] = (double **) c_ptr; c_ptr += (N+1) * sizeof(double *);
            for (int t = 0; t <= N; t++)
                (*fas[k])[t] = seed + ((*fam[k])[t] - ocp->b[0]);
        }
    }

    // ints
    ocp->nx = (int *) c_ptr; c_ptr += (N+1) * sizeof(int);
    ocp->nu = (int *) c_ptr; c_ptr += (N+1) * sizeof(int);
    ocp->nb = (int *) c_ptr; c_ptr += (N+1) * sizeof(int);
    ocp->ng = (int *) c_ptr; c_ptr += (N+1) * sizeof(int);
    mem->sense = (int *) c_ptr; c_ptr += m * sizeof(int);
    ocp->sense = mem->sense;
    for (int i = 0; i < m; i++)
    {
        mem->sense[i] = 0;
        mem->rho_l[i] = mem->rho_u[i] = mem->w_l[i] = mem->w_u[i] = 0;
        mem->s_l[i] = mem->s_u[i] = 0;
    }
    for (int t = 0; t <= N; t++)
    {
        ocp->nx[t] = nx[t];
        ocp->nu[t] = t < N ? nu[t] : 0;
        ocp->nb[t] = nb[t];
        ocp->ng[t] = ng[t];
        ocp->idxb[t] = (int *) c_ptr; c_ptr += nb[t] * sizeof(int);
    }

    // copies of the matrices
    align_char_to(8, &c_ptr);
    mem->cBAbt = (struct blasfeo_dmat *) c_ptr;
    c_ptr += 3*(N+1)*sizeof(struct blasfeo_dmat);
    mem->cRSQrq = mem->cBAbt + N+1;
    mem->cDCt = mem->cRSQrq + N+1;
    align_char_to(64, &c_ptr);
    for (int t = 0; t <= N; t++)
    {
        int nux = (t < N ? nu[t] : 0) + nx[t];
        if (t < N)
            assign_and_advance_blasfeo_dmat_mem(nux+1, nx[t+1], mem->cBAbt+t, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nux+1, nux, mem->cRSQrq+t, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nux, ng[t], mem->cDCt+t, &c_ptr);
    }

    // (the data is compared with the previous data at each call)
    memset(ocp->b[0], 0, nd * sizeof(double));
    mem->setup_done = 0;
    mem->changed_stage = -1;

    assert((char *) raw_memory + ocp_qp_daqp_memory_calculate_size(config_, dims, opts_) >= c_ptr);

    return mem;
}



void ocp_qp_daqp_memory_get(void *config_, void *mem_, const char *field, void* value)
{
    ocp_qp_daqp_memory *mem = mem_;

    if (!strcmp(field, "time_qp_solver_call"))
    {
        double *tmp_ptr = value;
        *tmp_ptr = mem->time_qp_solver_call;
    }
    else if (!strcmp(field, "iter"))
    {
        int *tmp_ptr = value;
        *tmp_ptr = mem->iter;
    }
    else if (!strcmp(field, "status"))
    {
        int *tmp_ptr = value;
        *tmp_ptr = mem->status;
    }
    else
    {
        printf("\nerror: ocp_qp_daqp_memory_get: field %s not available\n", field);
        exit(1);
    }
}



// Drop the setup of DAQP's multistage solver, which is then redone at the next
// solve (its memory is in mem). Apart from reset and terminate, this happens if
// - the set of soft or binary constraints changes,
// - x_0 becomes fixed, or is no longer fixed,
// - the initial working set cannot be activated.
static void ocp_qp_daqp_free_work(ocp_qp_daqp_memory *mem)
{
    if (mem->setup_done)
    {
        free_daqp_multistage(mem->work);
        mem->setup_done = 0;
    }
}



void ocp_qp_daqp_memory_reset(void *config_, void *qp_in_, void *qp_out_, void *opts_, void *mem_, void *work_)
{
    // a cold start at the next call
    ocp_qp_daqp_free_work(mem_);
}



/************************************************
 * workspace
 ************************************************/

acados_size_t ocp_qp_daqp_workspace_calculate_size(void *config_, void *dims_, void *opts_)
{
    return 0;
}



/************************************************
 * functions
 ************************************************/

// sC <-- sA (the first m rows and n columns). Returns 1 if it has changed
static int ocp_qp_daqp_sync_mat(int m, int n, struct blasfeo_dmat *sA, struct blasfeo_dmat *sC)
{
    int changed = 0;
    if (m <= 0 || n <= 0)
        return 0;
#if defined(MF_PANELMAJ)
    if (sA->cn == sC->cn)
    {
        // panels of D_PS rows (of cn columns each, contiguous): the full panels
        // at once, and the first n columns of the last one
        const int ps = D_PS, cn = sA->cn, mf = m/ps*ps, rows = m - mf;
        double *a = sA->pA + mf*cn, *c = sC->pA + mf*cn;
        if (mf > 0 && memcmp(sA->pA, sC->pA, mf*cn*sizeof(double)) != 0)
        {
            memcpy(sC->pA, sA->pA, mf*cn*sizeof(double));
            changed = 1;
        }
        for (int j = 0; rows > 0 && j < n; j++)
            if (memcmp(a+j*ps, c+j*ps, rows*sizeof(double)) != 0)
            {
                memcpy(c+j*ps, a+j*ps, rows*sizeof(double));
                changed = 1;
            }
        return changed;
    }
#endif
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            if (BLASFEO_DMATEL(sA, i, j) != BLASFEO_DMATEL(sC, i, j))
            {
                BLASFEO_DMATEL(sC, i, j) = BLASFEO_DMATEL(sA, i, j);
                changed = 1;
            }
    return changed;
}

// Sync the copies of the matrices of stage t. Returns 1 if they have changed
static int ocp_qp_daqp_sync_stage(const ocp_qp_in *in, ocp_qp_daqp_memory *mem, int t)
{
    ocp_qp_dims *dims = in->dim;
    int N = dims->N, nux = (t < N ? dims->nu[t] : 0) + dims->nx[t];
    int changed = t < N ? ocp_qp_daqp_sync_mat(nux, dims->nx[t+1], in->BAbt+t, mem->cBAbt+t) : 0;
    changed |= ocp_qp_daqp_sync_mat(nux, nux, in->RSQrq+t, mem->cRSQrq+t);
    changed |= ocp_qp_daqp_sync_mat(nux, dims->ng[t], in->DCt+t, mem->cDCt+t);
    return changed;
}

// Whether the matrices may have changed since the previous call. While a stage
// changes at every call (as in SQP), the other stages are not compared. Once it
// does not, their copies are outdated: sync all, and report a change
static int ocp_qp_daqp_sync(const ocp_qp_in *in, ocp_qp_daqp_memory *mem)
{
    int outdated = mem->changed_stage >= 0;
    if (outdated && ocp_qp_daqp_sync_stage(in, mem, mem->changed_stage))
        return 1;
    mem->changed_stage = -1;
    for (int t = 0; t <= in->dim->N; t++)
        if (ocp_qp_daqp_sync_stage(in, mem, t) && !outdated)
            mem->changed_stage = t;
    return outdated || mem->changed_stage >= 0;
}

// v = n elements of sv from ai
static void ocp_qp_daqp_unpack_vec(int n, struct blasfeo_dvec *sv, int ai, double *v)
{
    for (int i = 0; i < n; i++)
        v[i] = BLASFEO_DVECEL(sv, ai+i);
}



// Bit of the mask of ocp_qp_daqp_update_data: the weights of the soft constraints have changed
#define OCP_QP_DAQP_SOFT_WEIGHTS 64
// ... which constraints are soft has changed
#define OCP_QP_DAQP_SOFT_PATTERN 128

// v = e, setting *changed if v changes
static void ocp_qp_daqp_set(double *v, double e, int *changed)
{
    if (*v != e)
    {
        *v = e;
        *changed = 1;
    }
}


static double ocp_qp_daqp_clamp_Z(double Z)
{
    if (Z <= 0.0)
        return 0.0;
    if (Z < 1e-7)
        return 1e-7;
    return Z;
}

// Copy qp_in into the format of DAQP. Returns DAQP_MULTISTAGE_UPDATE_MATRICES if
// the matrices have changed (DAQP detects changes of the vectors itself), and
// OCP_QP_DAQP_SOFT_* for the soft constraints
// hot (before sensitivities): the binaries are fixed at their values in out
static int ocp_qp_daqp_update_data(const ocp_qp_in *in, const ocp_qp_out *out, const ocp_qp_daqp_opts *opts,
        ocp_qp_daqp_memory *mem, int hot)
{
    ocp_qp_dims *dims = in->dim;
    DAQPMultistage *ocp = &mem->ocp;
    int N = dims->N;
    int *nx = dims->nx, *nu = dims->nu, *nb = dims->nb, *ng = dims->ng, *ns = dims->ns;
    int mat = ocp_qp_daqp_sync(in, mem), weights = 0, pattern = 0, c = 0;

    // the matrices of qp_in, used by DAQP directly (only their first nu+nx
    // rows: b and [r; q] are taken from the vectors b and rqz)
    ocp->BAbt = in->BAbt;
    ocp->RSQrq = in->RSQrq;
    ocp->DCt = in->DCt;
    for (int t = 0; t <= N; t++)
    {
        int nut = t < N ? nu[t] : 0;
        // dynamics: BAbt = [B'; A'; b']
        if (t < N)
        {
            ocp_qp_daqp_unpack_vec(nx[t+1], in->b+t, 0, ocp->b[t]);
        }
        // cost: RSQrq = [R S'; S Q; r' q'] (lower triangle), rqz = [r; q; z]
        ocp_qp_daqp_unpack_vec(nut, in->rqz+t, 0, ocp->r[t]);
        ocp_qp_daqp_unpack_vec(nx[t], in->rqz+t, nut, ocp->q[t]);
        // bounds: d = [lb; lg; -ub; -ug], with sides that are masked out unbounded
        const double *d = in->d[t].pa, *dm = in->d_mask[t].pa;
        int nbg = nb[t] + ng[t];
        double *lb = ocp->lb[t], *ub = ocp->ub[t], *lg = ocp->lg[t], *ug = ocp->ug[t];
        memcpy(ocp->idxb[t], in->idxb[t], nb[t]*sizeof(int));
        for (int i = 0; i < nb[t]; i++)
        {
            lb[i] = dm[i] != 0.0 ? d[i] : -DAQP_INF;
            ub[i] = dm[nbg+i] != 0.0 ? -d[nbg+i] : DAQP_INF;
        }
        for (int i = 0; i < ng[t]; i++)
        {
            lg[i] = dm[nb[t]+i] != 0.0 ? d[nb[t]+i] : -DAQP_INF;
            ug[i] = dm[nbg+nb[t]+i] != 0.0 ? -d[nbg+nb[t]+i] : DAQP_INF;
        }
        // soft constraints: slack j with the penalty 0.5*Z*s^2 + z*s, s >= s_min
        for (int i = 0; i < nbg; i++, c++)
        {
            int j = in->idxs_rev[t][i];
            int soft = j >= 0 ? DAQP_SOFT : 0;
            int binary = opts->binary[c] ? DAQP_BINARY : 0;
            double *lo = i < nb[t] ? lb+i : lg+i-nb[t], *hi = i < nb[t] ? ub+i : ug+i-nb[t];
            if (hot && opts->binary[c] && (opts->binary_horizon < 0 || t < opts->binary_horizon))
            {
                double v = i < nb[t] ? BLASFEO_DVECEL(out->ux+t, in->idxb[t][i]) : 0;
                for (int k = 0; i >= nb[t] && k < nut + nx[t]; k++)
                    v += BLASFEO_DMATEL(in->DCt+t, k, i-nb[t]) * BLASFEO_DVECEL(out->ux+t, k);
                *lo = *hi = v - *lo < *hi - v ? *lo : *hi;
            }
            if (mem->sense[c] != (soft | binary))
            {
                mem->sense[c] = soft | binary;
                pattern = 1;
            }
            if (!soft)
                continue;
            double Zl = ocp_qp_daqp_clamp_Z(BLASFEO_DVECEL(in->Z+t, j));
            double Zu = ocp_qp_daqp_clamp_Z(BLASFEO_DVECEL(in->Z+t, ns[t]+j));
            double zl = BLASFEO_DVECEL(in->rqz+t, nut+nx[t]+j);
            double zu = BLASFEO_DVECEL(in->rqz+t, nut+nx[t]+ns[t]+j);
            double sl = Zl > 0 ? MAX(d[2*nbg+j], -zl/Zl) : d[2*nbg+j];
            double su = Zu > 0 ? MAX(d[2*nbg+ns[t]+j], -zu/Zu) : d[2*nbg+ns[t]+j];
            if (*lo > -DAQP_INF) *lo -= sl;
            if (*hi < DAQP_INF) *hi += su;
            mem->s_l[c] = sl;
            mem->s_u[c] = su;
            ocp_qp_daqp_set(mem->rho_l+c, Zl > 0 ? 1/Zl : DAQP_INF, &weights);
            ocp_qp_daqp_set(mem->rho_u+c, Zu > 0 ? 1/Zu : DAQP_INF, &weights);
            ocp_qp_daqp_set(mem->w_l+c, MAX(0, zl + Zl*sl), &weights);
            ocp_qp_daqp_set(mem->w_u+c, MAX(0, zu + Zu*su), &weights);
        }
    }
    // binary_horizon 0 (relaxed) keeps the setup: branch and bound is skipped in the solve
    if (opts->binary_horizon != 0)
    {
        int binary_horizon = opts->binary_horizon > 0 ? opts->binary_horizon : 0;  // (DAQP: 0 is all stages)
        if (ocp->binary_horizon != binary_horizon)
        {
            ocp->binary_horizon = binary_horizon;
            pattern = 1;
        }
    }
    int soft = (weights ? OCP_QP_DAQP_SOFT_WEIGHTS : 0) | (pattern ? OCP_QP_DAQP_SOFT_PATTERN : 0);

    return (mat ? DAQP_MULTISTAGE_UPDATE_MATRICES : 0) | soft;
}



static void ocp_qp_daqp_fill_output(const ocp_qp_in *in, ocp_qp_out *out, ocp_qp_daqp_memory *mem)
{
    ocp_qp_dims *dims = in->dim;
    DAQPMultistage *ocp = &mem->ocp;
    int N = dims->N;
    int *nx = dims->nx, *nu = dims->nu, *nb = dims->nb, *ng = dims->ng, *ns = dims->ns;
    int zo = 0, co = 0, po = 0;

    for (int t = 0; t <= N; t++)
    {
        int nut = t < N ? nu[t] : 0, nbg = nb[t] + ng[t];
        // ux = [u; x; s_l; s_u] (z = [x; u] per stage)
        const double *x = mem->z+zo, *u = x+nx[t];
        blasfeo_pack_dvec(nut, mem->z+zo+nx[t], 1, out->ux+t, 0);
        blasfeo_pack_dvec(nx[t], mem->z+zo, 1, out->ux+t, nut);
        zo += nx[t] + nut;
        // lam = [lam_lb; lam_lg; lam_ub; lam_ug] (nonnegative). A side that is
        // masked out (unbounded) has no multiplier: a multiplier of rounding
        // size with that sign would otherwise multiply its huge slack in the
        // complementarity of acados
        blasfeo_dvecse(2*nbg, 0.0, out->lam+t, 0);
        for (int i = 0; i < nbg; i++)
        {
            double l = mem->lam[co+i];
            if (l < 0)
                BLASFEO_DVECEL(out->lam+t, i) = -l*BLASFEO_DVECEL(in->d_mask+t, i);
            else
                BLASFEO_DVECEL(out->lam+t, nbg+i) = l*BLASFEO_DVECEL(in->d_mask+t, nbg+i);
        }
        // slacks s = s_hat + t, and the multipliers of s >= s_min (stationarity
        // in s: Z*s + z - lam - lam_s = 0). The slack t of DAQP is nonzero only
        // beyond the linear weight w = z + Z*s_hat, where lam = w + Z*t, which
        // is exact in stationarity and complementarity (a violation within
        // the tolerance of DAQP is left in the constraint). A constraint that
        // DAQP cannot change (as one on a fixed x_0) has t = its violation.
        // For a linear penalty (rho = DAQP_INF), t = the violation if the
        // constraint is active (not clamped: at lam = w, DAQP holds t >= 0
        // only within its tolerance) or w = 0 (else lam_s = w > 0 forces t = 0)
        double tol = mem->work->settings->primal_tol;
        if (ns[t] > 0)
            blasfeo_dvecse(2*ns[t], 0.0, out->lam+t, 2*nbg);
        for (int i = 0; i < nbg; i++)
        {
            int j = in->idxs_rev[t][i], c = co+i;
            if (j < 0)
                continue;
            double sl = mem->s_l[c], su = mem->s_u[c], l = mem->lam[c];
            double v = 0, lo, hi;
            if (i < nb[t])
            {
                int k = ocp->idxb[t][i];
                v = k < nut ? u[k] : x[k-nut];
                lo = ocp->lb[t][i]; hi = ocp->ub[t][i];
            }
            else
            {
                int k = i-nb[t];  // (DCt = [D'; C'])
                for (int r = 0; r < nut; r++) v += BLASFEO_DMATEL(in->DCt+t, r, k)*u[r];
                for (int r = 0; r < nx[t]; r++) v += BLASFEO_DMATEL(in->DCt+t, nut+r, k)*x[r];
                lo = ocp->lg[t][k]; hi = ocp->ug[t][k];
            }
            int fixed = mem->setup_done && daqp_multistage_fixed_row(mem->work, c);
            int lin_l = mem->rho_l[c] >= DAQP_INF, lin_u = mem->rho_u[c] >= DAQP_INF;
            if (!fixed && lin_l && l < 0 && mem->w_l[c] > 0 && lo - v >= -tol)
                sl += lo - v;
            else if (fixed || (lin_l && mem->w_l[c] <= 0) || (l < 0 && -l > mem->w_l[c]))
                sl += MAX(0, lo - v);
            if (!fixed && lin_u && l > 0 && mem->w_u[c] > 0 && v - hi >= -tol)
                su += v - hi;
            else if (fixed || (lin_u && mem->w_u[c] <= 0) || (l > 0 && l > mem->w_u[c]))
                su += MAX(0, v - hi);
            double Zl = ocp_qp_daqp_clamp_Z(BLASFEO_DVECEL(in->Z+t, j));
            double Zu = ocp_qp_daqp_clamp_Z(BLASFEO_DVECEL(in->Z+t, ns[t]+j));
            double zl = BLASFEO_DVECEL(in->rqz+t, nut+nx[t]+j), zu = BLASFEO_DVECEL(in->rqz+t, nut+nx[t]+ns[t]+j);
            BLASFEO_DVECEL(out->ux+t, nut+nx[t]+j) = sl;
            BLASFEO_DVECEL(out->ux+t, nut+nx[t]+ns[t]+j) = su;
            BLASFEO_DVECEL(out->lam+t, 2*nbg+j) = Zl*sl + zl - BLASFEO_DVECEL(out->lam+t, i);
            BLASFEO_DVECEL(out->lam+t, 2*nbg+ns[t]+j) = Zu*su + zu - BLASFEO_DVECEL(out->lam+t, nbg+i);
        }
        co += nbg;
        if (t < N)
        {
            blasfeo_pack_dvec(nx[t+1], mem->pi+po, 1, out->pi+t, 0);
            po += nx[t+1];
        }
    }
}



// Unpack the solution in out to z and lam
static void ocp_qp_daqp_point(const ocp_qp_in *in, const ocp_qp_out *out, ocp_qp_daqp_memory *mem)
{
    ocp_qp_dims *dims = in->dim;
    for (int t = 0, o = 0, c = 0; t <= dims->N; t++)
    {
        int nut = t < dims->N ? dims->nu[t] : 0, nbg = dims->nb[t] + dims->ng[t];
        ocp_qp_daqp_unpack_vec(dims->nx[t], out->ux+t, nut, mem->z+o);
        ocp_qp_daqp_unpack_vec(nut, out->ux+t, 0, mem->z+o+dims->nx[t]);
        o += dims->nx[t] + nut;
        for (int i = 0; i < nbg; i++, c++)
            mem->lam[c] = BLASFEO_DVECEL(out->lam+t, nbg+i) - BLASFEO_DVECEL(out->lam+t, i);
    }
}



void ocp_qp_daqp_terminate(void *config_, void *mem_, void *work_)
{
    ocp_qp_daqp_free_work(mem_);
}



int ocp_qp_daqp(void *config_, void *qp_in_, void *qp_out_, void *opts_, void *mem_, void *work_)
{
    ocp_qp_in *qp_in = qp_in_;
    ocp_qp_out *qp_out = qp_out_;
    ocp_qp_daqp_opts *opts = opts_;
    ocp_qp_daqp_memory *mem = mem_;
    ocp_qp_dims *dims = qp_in->dim;
    DAQPWorkspace *work = mem->work;
    DAQPResult res;
    int flag;

    qp_info *info = (qp_info *) qp_out->misc;
    acados_timer tot_timer, qp_timer, interface_timer;
    acados_tic(&tot_timer);

    // not supported: inputs at the last stage, and slacks that soften several constraints
    int unsupported = dims->nu[dims->N] > 0;
    for (int t = 0; t <= dims->N; t++)
    {
        int nbg = dims->nb[t] + dims->ng[t];
        for (int i = 0; i < nbg; i++)
            for (int k = i+1; k < nbg; k++)
                if (qp_in->idxs_rev[t][i] >= 0 && qp_in->idxs_rev[t][i] == qp_in->idxs_rev[t][k])
                    unsupported = 1;
    }
    if (unsupported)
    {
        printf("\nerror: ocp_qp_daqp: nu[N] > 0, and slacks of several constraints, are not supported\n");
        mem->status = ACADOS_UNKNOWN;
        return ACADOS_UNKNOWN;
    }

    // data
    acados_tic(&interface_timer);
    // before sensitivities: the solution in qp_out is taken instead of a solve
    int hot = mem->ocp.sensitivities && opts->daqp_opts->iter_limit == 0 && opts->warm_start >= 3;
    int mask = ocp_qp_daqp_update_data(qp_in, qp_out, opts, mem, hot);
    info->interface_time = acados_toc(&interface_timer);

    acados_tic(&qp_timer);
    if (mask & OCP_QP_DAQP_SOFT_PATTERN)
        ocp_qp_daqp_free_work(mem);  // (which constraints are soft or binary is fixed at setup)
    // factorization (the working set is kept, and is a warm start)
    work->settings = opts->daqp_opts;
    flag = 1;
    if (mem->setup_done)
    {
        if (mask & OCP_QP_DAQP_SOFT_WEIGHTS)
        {
            // (the state of the soft constraints in the working set belongs to
            // the previous weights: it is dropped by a refactorization)
            daqp_set_soft_weights(work, mem->rho_l, mem->rho_u, mem->w_l, mem->w_u);
            mask |= DAQP_MULTISTAGE_UPDATE_MATRICES;
        }
        // cold start: an empty working set (but with the equality constraints
        // that DAQP keeps in it). With a refactorization, the update activates
        // the working set that is marked; otherwise it is activated here
        if (!opts->warm_start)
            for (int i = 0; i < work->m; i++)
                if (!(work->sense[i] & DAQP_IMMUTABLE))
                    work->sense[i] &= ~(DAQP_ACTIVE | DAQP_LOWER | DAQP_SLACK_FIXED);
        flag = daqp_multistage_update(work, mask & ~(OCP_QP_DAQP_SOFT_WEIGHTS | OCP_QP_DAQP_SOFT_PATTERN));
        // (the setup is kept if the factorization failed)
        if (flag < 0 && flag != DAQP_EXIT_NONCONVEX)
            ocp_qp_daqp_free_work(mem);
        else if (flag >= 0 && !opts->warm_start && !(mask & DAQP_MULTISTAGE_UPDATE_MATRICES))
        {
            reset_daqp_workspace(work);
            flag = daqp_activate_constraints(work);
        }
    }
    if (!mem->setup_done)
    {
        work->u = mem->u;
        work->xold = mem->xold;
        flag = setup_daqp_multistage_mem(&mem->ocp, work, mem->daqp_mem, mem->daqp_mem_size);
        mem->setup_done = flag >= 0 || flag == DAQP_EXIT_NONCONVEX;
        int has_soft = 0;  // (the weights are only set for soft constraints)
        for (int i = 0; i < work->m; i++)
            if (mem->sense[i] & DAQP_SOFT)
                has_soft = 1;
        if (mem->setup_done && has_soft && !daqp_set_soft_weights(work, mem->rho_l, mem->rho_u, mem->w_l, mem->w_u))
        {
            printf("\nerror: ocp_qp_daqp: DAQP is built without individual soft weights (SOFT_WEIGHTS)\n");
            flag = DAQP_EXIT_UNSUPPORTED;
        }
    }

    // relaxed or fixed binaries: without branch and bound, until the multipliers are filled in
    DAQPBnB *bnb = NULL;
    if (hot || opts->binary_horizon == 0)
    {
        bnb = work->bnb;
        work->bnb = NULL;
    }
    if (hot && mem->setup_done)
    {
        ocp_qp_daqp_point(qp_in, qp_out, mem);
        flag = daqp_multistage_sensitivity_point(work, mem->z, mem->lam) ? DAQP_EXIT_OPTIMAL : DAQP_EXIT_UNSUPPORTED;
    }

    if (flag >= 0 && !hot)
    {
        res.x = mem->z;
        res.lam = mem->lam;
        daqp_multistage_solve(&res, work);
        flag = res.exitflag;
        mem->iter = res.iter;
        if (flag > 0)
        {
            daqp_multistage_refine(work, mem->z, opts->tol_comp);  // (declined after branch and bound)
            daqp_multistage_duals(work, mem->lam, mem->pi);  // complete multipliers and costates
        }
    }
    else
        mem->iter = 0;
    mem->time_qp_solver_call = acados_toc(&qp_timer);

    // fill qp_out (the slacks t are computed when needed)
    if (bnb != NULL)
        work->bnb = bnb;
    if (!hot)
        ocp_qp_daqp_fill_output(qp_in, qp_out, mem);
    info->t_computed = 0;

    info->solve_QP_time = mem->time_qp_solver_call;
    info->total_time = acados_toc(&tot_timer);
    info->num_iter = mem->iter;

    int acados_status;
    if (flag == DAQP_EXIT_OPTIMAL || flag == DAQP_EXIT_SOFT_OPTIMAL || flag == DAQP_EXIT_OPTIMAL_INEXACT)
        acados_status = ACADOS_SUCCESS;
    else if (flag == DAQP_EXIT_ITERLIMIT || flag == DAQP_EXIT_TIMELIMIT || flag == DAQP_EXIT_FEASIBLE)
        // (DAQP_EXIT_FEASIBLE: branch and bound stopped early)
        acados_status = ACADOS_MAXITER;
    else if (flag == DAQP_EXIT_INFEASIBLE)
        acados_status = ACADOS_INFEASIBLE;
    else if (flag == DAQP_EXIT_UNBOUNDED)
        acados_status = ACADOS_UNBOUNDED;
    else
        acados_status = ACADOS_UNKNOWN;
    if (opts->print_level > 0)
        printf("ocp_qp_daqp: exitflag %d, %d iterations (update mask %d)\n", flag, mem->iter, mask);
    mem->status = acados_status;
    return acados_status;
}



// a in ds = a*(dlam - dz) + (1 - a*Z)*ds_min for the slack of soft constraint c (slack j of stage t): 1/Z if the slack is
// above s_min, otherwise 0, or smoothed (tau > 0) with the weight lam_s^2/tau on s >= s_min (as DAQP does for constraints)
static double ocp_qp_daqp_slack_sens(const ocp_qp_in *in, const ocp_qp_daqp_memory *mem, int t, int j, int c, int upper, double tau)
{
    double smin = BLASFEO_DVECEL(in->d+t, 2*(in->dim->nb[t]+in->dim->ng[t]) + upper*in->dim->ns[t] + j);
    int state = mem->work->sense[c] & (DAQP_ACTIVE | DAQP_LOWER | DAQP_SLACK_FIXED);
    double rho = upper ? mem->rho_u[c] : mem->rho_l[c];
    if (state == (DAQP_ACTIVE | (upper ? 0 : DAQP_LOWER)) || (upper ? mem->s_u[c] : mem->s_l[c]) > smin)
        return rho;
    double lam_s = upper ? mem->w_u[c] - MAX(0, mem->lam[c]) : mem->w_l[c] - MAX(0, -mem->lam[c]);
    return tau > 0 ? 1/(1/rho + lam_s*lam_s/tau) : 0;
}

// Directional derivative of the latest solution for seed (as HPIPM's, in sens); the KKT system is symmetric, so also
// the adjoint
static void ocp_qp_daqp_sens(const ocp_qp_in *in, ocp_qp_seed *seed, ocp_qp_out *sens, ocp_qp_daqp_memory *mem, double tau)
{
    ocp_qp_dims *dims = in->dim;
    DAQPMultistage *sd = &mem->seed;
    int N = dims->N;
    int *nx = dims->nx, *nu = dims->nu, *nb = dims->nb, *ng = dims->ng, *ns = dims->ns;
    if (!mem->ocp.sensitivities)
    {
        printf("\nerror: ocp_qp_daqp: for solution sensitivities, set the option sensitivities before the solver is created\n");
        exit(1);
    }

    // the seed in the format of DAQP
    int ok = mem->setup_done;  // (not after a reset or a failed setup)
    for (int t = 0, c = 0; ok && t <= N; t++)
    {
        int nut = t < N ? nu[t] : 0, nbg = nb[t] + ng[t];
        ocp_qp_daqp_unpack_vec(nut, seed->seed_g+t, 0, sd->r[t]);
        ocp_qp_daqp_unpack_vec(nx[t], seed->seed_g+t, nut, sd->q[t]);
        if (t < N)
            ocp_qp_daqp_unpack_vec(nx[t+1], seed->seed_b+t, 0, sd->b[t]);
        for (int i = 0; i < nbg; i++, c++)
        {
            int j = in->idxs_rev[t][i];
            double b[2];
            for (int u = 0; u < 2; u++)
            {
                b[u] = BLASFEO_DVECEL(seed->seed_d+t, u*nbg+i);
                if (j < 0)
                    continue;
                // (the slack is eliminated)
                double a = ocp_qp_daqp_slack_sens(in, mem, t, j, c, u, tau);
                b[u] += a*BLASFEO_DVECEL(seed->seed_g+t, nut+nx[t]+u*ns[t]+j)
                    - (1 - a/(u ? mem->rho_u[c] : mem->rho_l[c]))*BLASFEO_DVECEL(seed->seed_d+t, 2*nbg+u*ns[t]+j);
            }
            if (i < nb[t] && mem->ocp.lb[t][i] == mem->ocp.ub[t][i])
                b[1] = -b[0];  // (a fixed x_0: acados has the same sign for both sides)
            *(i < nb[t] ? sd->lb[t]+i : sd->lg[t]+i-nb[t]) = b[0];
            *(i < nb[t] ? sd->ub[t]+i : sd->ug[t]+i-nb[t]) = -b[1];
        }
    }

    // (z and pi are only used within a call). NaN if there is no derivative
    double *z = mem->z, *pi = mem->pi;
    ok = ok && daqp_multistage_sensitivity(mem->work, tau, sd, z, mem->dlam, pi);
    double fill = ok ? 0.0 : NAN;
    for (int t = 0, c = 0; t <= N; t++)
    {
        int nut = t < N ? nu[t] : 0, nux = nut + nx[t], nbg = nb[t] + ng[t];
        blasfeo_dvecse(nux + 2*ns[t], fill, sens->ux+t, 0);
        blasfeo_dvecse(2*nbg + 2*ns[t], fill, sens->lam+t, 0);
        if (t < N)
            blasfeo_dvecse(nx[t+1], fill, sens->pi+t, 0);
        if (!ok)
            continue;
        // ux = [u; x] (z = [x; u] per stage)
        blasfeo_pack_dvec(nut, z+nx[t], 1, sens->ux+t, 0);
        blasfeo_pack_dvec(nx[t], z, 1, sens->ux+t, nut);
        z += nux;
        if (t < N)
        {
            blasfeo_pack_dvec(nx[t+1], pi, 1, sens->pi+t, 0);
            pi += nx[t+1];
        }
        for (int i = 0; i < nbg; i++, c++)
        {
            // lam = [lam_lb; lam_lg; lam_ub; lam_ug]: of the active side (of the derivative if the multiplier is zero)
            double l = mem->lam[c], dl = mem->dlam[c];
            int up = !(l < 0 || (l == 0 && dl < 0)), j = in->idxs_rev[t][i];
            BLASFEO_DVECEL(sens->lam+t, up*nbg+i) = up ? dl : -dl;
            // slacks and their multipliers lam_s: Z*s + z - lam - lam_s = 0
            for (int u = 0; j >= 0 && u < 2; u++)
            {
                double rho = u ? mem->rho_u[c] : mem->rho_l[c];
                double dr = BLASFEO_DVECEL(seed->seed_g+t, nux+u*ns[t]+j) - BLASFEO_DVECEL(sens->lam+t, u*nbg+i);
                double a = ocp_qp_daqp_slack_sens(in, mem, t, j, c, u, tau);
                double ds = (1 - a/rho)*BLASFEO_DVECEL(seed->seed_d+t, 2*nbg+u*ns[t]+j) - a*dr;
                BLASFEO_DVECEL(sens->ux+t, nux+u*ns[t]+j) = ds;
                BLASFEO_DVECEL(sens->lam+t, 2*nbg+u*ns[t]+j) = ds/rho + dr;
            }
        }
    }
}



void ocp_qp_daqp_eval_forw_sens(void *config_, void *qp_in, void *seed, void *qp_out, void *opts_, void *mem_, void *work_)
{
    ocp_qp_daqp_sens(qp_in, seed, qp_out, mem_, ((ocp_qp_daqp_opts *) opts_)->sens_tau);
}



void ocp_qp_daqp_eval_adj_sens(void *config_, void *qp_in, void *seed, void *qp_out, void *opts_, void *mem_, void *work_)
{
    ocp_qp_daqp_sens(qp_in, seed, qp_out, mem_, ((ocp_qp_daqp_opts *) opts_)->sens_tau);
}



void ocp_qp_daqp_solver_get(void *config_, void *qp_in_, void *qp_out_, void *opts_, void *mem_, const char *field, int stage, void* value, int size1, int size2)
{
    printf("\nerror: ocp_qp_daqp_solver_get: not implemented yet\n");
    exit(1);
}



void ocp_qp_daqp_config_initialize_default(void *config_)
{
    qp_solver_config *config = config_;

    config->opts_calculate_size = &ocp_qp_daqp_opts_calculate_size;
    config->opts_assign = &ocp_qp_daqp_opts_assign;
    config->opts_initialize_default = &ocp_qp_daqp_opts_initialize_default;
    config->opts_update = &ocp_qp_daqp_opts_update;
    config->opts_set = &ocp_qp_daqp_opts_set;
    config->opts_get = &ocp_qp_daqp_opts_get;
    config->memory_calculate_size = &ocp_qp_daqp_memory_calculate_size;
    config->memory_assign = &ocp_qp_daqp_memory_assign;
    config->memory_get = &ocp_qp_daqp_memory_get;
    config->workspace_calculate_size = &ocp_qp_daqp_workspace_calculate_size;
    config->evaluate = &ocp_qp_daqp;
    config->terminate = &ocp_qp_daqp_terminate;
    config->eval_forw_sens = &ocp_qp_daqp_eval_forw_sens;
    config->eval_adj_sens = &ocp_qp_daqp_eval_adj_sens;
    config->memory_reset = &ocp_qp_daqp_memory_reset;
    config->solver_get = &ocp_qp_daqp_solver_get;
}
