/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include <cmath>
#include <cstdio>
#include <vector>

#include "acados/ocp_nlp/ocp_nlp_reg_common.h"
#include "acados/utils/math.h"
#include "catch/include/catch.hpp"

namespace
{

void fill_random_symmetric(int dim, std::vector<double> &A, unsigned int &seed)
{
    A.assign(static_cast<size_t>(dim * dim), 0.0);
    for (int i = 0; i < dim; i++)
    {
        for (int j = 0; j <= i; j++)
        {
            double val = acados_rand_uniform(&seed) - 0.5;
            A[i * dim + j] = val;
            A[j * dim + i] = val;
        }
    }
}

// Build symmetric A with prescribed spectrum (stored in both triangles)
void build_matrix_with_spectrum(int dim, const std::vector<double> &eigs, std::vector<double> &A,
                                unsigned int &seed)
{
    std::vector<double> Q(static_cast<size_t>(dim * dim), 0.0);
    for (int k = 0; k < dim; k++)
    {
        for (int i = 0; i < dim; i++) Q[k * dim + i] = acados_rand_uniform(&seed) - 0.5;
        for (int j = 0; j < k; j++)
        {
            double dot = 0.0;
            for (int i = 0; i < dim; i++) dot += Q[k * dim + i] * Q[j * dim + i];
            for (int i = 0; i < dim; i++) Q[k * dim + i] -= dot * Q[j * dim + i];
        }
        double nrm = 0.0;
        for (int i = 0; i < dim; i++) nrm += Q[k * dim + i] * Q[k * dim + i];
        nrm = std::sqrt(nrm);
        for (int i = 0; i < dim; i++) Q[k * dim + i] /= nrm;
    }

    A.assign(static_cast<size_t>(dim * dim), 0.0);
    for (int k = 0; k < dim; k++)
    {
        for (int i = 0; i < dim; i++)
        {
            for (int j = 0; j < dim; j++)
            {
                A[i * dim + j] += eigs[k] * Q[k * dim + i] * Q[k * dim + j];
            }
        }
    }
}

void ref_project(int dim, std::vector<double> &A, double eps)
{
    std::vector<double> V(dim * dim), d(dim), e(dim);
    acados_eigen_decomposition(dim, A.data(), V.data(), d.data(), e.data());
    for (int i = 0; i < dim; i++)
    {
        if (d[i] < eps) d[i] = eps;
    }
    for (int i = 0; i < dim; i++)
    {
        for (int j = 0; j <= i; j++)
        {
            double sum = 0.0;
            for (int k = 0; k < dim; k++) sum += V[i * dim + k] * d[k] * V[j * dim + k];
            A[i * dim + j] = sum;
            A[j * dim + i] = sum;
        }
    }
}

void ref_mirror(int dim, std::vector<double> &A, double eps)
{
    std::vector<double> V(dim * dim), d(dim), e(dim);
    acados_eigen_decomposition(dim, A.data(), V.data(), d.data(), e.data());
    for (int i = 0; i < dim; i++)
    {
        if (d[i] >= -eps && d[i] <= eps)
            d[i] = eps;
        else if (d[i] < 0.0)
            d[i] = -d[i];
    }
    for (int i = 0; i < dim; i++)
    {
        for (int j = 0; j <= i; j++)
        {
            double sum = 0.0;
            for (int k = 0; k < dim; k++) sum += V[i * dim + k] * d[k] * V[j * dim + k];
            A[i * dim + j] = sum;
            A[j * dim + i] = sum;
        }
    }
}

}  // namespace

TEST_CASE("acados_eigen_decomposition_and_vt_accuracy_and_edge_cases", "[ocp_nlp][reg][utils]")
{
    unsigned int seed = 42;

    // dim == 0 must not crash or write out of bounds
    double dummy[4] = {0.0};
    acados_eigen_decomposition(0, dummy, dummy, dummy, dummy);
    acados_eigen_decomposition_vt(0, dummy, dummy, dummy, dummy);

    const int dims[] = {1, 2, 3, 4, 7, 8, 9, 13, 16, 25, 32, 33};
    for (int dim : dims)
    {
        std::vector<double> A, V(dim * dim), VT(dim * dim), d(dim), e(dim);
        fill_random_symmetric(dim, A, seed);

        acados_eigen_decomposition(dim, A.data(), V.data(), d.data(), e.data());
        acados_eigen_decomposition_vt(dim, A.data(), VT.data(), d.data(), e.data());

        // Verify exact transpose relation VT[k*dim + i] == V[i*dim + k]
        for (int k = 0; k < dim; k++)
        {
            for (int i = 0; i < dim; i++)
            {
                REQUIRE(std::fabs(VT[k * dim + i] - V[i * dim + k]) < 1e-14);
            }
        }

        // Verify eigenpairs A * v_k = d_k * v_k and orthogonality V^T V = I
        double max_res = 0.0;
        for (int k = 0; k < dim; k++)
        {
            for (int i = 0; i < dim; i++)
            {
                double av = 0.0;
                for (int j = 0; j < dim; j++) av += A[i * dim + j] * V[j * dim + k];
                double err = std::fabs(av - d[k] * V[i * dim + k]);
                if (err > max_res) max_res = err;
            }
        }
        REQUIRE(max_res < 1e-11);

        double max_orth = 0.0;
        for (int a = 0; a < dim; a++)
        {
            for (int b = 0; b < dim; b++)
            {
                double dot = 0.0;
                for (int i = 0; i < dim; i++) dot += VT[a * dim + i] * VT[b * dim + i];
                double err = std::fabs(dot - (a == b ? 1.0 : 0.0));
                if (err > max_orth) max_orth = err;
            }
        }
        REQUIRE(max_orth < 1e-11);
    }

    // Extreme scales (overflow/underflow safety in tred2 and tql2)
    const double scales[] = {1e160, 1e-160};
    for (double sc : scales)
    {
        double A[9] = {4.0 * sc, 1.0 * sc, 1.0 * sc, 1.0 * sc, 3.0 * sc,
                       0.5 * sc, 1.0 * sc, 0.5 * sc, 2.0 * sc};
        double V[9], d[3], e[3];
        acados_eigen_decomposition(3, A, V, d, e);
        for (int i = 0; i < 3; i++)
        {
            REQUIRE(std::isfinite(d[i]));
            REQUIRE(d[i] > 0.0);
        }
        // Normalized residual check
        for (int k = 0; k < 3; k++)
        {
            for (int i = 0; i < 3; i++)
            {
                double av = 0.0;
                for (int j = 0; j < 3; j++) av += A[i * 3 + j] * V[j * 3 + k];
                REQUIRE(std::fabs(av - d[k] * V[i * 3 + k]) <= 1e-12 * sc);
            }
        }
    }
}

TEST_CASE("acados_reconstruct_A_all_sizes_and_signs", "[ocp_nlp][reg]")
{
    unsigned int seed = 1337;
    const int dims[] = {0, 1, 2, 4, 5, 7, 8, 10, 11, 16, 25, 32, 45};
    for (int dim : dims)
    {
        std::vector<double> V(dim * dim), V_copy(dim * dim), d(dim), A(dim * dim, 0.0);
        for (int i = 0; i < dim * dim; i++) V[i] = acados_rand_uniform(&seed) - 0.5;
        for (int k = 0; k < dim; k++)
        {
            // Mix positive, zero, and negative eigenvalues
            d[k] = (k % 3 == 0) ? -(0.2 + acados_rand_uniform(&seed)) :
                                  (0.2 + acados_rand_uniform(&seed));
        }
        V_copy = V;

        acados_reconstruct_A(dim, A.data(), V.data(), d.data());

        // V must not be mutated
        for (int i = 0; i < dim * dim; i++) REQUIRE(V[i] == V_copy[i]);

        for (int i = 0; i < dim; i++)
        {
            for (int j = 0; j < dim; j++)
            {
                double ref = 0.0;
                for (int k = 0; k < dim; k++) ref += V[i * dim + k] * d[k] * V[j * dim + k];
                REQUIRE(std::fabs(A[i * dim + j] - ref) < 1e-12);
            }
        }
    }
}

TEST_CASE("acados_project_and_mirror_equivalence", "[ocp_nlp][reg]")
{
    unsigned int seed = 2027;
    const int dims[] = {1, 2, 3, 4, 5, 7, 8, 10, 12, 16, 24, 32, 40};
    const double eps = 1e-4;

    for (int dim : dims)
    {
        std::vector<double> eigs(dim);
        std::vector<double> A0, Aref, Aopt, V(dim * dim), d(dim), e(dim);

        // 1. Diagonally dominant SPD (Gershgorin fast path)
        for (int i = 0; i < dim; i++) eigs[i] = 5.0 + i;
        build_matrix_with_spectrum(dim, eigs, A0, seed);
        A0[0] += 50.0;
        Aref = A0;
        Aopt = A0;
        ref_project(dim, Aref, eps);
        acados_project(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);

        // 2. Non-diagonally-dominant SPD (Cholesky fast path)
        for (int i = 0; i < dim; i++) eigs[i] = 0.5 + 5.0 * i / dim;
        build_matrix_with_spectrum(dim, eigs, A0, seed);
        Aref = A0;
        Aopt = A0;
        ref_project(dim, Aref, eps);
        acados_project(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);

        // 3. Near-singular SPD (below eps -> must project)
        for (int i = 0; i < dim; i++) eigs[i] = 0.5 + 5.0 * i / dim;
        eigs[0] = -5e-2;
        build_matrix_with_spectrum(dim, eigs, A0, seed);
        Aref = A0;
        Aopt = A0;
        ref_project(dim, Aref, eps);
        acados_project(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);

        // 4. Low-rank indefinite (1 negative eigenvalue, all positive diagonals)
        for (int i = 0; i < dim; i++) eigs[i] = 2.0 + 3.0 * i / dim;
        eigs[0] = -0.3;
        build_matrix_with_spectrum(dim, eigs, A0, seed);
        Aref = A0;
        Aopt = A0;
        ref_project(dim, Aref, eps);
        acados_project(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);

        // 5. Strongly indefinite (half negative eigenvalues)
        for (int i = 0; i < dim; i++) eigs[i] = (i < dim / 2) ? -(1.0 + i) : (1.0 + i);
        build_matrix_with_spectrum(dim, eigs, A0, seed);

        Aref = A0;
        Aopt = A0;
        ref_project(dim, Aref, eps);
        acados_project(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++) REQUIRE(Aopt[i * dim + j] == Aopt[j * dim + i]);

        Aref = A0;
        Aopt = A0;
        ref_mirror(dim, Aref, eps);
        acados_mirror(dim, Aopt.data(), V.data(), d.data(), e.data(), eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);
    }
}

TEST_CASE("acados_project_and_mirror_adaptive_eps_equivalence", "[ocp_nlp][reg]")
{
    unsigned int seed = 9999;
    const int dims[] = {1, 4, 8, 16, 24};
    const double max_cond = 1e4;
    const double min_eps = 1e-6;

    for (int dim : dims)
    {
        std::vector<double> eigs(dim);
        for (int i = 0; i < dim; i++) eigs[i] = (i < dim / 2) ? -(0.5 + i) : (0.5 + 2.0 * i);
        std::vector<double> A0, Aref, Aopt, V(dim * dim), d(dim), e(dim);
        build_matrix_with_spectrum(dim, eigs, A0, seed);

        // Project adaptive
        Aref = A0;
        Aopt = A0;
        acados_eigen_decomposition(dim, Aref.data(), V.data(), d.data(), e.data());
        double max_eig = 0.0;
        for (int i = 0; i < dim; i++) max_eig = MAX(max_eig, d[i]);
        double eps_p = MAX(max_eig / max_cond, min_eps);
        ref_project(dim, Aref, eps_p);
        acados_project_adaptive_eps(dim, Aopt.data(), V.data(), d.data(), e.data(), max_cond,
                                    min_eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);

        // Mirror adaptive
        Aref = A0;
        Aopt = A0;
        acados_eigen_decomposition(dim, Aref.data(), V.data(), d.data(), e.data());
        double max_abs = 0.0;
        for (int i = 0; i < dim; i++) max_abs = MAX(max_abs, std::fabs(d[i]));
        double eps_m = MAX(max_abs / max_cond, min_eps);
        ref_mirror(dim, Aref, eps_m);
        acados_mirror_adaptive_eps(dim, Aopt.data(), V.data(), d.data(), e.data(), max_cond,
                                   min_eps);
        for (int i = 0; i < dim * dim; i++) REQUIRE(std::fabs(Aref[i] - Aopt[i]) < 1e-10);
    }
}
