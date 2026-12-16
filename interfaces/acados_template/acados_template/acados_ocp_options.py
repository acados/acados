#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import warnings, inspect

from .utils import RemovedAttribute
from .utils import check_if_nparray_and_flatten, use_int_or_cast_to_1d_nparray

INTEGRATOR_TYPES = ('ERK', 'ERK_WITH_COST', 'IRK', 'GNSF', 'DISCRETE', 'LIFTED_IRK', 'IRK_WITH_DISCRETE', 'GNSF_WITH_DISCRETE')
COLLOCATION_TYPES = ('GAUSS_RADAU_IIA', 'GAUSS_LEGENDRE', 'EXPLICIT_RUNGE_KUTTA', 'SDIRK', 'ESDIRK', 'DIRK')
COST_DISCRETIZATION_TYPES = ('EULER', 'INTEGRATOR')

class AcadosOcpOptions:
    """
    Class containing the description of the solver options.
    """
    # removed after deprecation
    ext_fun_compile_flags = RemovedAttribute("AcadosOcp.code_gen_options.ext_fun_compile_flags")
    ext_fun_expand_constr = RemovedAttribute("AcadosOcp.code_gen_options.ext_fun_expand_constr")
    ext_fun_expand_cost = RemovedAttribute("AcadosOcp.code_gen_options.ext_fun_expand_cost")
    ext_fun_expand_dyn = RemovedAttribute("AcadosOcp.code_gen_options.ext_fun_expand_dyn")
    ext_fun_expand_precompute = RemovedAttribute("AcadosOcp.code_gen_options.ext_fun_expand_precompute")
    sens_forw_p = RemovedAttribute("AcadosOcp.code_gen_options.sens_forw_p")
    model_external_shared_lib_dir = RemovedAttribute("AcadosOcp.code_gen_options.model_external_shared_lib_dir")
    model_external_shared_lib_name = RemovedAttribute("AcadosOcp.code_gen_options.model_external_shared_lib_name")
    with_solution_sens_wrt_params = RemovedAttribute("AcadosOcp.code_gen_options.with_solution_sens_wrt_params_forw and/or AcadosOcp.code_gen_options.with_solution_sens_wrt_params_adj")
    with_value_sens_wrt_params = RemovedAttribute("AcadosOcp.code_gen_options.with_value_sens_wrt_params")

    def __init__(self):
        self.__hessian_approx = 'GAUSS_NEWTON'
        self.__integrator_type = 'ERK'
        self.__tf = None
        self.__N_horizon = None
        self.__nlp_solver_type = 'SQP'
        self.__nlp_solver_tol_stat = 1e-6
        self.__nlp_solver_tol_eq = 1e-6
        self.__nlp_solver_tol_ineq = 1e-6
        self.__nlp_solver_tol_comp = 1e-6
        self.__nlp_solver_max_iter = 100
        self.__nlp_solver_ext_qp_res = 0
        self.__nlp_solver_warm_start_first_qp = False
        self.__nlp_solver_warm_start_first_qp_from_nlp = False
        self.__nlp_solver_warm_start_qp_from_nlp = False
        self.__nlp_solver_warm_start_qp_lam_t_min = 1e-1
        self.__nlp_solver_warm_start_qp_shift = True
        self.__nlp_solver_warm_start_qp_shift_type = 'ROW_SCALED'
        self.__nlp_solver_tol_min_step_norm = None
        self.__globalization = 'FIXED_STEP'
        self.__levenberg_marquardt = 0.0
        self.__collocation_type = 'GAUSS_LEGENDRE'
        self.__sim_method_num_stages = 4
        self.__sim_method_num_steps = 1
        self.__sim_method_newton_iter = 3
        self.__sim_method_newton_tol = 0.0
        self.__sim_method_jac_reuse = 0
        self.__sim_method_jac_reuse_refresh_ratio = 0.0
        self.__sim_method_exploit_singly_implicit = True
        self.__shooting_nodes = None
        self.__time_steps = None
        self.__cost_scaling = None
        self.__Tsim = None
        self.__qp_solver = 'PARTIAL_CONDENSING_HPIPM'
        self.__qp_solver_tol_stat = None
        self.__qp_solver_tol_eq = None
        self.__qp_solver_tol_ineq = None
        self.__qp_solver_tol_comp = None
        self.__qp_solver_iter_max = None
        self.__qp_solver_cond_N = None
        self.__qp_solver_cond_block_size = None
        self.__qp_solver_warm_start = None
        self.__qp_solver_cond_ric_alg = 1
        self.__qp_solver_ric_alg = 1
        self.__qp_solver_mu0 = 0.0
        self.__qp_solver_t0_init = 2
        self.__qp_solver_itref_corr_max = -1
        self.__qp_solver_lq_fact = -1
        self.__tau_min = 0.0
        self.__qp_solver_binary_horizon = -1
        self.__qp_solver_rel_subopt = 0.0
        self.__qp_solver_abs_subopt = 0.0
        self.__solution_sens_qp_t_lam_min = 1e-9
        self.__rti_log_residuals = 0
        self.__rti_log_only_available_residuals = 0
        self.__print_level = 0
        self.__cost_discretization = 'EULER'
        self.__regularize_method = 'NO_REGULARIZE'
        self.__reg_epsilon = 1e-4
        self.__reg_max_cond_block = 1e7
        self.__reg_adaptive_eps = False
        self.__reg_min_epsilon = 1e-8
        self.__exact_hess_cost = 1
        self.__exact_hess_dyn = 1
        self.__exact_hess_constr = 1
        self.__eval_residual_at_max_iter = None
        self.__use_constraint_hessian_in_feas_qp = False
        self.__byrd_omojokon_slack_relaxation_factor = 1.00001
        self.__search_direction_mode = 'NOMINAL_QP'
        self.__allow_direction_mode_switch_to_nominal = True
        self.__fixed_hess = 0
        self.__globalization_funnel_init_increase_factor = 15.0
        self.__globalization_funnel_init_upper_bound = 1.0
        self.__globalization_funnel_sufficient_decrease_factor = 0.9
        self.__globalization_funnel_kappa = 0.9
        self.__globalization_funnel_fraction_switching_condition = 1e-3
        self.__globalization_funnel_initial_penalty_parameter = 1.0
        self.__globalization_funnel_use_merit_fun_only = False
        self.__globalization_fixed_step_length = 1.0
        self.__qpscaling_ub_max_abs_eig = 1e5
        self.__qpscaling_lb_norm_inf_grad_obj = 1e-4
        self.__qpscaling_scale_objective = "NO_OBJECTIVE_SCALING"
        self.__qpscaling_scale_constraints = "NO_CONSTRAINT_SCALING"

        self.__nlp_qp_tol_strategy = "FIXED_QP_TOL"
        self.__nlp_qp_tol_reduction_factor = 1e-1
        self.__nlp_qp_tol_safety_factor = 0.1
        self.__nlp_qp_tol_min_stat = 1e-9
        self.__nlp_qp_tol_min_eq = 1e-10
        self.__nlp_qp_tol_min_ineq = 1e-10
        self.__nlp_qp_tol_min_comp = 1e-11

        self.__ext_cost_num_hess = 0
        self.__globalization_use_SOC = 0
        self.__globalization_alpha_min = None
        self.__globalization_alpha_reduction = 0.7
        self.__globalization_line_search_use_sufficient_descent = 0
        self.__globalization_full_step_dual = None
        self.__globalization_eps_sufficient_descent = None
        self.__hpipm_mode = 'BALANCE'
        self.__with_simplex_feas_detect = 0
        self.__simplex_print_level = 0
        self.__simplex_max_iter = 2000
        self.__as_rti_iter = 1
        self.__as_rti_level = 4
        self.__with_adaptive_levenberg_marquardt = False
        self.__adaptive_levenberg_marquardt_lam = 5.0
        self.__adaptive_levenberg_marquardt_mu_min = 1e-16
        self.__adaptive_levenberg_marquardt_mu0 = 1e-3
        self.__adaptive_levenberg_marquardt_obj_scalar = 2.0
        self.__log_primal_step_norm: bool = False
        self.__log_dual_step_norm: bool = False
        self.__store_iterates: bool = False
        self.__timeout_max_time = 0.
        self.__timeout_heuristic = 'LAST'
        self.__with_oscillation_detection: bool = False
        self.__force_full_step: bool = False
        self.__with_anderson_acceleration: bool = False
        self.__anderson_activation_threshold: float = 1e1

        self.__custom_update_copy = True
        self.__custom_templates = []
        self.__custom_update_header_filename = ''
        self.__custom_update_filename = ''

        self.__with_batch_functionality: bool = False


    @property
    def qp_solver(self):
        """
        QP solver to be used in the NLP solver.

        Available solvers:
            ('PARTIAL_CONDENSING_HPIPM',
            'FULL_CONDENSING_QPOASES',
            'FULL_CONDENSING_HPIPM',
            'PARTIAL_CONDENSING_QPDUNES',
            'PARTIAL_CONDENSING_OSQP',
            'PARTIAL_CONDENSING_CLARABEL',
            'FULL_CONDENSING_DAQP',
            'PARTIAL_CONDENSING_DAQP')

        Default: 'PARTIAL_CONDENSING_HPIPM'.

        QP solver statuses are mapped to the acados status definitions.


        HPIPM status mapping:
        ::

            HPIPM status   | acados status
            -------------------------------------------------
            SUCCESS        | ACADOS_SUCCESS             0
            MAX_ITER       | ACADOS_MAXITER             2
            MIN_STEP       | ACADOS_MINSTEP             3
            NAN_SOL        | ACADOS_NAN_DETECTED        1
            INCONS_EQ      | ACADOS_INFEASIBLE          9
            ELSE           | ACADOS_UNKNOWN            -1
                             (e.g. FAILED_REG, the regularization of a singular Hessian failed)


        qpOASES status mapping:
        ::

            qpOASES status                 | acados status
            -------------------------------------------------------------
            SUCCESSFUL_RETURN              | ACADOS_SUCCESS       0
            RET_MAX_NWSR_REACHED           | ACADOS_MAXITER       2
            RET_INIT_FAILED_UNBOUNDEDNESS  | ACADOS_UNBOUNDED     6
            RET_INIT_FAILED_INFEASIBILITY  | ACADOS_INFEASIBLE    9
            ELSE                           | ACADOS_UNKNOWN      -1


        DAQP status mapping:
        ::

            DAQP status        | acados status
            ----------------------------------------------
            EXIT_OPTIMAL       | ACADOS_SUCCESS       0
            EXIT_SOFT_OPTIMAL  | ACADOS_MAXITER       0
            EXIT_ITERLIMIT     | ACADOS_MAXITER       2
            EXIT_UNBOUNDED     | ACADOS_UNBOUNDED     6
            EXIT_INFEASIBLE    | ACADOS_INFEASIBLE    9
            ELSE               | ACADOS_UNKNOWN      -1


        QPDUNES status mapping:
        ::

            QPDUNES status                          | acados status
            ---------------------------------------------------------------------
            QPDUNES_OK                              | ACADOS_SUCCESS       0
            QPDUNES_SUCC_OPTIMAL_SOLUTION_FOUND     | ACADOS_MAXITER       0
            QPDUNES_ERR_ITERATION_LIMIT_REACHED     | ACADOS_MAXITER       2
            QPDUNES_ERR_DIVISION_BY_ZERO            | ACADOS_QP_FAILURE    4
            QPDUNES_ERR_STAGE_QP_INFEASIBLE         | ACADOS_INFEASIBLE    9
            ELSE                                    | ACADOS_UNKNOWN      -1
        """
        return self.__qp_solver

    @qp_solver.setter
    def qp_solver(self, qp_solver):
        qp_solvers = ('PARTIAL_CONDENSING_HPIPM', \
                'FULL_CONDENSING_QPOASES', 'FULL_CONDENSING_HPIPM', \
                'PARTIAL_CONDENSING_QPDUNES', 'PARTIAL_CONDENSING_OSQP', 'PARTIAL_CONDENSING_CLARABEL', \
                'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_DAQP')
        if qp_solver in qp_solvers:
            self.__qp_solver = qp_solver
        else:
            raise ValueError('Invalid qp_solver value. Possible values are:\n\n' \
                    + ',\n'.join(qp_solvers) + '.\n\nYou have: ' + qp_solver + '.\n\n')


    @property
    def custom_update_filename(self):
        """
        Filename of the custom C function to update solver data and parameters in between solver calls.
        Compare also :py:attr:`custom_update_header_filename`.

        This file has to implement the functions
        int custom_update_init_function([name]_solver_capsule* capsule);
        int custom_update_function([name]_solver_capsule* capsule, double* data, int data_len);
        int custom_update_terminate_function([name]_solver_capsule* capsule);


        Default: ''.
        """
        return self.__custom_update_filename


    @custom_update_filename.setter
    def custom_update_filename(self, custom_update_filename):
        if isinstance(custom_update_filename, str):
            self.__custom_update_filename = custom_update_filename
        else:
            raise TypeError('Invalid custom_update_filename, expected a string.\n')

    @property
    def custom_templates(self):
        """
        List of tuples of the form:
        (input_filename, output_filename)

        Custom templates are render in OCP solver generation.

        Default: [].
        """
        return self.__custom_templates


    @custom_templates.setter
    def custom_templates(self, custom_templates):
        if not isinstance(custom_templates, list):
            raise TypeError('Invalid custom_templates, expected a list.\n')
        for tup in custom_templates:
            if not isinstance(tup, tuple):
                raise TypeError('Invalid custom_templates, should be list of tuples.\n')
            for s in tup:
                if not isinstance(s, str):
                    raise TypeError('Invalid custom_templates, should be list of tuples of strings.\n')
        self.__custom_templates = custom_templates

    @property
    def custom_update_header_filename(self):
        """
        Header filename of the custom C function to update solver data and parameters in between solver calls.

        This file has to declare the custom_update functions and look as follows::

            // Called at the end of solver creation.

            // This is allowed to allocate memory and store the pointer to it into capsule->custom_update_memory.

            int custom_update_init_function([name]_solver_capsule* capsule);

            // Custom update function that can be called between solver calls

            int custom_update_function([name]_solver_capsule* capsule, double* data, int data_len);

            // Called just before destroying the solver.

            // Responsible to free allocated memory, stored at capsule->custom_update_memory.

            int custom_update_terminate_function([name]_solver_capsule* capsule);

        Default: ''.
        """
        return self.__custom_update_header_filename

    @custom_update_header_filename.setter
    def custom_update_header_filename(self, custom_update_header_filename):
        if isinstance(custom_update_header_filename, str):
            self.__custom_update_header_filename = custom_update_header_filename
        else:
            raise TypeError('Invalid custom_update_header_filename, expected a string.\n')

    @property
    def custom_update_copy(self):
        """
        Boolean;
        If True, the custom update function files are copied into the ``code_export_directory``.
        """
        return self.__custom_update_copy


    @custom_update_copy.setter
    def custom_update_copy(self, custom_update_copy):
        if isinstance(custom_update_copy, bool):
            self.__custom_update_copy = custom_update_copy
        else:
            raise TypeError('Invalid custom_update_copy, expected a bool.\n')

    @property
    def with_simplex_feas_detect(self):
        """
        Toggle feasibility detection for the HPIPM dense QP (FULL_CONDENSING_HPIPM) using a feasibility LP solved with simplex.
        0: off, 1: on.
        If the LP proves the QP infeasible, the QP solver returns ACADOS_INFEASIBLE (9); if it can neither prove
        feasibility nor infeasibility, ACADOS_INFEASIBILITY_DETECTION_FAILED (10).

        Default: 0
        """
        return self.__with_simplex_feas_detect

    @with_simplex_feas_detect.setter
    def with_simplex_feas_detect(self, with_simplex_feas_detect):
        if not isinstance(with_simplex_feas_detect, int):
            raise ValueError(f'Invalid with_simplex_feas_detect value. with_simplex_feas_detect must be an integer, got {type(with_simplex_feas_detect)}.')
        self.__with_simplex_feas_detect = with_simplex_feas_detect

    @property
    def simplex_print_level(self):
        """
        Print level of the simplex feasibility LP, requires with_simplex_feas_detect = 1.
        0: no printing, 1: print warning & final report, 2: print LP, simplex iterations and basis.

        Default: 0
        """
        return self.__simplex_print_level

    @simplex_print_level.setter
    def simplex_print_level(self, simplex_print_level):
        if not isinstance(simplex_print_level, int):
            raise ValueError(f'Invalid simplex_print_level value. simplex_print_level must be an integer, got {type(simplex_print_level)}.')
        self.__simplex_print_level = simplex_print_level

    @property
    def simplex_max_iter(self):
        """
        Maximum number of simplex iterations of the feasibility LP, requires with_simplex_feas_detect = 1.

        Default: 2000
        """
        return self.__simplex_max_iter

    @simplex_max_iter.setter
    def simplex_max_iter(self, simplex_max_iter):
        if not isinstance(simplex_max_iter, int):
            raise ValueError(f'Invalid simplex_max_iter value. simplex_max_iter must be an integer, got {type(simplex_max_iter)}.')
        self.__simplex_max_iter = simplex_max_iter

    @property
    def hpipm_mode(self):
        """
        Mode of HPIPM to be used,

        String in ('BALANCE', 'SPEED_ABS', 'SPEED', 'ROBUST').

        Default: 'BALANCE'.

        see https://cdn.syscop.de/publications/Frison2020a.pdf
        and the HPIPM code:
        https://github.com/giaf/hpipm/blob/master/ocp_qp/x_ocp_qp_ipm.c#L69
        """
        return self.__hpipm_mode

    @hpipm_mode.setter
    def hpipm_mode(self, hpipm_mode):
        hpipm_modes = ('BALANCE', 'SPEED_ABS', 'SPEED', 'ROBUST')
        if hpipm_mode not in hpipm_modes:
            raise ValueError('Invalid hpipm_mode value. Possible values are:\n\n' \
                    + ',\n'.join(hpipm_modes) + '.\n\nYou have: ' + hpipm_mode + '.\n\n')
        self.__hpipm_mode = hpipm_mode

    @property
    def qp_solver_itref_corr_max(self):
        """Maximum HPIPM iterative refinement steps for the corrector.

        Default: -1, which uses the value selected by hpipm_mode.
        """
        return self.__qp_solver_itref_corr_max

    @qp_solver_itref_corr_max.setter
    def qp_solver_itref_corr_max(self, value):
        if type(value) is int and value >= -1:
            self.__qp_solver_itref_corr_max = value
        else:
            raise ValueError('Invalid qp_solver_itref_corr_max value. Expected -1 or a nonnegative integer.')

    @property
    def qp_solver_lq_fact(self):
        """HPIPM factorization strategy: 0 syrk+potrf, 1 mixed, 2 LQ.

        Default: -1, which uses the value selected by hpipm_mode.
        """
        return self.__qp_solver_lq_fact

    @qp_solver_lq_fact.setter
    def qp_solver_lq_fact(self, value):
        if type(value) is int and value in (-1, 0, 1, 2):
            self.__qp_solver_lq_fact = value
        else:
            raise ValueError('Invalid qp_solver_lq_fact value. Expected one of -1, 0, 1, or 2.')

    @property
    def hessian_approx(self):
        """Hessian approximation.
        String in ('GAUSS_NEWTON', 'EXACT').
        NOTE: With algebraic states z and external costs, the exact Hessian is H = d2l_dxu2 + dz_dux.T * d2l_dz2 * dz_dux + d2l_dux_dz * dz_dux + (d2l_dux_dz * dz_dux).T. We omit the term d2z_dux2!
        Default: 'GAUSS_NEWTON'.
        """
        return self.__hessian_approx

    @hessian_approx.setter
    def hessian_approx(self, hessian_approx):
        hessian_approxs = ('GAUSS_NEWTON', 'EXACT')
        if hessian_approx in hessian_approxs:
            self.__hessian_approx = hessian_approx
        else:
            raise ValueError('Invalid hessian_approx value. Possible values are:\n\n' \
                    + ',\n'.join(hessian_approxs) + '.\n\nYou have: ' + hessian_approx + '.\n\n')

    @property
    def integrator_type(self):
        """
        Integrator type.
        String in ('ERK', 'ERK_WITH_COST', 'IRK', 'GNSF', 'DISCRETE', 'LIFTED_IRK', 'IRK_WITH_DISCRETE', 'GNSF_WITH_DISCRETE').
        Default: 'ERK'.
        """
        return self.__integrator_type

    @integrator_type.setter
    def integrator_type(self, integrator_type):
        if integrator_type in INTEGRATOR_TYPES:
            self.__integrator_type = integrator_type
        else:
            raise ValueError('Invalid integrator_type value. Possible values are:\n\n' \
                    + ',\n'.join(INTEGRATOR_TYPES) + '.\n\nYou have: ' + integrator_type + '.\n\n')

    @property
    def nlp_solver_type(self):
        """NLP solver.
        String in ('SQP', 'SQP_RTI', 'DDP', 'SQP_WITH_FEASIBLE_QP').
        Default: 'SQP'.
        """
        return self.__nlp_solver_type

    @nlp_solver_type.setter
    def nlp_solver_type(self, nlp_solver_type):
        nlp_solver_types = ('SQP', 'SQP_RTI', 'DDP', 'SQP_WITH_FEASIBLE_QP')
        if nlp_solver_type in nlp_solver_types:
            self.__nlp_solver_type = nlp_solver_type
        else:
            raise ValueError('Invalid nlp_solver_type value. Possible values are:\n\n' \
                    + ',\n'.join(nlp_solver_types) + '.\n\nYou have: ' + nlp_solver_type + '.\n\n')

    @property
    def globalization(self):
        """Globalization type.
        String in ('FIXED_STEP', 'MERIT_BACKTRACKING', 'FUNNEL_L1PEN_LINESEARCH').
        Default: 'FIXED_STEP'.

        - FIXED_STEP: performs steps with a given step length, see option globalization_fixed_step_length
        - MERIT_BACKTRACKING: performs a merit function based backtracking line search following Leineweber1999, Section "3.5.1 Line Search Globalization"
        - FUNNEL_L1PEN_LINESEARCH: following "A Unified Funnel Restoration SQP Algorithm" by Kiessling et al.
            https://arxiv.org/pdf/2409.09208
            NOTE: preliminary implementation
        """
        return self.__globalization

    @globalization.setter
    def globalization(self, globalization):
        globalization_types = ('FUNNEL_L1PEN_LINESEARCH', 'MERIT_BACKTRACKING', 'FIXED_STEP')
        if globalization in globalization_types:
            self.__globalization = globalization
        else:
            raise ValueError('Invalid globalization value. Possible values are:\n\n' \
                    + ',\n'.join(globalization_types) + '.\n\nYou have: ' + globalization + '.\n\n')

    @property
    def collocation_type(self):
        """Collocation type (only relevant for implicit integrators).

        Valid values are: ('GAUSS_RADAU_IIA', 'GAUSS_LEGENDRE', 'EXPLICIT_RUNGE_KUTTA', 'SDIRK', 'ESDIRK', 'DIRK').

        Default: GAUSS_LEGENDRE.

        .. note:: GAUSS_LEGENDRE tableaus yield integration methods that are A-stable, but not L-stable and have order ``2 * num_stages``.

        .. note:: GAUSS_RADAU_IIA tableaus yield integration methods that are L-stable and have order ``2 * num_stages - 1``.

        .. note:: EXPLICIT_RUNGE_KUTTA tableaus can be used for comparisons of ERK and IRK to ensure correctness, but are only recommended with ERK for users.
        """
        return self.__collocation_type

    @collocation_type.setter
    def collocation_type(self, collocation_type):
        if collocation_type in COLLOCATION_TYPES:
            self.__collocation_type = collocation_type
        else:
            raise ValueError('Invalid collocation_type value. Possible values are:\n\n' \
                    + ',\n'.join(COLLOCATION_TYPES) + '.\n\nYou have: ' + collocation_type + '.\n\n')

    @property
    def regularize_method(self):
        """Regularization method for the Hessian.
        String in ('NO_REGULARIZE', 'MIRROR', 'PROJECT', 'PROJECT_REDUC_HESS', 'CONVEXIFY', 'GERSHGORIN_LEVENBERG_MARQUARDT').

        - MIRROR: performs eigenvalue decomposition H = V^T D V and sets D_ii = max(eps, abs(D_ii))
        - PROJECT: performs eigenvalue decomposition H = V^T D V and sets D_ii = max(eps, D_ii)
        - CONVEXIFY: Algorithm 6 from Verschueren2017, https://cdn.syscop.de/publications/Verschueren2017.pdf, experimental, might not be correct if inequality constraints are active.
        - PROJECT_REDUC_HESS: experimental, should make sure that the reduced Hessian is positive definite. Has to be used with qp_solver_ric_alg = 0 and qp_solver_cond_ric_alg = 0
        - GERSHGORIN_LEVENBERG_MARQUARDT: estimates the smallest eigenvalue of each Hessian block using Gershgorin circles and adds multiple of identity to each block, such that smallest eigenvalue after regularization is at least reg_epsilon

        Default: 'NO_REGULARIZE'.
        """
        return self.__regularize_method

    @regularize_method.setter
    def regularize_method(self, regularize_method):
        regularize_methods = ('NO_REGULARIZE', 'MIRROR', 'PROJECT', \
                                'PROJECT_REDUC_HESS', 'CONVEXIFY', 'GERSHGORIN_LEVENBERG_MARQUARDT')
        if regularize_method in regularize_methods:
            self.__regularize_method = regularize_method
        else:
            raise ValueError('Invalid regularize_method value. Possible values are:\n\n' \
                    + ',\n'.join(regularize_methods) + '.\n\nYou have: ' + regularize_method + '.\n\n')

    @property
    def globalization_fixed_step_length(self):
        """
        Fixed Newton step length, used if globalization == "FIXED_STEP"
        Type: float >= 0.
        Default: 1.0.
        """
        return self.__globalization_fixed_step_length

    @globalization_fixed_step_length.setter
    def globalization_fixed_step_length(self, globalization_fixed_step_length):
        if isinstance(globalization_fixed_step_length, float) and globalization_fixed_step_length >= 0 or globalization_fixed_step_length <= 1.0:
            self.__globalization_fixed_step_length = globalization_fixed_step_length
        else:
            raise ValueError('Invalid globalization_fixed_step_length value. globalization_fixed_step_length must be a float in [0, 1].')

    @property
    def qpscaling_ub_max_abs_eig(self):
        """
        Maximum upper bound for eigenvalues of Hessian after QP scaling.
        Type: float >= 0.
        Default: 1e5.
        """
        return self.__qpscaling_ub_max_abs_eig

    @qpscaling_ub_max_abs_eig.setter
    def qpscaling_ub_max_abs_eig(self, qpscaling_ub_max_abs_eig):
        if isinstance(qpscaling_ub_max_abs_eig, float) and qpscaling_ub_max_abs_eig >= 0.:
            self.__qpscaling_ub_max_abs_eig = qpscaling_ub_max_abs_eig
        else:
            raise ValueError('Invalid qpscaling_ub_max_abs_eig value. qpscaling_ub_max_abs_eig must be a positive float.')

    @property
    def qpscaling_lb_norm_inf_grad_obj(self):
        """
        Minimum allowed lower bound for inf norm of qp gradient in QP scaling.
        Is attempted to be respected, respecting qpscaling_ub_max_abs_eig is prioritized.
        Type: float >= 0.
        Default: 1e-4.
        """
        return self.__qpscaling_lb_norm_inf_grad_obj

    @qpscaling_lb_norm_inf_grad_obj.setter
    def qpscaling_lb_norm_inf_grad_obj(self, qpscaling_lb_norm_inf_grad_obj):
        if isinstance(qpscaling_lb_norm_inf_grad_obj, float) and qpscaling_lb_norm_inf_grad_obj >= 0.:
            self.__qpscaling_lb_norm_inf_grad_obj = qpscaling_lb_norm_inf_grad_obj
        else:
            raise ValueError('Invalid qpscaling_lb_norm_inf_grad_obj value. qpscaling_lb_norm_inf_grad_obj must be a positive float.')

    @property
    def qpscaling_scale_objective(self):
        """
        String in ["NO_OBJECTIVE_SCALING", "OBJECTIVE_GERSHGORIN"]
        Default: "NO_OBJECTIVE_SCALING".

        - NO_OBJECTIVE_SCALING: no scaling of the objective
        - OBJECTIVE_GERSHGORIN: estimate max. abs. eigenvalue using Gershgorin circles as ``max_abs_eig``, then sets the objective scaling factor as ``obj_factor = min(1.0, qpscaling_ub_max_abs_eig/max_abs_eig)``
        """
        return self.__qpscaling_scale_objective

    @qpscaling_scale_objective.setter
    def qpscaling_scale_objective(self, qpscaling_scale_objective):
        qpscaling_scale_objective_types = ["NO_OBJECTIVE_SCALING", "OBJECTIVE_GERSHGORIN"]
        if not qpscaling_scale_objective in qpscaling_scale_objective_types:
            raise ValueError(f'Invalid qpscaling_scale_objective value. Must be in {qpscaling_scale_objective_types}, got {qpscaling_scale_objective}.')
        self.__qpscaling_scale_objective = qpscaling_scale_objective

    @property
    def qpscaling_scale_constraints(self):
        """
        String in ["NO_CONSTRAINT_SCALING", "INF_NORM"]
        Default: "NO_CONSTRAINT_SCALING".

        - NO_CONSTRAINT_SCALING: no scaling of the constraints
        - INF_NORM: scales each constraint except simple bounds by factor ``1.0 / max(inf_norm_coeff, inf_norm_constraint_bound)``, such that the inf-norm of the constraint coefficients and bounds is <= 1.0.
        Slack penalties are adjusted accordingly to get an equivalent solution.
        First, the cost is scaled, then the constraints.
        """
        return self.__qpscaling_scale_constraints

    @qpscaling_scale_constraints.setter
    def qpscaling_scale_constraints(self, qpscaling_scale_constraints):
        qpscaling_scale_constraints_types = ["NO_CONSTRAINT_SCALING", "INF_NORM"]
        if not qpscaling_scale_constraints in qpscaling_scale_constraints_types:
            raise ValueError(f'Invalid qpscaling_scale_constraints value. Must be in {qpscaling_scale_constraints_types}, got {qpscaling_scale_constraints}.')
        self.__qpscaling_scale_constraints = qpscaling_scale_constraints

    @property
    def nlp_qp_tol_strategy(self):
        """
        Strategy for setting the QP tolerances in the NLP solver.
        String in ["ADAPTIVE_CURRENT_RES_JOINT", "ADAPTIVE_QPSCALING", "FIXED_QP_TOL"]

        - FIXED_QP_TOL: uses the fixed QP solver tolerances set by the properties ``qp_solver_tol_stat``, ``qp_solver_tol_eq``, ``qp_solver_tol_ineq``, ``qp_solver_tol_comp``, only this was implemented in acados <= v0.5.0.

        - ADAPTIVE_CURRENT_RES_JOINT: uses the current NLP residuals to set the QP tolerances in a joint manner.
        The QP tolerances are set as follows:
            1) ``tmp_tol_* = MIN(nlp_qp_tol_reduction_factor * inf_norm_res_*, 1e-2)``
            2) ``joint_tol = MAX(tmp_tol_* for all * in ['stat', 'eq', 'ineq', 'comp'])``
            3) ``tol_* = MAX(joint_tol, nlp_qp_tol_safety_factor * nlp_solver_tol_*)``

        - ADAPTIVE_QPSCALING: adapts the QP tolerances based on the QP scaling factors, to make NLP residuals converge to desired tolerances, if it can be achieved.
        The QP tolerances are set as follows:
            1) ``qp_tol_stat = nlp_qp_tol_safety_factor * nlp_solver_tol_stat * MIN(objective_scaling_factor, min_constraint_scaling);``
            2) ``qp_tol_eq = nlp_qp_tol_safety_factor * nlp_solver_tol_eq``
            3) ``qp_tol_ineq = nlp_qp_tol_safety_factor * nlp_solver_tol_ineq * min_constraint_scaling``
            4) ``qp_tol_comp = nlp_qp_tol_safety_factor * nlp_solver_tol_comp * min_constraint_scaling``
            5) cap all QP tolerances to a minimum of ``nlp_qp_tol_min_*``.

        Default: "FIXED_QP_TOL".
        """
        return self.__nlp_qp_tol_strategy

    @nlp_qp_tol_strategy.setter
    def nlp_qp_tol_strategy(self, nlp_qp_tol_strategy):
        nlp_qp_tol_strategy_types = ["ADAPTIVE_CURRENT_RES_JOINT", "ADAPTIVE_QPSCALING", "FIXED_QP_TOL"]
        if not nlp_qp_tol_strategy in nlp_qp_tol_strategy_types:
            raise ValueError(f'Invalid nlp_qp_tol_strategy value. Must be in {nlp_qp_tol_strategy_types}, got {nlp_qp_tol_strategy}.')
        self.__nlp_qp_tol_strategy = nlp_qp_tol_strategy

    @property
    def nlp_qp_tol_reduction_factor(self):
        """
        Factor by which the QP tolerance is smaller compared to the NLP residuals when using the ADAPTIVE_CURRENT_RES_JOINT strategy.
        Default: 1e-1.
        """
        return self.__nlp_qp_tol_reduction_factor

    @nlp_qp_tol_reduction_factor.setter
    def nlp_qp_tol_reduction_factor(self, nlp_qp_tol_reduction_factor):
        if not isinstance(nlp_qp_tol_reduction_factor, float) or nlp_qp_tol_reduction_factor < 0.0 or nlp_qp_tol_reduction_factor > 1.0:
            raise ValueError(f'Invalid nlp_qp_tol_reduction_factor value. Must be in [0, 1], got {nlp_qp_tol_reduction_factor}.')
        self.__nlp_qp_tol_reduction_factor = nlp_qp_tol_reduction_factor

    @property
    def nlp_qp_tol_safety_factor(self):
        """
        Safety factor for the QP tolerances.
        Used to ensure qp_tol* = nlp_qp_tol_safety_factor * nlp_solver_tol_* when approaching the NLP solution.
        Often QPs should be solved to a higher accuracy than the NLP solver tolerances, to ensure convergence of the NLP solver.
        Used in the ADAPTIVE_CURRENT_RES_JOINT, ADAPTIVE_QPSCALING strategies.

        Type: float in [0, 1].
        Default: 0.1.
        """
        return self.__nlp_qp_tol_safety_factor

    @nlp_qp_tol_safety_factor.setter
    def nlp_qp_tol_safety_factor(self, nlp_qp_tol_safety_factor):
        if not isinstance(nlp_qp_tol_safety_factor, float) or nlp_qp_tol_safety_factor < 0.0 or nlp_qp_tol_safety_factor > 1.0:
            raise ValueError(f'Invalid nlp_qp_tol_safety_factor value. Must be in [0, 1], got {nlp_qp_tol_safety_factor}.')
        self.__nlp_qp_tol_safety_factor = nlp_qp_tol_safety_factor

    @property
    def nlp_qp_tol_min_stat(self):
        """
        Minimum value to be set in the QP solver stationarity tolerance by ``nlp_qp_tol_strategy``, used in ``ADAPTIVE_QPSCALING``.
        Type: float > 0.
        Default: 1e-9.
        """
        return self.__nlp_qp_tol_min_stat

    @nlp_qp_tol_min_stat.setter
    def nlp_qp_tol_min_stat(self, nlp_qp_tol_min_stat):
        if isinstance(nlp_qp_tol_min_stat, float) and nlp_qp_tol_min_stat > 0:
            self.__nlp_qp_tol_min_stat = nlp_qp_tol_min_stat
        else:
            raise ValueError('Invalid nlp_qp_tol_min_stat value. nlp_qp_tol_min_stat must be a positive float.')

    @property
    def nlp_qp_tol_min_eq(self):
        """
        Minimum value to be set in the QP solver equality tolerance by ``nlp_qp_tol_strategy``, used in ``ADAPTIVE_QPSCALING``.
        Type: float > 0.
        Default: 1e-10.
        """
        return self.__nlp_qp_tol_min_eq

    @nlp_qp_tol_min_eq.setter
    def nlp_qp_tol_min_eq(self, nlp_qp_tol_min_eq):
        if isinstance(nlp_qp_tol_min_eq, float) and nlp_qp_tol_min_eq > 0:
            self.__nlp_qp_tol_min_eq = nlp_qp_tol_min_eq
        else:
            raise ValueError('Invalid nlp_qp_tol_min_eq value. nlp_qp_tol_min_eq must be a positive float.')

    @property
    def nlp_qp_tol_min_ineq(self):
        """
        Minimum value to be set in the QP solver inequality tolerance by ``nlp_qp_tol_strategy``, used in ``ADAPTIVE_QPSCALING``.
        Type: float > 0.
        Default: 1e-10.
        """
        return self.__nlp_qp_tol_min_ineq

    @nlp_qp_tol_min_ineq.setter
    def nlp_qp_tol_min_ineq(self, nlp_qp_tol_min_ineq):
        if isinstance(nlp_qp_tol_min_ineq, float) and nlp_qp_tol_min_ineq > 0:
            self.__nlp_qp_tol_min_ineq = nlp_qp_tol_min_ineq
        else:
            raise ValueError('Invalid nlp_qp_tol_min_ineq value. nlp_qp_tol_min_ineq must be a positive float.')

    @property
    def nlp_qp_tol_min_comp(self):
        """
        Minimum value to be set in the QP solver complementarity tolerance by ``nlp_qp_tol_strategy``, used in ``ADAPTIVE_QPSCALING``.
        Type: float > 0.
        Default: 1e-11.
        """
        return self.__nlp_qp_tol_min_comp

    @nlp_qp_tol_min_comp.setter
    def nlp_qp_tol_min_comp(self, nlp_qp_tol_min_comp):
        if isinstance(nlp_qp_tol_min_comp, float) and nlp_qp_tol_min_comp > 0:
            self.__nlp_qp_tol_min_comp = nlp_qp_tol_min_comp
        else:
            raise ValueError('Invalid nlp_qp_tol_min_comp value. nlp_qp_tol_min_comp must be a positive float.')

    @property
    def nlp_solver_warm_start_first_qp(self):
        """
        Flag indicating whether the first QP in an NLP solve should be warm started.
        If the warm start should be done using the NLP iterate, see :py:attr:`nlp_solver_warm_start_first_qp_from_nlp`.

        The warm start level of the QP solver is controlled by :py:attr:`qp_solver_warm_start`.

        Type: bool.
        Default: False.
        """
        return self.__nlp_solver_warm_start_first_qp

    @nlp_solver_warm_start_first_qp.setter
    def nlp_solver_warm_start_first_qp(self, nlp_solver_warm_start_first_qp):
        if isinstance(nlp_solver_warm_start_first_qp, bool):
            self.__nlp_solver_warm_start_first_qp = nlp_solver_warm_start_first_qp
        else:
            raise TypeError('Invalid nlp_solver_warm_start_first_qp value. Expected bool.')

    @property
    def nlp_solver_warm_start_first_qp_from_nlp(self):
        """
        Only relevant if :py:attr:`nlp_solver_warm_start_first_qp` is True.
        If True first QP will be initialized using values from NLP iterate, otherwise from previous QP solution.

        The warm start level of the QP solver is controlled by :py:attr:`qp_solver_warm_start`.

        Note: for now only works with HPIPM and partial condensing with N = :py:attr:`qp_solver_cond_N`
        Type: bool.
        Default: False.
        """
        return self.__nlp_solver_warm_start_first_qp_from_nlp


    @nlp_solver_warm_start_first_qp_from_nlp.setter
    def nlp_solver_warm_start_first_qp_from_nlp(self, nlp_solver_warm_start_first_qp_from_nlp):
        if not isinstance(nlp_solver_warm_start_first_qp_from_nlp, bool):
            raise TypeError('Invalid nlp_solver_warm_start_first_qp_from_nlp value. Expected bool.')
        self.__nlp_solver_warm_start_first_qp_from_nlp = nlp_solver_warm_start_first_qp_from_nlp

    @property
    def nlp_solver_warm_start_qp_from_nlp(self):
        """
        If True, every QP after the first one in an SQP solve is initialized from the NLP iterate:
        primal variables (delta form) set to zero, multipliers lam and pi copied from the NLP iterate,
        slacks t recomputed from the linearized constraints. For hard constraints with equal lower and upper
        bound (lb == ub) that are not flagged as equalities, the two multipliers are netted: only the net
        multiplier, which is all that enters stationarity, is kept, on one side.
        lam and t are made strictly positive, see
        `nlp_solver_warm_start_qp_shift`, and the QP solver is hot started from this point.
        If such a warm-started QP fails (status other than success or maximum iterations), the same QP is
        solved again cold. The number of these fallbacks in the last solve can be read with
        `get_stats('qp_warm_start_fallbacks')`.
        If also `nlp_solver_warm_start_first_qp` and `nlp_solver_warm_start_first_qp_from_nlp` are True,
        the first QP is initialized the same way.
        Overrides `qp_solver_warm_start` for these QPs.

        Note: only works with PARTIAL_CONDENSING_HPIPM with qp_solver_cond_N == N, SQP, without QP scaling
        and with a regularize_method other than CONVEXIFY.
        Type: bool.
        Default: False.
        """
        return self.__nlp_solver_warm_start_qp_from_nlp

    @nlp_solver_warm_start_qp_from_nlp.setter
    def nlp_solver_warm_start_qp_from_nlp(self, nlp_solver_warm_start_qp_from_nlp):
        if not isinstance(nlp_solver_warm_start_qp_from_nlp, bool):
            raise TypeError('Invalid nlp_solver_warm_start_qp_from_nlp value. Expected bool.')
        self.__nlp_solver_warm_start_qp_from_nlp = nlp_solver_warm_start_qp_from_nlp

    @property
    def nlp_solver_warm_start_qp_lam_t_min(self):
        """
        Lower bound on the multipliers lam and slacks t at which QPs warm started from the NLP iterate
        start, see `nlp_solver_warm_start_qp_from_nlp`. Only used if `nlp_solver_warm_start_qp_shift` is False.
        Type: float > 0.
        Default: 1e-1.
        """
        return self.__nlp_solver_warm_start_qp_lam_t_min

    @nlp_solver_warm_start_qp_lam_t_min.setter
    def nlp_solver_warm_start_qp_lam_t_min(self, nlp_solver_warm_start_qp_lam_t_min):
        if isinstance(nlp_solver_warm_start_qp_lam_t_min, (float, int)) and nlp_solver_warm_start_qp_lam_t_min > 0:
            self.__nlp_solver_warm_start_qp_lam_t_min = float(nlp_solver_warm_start_qp_lam_t_min)
        else:
            raise ValueError('Invalid nlp_solver_warm_start_qp_lam_t_min value. Expected a positive float.')

    @property
    def nlp_solver_warm_start_qp_shift(self):
        """
        How lam and t of QPs warm started from the NLP iterate are made strictly positive,
        see `nlp_solver_warm_start_qp_from_nlp`.
        If True, lam and t are shifted as given by `nlp_solver_warm_start_qp_shift_type`: the shift is
        computed from the point itself, so it needs no tuning. If no shift can be computed (zero
        complementarity), the QP is solved cold.
        If False, lam and t are bounded from below by `nlp_solver_warm_start_qp_lam_t_min`.
        Type: bool.
        Default: True.
        """
        return self.__nlp_solver_warm_start_qp_shift

    @nlp_solver_warm_start_qp_shift.setter
    def nlp_solver_warm_start_qp_shift(self, nlp_solver_warm_start_qp_shift):
        if not isinstance(nlp_solver_warm_start_qp_shift, bool):
            raise TypeError('Invalid nlp_solver_warm_start_qp_shift value. Expected bool.')
        self.__nlp_solver_warm_start_qp_shift = nlp_solver_warm_start_qp_shift

    @property
    def nlp_solver_warm_start_qp_shift_type(self):
        """
        Shift used if `nlp_solver_warm_start_qp_shift` is True.
        'ROW_SCALED': all lam and all t are shifted by the same amounts, as in Mehrotra's starting point
        heuristic, in the space where each general constraint row of [C D] has inf-norm 1; the starting
        point is invariant to the scaling of each general constraint (row and bounds). Bounds on u, x and
        slacks keep the units of their variables.
        'UNIFORM': the same shift in the original space; depends on the relative scaling of the constraints.
        Type: str.
        Default: 'ROW_SCALED'.
        """
        return self.__nlp_solver_warm_start_qp_shift_type

    @nlp_solver_warm_start_qp_shift_type.setter
    def nlp_solver_warm_start_qp_shift_type(self, nlp_solver_warm_start_qp_shift_type):
        if nlp_solver_warm_start_qp_shift_type not in ('ROW_SCALED', 'UNIFORM'):
            raise ValueError("Invalid nlp_solver_warm_start_qp_shift_type value. Expected 'ROW_SCALED' or 'UNIFORM'.")
        self.__nlp_solver_warm_start_qp_shift_type = nlp_solver_warm_start_qp_shift_type

    @property
    def levenberg_marquardt(self):
        """
        Factor for LM regularization.
        Type: float >= 0
        Default: 0.0.
        """
        return self.__levenberg_marquardt

    @levenberg_marquardt.setter
    def levenberg_marquardt(self, levenberg_marquardt):
        if isinstance(levenberg_marquardt, float) and levenberg_marquardt >= 0:
            self.__levenberg_marquardt = levenberg_marquardt
        else:
            raise ValueError('Invalid levenberg_marquardt value. levenberg_marquardt must be a positive float.')

    @property
    def sim_method_num_stages(self):
        """
        Number of stages in the integrator.
        Type: int > 0 or ndarray of ints > 0 of shape (N,).
        Default: 4
        """
        return self.__sim_method_num_stages

    @sim_method_num_stages.setter
    def sim_method_num_stages(self, sim_method_num_stages):
        self.__sim_method_num_stages = use_int_or_cast_to_1d_nparray(sim_method_num_stages, 'sim_method_num_stages')

    @property
    def sim_method_num_steps(self):
        """
        Number of steps in the integrator.
        Type: int > 0 or ndarray of ints > 0 of shape (N,).
        Default: 1
        """
        return self.__sim_method_num_steps

    @sim_method_num_steps.setter
    def sim_method_num_steps(self, sim_method_num_steps):
        self.__sim_method_num_steps = use_int_or_cast_to_1d_nparray(sim_method_num_steps, 'sim_method_num_steps')

    @property
    def sim_method_newton_iter(self):
        """
        Number of Newton iterations in implicit integrators.
        Type: int > 0
        Default: 3
        """
        return self.__sim_method_newton_iter

    @sim_method_newton_iter.setter
    def sim_method_newton_iter(self, sim_method_newton_iter):

        if isinstance(sim_method_newton_iter, int):
            self.__sim_method_newton_iter = sim_method_newton_iter
        else:
            raise ValueError('Invalid sim_method_newton_iter value. sim_method_newton_iter must be an integer.')

    @property
    def sim_method_newton_tol(self):
        """
        Tolerance of Newton system in implicit integrators.
        This option is not implemented for LIFTED_IRK
        Type: float: 0.0 means not used
        Default: 0.0
        """
        return self.__sim_method_newton_tol

    @sim_method_newton_tol.setter
    def sim_method_newton_tol(self, sim_method_newton_tol):
        if isinstance(sim_method_newton_tol, float) and sim_method_newton_tol >= 0:
            self.__sim_method_newton_tol = sim_method_newton_tol
        else:
            raise ValueError('Invalid sim_method_newton_tol value. sim_method_newton_tol must be a nonnegative float.')

    @property
    def sim_method_jac_reuse(self):
        """
        Integer determining if jacobians are reused within integrator or ndarray of ints > 0 of shape (N,).
        0: False (no reuse); 1: True (reuse)
        Default: 0
        """
        return self.__sim_method_jac_reuse

    @sim_method_jac_reuse.setter
    def sim_method_jac_reuse(self, sim_method_jac_reuse):
        self.__sim_method_jac_reuse = use_int_or_cast_to_1d_nparray(sim_method_jac_reuse, 'sim_method_jac_reuse')

    @property
    def sim_method_jac_reuse_refresh_ratio(self):
        """
        Fraction of the previous Newton step above which a reused jacobian
        is evaluated and factorized again (IRK and GNSF, with sim_method_jac_reuse = 1).
        Where the jacobian at the Newton seed differs strongly from the one at the
        solution, the simplified iteration stalls or diverges; a refresh after a step
        that contracted by less than this ratio restores convergence.
        Type: float >= 0; 0.0: never refresh.
        Default: 0.0
        """
        return self.__sim_method_jac_reuse_refresh_ratio

    @sim_method_jac_reuse_refresh_ratio.setter
    def sim_method_jac_reuse_refresh_ratio(self, sim_method_jac_reuse_refresh_ratio):
        if isinstance(sim_method_jac_reuse_refresh_ratio, float) and sim_method_jac_reuse_refresh_ratio >= 0:
            self.__sim_method_jac_reuse_refresh_ratio = sim_method_jac_reuse_refresh_ratio
        else:
            raise ValueError('Invalid sim_method_jac_reuse_refresh_ratio value. '
                             'sim_method_jac_reuse_refresh_ratio must be a nonnegative float.')

    @property
    def sim_method_exploit_singly_implicit(self):
        """
        Boolean determining if jacobians are reused, exploiting singly explicit structure in SDIRK methods.
        False (no reuse); True (reuse).
        Turning this off can be more efficient in edge cases, particularly for high stage count methods in concert with small systems.
        Default: True
        """
        return self.__sim_method_exploit_singly_implicit

    @sim_method_exploit_singly_implicit.setter
    def sim_method_exploit_singly_implicit(self, sim_method_exploit_singly_implicit):
        self.__sim_method_exploit_singly_implicit = use_int_or_cast_to_1d_nparray(sim_method_exploit_singly_implicit, 'sim_method_exploit_singly_implicit')

    @property
    def qp_solver_tol_stat(self):
        """
        QP solver stationarity tolerance.
        Used if nlp_qp_tol_strategy == "FIXED_QP_TOL".
        Default: :code:`None`
        """
        return self.__qp_solver_tol_stat

    @qp_solver_tol_stat.setter
    def qp_solver_tol_stat(self, qp_solver_tol_stat):
        if isinstance(qp_solver_tol_stat, float) and qp_solver_tol_stat > 0:
            self.__qp_solver_tol_stat = qp_solver_tol_stat
        else:
            raise ValueError('Invalid qp_solver_tol_stat value. qp_solver_tol_stat must be a positive float.')

    @property
    def qp_solver_tol_eq(self):
        """
        QP solver equality tolerance.
        Used if nlp_qp_tol_strategy == "FIXED_QP_TOL".
        Default: :code:`None`
        """
        return self.__qp_solver_tol_eq

    @qp_solver_tol_eq.setter
    def qp_solver_tol_eq(self, qp_solver_tol_eq):
        if isinstance(qp_solver_tol_eq, float) and qp_solver_tol_eq > 0:
            self.__qp_solver_tol_eq = qp_solver_tol_eq
        else:
            raise ValueError('Invalid qp_solver_tol_eq value. qp_solver_tol_eq must be a positive float.')

    @property
    def qp_solver_tol_ineq(self):
        """
        QP solver inequality tolerance.
        Used if nlp_qp_tol_strategy == "FIXED_QP_TOL".
        Default: :code:`None`
        """
        return self.__qp_solver_tol_ineq

    @qp_solver_tol_ineq.setter
    def qp_solver_tol_ineq(self, qp_solver_tol_ineq):
        if isinstance(qp_solver_tol_ineq, float) and qp_solver_tol_ineq > 0:
            self.__qp_solver_tol_ineq = qp_solver_tol_ineq
        else:
            raise ValueError('Invalid qp_solver_tol_ineq value. qp_solver_tol_ineq must be a positive float.')

    @property
    def qp_solver_tol_comp(self):
        """
        QP solver complementarity tolerance.
        Used if nlp_qp_tol_strategy == "FIXED_QP_TOL".
        Default: :code:`None`
        """
        return self.__qp_solver_tol_comp

    @qp_solver_tol_comp.setter
    def qp_solver_tol_comp(self, qp_solver_tol_comp):
        if isinstance(qp_solver_tol_comp, float) and qp_solver_tol_comp > 0:
            self.__qp_solver_tol_comp = qp_solver_tol_comp
        else:
            raise ValueError('Invalid qp_solver_tol_comp value. qp_solver_tol_comp must be a positive float.')

    @property
    def qp_solver_cond_N(self):
        """QP solver: New horizon after partial condensing.
        Set to N by default -> no condensing."""
        return self.__qp_solver_cond_N

    @qp_solver_cond_N.setter
    def qp_solver_cond_N(self, qp_solver_cond_N):
        if isinstance(qp_solver_cond_N, int) and qp_solver_cond_N >= 0:
            self.__qp_solver_cond_N = qp_solver_cond_N
        else:
            raise ValueError('Invalid qp_solver_cond_N value. qp_solver_cond_N must be a positive int.')

    @property
    def qp_solver_cond_block_size(self):
        """QP solver: list of integers of length qp_solver_cond_N + 1
        Denotes how many blocks of the original OCP are lumped together into one in partial condensing.
        Note that the last entry is the number of blocks that are condensed into the terminal cost of the partially condensed QP.
        Default: None -> compute even block size distribution based on qp_solver_cond_N
        """
        return self.__qp_solver_cond_block_size


    @qp_solver_cond_block_size.setter
    def qp_solver_cond_block_size(self, qp_solver_cond_block_size):
        if not isinstance(qp_solver_cond_block_size, list):
            raise ValueError('Invalid qp_solver_cond_block_size value. qp_solver_cond_block_size must be a list of nonnegative integers.')
        for i in qp_solver_cond_block_size:
            if not isinstance(i, int) or not i >= 0:
                raise ValueError('Invalid qp_solver_cond_block_size value. qp_solver_cond_block_size must be a list of nonnegative integers.')
        self.__qp_solver_cond_block_size = qp_solver_cond_block_size

    @property
    def qp_solver_warm_start(self):
        """
        Controls the QP solver warm start level.
        The very first QP in an NLP solve is by default not warm started, i.e. the QP warm start level for the first QP solve is set to 0.
        To warm start also the first QP, set :py:attr:`nlp_solver_warm_start_first_qp`.
        Also see :py:attr:`nlp_solver_warm_start_first_qp_from_nlp`.

        0: no warm start; 1: warm start; 2: hot start; 3: very hot start

        What warm/hot start means in detail depends on the QP solver being used.

        For HPIPM:

        - 0: primal variables set to 0, equality multipliers pi set to 0; for inequalities: t, lam set according to :py:attr:`qp_solver_t0_init`.
        - 1: primal guess is kept, equality multipliers pi set to 0; for inequalities: t, lam set according to :py:attr:`qp_solver_t0_init`. NOTE: this is the same as 0, as acados resets the initial guess of primal variables to zero, as QPs have primal variables in delta space.
        - 2: t and lam are clipped with 0.1 from below, otherwise QP initialization is exactly what is in qp_out before
        - 3: QP initialization is exactly what is in qp_out before

        For DAQP and qpOASES, as common in active-set solver literature.

        - 0: cold
        - 1: warm
        - 2: hot

        For Clarabel: does nothing

        For OSQP:

        - 0: cold
        - 1: warm

        Default: None, which is 1 for active-set (DAQP, qpOASES) and 0 otherwise.
        """
        return self.__qp_solver_warm_start

    @qp_solver_warm_start.setter
    def qp_solver_warm_start(self, qp_solver_warm_start):
        if qp_solver_warm_start in [0, 1, 2, 3]:
            self.__qp_solver_warm_start = qp_solver_warm_start
        else:
            raise ValueError('Invalid qp_solver_warm_start value. qp_solver_warm_start must be 0 or 1 or 2 or 3.')

    @property
    def qp_solver_cond_ric_alg(self):
        """
        QP solver: Determines which algorithm is used in HPIPM condensing.
        Overall Algorithm 11 in Sec. 9.1.1.4 in [Frison2015a](https://publications.syscop.de/Frison2015a.pdf) is used with        computational complexity O(N^2), O(n_x^3).

        - qp_solver_cond_ric_alg=1: Plain Algorithm 11 is used which uses the sqrt of P when computing [B, A]^T * P * [B, A].
        NOTE: this requires the Hessian blocks Q with respect to x to be strictly positive definite.

        - qp_solver_cond_ric_alg=0: Corresponds to a variant of Algorithm 11 which does not compute the sqrt of P when computing [B, A]^T * P * [B, A].

        NOTE: the HPIPM option cond_alg, is not interfaced in acados, yet, it is always set to 0.
        cond_alg=1 means using Algorithm 9, Sec. 9.1.1.2 in Frison2015a, with computational complexity O(N^3), O(n_x^2)

        Default: 1
        """
        return self.__qp_solver_cond_ric_alg

    @qp_solver_cond_ric_alg.setter
    def qp_solver_cond_ric_alg(self, qp_solver_cond_ric_alg):
        if qp_solver_cond_ric_alg in [0, 1]:
            self.__qp_solver_cond_ric_alg = qp_solver_cond_ric_alg
        else:
            raise ValueError(f'Invalid qp_solver_cond_ric_alg value. qp_solver_cond_ric_alg must be in [0, 1], got {qp_solver_cond_ric_alg}.')


    @property
    def qp_solver_ric_alg(self):
        """
        QP solver: Determines which algorithm is used in HPIPM OCP QP solver.
        0 classical Riccati, 1 square-root Riccati.

        Note: taken from [HPIPM paper]:

        (a) the classical implementation requires the reduced  (projected) Hessian with respect to the dynamics
            equality constraints to be positive definite, but allows the full-space Hessian to be indefinite)
        (b) the square-root implementation, which in order to reduce the flop count employs the Cholesky
            factorization of the Riccati recursion matrix (P), and therefore requires the full-space Hessian to be positive definite

        [HPIPM paper]: HPIPM: a high-performance quadratic programming framework for model predictive control, Frison and Diehl, 2020
        https://cdn.syscop.de/publications/Frison2020a.pdf

        Default: 1
        """
        return self.__qp_solver_ric_alg

    @qp_solver_ric_alg.setter
    def qp_solver_ric_alg(self, qp_solver_ric_alg):
        if qp_solver_ric_alg in [0, 1]:
            self.__qp_solver_ric_alg = qp_solver_ric_alg
        else:
            raise ValueError(f'Invalid qp_solver_ric_alg value. qp_solver_ric_alg must be in [0, 1], got {qp_solver_ric_alg}.')

    @property
    def qp_solver_mu0(self):
        """
        For HPIPM QP solver: Initial value for the barrier parameter.
        If 0, the default value according to hpipm_mode is used.

        Default: 0
        """
        return self.__qp_solver_mu0

    @qp_solver_mu0.setter
    def qp_solver_mu0(self, qp_solver_mu0):
        if isinstance(qp_solver_mu0, float) and qp_solver_mu0 >= 0:
            self.__qp_solver_mu0 = qp_solver_mu0
        else:
            raise ValueError('Invalid qp_solver_mu0 value. qp_solver_mu0 must be a positive float.')

    @property
    def qp_solver_t0_init(self):
        """
        For HPIPM QP solver: Initialization scheme of lambda and t slacks within HPIPM.
        Complementarity slackness condition: lambda * t = mu0, mu0 settable via :py:attr:`qp_solver_mu0`.
        Values:

        - 0: initialize lambda = sqrt(mu0), t = sqrt(mu0)
        - 1: initialize lambda = mu0, t = 1
        - 2: heuristic for primal feasibility -> slacks init from constraint residuals (clipped with 0.1 from below), bounds and general constraints are adjusted such that soft constraints start feasible, multipliers are set as mu0/t (clipped with 0.1 from below)
        - 3: initialize lambda = mu0^(3/4), t = mu0^(1/4)

        When using larger value for :py:attr:`tau_min`, it is beneficial to not use 2, as the initialization of (t, lambda) might be too far off from the central path and prevent convergence.

        NOTE: Only used if :py:attr:`qp_solver_warm_start` < 2.

        Type: int >= 0
        Default: 2
        """
        return self.__qp_solver_t0_init

    @qp_solver_t0_init.setter
    def qp_solver_t0_init(self, qp_solver_t0_init):
        if qp_solver_t0_init in [0, 1, 2, 3]:
            self.__qp_solver_t0_init = qp_solver_t0_init
        else:
            raise ValueError('Invalid qp_solver_t0_init value. Must be in [0, 1, 2, 3].')

    @property
    def tau_min(self):
        """
        Minimum value for the barrier parameter tau.
        Relevant if an interior point method is used as a (sub)solver, right now this is only HPIPM.
        If no interior point method is used, this is set to 0.
        Exception: with PARTIAL_CONDENSING_DAQP, tau_min > 0 only smooths the solution sensitivities (the QP solutions
        stay exact). Set it only on the solver used for the sensitivities: an SQP method with it might not converge.
        HPIPM differentiates the solution of the barrier problem. DAQP instead differentiates at the exact solution, with
        each active inequality constraint (multiplier lam) replaced by a quadratic penalty with weight lam^2/tau_min.
        The sensitivities of, e.g., a saturated input are then nonzero. Inactive constraints are not smoothed.

        Default: 0
        """
        return self.__tau_min

    @tau_min.setter
    def tau_min(self, tau_min):
        if isinstance(tau_min, float) and tau_min >= 0:
            self.__tau_min = tau_min
        else:
            raise ValueError('Invalid tau_min value. tau_min must be a positive float.')

    @property
    def qp_solver_binary_horizon(self):
        """
        For PARTIAL_CONDENSING_DAQP with binary constraints (`idxbinu`, `idxbinx`, `idxbing`):
        the stages at which the binary constraints are enforced by branch and bound.
        Values:

        - -1: all stages
        - k > 0: only the stages t < k, relaxed to their ranges at the others
        - 0: relaxed at all stages (no branch and bound, with multipliers, e.g. for the AS-RTI preparation)

        Switching to and from 0 at runtime (`options_set('qp_binary_horizon', ...)`) needs no new setup of DAQP.

        Type: int >= -1
        Default: -1
        """
        return self.__qp_solver_binary_horizon

    @qp_solver_binary_horizon.setter
    def qp_solver_binary_horizon(self, qp_solver_binary_horizon):
        if isinstance(qp_solver_binary_horizon, int) and qp_solver_binary_horizon >= -1:
            self.__qp_solver_binary_horizon = qp_solver_binary_horizon
        else:
            raise ValueError('Invalid qp_solver_binary_horizon value. Must be an int >= -1.')

    @property
    def qp_solver_rel_subopt(self):
        """
        For PARTIAL_CONDENSING_DAQP with binary constraints: relative suboptimality of branch and bound.
        Branch and bound stops when no node can improve the objective J of the best binary solution
        by more than qp_solver_abs_subopt + qp_solver_rel_subopt*|J|.

        Type: float >= 0
        Default: 0.0 (optimal)
        """
        return self.__qp_solver_rel_subopt

    @qp_solver_rel_subopt.setter
    def qp_solver_rel_subopt(self, qp_solver_rel_subopt):
        if isinstance(qp_solver_rel_subopt, float) and qp_solver_rel_subopt >= 0:
            self.__qp_solver_rel_subopt = qp_solver_rel_subopt
        else:
            raise ValueError('Invalid qp_solver_rel_subopt value. Must be a nonnegative float.')

    @property
    def qp_solver_abs_subopt(self):
        """
        For PARTIAL_CONDENSING_DAQP with binary constraints: absolute suboptimality of branch and bound,
        see `qp_solver_rel_subopt`.

        Type: float >= 0
        Default: 0.0 (optimal)
        """
        return self.__qp_solver_abs_subopt

    @qp_solver_abs_subopt.setter
    def qp_solver_abs_subopt(self, qp_solver_abs_subopt):
        if isinstance(qp_solver_abs_subopt, float) and qp_solver_abs_subopt >= 0:
            self.__qp_solver_abs_subopt = qp_solver_abs_subopt
        else:
            raise ValueError('Invalid qp_solver_abs_subopt value. Must be a nonnegative float.')

    @property
    def solution_sens_qp_t_lam_min(self):
        """
        When computing the solution sensitivities using the function ``setup_qp_matrices_and_factorize()``, this value is used to clip the values lambda and t slack values of the QP iterate before factorization.

        Default: 1e-9
        """
        return self.__solution_sens_qp_t_lam_min

    @solution_sens_qp_t_lam_min.setter
    def solution_sens_qp_t_lam_min(self, solution_sens_qp_t_lam_min):
        if isinstance(solution_sens_qp_t_lam_min, float) and solution_sens_qp_t_lam_min >= 0:
            self.__solution_sens_qp_t_lam_min = solution_sens_qp_t_lam_min
        else:
            raise ValueError('Invalid solution_sens_qp_t_lam_min value. solution_sens_qp_t_lam_min must be a nonnegative float.')

    @property
    def qp_solver_iter_max(self):
        """
        QP solver: maximum number of iterations.
        Type: int > 0
        Default: None, which is set to 2000 for active-set and first-order methods (DAQP, qpOASES, OSQP) and 50 otherwise.
        """
        return self.__qp_solver_iter_max


    @qp_solver_iter_max.setter
    def qp_solver_iter_max(self, qp_solver_iter_max):
        if isinstance(qp_solver_iter_max, int) and qp_solver_iter_max >= 0:
            self.__qp_solver_iter_max = qp_solver_iter_max
        else:
            raise ValueError('Invalid qp_solver_iter_max value. qp_solver_iter_max must be a positive int.')

    @property
    def as_rti_iter(self):
        """
        Maximum number of iterations in the advanced-step real-time iteration.
        Default: 1
        """
        return self.__as_rti_iter

    @as_rti_iter.setter
    def as_rti_iter(self, as_rti_iter):
        if isinstance(as_rti_iter, int) and as_rti_iter >= 0:
            self.__as_rti_iter = as_rti_iter
        else:
            raise ValueError('Invalid as_rti_iter value. as_rti_iter must be a nonnegative int.')

    @property
    def with_oscillation_detection(self):
        """
        Flag indicating whether oscillations of the NLP residual should be detected.
        If the residual does not decrease sufficiently over a window of iterations, a Levenberg-Marquardt damping
        is activated, and increased on every further detection; while the residual decreases, the damping is halved.
        Supported for nlp_solver_type SQP, SQP_WITH_FEASIBLE_QP and DDP.

        Type: bool
        Default: False
        """
        return self.__with_oscillation_detection

    @with_oscillation_detection.setter
    def with_oscillation_detection(self, with_oscillation_detection):
        if not isinstance(with_oscillation_detection, bool):
            raise TypeError('Invalid with_oscillation_detection value, must be bool.')
        self.__with_oscillation_detection = with_oscillation_detection

    @property
    def force_full_step(self):
        """
        If True, the full QP step is always taken, i.e. the step size is 1.0 in every iteration.
        This bypasses the globalization strategy specified in ``globalization``, including second-order corrections and
        ``globalization_fixed_step_length``, as well as Anderson acceleration.

        Regularization and (adaptive) Levenberg-Marquardt terms are not affected, as they define the QP and not the step size.

        Only supported for nlp_solver_type SQP and SQP_WITH_FEASIBLE_QP, not for DDP and SQP_RTI.

        Can be changed between solver calls using ``AcadosOcpSolver.options_set('force_full_step', value)``.

        Type: bool
        Default: False
        """
        return self.__force_full_step

    @force_full_step.setter
    def force_full_step(self, force_full_step):
        if not isinstance(force_full_step, bool):
            raise TypeError('Invalid force_full_step value, must be bool.')
        self.__force_full_step = force_full_step

    @property
    def with_anderson_acceleration(self):
        """
        Determines if algorithm uses Anderson accelerations.
        Only depth one is supported.
        Anderson accelerations are performed whenever the infinity norm of the KKT residual is < ``anderson_activation_threshold``.
        Only supported for globalization == 'FIXED_STEP'.

        Type: bool
        Default: False
        """
        return self.__with_anderson_acceleration

    @with_anderson_acceleration.setter
    def with_anderson_acceleration(self, with_anderson_acceleration):
        if not isinstance(with_anderson_acceleration, bool):
            raise TypeError('Invalid with_anderson_acceleration value, must be bool.')
        self.__with_anderson_acceleration = with_anderson_acceleration

    @property
    def anderson_activation_threshold(self):
        """
        Only relevant if with_anderson_acceleration == True.
        Anderson accelerations are performed whenever the infinity norm of the KKT residual is < ``anderson_activation_threshold``.

        If the KKT residual norm is larger than ``anderson_activation_threshold``, no Anderson acceleration is performed.

        In the language of [Pollock2021, Sec. 5.1]*, this corresponds to specifying an "initial regime", consisting of iterates with KKT residual norm > ``anderson_activation_threshold`` and an (pre-)asymptotic regime, where the residual norm is <= ``anderson_activation_threshold``.
        In the initial regime, no Anderson acceleration is performed, i.e. depth $m=0$.
        In the (pre-)asymptotic regime, Anderson acceleration with depth $m=1$ is performed.

        *[Pollock2021] Anderson acceleration for contractive and noncontractive operators, Sara Pollock, IMA Journal of Numerical Analysis, 2021

        Type: float
        Default: 1e1
        """
        return self.__anderson_activation_threshold


    @anderson_activation_threshold.setter
    def anderson_activation_threshold(self, anderson_activation_threshold):
        if not isinstance(anderson_activation_threshold, float):
            raise TypeError('Invalid anderson_activation_threshold value, must be float.')
        self.__anderson_activation_threshold = anderson_activation_threshold

    @property
    def as_rti_level(self):
        """
        Level of the advanced-step real-time iteration.

        LEVEL-A: 0
        LEVEL-B: 1
        LEVEL-C: 2
        LEVEL-D: 3
        STANDARD_RTI: 4

        Default: 4
        """
        return self.__as_rti_level

    @as_rti_level.setter
    def as_rti_level(self, as_rti_level):
        if as_rti_level in [0, 1, 2, 3, 4]:
            self.__as_rti_level = as_rti_level
        else:
            raise ValueError('Invalid as_rti_level value must be in [0, 1, 2, 3, 4].')


    @property
    def with_adaptive_levenberg_marquardt(self):
        """
        So far: Only relevant for DDP
        Flag indicating whether adaptive levenberg marquardt should be used.
        This is useful for NLS or LS problem where the residual goes to zero since
        quadratic local convergence can be achieved.
        type: bool
        """
        return self.__with_adaptive_levenberg_marquardt

    @with_adaptive_levenberg_marquardt.setter
    def with_adaptive_levenberg_marquardt(self, with_adaptive_levenberg_marquardt):
        if isinstance(with_adaptive_levenberg_marquardt, bool):
            self.__with_adaptive_levenberg_marquardt = with_adaptive_levenberg_marquardt
        else:
            raise TypeError('Invalid with_adaptive_levenberg_marquardt value. Expected bool.')

    @property
    def adaptive_levenberg_marquardt_lam(self):
        """
        So far: Only relevant for DDP
        Flag defining the value of lambda in the adaptive levenberg_marquardt.
        Must be > 1.
        type: float
        """
        return self.__adaptive_levenberg_marquardt_lam

    @adaptive_levenberg_marquardt_lam.setter
    def adaptive_levenberg_marquardt_lam(self, adaptive_levenberg_marquardt_lam):
        if isinstance(adaptive_levenberg_marquardt_lam, float) and adaptive_levenberg_marquardt_lam >= 1.0:
            self.__adaptive_levenberg_marquardt_lam = adaptive_levenberg_marquardt_lam
        else:
            raise ValueError('Invalid adaptive_levenberg_marquardt_lam value. adaptive_levenberg_marquardt_lam must be a float greater 1.0.')

    @property
    def adaptive_levenberg_marquardt_mu_min(self):
        """
        So far: Only relevant for DDP
        Flag defining the value of mu_min in the adaptive levenberg_marquardt.
        Must be > 0.
        type: float
        """
        return self.__adaptive_levenberg_marquardt_mu_min

    @adaptive_levenberg_marquardt_mu_min.setter
    def adaptive_levenberg_marquardt_mu_min(self, adaptive_levenberg_marquardt_mu_min):
        if isinstance(adaptive_levenberg_marquardt_mu_min, float) and adaptive_levenberg_marquardt_mu_min >= 0.0:
            self.__adaptive_levenberg_marquardt_mu_min = adaptive_levenberg_marquardt_mu_min
        else:
            raise ValueError('Invalid adaptive_levenberg_marquardt_mu_min value. adaptive_levenberg_marquardt_mu_min must be a positive float.')

    @property
    def adaptive_levenberg_marquardt_mu0(self):
        """
        So far: Only relevant for DDP
        Flag defining the value of mu0 in the adaptive levenberg_marquardt.
        Must be > 0.
        type: float
        """
        return self.__adaptive_levenberg_marquardt_mu0

    @adaptive_levenberg_marquardt_mu0.setter
    def adaptive_levenberg_marquardt_mu0(self, adaptive_levenberg_marquardt_mu0):
        if isinstance(adaptive_levenberg_marquardt_mu0, float) and adaptive_levenberg_marquardt_mu0 >= 0.0:
            self.__adaptive_levenberg_marquardt_mu0 = adaptive_levenberg_marquardt_mu0
        else:
            raise ValueError('Invalid adaptive_levenberg_marquardt_mu0 value. adaptive_levenberg_marquardt_mu0 must be a positive float.')

    @property
    def adaptive_levenberg_marquardt_obj_scalar(self):
        """
        So far: Only relevant for DDP
        Flag defining the value of the scalar that is multiplied with the NLP
        objective function in the adaptive levenberg_marquardt.
        Must be > 0.
        Default: 2.0
        type: float
        """
        return self.__adaptive_levenberg_marquardt_obj_scalar

    @adaptive_levenberg_marquardt_obj_scalar.setter
    def adaptive_levenberg_marquardt_obj_scalar(self, adaptive_levenberg_marquardt_obj_scalar):
        if isinstance(adaptive_levenberg_marquardt_obj_scalar, float) and adaptive_levenberg_marquardt_obj_scalar >= 0.0:
            self.__adaptive_levenberg_marquardt_obj_scalar = adaptive_levenberg_marquardt_obj_scalar
        else:
            raise ValueError('Invalid adaptive_levenberg_marquardt_obj_scalar value. adaptive_levenberg_marquardt_obj_scalar must be a positive float.')

    @property
    def log_primal_step_norm(self):
        """
        Flag indicating whether the max norm of the primal steps should be logged.
        This is implemented only for solver types ``SQP``, ``SQP_WITH_FEASIBLE_QP``.
        Default: False
        """
        return self.__log_primal_step_norm

    @log_primal_step_norm.setter
    def log_primal_step_norm(self, val):
        if not isinstance(val, bool):
            raise TypeError('Invalid log_primal_step_norm value. Expected bool.')
        self.__log_primal_step_norm = val

    @property
    def log_dual_step_norm(self):
        """
        Flag indicating whether the max norm of the dual steps should be logged.
        This is implemented only for solver types ``SQP``, ``SQP_WITH_FEASIBLE_QP``.
        Default: False
        """
        return self.__log_dual_step_norm

    @log_dual_step_norm.setter
    def log_dual_step_norm(self, val):
        if not isinstance(val, bool):
            raise TypeError('Invalid log_dual_step_norm value. Expected bool.')
        self.__log_dual_step_norm = val

    @property
    def store_iterates(self):
        """
        Flag indicating whether the intermediate primal-dual iterates should be stored.
        This is implemented only for solver types `SQP` and `DDP`.
        Default: False
        """
        return self.__store_iterates

    @store_iterates.setter
    def store_iterates(self, val):
        if isinstance(val, bool):
            self.__store_iterates = val
        else:
            raise TypeError('Invalid store_iterates value. Expected bool.')

    @property
    def timeout_max_time(self):
        """
        Maximum time before solver timeout. If 0, there is no timeout.
        A timeout is triggered if the condition
        ``current_time_tot + predicted_per_iteration_time > timeout_max_time``
        is satisfied at the end of an SQP iteration.
        The value of ``predicted_per_iteration_time`` is estimated using ``timeout_heuristic``.
        Currently implemented for SQP and SQP_WITH_FEASIBLE_QP.
        Default: 0.
        """
        return self.__timeout_max_time

    @timeout_max_time.setter
    def timeout_max_time(self, val):
        if isinstance(val, float) and val >= 0:
            self.__timeout_max_time = val
        else:
            raise ValueError('Invalid timeout_max_time value. Expected nonnegative float.')

    @property
    def timeout_heuristic(self):
        """
        Heuristic to be used for predicting the runtime of the next SQP iteration, cf. `timeout_max_time`.
        Possible values are "MAX_CALL", "MAX_OVERALL", "LAST", "AVERAGE", "ZERO".
        MAX_CALL: Use the maximum time per iteration for the current solver call as estimate.
        MAX_OVERALL: Use the maximum time per iteration over all solver calls as estimate.
        LAST: Use the time required by the last iteration as estimate.
        AVERAGE: Use an exponential moving average of the previous per iteration times as estimate (weight is currently fixed at 0.5).
        ZERO: Use 0 as estimate.
        Currently implemented for SQP and SQP_WITH_FEASIBLE_QP.
        Default: ZERO.
        """
        return self.__timeout_heuristic

    @timeout_heuristic.setter
    def timeout_heuristic(self, val):
        if val in ["MAX_CALL", "MAX_OVERALL", "LAST", "AVERAGE", "ZERO"]:
            self.__timeout_heuristic = val
        else:
            raise ValueError('Invalid timeout_heuristic value. Expected value in ["MAX_CALL", "MAX_OVERALL", "LAST", "AVERAGE", "ZERO"].')

    @property
    def tol(self):
        """
        NLP solver tolerance. Sets or gets the max of :py:attr:`nlp_solver_tol_eq`,
        :py:attr:`nlp_solver_tol_ineq`, :py:attr:`nlp_solver_tol_comp`
        and :py:attr:`nlp_solver_tol_stat`.
        """
        return max([self.__nlp_solver_tol_eq, self.__nlp_solver_tol_ineq,\
                    self.__nlp_solver_tol_comp, self.__nlp_solver_tol_stat])

    @tol.setter
    def tol(self, tol):
        if isinstance(tol, float) and tol > 0:
            self.__nlp_solver_tol_eq = tol
            self.__nlp_solver_tol_ineq = tol
            self.__nlp_solver_tol_stat = tol
            self.__nlp_solver_tol_comp = tol
        else:
            raise ValueError('Invalid tol value. tol must be a positive float.')

    @property
    def qp_tol(self):
        """
        QP solver tolerance.
        Sets all of the following at once or gets the max of
        :py:attr:`qp_solver_tol_eq`, :py:attr:`qp_solver_tol_ineq`,
        :py:attr:`qp_solver_tol_comp` and
        :py:attr:`qp_solver_tol_stat`.
        """
        return max([self.__qp_solver_tol_eq, self.__qp_solver_tol_ineq,\
                    self.__qp_solver_tol_comp, self.__qp_solver_tol_stat])

    @qp_tol.setter
    def qp_tol(self, qp_tol):
        if isinstance(qp_tol, float) and qp_tol > 0:
            self.__qp_solver_tol_eq = qp_tol
            self.__qp_solver_tol_ineq = qp_tol
            self.__qp_solver_tol_stat = qp_tol
            self.__qp_solver_tol_comp = qp_tol
        else:
            raise ValueError('Invalid qp_tol value. qp_tol must be a positive float.')

    @property
    def nlp_solver_tol_stat(self):
        """
        NLP solver stationarity tolerance.
        Type: float > 0
        Default: 1e-6
        """
        return self.__nlp_solver_tol_stat

    @nlp_solver_tol_stat.setter
    def nlp_solver_tol_stat(self, nlp_solver_tol_stat):
        if isinstance(nlp_solver_tol_stat, float) and nlp_solver_tol_stat > 0:
            self.__nlp_solver_tol_stat = nlp_solver_tol_stat
        else:
            raise ValueError('Invalid nlp_solver_tol_stat value. nlp_solver_tol_stat must be a positive float.')

    @property
    def nlp_solver_tol_eq(self):
        """NLP solver equality tolerance"""
        return self.__nlp_solver_tol_eq

    @nlp_solver_tol_eq.setter
    def nlp_solver_tol_eq(self, nlp_solver_tol_eq):
        if isinstance(nlp_solver_tol_eq, float) and nlp_solver_tol_eq > 0:
            self.__nlp_solver_tol_eq = nlp_solver_tol_eq
        else:
            raise ValueError('Invalid nlp_solver_tol_eq value. nlp_solver_tol_eq must be a positive float.')

    @property
    def nlp_solver_tol_min_step_norm(self):
        """
        NLP solver tolerance for minimal step norm. Solver terminates if
        step norm is below given value. If value is 0.0, then the solver does not
        test for the small step.

        Type: float
        Default: None

        If None:
        in case of FUNNEL_L1PEN_LINESEARCH: 1e-12
        otherwise: 0.0
         """
        return self.__nlp_solver_tol_min_step_norm

    @nlp_solver_tol_min_step_norm.setter
    def nlp_solver_tol_min_step_norm(self, nlp_solver_tol_min_step_norm):
        if isinstance(nlp_solver_tol_min_step_norm, float) and nlp_solver_tol_min_step_norm >= 0.0:
            self.__nlp_solver_tol_min_step_norm = nlp_solver_tol_min_step_norm
        else:
            raise ValueError('Invalid nlp_solver_tol_min_step_norm value. nlp_solver_tol_min_step_norm must be a positive float.')

    @property
    def globalization_alpha_min(self):
        """Minimal step size for globalization.

        default: None.

        If None is given:

        - in case of FUNNEL_L1PEN_LINESEARCH, value is set to 1e-17.
        - in case of MERIT_BACKTRACKING, value is set to 0.05.
        """
        return self.__globalization_alpha_min

    @globalization_alpha_min.setter
    def globalization_alpha_min(self, globalization_alpha_min):
        self.__globalization_alpha_min = globalization_alpha_min

    @property
    def reg_epsilon(self):
        """Epsilon for regularization, used if regularize_method in ['PROJECT', 'MIRROR', 'CONVEXIFY', 'GERSHGORIN_LEVENBERG_MARQUARDT'].

        Type: float.
        Default: 1e-4.
        """
        return self.__reg_epsilon

    @reg_epsilon.setter
    def reg_epsilon(self, reg_epsilon):
        if not isinstance(reg_epsilon, float) or reg_epsilon < 0:
            raise ValueError(f'Invalid reg_epsilon value, expected float >= 0, got {reg_epsilon}')
        self.__reg_epsilon = reg_epsilon

    @property
    def reg_max_cond_block(self):
        """Maximum condition number of each Hessian block after regularization with regularize_method in ['PROJECT', 'MIRROR'] and reg_adaptive_eps = True

        Type: float
        Default: 1e7
        """
        return self.__reg_max_cond_block

    @reg_max_cond_block.setter
    def reg_max_cond_block(self, reg_max_cond_block):
        if not isinstance(reg_max_cond_block, float) or reg_max_cond_block < 1.0:
            raise ValueError('Invalid reg_max_cond_block value, expected float > 1.0.')
        self.__reg_max_cond_block = reg_max_cond_block

    @property
    def reg_adaptive_eps(self):
        """Determines if epsilon is chosen adaptively in regularization
        used if regularize_method in ['PROJECT', 'MIRROR']

        If true, epsilon is chosen block-wise based on reg_max_cond_block.
        Otherwise, epsilon is chosen globally based on reg_epsilon.

        Type: bool
        Default: False
        """
        return self.__reg_adaptive_eps

    @reg_adaptive_eps.setter
    def reg_adaptive_eps(self, reg_adaptive_eps):
        if not isinstance(reg_adaptive_eps, bool):
            raise TypeError(f'Invalid reg_adaptive_eps value, expected bool, got {reg_adaptive_eps}')
        self.__reg_adaptive_eps = reg_adaptive_eps

    @property
    def reg_min_epsilon(self):
        """Minimum value for epsilon if regularize_method in ['PROJECT', 'MIRROR'] is used with reg_adaptive_eps.

        Type: float
        Default: 1e-8
        """
        return self.__reg_min_epsilon

    @reg_min_epsilon.setter
    def reg_min_epsilon(self, reg_min_epsilon):
        if not isinstance(reg_min_epsilon, float) or reg_min_epsilon < 0:
            raise ValueError(f'Invalid reg_min_epsilon value, expected float > 0, got {reg_min_epsilon}')
        self.__reg_min_epsilon = reg_min_epsilon

    @property
    def globalization_alpha_reduction(self):
        """Step size reduction factor for globalization MERIT_BACKTRACKING and
        FUNNEL_L1PEN_LINESEARCH

        Type: float
        Default: 0.7.
        """
        return self.__globalization_alpha_reduction

    @globalization_alpha_reduction.setter
    def globalization_alpha_reduction(self, globalization_alpha_reduction):
        self.__globalization_alpha_reduction = globalization_alpha_reduction

    @property
    def globalization_line_search_use_sufficient_descent(self):
        """
        Determines if sufficient descent (Armijo) condition is used in line search.
        Type: int; 0 or 1;
        default: 0.
        """
        return self.__globalization_line_search_use_sufficient_descent

    @globalization_line_search_use_sufficient_descent.setter
    def globalization_line_search_use_sufficient_descent(self, globalization_line_search_use_sufficient_descent):
        if globalization_line_search_use_sufficient_descent in [0, 1]:
            self.__globalization_line_search_use_sufficient_descent = globalization_line_search_use_sufficient_descent
        else:
            raise ValueError(f'Invalid value for globalization_line_search_use_sufficient_descent. Possible values are 0, 1, got {globalization_line_search_use_sufficient_descent}')

    @property
    def globalization_eps_sufficient_descent(self):
        """
        Factor for sufficient descent (Armijo) condition, see also globalization_line_search_use_sufficient_descent.

        Type: float,
        Default: None.

        If None is given:

        - in case of FUNNEL_L1PEN_LINESEARCH, value is set to 1e-6.
        - in case of MERIT_BACKTRACKING, value is set to 1e-4.
        """
        return self.__globalization_eps_sufficient_descent

    @globalization_eps_sufficient_descent.setter
    def globalization_eps_sufficient_descent(self, globalization_eps_sufficient_descent):
        if isinstance(globalization_eps_sufficient_descent, float) and globalization_eps_sufficient_descent > 0:
            self.__globalization_eps_sufficient_descent = globalization_eps_sufficient_descent
        else:
            raise ValueError('Invalid globalization_eps_sufficient_descent value. globalization_eps_sufficient_descent must be a positive float.')

    @property
    def globalization_use_SOC(self):
        """
        Determines if second order correction (SOC) is done when using MERIT_BACKTRACKING.
        SOC is done if preliminary line search does not return full step.
        Type: int; 0 or 1;
        default: 0.
        """
        return self.__globalization_use_SOC

    @globalization_use_SOC.setter
    def globalization_use_SOC(self, globalization_use_SOC):
        if globalization_use_SOC in [0, 1]:
            self.__globalization_use_SOC = globalization_use_SOC
        else:
            raise ValueError(f'Invalid value for globalization_use_SOC. Possible values are 0, 1, got {globalization_use_SOC}')

    @property
    def globalization_full_step_dual(self):
        """
        Determines if dual variables are updated with full steps (alpha=1.0) when primal variables are updated with smaller step.

        Type: int; 0 or 1;
        default for funnel globalization: 1
        default else: 0.
        """
        return self.__globalization_full_step_dual

    @globalization_full_step_dual.setter
    def globalization_full_step_dual(self, globalization_full_step_dual):
        if globalization_full_step_dual in [0, 1]:
            self.__globalization_full_step_dual = globalization_full_step_dual
        else:
            raise ValueError(f'Invalid value for globalization_full_step_dual. Possible values are 0, 1, got {globalization_full_step_dual}')

    @property
    def globalization_funnel_init_increase_factor(self):
        """
        Increase factor for initialization of funnel width.
        Initial funnel is max(globalization_funnel_init_upper_bound, globalization_funnel_init_increase_factor * initial_infeasibility)

        Type: float
        Default: 15.0
        """
        return self.__globalization_funnel_init_increase_factor

    @globalization_funnel_init_increase_factor.setter
    def globalization_funnel_init_increase_factor(self, globalization_funnel_init_increase_factor):
        if globalization_funnel_init_increase_factor > 1.0:
            self.__globalization_funnel_init_increase_factor = globalization_funnel_init_increase_factor
        else:
            raise ValueError(f'Invalid value for globalization_funnel_init_increase_factor. Should be > 1, got {globalization_funnel_init_increase_factor}')

    @property
    def globalization_funnel_init_upper_bound(self):
        """
        Initial upper bound for funnel width.
        Initial funnel is max(globalization_funnel_init_upper_bound, globalization_funnel_init_increase_factor * initial_infeasibility)

        Type: float
        Default: 1.0
        """
        return self.__globalization_funnel_init_upper_bound

    @globalization_funnel_init_upper_bound.setter
    def globalization_funnel_init_upper_bound(self, globalization_funnel_init_upper_bound):
        if globalization_funnel_init_upper_bound > 0.0:
            self.__globalization_funnel_init_upper_bound = globalization_funnel_init_upper_bound
        else:
             raise ValueError(f'Invalid value for globalization_funnel_init_upper_bound. Should be > 0, got {globalization_funnel_init_upper_bound}')

    @property
    def globalization_funnel_sufficient_decrease_factor(self):
        """
        Sufficient decrease factor for infeasibility in h iteration:
        trial_infeasibility <= kappa * globalization_funnel_width

        Type: float
        Default: 0.9
        """
        return self.__globalization_funnel_sufficient_decrease_factor

    @globalization_funnel_sufficient_decrease_factor.setter
    def globalization_funnel_sufficient_decrease_factor(self, globalization_funnel_sufficient_decrease_factor):
        if globalization_funnel_sufficient_decrease_factor > 0.0 and globalization_funnel_sufficient_decrease_factor < 1.0:
            self.__globalization_funnel_sufficient_decrease_factor = globalization_funnel_sufficient_decrease_factor
        else:
            raise ValueError(f'Invalid value for globalization_funnel_sufficient_decrease_factor. Should be in (0,1), got {globalization_funnel_sufficient_decrease_factor}')

    @property
    def globalization_funnel_kappa(self):
        """
        Interpolation factor for convex combination in funnel decrease function.

        Type: float
        Default: 0.9
        """
        return self.__globalization_funnel_kappa

    @globalization_funnel_kappa.setter
    def globalization_funnel_kappa(self, globalization_funnel_kappa):
        if globalization_funnel_kappa > 0.0 and globalization_funnel_kappa < 1.0:
            self.__globalization_funnel_kappa = globalization_funnel_kappa
        else:
            raise ValueError(f'Invalid value for globalization_funnel_kappa. Should be in (0,1), got {globalization_funnel_kappa}')

    @property
    def globalization_funnel_fraction_switching_condition(self):
        """
        Multiplication factor in switching condition.

        Type: float
        Default: 1e-3
        """
        return self.__globalization_funnel_fraction_switching_condition

    @globalization_funnel_fraction_switching_condition.setter
    def globalization_funnel_fraction_switching_condition(self, globalization_funnel_fraction_switching_condition):
        if globalization_funnel_fraction_switching_condition > 0.0 and globalization_funnel_fraction_switching_condition < 1.0:
            self.__globalization_funnel_fraction_switching_condition = globalization_funnel_fraction_switching_condition
        else:
            raise ValueError(f'Invalid value for globalization_funnel_fraction_switching_condition. Should be in (0,1), got {globalization_funnel_fraction_switching_condition}')

    @property
    def eval_residual_at_max_iter(self):
        """
        Determines, if the problem data is again evaluated after the last iteration
        has been performed.
        If True, the residuals are evaluated at the last iterate and convergence will be checked.
        If False, after the last iteration, the solver will terminate with max iterations
        status, although the final iterate might fulfill the convergence criteria.

        Type: bool
        Default: None

        If None is given:
        if globalization == FUNNEL_L1PEN_LINESEARCH: true
        else: false
        """
        return self.__eval_residual_at_max_iter

    @eval_residual_at_max_iter.setter
    def eval_residual_at_max_iter(self, eval_residual_at_max_iter):
        if isinstance(eval_residual_at_max_iter, bool):
            self.__eval_residual_at_max_iter = eval_residual_at_max_iter
        else:
            raise TypeError(f'Invalid datatype for eval_residual_at_max_iter. Should be bool, got {type(eval_residual_at_max_iter)}')

    @property
    def use_constraint_hessian_in_feas_qp(self):
        """
        Determines if exact/approximate Hessian of the constraints or the identity
        matrix is used as Hessian in the feasibility QP of ``SQP_WITH_FEASIBLE_QP``

        Default: False
        """
        return self.__use_constraint_hessian_in_feas_qp

    @use_constraint_hessian_in_feas_qp.setter
    def use_constraint_hessian_in_feas_qp(self, use_constraint_hessian_in_feas_qp):
        if isinstance(use_constraint_hessian_in_feas_qp, bool):
            self.__use_constraint_hessian_in_feas_qp = use_constraint_hessian_in_feas_qp
        else:
            raise TypeError(f'Invalid datatype for use_constraint_hessian_in_feas_qp. Should be bool, got {type(use_constraint_hessian_in_feas_qp)}')

    @property
    def byrd_omojokon_slack_relaxation_factor(self):
        """
        Multiplication factor in Byrd-Omojokun bounds setup. Reduces ill-conditioning,
        but can allow convergence to unwanted infeasible stationary points.
        Type: double, >=1
        Default: 1.00001
        """
        return self.__byrd_omojokon_slack_relaxation_factor

    @byrd_omojokon_slack_relaxation_factor.setter
    def byrd_omojokon_slack_relaxation_factor(self, byrd_omojokon_slack_relaxation_factor):
        if isinstance(byrd_omojokon_slack_relaxation_factor, float):
            if byrd_omojokon_slack_relaxation_factor >= 1.0:
                self.__byrd_omojokon_slack_relaxation_factor = byrd_omojokon_slack_relaxation_factor
            else:
                raise ValueError(f'Invalid float for byrd_omojokon_slack_relaxation_factor. Must be >=1.0, got {byrd_omojokon_slack_relaxation_factor}')
        else:
            raise TypeError(f'Invalid datatype for search_direction_mode. Should be float, got {type(byrd_omojokon_slack_relaxation_factor)}')

    @property
    def search_direction_mode(self):
        """
        Determines how the search direction should be calculated in the initial
        iteration
        Type: string

        Possible entries are
        NOMINAL_QP, BYRD_OMOJOKUN, FEASIBILITY_QP

        Type: string
        Default: NOMINAL_QP
        Other options: BYRD_OMOJOKUN, FEASIBILITY_QP
        """
        return self.__search_direction_mode

    @search_direction_mode.setter
    def search_direction_mode(self, search_direction_mode):
        search_direction_modes = ('NOMINAL_QP', 'BYRD_OMOJOKUN', 'FEASIBILITY_QP')
        if isinstance(search_direction_mode, str):
            if search_direction_mode in search_direction_modes:
                self.__search_direction_mode = search_direction_mode
            else:
                raise ValueError(f'Invalid string for search_direction_mode. Possible search_direction_modes are'+', '.join(search_direction_modes) +  f', got {search_direction_mode}')
        else:
            raise TypeError(f'Invalid datatype for search_direction_mode. Should be str, got {type(search_direction_mode)}')

    @property
    def allow_direction_mode_switch_to_nominal(self):
        """
        Indicates if we allow switching back from BYRD_OMOJOKUN to NOMINAL_QP
        search direction mode

        Type: bool
        Default: True
        """
        return self.__allow_direction_mode_switch_to_nominal

    @allow_direction_mode_switch_to_nominal.setter
    def allow_direction_mode_switch_to_nominal(self, allow_direction_mode_switch_to_nominal):
        if isinstance(allow_direction_mode_switch_to_nominal, bool):
            self.__allow_direction_mode_switch_to_nominal = allow_direction_mode_switch_to_nominal
        else:
            raise TypeError(f'Invalid datatype for allow_direction_mode_switch_to_nominal. Should be str, got {type(allow_direction_mode_switch_to_nominal)}')

    @property
    def globalization_funnel_initial_penalty_parameter(self):
        """
        Initialization.

        Type: float
        Default: 1.0
        """
        return self.__globalization_funnel_initial_penalty_parameter

    @globalization_funnel_initial_penalty_parameter.setter
    def globalization_funnel_initial_penalty_parameter(self, globalization_funnel_initial_penalty_parameter):
        if globalization_funnel_initial_penalty_parameter >= 0.0 and globalization_funnel_initial_penalty_parameter <= 1.0:
            self.__globalization_funnel_initial_penalty_parameter = globalization_funnel_initial_penalty_parameter
        else:
            raise ValueError(f'Invalid value for globalization_funnel_initial_penalty_parameter. Should be in [0,1], got {globalization_funnel_initial_penalty_parameter}')

    @property
    def globalization_funnel_use_merit_fun_only(self):
        """
        If this options is set, the funnel globalization only checks a merit function.

        Type: bool
        Default: False
        """
        return self.__globalization_funnel_use_merit_fun_only

    @globalization_funnel_use_merit_fun_only.setter
    def globalization_funnel_use_merit_fun_only(self, globalization_funnel_use_merit_fun_only):
        if isinstance(globalization_funnel_use_merit_fun_only, bool):
            self.__globalization_funnel_use_merit_fun_only = globalization_funnel_use_merit_fun_only
        else:
            raise TypeError(f'Invalid type for globalization_funnel_use_merit_fun_only. Should be bool, got {globalization_funnel_use_merit_fun_only}')

    @property
    def nlp_solver_tol_ineq(self):
        """NLP solver inequality tolerance"""
        return self.__nlp_solver_tol_ineq

    @nlp_solver_tol_ineq.setter
    def nlp_solver_tol_ineq(self, nlp_solver_tol_ineq):
        if isinstance(nlp_solver_tol_ineq, float) and nlp_solver_tol_ineq > 0:
            self.__nlp_solver_tol_ineq = nlp_solver_tol_ineq
        else:
            raise ValueError('Invalid nlp_solver_tol_ineq value. nlp_solver_tol_ineq must be a positive float.')

    @property
    def nlp_solver_ext_qp_res(self):
        """
        Determines if residuals of QP are computed externally within NLP solver (for debugging).
        Residuals are computed on input/output of xcond-QP solver, i.e. before condensing and after expanding the QP solution.
        QP residuals are part of the statistics.
        Not supported for "SQP_WITH_FEASIBLE_QP".
        If tau_min > 0, the complementarity residuals is computed with respect to the corresponding barrier problem.

        Type: int; 0 or 1;
        Default: 0.
        """
        return self.__nlp_solver_ext_qp_res

    @nlp_solver_ext_qp_res.setter
    def nlp_solver_ext_qp_res(self, nlp_solver_ext_qp_res):
        if nlp_solver_ext_qp_res in [0, 1]:
            self.__nlp_solver_ext_qp_res = nlp_solver_ext_qp_res
        else:
            raise ValueError('Invalid nlp_solver_ext_qp_res value. nlp_solver_ext_qp_res must be in [0, 1].')

    @property
    def rti_log_residuals(self):
        """Determines if residuals are computed and logged within RTI / AS-RTI iterations (for debugging).

        Type: int; 0 or 1;
        Default: 0.
        """
        return self.__rti_log_residuals

    @rti_log_residuals.setter
    def rti_log_residuals(self, rti_log_residuals):
        if rti_log_residuals in [0, 1]:
            self.__rti_log_residuals = rti_log_residuals
        else:
            raise ValueError('Invalid rti_log_residuals value. rti_log_residuals must be in [0, 1].')

    @property
    def rti_log_only_available_residuals(self):
        """
        Relevant if rti_log_residuals is set to 1.
        If rti_log_only_available_residuals is set to 1, only residuals that do not require additional function evaluations are logged.

        Type: int; 0 or 1;
        Default: 0.
        """
        return self.__rti_log_only_available_residuals

    @rti_log_only_available_residuals.setter
    def rti_log_only_available_residuals(self, rti_log_only_available_residuals):
        if rti_log_only_available_residuals in [0, 1]:
            self.__rti_log_only_available_residuals = rti_log_only_available_residuals
        else:
            raise ValueError('Invalid rti_log_only_available_residuals value. rti_log_only_available_residuals must be in [0, 1].')

    @property
    def nlp_solver_tol_comp(self):
        """NLP solver complementarity tolerance"""
        return self.__nlp_solver_tol_comp

    @nlp_solver_tol_comp.setter
    def nlp_solver_tol_comp(self, nlp_solver_tol_comp):
        if isinstance(nlp_solver_tol_comp, float) and nlp_solver_tol_comp > 0:
            self.__nlp_solver_tol_comp = nlp_solver_tol_comp
        else:
            raise ValueError('Invalid nlp_solver_tol_comp value. nlp_solver_tol_comp must be a positive float.')

    @property
    def nlp_solver_max_iter(self):
        """
        NLP solver maximum number of iterations.
        Type: int >= 0
        Default: 100
        """
        return self.__nlp_solver_max_iter

    @nlp_solver_max_iter.setter
    def nlp_solver_max_iter(self, nlp_solver_max_iter):

        if isinstance(nlp_solver_max_iter, int) and nlp_solver_max_iter >= 0:
            self.__nlp_solver_max_iter = nlp_solver_max_iter
        else:
            raise ValueError('Invalid nlp_solver_max_iter value. nlp_solver_max_iter must be a nonnegative int.')

    @property
    def time_steps(self):
        """
        Vector of length ``N_horizon`` containing the time steps between the shooting nodes.
        If ``None`` set automatically to uniform discretization using :py:attr:`N_horizon` and :py:attr:`tf`.
        For nonuniform discretization: Either provide shooting_nodes or time_steps.
        Default: :code:`None`
        """
        return self.__time_steps

    @time_steps.setter
    def time_steps(self, time_steps):
        time_steps = check_if_nparray_and_flatten(time_steps, "time_steps")
        self.__time_steps = time_steps

    @property
    def shooting_nodes(self):
        """
        Vector of length ``N_horizon + 1`` containing the shooting nodes.
        If ``None`` set automatically to uniform discretization using :py:attr:`N_horizon` and :py:attr:`tf`.
        For nonuniform discretization: Either provide shooting_nodes or time_steps.
        Default: :code:`None`
        """
        return self.__shooting_nodes

    @shooting_nodes.setter
    def shooting_nodes(self, shooting_nodes):
        shooting_nodes = check_if_nparray_and_flatten(shooting_nodes, "shooting_nodes")
        self.__shooting_nodes = shooting_nodes

    @property
    def cost_scaling(self):
        """
        Vector with cost scaling factors of length ``N_horizon`` + 1.
        If ``None`` set automatically to ``[time_steps, 1.0]``.
        Default: :code:`None`
        """
        return self.__cost_scaling

    @cost_scaling.setter
    def cost_scaling(self, cost_scaling):
        cost_scaling = check_if_nparray_and_flatten(cost_scaling, "cost_scaling")
        self.__cost_scaling = cost_scaling

    @property
    def tf(self):
        """
        Prediction horizon
        Type: float > 0
        Default: :code:`None`
        """
        return self.__tf

    @tf.setter
    def tf(self, tf):
        self.__tf = tf

    @property
    def N_horizon(self):
        """
        Number of shooting intervals.

        Type: int >= 0
        Default: :code:`None`
        """
        return self.__N_horizon

    @N_horizon.setter
    def N_horizon(self, N_horizon):
        if isinstance(N_horizon, int) and N_horizon >= 0:
            self.__N_horizon = N_horizon
        else:
            raise ValueError('Invalid N_horizon value, expected non-negative integer.')

    @property
    def Tsim(self):
        """
        Time horizon for one integrator step. Automatically calculated as first time step if not provided.
        Default: :code:`None`
        """
        return self.__Tsim

    @Tsim.setter
    def Tsim(self, Tsim):
        self.__Tsim = Tsim

    @property
    def print_level(self):
        """
        Verbosity of solver log.

        Type: int >= 0
        Default: 0

        Meaning of different print levels:

        - Level 1: Print iteration log
        - Level 2: Print high level debug output in funnel globalization
        - Level 3: Print QP stats, print more detailed debug output in funnel, including objective values and infeasibilities.
        - Level 4: Print QP inputs and outputs. Please specify with max_iter how many QPs should be printed
        """
        return self.__print_level

    @print_level.setter
    def print_level(self, print_level):
        if isinstance(print_level, int) and print_level >= 0:
            self.__print_level = print_level
        else:
            raise ValueError('Invalid print_level value. print_level takes one of the values >=0.')

    @property
    def exact_hess_constr(self):
        """
        Used in case of hessian_approx == 'EXACT'.\n
        Can be used to turn off exact hessian contributions from the constraints module.
        """
        return self.__exact_hess_constr

    @exact_hess_constr.setter
    def exact_hess_constr(self, exact_hess_constr):
        exact_hess_constr = int(exact_hess_constr)
        if exact_hess_constr in [0, 1]:
            self.__exact_hess_constr = exact_hess_constr
        else:
            raise ValueError('Invalid exact_hess_constr value. exact_hess_constr takes one of the values 0, 1.')

    @property
    def exact_hess_cost(self):
        """
        Used in case of hessian_approx == 'EXACT'.\n
        Can be used to turn off exact hessian contributions from the cost module.
        """
        return self.__exact_hess_cost

    @exact_hess_cost.setter
    def exact_hess_cost(self, exact_hess_cost):
        exact_hess_cost = int(exact_hess_cost)
        if exact_hess_cost in [0, 1]:
            self.__exact_hess_cost = exact_hess_cost
        else:
            raise ValueError('Invalid exact_hess_cost value. exact_hess_cost takes one of the values 0, 1.')

    @property
    def exact_hess_dyn(self):
        """
        Used in case of hessian_approx == 'EXACT'.\n
        Can be used to turn off exact hessian contributions from the dynamics module.
        """
        return self.__exact_hess_dyn

    @exact_hess_dyn.setter
    def exact_hess_dyn(self, exact_hess_dyn):
        exact_hess_dyn = int(exact_hess_dyn)
        if exact_hess_dyn in [0, 1]:
            self.__exact_hess_dyn = exact_hess_dyn
        else:
            raise ValueError('Invalid exact_hess_dyn value. exact_hess_dyn takes one of the values 0, 1.')

    @property
    def fixed_hess(self):
        """
        Indicates if the hessian is fixed (1) or not (0).\n
        If fixed, the hessian is computed only once and not updated in the SQP loop.
        This can safely be set to 1 if there are no slacked constraints, cost module is 'LINEAR_LS' with Gauss-Newton Hessian,
        and the weighting matrix 'W' is not updated after solver creation.
        Default: 0
        """
        return self.__fixed_hess

    @fixed_hess.setter
    def fixed_hess(self, fixed_hess):
        if fixed_hess in [0, 1]:
            self.__fixed_hess = fixed_hess
        else:
            raise ValueError('Invalid fixed_hess value. fixed_hess takes one of the values 0, 1.')

    @property
    def ext_cost_num_hess(self):
        """
        Determines if custom hessian approximation for cost contribution is used (> 0).\n
        Or if hessian contribution is evaluated exactly using CasADi external function (=0 - default).
        """
        return self.__ext_cost_num_hess

    @ext_cost_num_hess.setter
    def ext_cost_num_hess(self, ext_cost_num_hess):
        if ext_cost_num_hess in [0, 1]:
            self.__ext_cost_num_hess = ext_cost_num_hess
        else:
            raise ValueError('Invalid ext_cost_num_hess value. ext_cost_num_hess takes one of the values 0, 1.')

    @property
    def cost_discretization(self):
        """
        Cost discretization: string in {'EULER', 'INTEGRATOR'}.
        Default: 'EULER'
        'EULER': cost is evaluated at shooting nodes
        'INTEGRATOR': cost is integrated over the shooting intervals - only supported for IRK integrator
        """
        return self.__cost_discretization

    @cost_discretization.setter
    def cost_discretization(self, cost_discretization):
        if cost_discretization in COST_DISCRETIZATION_TYPES:
            self.__cost_discretization = cost_discretization
        else:
            raise ValueError('Invalid cost_discretization value. Possible values are:\n\n' \
                    + ',\n'.join(COST_DISCRETIZATION_TYPES) + '.\n\nYou have: ' + cost_discretization + '.')

    @property
    def with_batch_functionality(self):
        """
        Whether the AcadosOcpBatchSolver can be used.
        In this case, the solver is compiled with openmp.
        Default: False.
        """
        return self.__with_batch_functionality


    @with_batch_functionality.setter
    def with_batch_functionality(self, with_batch_functionality):
        if isinstance(with_batch_functionality, bool):
            self.__with_batch_functionality = with_batch_functionality
        else:
            raise TypeError('Invalid with_batch_functionality value. Expected bool.')


    def set(self, attr, value):
        setattr(self, attr, value)


    @classmethod
    def from_dict(cls, dict):
        """
        Load all properties from a given dictionary (obtained from loading a generated json).
        Values that correspond to the empty list are ignored.
        """

        options = cls()

        # loop over all properties
        for attr, _ in inspect.getmembers(type(options), lambda v: isinstance(v, property)):

            value = dict.get(attr)

            if value is None:
                warnings.warn(f"Attribute {attr} not in dictionary.")
            else:
                try:
                    # check whether value is not the empty list
                    if not (isinstance(value, list) and not value):
                        setattr(options, attr, value)
                except Exception as e:
                    ValueError("Failed to load attribute {attr} from dictionary:\n" + repr(e))

        return options


class AcadosOcpQpOptions:
    """
    Class containing the options shared by all QP solvers of :class:`AcadosOcpQpSolver`.

    QP solver-specific options are available in the subclasses, e.g. :class:`AcadosQpHpipmOptions`.
    """

    _qp_solvers = ('PARTIAL_CONDENSING_HPIPM',
                   'FULL_CONDENSING_QPOASES', 'FULL_CONDENSING_HPIPM',
                   'PARTIAL_CONDENSING_QPDUNES', 'PARTIAL_CONDENSING_OSQP', 'PARTIAL_CONDENSING_CLARABEL',
                   'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_DAQP')
    _fields = ['tol_stat', 'tol_eq', 'tol_ineq', 'tol_comp', 'iter_max',
               'warm_start', 'print_level', 'cond_ric_alg']
    _pcond_fields = ['cond_N', 'cond_block_size']
    _fcond_fields = ['with_simplex_feas_detect', 'simplex_print_level', 'simplex_max_iter']
    _double_fields = ['tol_stat', 'tol_eq', 'tol_ineq', 'tol_comp']

    def __init__(self):
        self.__qp_solver = 'PARTIAL_CONDENSING_HPIPM'
        self.__tol_stat = 1e-6
        self.__tol_eq = 1e-6
        self.__tol_ineq = 1e-6
        self.__tol_comp = 1e-6
        self.__iter_max = None
        self.__warm_start = None
        self.__print_level = None
        self.__cond_N = None
        self.__cond_block_size = None
        self.__with_simplex_feas_detect = 0
        self.__simplex_print_level = 0
        self.__simplex_max_iter = 2000
        self.__cond_ric_alg = None
        self.__with_sparsity = False

    @classmethod
    def _supported_fields(cls, qp_solver: str) -> list:
        """
        Fields of this class that are passed to the C solver for the given qp_solver.
        """
        fields = list(cls._fields)
        if 'PARTIAL_CONDENSING' in qp_solver:
            fields += cls._pcond_fields
        if 'FULL_CONDENSING_HPIPM' in qp_solver:
            fields += cls._fcond_fields
        return fields

    @property
    def qp_solver(self):
        """
        QP solver to be used.

        Available solvers:
            ('PARTIAL_CONDENSING_HPIPM',
            'FULL_CONDENSING_QPOASES',
            'FULL_CONDENSING_HPIPM',
            'PARTIAL_CONDENSING_QPDUNES',
            'PARTIAL_CONDENSING_OSQP',
            'PARTIAL_CONDENSING_CLARABEL',
            'FULL_CONDENSING_DAQP',
            'PARTIAL_CONDENSING_DAQP')

        Subclasses for specific QP solvers, e.g. :class:`AcadosQpHpipmOptions`, only allow the corresponding solvers.

        Default: 'PARTIAL_CONDENSING_HPIPM'.

        QP solver statuses are mapped to the acados status definitions.
        Condensing is implemented in HPIPM, which algorithm is used depends on `cond_ric_alg`

        HPIPM status mapping:
        ::

            HPIPM status   | acados status
            -------------------------------------------------
            SUCCESS        | ACADOS_SUCCESS             0
            MAX_ITER       | ACADOS_MAXITER             2
            MIN_STEP       | ACADOS_MINSTEP             3
            NAN_SOL        | ACADOS_NAN_DETECTED        1
            INCONS_EQ      | ACADOS_INFEASIBLE          9
            ELSE           | ACADOS_UNKNOWN            -1
                             (e.g. FAILED_REG, the regularization of a singular Hessian failed)


        qpOASES status mapping:
        ::

            qpOASES status                 | acados status
            -------------------------------------------------------------
            SUCCESSFUL_RETURN              | ACADOS_SUCCESS       0
            RET_MAX_NWSR_REACHED           | ACADOS_MAXITER       2
            RET_INIT_FAILED_UNBOUNDEDNESS  | ACADOS_UNBOUNDED     6
            RET_INIT_FAILED_INFEASIBILITY  | ACADOS_INFEASIBLE    9
            ELSE                           | ACADOS_UNKNOWN      -1


        DAQP status mapping:
        ::

            DAQP status        | acados status
            ----------------------------------------------
            EXIT_OPTIMAL       | ACADOS_SUCCESS       0
            EXIT_SOFT_OPTIMAL  | ACADOS_MAXITER       0
            EXIT_ITERLIMIT     | ACADOS_MAXITER       2
            EXIT_UNBOUNDED     | ACADOS_UNBOUNDED     6
            EXIT_INFEASIBLE    | ACADOS_INFEASIBLE    9
            ELSE               | ACADOS_UNKNOWN      -1


        QPDUNES status mapping:
        ::

            QPDUNES status                          | acados status
            ---------------------------------------------------------------------
            QPDUNES_OK                              | ACADOS_SUCCESS       0
            QPDUNES_SUCC_OPTIMAL_SOLUTION_FOUND     | ACADOS_MAXITER       0
            QPDUNES_ERR_ITERATION_LIMIT_REACHED     | ACADOS_MAXITER       2
            QPDUNES_ERR_DIVISION_BY_ZERO            | ACADOS_QP_FAILURE    4
            QPDUNES_ERR_STAGE_QP_INFEASIBLE         | ACADOS_INFEASIBLE    9
            ELSE                                    | ACADOS_UNKNOWN      -1
        """
        return self.__qp_solver

    @qp_solver.setter
    def qp_solver(self, qp_solver):
        if qp_solver in self._qp_solvers:
            self.__qp_solver = qp_solver
        else:
            raise ValueError('Invalid qp_solver value. Possible values are:\n\n' \
                    + ',\n'.join(self._qp_solvers) + '.\n\nYou have: ' + qp_solver + '.\n\n')

    @property
    def tol_stat(self):
        """
        QP solver stationarity tolerance.
        Default: :code:`None`
        """
        return self.__tol_stat

    @tol_stat.setter
    def tol_stat(self, tol_stat):
        if isinstance(tol_stat, float) and tol_stat > 0:
            self.__tol_stat = tol_stat
        else:
            raise ValueError('Invalid tol_stat value. tol_stat must be a positive float.')

    @property
    def tol_eq(self):
        """
        QP solver equality tolerance.
        Default: :code:`None`
        """
        return self.__tol_eq

    @tol_eq.setter
    def tol_eq(self, tol_eq):
        if isinstance(tol_eq, float) and tol_eq > 0:
            self.__tol_eq = tol_eq
        else:
            raise ValueError('Invalid tol_eq value. tol_eq must be a positive float.')

    @property
    def tol_ineq(self):
        """
        QP solver inequality tolerance.
        Default: :code:`None`
        """
        return self.__tol_ineq

    @tol_ineq.setter
    def tol_ineq(self, tol_ineq):
        if isinstance(tol_ineq, float) and tol_ineq > 0:
            self.__tol_ineq = tol_ineq
        else:
            raise ValueError('Invalid tol_ineq value. tol_ineq must be a positive float.')

    @property
    def tol_comp(self):
        """
        QP solver complementarity tolerance.
        Default: :code:`None`
        """
        return self.__tol_comp

    @tol_comp.setter
    def tol_comp(self, tol_comp):
        if isinstance(tol_comp, float) and tol_comp > 0:
            self.__tol_comp = tol_comp
        else:
            raise ValueError('Invalid tol_comp value. tol_comp must be a positive float.')

    @property
    def iter_max(self):
        """
        QP solver: maximum number of iterations.
        Type: int > 0
        Default: None
        """
        return self.__iter_max

    @iter_max.setter
    def iter_max(self, iter_max):
        if isinstance(iter_max, int) and iter_max >= 0:
            self.__iter_max = iter_max
        else:
            raise ValueError('Invalid iter_max value. iter_max must be a positive int.')

    @property
    def warm_start(self):
        """
        Controls the QP solver warm start level.

        What warm/hot start means in detail depends on the QP solver being used.
        0: no warm start; 1: warm start; 2: hot start; 3: very hot start

        For HPIPM:

        - 0: primal variables set to 0, equality multipliers pi set to 0; for inequalities: t, lam set according to :py:attr:`~acados_template.acados_ocp_options.AcadosOcpQpHpipmOptions.t0_init`.
        - 1: primal guess is kept, equality multipliers pi set to 0; for inequalities: t, lam set according to :py:attr:`~acados_template.acados_ocp_options.AcadosOcpQpHpipmOptions.t0_init`.
        - 2: t and lam are clipped with 0.1 from below, otherwise QP initialization is exactly what is in qp_out before
        - 3: QP initialization is exactly what is in qp_out before

        For DAQP and qpOASES, as common in active-set solver literature.

        - 0: cold
        - 1: warm
        - 2: hot

        For Clarabel: does nothing

        For OSQP:

        - 0: cold
        - 1: warm

        Default: :code:`None`
        """
        return self.__warm_start

    @warm_start.setter
    def warm_start(self, warm_start):
        if warm_start in [0, 1, 2, 3]:
            self.__warm_start = warm_start
        else:
            raise ValueError('Invalid warm_start value. warm_start must be 0 or 1 or 2 or 3.')

    @property
    def print_level(self):
        """
        Print level of the QP solver.
        Default: :code:`None`
        """
        return self.__print_level

    @print_level.setter
    def print_level(self, print_level):
        if not isinstance(print_level, int):
            raise ValueError(f'Invalid print_level value. print_level must be an integer, got {type(print_level)}.')
        self.__print_level = print_level

    @property
    def cond_N(self):
        """QP solver: New horizon after partial condensing.
        Set to N by default -> no condensing.
        (PARTIAL_CONDENSING_* only)"""
        return self.__cond_N

    @cond_N.setter
    def cond_N(self, cond_N):
        if isinstance(cond_N, int) and cond_N >= 0:
            self.__cond_N = cond_N
        else:
            raise ValueError('Invalid cond_N value. cond_N must be a positive int.')

    @property
    def cond_block_size(self):
        """list of integers of length cond_N + 1
        Denotes how many blocks of the original OCP are lumped together into one in partial condensing.
        Note that the last entry is the number of blocks that are condensed into the terminal cost of the partially condensed QP.
        (PARTIAL_CONDENSING_* only)
        Default: None -> compute even block size distribution based on cond_N
        """
        return self.__cond_block_size

    @cond_block_size.setter
    def cond_block_size(self, cond_block_size):
        if not isinstance(cond_block_size, list):
            raise ValueError('Invalid cond_block_size value. cond_block_size must be a list of nonnegative integers.')
        for i in cond_block_size:
            if not isinstance(i, int) or not i >= 0:
                raise ValueError('Invalid cond_block_size value. cond_block_size must be a list of nonnegative integers.')
        self.__cond_block_size = cond_block_size

    @property
    def cond_ric_alg(self):
        """
        Determines which algorithm is used in HPIPM condensing.
        0: dont factorize hessian in the condensing; 1: factorize.
        Default: :code:`None`
        """
        return self.__cond_ric_alg

    @cond_ric_alg.setter
    def cond_ric_alg(self, cond_ric_alg):
        if cond_ric_alg in [0, 1]:
            self.__cond_ric_alg = cond_ric_alg
        else:
            raise ValueError(f'Invalid cond_ric_alg value. cond_ric_alg must be in [0, 1], got {cond_ric_alg}.')

    @property
    def with_simplex_feas_detect(self):
        """
        Toggling feasibility detection for HPIPM dense QP using feasibility LP based on simplex.
        """
        return self.__with_simplex_feas_detect

    @with_simplex_feas_detect.setter
    def with_simplex_feas_detect(self, with_simplex_feas_detect):
        if not isinstance(with_simplex_feas_detect, int):
            raise ValueError(f'Invalid with_simplex_feas_detect value. with_simplex_feas_detect must be an integer, got {type(with_simplex_feas_detect)}.')
        self.__with_simplex_feas_detect = with_simplex_feas_detect

    @property
    def simplex_print_level(self):
        """
        Setting print level of feasibility LP based on simplex, set with_simplex_feas_detect = 1.
        Print levels:

            - 0: no printing,
            - 1: print warning & final report,
            - 2: print LP in, print simplex iterations and basis
        """
        return self.__simplex_print_level

    @simplex_print_level.setter
    def simplex_print_level(self, simplex_print_level):
        if not isinstance(simplex_print_level, int):
            raise ValueError(f'Invalid simplex_print_level value. simplex_print_level must be an integer, got {type(simplex_print_level)}.')
        self.__simplex_print_level = simplex_print_level

    @property
    def simplex_max_iter(self):
        """
        Maximum number of simplex iterations of the feasibility LP, requires with_simplex_feas_detect = 1.
        """
        return self.__simplex_max_iter

    @simplex_max_iter.setter
    def simplex_max_iter(self, simplex_max_iter):
        if not isinstance(simplex_max_iter, int):
            raise ValueError(f'Invalid simplex_max_iter value. simplex_max_iter must be an integer, got {type(simplex_max_iter)}.')
        self.__simplex_max_iter = simplex_max_iter

    @property
    def with_sparsity(self):
        """
        If True, the QP is created with sparsity patterns for the matrices A, B, Q, S, R, C, D.
        The patterns are all ones by default, i.e. dense.
        Entries that are zero in a pattern are treated as zero by the QP solver.
        Currently only supported for PARTIAL_CONDENSING_OSQP.
        Default: :code:`False`
        """
        return self.__with_sparsity

    @with_sparsity.setter
    def with_sparsity(self, with_sparsity):
        if isinstance(with_sparsity, bool):
            self.__with_sparsity = with_sparsity
        else:
            raise ValueError(f'Invalid with_sparsity value. with_sparsity must be a bool, got {with_sparsity}.')

    def make_consistent(self, N_horizon: int):
        """
        Make options consistent with given N_horizon.
        """

        # condensing options
        if self.cond_N is None:
            self.cond_N = N_horizon
        if self.cond_N > N_horizon:
            raise ValueError("cond_N > N_horizon is not supported.")
        if (self.qp_solver.startswith('PARTIAL_CONDENSING_') and N_horizon > 0
                and self.cond_N == 0 and self.cond_block_size is None):
            raise ValueError("cond_N = 0 requires an explicit cond_block_size for a nonzero horizon.")

        if self.cond_block_size is not None:
            if sum(self.cond_block_size) != N_horizon:
                raise ValueError(f'sum(cond_block_size) = {sum(self.cond_block_size)} != N = {N_horizon}.')
            if len(self.cond_block_size) != self.cond_N+1:
                raise ValueError(f'cond_block_size = {self.cond_block_size} should have length cond_N+1 = {self.cond_N+1}.')

        # sparsity options
        if self.with_sparsity and self.qp_solver not in ['PARTIAL_CONDENSING_OSQP']:
            raise ValueError(f'with_sparsity is only supported for PARTIAL_CONDENSING_OSQP, but qp_solver = {self.qp_solver}.')

    def get(self, key, default=None):
        """
        Get the value of a property by key, with an optional default value if the key is not found.
        Mimic the dictionary get method for properties.
        """
        if hasattr(self.__class__, key) and isinstance(getattr(self.__class__, key), property):
            return getattr(self, key)
        return default


class AcadosOcpQpHpipmOptions(AcadosOcpQpOptions):
    """
    Class containing the options of the QP solver HPIPM, i.e. for qp_solver
    'PARTIAL_CONDENSING_HPIPM' or 'FULL_CONDENSING_HPIPM'.

    Contains all options of :class:`AcadosQpOptions` and additionally the HPIPM-specific options.
    """

    _qp_solvers = ('PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM')
    _fields = ['hpipm_mode'] + AcadosOcpQpOptions._fields + [
               'mu0', 't0_init', 'alpha_min', 'tol_dual_gap', 'reg_prim',
               'lam_min', 't_min', 'lam0_min', 't0_min', 'tau_min',
               'm_safe', 'pred_corr', 'mehr_prob', 'comp_res_exit', 'comp_res_pred', 'split_step',
               't_lam_min', 'update_fact_exit']
    _ocp_fields = ['ric_alg', 'comp_dual_sol_eq', 'var_init_scheme']
    _double_fields = AcadosOcpQpOptions._double_fields + [
                     'mu0', 'alpha_min', 'tol_dual_gap', 'reg_prim',
                     'lam_min', 't_min', 'lam0_min', 't0_min', 'tau_min',
                     'm_safe']

    def __init__(self):
        super().__init__()
        self.__hpipm_mode = "BALANCE"
        self.__ric_alg = None
        self.__mu0 = None
        self.__t0_init = None
        self.__alpha_min = None
        self.__tol_dual_gap = None
        self.__reg_prim = None
        self.__lam_min = None
        self.__t_min = None
        self.__lam0_min = None
        self.__t0_min = None
        self.__tau_min = None
        self.__m_safe = None
        self.__pred_corr = None
        self.__mehr_prob = None
        self.__comp_dual_sol_eq = None
        self.__comp_res_exit = None
        self.__comp_res_pred = None
        self.__split_step = None
        self.__var_init_scheme = None
        self.__t_lam_min = None
        self.__update_fact_exit = None

    @classmethod
    def _supported_fields(cls, qp_solver: str) -> list:
        fields = super()._supported_fields(qp_solver)
        if qp_solver == 'PARTIAL_CONDENSING_HPIPM':
            fields += cls._ocp_fields
        return fields

    @property
    def hpipm_mode(self):
        """
        Mode of HPIPM to be used,

        String in ('BALANCE', 'SPEED_ABS', 'SPEED', 'ROBUST').

        NOTE: this is set before all other options, which may overwrite parts of the mode presetting.
        Additionally, *opts_overwrite_mode_opts is called, which also overwrites some options, see https://github.com/acados/acados/issues/1981


        Default: 'BALANCE'.

        see https://cdn.syscop.de/publications/Frison2020a.pdf
        and the HPIPM code:
        https://github.com/giaf/hpipm/blob/master/ocp_qp/x_ocp_qp_ipm.c#L69
        """
        return self.__hpipm_mode

    @hpipm_mode.setter
    def hpipm_mode(self, hpipm_mode):
        hpipm_modes = ('BALANCE', 'SPEED_ABS', 'SPEED', 'ROBUST')
        if hpipm_mode not in hpipm_modes:
            raise ValueError('Invalid hpipm_mode value. Possible values are:\n\n' \
                    + ',\n'.join(hpipm_modes) + '.\n\nYou have: ' + hpipm_mode + '.\n\n')
        self.__hpipm_mode = hpipm_mode

    @property
    def ric_alg(self):
        """
        Determines which algorithm is used in HPIPM OCP QP solver.
        0 classical Riccati, 1 square-root Riccati.
        (PARTIAL_CONDENSING_HPIPM only)

        Note: taken from [HPIPM paper]:

        (a) the classical implementation requires the reduced  (projected) Hessian with respect to the dynamics
            equality constraints to be positive definite, but allows the full-space Hessian to be indefinite)
        (b) the square-root implementation, which in order to reduce the flop count employs the Cholesky
            factorization of the Riccati recursion matrix (P), and therefore requires the full-space Hessian to be positive definite

        [HPIPM paper]: HPIPM: a high-performance quadratic programming framework for model predictive control, Frison and Diehl, 2020
        https://cdn.syscop.de/publications/Frison2020a.pdf

        Default: :code:`None`
        """
        return self.__ric_alg

    @ric_alg.setter
    def ric_alg(self, ric_alg):
        if ric_alg in [0, 1]:
            self.__ric_alg = ric_alg
        else:
            raise ValueError(f'Invalid ric_alg value. ric_alg must be in [0, 1], got {ric_alg}.')

    @property
    def mu0(self):
        """
        Initial value for the barrier parameter.
        If None, the default value according to hpipm_mode is used.

        Default: :code:`None`
        """
        return self.__mu0

    @mu0.setter
    def mu0(self, mu0):
        if isinstance(mu0, float) and mu0 >= 0:
            self.__mu0 = mu0
        else:
            raise ValueError('Invalid mu0 value. mu0 must be a positive float.')

    @property
    def t0_init(self):
        """
        For HPIPM QP solver: Initialization scheme of lambda and t slacks within HPIPM.
        Complementarity slackness condition: lambda * t = mu0, mu0 settable via :py:attr:`mu0`.
        Values:

        - 0: initialize lambda = sqrt(mu0), t = sqrt(mu0)
        - 1: initialize lambda = mu0, t = 1
        - 2: heuristic for primal feasibility -> slacks init from constraint residuals (clipped with 0.1 from below), bounds and general constraints are adjusted such that soft constraints start feasible, multipliers are set as mu0/t (clipped with 0.1 from below)
        - 3: initialize lambda = mu0^(3/4), t = mu0^(1/4)

        When using larger value for :py:attr:`tau_min`, it is beneficial to not use 2, as the initialization of (t, lambda) might be too far off from the central path and prevent convergence.

        NOTE: Only used if :py:attr:`~acados_template.acados_ocp_options.AcadosOcpQpOptions.warm_start` < 2.

        Type: int >= 0
        Default: :code:`None`
        """
        return self.__t0_init

    @t0_init.setter
    def t0_init(self, t0_init):
        if t0_init in [0, 1, 2, 3]:
            self.__t0_init = t0_init
        else:
            raise ValueError('Invalid t0_init value. Must be in [0, 1, 2, 3].')

    @property
    def alpha_min(self):
        """
        HPIPM: exit condition on minimum step length.

        Type: float >= 0
        Default: None
        """
        return self.__alpha_min

    @alpha_min.setter
    def alpha_min(self, alpha_min):
        if isinstance(alpha_min, float) and alpha_min >= 0:
            self.__alpha_min = alpha_min
        else:
            raise ValueError('Invalid alpha_min value. alpha_min must be a nonnegative float.')

    @property
    def tol_dual_gap(self):
        """
        HPIPM: exit condition on duality gap (`dual_gap_max` in HPIPM).

        Type: float >= 0
        Default: None
        """
        return self.__tol_dual_gap

    @tol_dual_gap.setter
    def tol_dual_gap(self, tol_dual_gap):
        if isinstance(tol_dual_gap, float) and tol_dual_gap >= 0:
            self.__tol_dual_gap = tol_dual_gap
        else:
            raise ValueError('Invalid tol_dual_gap value. tol_dual_gap must be a nonnegative float.')

    @property
    def reg_prim(self):
        """
        HPIPM: regularization of the primal Hessian.

        Type: float >= 0
        Default: None
        """
        return self.__reg_prim

    @reg_prim.setter
    def reg_prim(self, reg_prim):
        if isinstance(reg_prim, float) and reg_prim >= 0:
            self.__reg_prim = reg_prim
        else:
            raise ValueError('Invalid reg_prim value. reg_prim must be a nonnegative float.')

    @property
    def lam_min(self):
        """
        HPIPM: minimum value in lam vector.

        Type: float >= 0
        Default: None
        """
        return self.__lam_min

    @lam_min.setter
    def lam_min(self, lam_min):
        if isinstance(lam_min, float) and lam_min >= 0:
            self.__lam_min = lam_min
        else:
            raise ValueError('Invalid lam_min value. lam_min must be a nonnegative float.')

    @property
    def t_min(self):
        """
        HPIPM: minimum value in t vector.

        Type: float >= 0
        Default: None
        """
        return self.__t_min

    @t_min.setter
    def t_min(self, t_min):
        if isinstance(t_min, float) and t_min >= 0:
            self.__t_min = t_min
        else:
            raise ValueError('Invalid t_min value. t_min must be a nonnegative float.')

    @property
    def lam0_min(self):
        """
        HPIPM: minimum value in lam vector at hot start initialization.

        Type: float >= 0
        Default: None
        """
        return self.__lam0_min

    @lam0_min.setter
    def lam0_min(self, lam0_min):
        if isinstance(lam0_min, float) and lam0_min >= 0:
            self.__lam0_min = lam0_min
        else:
            raise ValueError('Invalid lam0_min value. lam0_min must be a nonnegative float.')

    @property
    def t0_min(self):
        """
        HPIPM: minimum value in t vector at hot start initialization.

        Type: float >= 0
        Default: None
        """
        return self.__t0_min

    @t0_min.setter
    def t0_min(self, t0_min):
        if isinstance(t0_min, float) and t0_min >= 0:
            self.__t0_min = t0_min
        else:
            raise ValueError('Invalid t0_min value. t0_min must be a nonnegative float.')

    @property
    def tau_min(self):
        """
        HPIPM: minimum value of the barrier parameter tau.
        In acados this relaxes the complementarity conditions to lam * t = tau_min,
        i.e. the QP solution is the one of the corresponding barrier problem.

        Type: float >= 0
        Default: None
        """
        return self.__tau_min

    @tau_min.setter
    def tau_min(self, tau_min):
        if isinstance(tau_min, float) and tau_min >= 0:
            self.__tau_min = tau_min
        else:
            raise ValueError('Invalid tau_min value. tau_min must be a nonnegative float.')

    @property
    def m_safe(self):
        """
        HPIPM: for m > 0, trades off aggressive step sizes with robustness for any starting point.

        Type: float in [0, 1]
        Default: None
        """
        return self.__m_safe

    @m_safe.setter
    def m_safe(self, m_safe):
        if isinstance(m_safe, float) and 0 <= m_safe <= 1:
            self.__m_safe = m_safe
        else:
            raise ValueError('Invalid m_safe value. m_safe must be a float in [0, 1].')

    @property
    def pred_corr(self):
        """
        HPIPM: use Mehrotra's predictor-corrector IPM algorithm.

        Type: int in [0, 1]
        Default: None
        """
        return self.__pred_corr

    @pred_corr.setter
    def pred_corr(self, pred_corr):
        if pred_corr in [0, 1]:
            self.__pred_corr = pred_corr
        else:
            raise ValueError(f'Invalid pred_corr value. pred_corr must be in [0, 1], got {pred_corr}.')

    @property
    def mehr_prob(self):
        """
        HPIPM: use Mehrotra probing.
        0: no probing,
        1: only at iterations with regularized Hessian,
        2: always,
        3: heuristic, if at iterations with regularized Hessian, or if step size is short and either Hessian is ever regularized or iteration within 6.

        Type: int in [0, 1, 2, 3]
        Default: None
        """
        return self.__mehr_prob

    @mehr_prob.setter
    def mehr_prob(self, mehr_prob):
        if mehr_prob in [0, 1, 2, 3]:
            self.__mehr_prob = mehr_prob
        else:
            raise ValueError(f'Invalid mehr_prob value. mehr_prob must be in [1, 2, 3], got {mehr_prob}.')

    @property
    def comp_dual_sol_eq(self):
        """
        HPIPM: compute the dual solution of the equality constraints (only for abs_form = 1).
        (PARTIAL_CONDENSING_HPIPM only)

        Type: int in [0, 1]
        Default: None
        """
        return self.__comp_dual_sol_eq

    @comp_dual_sol_eq.setter
    def comp_dual_sol_eq(self, comp_dual_sol_eq):
        if comp_dual_sol_eq in [0, 1]:
            self.__comp_dual_sol_eq = comp_dual_sol_eq
        else:
            raise ValueError(f'Invalid comp_dual_sol_eq value. comp_dual_sol_eq must be in [0, 1], got {comp_dual_sol_eq}.')

    @property
    def comp_res_exit(self):
        """
        HPIPM: compute residuals on exit (only for abs_form = 1 and comp_dual_sol_eq = 1).

        Type: int in [0, 1]
        Default: None
        """
        return self.__comp_res_exit

    @comp_res_exit.setter
    def comp_res_exit(self, comp_res_exit):
        if comp_res_exit in [0, 1]:
            self.__comp_res_exit = comp_res_exit
        else:
            raise ValueError(f'Invalid comp_res_exit value. comp_res_exit must be in [0, 1], got {comp_res_exit}.')

    @property
    def comp_res_pred(self):
        """
        HPIPM: compute residuals of the prediction.

        Type: int in [0, 1]
        Default: None
        """
        return self.__comp_res_pred

    @comp_res_pred.setter
    def comp_res_pred(self, comp_res_pred):
        if comp_res_pred in [0, 1]:
            self.__comp_res_pred = comp_res_pred
        else:
            raise ValueError(f'Invalid comp_res_pred value. comp_res_pred must be in [0, 1], got {comp_res_pred}.')

    @property
    def split_step(self):
        """
        HPIPM: use different step sizes for primal and dual variables.

        Type: int in [0, 1]
        Default: None
        """
        return self.__split_step

    @split_step.setter
    def split_step(self, split_step):
        if split_step in [0, 1]:
            self.__split_step = split_step
        else:
            raise ValueError(f'Invalid split_step value. split_step must be in [0, 1], got {split_step}.')

    @property
    def var_init_scheme(self):
        """
        HPIPM: variables initialization scheme.
        0: safest scheme, no tailored initialization for soft constraints; 1: tailored initialization for soft constraints.
        (PARTIAL_CONDENSING_HPIPM only)

        Type: int in [0, 1]
        Default: None
        """
        return self.__var_init_scheme

    @var_init_scheme.setter
    def var_init_scheme(self, var_init_scheme):
        if var_init_scheme in [0, 1]:
            self.__var_init_scheme = var_init_scheme
        else:
            raise ValueError(f'Invalid var_init_scheme value. var_init_scheme must be in [0, 1], got {var_init_scheme}.')

    @property
    def t_lam_min(self):
        """
        HPIPM: clipping of t and lam.
        0: no, 1: in Gamma computation, 2: in solution.

        Type: int in [0, 1, 2]
        Default: None
        """
        return self.__t_lam_min

    @t_lam_min.setter
    def t_lam_min(self, t_lam_min):
        if t_lam_min in [0, 1, 2]:
            self.__t_lam_min = t_lam_min
        else:
            raise ValueError(f'Invalid t_lam_min value. t_lam_min must be in [0, 1, 2], got {t_lam_min}.')

    @property
    def update_fact_exit(self):
        """
        HPIPM: provide an updated factorization on exit (e.g. for use in sensitivity and feedback computation).

        Type: int in [0, 1]
        Default: None
        """
        return self.__update_fact_exit

    @update_fact_exit.setter
    def update_fact_exit(self, update_fact_exit):
        if update_fact_exit in [0, 1]:
            self.__update_fact_exit = update_fact_exit
        else:
            raise ValueError(f'Invalid update_fact_exit value. update_fact_exit must be in [0, 1], got {update_fact_exit}.')

    def make_consistent(self, N_horizon: int):
        """
        Make options consistent with given N_horizon.
        """
        super().make_consistent(N_horizon)

        if self.qp_solver != 'PARTIAL_CONDENSING_HPIPM':
            set_ocp_fields = [field for field in self._ocp_fields if getattr(self, field) is not None]
            if set_ocp_fields:
                raise ValueError(f'Options {set_ocp_fields} are only supported by PARTIAL_CONDENSING_HPIPM, got qp_solver {self.qp_solver}.')
