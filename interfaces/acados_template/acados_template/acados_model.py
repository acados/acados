#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from typing import Union, Tuple, List, Optional
import inspect, warnings

import casadi as ca
import numpy as np
from casadi import MX, SX

from .utils import is_empty, casadi_length, only_depends, check_idx
from .acados_dims import AcadosOcpDims, AcadosSimDims


class AcadosModel():
    """
    Class containing all the information to code generate the external CasADi functions
    that are needed when creating an acados ocp solver or acados integrator.
    Thus, this class contains:

    a) the model :py:attr:`name`,
    b) all CasADi variables/expressions needed in the CasADi function generation process.
    """
    def __init__(self):

        self.__non_expression_properties = ["name", "dyn_ext_fun_type", "dyn_generic_source", "gnsf_model", "nu_original", "t0", "x_labels", "u_labels", "t_label"]
        ## common for OCP and Integrator
        self.__name = None
        self.__x = []
        self.__xdot = []
        self.__u = []
        self.__z = []
        self.__p = []
        self.__t = []
        self.__p_global = []
        self.__pi = []

        ## dynamics
        self.__f_impl_expr = []
        self.__f_expl_expr = []
        self.__f_expl_expr_with_cost = []

        self.__disc_dyn_expr = []
        self.__disc_dyn_custom_jac_ux_expr = []
        self.__disc_dyn_custom_hess_ux_expr = []

        self.__dyn_ext_fun_type = 'casadi'
        self.__dyn_generic_source = None
        self.__dyn_disc_fun_jac_hess = None
        self.__dyn_disc_fun_jac = None
        self.__dyn_disc_fun = None

        self.__dyn_impl_dae_fun_jac = None
        self.__dyn_impl_dae_jac = None
        self.__dyn_impl_dae_fun = None

        # for GNSF model
        self.__gnsf_model = None

        ### for OCP only.
        # NOTE: These could be moved to cost / constraints

        # constraints at initial stage
        self.__con_h_expr_0 = []
        self.__con_phi_expr_0 = []
        self.__con_r_expr_0 = []
        self.__con_r_in_phi_0 = []


        # path constraints
        # BGH(default): lh <= h(x, u) <= uh
        self.__con_h_expr = []
        # BGP(convex over nonlinear): lphi <= phi(r(x, u)) <= uphi
        self.__con_phi_expr = []
        self.__con_r_expr = []
        self.__con_r_in_phi = []

        # terminal
        self.__con_h_expr_e = []
        self.__con_phi_expr_e = []
        self.__con_r_expr_e = []
        self.__con_r_in_phi_e = []

        # cost
        self.__cost_y_expr = []
        self.__cost_y_expr_e = []
        self.__cost_y_expr_0 = []
        self.__cost_expr_ext_cost = []
        self.__cost_expr_ext_cost_e = []
        self.__cost_expr_ext_cost_0 = []
        self.__cost_expr_ext_cost_custom_hess = []
        self.__cost_expr_ext_cost_custom_hess_e = []
        self.__cost_expr_ext_cost_custom_hess_0 = []

        self.__cost_zl_expr = []
        self.__cost_zu_expr = []
        self.__cost_Zl_expr = []
        self.__cost_Zu_expr = []
        self.__cost_zl_expr_0 = []
        self.__cost_zu_expr_0 = []
        self.__cost_Zl_expr_0 = []
        self.__cost_Zu_expr_0 = []
        self.__cost_zl_expr_e = []
        self.__cost_zu_expr_e = []
        self.__cost_Zl_expr_e = []
        self.__cost_Zu_expr_e = []

        ## CONVEX_OVER_NONLINEAR convex-over-nonlinear cost: psi(y(x, u, p) - y_ref; p)
        self.__cost_psi_expr_0 = []
        self.__cost_psi_expr = []
        self.__cost_psi_expr_e = []
        self.__cost_r_in_psi_expr_0 = []
        self.__cost_r_in_psi_expr = []
        self.__cost_r_in_psi_expr_e = []
        self.__cost_conl_custom_outer_hess_0 = []
        self.__cost_conl_custom_outer_hess = []
        self.__cost_conl_custom_outer_hess_e = []
        self.__nu_original = None # TODO: remove? only used by benchmark

        self.__t0 = None # TODO: remove? only used by benchmark
        self.__x_labels = None
        self.__u_labels = None
        self.__t_label = "t"

    @property
    def name(self):
        """The model name is used for code generation. Type: string.
        Default: :code:`None`
        """
        return self.__name

    @name.setter
    def name(self, name):
        if not isinstance(name, str):
            raise TypeError(f"AcadosModel.name should be str, got {type(name)}.")
        self.__name = name

    @property
    def x(self):
        """CasADi variable describing the state of the system.
        Default: :code:`[]`
        """
        return self.__x

    @x.setter
    def x(self, x):
        self.__x = x

    @property
    def xdot(self):
        """CasADi variable describing the derivative of the state w.r.t. time.
        Default: :code:`[]`
        """
        return self.__xdot

    @xdot.setter
    def xdot(self, xdot):
        self.__xdot = xdot

    @property
    def u(self):
        """CasADi variable describing the control input.
        Default: :code:`[]`
        """
        return self.__u

    @u.setter
    def u(self, u):
        self.__u = u

    @property
    def z(self):
        """CasADi variable describing the algebraic variables of the DAE.
        Default: :code:`[]`
        """
        return self.__z

    @z.setter
    def z(self, z):
        self.__z = z

    @property
    def p(self):
        """CasADi variable describing stage-wise parameters;
        Default: :code:`[]`
        """
        return self.__p

    @p.setter
    def p(self, p):
        self.__p = p

    @property
    def t(self):
        """CasADi variable representing time t in functions;
        Default: :code:`[]`
        NOTE:
        - For integrators, the start time has to be explicitly set via :py:attr:`acados_template.AcadosSimSolver.set`('t0').
        - For OCPs, the start time is set to 0 on each stage.
        The time dependency can be used within cost formulations and is relevant when cost integration is used.
        Start times of shooting intervals can be added using parameters.
        """
        return self.__t

    @t.setter
    def t(self, t):
        self.__t = t

    @property
    def p_global(self):
        """
        CasADi variable representing global parameters.
        This feature can be used to precompute expensive terms which only depend on these parameters, e.g. spline coefficients, when p_global are underlying data points.
        Only supported for OCP solvers.
        Updating these parameters can be done using :py:attr:`acados_template.acados_ocp_solver.AcadosOcpSolver.set_p_global_and_precompute_dependencies(values)`.
        NOTE: this is only supported with CasADi >= 3.7.2
        Default: :code:`[]`
        """
        return self.__p_global

    @p_global.setter
    def p_global(self, p_global):
        self.__p_global = p_global

    @property
    def pi(self):
        """CasADi variable for multipliers of dynamics constraints.
        Optional: only needed to define custom Hessian of dynamics.

        Default: :code:`[]`
        """
        return self.__pi

    @pi.setter
    def pi(self, pi):
        self.__pi = pi

    @property
    def f_impl_expr(self):
        r"""
        CasADi expression for the implicit dynamics :math:`f_\text{impl}(\dot{x}, x, u, z, p) = 0`.
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.integrator_type` == 'IRK'.
        Default: :code:`[]`
        """
        return self.__f_impl_expr

    @f_impl_expr.setter
    def f_impl_expr(self, f_impl_expr):
        self.__f_impl_expr = f_impl_expr

    @property
    def f_expl_expr(self):
        r"""
        CasADi expression for the explicit dynamics :math:`\dot{x} = f_\text{expl}(x, u, p)`.
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.integrator_type` == 'ERK'.
        Default: :code:`[]`
        """
        return self.__f_expl_expr

    @f_expl_expr.setter
    def f_expl_expr(self, f_expl_expr):
        self.__f_expl_expr = f_expl_expr


    @property
    def f_expl_expr_with_cost(self):
        r"""
        CasADi expression for explicit dynamics augmented with cost_state :math:`[\dot{x}, \dot{c}] = f_\text{expl, wc}(x, u, p)`.
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.integrator_type` == 'ERK_WITH_COST'.
        Default: :code:`[]`
        """
        return self.__f_expl_expr_with_cost

    @f_expl_expr_with_cost.setter
    def f_expl_expr_with_cost(self, f_expl_expr_with_cost):
        self.__f_expl_expr_with_cost = f_expl_expr_with_cost


    @property
    def disc_dyn_expr(self):
        r"""
        CasADi expression for the discrete dynamics :math:`x_{+} = f_\text{disc}(x, u, p)`.
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.integrator_type` is
        'DISCRETE', 'IRK_WITH_DISCRETE' or 'GNSF_WITH_DISCRETE'. For mixed dynamics, this expression maps only the
        discrete states; the continuous states are integrated. The discrete states must be the leading entries of
        :py:attr:`x`.
        Default: :code:`[]`
        """
        return self.__disc_dyn_expr

    @disc_dyn_expr.setter
    def disc_dyn_expr(self, disc_dyn_expr):
        self.__disc_dyn_expr = disc_dyn_expr

    @property
    def disc_dyn_custom_jac_ux_expr(self):
        r"""
        Optional CasADi expression for an (approximate) Jacobian of disc_dyn_expr wrt [u, x].
        Shape should be (length of disc_dyn_expr, nu+nx); this equals nx_next for DISCRETE
        dynamics and the number of discrete states for mixed integrators.
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.integrator_type` is
        'DISCRETE', 'IRK_WITH_DISCRETE' or 'GNSF_WITH_DISCRETE'.
        Use with care, this changes the solution of the OCP!
        Default: :code:`[]`
        """
        return self.__disc_dyn_custom_jac_ux_expr

    @disc_dyn_custom_jac_ux_expr.setter
    def disc_dyn_custom_jac_ux_expr(self, disc_dyn_custom_jac_ux_expr):
        self.__disc_dyn_custom_jac_ux_expr = disc_dyn_custom_jac_ux_expr


    @property
    def disc_dyn_custom_hess_ux_expr(self):
        r"""
        Optional CasADi expression for an (approximate) Hessian of :math:`\sum_i(\pi_i * \phi_i(x,u))` wrt :math:`[u, x]`
        Shape should be (nu+nx, nu+nx).
        Note: :math:`\pi` are the multipliers of the discrete dynamics outputs and :math:`\phi`
        is :py:attr:`acados_template.AcadosModel.disc_dyn_expr`.
        Used if the integrator is 'DISCRETE', 'IRK_WITH_DISCRETE' or 'GNSF_WITH_DISCRETE' and the algorithm uses
        the Hessian of dynamics.

        Default: :code:`[]`
        """
        return self.__disc_dyn_custom_hess_ux_expr

    @disc_dyn_custom_hess_ux_expr.setter
    def disc_dyn_custom_hess_ux_expr(self, disc_dyn_custom_hess_ux_expr):
        self.__disc_dyn_custom_hess_ux_expr = disc_dyn_custom_hess_ux_expr


    @property
    def dyn_ext_fun_type(self):
        """
        Type of external functions for dynamics module; 'casadi' or 'generic';
        Default: 'casadi'
        """
        return self.__dyn_ext_fun_type

    @dyn_ext_fun_type.setter
    def dyn_ext_fun_type(self, dyn_ext_fun_type):
        self.__dyn_ext_fun_type = dyn_ext_fun_type

    @property
    def dyn_generic_source(self):
        """
        Name of source file for discrete dynamics, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_generic_source

    @dyn_generic_source.setter
    def dyn_generic_source(self, dyn_generic_source):
        self.__dyn_generic_source = dyn_generic_source

    @property
    def dyn_disc_fun_jac_hess(self):
        """
        Name of function discrete dynamics + jacobian and hessian, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_disc_fun_jac_hess

    @dyn_disc_fun_jac_hess.setter
    def dyn_disc_fun_jac_hess(self, dyn_disc_fun_jac_hess):
        self.__dyn_disc_fun_jac_hess = dyn_disc_fun_jac_hess


    @property
    def dyn_disc_fun_jac(self):
        """
        Name of function discrete dynamics + jacobian, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_disc_fun_jac

    @dyn_disc_fun_jac.setter
    def dyn_disc_fun_jac(self, dyn_disc_fun_jac):
        self.__dyn_disc_fun_jac = dyn_disc_fun_jac

    @property
    def dyn_disc_fun(self):
        """
        Name of function discrete dynamics, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_disc_fun

    @dyn_disc_fun.setter
    def dyn_disc_fun(self, dyn_disc_fun):
        self.__dyn_disc_fun = dyn_disc_fun

    @property
    def dyn_impl_dae_fun_jac(self):
        """
        Name of source files for implicit DAE function value and jacobian, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_impl_dae_fun_jac

    @dyn_impl_dae_fun_jac.setter
    def dyn_impl_dae_fun_jac(self, dyn_impl_dae_fun_jac):
        self.__dyn_impl_dae_fun_jac = dyn_impl_dae_fun_jac

    @property
    def dyn_impl_dae_jac(self):
        """
        Name of source files for implicit DAE jacobian, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_impl_dae_jac

    @dyn_impl_dae_jac.setter
    def dyn_impl_dae_jac(self, dyn_impl_dae_jac):
        self.__dyn_impl_dae_jac = dyn_impl_dae_jac

    @property
    def dyn_impl_dae_fun(self):
        """
        Name of source files for implicit DAE function value, only relevant if :code:`dyn_ext_fun_type` is :code:`'generic'`;
        Default: :code:`None`
        """
        return self.__dyn_impl_dae_fun

    @dyn_impl_dae_fun.setter
    def dyn_impl_dae_fun(self, dyn_impl_dae_fun):
        self.__dyn_impl_dae_fun = dyn_impl_dae_fun

    @property
    def gnsf_model(self):
        """
        GNSF: AcadosModel object containing the GNSF representation of the dynamics.
        Default: :code:`None`
        """
        return self.__gnsf_model

    @gnsf_model.setter
    def gnsf_model(self, gnsf_model):
        from .gnsf import GnsfModel
        if not isinstance(gnsf_model, GnsfModel):
            raise TypeError("gnsf_model must be of type GnsfModel")
        self.__gnsf_model = gnsf_model

    @property
    def con_h_expr_0(self):
        r"""
        CasADi expression for the initial constraint :math:`h^0`;
        Default: :code:`[]`
        """
        return self.__con_h_expr_0

    @con_h_expr_0.setter
    def con_h_expr_0(self, con_h_expr_0):
        self.__con_h_expr_0 = con_h_expr_0

    @property
    def con_phi_expr_0(self):
        r"""
        CasADi expression for the outer function of the initial constraint :math:`\phi_0(r_0)`;
        Default: :code:`[]`
        """
        return self.__con_phi_expr_0

    @con_phi_expr_0.setter
    def con_phi_expr_0(self, con_phi_expr_0):
        self.__con_phi_expr_0 = con_phi_expr_0

    @property
    def con_r_expr_0(self):
        r"""
        CasADi expression for the inner function of the initial constraint :math:`\phi_0(r_0)`;
        Default: :code:`[]`
        """
        return self.__con_r_expr_0

    @con_r_expr_0.setter
    def con_r_expr_0(self, con_r_expr_0):
        self.__con_r_expr_0 = con_r_expr_0

    @property
    def con_r_in_phi_0(self):
        r"""
        CasADi variable defining the input to the outer function of the initial constraint :math:`\phi_0(r_0)`;
        Default: :code:`[]`
        """
        return self.__con_r_in_phi_0

    @con_r_in_phi_0.setter
    def con_r_in_phi_0(self, con_r_in_phi_0):
        self.__con_r_in_phi_0 = con_r_in_phi_0

    @property
    def con_h_expr(self):
        """
        CasADi expression for the intermediate constraint :math:`h`;
        Default: :code:`[]`
        """
        return self.__con_h_expr

    @con_h_expr.setter
    def con_h_expr(self, con_h_expr):
        self.__con_h_expr = con_h_expr

    @property
    def con_phi_expr(self):
        r"""
        CasADi expression for the outer function of the intermediate constraint :math:`\phi(r)`;
        Default: :code:`[]`
        """
        return self.__con_phi_expr

    @con_phi_expr.setter
    def con_phi_expr(self, con_phi_expr):
        self.__con_phi_expr = con_phi_expr

    @property
    def con_r_expr(self):
        r"""
        CasADi expression for the inner function of the intermediate constraint :math:`\phi(r)`;
        Default: :code:`[]`
        """
        return self.__con_r_expr

    @con_r_expr.setter
    def con_r_expr(self, con_r_expr):
        self.__con_r_expr = con_r_expr

    @property
    def con_r_in_phi(self):
        r"""
        CasADi variable defining the input to the outer function of the intermediate constraint :math:`\phi(r)`;
        Default: :code:`[]`
        """
        return self.__con_r_in_phi

    @con_r_in_phi.setter
    def con_r_in_phi(self, con_r_in_phi):
        self.__con_r_in_phi = con_r_in_phi

    @property
    def con_h_expr_e(self):
        """
        CasADi expression for the terminal constraint :math:`h_e`;
        Default: :code:`[]`
        """
        return self.__con_h_expr_e

    @con_h_expr_e.setter
    def con_h_expr_e(self, con_h_expr_e):
        self.__con_h_expr_e = con_h_expr_e

    @property
    def con_phi_expr_e(self):
        r"""
        CasADi expression for the outer function of the terminal constraint :math:`\phi_e(r_e)`;
        Default: :code:`[]`
        """
        return self.__con_phi_expr_e

    @con_phi_expr_e.setter
    def con_phi_expr_e(self, con_phi_expr_e):
        self.__con_phi_expr_e = con_phi_expr_e

    @property
    def con_r_expr_e(self):
        r"""
        CasADi expression for the inner function of the terminal constraint :math:`\phi_e(r_e)`;
        Default: :code:`[]`
        """
        return self.__con_r_expr_e

    @con_r_expr_e.setter
    def con_r_expr_e(self, con_r_expr_e):
        self.__con_r_expr_e = con_r_expr_e

    @property
    def con_r_in_phi_e(self):
        r"""
        CasADi variable defining the input to the outer function of the terminal constraint :math:`\phi_e(r_e)`;
        Default: :code:`[]`
        """
        return self.__con_r_in_phi_e

    @con_r_in_phi_e.setter
    def con_r_in_phi_e(self, con_r_in_phi_e):
        self.__con_r_in_phi_e = con_r_in_phi_e

    @property
    def cost_y_expr(self):
        """CasADi expression for nonlinear least squares;
        Default: :code:`[]`
        """
        return self.__cost_y_expr

    @cost_y_expr.setter
    def cost_y_expr(self, cost_y_expr):
        self.__cost_y_expr = cost_y_expr


    @property
    def cost_y_expr_e(self):
        """CasADi expression for nonlinear least squares, terminal;
        Default: :code:`[]`
        """
        return self.__cost_y_expr_e

    @cost_y_expr_e.setter
    def cost_y_expr_e(self, cost_y_expr_e):
        self.__cost_y_expr_e = cost_y_expr_e

    @property
    def cost_y_expr_0(self):
        """CasADi expression for nonlinear least squares, initial;
        Default: :code:`[]`
        """
        return self.__cost_y_expr_0

    @cost_y_expr_0.setter
    def cost_y_expr_0(self, cost_y_expr_0):
        self.__cost_y_expr_0 = cost_y_expr_0

    @property
    def cost_expr_ext_cost(self):
        """CasADi expression for external cost;
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost

    @cost_expr_ext_cost.setter
    def cost_expr_ext_cost(self, cost_expr_ext_cost):
        self.__cost_expr_ext_cost = cost_expr_ext_cost

    @property
    def cost_expr_ext_cost_e(self):
        """CasADi expression for external cost, terminal;
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost_e

    @cost_expr_ext_cost_e.setter
    def cost_expr_ext_cost_e(self, cost_expr_ext_cost_e):
        self.__cost_expr_ext_cost_e = cost_expr_ext_cost_e

    @property
    def cost_expr_ext_cost_0(self):
        """CasADi expression for external cost, initial;
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost_0

    @cost_expr_ext_cost_0.setter
    def cost_expr_ext_cost_0(self, cost_expr_ext_cost_0):
        self.__cost_expr_ext_cost_0 = cost_expr_ext_cost_0

    @property
    def cost_zl_expr(self):
        """CasADi expression for the lower slack gradient at intermediate stages."""
        return self.__cost_zl_expr

    @cost_zl_expr.setter
    def cost_zl_expr(self, value):
        self.__cost_zl_expr = value

    @property
    def cost_zu_expr(self):
        """CasADi expression for the upper slack gradient at intermediate stages."""
        return self.__cost_zu_expr

    @cost_zu_expr.setter
    def cost_zu_expr(self, value):
        self.__cost_zu_expr = value

    @property
    def cost_Zl_expr(self):
        """CasADi expression for the lower slack Hessian diagonal at intermediate stages."""
        return self.__cost_Zl_expr

    @cost_Zl_expr.setter
    def cost_Zl_expr(self, value):
        self.__cost_Zl_expr = value

    @property
    def cost_Zu_expr(self):
        """CasADi expression for the upper slack Hessian diagonal at intermediate stages."""
        return self.__cost_Zu_expr

    @cost_Zu_expr.setter
    def cost_Zu_expr(self, value):
        self.__cost_Zu_expr = value

    @property
    def cost_zl_expr_0(self):
        """CasADi expression for the lower slack gradient at the initial stage."""
        return self.__cost_zl_expr_0

    @cost_zl_expr_0.setter
    def cost_zl_expr_0(self, value):
        self.__cost_zl_expr_0 = value

    @property
    def cost_zu_expr_0(self):
        """CasADi expression for the upper slack gradient at the initial stage."""
        return self.__cost_zu_expr_0

    @cost_zu_expr_0.setter
    def cost_zu_expr_0(self, value):
        self.__cost_zu_expr_0 = value

    @property
    def cost_Zl_expr_0(self):
        """CasADi expression for the lower slack Hessian diagonal at the initial stage."""
        return self.__cost_Zl_expr_0

    @cost_Zl_expr_0.setter
    def cost_Zl_expr_0(self, value):
        self.__cost_Zl_expr_0 = value

    @property
    def cost_Zu_expr_0(self):
        """CasADi expression for the upper slack Hessian diagonal at the initial stage."""
        return self.__cost_Zu_expr_0

    @cost_Zu_expr_0.setter
    def cost_Zu_expr_0(self, value):
        self.__cost_Zu_expr_0 = value

    @property
    def cost_zl_expr_e(self):
        """CasADi expression for the lower slack gradient at the terminal stage."""
        return self.__cost_zl_expr_e

    @cost_zl_expr_e.setter
    def cost_zl_expr_e(self, value):
        self.__cost_zl_expr_e = value

    @property
    def cost_zu_expr_e(self):
        """CasADi expression for the upper slack gradient at the terminal stage."""
        return self.__cost_zu_expr_e

    @cost_zu_expr_e.setter
    def cost_zu_expr_e(self, value):
        self.__cost_zu_expr_e = value

    @property
    def cost_Zl_expr_e(self):
        """CasADi expression for the lower slack Hessian diagonal at the terminal stage."""
        return self.__cost_Zl_expr_e

    @cost_Zl_expr_e.setter
    def cost_Zl_expr_e(self, value):
        self.__cost_Zl_expr_e = value

    @property
    def cost_Zu_expr_e(self):
        """CasADi expression for the upper slack Hessian diagonal at the terminal stage."""
        return self.__cost_Zu_expr_e

    @cost_Zu_expr_e.setter
    def cost_Zu_expr_e(self, value):
        self.__cost_Zu_expr_e = value

    @property
    def has_slack_cost_expr(self):
        return {
            stage: all(not is_empty(getattr(self, f'cost_{field}_expr{suffix}'))
                       for field in ('zl', 'zu', 'Zl', 'Zu'))
            for stage, suffix in (('initial', '_0'), ('path', ''), ('terminal', '_e'))
        }


    @property
    def cost_expr_ext_cost_custom_hess(self):
        """CasADi expression for custom hessian (only for external cost);
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost_custom_hess

    @cost_expr_ext_cost_custom_hess.setter
    def cost_expr_ext_cost_custom_hess(self, cost_expr_ext_cost_custom_hess):
        self.__cost_expr_ext_cost_custom_hess = cost_expr_ext_cost_custom_hess

    @property
    def cost_expr_ext_cost_custom_hess_e(self):
        """CasADi expression for custom hessian (only for external cost), terminal;
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost_custom_hess_e

    @cost_expr_ext_cost_custom_hess_e.setter
    def cost_expr_ext_cost_custom_hess_e(self, cost_expr_ext_cost_custom_hess_e):
        self.__cost_expr_ext_cost_custom_hess_e = cost_expr_ext_cost_custom_hess_e

    @property
    def cost_expr_ext_cost_custom_hess_0(self):
        """CasADi expression for custom hessian (only for external cost), initial;
        Default: :code:`[]`
        """
        return self.__cost_expr_ext_cost_custom_hess_0

    @cost_expr_ext_cost_custom_hess_0.setter
    def cost_expr_ext_cost_custom_hess_0(self, cost_expr_ext_cost_custom_hess_0):
        self.__cost_expr_ext_cost_custom_hess_0 = cost_expr_ext_cost_custom_hess_0

    @property
    def cost_psi_expr_0(self):
        r"""
        CasADi expression for the outer loss function :math:`\psi(r - yref, t, p)`, initial;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_0` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_psi_expr_0

    @cost_psi_expr_0.setter
    def cost_psi_expr_0(self, cost_psi_expr_0):
        self.__cost_psi_expr_0 = cost_psi_expr_0


    @property
    def cost_psi_expr(self):
        r"""
        CasADi expression for the outer loss function :math:`\psi(r - yref, t, p)`;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_psi_expr

    @cost_psi_expr.setter
    def cost_psi_expr(self, cost_psi_expr):
        self.__cost_psi_expr = cost_psi_expr

    @property
    def cost_psi_expr_e(self):
        r"""
        CasADi expression for the outer loss function :math:`\psi(r - yref, t, p)`, terminal;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_e` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_psi_expr_e

    @cost_psi_expr_e.setter
    def cost_psi_expr_e(self, cost_psi_expr_e):
        self.__cost_psi_expr_e = cost_psi_expr_e

    @property
    def cost_r_in_psi_expr_0(self):
        r"""
        CasADi symbolic input variable for the argument :math:`r` to the outer loss function :math:`\psi(r, t, p)`, initial;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_0` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_r_in_psi_expr_0

    @cost_r_in_psi_expr_0.setter
    def cost_r_in_psi_expr_0(self, cost_r_in_psi_expr_0):
        self.__cost_r_in_psi_expr_0 = cost_r_in_psi_expr_0

    @property
    def cost_r_in_psi_expr(self):
        r"""
        CasADi symbolic input variable for the argument :math:`r` to the outer loss function :math:`\psi(r, t, p)`;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_r_in_psi_expr

    @cost_r_in_psi_expr.setter
    def cost_r_in_psi_expr(self, cost_r_in_psi_expr):
        self.__cost_r_in_psi_expr = cost_r_in_psi_expr


    @property
    def cost_r_in_psi_expr_e(self):
        r"""
        CasADi symbolic input variable for the argument :math:`r` to the outer loss function :math:`\psi(r, t, p)`, terminal;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_e` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_r_in_psi_expr_e

    @cost_r_in_psi_expr_e.setter
    def cost_r_in_psi_expr_e(self, cost_r_in_psi_expr_e):
        self.__cost_r_in_psi_expr_e = cost_r_in_psi_expr_e


    @property
    def cost_conl_custom_outer_hess_0(self):
        """
        CasADi expression for the custom hessian of the outer loss function (only for convex-over-nonlinear cost), initial;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_0` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_conl_custom_outer_hess_0

    @cost_conl_custom_outer_hess_0.setter
    def cost_conl_custom_outer_hess_0(self, cost_conl_custom_outer_hess_0):
        self.__cost_conl_custom_outer_hess_0 = cost_conl_custom_outer_hess_0

    @property
    def cost_conl_custom_outer_hess(self):
        """
        CasADi expression for the custom hessian of the outer loss function (only for convex-over-nonlinear cost);
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_conl_custom_outer_hess

    @cost_conl_custom_outer_hess.setter
    def cost_conl_custom_outer_hess(self, cost_conl_custom_outer_hess):
        self.__cost_conl_custom_outer_hess = cost_conl_custom_outer_hess


    @property
    def cost_conl_custom_outer_hess_e(self):
        """
        CasADi expression for the custom hessian of the outer loss function (only for convex-over-nonlinear cost), terminal;
        Default: :code:`[]`
        Used if :py:attr:`acados_template.acados_ocp_options.AcadosOcpOptions.cost_type_e` is 'CONVEX_OVER_NONLINEAR'.
        """
        return self.__cost_conl_custom_outer_hess_e

    @cost_conl_custom_outer_hess_e.setter
    def cost_conl_custom_outer_hess_e(self, cost_conl_custom_outer_hess_e):
        self.__cost_conl_custom_outer_hess_e = cost_conl_custom_outer_hess_e


    @property
    def nu_original(self):
        """
        Number of original control inputs (before polynomial control augmentation);
        Default: :code:`None`
        """
        return self.__nu_original

    @nu_original.setter
    def nu_original(self, nu_original):
        self.__nu_original = nu_original


    @property
    def t0(self):
        """
        Only relevant for benchmark, TODO
        """
        return self.__t0

    @t0.setter
    def t0(self, t0):
        self.__t0 = t0


    @property
    def x_labels(self):
        """Contains list of labels for the states. Default: :code:`None`"""
        if self.__x_labels is None:
            return [f"x{i}" for i in range(self.x.size()[0])] if not is_empty(self.x) else []
        else:
            return self.__x_labels

    @x_labels.setter
    def x_labels(self, x_labels):
        self.__x_labels = x_labels


    @property
    def u_labels(self):
        """Contains list of labels for the controls. Default: :code:`None`"""
        if self.__u_labels is None:
            return [f"u{i}" for i in range(self.u.size()[0])] if not is_empty(self.u) else []
        else:
            return self.__u_labels

    @u_labels.setter
    def u_labels(self, u_labels):
        self.__u_labels = u_labels

    @property
    def t_label(self):
        """Label for the time variable. Default: :code:`'t'`"""
        return self.__t_label

    @t_label.setter
    def t_label(self, t_label):
        self.__t_label = t_label


    def get_casadi_symbol(self):
        if isinstance(self.x, MX):
            return MX.sym
        elif isinstance(self.x, SX):
            return SX.sym
        else:
            raise TypeError(f"model.x must be casadi.SX or casadi.MX, got {type(self.x)}")

    def get_casadi_zeros(self):
        if isinstance(self.x, MX):
            return MX.zeros
        elif isinstance(self.x, SX):
            return SX.zeros
        else:
            raise TypeError(f"model.x must be casadi.SX or casadi.MX, got {type(self.x)}")


    def _ensure_semi_explicit_if_needed(self, integrator_type: str, collocation_type: str, nx: int) -> None:
        if integrator_type != "IRK":
            return
        if collocation_type not in ("DIRK", "SDIRK", "ESDIRK"):
            return
        if self.dyn_ext_fun_type != "casadi":
            warnings.warn("We cannot verify that generic function types correspond to semi-explicit dynamics, proceed with using (E)(S)DIRK methods at your own risk.")
            return

        jac_xdot = ca.jacobian(self.f_impl_expr, self.xdot)

        if not jac_xdot[:nx, :nx].is_eye():
            raise ValueError(f"Jacobian of f_impl[0:nx] with respect to xdot needs to be the identity, got\n{jac_xdot}")

        if jac_xdot[nx:, nx:].nnz() > 0:
            raise ValueError(f"Jacobian of f_impl[nx:] with respect to xdot should be zero, got\n{jac_xdot}")


    def make_consistent(self, dims: Union[AcadosOcpDims, AcadosSimDims], mixed_dynamics: bool = False) -> None:

        if self.name is None:
            raise ValueError("Please set AcadosModel.name, got None.")

        casadi_symbol = self.get_casadi_symbol()

        # nx
        if is_empty(self.x):
            raise ValueError("model.x must be defined")
        else:
            dims.nx = casadi_length(self.x)

        if is_empty(self.xdot):
            if mixed_dynamics and not is_empty(self.disc_dyn_expr) and \
                    casadi_length(self.disc_dyn_expr) == dims.nx:
                self.xdot = casadi_symbol('xdot', 0, 1)
            else:
                self.xdot = casadi_symbol('xdot', dims.nx, 1)
        else:
            if casadi_length(self.xdot) != dims.nx and not mixed_dynamics:
                raise ValueError(f"model.xdot must have length nx = {dims.nx}, got {casadi_length(self.xdot)}")

        if mixed_dynamics:
            dims.nx_cont = casadi_length(self.xdot)
            dims.nx_discr = casadi_length(self.disc_dyn_expr)

            if dims.nx_cont + dims.nx_discr != dims.nx:
                raise ValueError("With mixed dynamics, nx_discr + nx_cont must match nx.")
        else:
            # if no mixed dynamics are used, we need to set both nx_discr and nx_cont
            dims.nx_discr = dims.nx
            dims.nx_cont = dims.nx

        # nu
        if is_empty(self.u):
            self.u = casadi_symbol('u', 0, 1)
        dims.nu = casadi_length(self.u)

        # nz
        if is_empty(self.z):
            self.z = casadi_symbol('z', 0, 1)
        dims.nz = casadi_length(self.z)

        # np
        if is_empty(self.p):
            self.p = casadi_symbol('p', 0, 1)
        dims.np = casadi_length(self.p)

        # np_global
        if is_empty(self.p_global):
            self.p_global = casadi_symbol('p_global', 0, 1)
        dims.np_global = casadi_length(self.p_global)

        # model output dimension nx_next: dimension of the next state
        if isinstance(dims, AcadosOcpDims):
            if not is_empty(self.disc_dyn_expr):
                nx_discr = casadi_length(self.disc_dyn_expr)
                dims.nx_next = dims.nx_cont + nx_discr if mixed_dynamics else nx_discr
            else:
                dims.nx_next = casadi_length(self.x)
            if not is_empty(self.disc_dyn_custom_jac_ux_expr):
                nx_discr = casadi_length(self.disc_dyn_expr) if not is_empty(self.disc_dyn_expr) else dims.nx_next
                if self.disc_dyn_custom_jac_ux_expr.shape != (nx_discr, dims.nu + dims.nx):
                    raise ValueError(f"model.disc_dyn_custom_jac_ux_expr must have shape (nx_discr, nu + nx) = ({nx_discr}, {dims.nu} + {dims.nx}), got {self.disc_dyn_custom_jac_ux_expr.shape}")
            nx_next = dims.nx_next
        else:
            nx_next = dims.nx

        # pi default
        if is_empty(self.pi):
            self.pi = casadi_symbol('pi', nx_next, 1)

        # sanity check symbols
        for symbol, name in [(self.x, 'x'), (self.xdot, 'xdot'), (self.u, 'u'), (self.z, 'z'), (self.p, 'p'), (self.p_global, 'p_global'), (self.pi, 'pi')]:
            if not isinstance(symbol, (ca.MX, ca.SX)):
                raise TypeError(f"model.{name} must be casadi.MX, casadi.SX got {type(symbol)}")
            if not symbol.is_valid_input():
                raise ValueError(f"model.{name} must be valid CasADi symbol, got {symbol}")

        # p_global
        if not is_empty(self.p_global):
            if isinstance(dims, AcadosSimDims):
                raise NotImplementedError("model.p_global is only supported for OCPs")
            if any(ca.which_depends(self.p_global, self.p)):
                raise ValueError(f"model.p_global must not depend on model.p, got p_global ={self.p_global}, p = {self.p}")

        slack_cost_fields = (
            "cost_zl_expr", "cost_zu_expr", "cost_Zl_expr", "cost_Zu_expr",
            "cost_zl_expr_0", "cost_zu_expr_0", "cost_Zl_expr_0", "cost_Zu_expr_0",
            "cost_zl_expr_e", "cost_zu_expr_e", "cost_Zl_expr_e", "cost_Zu_expr_e",
        )
        for field in slack_cost_fields:
            expr = getattr(self, field)
            if is_empty(expr):
                continue
            if not isinstance(expr, (ca.SX, ca.MX)):
                raise TypeError(f"model.{field} must be a CasADi SX or MX expression, got {type(expr)}")
            if not only_depends(expr, self.p_global):
                raise ValueError(f"model.{field} may only depend on model.p_global")

        # check f_impl, f_expl

        nx = dims.nx_cont if mixed_dynamics else dims.nx
        if not is_empty(self.f_impl_expr):
            if casadi_length(self.f_impl_expr) != (nx + dims.nz):
                raise ValueError(f"model.f_impl_expr must have length nx + nz = {nx} + {dims.nz}, got {casadi_length(self.f_impl_expr)}")
        if not is_empty(self.f_expl_expr):
            if casadi_length(self.f_expl_expr) != nx:
                raise ValueError(f"model.f_expl_expr must have length nx = {nx}, got {casadi_length(self.f_expl_expr)}")

        if not is_empty(self.f_expl_expr_with_cost):
            if casadi_length(self.f_expl_expr_with_cost) != nx + 1:
                raise ValueError(f"model.f_expl_expr_with_cost must have length nx+1 = {nx+1}, got {casadi_length(self.f_expl_expr_with_cost)}")
        return


    def substitute(self, var: Union[ca.SX, ca.MX], expr_new: Union[ca.SX, ca.MX]) -> None:
        """
        Substitutes the variables var with expr_new in all symbolic CasADi expressions within AcadosModel
        """
        for attr, value in self.__dict__.items():
            if isinstance(value, (ca.SX, ca.MX)):
                new = ca.substitute(value, var, expr_new)
                setattr(self, attr, new)
        return


    def reformulate_with_polynomial_control(self, degree: int) -> None:
        r"""
        Augment the model with polynomial control.

        Replace the original control input :math:`u` with a polynomial control input :math:`v_{\text{poly}} = \sum_{i=0}^d u_i t^i`
        New controls are :math:`u_0, \dots, u_d`.

        NOTE: bounds on controls are not changed in this function.

        :param degree: degree of the polynomial control
        :type degree: int
        """
        if self.u is None:
            raise ValueError('model.u must be defined')
        if self.nu_original is not None:
            raise ValueError('model.u has already been augmented')

        casadi_symbol = self.get_casadi_symbol()

        # add time to model
        if self.t == []:
            self.t = casadi_symbol('t')

        nu_original = casadi_length(self.u)

        u_coeff = casadi_symbol('u_coeff', (degree+1) * nu_original)
        u_new = np.zeros((nu_original, 1))
        for i in range(degree+1):
            u_new += self.t ** i * u_coeff[i*nu_original:(i+1)*nu_original]

        evaluate_polynomial_u_fun = ca.Function("evaluate_polynomial_u", [u_coeff, self.t], [u_new])

        self.substitute(self.u, u_new)

        self.u = u_coeff
        self.nu_original = nu_original
        self.p = ca.vertcat(self.p)
        self.name = self.name + f"_d{degree}"

        return evaluate_polynomial_u_fun


    def _has_custom_hess(self) -> bool:
        return not (is_empty(self.cost_expr_ext_cost_custom_hess_0) and
                    is_empty(self.cost_expr_ext_cost_custom_hess) and
                    is_empty(self.cost_expr_ext_cost_custom_hess_e))


    def reformulate_with_parameter_as_state(self, use_p_global: bool = False):
        """Augment the model with the parameters as additional states."""

        if use_p_global:
            param = self.p_global
            self.p_global = []
        else:
            param = self.p
            self.p = []

        nparam = param.rows()
        self.x = ca.vertcat(self.x, param)

        if not is_empty(self.f_expl_expr):
            self.f_expl_expr = ca.vertcat(self.f_expl_expr, ca.SX.zeros((nparam)))

        if not is_empty(self.f_impl_expr):
            pdot = ca.SX.sym("pdot", nparam)
            self.f_impl_expr = ca.vertcat(self.f_impl_expr, pdot)
            self.xdot = ca.vertcat(self.xdot, pdot)

        if not is_empty(self.disc_dyn_expr):
            self.disc_dyn_expr = ca.vertcat(self.disc_dyn_expr, param)


    def reformulate_with_discrete_dynamics(self, dt: float, num_steps: int = 1, num_stages: int = 4):
        """Reformulate explicit dynamics as discrete dynamics using a Runge-Kutte integrator."""
        params = ca.vertcat(self.p, self.p_global)
        up = ca.vertcat(self.u, params)
        ca_expl_ode = ca.Function('ca_expl_ode', [self.x, up], [self.f_expl_expr])
        rk_fun = ca.simpleRK(ca_expl_ode, num_steps, num_stages)
        self.disc_dyn_expr = rk_fun(self.x, up, dt)


    def reformulate_with_history(self, N_x_history: int = 0, N_u_history: int = 0, idxx: Optional[np.ndarray] = None, idxu: Optional[np.ndarray] = None):
        """
        Formulate an augmented state that remembers the previous N_x_history states and the previous N_u_history controls.
        The arrays idxx and idxu can be used to select only a subset of the states and controls.

        The augmented state is ordered as

            x_aug = [ x_{k-1}[idxx], ..., x_{k-N_x_history}[idxx],
                      u_{k-1}[idxu], ..., u_{k-N_u_history}[idxu],
                      x_k ]

        and the dynamics become

            x_hist_{1, k+1}      = x_k[idxx],      x_hist_{i, k+1} = x_hist_{i-1, k}
            u_hist_{1, k+1}      = u_k[idxu],      u_hist_{i, k+1} = u_hist_{i-1, k}
            x_{k+1}              = f(x_k, u_k)

        The history entries come first, and the original state is the last nx entries of the new state.
        Existing cost and constraint expressions remain valid, but index-based costs and constraints must account
        for the history entries preceding the original state.
        Only models with discrete dynamics (disc_dyn_expr) are supported.

        :param N_x_history: number of past states to remember
        :param N_u_history: number of past controls to remember
        :param idxx: indices of states to remember (default: all)
        :param idxu: indices of controls to remember (default: all)

        :return: tuple (x_blocks, u_blocks) of symbolic expressions that give access to the history within the augmented state `self.x`.
                 - x_blocks: list of length N_x_history. x_blocks[i] is the slice of the augmented state holding x_{k-1-i}[idxx], i.e. x_blocks[0] is the previous state and x_blocks[-1] is the oldest remembered one. Each entry has len(idxx) rows.
                 - u_blocks: list of length N_u_history. u_blocks[i] is the slice of the augmented state holding u_{k-1-i}[idxu], i.e. u_blocks[0] is the previous control and u_blocks[-1] is the oldest remembered one. Each entry has len(idxu) rows.
        """
        if N_x_history < 0 or N_u_history < 0:
            raise ValueError("N_x_history and N_u_history must be non-negative.")
        if N_x_history == 0 and N_u_history == 0:
            return [], []

        if casadi_length(self.disc_dyn_expr) == 0:
            raise NotImplementedError("reformulate_with_history requires discrete dynamics. ")
        if getattr(self, "dyn_ext_fun_type", "casadi") != "casadi":
            raise NotImplementedError("reformulate_with_history only supports dyn_ext_fun_type='casadi'.")

        x_old = self.x
        nx = x_old.shape[0]
        nu = self.u.shape[0]

        idxx = check_idx(idxx, nx, "idxx")
        idxu = check_idx(idxu, nu, "idxu")
        nx_h = len(idxx)
        nu_h = len(idxu)

        n_x_hist = N_x_history * nx_h
        n_u_hist = N_u_history * nu_h
        n_hist = n_x_hist + n_u_hist
        if n_hist == 0:
            return [], []

        if isinstance(x_old, ca.SX):
            # SX: vertcat of symbols is still purely symbolic, no substitution needed
            x_hist = ca.SX.sym("x_hist", n_hist)
            x_aug = ca.vertcat(x_hist, x_old)
            x_cur = x_old
        else:
            # MX: vertcat of symbols is not a valid function input -> new symbol + substitution
            x_aug = ca.MX.sym("x_aug", nx + n_hist)
            x_hist = x_aug[0:n_hist]
            x_cur = x_aug[n_hist:]

            self.substitute(x_old, x_cur)

        # history blocks
        x_blocks = [x_hist[i * nx_h:(i + 1) * nx_h] for i in range(N_x_history)]
        off = n_x_hist
        u_blocks = [x_hist[off + i * nu_h: off + (i + 1) * nu_h] for i in range(N_u_history)]

        # shifted dynamics
        x_hist_next = []
        if N_x_history > 0:
            x_hist_next = [x_cur[idxx.tolist()]] + x_blocks[:-1]

        u_hist_next = []
        if N_u_history > 0:
            u_hist_next = [self.u[idxu.tolist()]] + u_blocks[:-1]

        self.x = x_aug
        self.disc_dyn_expr = ca.vertcat(*x_hist_next, *u_hist_next, self.disc_dyn_expr)

        # labels
        x_labels = getattr(self, "x_labels", None)
        if x_labels is not None and len(x_labels) == nx:
            new_labels = []
            for i in range(1, N_x_history + 1):
                new_labels += [f"{x_labels[j]}_prev{i}" for j in idxx]
            new_labels += list(x_labels)
            u_labels = getattr(self, "u_labels", None)
            if u_labels is not None and len(u_labels) == nu:
                for i in range(1, N_u_history + 1):
                    new_labels += [f"{u_labels[j]}_prev{i}" for j in idxu]
            else:
                new_labels += [f"u_prev{i}_{j}" for i in range(1, N_u_history + 1) for j in idxu]
            self.x_labels = new_labels

        # remove other dynamics fields and warn if not empty
        for f in ["f_expl_expr", "f_impl_expr", "f_expl_expr_with_cost", "xdot"]:
            if casadi_length(getattr(self, f)) > 0:
                setattr(self, f, [])
                warnings.warn("Removing nonempty field {f} from model as augmented system with history requires discrete dynamics.")

        return (x_blocks, u_blocks)


    def serialize(self) -> Tuple[str, List[str]]:
        """
        Serialize the CasADi expressions.
        """

        serializer = ca.StringSerializer()
        expression_names = []

        for k, _ in inspect.getmembers(type(self), lambda v: isinstance(v, property)):
            v = getattr(self, k)
            if isinstance(v, (ca.SX, ca.MX)):
                serializer.pack(v)
                expression_names.append(k)

        return serializer.encode(), expression_names


    def deserialize(self, s: str, expression_names: list) -> None:
        """
        Deserialize the CasADi expressions.
        """

        deserializer = ca.StringDeserializer(s)

        for name in expression_names:
            setattr(self, name, deserializer.unpack())


    def to_dict(self) -> dict:
        """
        Convert the AcadosModel to a dictionary.
        """

        from .gnsf import GnsfModel
        model_dict = {}

        for k, _ in inspect.getmembers(type(self), lambda v: isinstance(v, property)):
            v = getattr(self, k)
            if isinstance(v, (ca.SX, ca.MX)):
                pass
                # model_dict[k] = repr(v) # only for debugging, but this does break comparison of loaded objects.
            elif isinstance(v, GnsfModel):
                model_dict[k] = v.to_dict()
            else:
                model_dict[k] = v

        model_dict['serialized_expressions'], model_dict['expression_names'] = self.serialize()

        return model_dict


    @classmethod
    def from_dict(cls, model_dict: dict) -> 'AcadosModel':
        """
        Create an AcadosModel from a dictionary.
        Values that correspond to the empty list are ignored.
        """
        from .gnsf import GnsfModel

        model = cls()

        expression_names = model_dict.get('expression_names')
        serialized_expressions = model_dict.get('serialized_expressions')

        if expression_names is None or serialized_expressions is None:
            raise ValueError("Dictionary does not contain serialized expressions.")

        # loop over all properties
        for attr, _ in inspect.getmembers(type(model), lambda v: isinstance(v, property)):

            if attr == 'has_slack_cost_expr':
                continue

            value = model_dict.get(attr)

            if attr == 'gnsf_model' and value is not None:
                try:
                    gnsf_model = GnsfModel.from_dict(value)
                    setattr(model, attr, gnsf_model)
                except Exception as e:
                    print("Failed to load gnsf_model from dictionary. If formulation objects are exchanged between MATLAB/Octave and Python, this is a known issue, not loading gnsf_model.\n Got error:\n" + repr(e))
            # expressions are expected to be None
            elif value is None and attr in model.__non_expression_properties:
                warnings.warn(f"Attribute {attr} not in dictionary.")
            else:
                try:
                    if not (isinstance(value, list) and not value) and not attr in expression_names:
                        setattr(model, attr, value)
                except Exception as e:
                    Exception(f"Failed to load attribute {attr} from dictionary:\n" + repr(e))

        model.deserialize(model_dict['serialized_expressions'], model_dict['expression_names'])

        return model
