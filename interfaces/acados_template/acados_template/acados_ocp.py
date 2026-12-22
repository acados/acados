#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from typing import Optional, Union
import numpy as np

from scipy.linalg import block_diag
from copy import deepcopy

import casadi as ca
import os, shutil, hashlib, json, warnings

from .acados_model import AcadosModel
from .acados_ocp_cost import AcadosOcpCost
from .acados_ocp_constraints import AcadosOcpConstraints
from .acados_dims import AcadosOcpDims
from .acados_ocp_options import AcadosOcpOptions
from .acados_code_gen_options import AcadosCodeGenOptions
from .acados_ocp_iterate import AcadosOcpIterate
from .ros2.ocp_node import AcadosOcpRosOptions
from .acados_simulink_opts import AcadosOcpSimulinkOptions


from .utils import RemovedAttribute, check_ext_cost_custom_hess_shape
from .utils import (format_class_dict, make_object_json_dumpable, render_template, verify_weighting_matrix,
                    is_column, is_empty, casadi_length, ns_from_idxs_rev,
                    check_casadi_version, cast_to_1d_nparray, ACADOS_INFTY, hash_class_instance,
                    is_none_or_empty_list, check_idx, check_up_down_times, up_down_time_history_length)
from .penalty_utils import symmetric_huber_penalty, one_sided_huber_penalty

from .zoro_description import ZoroDescription
from .casadi_function_generation import (
    GenerateContext,
    generate_c_code_conl_cost, generate_c_code_nls_cost, generate_c_code_external_cost, generate_c_code_slack_cost,
    generate_c_code_explicit_ode, generate_c_code_explicit_ode_with_cost_state, generate_c_code_implicit_ode, generate_c_code_discrete_dynamics, generate_c_code_gnsf,
    generate_c_code_constraint
)

class AcadosOcp:
    """
    Class containing the full description of the optimal control problem.
    This object can be used to create an :py:class:`acados_template.acados_ocp_solver.AcadosOcpSolver`.

    The class has the following properties that can be modified to formulate a specific OCP, see below:

        - :py:attr:`dims` of type :py:class:`acados_template.acados_dims.AcadosOcpDims`
        - :py:attr:`model` of type :py:class:`acados_template.acados_model.AcadosModel`
        - :py:attr:`cost` of type :py:class:`acados_template.acados_ocp_cost.AcadosOcpCost`
        - :py:attr:`constraints` of type :py:class:`acados_template.acados_ocp_constraints.AcadosOcpConstraints`
        - :py:attr:`solver_options` of type :py:class:`acados_template.acados_ocp_options.AcadosOcpOptions`

        - :py:attr:`parameter_values` - used to initialize the parameters (can be changed)
        - :py:attr:`p_global_values` - used to initialize the global parameters (can be changed)
    """
    # removed after deprecation
    json_file = RemovedAttribute("AcadosOcp.code_gen_options.json_file")
    code_export_directory = RemovedAttribute("AcadosOcp.code_gen_options.code_export_directory")
    acados_lib_path = RemovedAttribute("AcadosOcp.code_gen_options.acados_lib_path")
    acados_include_path = RemovedAttribute("AcadosOcp.code_gen_options.acados_include_path")
    acados_link_libs = RemovedAttribute("AcadosOcp.code_gen_options.acados_link_libs")
    code_gen_opts = RemovedAttribute("AcadosOcp.code_gen_options")

    def __init__(self,
            acados_lib_path: Optional[str] = None,
            ):

        # problem description
        self.dims = AcadosOcpDims()
        """Dimension definitions, type :py:class:`acados_template.acados_dims.AcadosOcpDims`"""
        self.model = AcadosModel()
        """Model definitions, type :py:class:`acados_template.acados_model.AcadosModel`"""
        self.cost = AcadosOcpCost()
        """Cost definitions, type :py:class:`acados_template.acados_ocp_cost.AcadosOcpCost`"""
        self.constraints = AcadosOcpConstraints()
        """Constraints definitions, type :py:class:`acados_template.acados_ocp_constraints.AcadosOcpConstraints`"""
        self.solver_options = AcadosOcpOptions()
        """Solver Options, type :py:class:`acados_template.acados_ocp_options.AcadosOcpOptions`"""

        self.code_gen_options = AcadosCodeGenOptions()
        """Code generation options, type :py:class:`acados_template.acados_code_gen_options.AcadosCodeGenOptions`"""

        self.zoro_description: Optional[ZoroDescription] = None
        """zoRO - zero order robust optimization - description: for advanced users."""

        self.__name = None
        self.__parameter_values = np.array([])
        self.__p_global_values = np.array([])
        self.__problem_class = 'OCP'
        self.__ros_opts: Optional[AcadosOcpRosOptions] = None

        self.__simulink_opts = None

        if acados_lib_path is not None:
            self.code_gen_options.acados_lib_path = acados_lib_path
            warnings.warn(
                "Setting acados_lib_path in AcadosOcp is deprecated. Please set acados_code_gen_options.acados_lib_path instead.",
                DeprecationWarning,
                stacklevel=2,
            )

    @property
    def name(self):
        """
        Unique identifier for the OCP.
        If None, the name defaults to "ocp_<ocp.model.name>_<id>", where the id is obtained from ocp._get_id() and is intended to be unique for different problem formulations.
        If multiple solvers are used within the same script, it is nevertheless recommended to assign each solver a unique name so that the corresponding shared libraries also have unique names.
        """
        return self.__name

    @name.setter
    def name(self, name):
        if not isinstance(name, str):
            raise TypeError("name must be a string")
        self.__name = name

    @property
    def parameter_values(self):
        """:math:`p` - initial values for parameter vector - can be updated stagewise"""
        return self.__parameter_values

    @parameter_values.setter
    def parameter_values(self, parameter_values):
        self.__parameter_values = cast_to_1d_nparray(parameter_values, 'parameter_values')

    @property
    def p_global_values(self):
        r"""initial values for :math:`p_\text{global}` vector, see `AcadosModel.p_global` - can be updated.
        Type: `numpy.ndarray` of shape `(np_global, )`.
        """
        return self.__p_global_values

    @p_global_values.setter
    def p_global_values(self, p_global_values):
        self.__p_global_values = cast_to_1d_nparray(p_global_values, 'p_global_values')

    @property
    def name(self):
        """Name of the OCP."""
        return self.__name

    @name.setter
    def name(self, name):
        self.__name = name

    @property
    def ros_opts(self) -> Optional[AcadosOcpRosOptions]:
        """Options to configure ROS 2 nodes and topics."""
        return self.__ros_opts

    @ros_opts.setter
    def ros_opts(self, ros_opts: AcadosOcpRosOptions):
        if not isinstance(ros_opts, AcadosOcpRosOptions) and not ros_opts is None:
            raise TypeError('Invalid ros_opts value, expected AcadosOcpRosOptions or None.\n')
        self.__ros_opts = ros_opts

    @property
    def simulink_opts(self) -> Optional[AcadosOcpSimulinkOptions]:
        """Options to configure Simulink block inputs and outputs.
        Should be None or instance of AcadosOcpSimulinkOptions.
        """
        return self.__simulink_opts

    @simulink_opts.setter
    def simulink_opts(self, simulink_opts: AcadosOcpSimulinkOptions):
        if isinstance(simulink_opts, AcadosOcpSimulinkOptions):
            self.__simulink_opts = simulink_opts
        elif is_none_or_empty_list(simulink_opts):
            self.__simulink_opts = None
        else:
            raise TypeError('Invalid simulink_opts value, expected AcadosOcpSimulinkOptions or None or empty list.\n')

    @property
    def zoro_description(self) -> Optional[ZoroDescription]:
        """Options for zoRO algorithm."""
        return self.__zoro_description

    @zoro_description.setter
    def zoro_description(self, zoro_description: ZoroDescription):
        if isinstance(zoro_description, ZoroDescription):
            self.__zoro_description = zoro_description
        elif is_none_or_empty_list(zoro_description):
            self.__zoro_description = None
        else:
            raise TypeError('Invalid zoro_description value, expected ZoroDescription or None or empty list.\n')

    def _make_consistent_cost_initial(self, verbose: bool = True):
        dims = self.dims
        cost = self.cost
        model = self.model
        opts = self.solver_options

        if opts.N_horizon == 0:
            return

        # if not set, copy fields from path constraints
        if cost.cost_type_0 is None:
            self.copy_path_cost_to_stage_0()

        if cost.cost_type_0 == 'AUTO':
            self.detect_cost_type(model, cost, dims, "initial", verbose)

        if cost.cost_type_0 in ['LINEAR_LS', 'NONLINEAR_LS']:
            if isinstance(cost.yref_0, (ca.SX, ca.MX, ca.DM)):
                raise Exception("yref_0 should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

            if isinstance(cost.W_0, (ca.SX, ca.MX, ca.DM)):
                raise Exception("W_0 should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

        if cost.cost_type_0 == 'LINEAR_LS':
            verify_weighting_matrix(cost.W_0, 'W_0')
            ny_0 = cost.W_0.shape[0]
            if cost.Vx_0.shape[0] != ny_0 or cost.Vu_0.shape[0] != ny_0:
                raise ValueError('inconsistent dimension ny_0, regarding W_0, Vx_0, Vu_0.' + \
                                f'\nGot W_0[{cost.W_0.shape}], Vx_0[{cost.Vx_0.shape}], Vu_0[{cost.Vu_0.shape}]\n')
            if dims.nz != 0 and cost.Vz_0.shape[0] != ny_0:
                raise ValueError('inconsistent dimension ny_0, regarding W_0, Vx_0, Vu_0, Vz_0.' +
                                f'\nGot W_0[{cost.W_0.shape}], Vx_0[{cost.Vx_0.shape}], Vu_0[{cost.Vu_0.shape}], Vz_0[{cost.Vz_0.shape}]\n')
            if cost.Vx_0.shape[1] != dims.nx and ny_0 != 0:
                raise ValueError('inconsistent dimension: Vx_0 should have nx columns.')
            if cost.Vu_0.shape[1] != dims.nu and ny_0 != 0:
                raise ValueError('inconsistent dimension: Vu_0 should have nu columns.')
            if cost.yref_0.shape[0] != ny_0:
                raise ValueError('inconsistent dimension: regarding W_0, yref_0.' + \
                                f'\nGot W_0[{cost.W_0.shape}], yref_0[{cost.yref_0.shape}]\n')
            dims.ny_0 = ny_0

        elif cost.cost_type_0 == 'NONLINEAR_LS':
            ny_0 = cost.W_0.shape[0]
            verify_weighting_matrix(cost.W_0, 'W_0')
            if (is_empty(model.cost_y_expr_0) and ny_0 != 0) or casadi_length(model.cost_y_expr_0) != ny_0 or cost.yref_0.shape[0] != ny_0:
                raise ValueError('inconsistent dimension ny_0: regarding W_0, cost_y_expr.' +
                                f'\nGot W_0[{cost.W_0.shape}], yref_0[{cost.yref_0.shape}], ',
                                f'cost_y_expr_0 [{casadi_length(model.cost_y_expr_0)}]\n')
            dims.ny_0 = ny_0

        elif cost.cost_type_0 == 'CONVEX_OVER_NONLINEAR':
            if is_empty(model.cost_y_expr_0):
                raise ValueError('cost_y_expr_0 and/or cost_y_expr not provided.')
            ny_0 = casadi_length(model.cost_y_expr_0)
            if is_empty(model.cost_r_in_psi_expr_0) or casadi_length(model.cost_r_in_psi_expr_0) != ny_0:
                raise ValueError('inconsistent dimension ny_0: regarding cost_y_expr_0 and cost_r_in_psi_0.')
            if is_empty(model.cost_psi_expr_0) or casadi_length(model.cost_psi_expr_0) != 1:
                raise ValueError('cost_psi_expr_0 not provided or not scalar-valued.')
            if cost.yref_0.shape[0] != ny_0:
                raise ValueError('inconsistent dimension: regarding yref_0 and cost_y_expr_0, cost_r_in_psi_0.')
            dims.ny_0 = ny_0

            if not (opts.hessian_approx=='EXACT' and opts.exact_hess_cost==False) and opts.hessian_approx != 'GAUSS_NEWTON':
                raise ValueError("\nWith CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:\n"
                "GAUSS_NEWTON or EXACT with 'exact_hess_cost' == False.\n")

        elif cost.cost_type_0 == 'EXTERNAL':
            if isinstance(model.cost_expr_ext_cost_0, (float, int)):
                model.cost_expr_ext_cost_0 = ca.DM(model.cost_expr_ext_cost_0)
            if not isinstance(model.cost_expr_ext_cost_0, (ca.MX, ca.SX, ca.DM)):
                raise TypeError('cost_expr_ext_cost_0 should be casadi expression.')
            if not casadi_length(model.cost_expr_ext_cost_0) == 1:
                raise ValueError('cost_expr_ext_cost_0 should be scalar-valued.')
            if not is_empty(model.cost_expr_ext_cost_custom_hess_0):
                check_ext_cost_custom_hess_shape(model.cost_expr_ext_cost_custom_hess_0, 'cost_expr_ext_cost_custom_hess_0', dims)


    def _make_consistent_cost_path(self, verbose: bool = True):
        dims = self.dims
        cost = self.cost
        model = self.model
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        if cost.cost_type == 'AUTO':
            self.detect_cost_type(model, cost, dims, "path", verbose)

        if cost.cost_type in ['LINEAR_LS', 'NONLINEAR_LS']:
            if isinstance(cost.yref, (ca.SX, ca.MX, ca.DM)):
                raise Exception("yref should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

            if isinstance(cost.W, (ca.SX, ca.MX, ca.DM)):
                raise Exception("W should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

        if cost.cost_type == 'LINEAR_LS':
            ny = cost.W.shape[0]
            verify_weighting_matrix(cost.W, 'W')
            if cost.Vx.shape[0] != ny or cost.Vu.shape[0] != ny:
                raise ValueError('inconsistent dimension ny, regarding W, Vx, Vu.' + \
                                f'\nGot W[{cost.W.shape}], Vx[{cost.Vx.shape}], Vu[{cost.Vu.shape}]\n')
            if dims.nz != 0 and cost.Vz.shape[0] != ny:
                raise ValueError('inconsistent dimension ny, regarding W, Vx, Vu, Vz.' + \
                                f'\nGot W[{cost.W.shape}], Vx[{cost.Vx.shape}], Vu[{cost.Vu.shape}], Vz[{cost.Vz.shape}]\n')
            if cost.Vx.shape[1] != dims.nx and ny != 0:
                raise ValueError('inconsistent dimension: Vx should have nx columns.')
            if cost.Vu.shape[1] != dims.nu and ny != 0:
                raise ValueError('inconsistent dimension: Vu should have nu columns.')
            if cost.yref.shape[0] != ny:
                raise ValueError('inconsistent dimension: regarding W, yref.' + \
                                f'\nGot W[{cost.W.shape}], yref[{cost.yref.shape}]\n')
            dims.ny = ny

        elif cost.cost_type == 'NONLINEAR_LS':
            ny = cost.W.shape[0]
            verify_weighting_matrix(cost.W, 'W')
            if (is_empty(model.cost_y_expr) and ny != 0) or casadi_length(model.cost_y_expr) != ny or cost.yref.shape[0] != ny:
                raise ValueError('inconsistent dimension: regarding W, yref.' + \
                                f'\nGot W[{cost.W.shape}], yref[{cost.yref.shape}],',
                                f'cost_y_expr[{casadi_length(model.cost_y_expr)}]\n')
            dims.ny = ny

        elif cost.cost_type == 'CONVEX_OVER_NONLINEAR':
            if is_empty(model.cost_y_expr):
                raise ValueError('cost_y_expr and/or cost_y_expr not provided.')
            ny = casadi_length(model.cost_y_expr)
            if is_empty(model.cost_r_in_psi_expr) or casadi_length(model.cost_r_in_psi_expr) != ny:
                raise ValueError('inconsistent dimension ny: regarding cost_y_expr and cost_r_in_psi.')
            if is_empty(model.cost_psi_expr) or casadi_length(model.cost_psi_expr) != 1:
                raise ValueError('cost_psi_expr not provided or not scalar-valued.')
            if cost.yref.shape[0] != ny:
                raise ValueError('inconsistent dimension: regarding yref and cost_y_expr, cost_r_in_psi.')
            dims.ny = ny

            if not (opts.hessian_approx=='EXACT' and opts.exact_hess_cost==False) and opts.hessian_approx != 'GAUSS_NEWTON':
                raise ValueError("\nWith CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:\n"
                "GAUSS_NEWTON or EXACT with 'exact_hess_cost' == False.\n")

        elif cost.cost_type == 'EXTERNAL':
            if isinstance(model.cost_expr_ext_cost, (float, int)):
                model.cost_expr_ext_cost = ca.DM(model.cost_expr_ext_cost)
            if not isinstance(model.cost_expr_ext_cost, (ca.MX, ca.SX, ca.DM)):
                raise TypeError('cost_expr_ext_cost should be casadi expression.')
            if not casadi_length(model.cost_expr_ext_cost) == 1:
                raise ValueError('cost_expr_ext_cost should be scalar-valued.')
            if not is_empty(model.cost_expr_ext_cost_custom_hess):
                check_ext_cost_custom_hess_shape(model.cost_expr_ext_cost_custom_hess, 'cost_expr_ext_cost_custom_hess', dims)


    def _make_consistent_cost_terminal(self, verbose: bool = True):
        dims = self.dims
        cost = self.cost
        model = self.model
        opts = self.solver_options

        if cost.cost_type_e == 'AUTO':
            self.detect_cost_type(model, cost, dims, "terminal", verbose)

        if cost.cost_type_e in ['LINEAR_LS', 'NONLINEAR_LS']:
            if isinstance(cost.yref_e, (ca.SX, ca.MX, ca.DM)):
                raise Exception("yref_e should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

            if isinstance(cost.W_e, (ca.SX, ca.MX, ca.DM)):
                raise Exception("W_e should be numpy array, symbolics are only supported before solver creation, to allow reformulating costs, e.g. using translate_cost_to_external_cost().")

            ny_e = cost.W_e.shape[0]
            verify_weighting_matrix(cost.W_e, 'W_e')
            dims.ny_e = ny_e

            if cost.cost_type_e == 'LINEAR_LS':
                if cost.Vx_e.shape[0] != ny_e:
                    raise ValueError('inconsistent dimension ny_e: regarding W_e, cost_y_expr_e.' + \
                        f'\nGot W_e[{cost.W_e.shape}], Vx_e[{cost.Vx_e.shape}]')
                if cost.Vx_e.shape[1] != dims.nx and ny_e != 0:
                    raise ValueError('inconsistent dimension: Vx_e should have nx columns.')
                if cost.yref_e.shape[0] != ny_e:
                    raise ValueError('inconsistent dimension: regarding W_e, yref_e.')

            elif cost.cost_type_e == 'NONLINEAR_LS':
                if (is_empty(model.cost_y_expr_e) and ny_e != 0) or casadi_length(model.cost_y_expr_e) != ny_e or cost.yref_e.shape[0] != ny_e:
                    raise ValueError('inconsistent dimension ny_e: regarding W_e, cost_y_expr.' +
                                    f'\nGot W_e[{cost.W_e.shape}], yref_e[{cost.yref_e.shape}], ',
                                    f'cost_y_expr_e [{casadi_length(model.cost_y_expr_e)}]\n')

        elif cost.cost_type_e == 'CONVEX_OVER_NONLINEAR':
            if is_empty(model.cost_y_expr_e):
                raise ValueError('cost_y_expr_e not provided.')
            ny_e = casadi_length(model.cost_y_expr_e)
            if is_empty(model.cost_r_in_psi_expr_e) or casadi_length(model.cost_r_in_psi_expr_e) != ny_e:
                raise ValueError('inconsistent dimension ny_e: regarding cost_y_expr_e and cost_r_in_psi_e.')
            if is_empty(model.cost_psi_expr_e) or casadi_length(model.cost_psi_expr_e) != 1:
                raise ValueError('cost_psi_expr_e not provided or not scalar-valued.')
            if cost.yref_e.shape[0] != ny_e:
                raise ValueError('inconsistent dimension: regarding yref_e and cost_y_expr_e, cost_r_in_psi_e.')
            dims.ny_e = ny_e

            if not (opts.hessian_approx=='EXACT' and opts.exact_hess_cost==False) and opts.hessian_approx != 'GAUSS_NEWTON':
                raise ValueError("\nWith CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:\n"
                "GAUSS_NEWTON or EXACT with 'exact_hess_cost' == False.\n")

        elif cost.cost_type_e == 'EXTERNAL':
            if isinstance(model.cost_expr_ext_cost_e, (float, int)):
                model.cost_expr_ext_cost_e = ca.DM(model.cost_expr_ext_cost_e)
            if not isinstance(model.cost_expr_ext_cost_e, (ca.MX, ca.SX, ca.DM)):
                raise TypeError(f'cost_expr_ext_cost_e should be casadi expression, got {model.cost_expr_ext_cost_e}.')
            if not casadi_length(model.cost_expr_ext_cost_e) == 1:
                raise ValueError('cost_expr_ext_cost_e should be scalar-valued.')
            if not is_empty(model.cost_expr_ext_cost_custom_hess_e):
                if model.cost_expr_ext_cost_custom_hess_e.shape != (dims.nx, dims.nx):
                    raise ValueError('cost_expr_ext_cost_custom_hess_e should have shape (nx, nx).')


    def _make_consistent_constraints_initial(self):
        constraints = self.constraints
        dims = self.dims
        model = self.model
        opts = self.solver_options
        if opts.N_horizon == 0:
            dims.nbxe_0 = 0
            return

        nbx_0 = constraints.idxbx_0.shape[0]
        dims.nbx_0 = nbx_0
        if constraints.ubx_0.shape[0] != nbx_0 or constraints.lbx_0.shape[0] != nbx_0:
            raise ValueError('inconsistent dimension nbx_0, regarding idxbx_0, ubx_0, lbx_0.')
        if any(constraints.idxbx_0 >= dims.nx):
            raise ValueError(f'idxbx_0 = {constraints.idxbx_0} contains value >= nx = {dims.nx}.')

        if constraints.has_x0 and dims.nbx_0 != dims.nx:
            raise ValueError(f"x0 should have shape nx = {dims.nx}.")

        if constraints.has_x0 and not np.all(constraints.idxbxe_0 == np.arange(dims.nx)):
            raise ValueError(f"idxbxe_0 should be 0:{dims.nx} if x0 is set.")

        dims.nbxe_0 = constraints.idxbxe_0.shape[0]
        if any(constraints.idxbxe_0 >= dims.nbx_0):
            raise ValueError(f'idxbxe_0 = {constraints.idxbxe_0} contains value >= nbx_0 = {dims.nbx_0}.')
        if opts.qp_solver == 'PARTIAL_CONDENSING_DAQP':
            # DAQP detects bounds that fix x0 itself, and then has a cheaper update
            # for a new x0, which an elimination of x0 (by nbxe_0) would prevent
            dims.nbxe_0 = 0

        nh_0 = 0 if is_empty(model.con_h_expr_0) else casadi_length(model.con_h_expr_0)

        if constraints.uh_0.shape[0] != nh_0 or constraints.lh_0.shape[0] != nh_0:
            raise ValueError('inconsistent dimension nh_0, regarding lh_0, uh_0, con_h_expr_0.')
        else:
            dims.nh_0 = nh_0

        if is_empty(model.con_phi_expr_0):
            dims.nphi_0 = 0
            dims.nr_0 = 0
        else:
            dims.nphi_0 = casadi_length(model.con_phi_expr_0)
            constraints.constr_type_0 = "BGP"
            if is_empty(model.con_r_expr_0):
                raise ValueError('convex over nonlinear constraints: con_r_expr_0 is empty but con_phi_expr_0 is not')
            else:
                dims.nr_0 = casadi_length(model.con_r_expr_0)


    def _make_consistent_constraints_path(self):
        constraints = self.constraints
        dims = self.dims
        model = self.model
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        nbx = constraints.idxbx.shape[0]
        if constraints.ubx.shape[0] != nbx or constraints.lbx.shape[0] != nbx:
            raise ValueError('inconsistent dimension nbx, regarding idxbx, ubx, lbx.')
        else:
            dims.nbx = nbx
        if any(constraints.idxbx >= dims.nx):
            raise ValueError(f'idxbx = {constraints.idxbx} contains value >= nx = {dims.nx}.')

        nbu = constraints.idxbu.shape[0]
        if constraints.ubu.shape[0] != nbu or constraints.lbu.shape[0] != nbu:
            raise ValueError('inconsistent dimension nbu, regarding idxbu, ubu, lbu.')
        else:
            dims.nbu = nbu
        if any(constraints.idxbu >= dims.nu):
            raise ValueError(f'idxbu = {constraints.idxbu} contains value >= nu = {dims.nu}.')

        # lg <= C * x + D * u <= ug
        ng = constraints.lg.shape[0]
        if constraints.ug.shape[0] != ng or constraints.C.shape[0] != ng \
        or constraints.D.shape[0] != ng:
            raise ValueError('inconsistent dimension ng, regarding lg, ug, C, D.')
        else:
            dims.ng = ng

        if ng > 0:
            if constraints.C.shape[1] != dims.nx:
                raise ValueError(f'inconsistent dimension nx, regarding C, got C.shape[1] = {constraints.C.shape[1]}.')
            if constraints.D.shape[1] != dims.nu:
                raise ValueError(f'inconsistent dimension nu, regarding D, got D.shape[1] = {constraints.D.shape[1]}.')

        if not is_empty(model.con_h_expr):
            nh = casadi_length(model.con_h_expr)
        else:
            nh = 0

        if constraints.uh.shape[0] != nh or constraints.lh.shape[0] != nh:
            raise ValueError('inconsistent dimension nh, regarding lh, uh, con_h_expr.')
        else:
            dims.nh = nh

        if is_empty(model.con_phi_expr):
            dims.nphi = 0
            dims.nr = 0
        else:
            dims.nphi = casadi_length(model.con_phi_expr)
            constraints.constr_type = "BGP"
            if is_empty(model.con_r_expr):
                raise ValueError('convex over nonlinear constraints: con_r_expr is empty but con_phi_expr is not')
            else:
                dims.nr = casadi_length(model.con_r_expr)


    def _make_consistent_constraints_terminal(self):
        dims = self.dims
        constraints = self.constraints
        model = self.model

        nbx_e = constraints.idxbx_e.shape[0]
        if constraints.ubx_e.shape[0] != nbx_e or constraints.lbx_e.shape[0] != nbx_e:
            raise ValueError('inconsistent dimension nbx_e, regarding idxbx_e, ubx_e, lbx_e.')
        else:
            dims.nbx_e = nbx_e
        if any(constraints.idxbx_e >= dims.nx):
            raise ValueError(f'idxbx_e = {constraints.idxbx_e} contains value >= nx = {dims.nx}.')

        ng_e = constraints.lg_e.shape[0]
        if constraints.ug_e.shape[0] != ng_e or constraints.C_e.shape[0] != ng_e:
            raise ValueError('inconsistent dimension ng_e, regarding_e lg_e, ug_e, C_e.')
        else:
            dims.ng_e = ng_e

        nh_e = 0 if is_empty(model.con_h_expr_e) else casadi_length(model.con_h_expr_e)

        if constraints.uh_e.shape[0] != nh_e or constraints.lh_e.shape[0] != nh_e:
            raise ValueError('inconsistent dimension nh_e, regarding lh_e, uh_e, con_h_expr_e.')
        else:
            dims.nh_e = nh_e

        if is_empty(model.con_phi_expr_e):
            dims.nphi_e = 0
            dims.nr_e = 0
        else:
            dims.nphi_e = casadi_length(model.con_phi_expr_e)
            constraints.constr_type_e = "BGP"
            if is_empty(model.con_r_expr_e):
                raise ValueError('convex over nonlinear constraints: con_r_expr_e is empty but con_phi_expr_e is not')
            else:
                dims.nr_e = casadi_length(model.con_r_expr_e)


    def _make_consistent_slack_cost(self, suffix: str, ns: int) -> None:
        stage = {"": "path", "_0": "initial", "_e": "terminal"}[suffix]
        cost_fields = tuple(f"{field}{suffix}" for field in ("zl", "zu", "Zl", "Zu"))
        model_fields = tuple(f"cost_{field}_expr{suffix}" for field in ("zl", "zu", "Zl", "Zu"))

        cost_values = [getattr(self.cost, field) for field in cost_fields]
        model_values = [getattr(self.model, field) for field in model_fields]
        cost_set = [not is_empty(value) for value in cost_values]
        model_set = [not is_empty(value) for value in model_values]

        if suffix == "_0" and not any(cost_set) and not any(model_set) and ns > 0 and ns == self.dims.ns:
            path_cost_values = [getattr(self.cost, field) for field in ("zl", "zu", "Zl", "Zu")]
            path_model_values = [getattr(self.model, f"cost_{field}_expr") for field in ("zl", "zu", "Zl", "Zu")]
            path_cost_set = [not is_empty(value) for value in path_cost_values]
            path_model_set = [not is_empty(value) for value in path_model_values]
            if all(path_cost_set) and not any(path_model_set):
                for field, value in zip(cost_fields, path_cost_values):
                    setattr(self.cost, field, value)
            elif all(path_model_set) and not any(path_cost_set):
                for field, value in zip(model_fields, path_model_values):
                    setattr(self.model, field, value)
            print("Initial slack penalties are not provided; using path slack penalties.\n")
            cost_values = [getattr(self.cost, field) for field in cost_fields]
            model_values = [getattr(self.model, field) for field in model_fields]
            cost_set = [not is_empty(value) for value in cost_values]
            model_set = [not is_empty(value) for value in model_values]

        if any(cost_set) and not all(cost_set):
            raise ValueError(f"At the {stage} stage, slack penalties {cost_fields} must all be defined in ocp.cost or all be omitted.")
        if any(model_set) and not all(model_set):
            raise ValueError(f"At the {stage} stage, slack penalties {model_fields} must all be defined in ocp.model or all be omitted.")
        if all(cost_set) and all(model_set):
            raise ValueError(f"At the {stage} stage, slack penalties are defined in both ocp.cost and ocp.model.")

        if not any(cost_set) and not any(model_set):
            if ns > 0:
                raise ValueError(f"At the {stage} stage, detected {ns} slack variables but no slack penalties are defined.")
            for field in cost_fields:
                setattr(self.cost, field, np.array([]))
            return

        if all(cost_set):
            for field, value in zip(cost_fields, cost_values):
                if value.shape[0] != ns:
                    raise ValueError(f"At the {stage} stage, inconsistent size for cost.{field}: got {value.shape[0]}, expected {ns}.")
        else:
            for field, value in zip(model_fields, model_values):
                if value.shape != (ns, 1):
                    raise ValueError(f"At the {stage} stage, inconsistent shape for model.{field}: got {value.shape}, expected ({ns}, 1).")


    def _make_consistent_slacks_rev_initial(self):
        constraints = self.constraints
        dims = self.dims
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        ni_no_s = dims.nbu + dims.nbx_0 + dims.nh_0 + dims.ng + dims.nphi_0 # constraints that are not slack bounds

        # sanity checks
        if constraints.idxs_rev_0.shape[0] != ni_no_s:
            raise ValueError(f'inconsistent dimension idxs_rev_0 = {constraints.idxs_rev_0.shape[0]}. Should be equal to ni_no_s = {ni_no_s}.')
        possible_vals = np.arange(-1, ni_no_s)
        if any([i not in possible_vals for i in constraints.idxs_rev_0]):
            raise ValueError(f'idxs_rev_0 = {constraints.idxs_rev_0} contains value not in range -1:{ni_no_s-1}.')

        ns_0 = ns_from_idxs_rev(constraints.idxs_rev_0)

        # slack bounds
        if is_empty(constraints.ls_0):
            constraints.ls_0 = np.zeros((ns_0,))
        elif constraints.ls_0.shape[0] != ns_0:
            raise ValueError('inconsistent dimension ns_0, regarding idxs_rev_0, ls_0.')
        if is_empty(constraints.us_0):
            constraints.us_0 = np.zeros((ns_0,))
        elif constraints.us_0.shape[0] != ns_0:
            raise ValueError('inconsistent dimension ns_0, regarding idxs_rev_0, us_0.')

        self._make_consistent_slack_cost("_0", ns_0)

        dims.ns_0 = ns_0


    def _make_consistent_slacks_initial(self):
        constraints = self.constraints
        dims = self.dims
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        nh_0 = dims.nh_0
        nsbu = dims.nsbu
        nsg = dims.nsg
        nsh_0 = constraints.idxsh_0.shape[0]
        if nsh_0 > nh_0:
            raise ValueError(f'inconsistent dimension nsh_0 = {nsh_0}. Is greater than nh_0 = {nh_0}.')
        if any(constraints.idxsh_0 >= nh_0):
            raise ValueError(f'idxsh_0 = {constraints.idxsh_0} contains value >= nh_0 = {nh_0}.')
        if is_empty(constraints.lsh_0):
            constraints.lsh_0 = np.zeros((nsh_0,))
        elif constraints.lsh_0.shape[0] != nsh_0:
            raise ValueError('inconsistent dimension nsh_0, regarding idxsh_0, lsh_0.')
        if is_empty(constraints.ush_0):
            constraints.ush_0 = np.zeros((nsh_0,))
        elif constraints.ush_0.shape[0] != nsh_0:
            raise ValueError('inconsistent dimension nsh_0, regarding idxsh_0, ush_0.')
        dims.nsh_0 = nsh_0

        nsphi_0 = constraints.idxsphi_0.shape[0]
        if nsphi_0 > dims.nphi_0:
            raise ValueError(f'inconsistent dimension nsphi_0 = {nsphi_0}. Is greater than nphi_0 = {dims.nphi_0}.')
        if any(constraints.idxsphi_0 >= dims.nphi_0):
            raise ValueError(f'idxsphi_0 = {constraints.idxsphi_0} contains value >= nphi_0 = {dims.nphi_0}.')
        if is_empty(constraints.lsphi_0):
            constraints.lsphi_0 = np.zeros((nsphi_0,))
        elif constraints.lsphi_0.shape[0] != nsphi_0:
            raise ValueError('inconsistent dimension nsphi_0, regarding idxsphi_0, lsphi_0.')
        if is_empty(constraints.usphi_0):
            constraints.usphi_0 = np.zeros((nsphi_0,))
        elif constraints.usphi_0.shape[0] != nsphi_0:
            raise ValueError('inconsistent dimension nsphi_0, regarding idxsphi_0, usphi_0.')
        dims.nsphi_0 = nsphi_0

        # Note: at stage 0 bounds on x are not slacked!
        ns_0 = nsbu + nsg + nsphi_0 + nsh_0  # NOTE: nsbx not supported at stage 0
        dims.ns_0 = ns_0

        self._make_consistent_slack_cost("_0", ns_0)


    def _make_consistent_slacks_rev_path(self):
        constraints = self.constraints
        dims = self.dims
        opts = self.solver_options

        if opts.N_horizon == 0:
            return

        ni_no_s = dims.nbu + dims.nbx + dims.nh + dims.ng + dims.nphi # constraints that are not slack bounds

        # sanity checks
        if constraints.idxs_rev.shape[0] != ni_no_s:
            raise ValueError(f'inconsistent dimension idxs_rev = {constraints.idxs_rev.shape[0]}. Should be equal to ni_no_s = {ni_no_s}.')
        possible_vals = np.arange(-1, ni_no_s)
        if any([i not in possible_vals for i in constraints.idxs_rev]):
            raise ValueError(f'idxs_rev = {constraints.idxs_rev} contains value not in range -1:{ni_no_s-1}.')

        ns = ns_from_idxs_rev(constraints.idxs_rev)

        # slack bounds
        if is_empty(constraints.ls):
            constraints.ls = np.zeros((ns,))
        elif constraints.ls.shape[0] != ns:
            raise ValueError('inconsistent dimension ns, regarding idxs_rev, ls.')
        if is_empty(constraints.us):
            constraints.us = np.zeros((ns,))
        elif constraints.us.shape[0] != ns:
            raise ValueError('inconsistent dimension ns, regarding idxs_rev, us.')

        self._make_consistent_slack_cost("", ns)

        dims.ns = ns


    def _make_consistent_binaries(self):
        c = self.constraints
        opts = self.solver_options
        if opts.qp_solver != 'PARTIAL_CONDENSING_DAQP' and (opts.qp_solver_binary_horizon != -1 or opts.qp_solver_rel_subopt != 0 or opts.qp_solver_abs_subopt != 0):
            raise ValueError('qp_solver_binary_horizon, qp_solver_rel_subopt and qp_solver_abs_subopt are only supported with PARTIAL_CONDENSING_DAQP')

        if not c.has_binaries:
            return
        elif opts.qp_solver != 'PARTIAL_CONDENSING_DAQP' or opts.qp_solver_cond_N != opts.N_horizon or opts.N_horizon == 0:
            raise ValueError('binary constraints require PARTIAL_CONDENSING_DAQP with qp_solver_cond_N == N_horizon > 0.')
        # name: (allowed indices, lower bounds, upper bounds)
        binaries = {'idxbinu': (c.idxbu, c.lbu, c.ubu), 'idxbinx': (c.idxbx, c.lbx, c.ubx),
                    'idxbing': (np.arange(self.dims.ng), c.lg, c.ug)}
        for name, (allowed, lower, upper) in binaries.items():
            idx = getattr(c, name)
            pos = [k for k, i in enumerate(allowed) if i in idx]
            if len(pos) != len(idx) or len(np.unique(idx)) != len(idx):
                raise ValueError(f'{name} = {idx} must contain distinct indices in {allowed}.')
            if any(lower[pos] <= -ACADOS_INFTY) or any(upper[pos] >= ACADOS_INFTY):
                raise ValueError(f'{name}: binary constraints need finite bounds.')
            setattr(c, name, idx.astype(int))


    def _make_consistent_slacks_path(self):
        constraints = self.constraints
        dims = self.dims
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        nbx = dims.nbx
        nbu = dims.nbu
        nh = dims.nh
        ng = dims.ng
        nsbx = constraints.idxsbx.shape[0]
        if nsbx > nbx:
            raise ValueError(f'inconsistent dimension nsbx = {nsbx}. Is greater than nbx = {nbx}.')
        if any(constraints.idxsbx >= nbx):
            raise ValueError(f'idxsbx = {constraints.idxsbx} contains value >= nbx = {nbx}.')
        if is_empty(constraints.lsbx):
            constraints.lsbx = np.zeros((nsbx,))
        elif constraints.lsbx.shape[0] != nsbx:
            raise ValueError('inconsistent dimension nsbx, regarding idxsbx, lsbx.')
        if is_empty(constraints.usbx):
            constraints.usbx = np.zeros((nsbx,))
        elif constraints.usbx.shape[0] != nsbx:
            raise ValueError('inconsistent dimension nsbx, regarding idxsbx, usbx.')
        dims.nsbx = nsbx

        nsbu = constraints.idxsbu.shape[0]
        if nsbu > nbu:
            raise ValueError(f'inconsistent dimension nsbu = {nsbu}. Is greater than nbu = {nbu}.')
        if any(constraints.idxsbu >= nbu):
            raise ValueError(f'idxsbu = {constraints.idxsbu} contains value >= nbu = {nbu}.')
        if is_empty(constraints.lsbu):
            constraints.lsbu = np.zeros((nsbu,))
        elif constraints.lsbu.shape[0] != nsbu:
            raise ValueError('inconsistent dimension nsbu, regarding idxsbu, lsbu.')
        if is_empty(constraints.usbu):
            constraints.usbu = np.zeros((nsbu,))
        elif constraints.usbu.shape[0] != nsbu:
            raise ValueError('inconsistent dimension nsbu, regarding idxsbu, usbu.')
        dims.nsbu = nsbu

        nsh = constraints.idxsh.shape[0]
        if nsh > nh:
            raise ValueError(f'inconsistent dimension nsh = {nsh}. Is greater than nh = {nh}.')
        if any(constraints.idxsh >= nh):
            raise ValueError(f'idxsh = {constraints.idxsh} contains value >= nh = {nh}.')
        if is_empty(constraints.lsh):
            constraints.lsh = np.zeros((nsh,))
        elif constraints.lsh.shape[0] != nsh:
            raise ValueError('inconsistent dimension nsh, regarding idxsh, lsh.')
        if is_empty(constraints.ush):
            constraints.ush = np.zeros((nsh,))
        elif constraints.ush.shape[0] != nsh:
            raise ValueError('inconsistent dimension nsh, regarding idxsh, ush.')
        dims.nsh = nsh

        nsphi = constraints.idxsphi.shape[0]
        if nsphi > dims.nphi:
            raise ValueError(f'inconsistent dimension nsphi = {nsphi}. Is greater than nphi = {dims.nphi}.')
        if any(constraints.idxsphi >= dims.nphi):
            raise ValueError(f'idxsphi = {constraints.idxsphi} contains value >= nphi = {dims.nphi}.')
        if is_empty(constraints.lsphi):
            constraints.lsphi = np.zeros((nsphi,))
        elif constraints.lsphi.shape[0] != nsphi:
            raise ValueError('inconsistent dimension nsphi, regarding idxsphi, lsphi.')
        if is_empty(constraints.usphi):
            constraints.usphi = np.zeros((nsphi,))
        elif constraints.usphi.shape[0] != nsphi:
            raise ValueError('inconsistent dimension nsphi, regarding idxsphi, usphi.')
        dims.nsphi = nsphi

        nsg = constraints.idxsg.shape[0]
        if nsg > ng:
            raise ValueError(f'inconsistent dimension nsg = {nsg}. Is greater than ng = {ng}.')
        if any(constraints.idxsg >= ng):
            raise ValueError(f'idxsg = {constraints.idxsg} contains value >= ng = {ng}.')
        if is_empty(constraints.lsg):
            constraints.lsg = np.zeros((nsg,))
        elif constraints.lsg.shape[0] != nsg:
            raise ValueError('inconsistent dimension nsg, regarding idxsg, lsg.')
        if is_empty(constraints.usg):
            constraints.usg = np.zeros((nsg,))
        elif constraints.usg.shape[0] != nsg:
            raise ValueError('inconsistent dimension nsg, regarding idxsg, usg.')
        dims.nsg = nsg

        ns = nsbx + nsbu + nsh + nsg + nsphi
        self._make_consistent_slack_cost("", ns)
        dims.ns = ns



    def _make_consistent_slacks_rev_terminal(self):
        constraints = self.constraints
        dims = self.dims
        cost = self.cost

        ni_no_s = dims.nbx_e + dims.nh_e + dims.ng_e + dims.nphi_e # constraints that are not slack bounds

        # sanity checks
        if constraints.idxs_rev_e.shape[0] != ni_no_s:
            raise ValueError(f'inconsistent dimension idxs_rev_e = {constraints.idxs_rev_e.shape[0]}. Should be equal to ni_no_s = {ni_no_s}.')
        possible_vals = np.arange(-1, ni_no_s)
        if any([i not in possible_vals for i in constraints.idxs_rev_e]):
            raise ValueError(f'idxs_rev_e = {constraints.idxs_rev_e} contains value not in range -1:{ni_no_s-1}.')

        ns_e = ns_from_idxs_rev(constraints.idxs_rev_e)

        # slack bounds
        if is_empty(constraints.ls_e):
            constraints.ls_e = np.zeros((ns_e,))
        elif constraints.ls_e.shape[0] != ns_e:
            raise ValueError('inconsistent dimension ns_e, regarding idxs_rev_e, ls_e.')
        if is_empty(constraints.us_e):
            constraints.us_e = np.zeros((ns_e,))
        elif constraints.us_e.shape[0] != ns_e:
            raise ValueError('inconsistent dimension ns_e, regarding idxs_rev_e, us_e.')

        self._make_consistent_slack_cost("_e", ns_e)

        dims.ns_e = ns_e


    def _make_consistent_slacks_terminal(self):
        constraints = self.constraints
        dims = self.dims

        nbx_e = dims.nbx_e
        nh_e = dims.nh_e
        ng_e = dims.ng_e
        nsbx_e = constraints.idxsbx_e.shape[0]
        if nsbx_e > nbx_e:
            raise ValueError(f'inconsistent dimension nsbx_e = {nsbx_e}. Is greater than nbx_e = {nbx_e}.')
        if any(constraints.idxsbx_e >= nbx_e):
            raise ValueError(f'idxsbx_e = {constraints.idxsbx_e} contains value >= nbx_e = {nbx_e}.')
        if is_empty(constraints.lsbx_e):
            constraints.lsbx_e = np.zeros((nsbx_e,))
        elif constraints.lsbx_e.shape[0] != nsbx_e:
            raise ValueError('inconsistent dimension nsbx_e, regarding idxsbx_e, lsbx_e.')
        if is_empty(constraints.usbx_e):
            constraints.usbx_e = np.zeros((nsbx_e,))
        elif constraints.usbx_e.shape[0] != nsbx_e:
            raise ValueError('inconsistent dimension nsbx_e, regarding idxsbx_e, usbx_e.')
        dims.nsbx_e = nsbx_e

        nsh_e = constraints.idxsh_e.shape[0]
        if nsh_e > nh_e:
            raise ValueError(f'inconsistent dimension nsh_e = {nsh_e}. Is greater than nh_e = {nh_e}.')
        if any(constraints.idxsh_e >= nh_e):
            raise ValueError(f'idxsh_e = {constraints.idxsh_e} contains value >= nh_e = {nh_e}.')
        if is_empty(constraints.lsh_e):
            constraints.lsh_e = np.zeros((nsh_e,))
        elif constraints.lsh_e.shape[0] != nsh_e:
            raise ValueError('inconsistent dimension nsh_e, regarding idxsh_e, lsh_e.')
        if is_empty(constraints.ush_e):
            constraints.ush_e = np.zeros((nsh_e,))
        elif constraints.ush_e.shape[0] != nsh_e:
            raise ValueError('inconsistent dimension nsh_e, regarding idxsh_e, ush_e.')
        dims.nsh_e = nsh_e

        nsphi_e = constraints.idxsphi_e.shape[0]
        if nsphi_e > dims.nphi_e:
            raise ValueError(f'inconsistent dimension nsphi_e = {nsphi_e}. Is greater than nphi_e = {dims.nphi_e}.')
        if any(constraints.idxsphi_e >= dims.nphi_e):
            raise ValueError(f'idxsphi_e = {constraints.idxsphi_e} contains value >= nphi_e = {dims.nphi_e}.')
        if is_empty(constraints.lsphi_e):
            constraints.lsphi_e = np.zeros((nsphi_e,))
        elif constraints.lsphi_e.shape[0] != nsphi_e:
            raise ValueError('inconsistent dimension nsphi_e, regarding idxsphi_e, lsphi_e.')
        if is_empty(constraints.usphi_e):
            constraints.usphi_e = np.zeros((nsphi_e,))
        elif constraints.usphi_e.shape[0] != nsphi_e:
            raise ValueError('inconsistent dimension nsphi_e, regarding idxsphi_e, usphi_e.')
        dims.nsphi_e = nsphi_e

        nsg_e = constraints.idxsg_e.shape[0]
        if nsg_e > ng_e:
            raise ValueError(f'inconsistent dimension nsg_e = {nsg_e}. Is greater than ng_e = {ng_e}.')
        if any(constraints.idxsg_e >= ng_e):
            raise ValueError(f'idxsg_e = {constraints.idxsg_e} contains value >= ng_e = {ng_e}.')
        if is_empty(constraints.lsg_e):
            constraints.lsg_e = np.zeros((nsg_e,))
        elif constraints.lsg_e.shape[0] != nsg_e:
            raise ValueError('inconsistent dimension nsg_e, regarding idxsg_e, lsg_e.')
        if is_empty(constraints.usg_e):
            constraints.usg_e = np.zeros((nsg_e,))
        elif constraints.usg_e.shape[0] != nsg_e:
            raise ValueError('inconsistent dimension nsg_e, regarding idxsg_e, usg_e.')
        dims.nsg_e = nsg_e

        ns_e = nsbx_e + nsh_e + nsg_e + nsphi_e
        self._make_consistent_slack_cost("_e", ns_e)
        dims.ns_e = ns_e


    def _make_consistent_discretization(self):
        opts = self.solver_options
        if opts.N_horizon == 0:
            opts.shooting_nodes = np.array([0.])
            opts.time_steps = np.array([])
            return

        if not isinstance(opts.tf, (float, int)):
            raise TypeError(f'Time horizon tf should be float provided, got tf = {opts.tf}.')

        if is_empty(opts.time_steps) and is_empty(opts.shooting_nodes):
            # uniform discretization
            opts.time_steps = opts.tf / opts.N_horizon * np.ones((opts.N_horizon,))
            opts.shooting_nodes = np.concatenate((np.array([0.]), np.cumsum(opts.time_steps)))

        elif not is_empty(opts.time_steps):
            # compute shooting nodes from time_steps for convenience
            opts.shooting_nodes = np.concatenate((np.array([0.]), np.cumsum(opts.time_steps)))

        elif not is_empty(opts.shooting_nodes):
            if np.shape(opts.shooting_nodes)[0] != opts.N_horizon+1:
                raise ValueError('inconsistent dimension N, regarding shooting_nodes.')

            time_steps = opts.shooting_nodes[1:] - opts.shooting_nodes[0:-1]
            # identify constant time_steps: due to numerical reasons the content of time_steps might vary a bit
            avg_time_steps = np.average(time_steps)
            # criterion for constant time step detection: the min/max difference in values normalized by the average
            check_const_time_step = (np.max(time_steps)-np.min(time_steps)) / avg_time_steps
            # if the criterion is small, we have a constant time_step
            if check_const_time_step < 1e-9:
                time_steps[:] = avg_time_steps  # if we have a constant time_step: apply the average time_step

            opts.time_steps = time_steps

        tf = np.sum(opts.time_steps)
        if (tf - opts.tf) / tf > 1e-13:
            raise ValueError(f'Inconsistent discretization: {opts.tf}'
                f' = tf != sum(opts.time_steps) = {tf}.')


    def _make_consistent_simulation(self):
        opts = self.solver_options
        if opts.N_horizon == 0:
            return

        # set integrator time automatically
        opts.Tsim = opts.time_steps[0]

        if self.code_gen_options.sens_forw_p and opts.integrator_type not in {'ERK', 'IRK'}:
            raise ValueError("Option sens_forw_p=True is currently only supported for integrator_type={'ERK','IRK'}.")

        # num_steps
        if isinstance(opts.sim_method_num_steps, np.ndarray) and opts.sim_method_num_steps.size == 1:
            opts.sim_method_num_steps = opts.sim_method_num_steps.item()

        if isinstance(opts.sim_method_num_steps, (int, float)) and opts.sim_method_num_steps % 1 == 0:
            opts.sim_method_num_steps = opts.sim_method_num_steps * np.ones((opts.N_horizon,), dtype=np.int64)
        elif isinstance(opts.sim_method_num_steps, np.ndarray) and opts.sim_method_num_steps.size == opts.N_horizon \
            and np.all(np.equal(np.mod(opts.sim_method_num_steps, 1), 0)):
            opts.sim_method_num_steps = np.reshape(opts.sim_method_num_steps, (opts.N_horizon,)).astype(np.int64)
        else:
            raise TypeError(f"Wrong value for sim_method_num_steps. Should be either int or array of ints of shape (N,). Got:\n{opts.sim_method_num_steps}")

        # num_stages
        if isinstance(opts.sim_method_num_stages, np.ndarray) and opts.sim_method_num_stages.size == 1:
            opts.sim_method_num_stages = opts.sim_method_num_stages.item()

        if isinstance(opts.sim_method_num_stages, (int, float)) and opts.sim_method_num_stages % 1 == 0:
            opts.sim_method_num_stages = opts.sim_method_num_stages * np.ones((opts.N_horizon,), dtype=np.int64)
        elif isinstance(opts.sim_method_num_stages, np.ndarray) and opts.sim_method_num_stages.size == opts.N_horizon \
            and np.all(np.equal(np.mod(opts.sim_method_num_stages, 1), 0)):
            opts.sim_method_num_stages = np.reshape(opts.sim_method_num_stages, (opts.N_horizon,)).astype(np.int64)
        else:
            raise ValueError(f"Wrong value for sim_method_num_stages. Should be either int or array of ints of shape (N,). Got:\n{opts.sim_method_num_stages}")

        # jac_reuse
        if isinstance(opts.sim_method_jac_reuse, np.ndarray) and opts.sim_method_jac_reuse.size == 1:
            opts.sim_method_jac_reuse = opts.sim_method_jac_reuse.item()

        if isinstance(opts.sim_method_jac_reuse, (int, float)) and opts.sim_method_jac_reuse % 1 == 0:
            opts.sim_method_jac_reuse = opts.sim_method_jac_reuse * np.ones((opts.N_horizon,), dtype=np.int64)
        elif isinstance(opts.sim_method_jac_reuse, np.ndarray) and opts.sim_method_jac_reuse.size == opts.N_horizon \
            and np.all(np.equal(np.mod(opts.sim_method_jac_reuse, 1), 0)):
            opts.sim_method_jac_reuse = np.reshape(opts.sim_method_jac_reuse, (opts.N_horizon,)).astype(np.int64)
        else:
            raise ValueError(f"Wrong value for sim_method_jac_reuse. Should be either int or array of ints of shape (N,). Got:\n{opts.sim_method_jac_reuse}")

        # exploit_singly_implicit
        if isinstance(opts.sim_method_exploit_singly_implicit, np.ndarray) and opts.sim_method_exploit_singly_implicit.size == 1:
            opts.sim_method_exploit_singly_implicit = opts.sim_method_exploit_singly_implicit.item()

        if isinstance(opts.sim_method_exploit_singly_implicit, bool) and opts.sim_method_exploit_singly_implicit:
            opts.sim_method_exploit_singly_implicit = opts.sim_method_exploit_singly_implicit * np.ones((opts.N_horizon,), dtype=np.bool)
        elif isinstance(opts.sim_method_exploit_singly_implicit, np.ndarray) and opts.sim_method_exploit_singly_implicit.size == opts.N_horizon:
            opts.sim_method_exploit_singly_implicit = np.reshape(opts.sim_method_exploit_singly_implicit, (opts.N_horizon,)).astype(np.bool)
        else:
            raise ValueError(f"Wrong value for sim_method_exploit_singly_implicit. Should be either bool or array of bool of shape (N,). Got:\n{opts.sim_method_exploit_singly_implicit}")

        # check expression for the specified integrator type
        if opts.integrator_type == 'ERK':
            assert not is_empty(self.model.f_expl_expr), "For the ERK integrator, AcadosModel.f_expl_expr should be provided."
        elif opts.integrator_type in {'IRK', 'LIFTED_IRK', 'GNSF', 'GNSF_WITH_DISCRETE'}:
            assert not is_empty(self.model.f_impl_expr), f"For the {opts.integrator_type} integrator, AcadosModel.f_impl_expr should be provided."
        elif opts.integrator_type == 'DISCRETE':
            assert not is_empty(self.model.disc_dyn_expr), "For the DISCRETE integrator, AcadosModel.disc_dyn_expr should be provided."


    def reformulate_with_erk_with_cost(self):
        model = self.model
        cost = self.cost

        if model.cost_expr_ext_cost != model.cost_expr_ext_cost_0:
            raise NotImplementedError(
                'Cost integration with ERK_WITH_COST requires the initial cost '
                'to coincide with the path cost: model.cost_expr_ext_cost_0 must '
                'equal model.cost_expr_ext_cost.')

        # reformulate with cost_dynamics
        model.f_expl_expr_with_cost = ca.vertcat(model.f_expl_expr, model.cost_expr_ext_cost)
        # remove EXTERNAL cost formulation and reformulate with LLS
        model.cost_expr_ext_cost = []
        model.cost_expr_ext_cost_0 = []
        cost.cost_type = 'LINEAR_LS'
        cost.Vu = np.zeros((0, 0))
        cost.Vx = np.zeros((0, 0))
        cost.Vz = np.zeros((0, 0))
        cost.W = np.zeros((0, 0))
        cost.yref = np.zeros((0, ))

        cost.cost_type_0 = 'LINEAR_LS'
        cost.Vu_0 = np.zeros((0, 0))
        cost.Vx_0 = np.zeros((0, 0))
        cost.Vz_0 = np.zeros((0, 0))
        cost.W_0 = np.zeros((0, 0))
        cost.yref_0 = np.zeros((0, ))


    def _make_consistent_cost_integration(self):
        opts = self.solver_options
        cost = self.cost

        supports_cost_integration_irk = lambda type : type in ['NONLINEAR_LS', 'CONVEX_OVER_NONLINEAR']
        if opts.integrator_type == 'IRK':
            if any([not supports_cost_integration_irk(cost) for cost in [cost.cost_type_0, cost.cost_type]]):
                raise ValueError(f'cost_discretization == INTEGRATOR with IRK only works with cost in ["NONLINEAR_LS", "CONVEX_OVER_NONLINEAR"] costs, got cost_type_0 {cost.cost_type_0}, cost_type {cost.cost_type}.')
            if opts.collocation_type in ("SDIRK", "DIRK", "ESDIRK"):
                raise ValueError(f'cost_discretization == INTEGRATOR with IRK only works with GAUSS_RADAU_IIA or GAUSS_LEGENDRE RK families.')
        elif opts.integrator_type == 'ERK':
            if any(cost_type != 'EXTERNAL' for cost_type in [cost.cost_type_0, cost.cost_type]):
                raise ValueError(f'cost_discretization INTEGRATOR with ERK only works with EXTERNAL cost, got cost_type_0 {cost.cost_type_0}, cost_type {cost.cost_type}.')
            print('Cost integration for ERK with EXTERNAL cost is implemented via integrator_type `ERK_WITH_COST`, reformulating automatically.')
            self.solver_options.integrator_type = 'ERK_WITH_COST'
            self.reformulate_with_erk_with_cost()
        elif opts.integrator_type == 'ERK_WITH_COST':
            # already formulated, as done in reformulate_with_erk_with_cost
            if cost.cost_type_0 != 'LINEAR_LS' or cost.cost_type != 'LINEAR_LS':
                raise ValueError(f'integrator_type ERK_WITH_COST requires cost_type_0 and cost_type to be LINEAR_LS with ny = 0, got cost_type_0 {cost.cost_type_0}, cost_type {cost.cost_type}.')
            if len(cost.yref_0) != 0 or len(cost.yref) != 0:
                raise ValueError(f'integrator_type ERK_WITH_COST requires cost_type_0 and cost_type to be LINEAR_LS with ny = 0, got non-empty yref or yref_0.')
            if opts.hessian_approx != "EXACT":
                raise ValueError("integrator_type ERK_WITH_COST only works with hessian_approx == 'EXACT'")
        else:
            raise ValueError(f'integrator_type {opts.integrator_type} does not support cost_discretization == INTEGRATOR.')

        if opts.nlp_solver_type == "SQP_WITH_FEASIBLE_QP":
            raise ValueError('cost_discretization == INTEGRATOR is not compatible with SQP_WITH_FEASIBLE_QP yet.')

    def make_consistent(self, mocp_info: Optional[dict]=None, verbose: bool=True) -> None:
        """
        Detect dimensions, perform sanity checks
        """
        dims = self.dims
        cost = self.cost
        constraints = self.constraints
        model = self.model
        opts = self.solver_options

        model.make_consistent(dims, mixed_dynamics=self.solver_options.integrator_type in {"IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"})

        model._ensure_semi_explicit_if_needed(opts.integrator_type, opts.collocation_type, dims.nx)

        if opts.N_horizon is None and dims.N is None:
            raise ValueError('N_horizon not provided.')
        elif opts.N_horizon is None and dims.N is not None:
            opts.N_horizon = dims.N
            print("field AcadosOcpDims.N has been migrated to AcadosOcpOptions.N_horizon. setting AcadosOcpOptions.N_horizon = N. For future comppatibility, please use AcadosOcpOptions.N_horizon directly.")
        elif opts.N_horizon is not None and dims.N is not None and opts.N_horizon != dims.N:
            raise ValueError(f'Inconsistent dimension N, regarding N = {dims.N}, N_horizon = {opts.N_horizon}.')
        else:
            dims.N = opts.N_horizon

        # check if nx != nx_next
        if dims.nx != dims.nx_next:
            if ((mocp_info is None and opts.N_horizon > 1)
                or (mocp_info is not None and mocp_info['N_list'][mocp_info['phase_idx']] > 1)):
                raise ValueError('nx_next should be equal to nx if more than one stage is used.')

        # parameters
        if self.parameter_values.shape[0] != dims.np:
            raise ValueError('inconsistent dimension np, regarding model.p and parameter_values.' + \
                f'\nGot np = {dims.np}, self.parameter_values.shape = {self.parameter_values.shape[0]}\n')

        # p_global_values
        if self.p_global_values.shape[0] != dims.np_global:
            raise ValueError('inconsistent dimension np_global, regarding model.p_global and p_global_values.' + \
                f'\nGot np_global = {dims.np_global}, self.p_global_values.shape = {self.p_global_values.shape[0]}\n')

        ## cost
        self._make_consistent_cost_initial(verbose)
        self._make_consistent_cost_path(verbose)
        self._make_consistent_cost_terminal(verbose)

        # GN check
        if verbose:
            gn_warning_0 = (opts.N_horizon > 0 and cost.cost_type_0 == 'EXTERNAL' and opts.hessian_approx == 'GAUSS_NEWTON' and opts.ext_cost_num_hess == 0 and is_empty(model.cost_expr_ext_cost_custom_hess_0))
            gn_warning_path = (opts.N_horizon > 0 and cost.cost_type == 'EXTERNAL' and opts.hessian_approx == 'GAUSS_NEWTON' and opts.ext_cost_num_hess == 0 and is_empty(model.cost_expr_ext_cost_custom_hess))
            gn_warning_terminal = (cost.cost_type_e == 'EXTERNAL' and opts.hessian_approx == 'GAUSS_NEWTON' and opts.ext_cost_num_hess == 0 and is_empty(model.cost_expr_ext_cost_custom_hess_e))
            if any([gn_warning_0, gn_warning_path, gn_warning_terminal]):
                external_cost_types = []
                if gn_warning_0:
                    external_cost_types.append('cost_type_0')
                if gn_warning_path:
                    external_cost_types.append('cost_type')
                if gn_warning_terminal:
                    external_cost_types.append('cost_type_e')
                warnings.warn("\nGauss-Newton Hessian approximation with EXTERNAL cost type not well defined!\n"
                f"Got cost_type EXTERNAL for {', '.join(external_cost_types)}, hessian_approx: 'GAUSS_NEWTON'.\n"
                "With this setting, acados will proceed computing the exact Hessian for the cost term and no Hessian contribution from constraints and dynamics.\n"
                "If the external cost is a linear least squares cost, this coincides with the Gauss-Newton Hessian.\n"
                "Note: There is also the option to use the external cost module with a numerical Hessian approximation (see `ext_cost_num_hess`).\n"
                "OR the option to provide a symbolic custom Hessian approximation (see `cost_expr_ext_cost_custom_hess`).\n\n")

        # cost integration
        if opts.N_horizon > 0 and opts.cost_discretization == 'INTEGRATOR':
            self._make_consistent_cost_integration()

        ## constraints
        if opts.qp_solver == 'PARTIAL_CONDENSING_QPDUNES':
            self.remove_x0_elimination()

        self._make_consistent_constraints_initial()
        self._make_consistent_constraints_path()
        self._make_consistent_constraints_terminal()

        # if idxs_rev formulation is used at initial or path, no idxs* should be defined
        if not is_empty(constraints.idxs_rev_0) or not is_empty(constraints.idxs_rev):
            for idxs_name in ['idxsbx', 'idxsbu', 'idxsg', 'idxsh_0', 'idxsh', 'idxsphi_0', 'idxsphi']:
                idxs_val = getattr(constraints, idxs_name)
                if not is_empty(idxs_val):
                    raise ValueError(f"Mixing idxs_rev and idxs_* formulations for initial and intermediate nodes is not supported. Found non empty idxs_rev or idxs_rev_0 and non empty {idxs_name}")

        if any([not is_empty(idxs_rev) for idxs_rev in [constraints.idxs_rev_0, constraints.idxs_rev, constraints.idxs_rev_e]]):
            if not "HPIPM" in opts.qp_solver:
                raise ValueError(f"idxs_rev formulation is only supported with HPIPM QP solvers yet, got {opts.qp_solver}.")
            if opts.nlp_solver_type == "SQP_WITH_FEASIBLE_QP":
                raise ValueError("idxs_rev formulation is not compatible with SQP_WITH_FEASIBLE_QP yet.")

        if is_empty(constraints.idxs_rev):
            self._make_consistent_slacks_path()
        else:
            self._make_consistent_slacks_rev_path()

        if is_empty(constraints.idxs_rev_0):
            self._make_consistent_slacks_initial()
        else:
            self._make_consistent_slacks_rev_initial()

        if is_empty(constraints.idxs_rev_e):
            self._make_consistent_slacks_terminal()
        else:
            self._make_consistent_slacks_rev_terminal()

        # check for ACADOS_INFTY
        if opts.qp_solver not in ["PARTIAL_CONDENSING_HPIPM", "FULL_CONDENSING_HPIPM", "FULL_CONDENSING_DAQP", "PARTIAL_CONDENSING_OSQP", "PARTIAL_CONDENSING_CLARABEL", "FULL_CONDENSING_QPOASES", "PARTIAL_CONDENSING_DAQP"]:
            # loop over all bound vectors
            if opts.N_horizon > 0:
                fields_to_check = ['lbx_0', 'ubx_0', 'lbx', 'ubx', 'lbx_e', 'ubx_e', 'lg', 'ug', 'lg_e', 'ug_e', 'lh', 'uh', 'lh_e', 'uh_e', 'lbu', 'ubu', 'lphi', 'uphi', 'lphi_e', 'uphi_e']
            else:
                fields_to_check = ['lbx_0', 'ubx_0', 'lbx_e', 'ubx_e', 'lg_e', 'ug_e', 'lh_e', 'uh_e', 'lphi_e', 'uphi_e']
            for field in fields_to_check:
                bound = getattr(constraints, field)
                if any(bound >= ACADOS_INFTY) or any(bound <= -ACADOS_INFTY):
                    raise ValueError(f"Field {field} contains values outside the interval (-ACADOS_INFTY, ACADOS_INFTY) with ACADOS_INFTY = {ACADOS_INFTY:.2e}. One-sided constraints are not supported by the chosen QP solver {opts.qp_solver}.")

        self._make_consistent_discretization()

        # cost scaling
        if opts.cost_scaling is None:
            opts.cost_scaling = np.append(opts.time_steps, 1.0)
        if opts.cost_scaling.shape[0] != opts.N_horizon + 1:
            raise ValueError(f'cost_scaling should be of length N+1 = {opts.N_horizon+1}, got {opts.cost_scaling.shape[0]}.')

        self._make_consistent_simulation()

        # fixed hessian
        if opts.fixed_hess:
            if opts.hessian_approx == 'EXACT':
                raise ValueError('fixed_hess is not compatible with hessian_approx == EXACT.')
            if cost.cost_type != "LINEAR_LS" and opts.N_horizon > 0:
                raise ValueError('fixed_hess is only compatible LINEAR_LS cost_type.')
            if cost.cost_type_0 != "LINEAR_LS" and opts.N_horizon > 0:
                raise ValueError('fixed_hess is only compatible LINEAR_LS cost_type_0.')
            if cost.cost_type_e != "LINEAR_LS":
                raise ValueError('fixed_hess is only compatible LINEAR_LS cost_type_e.')

        # condensing options
        if opts.qp_solver_cond_N is None:
            opts.qp_solver_cond_N = opts.N_horizon
        if opts.qp_solver_cond_N > opts.N_horizon:
            raise ValueError("qp_solver_cond_N > N_horizon is not supported.")

        self._make_consistent_binaries()

        if opts.qp_solver_cond_block_size is not None:
            if sum(opts.qp_solver_cond_block_size) != opts.N_horizon:
                raise ValueError(f'sum(qp_solver_cond_block_size) = {sum(opts.qp_solver_cond_block_size)} != N = {opts.N_horizon}.')
            if len(opts.qp_solver_cond_block_size) != opts.qp_solver_cond_N+1:
                raise ValueError(f'qp_solver_cond_block_size = {opts.qp_solver_cond_block_size} should have length qp_solver_cond_N+1 = {opts.qp_solver_cond_N+1}.')

        # solution sensitivities
        if opts.N_horizon > 0:
            bgp_type_constraint_pairs = [
                ("path", model.con_phi_expr), ("initial", model.con_phi_expr_0), ("terminal", model.con_phi_expr_e),
                ("path", model.con_r_expr), ("initial", model.con_r_expr_0), ("terminal", model.con_r_expr_e)
            ]
            cost_types_to_check = [cost.cost_type, cost.cost_type_0, cost.cost_type_e]
            suffix = f", got cost_types {cost.cost_type_0, cost.cost_type, cost.cost_type_e}."
        else:
            bgp_type_constraint_pairs = [
                ("terminal", model.con_phi_expr_e), ("terminal", model.con_r_expr_e)
            ]
            cost_types_to_check = [cost.cost_type_e]
            suffix = f", got cost_type_e {cost.cost_type_e}."

        if self.code_gen_options.with_solution_sens_wrt_params_forw or self.code_gen_options.with_solution_sens_wrt_params_adj:
            if dims.np_global == 0:
                raise ValueError('with_solution_sens_wrt_params is only compatible if global parameters `p_global` are provided. Sensitivities wrt parameters have been refactored to use p_global instead of p in https://github.com/acados/acados/pull/1316. Got empty p_global.')
            if any([cost_type not in ["EXTERNAL", "LINEAR_LS"] for cost_type in cost_types_to_check]):
                raise ValueError('with_solution_sens_wrt_params is only compatible with EXTERNAL and LINEAR_LS cost_type' + suffix)
            if opts.N_horizon > 0 and opts.integrator_type != "DISCRETE":
                raise NotImplementedError('with_solution_sens_wrt_params is only compatible with DISCRETE dynamics.')
            for horizon_type, constraint in bgp_type_constraint_pairs:
                if constraint is not None and any(ca.which_depends(constraint, model.p_global)):
                    raise NotImplementedError(f"with_solution_sens_wrt_params is not supported for BGP constraints that depend on p_global. Got dependency on p_global for {horizon_type} constraint.")
            if opts.qp_solver not in ['FULL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_DAQP']:
                raise NotImplementedError("Parametric sensitivities are only available with HPIPM or PARTIAL_CONDENSING_DAQP as QP solver.")

        if self.code_gen_options.with_value_sens_wrt_params:
            if dims.np_global == 0:
                raise ValueError('with_value_sens_wrt_params is only compatible if global parameters `p_global` are provided. Sensitivities wrt parameters have been refactored to use p_global instead of p in https://github.com/acados/acados/pull/1316. Got empty p_global.')
            if any([cost_type not in ["EXTERNAL", "LINEAR_LS"] for cost_type in cost_types_to_check]):
                raise ValueError('with_value_sens_wrt_params is only compatible with EXTERNAL cost_type' + suffix)
            if opts.N_horizon > 0 and opts.integrator_type != "DISCRETE":
                raise NotImplementedError('with_value_sens_wrt_params is only compatible with DISCRETE dynamics.')
            for horizon_type, constraint in bgp_type_constraint_pairs:
                if constraint is not None and any(ca.which_depends(constraint, model.p_global)):
                    raise NotImplementedError(f"with_value_sens_wrt_params is not supported for BGP constraints that depend on p_global. Got dependency on p_global for {horizon_type} constraint.")

        if opts.tau_min > 0 and "HPIPM" not in opts.qp_solver and opts.qp_solver != 'PARTIAL_CONDENSING_DAQP':
            raise ValueError('tau_min > 0 is only compatible with HPIPM and PARTIAL_CONDENSING_DAQP.')

        if opts.nlp_solver_type == "DDP":
            if opts.N_horizon == 0:
                raise ValueError("DDP solver only supported for N_horizon > 0.")
            if opts.qp_solver != "PARTIAL_CONDENSING_HPIPM" or opts.qp_solver_cond_N != opts.N_horizon:
                raise ValueError(f'DDP solver only supported for PARTIAL_CONDENSING_HPIPM with qp_solver_cond_N == N, got qp solver {opts.qp_solver} and qp_solver_cond_N {opts.qp_solver_cond_N}, N {opts.N_horizon}.')
            if any([dims.nbu, dims.nbx, dims.ng, dims.nh, dims.nphi]):
                raise ValueError(f'DDP only supports initial state constraints, got path constraints. Dimensions: dims.nbu = {dims.nbu}, dims.nbx = {dims.nbx}, dims.ng = {dims.ng}, dims.nh = {dims.nh}, dims.nphi = {dims.nphi}')
            if any([dims.ng_e, dims.nphi_e, dims.nh_e]):
                raise ValueError('DDP only supports initial state constraints, got terminal constraints.')

        if opts.qpscaling_scale_constraints != "NO_CONSTRAINT_SCALING" or opts.qpscaling_scale_objective != "NO_OBJECTIVE_SCALING":
            if opts.nlp_solver_type == "SQP_RTI":
                raise NotImplementedError('qpscaling_scale_constraints and qpscaling_scale_objective not supported for SQP_RTI solver.')

        if opts.nlp_qp_tol_strategy == "ADAPTIVE_QPSCALING":
            if opts.qpscaling_scale_constraints == "NO_CONSTRAINT_SCALING" and opts.qpscaling_scale_objective == "NO_OBJECTIVE_SCALING":
                raise NotImplementedError('ADAPTIVE_QPSCALING only makes sense if QP scaling is used.')

        if opts.regularize_method == "PROJECT_REDUC_HESS":
            if opts.qp_solver_ric_alg != 0:
                opts.qp_solver_ric_alg = 0
                warnings.warn("For regularize_method PROJECT_REDUC_HESS, qp_solver_ric_alg should be 0, option was changed automatically.")
            if opts.qp_solver_cond_ric_alg != 0:
                opts.qp_solver_cond_ric_alg = 0
                warnings.warn("For regularize_method PROJECT_REDUC_HESS, qp_solver_cond_ric_alg should be 0, option was changed automatically.")

        if opts.with_simplex_feas_detect and opts.qp_solver != "FULL_CONDENSING_HPIPM":
            raise ValueError("with_simplex_feas_detect is only supported for FULL_CONDENSING_HPIPM.")

        # QP solver defaults: the active-set solver DAQP needs more iterations than interior-point solvers and gains from warm starts
        active_set = ('DAQP' in opts.qp_solver) or 'QPOASES' in opts.qp_solver
        first_order = opts.qp_solver == 'PARTIAL_CONDENSING_OSQP'
        if opts.qp_solver_iter_max is None:
            opts.qp_solver_iter_max = 2000 if active_set or first_order else 50
        if opts.qp_solver_warm_start is None:
            opts.qp_solver_warm_start = 1 if active_set else 0

        # Set default parameters for globalization
        ddp_with_merit_or_funnel = opts.globalization == 'FUNNEL_L1PEN_LINESEARCH' or (opts.nlp_solver_type == "DDP" and opts.globalization == 'MERIT_BACKTRACKING')
        if opts.globalization_alpha_min is None:
            if ddp_with_merit_or_funnel:
                opts.globalization_alpha_min = 1e-17
            else:
                opts.globalization_alpha_min = 0.05

        if opts.globalization_eps_sufficient_descent is None:
            if ddp_with_merit_or_funnel:
                opts.globalization_eps_sufficient_descent = 1e-6
            else:
                opts.globalization_eps_sufficient_descent = 1e-4

        if opts.eval_residual_at_max_iter is None:
            if ddp_with_merit_or_funnel:
                opts.eval_residual_at_max_iter = True
            else:
                opts.eval_residual_at_max_iter = False

        if opts.globalization_full_step_dual is None:
            if ddp_with_merit_or_funnel:
                opts.globalization_full_step_dual = 1
            else:
                opts.globalization_full_step_dual = 0

        # AS-RTI
        if opts.as_rti_level in [1, 2] and any([cost_type.endswith("LINEAR_LS") for cost_type in cost_types_to_check]):
            raise NotImplementedError('as_rti_level in [1, 2] not supported for LINEAR_LS and NONLINEAR_LS cost type.')

        # sanity check for Funnel globalization and SQP
        if opts.globalization == 'FUNNEL_L1PEN_LINESEARCH' and opts.nlp_solver_type not in ['SQP', 'SQP_WITH_FEASIBLE_QP']:
            raise NotImplementedError('FUNNEL_L1PEN_LINESEARCH only supports SQP.')

        # RTI checks
        if opts.nlp_solver_type == "SQP_RTI":
            if opts.nlp_qp_tol_strategy != "FIXED_QP_TOL":
                raise NotImplementedError('SQP_RTI only supports FIXED_QP_TOL nlp_qp_tol_strategy.')

        # termination
        if opts.nlp_solver_tol_min_step_norm is None:
            if ddp_with_merit_or_funnel:
                opts.nlp_solver_tol_min_step_norm = 1e-12
            else:
                opts.nlp_solver_tol_min_step_norm = 0.0

        # zoRO
        if self.zoro_description is not None:
            if opts.N_horizon == 0:
                raise ValueError('zoRO only supported for N_horizon > 0.')
            self.zoro_description.make_consistent(dims, self.code_gen_options)

        # nlp_solver_warm_start_first_qp_from_nlp
        if opts.nlp_solver_warm_start_first_qp_from_nlp and (opts.qp_solver != "PARTIAL_CONDENSING_HPIPM" or opts.qp_solver_cond_N != opts.N_horizon):
            raise NotImplementedError('nlp_solver_warm_start_first_qp_from_nlp only supported for PARTIAL_CONDENSING_HPIPM with qp_solver_cond_N == N.')

        # oscillation detection
        if opts.with_oscillation_detection and opts.nlp_solver_type == "SQP_RTI":
            raise NotImplementedError('with_oscillation_detection is not supported for SQP_RTI, only for SQP, SQP_WITH_FEASIBLE_QP and DDP.')

        # force full step
        if opts.force_full_step and opts.nlp_solver_type in ["DDP", "SQP_RTI"]:
            raise NotImplementedError(f'force_full_step is not supported for {opts.nlp_solver_type} solver, only for SQP and SQP_WITH_FEASIBLE_QP.')

        # Anderson acceleration
        if opts.with_anderson_acceleration:
            if opts.nlp_solver_type == "DDP":
                raise NotImplementedError('Anderson acceleration not supported for DDP solver.')
            if opts.globalization != "FIXED_STEP":
                raise NotImplementedError('Anderson acceleration only supported for FIXED_STEP globalization for now.')

        # Simulink options
        if not is_none_or_empty_list(self.simulink_opts):
            self.simulink_opts.make_consistent(self.solver_options, 'OCP')

        # check terminal stage
        for field in ('cost_expr_ext_cost_e', 'cost_expr_ext_cost_custom_hess_e',
                      'cost_y_expr_e', 'cost_psi_expr_e', 'cost_conl_custom_outer_hess_e',
                      'con_h_expr_e', 'con_phi_expr_e', 'con_r_expr_e',):
            val = getattr(model, field)
            if not is_empty(val) and (ca.depends_on(val, model.u) or ca.depends_on(val, model.z)):
                raise ValueError(f'{field} can not depend on u or z.')

        if self.name is None:
            self.name = f"ocp_{model.name}_{self._get_id()}"

        self.code_gen_options.generate_hess = self.solver_options.hessian_approx == 'EXACT'
        self.code_gen_options.make_consistent(id = self.name)


    def _get_id(self) -> str:
        """
        Returns a hash of the OCP object to be used as a unique identifier.
        """
        fields_used_for_hash = ['dims', 'cost', 'constraints', 'model', 'solver_options', 'zoro_description', 'simulink_opts']
        hash = hashlib.md5("".join([hash_class_instance(getattr(self, f)) for f in fields_used_for_hash]).encode('utf-8')).hexdigest()
        return hash[:8]


    def _get_external_function_header_templates(self, ) -> list:
        dims = self.dims
        template_list = []

        # dynamics
        if self.solver_options.N_horizon > 0:
            model_dir = os.path.join(self.code_gen_options.code_export_directory, f'{self.model.name}_model')
            template_list.append(('model.in.h', f'{self.model.name}_model.h', model_dir))
        # constraints
        if any(np.array([dims.nh, dims.nh_e, dims.nh_0, dims.nphi, dims.nphi_e, dims.nphi_0]) > 0):
            constraints_dir = os.path.join(self.code_gen_options.code_export_directory, f'{self.model.name}_constraints')
            template_list.append(('constraints.in.h', f'{self.model.name}_constraints.h', constraints_dir))
        # cost
        if any(self.model.has_slack_cost_expr.values()) or any([self.cost.cost_type != 'LINEAR_LS', self.cost.cost_type_0 != 'LINEAR_LS', self.cost.cost_type_e != 'LINEAR_LS']):
            cost_dir = os.path.join(self.code_gen_options.code_export_directory, f'{self.model.name}_cost')
            template_list.append(('cost.in.h', f'{self.model.name}_cost.h', cost_dir))

        return template_list


    def _get_ros_template_list(self) -> list:
        template_list = []
        acados_template_path = os.path.dirname(os.path.abspath(__file__))
        ros_template_glob = os.path.join(acados_template_path, 'ros2_templates', '**', '*')

        # --- Interface Package ---
        ros_interface_dir = os.path.join('ocp_interface_templates')
        interface_dir = os.path.join(self.ros_opts.generated_code_dir, f'{self.ros_opts.package_name}_interface')
        template_file = os.path.join(ros_interface_dir, 'README.in.md')
        template_list.append((template_file, 'README.md', interface_dir, ros_template_glob))
        template_file = os.path.join(ros_interface_dir, 'CMakeLists.in.txt')
        template_list.append((template_file, 'CMakeLists.txt', interface_dir, ros_template_glob))
        template_file = os.path.join(ros_interface_dir, 'package.in.xml')
        template_list.append((template_file, 'package.xml', interface_dir, ros_template_glob))

        # Messages
        msg_dir = os.path.join(interface_dir, 'msg')
        template_file = os.path.join(ros_interface_dir, 'State.in.msg')
        template_list.append((template_file, 'State.msg', msg_dir, ros_template_glob))
        template_file = os.path.join(ros_interface_dir, 'Control.in.msg')
        template_list.append((template_file, 'Control.msg', msg_dir, ros_template_glob))
        if self.dims.ny > 0 or self.dims.ny_0 > 0 or self.dims.ny_e > 0:
            template_file = os.path.join(ros_interface_dir, 'References.in.msg')
            template_list.append((template_file, 'References.msg', msg_dir, ros_template_glob))
        if self.ros_opts.publish_control_sequence:
            template_file = os.path.join(ros_interface_dir, 'ControlSequence.in.msg')
            template_list.append((template_file, 'ControlSequence.msg', msg_dir, ros_template_glob))
        if self.dims.np > 0:
            template_file = os.path.join(ros_interface_dir, 'Parameters.in.msg')
            template_list.append((template_file, 'Parameters.msg', msg_dir, ros_template_glob))

        # --- Solver Package ---
        ros_pkg_dir = os.path.join('ocp_node_templates')
        package_dir = os.path.join(self.ros_opts.generated_code_dir, self.ros_opts.package_name)
        template_file = os.path.join(ros_pkg_dir, 'README.in.md')
        template_list.append((template_file, 'README.md', package_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'CMakeLists.in.txt')
        template_list.append((template_file, 'CMakeLists.txt', package_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'package.in.xml')
        template_list.append((template_file, 'package.xml', package_dir, ros_template_glob))

        # Header
        include_dir = os.path.join(package_dir, 'include', self.ros_opts.package_name)
        template_file = os.path.join(ros_pkg_dir, 'config.in.hpp')
        template_list.append((template_file, 'config.hpp', include_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'utils.in.hpp')
        template_list.append((template_file, 'utils.hpp', include_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'node.in.h')
        template_list.append((template_file, 'node.h', include_dir, ros_template_glob))

        # Source
        src_dir = os.path.join(package_dir, 'src')
        template_file = os.path.join(ros_pkg_dir, 'node.in.cpp')
        template_list.append((template_file, 'node.cpp', src_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'main.in.cpp')
        template_list.append((template_file, 'main.cpp', src_dir, ros_template_glob))

        # Hooks
        hooks_dir = os.path.join(package_dir, 'env-hooks')
        template_file = os.path.join(ros_pkg_dir, 'export_acados_path.sh.in')
        # Note: still a ".in" file, because it needs to be rendered by colcon
        template_list.append((template_file, 'export_acados_path.sh.in', hooks_dir, ros_template_glob))

        # Test
        test_dir = os.path.join(package_dir, 'test')
        template_file = os.path.join(ros_pkg_dir, 'test.launch.in.py')
        template_list.append((template_file, f'test_{self.ros_opts.package_name}.launch.py', test_dir, ros_template_glob))
        template_file = os.path.join(ros_pkg_dir, 'test.in.cpp')
        template_list.append((template_file, f'test_{self.ros_opts.package_name}.cpp', test_dir, ros_template_glob))
        return template_list


    def __get_template_list(self, cmake_builder=None) -> list:
        """
        returns a list of tuples in the form:
        (input_filename, output_filname)
        or
        (input_filename, output_filname, output_directory)
        """
        template_list = []

        template_list.append(('main.in.c', f'main_{self.name}.c'))
        template_list.append(('acados_solver.in.c', f'acados_solver_{self.name}.c'))
        template_list.append(('acados_solver.in.h', f'acados_solver_{self.name}.h'))
        template_list.append(('acados_solver.in.pxd', f'acados_solver.pxd'))
        if cmake_builder is not None:
            template_list.append(('CMakeLists.in.txt', 'CMakeLists.txt'))
        else:
            template_list.append(('Makefile.in', 'Makefile'))

        # sim
        if self.solver_options.N_horizon > 0 and self.solver_options.integrator_type not in ['DISCRETE', 'ERK_WITH_COST']:
            template_list.append(('acados_sim_solver.in.c', f'acados_sim_solver_{self.name}.c'))
            template_list.append(('acados_sim_solver.in.h', f'acados_sim_solver_{self.name}.h'))
            template_list.append(('main_sim.in.c', f'main_sim_{self.name}.c'))

        # model
        template_list += self._get_external_function_header_templates()

        if self.dims.n_global_data > 0:
            template_list.append(('p_global_precompute_fun.in.h', f'{self.name}_p_global_precompute_fun.h'))

        # Simulink
        if self.simulink_opts is not None:
            template_list += self._get_matlab_simulink_template_list(self.name)
            template_list += self._get_integrator_simulink_template_list(self.name)

        # ROS
        if self.ros_opts is not None:
            template_list += self._get_ros_template_list()

        return template_list


    @staticmethod
    def _get_matlab_simulink_template_list(name: str) -> list:
        template_list = []
        template_file = os.path.join('matlab_templates', 'acados_solver_sfun.in.c')
        template_list.append((template_file, f'acados_solver_sfunction_{name}.c'))
        template_file = os.path.join('matlab_templates', 'make_sfun.in.m')
        template_list.append((template_file, f'make_sfun_{name}.m'))
        # MEX wrapper files
        template_file = os.path.join('matlab_templates', 'mex_solver.in.m')
        template_list.append((template_file, f'{name}_mex_solver.m'))
        template_file = os.path.join('matlab_templates', 'make_mex.in.m')
        template_list.append((template_file, f'make_mex_{name}.m'))
        template_file = os.path.join('matlab_templates', 'acados_mex_create.in.c')
        template_list.append((template_file, f'acados_mex_create_{name}.c'))
        template_file = os.path.join('matlab_templates', 'acados_mex_free.in.c')
        template_list.append((template_file, f'acados_mex_free_{name}.c'))
        template_file = os.path.join('matlab_templates', 'acados_mex_solve.in.c')
        template_list.append((template_file, f'acados_mex_solve_{name}.c'))
        template_file = os.path.join('matlab_templates', 'acados_mex_set.in.c')
        template_list.append((template_file, f'acados_mex_set_{name}.c'))
        template_file = os.path.join('matlab_templates', 'acados_mex_get_zoRO_Pk.in.c')
        template_list.append((template_file, f'acados_mex_get_zoRO_Pk_{name}.c'))
        return template_list

    # dont render sim sfunctions for MOCP
    @staticmethod
    def _get_integrator_simulink_template_list(name: str) -> list:
        template_list = []
        template_file = os.path.join('matlab_templates', 'acados_sim_solver_sfun.in.c')
        template_list.append((template_file, f'acados_sim_solver_sfunction_{name}.c'))
        template_file = os.path.join('matlab_templates', 'make_sfun_sim.in.m')
        template_list.append((template_file, f'make_sfun_sim_{name}.m'))
        return template_list

    def render_templates(self, cmake_builder=None):
        # check json file
        json_path = os.path.abspath(self.code_gen_options.json_file)
        if not os.path.exists(json_path):
            raise FileNotFoundError(f'Path "{json_path}" not found!')

        template_list = self.__get_template_list(cmake_builder=cmake_builder)

        # Render templates
        for tup in template_list:
            output_dir = self.code_gen_options.code_export_directory if len(tup) <= 2 else tup[2]
            template_glob = None if len(tup) <= 3 else tup[3]
            render_template(tup[0], tup[1], output_dir, json_path, template_glob=template_glob)

        # Custom templates
        acados_template_path = os.path.dirname(os.path.abspath(__file__))
        custom_template_glob = os.path.join(acados_template_path, 'custom_update_templates', '*')
        for tup in self.solver_options.custom_templates:
            render_template(tup[0], tup[1], self.code_gen_options.code_export_directory, json_path, template_glob=custom_template_glob)
        return


    def dump_to_json(self) -> None:
        dir_name = os.path.dirname(self.code_gen_options.json_file)
        if dir_name:
            os.makedirs(dir_name, exist_ok=True)

        # Get dict representation and create hash
        ocp_dict = self.to_dict()

        # Create hash for code reuse detection (similar to MATLAB implementation)
        ocp_dict['hash'] = hash_class_instance(self)

        with open(self.code_gen_options.json_file, 'w') as f:
            json.dump(ocp_dict, f, default=make_object_json_dumpable, indent=4, sort_keys=True)
        return

    def generate_external_functions(self, context: Optional[GenerateContext] = None) -> GenerateContext:

        if context is None:
            context = GenerateContext(self.model.p_global, self.name, self.code_gen_options)

        context = self._setup_code_generation_context(context)
        context.finalize()
        self.__external_function_files_model = context.get_external_function_file_list(ocp_specific=False)
        self.__external_function_files_ocp = context.get_external_function_file_list(ocp_specific=True)
        self.dims.n_global_data = context.get_n_global_data()

        return context


    def _setup_code_generation_context(self, context: GenerateContext, ignore_initial: bool = False, ignore_terminal: bool = False) -> GenerateContext:

        model = self.model

        check_casadi_version()
        self._setup_code_generation_context_dynamics(context)

        if self.solver_options.N_horizon > 0:
            if ignore_initial and ignore_terminal:
                stage_type_indices = [1]
            elif ignore_initial:
                stage_type_indices = [1, 2]
            elif ignore_terminal:
                stage_type_indices = [0, 1]
            else:
                stage_type_indices = [0, 1, 2]
        else:
            stage_type_indices = [2]

        stage_types = [val for i, val in enumerate(['initial', 'path', 'terminal']) if i in stage_type_indices]
        nhs = [val for i, val in enumerate(['nh_0', 'nh', 'nh_e']) if i in stage_type_indices]
        nphis = [val for i, val in enumerate(['nphi_0', 'nphi', 'nphi_e']) if i in stage_type_indices]
        cost_types = [val for i, val in enumerate(['cost_type_0', 'cost_type', 'cost_type_e']) if i in stage_type_indices]

        for attr_nh, attr_nphi, stage_type in zip(nhs, nphis, stage_types):
            if getattr(self.dims, attr_nh) > 0 or getattr(self.dims, attr_nphi) > 0:
                # Hessians of h are only used with exact_hess_constr
                generate_c_code_constraint(context, model, self.constraints, stage_type,
                    generate_hess=context.opts.generate_hess and bool(self.solver_options.exact_hess_constr))

        for attr, stage_type in zip(cost_types, stage_types):
            if getattr(self.cost, attr) == 'NONLINEAR_LS':
                # Hessians of the residuals are only used with exact_hess_cost
                generate_c_code_nls_cost(context, model, stage_type,
                    generate_hess=context.opts.generate_hess and bool(self.solver_options.exact_hess_cost))
            elif getattr(self.cost, attr) == 'CONVEX_OVER_NONLINEAR':
                generate_c_code_conl_cost(context, model, stage_type)
            elif getattr(self.cost, attr) == 'EXTERNAL':
                generate_c_code_external_cost(context, model, stage_type)
            # TODO: generic

        for stage_type in stage_types:
            if model.has_slack_cost_expr[stage_type]:
                generate_c_code_slack_cost(context, model, stage_type)

        return context


    def _setup_code_generation_context_dynamics(self, context: GenerateContext):
        model = self.model

        if self.solver_options.N_horizon == 0:
            return

        code_gen_options = context.opts

        # create code_export_dir, model_dir
        model_dir = os.path.join(code_gen_options.code_export_directory, model.name + '_model')
        if not os.path.exists(model_dir):
            os.makedirs(model_dir)

        if self.model.dyn_ext_fun_type == 'casadi':
            if self.solver_options.integrator_type == 'ERK':
                generate_c_code_explicit_ode(context, model, model_dir)
            elif self.solver_options.integrator_type == 'ERK_WITH_COST':
                generate_c_code_explicit_ode_with_cost_state(context, model, model_dir)
            elif self.solver_options.integrator_type == 'IRK':
                generate_c_code_implicit_ode(context, model, model_dir)
            elif self.solver_options.integrator_type == 'IRK_WITH_DISCRETE':
                if self.dims.nx_cont > 0:
                    generate_c_code_implicit_ode(context, model, model_dir, nx_cont=self.dims.nx_cont, nu_cont=self.dims.nu_cont)
                if self.dims.nx - self.dims.nx_cont > 0:
                    generate_c_code_discrete_dynamics(context, model, model_dir)
            elif self.solver_options.integrator_type == 'GNSF_WITH_DISCRETE':
                if self.dims.nx_cont > 0:
                    generate_c_code_gnsf(context, model, model_dir)
                if self.dims.nx_discr > 0:
                    generate_c_code_discrete_dynamics(context, model, model_dir)
            elif self.solver_options.integrator_type == 'LIFTED_IRK':
                if model.t != []:
                    raise NotImplementedError("LIFTED_IRK with time-varying dynamics not implemented yet.")
                generate_c_code_implicit_ode(context, model, model_dir)
            elif self.solver_options.integrator_type == 'GNSF':
                generate_c_code_gnsf(context, model, model_dir)
            elif self.solver_options.integrator_type == 'DISCRETE':
                generate_c_code_discrete_dynamics(context, model, model_dir)
            else:
                raise ValueError("ocp_generate_external_functions: unknown integrator type.")
        else:
            target_dir = os.path.join(code_gen_options.code_export_directory, model_dir)
            target_location = os.path.join(target_dir, model.dyn_generic_source)
            shutil.copyfile(model.dyn_generic_source, target_location)
            context.add_external_function_file(model.dyn_generic_source, target_dir)


    def remove_x0_elimination(self) -> None:
        """Remove the elimination of x0 from the constraints, bounds on x0 are handled as general bounds on x."""
        self.constraints.remove_x0_elimination()

    def to_dict(self) -> dict:
        # Copy ocp object dictionary
        ocp_dict = dict(deepcopy(self).__dict__)

        # convert acados classes to dicts
        for key, v in ocp_dict.items():
            if isinstance(v, (AcadosOcpDims, AcadosOcpConstraints, AcadosOcpCost, AcadosOcpOptions, AcadosCodeGenOptions, ZoroDescription)):
                ocp_dict[key] = dict(getattr(self, key).__dict__)
            elif isinstance(v, (AcadosOcpRosOptions, AcadosModel, AcadosOcpSimulinkOptions)):
                ocp_dict[key] = v.to_dict()

        ocp_dict = format_class_dict(ocp_dict)
        return ocp_dict


    def copy_path_cost_to_stage_0(self):
        """Set all cost definitions at stage 0 to the corresponding path cost definitions."""
        cost = self.cost
        model = self.model

        cost.cost_type_0 = cost.cost_type
        cost.W_0 = cost.W
        cost.Vx_0 = cost.Vx
        cost.Vu_0 = cost.Vu
        cost.Vz_0 = cost.Vz
        cost.yref_0 = cost.yref
        cost.cost_ext_fun_type_0 = cost.cost_ext_fun_type

        model.cost_y_expr_0 = model.cost_y_expr
        model.cost_expr_ext_cost_0 = model.cost_expr_ext_cost
        model.cost_expr_ext_cost_custom_hess_0 = model.cost_expr_ext_cost_custom_hess
        model.cost_psi_expr_0 = model.cost_psi_expr
        model.cost_r_in_psi_expr_0 = model.cost_r_in_psi_expr
        return

    def translate_nls_cost_to_conl(self):
        """
        Translates a NONLINEAR_LS cost to a CONVEX_OVER_NONLINEAR cost.
        """
        self.translate_nls_cost_term_to_conl_stage_type(stage_type='initial')
        self.translate_nls_cost_term_to_conl_stage_type(stage_type='path')
        self.translate_nls_cost_term_to_conl_stage_type(stage_type='terminal')
        return

    def translate_nls_cost_term_to_conl_stage_type(self, stage_type: str):
        suffix = {'initial': '_0', 'path': '', 'terminal': '_e'}[stage_type]
        cost_type = getattr(self.cost, f'cost_type{suffix}')

        if cost_type is None:
            print(f"{stage_type} cost is None, skipping.")
        elif cost_type == "CONVEX_OVER_NONLINEAR":
            print(f"{stage_type} cost is already CONVEX_OVER_NONLINEAR, skipping.")
        elif cost_type == "NONLINEAR_LS":
            print(f"Translating {stage_type} NONLINEAR_LS cost to CONVEX_OVER_NONLINEAR.")
            setattr(self.cost, f'cost_type{suffix}', "CONVEX_OVER_NONLINEAR")
            cost_y_expr = getattr(self.model, f'cost_y_expr{suffix}')
            residual = self.model.get_casadi_symbol()('residual_conl', cost_y_expr.shape[0])
            setattr(self.model, f'cost_r_in_psi_expr{suffix}', residual)
            weight = ca.sparsify(ca.DM(getattr(self.cost, f'W{suffix}')))
            setattr(self.model, f'cost_psi_expr{suffix}', .5 * residual.T @ weight @ residual)
        else:
            raise TypeError(f"{stage_type} cost type must be NONLINEAR_LS, got cost_type{suffix} {cost_type}.")


    def translate_cost_to_external_cost(self,
                                        p: Optional[Union[ca.SX, ca.MX]] = None,
                                        p_values: Optional[np.ndarray] = None,
                                        p_global: Optional[Union[ca.SX, ca.MX]] = None,
                                        p_global_values: Optional[np.ndarray] = None,
                                        yref_0: Optional[Union[ca.SX, ca.MX]] = None,
                                        yref: Optional[Union[ca.SX, ca.MX]] = None,
                                        yref_e: Optional[Union[ca.SX, ca.MX]] = None,
                                        W_0: Optional[Union[ca.SX, ca.MX]] = None,
                                        W: Optional[Union[ca.SX, ca.MX]] = None,
                                        W_e: Optional[Union[ca.SX, ca.MX]] = None,
                                        cost_hessian: str = 'EXACT',
                                        ):
        """
        Translates cost to EXTERNAL cost and optionally provide parametrization of references and weighting matrices.

        :param p: Optional CasADi symbolics with additional stagewise parameters which are used to define yref_0, yref, yref_e, W_0, W, W_e. Will be appended to model.p.
        :param p_values: numpy array with the same shape as p providing initial parameter values.
        :param p_global: Optional CasADi symbolics with additional global parameters which are used to define yref_0, yref, yref_e, W_0, W, W_e. Will be appended to model.p_global.
        :param p_global_values: numpy array with the same shape as p_global providing initial global parameter values.
        :param W_0, W, W_e: Optional CasADi expressions which should be used instead of the numerical values provided by the cost module, shapes should be (ny_0, ny_0), (ny, ny), (ny_e, ny_e).
        :param yref_0, yref, yref_e: Optional CasADi expressions which should be used instead of the numerical values provided by the cost module, shapes should be (ny_0, 1), (ny, 1), (ny_e, 1).
        :param cost_hessian: 'EXACT' or 'GAUSS_NEWTON', determines how the cost hessian is computed.
        """
        if cost_hessian not in ['EXACT', 'GAUSS_NEWTON']:
            raise ValueError(f"Invalid cost_hessian {cost_hessian}, should be 'EXACT' or 'GAUSS_NEWTON'.")

        casadi_symbolics_type = type(self.model.x)

        # check p, p_values and append
        if p is not None:
            if p_values is None:
                raise ValueError("If p is not None, also p_values need to be provided.")
            if not (is_column(p) and is_column(p_values)):
                raise ValueError("p, p_values need to be column vectors.")
            if p.shape[0] != p_values.shape[0]:
                raise ValueError(f"Mismatching shapes regarding p, p_values: p has shape {p.shape}, p_values has shape {p_values.shape}.")
            if not isinstance(p, casadi_symbolics_type):
                raise TypeError(f"p has wrong type, got {type(p)}, expected {casadi_symbolics_type}.")

            self.model.p = ca.vertcat(self.model.p, p)
            self.parameter_values = np.concatenate((self.parameter_values, p_values))

        if p_global is not None:
            if p_global_values is None:
                raise ValueError("If p_global is not None, also p_global_values need to be provided.")
            if not (is_column(p_global) and is_column(p_global_values)):
                raise ValueError("p_global, p_global_values need to be column vectors.")
            if p_global.shape[0] != p_global_values.shape[0]:
                raise ValueError(f"Mismatching shapes regarding p_global, p_global_values: p_global has shape {p_global.shape}, p_global_values has shape {p_global_values.shape}.")
            if not isinstance(p_global, casadi_symbolics_type):
                raise TypeError(f"p_global has wrong type, got {type(p_global)}, expected {casadi_symbolics_type}.")

            self.model.p_global = ca.vertcat(self.model.p_global, p_global)
            self.p_global_values = np.concatenate((self.p_global_values, p_global_values))

        self.translate_initial_cost_term_to_external(yref_0, W_0, cost_hessian)
        self.translate_intermediate_cost_term_to_external(yref, W, cost_hessian)
        self.translate_terminal_cost_term_to_external(yref_e, W_e, cost_hessian)


    def translate_initial_cost_term_to_external(self, yref_0: Optional[Union[ca.SX, ca.MX]] = None, W_0: Optional[Union[ca.SX, ca.MX]] = None, cost_hessian: str = 'EXACT'):
        self._translate_cost_term_to_external(stage_type='initial', yref=yref_0, W=W_0, cost_hessian=cost_hessian)


    def translate_intermediate_cost_term_to_external(self, yref: Optional[Union[ca.SX, ca.MX]] = None, W: Optional[Union[ca.SX, ca.MX]] = None, cost_hessian: str = 'EXACT'):
        self._translate_cost_term_to_external(stage_type='path', yref=yref, W=W, cost_hessian=cost_hessian)


    def translate_terminal_cost_term_to_external(self, yref_e: Optional[Union[ca.SX, ca.MX]] = None, W_e: Optional[Union[ca.SX, ca.MX]] = None, cost_hessian: str = 'EXACT'):
        self._translate_cost_term_to_external(stage_type='terminal', yref=yref_e, W=W_e, cost_hessian=cost_hessian)

    def _translate_cost_term_to_external(self, stage_type: str, yref: Optional[Union[ca.SX, ca.MX]], W: Optional[Union[ca.SX, ca.MX]], cost_hessian: str):
        """Generic helper to translate a cost term (initial/path/terminal) to EXTERNAL.

        stage_type: one of 'initial', 'path', 'terminal'
        """
        if cost_hessian not in ['EXACT', 'GAUSS_NEWTON']:
            raise ValueError(f"Invalid cost_hessian {cost_hessian}, should be 'EXACT' or 'GAUSS_NEWTON'.")

        suffix = {'initial': '_0', 'path': '', 'terminal': '_e'}[stage_type]
        # cost_type attribute
        cost_type = getattr(self.cost, f'cost_type{suffix}')

        if cost_hessian == 'GAUSS_NEWTON':
            allowed = ['LINEAR_LS', 'NONLINEAR_LS']
            if stage_type == 'initial':
                allowed.append(None)
            if cost_type not in allowed:
                raise ValueError(f"cost_hessian 'GAUSS_NEWTON' is only supported for LINEAR_LS, NONLINEAR_LS cost types, got cost_type{suffix} = {cost_type}.")

        casadi_symbolics_type = type(self.model.x)

        # yref and W default to current values
        yref_attr = getattr(self.cost, f'yref{suffix}')
        W_attr = getattr(self.cost, f'W{suffix}')

        if yref is None:
            yref = yref_attr
        else:
            if yref.shape[0] != yref_attr.shape[0]:
                raise ValueError(f"yref{suffix} has wrong shape, got {yref.shape}, expected {yref_attr.shape}.")
            if not isinstance(yref, casadi_symbolics_type):
                raise TypeError(f"yref{suffix} has wrong type, got {type(yref)}, expected {casadi_symbolics_type}.")

        if W is None:
            W = W_attr
        else:
            if W.shape != W_attr.shape:
                raise ValueError(f"W{suffix} has wrong shape, got {W.shape}, expected {W_attr.shape}.")
            if not isinstance(W, casadi_symbolics_type):
                raise TypeError(f"W{suffix} has wrong type, got {type(W)}, expected {casadi_symbolics_type}.")

        # perform translation
        if cost_type == 'LINEAR_LS':
            Vx = getattr(self.cost, f'Vx{suffix}')

            # pass default as Vu, Vz are not present at terminal state
            Vu = getattr(self.cost, f'Vu{suffix}', None)
            Vz = getattr(self.cost, f'Vz{suffix}', None)

            translated = self.__translate_ls_cost_to_external_cost(
                self.model.x, self.model.u, self.model.z, Vx, Vu, Vz, yref, W)
            setattr(self.model, f'cost_expr_ext_cost{suffix}', translated)

            # clear original cost matrices/refs if they exist
            setattr(self.cost, f'Vx{suffix}', np.zeros((0,0)))
            setattr(self.cost, f'yref{suffix}', np.zeros((0,)))
            setattr(self.cost, f'W{suffix}', np.zeros((0,0)))

            if stage_type != 'terminal':
                setattr(self.cost, f'Vz{suffix}', np.zeros((0,0)))
                setattr(self.cost, f'Vu{suffix}', np.zeros((0,0)))

            setattr(self.model, f'cost_y_expr{suffix}', [])

        elif cost_type == 'NONLINEAR_LS':
            y_expr = getattr(self.model, f'cost_y_expr{suffix}')
            translated = self.__translate_nls_cost_to_external_cost(y_expr, yref, W)
            setattr(self.model, f'cost_expr_ext_cost{suffix}', translated)

            if cost_hessian == 'GAUSS_NEWTON':
                u_ = [] if stage_type == 'terminal' else self.model.u
                hess = self.__get_gn_hessian_expression_from_nls_cost(y_expr, yref, W, self.model.x, u_)
                # TODO: atm only the hessian in ux can be customized, add z?
                setattr(self.model, f'cost_expr_ext_cost_custom_hess{suffix}', hess)

            setattr(self.cost, f'W{suffix}', np.zeros((0,0)))
            setattr(self.cost, f'yref{suffix}', np.zeros((0,)))
            setattr(self.model, f'cost_y_expr{suffix}', [])

        elif cost_type == 'CONVEX_OVER_NONLINEAR':
            r = getattr(self.model, f'cost_r_in_psi_expr{suffix}')
            psi = getattr(self.model, f'cost_psi_expr{suffix}')
            y_expr = getattr(self.model, f'cost_y_expr{suffix}')
            translated = self.__translate_conl_cost_to_external_cost(r, psi, y_expr, yref)
            setattr(self.model, f'cost_expr_ext_cost{suffix}', translated)

            if cost_hessian == 'GAUSS_NEWTON':
                u_ = [] if stage_type == 'terminal' else self.model.u
                custom_outer_hess = getattr(self.model, f'cost_conl_custom_outer_hess{suffix}')
                hess = self.__get_ggn_hessian_expression_from_conl_cost(r, psi, y_expr, yref, self.model.x, u_, custom_outer_hess)
                # TODO: atm only the hessian in ux can be customized
                setattr(self.model, f'cost_expr_ext_cost_custom_hess{suffix}', hess)

            setattr(self.model, f'cost_r_in_psi_expr{suffix}', [])
            setattr(self.model, f'cost_psi_expr{suffix}', [])
            setattr(self.model, f'cost_y_expr{suffix}', [])
            setattr(self.cost, f'yref{suffix}', np.zeros((0,)))

        # set cost type to EXTERNAL if any cost was present
        if cost_type is not None:
            setattr(self.cost, f'cost_type{suffix}', 'EXTERNAL')


    @staticmethod
    def __translate_ls_cost_to_external_cost(x, u, z, Vx, Vu, Vz, yref, W):
        res = 0
        if not is_empty(Vx):
            res += ca.sparsify(Vx) @ x
        if not is_empty(Vu):
            res += ca.sparsify(Vu) @ u
        if not is_empty(Vz):
            res += ca.sparsify(Vz) @ z
        res -= yref

        return 0.5 * (res.T @ ca.sparsify(W) @ res)

    @staticmethod
    def __translate_nls_cost_to_external_cost(y_expr, yref, W):
        res = y_expr - yref
        return 0.5 * (res.T @ ca.sparsify(W) @ res)

    @staticmethod
    def __get_gn_hessian_expression_from_nls_cost(y_expr, yref, W, x, u):
        res = y_expr - yref
        ux = ca.vertcat(u, x)
        inner_jac = ca.jacobian(res, ux)
        gn_hess = inner_jac.T @ ca.sparsify(W) @ inner_jac
        return gn_hess

    @staticmethod
    def __translate_conl_cost_to_external_cost(r, psi, y_expr, yref):
        return ca.substitute(psi, r, y_expr - yref)

    @staticmethod
    def __get_ggn_hessian_expression_from_conl_cost(r, psi, y_expr, yref, x, u, custom_outer_hess = None):
        res = y_expr - yref
        ux = ca.vertcat(u, x)
        inner_jac = ca.jacobian(res, ux)

        if is_empty(custom_outer_hess):
            outer_hess = ca.substitute(ca.hessian(psi, r)[0], r, res)
        else:
            outer_hess = custom_outer_hess
        return inner_jac.T @ outer_hess @ inner_jac


    def _add_L2_penalty_stage(self, constr_expr: Union[ca.SX, ca.MX], violation_expr: Union[ca.SX, ca.MX], weight: float, residual_name: str, suffix: str):
        """Add L2 penalty to cost stage identified by suffix ('', '_0', '_e')."""

        yref_attr = f'yref{suffix}'
        cost_y_expr_attr = f'cost_y_expr{suffix}'
        cost_type_attr = f'cost_type{suffix}'
        W_attr = f'W{suffix}'
        cost_r_in_psi_attr = f'cost_r_in_psi_expr{suffix}'
        cost_psi_attr = f'cost_psi_expr{suffix}'
        cost_ext_attr = f'cost_expr_ext_cost{suffix}'

        casadi_symbol = self.model.get_casadi_symbol()

        # append zero reference
        existing_yref = getattr(self.cost, yref_attr)
        new_ref = np.zeros(1)
        setattr(self.cost, yref_attr, np.concatenate((existing_yref, new_ref)))

        # append violation expression to model cost_y_expr
        existing_cost_y = getattr(self.model, cost_y_expr_attr)
        setattr(self.model, cost_y_expr_attr, ca.vertcat(existing_cost_y, violation_expr))

        cost_type = getattr(self.cost, cost_type_attr)

        if cost_type == "NONLINEAR_LS":
            current_W = getattr(self.cost, W_attr)
            setattr(self.cost, W_attr, block_diag(current_W, weight))

        elif cost_type == "CONVEX_OVER_NONLINEAR":
            new_residual = casadi_symbol(residual_name, constr_expr.shape)
            current_r = getattr(self.model, cost_r_in_psi_attr)
            setattr(self.model, cost_r_in_psi_attr, ca.vertcat(current_r, new_residual))

            current_psi = getattr(self.model, cost_psi_attr)
            new_term = .5 * weight * new_residual**2
            if not is_empty(current_psi):
                setattr(self.model, cost_psi_attr, current_psi + new_term)
            else:
                setattr(self.model, cost_psi_attr, new_term)

        elif cost_type == "EXTERNAL":
            current_ext_cost = getattr(self.model, cost_ext_attr)
            new_cost_term = .5 * weight * violation_expr**2
            if not is_empty(current_ext_cost):
                setattr(self.model, cost_ext_attr, current_ext_cost + new_cost_term)
            else:
                setattr(self.model, cost_ext_attr, new_cost_term)

        else:
            raise NotImplementedError(f"formulate_constraint_as_L2_penalty not implemented for cost_type {cost_type}.")


    def formulate_constraint_as_L2_penalty(
        self,
        constr_expr: Union[ca.SX, ca.MX],
        weight: float,
        upper_bound: Optional[float],
        lower_bound: Optional[float],
        residual_name: str = "new_residual",
        constraint_type: str = "path",
    ) -> None:
        """
        Formulate a constraint as an L2 penalty and add it to the current cost.
        """

        if upper_bound is None and lower_bound is None:
            raise ValueError("Either upper or lower bound must be provided.")

        if upper_bound is not None and lower_bound is not None:
            if upper_bound < lower_bound:
                raise ValueError("Upper bound must be greater than lower bound.")

        # compute violation expression
        violation_expr = 0.0
        if upper_bound is not None:
            violation_expr = ca.fmax(violation_expr, (constr_expr - upper_bound))
        if lower_bound is not None:
            violation_expr = ca.fmax(violation_expr, (lower_bound - constr_expr))

        if constraint_type == "path":
            self._add_L2_penalty_stage(constr_expr, violation_expr, weight, residual_name, '')
        elif constraint_type == "initial":
            self._add_L2_penalty_stage(constr_expr, violation_expr, weight, residual_name, '_0')
        elif constraint_type == "terminal":
            self._add_L2_penalty_stage(constr_expr, violation_expr, weight, residual_name, '_e')
        else:
            raise ValueError(f"Unknown constraint_type '{constraint_type}'.")


    def formulate_constraint_as_Huber_penalty(
        self,
        constr_expr: Union[ca.SX, ca.MX],
        weight: float,
        upper_bound: Optional[float] = None,
        lower_bound: Optional[float] = None,
        residual_name: str = "new_residual",
        huber_delta: float = 1.0,
        use_xgn: bool = True,
        min_hess: float = 0.,
        constraint_type: str = "path",
    ) -> None:
        """
        Formulate a constraint as Huber penalty and add it to the current cost.

        use_xgn: if true an XGN Hessian is used, if false a GGN Hessian (= exact Hessian, in this case) is used.
        min_hess: provide a minimum value for the hessian
        weight: weight of the penalty corresponding to Hessian in quadratic region
        """

        if upper_bound is None and lower_bound is None:
            raise ValueError("Either upper or lower bound must be provided.")

        # delegate to generic stage helper
        if constraint_type == "path":
            suffix = ''
        elif constraint_type == "initial":
            suffix = '_0'
        elif constraint_type == "terminal":
            suffix = '_e'
        else:
            raise ValueError(f"Unknown constraint_type '{constraint_type}'.")

        self._add_Huber_penalty_stage(constr_expr, weight, upper_bound, lower_bound, residual_name, huber_delta, use_xgn, min_hess, suffix)



    def _add_Huber_penalty_stage(self, constr_expr: Union[ca.SX, ca.MX], weight: float,
                                 upper_bound: Optional[float], lower_bound: Optional[float],
                                 residual_name: str, huber_delta: float, use_xgn: bool, min_hess: float,
                                 suffix: str):
        """Generic Huber penalty addition for a stage identified by `suffix` ('', '_0', '_e')."""

        casadi_symbol = self.model.get_casadi_symbol()
        casadi_zeros = self.model.get_casadi_zeros()

        cost_type = getattr(self.cost, f'cost_type{suffix}')

        if cost_type != "CONVEX_OVER_NONLINEAR":
            raise ValueError("Huber penalty is only supported for CONVEX_OVER_NONLINEAR cost type.")

        # ensure custom outer hessian attr name for this stage
        cost_conl_hess_attr = f'cost_conl_custom_outer_hess{suffix}'
        cost_psi_attr = f'cost_psi_expr{suffix}'
        cost_r_attr = f'cost_r_in_psi_expr{suffix}'
        cost_y_attr = f'cost_y_expr{suffix}'
        yref_attr = f'yref{suffix}'

        # switch to custom Hessian start with exact Hessian of previously defined cost
        if use_xgn and is_empty(getattr(self.model, cost_conl_hess_attr)) and not is_empty(getattr(self.model, cost_psi_attr)):
            exact_cost_hess = ca.hessian(getattr(self.model, cost_psi_attr), getattr(self.model, cost_r_attr))[0]
            setattr(self.model, cost_conl_hess_attr, exact_cost_hess)

        # define residual
        new_residual = casadi_symbol(residual_name, constr_expr.shape)

        # compute penalty and hessian parts
        if upper_bound is not None and lower_bound is not None:
            if upper_bound < lower_bound:
                raise ValueError("Upper bound must be greater than lower bound.")
            width = upper_bound - lower_bound
            center = lower_bound + 0.5 * width
            constr_expr = 2 * (constr_expr - center) / width
            penalty, _, penalty_hess, penalty_hess_xgn = \
                symmetric_huber_penalty(new_residual, delta=huber_delta, w=weight*width**2, min_hess=min_hess)

        elif upper_bound is not None:
            constr_expr -= upper_bound
            penalty, _, penalty_hess, penalty_hess_xgn = \
                one_sided_huber_penalty(new_residual, delta=huber_delta, w=weight, min_hess=min_hess)

        elif lower_bound is not None:
            raise NotImplementedError("lower bound only not implemented, please change sign on constraint and use upper bound.")

        # append residual
        current_r = getattr(self.model, cost_r_attr)
        setattr(self.model, cost_r_attr, ca.vertcat(current_r, new_residual))

        # add psi term
        current_psi = getattr(self.model, cost_psi_attr)
        if not is_empty(current_psi):
            setattr(self.model, cost_psi_attr, current_psi + penalty)
        else:
            setattr(self.model, cost_psi_attr, penalty)

        # append y expr and yref
        current_y = getattr(self.model, cost_y_attr)
        setattr(self.model, cost_y_attr, ca.vertcat(current_y, constr_expr))
        existing_yref = getattr(self.cost, yref_attr)
        setattr(self.cost, yref_attr, np.concatenate((existing_yref, np.zeros(1))))

        # add Hessian term to custom outer hessian
        current_outer = getattr(self.model, cost_conl_hess_attr)
        if use_xgn:

            if is_empty(current_outer):
                setattr(self.model, cost_conl_hess_attr, penalty_hess_xgn)
            else:
                zero_offdiag = casadi_zeros(current_outer.shape[0], penalty_hess_xgn.shape[1])
                setattr(self.model, cost_conl_hess_attr,
                        ca.blockcat(current_outer, zero_offdiag, zero_offdiag.T, penalty_hess_xgn))
        elif not is_empty(current_outer):
            zero_offdiag = casadi_zeros(current_outer.shape[0], penalty_hess.shape[1])
            setattr(self.model, cost_conl_hess_attr,
                    ca.blockcat(current_outer, zero_offdiag, zero_offdiag.T, penalty_hess))


    def add_linear_constraint(self, C: np.ndarray, D: np.ndarray, lg: np.ndarray, ug: np.ndarray) -> np.ndarray:
        """
        Add a linear constraint of the form lg <= C * x + D * u <= ug to the OCP.
        :return: indices of the added constraints within the linear constraints vector g
        """
        # numpy only: the constraint setters do not accept casadi DM
        C = np.asarray(C, dtype=float)
        D = np.asarray(D, dtype=float)
        lg = np.asarray(lg, dtype=float).reshape(-1)
        ug = np.asarray(ug, dtype=float).reshape(-1)
        if C.ndim != 2 or D.ndim != 2:
            raise ValueError("C and D must be 2D arrays.")
        n_new = C.shape[0]
        if D.shape[0] != n_new or lg.shape[0] != n_new or ug.shape[0] != n_new:
            raise ValueError("C, D, lg, ug must have the same number of rows.")

        constraints = self.constraints
        ng_current = constraints.lg.shape[0]
        if ng_current == 0:
            constraints.C, constraints.D, constraints.lg, constraints.ug = C, D, lg, ug
        else:
            if C.shape[1] != constraints.C.shape[1] or D.shape[1] != constraints.D.shape[1]:
                raise ValueError(
                    f"C, D have {C.shape[1]}, {D.shape[1]} columns, but the existing constraints have "
                    f"{constraints.C.shape[1]}, {constraints.D.shape[1]}."
                )
            constraints.C = np.vstack((constraints.C, C))
            constraints.D = np.vstack((constraints.D, D))
            constraints.lg = np.concatenate((constraints.lg, lg))
            constraints.ug = np.concatenate((constraints.ug, ug))

        return np.arange(ng_current, ng_current + n_new)


    def translate_to_feasibility_problem(self,
                                        keep_x0: bool=False,
                                        keep_cost: bool=False,
                                        parametric_x0: bool=False) -> None:
        """
        Translate an OCP to a feasibility problem by removing all cost term and then formulating all constraints as L2 penalties.

        Note: all weights are set to 1.0 for now.
        Options to specify weights should be implemented later for advanced use cases.

        :param keep_x0: if True, x0 constraint is kept as a constraint
        :param keep_cost: if True, cost is not removed before formulating constraints as penalties
        :param parametric_x0: if True, replace the value of the initial state constraint with a parameter that is appended to the model parameters.
        """

        self.model.make_consistent(self.dims, mixed_dynamics=self.solver_options.integrator_type in {"IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"}) # sets the correct MX/SX defaults
        model = self.model
        cost = self.cost
        constraints = self.constraints

        if keep_cost:
            # initial stage - if not set, copy fields from path constraints
            if cost.cost_type_0 is None:
                self.copy_path_cost_to_stage_0()
        else:
            # set cost to zero
            cost.cost_type = "NONLINEAR_LS"
            cost.cost_type_e = "NONLINEAR_LS"
            cost.cost_type_0 = "NONLINEAR_LS"

            cost.yref = np.array([])
            cost.yref_0 = np.array([])
            cost.yref_e = np.array([])

            zeros = model.get_casadi_zeros()
            model.cost_y_expr = zeros((0, 0))
            model.cost_y_expr_e = zeros((0, 0))
            model.cost_y_expr_0 = zeros((0, 0))

            cost.W = np.zeros((0, 0))
            cost.W_e = np.zeros((0, 0))
            cost.W_0 = np.zeros((0, 0))

        # formulate **path** constraints as L2 penalties
        constr_expr, lower, upper = self.get_constraint_expression(stage = "path")
        for i in range(casadi_length(constr_expr)):
            self.formulate_constraint_as_L2_penalty(constr_expr[i], weight=1.0, upper_bound=upper[i], lower_bound=lower[i])

        # formulate **terminal** constraints as L2 penalties
        constr_expr, lower, upper = self.get_constraint_expression(stage = "terminal")
        for i in range(casadi_length(constr_expr)):
            self.formulate_constraint_as_L2_penalty(constr_expr[i], weight=1.0, upper_bound=upper[i], lower_bound=lower[i], constraint_type="terminal")

        # formulate **initial** constraints as L2 penalties
        # initial state constraint
        if (keep_x0 or parametric_x0) and not constraints.has_x0:
            raise NotImplementedError("translate_to_feasibility_problem: options keep_x0, parametric_x0 not defined for problems without x0 constraints.")
        if parametric_x0 and keep_x0:
            raise NotImplementedError("translate_to_feasibility_problem: parametric_x0 and keep_x0 cannot both be True.")

        # Expressions for control constraints on u
        expr_bound_list_0 = [
            (model.u[constraints.idxbu], constraints.lbu, constraints.ubu),
            (model.con_h_expr_0, constraints.lh_0, constraints.uh_0),
        ]

        if parametric_x0:
            symbol = model.get_casadi_symbol()
            param_x0 = symbol('param_x0', len(constraints.idxbx_0))
            new_params = constraints.lbx_0
            model.p = ca.vertcat(model.p, param_x0)
            self.parameter_values = np.concatenate((self.parameter_values, new_params))
            expr_bound_list_0.append((model.x[constraints.idxbx_0], param_x0, param_x0))
        else:
            expr_bound_list_0.append((model.x[constraints.idxbx_0], constraints.lbx_0, constraints.ubx_0))

        if casadi_length(model.con_phi_expr_0) > 0:
            phi_o_r_expr_0 = ca.substitute(model.con_phi_expr_0, model.con_r_in_phi_0, model.con_r_expr_0)
            expr_bound_list_0.append((phi_o_r_expr_0, constraints.lphi_0, constraints.uphi_0))
            # NOTE: for now, we don't exploit convex over nonlinear structure of phi

        for constr_expr, lower_bound, upper_bound in expr_bound_list_0:
            for i in range(casadi_length(constr_expr)):
                self.formulate_constraint_as_L2_penalty(constr_expr[i], weight=1.0, upper_bound=upper_bound[i], lower_bound=lower_bound[i], constraint_type="initial")

        self.remove_all_constraints(keep_x0=keep_x0)


    def remove_all_constraints(self, keep_x0: bool = False) -> None:
        """
        Remove all constraints from the OCP optionally keeping the x0 constraint.
        """
        self.model.con_h_expr = []
        self.model.con_phi_expr = []
        self.model.con_r_expr = []
        self.model.con_r_in_phi = []

        self.model.con_h_expr_e = []
        self.model.con_phi_expr_e = []
        self.model.con_r_expr_e = []
        self.model.con_r_in_phi_e = []

        self.model.con_h_expr_0 = []
        self.model.con_phi_expr_0 = []
        self.model.con_r_expr_0 = []
        self.model.con_r_in_phi_0 = []

        new_constraints = AcadosOcpConstraints()

        if keep_x0 and not self.constraints.has_x0:
            raise NotImplementedError("Option keep_x0 not defined for problems without x0 constraints.")

        if keep_x0:
            new_constraints.x0 = self.constraints.x0

        # delete constraint fromulation from constraints object
        self.constraints = new_constraints

    def augment_with_t0_param(self) -> None:
        """Add a parameter t0 to the model and set it to 0.0."""
        # TODO only needed in benchmark for problems with time-varying references.
        # maybe remove this function and model.t0 from acados (and move to benchmark)
        if self.model.t0 is not None:
            raise ValueError("Parameter t0 is already present in the model.")
        self.model.t0 = ca.SX.sym("t0")
        self.model.p = ca.vertcat(self.model.p, self.model.t0)
        self.parameter_values = np.append(self.parameter_values, [0.0])
        self.p_global_values = np.append(self.p_global_values, [0.0])
        return


    def detect_cost_type(self, model: AcadosModel, cost: AcadosOcpCost, dims: AcadosOcpDims, stage_type: str, verbose: bool = True) -> None:
        """
        If the cost type of a stage (initial, path or terminal) is set to AUTO, try to reformulate it as a LINEAR_LS cost.
        If that is not possible (cost is not quadratic or includes parameters), use the EXTERNAL cost type.
        """
        # Extract model variables
        x = model.x
        u = model.u
        z = model.z
        p = model.p

        nx = casadi_length(x)
        nu = casadi_length(u)
        nz = casadi_length(z)

        suffix = {"initial": "_0", "path": "", "terminal": "_e"}[stage_type]

        expr_cost = getattr(model, f"cost_expr_ext_cost{suffix}")

        if verbose:
            print('--------------------------------------------------------------')
            print(f'Structure detection for {stage_type} cost term')

        if not (isinstance(expr_cost, ca.SX) or isinstance(expr_cost, ca.MX)):
            print('expr_cost =', expr_cost)
            raise ValueError("Cost type detection requires definition of cost term as CasADi SX or MX.")

        if ca.is_quadratic(expr_cost, x) and ca.is_quadratic(expr_cost, u) and ca.is_quadratic(expr_cost, z) \
                and not any(ca.which_depends(expr_cost, p)) and not any(ca.which_depends(expr_cost, model.p_global)) \
                and not any(ca.which_depends(expr_cost, model.t)):

            if expr_cost.is_zero():
                if verbose:
                    print('Cost function is zero -> Reformulating as LINEAR_LS cost.')
                ny = 0
                Vx, Vu, Vz, W, y_ref, y = [], [], [], [], [], []
            else:
                cost_fun = ca.Function('cost_fun', [x, u, z], [expr_cost])
                dummy = ca.SX.sym('dummy', 1, 1)

                if verbose:
                    print('Cost function is quadratic -> Reformulating as LINEAR_LS cost.')

                Hxuz_fun = ca.Function('Hxuz_fun', [dummy], [ca.hessian(expr_cost, ca.vertcat(x, u, z))[0]])
                H_xuz = np.array(Hxuz_fun(0))

                xuz_idx = []
                for i in range(nx + nu + nz):
                    if np.any(H_xuz[i, :]):
                        xuz_idx.append(i)

                x_idx = list(set(range(nx)) & set(xuz_idx))
                u_idx = list(set(range(nx, nx + nu)) & set(xuz_idx))
                z_idx = list(set(range(nx + nu, nx + nu + nz)) & set(xuz_idx))

                ny = len(xuz_idx)

                Vx = np.zeros((ny, nx))
                Vu = np.zeros((ny, nu))
                Vz = np.zeros((ny, nz))
                W = np.zeros((ny, ny))

                i = 0
                for idx in x_idx:
                    Vx[i, idx] = 1
                    W[i, :] = H_xuz[idx, xuz_idx] / 2
                    i += 1

                for idx in u_idx:
                    iu = idx - nx
                    Vu[i, iu] = 1
                    W[i, :] = H_xuz[idx, xuz_idx] / 2
                    i += 1

                for idx in z_idx:
                    iz = idx - nx - nu
                    Vz[i, iz] = 1
                    W[i, :] = H_xuz[idx, xuz_idx] / 2
                    i += 1

                xuz = ca.vertcat(x, u, z)
                y = xuz[xuz_idx]
                jac_fun = ca.Function('jac_fun', [y], [ca.jacobian(expr_cost, y).T])
                y_ref = np.linalg.solve(W, -0.5 * np.array(jac_fun(np.zeros((ny, 1)))))

                y = -y_ref + Vx @ x + Vu @ u
                if nz > 0:
                    y += Vz @ z

                lls_cost_fun = ca.Function('lls_cost_fun', [x, u, z], [ca.mtimes(y.T, ca.mtimes(W, y))])

                rel_err_tol = 1e-13
                for jj in range(5):
                    x0 = np.random.rand(nx)
                    u0 = np.random.rand(nu)
                    z0 = np.random.rand(nz)

                    val1 = np.array(lls_cost_fun(x0, u0, z0))
                    val2 = np.array(cost_fun(x0, u0, z0))
                    diff_eval = np.abs(val1 - val2)
                    rel_error = diff_eval / np.maximum(np.abs(val1), np.abs(val2))
                    if rel_error > rel_err_tol:
                        print(f'Something went wrong when reformulating with linear least square cost, '
                            f'got relative error {rel_error:.2e}, should be < {rel_err_tol:.2e}')
                        raise RuntimeError('Reformulation error')

                W = 2 * W

            # Extract output
            setattr(cost, f"cost_type{suffix}", 'LINEAR_LS')
            setattr(dims, f"ny{suffix}", ny)
            setattr(cost, f"Vx{suffix}", Vx)
            setattr(cost, f"W{suffix}", W)
            setattr(cost, f"yref{suffix}", y_ref)

            if stage_type == 'terminal':
                if np.any(Vu):
                    raise ValueError('Terminal cost term cannot depend on the control input (u)!')
                if np.any(Vz):
                    raise ValueError('Terminal cost term cannot depend on the algebraic variables (z)!')
            else:
                setattr(cost, f"Vu{suffix}", Vu)
                setattr(cost, f"Vz{suffix}", Vz)

            if verbose:
                print('\n\nReformulated cost term in linear least squares form with:')
                print('cost = 0.5 * || Vx * x + Vu * u + Vz * z - y_ref ||_W\n')
                print('Vx\n', Vx)
                print('Vu\n', Vu)
                print('Vz\n', Vz)
                print('W\n', W)
                print('y_ref\n', y_ref)
                print('y (symbolic)\n', y)
                print('NOTE: These numerical values can be updated online using the appropriate setters.')

        else:
            if verbose:
                print('\n\nCost function is not quadratic or includes parameters -> Using external cost\n\n')

            setattr(cost, f"cost_type{suffix}", 'EXTERNAL')

        if verbose:
            print('--------------------------------------------------------------')


    def ensure_solution_sensitivities_available(self, parametric=True, forward=False, verbose=True) -> None:
        """
        Check if the options are set correctly for calculating sensitivities.

        :param parametric: if True, check also if parametric sensitivities are available.
        :param verbose: verbosity to pass to `make_consistent` if `make_consistent` has not been called yet.

        :raises NotImplementedError: if the QP solver is not HPIPM or PARTIAL_CONDENSING_DAQP.
        :raises ValueError: if the Hessian approximation or regularization method is not set correctly for parametric sensitivities.
        """
        if self.solver_options.qp_solver_cond_N is None:
            self.make_consistent(verbose=verbose)

        has_custom_hess = self.model._has_custom_hess()

        # NOTE: checks ordered by severity of potential errors
        # 1) strictly necessary conditions: avoiding segfaults in C
        if self.solver_options.qp_solver not in ['FULL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_DAQP']:
            raise NotImplementedError("Parametric sensitivities are only available with HPIPM or PARTIAL_CONDENSING_DAQP as QP solver.")

        if parametric:
            if forward and not self.code_gen_options.with_solution_sens_wrt_params_forw:
                raise ValueError("Forward parametric sensitivities are only available if with_solution_sens_wrt_params_forw is set to True.")
            if not forward and not self.code_gen_options.with_solution_sens_wrt_params_adj:
                raise ValueError("Adjoint parametric sensitivities are only available if with_solution_sens_wrt_params_adj is set to True.")
        elif self.solver_options.qp_solver == 'PARTIAL_CONDENSING_DAQP' and not (self.code_gen_options.with_solution_sens_wrt_params_forw or self.code_gen_options.with_solution_sens_wrt_params_adj):
            raise ValueError("Solution sensitivities with PARTIAL_CONDENSING_DAQP are only available if with_solution_sens_wrt_params_forw or with_solution_sens_wrt_params_adj is set to True.")

        # 2) almost certainly wrong sensitivities
        # use of QP scaling
        if self.solver_options.qpscaling_scale_constraints != "NO_CONSTRAINT_SCALING" or self.solver_options.qpscaling_scale_objective != "NO_OBJECTIVE_SCALING":
            raise ValueError("Parametric sensitivities are only available if no scaling is applied to the QP.")

        # exact Hessian condition
        if not (
            self.solver_options.hessian_approx == 'EXACT' and
            self.solver_options.regularize_method == 'NO_REGULARIZE' and
            self.solver_options.levenberg_marquardt == 0 and
            self.solver_options.exact_hess_constr == 1 and
            self.solver_options.exact_hess_cost == 1 and
            self.solver_options.exact_hess_dyn == 1 and
            self.solver_options.fixed_hess == 0 and
            has_custom_hess is False
        ):
            raise ValueError("Parametric sensitivities are only correct if an exact Hessian is used!")

        # 3) definiteness: Can be ensured if user knows what they are doing
        if ('FULL_CONDENSING' in self.solver_options.qp_solver and self.solver_options.N_horizon > 0) or self.solver_options.qp_solver_cond_N < self.solver_options.N_horizon:
            raise ValueError("Parametric sensitivities with full condensing or partial condensing with qp_solver_cond_N < N_horizon can result in degraded sensitivity results.\n",
                            "Condensing algorithm can be safely applied if:",
                            " 1) In case square-root algorithm is used: Full Hessian is positive definite.",
                            " 2) In case of classic algorithm is used: Q blocks of Hessian are positive semi definite and R blocks are positive definite.")
        if self.solver_options.qp_solver_cond_N != self.solver_options.N_horizon or (self.solver_options.qp_solver.startswith("FULL_CONDENSING") and self.solver_options.N_horizon > 0):
            if self.solver_options.qp_solver_cond_ric_alg != 0:
                raise ValueError("Parametric sensitivities with condensing should be used with qp_solver_cond_ric_alg=0, as otherwise the full space Hessian needs to be factorized and the algorithm cannot handle indefinite ones.")

        if self.solver_options.qp_solver_ric_alg == 1:
            raise ValueError("Parametric sensitivities with square-root Riccati algorithm can result in degraded sensitivity results. Set qp_solver_ric_alg = 0.\n",
                             "This algorithm can be safely applied if full Hessian is positive definite.")


    def get_constraint_expression(self, stage: str):
        """
        Compute the constraint expression for a given stage.
        The order is [bounds_u, bounds_x, g, h, phi].

        :param stage: one of "initial", "path", "terminal"
        """
        suffix = {"initial": "_0", "path": "", "terminal": "_e"}[stage]

        is_terminal = stage == "terminal"
        constraint_expr = []
        lower = []
        upper = []

        # bounds
        if not is_terminal:
            idxbu = getattr(self.constraints, f"idxbu{suffix}")
            lbu = getattr(self.constraints, f"lbu{suffix}")
            ubu = getattr(self.constraints, f"ubu{suffix}")
            constraint_expr.append(self.model.u[idxbu])
            lower.append(lbu)
            upper.append(ubu)

        idxbx = getattr(self.constraints, f"idxbx{suffix}")
        lbx = getattr(self.constraints, f"lbx{suffix}")
        ubx = getattr(self.constraints, f"ubx{suffix}")

        constraint_expr.append(self.model.x[idxbx])
        lower.append(lbx)
        upper.append(ubx)

        # linear constraints
        if stage != "initial":
            C_mat = getattr(self.constraints, f"C{suffix}")
            D_mat = getattr(self.constraints, f"D{suffix}", None) # return None for terminal stage
            lg = getattr(self.constraints, f"lg{suffix}")
            ug = getattr(self.constraints, f"ug{suffix}")

            if not is_empty(C_mat):
                constraint_expr.append(C_mat @ self.model.x if D_mat is None else C_mat @ self.model.x + D_mat @ self.model.u)
                lower.append(lg)
                upper.append(ug)

        # nonlinear constraints
        h = getattr(self.model, f"con_h_expr{suffix}")
        lh = getattr(self.constraints, f"lh{suffix}")
        uh = getattr(self.constraints, f"uh{suffix}")

        constraint_expr.append(h)
        lower.append(lh)
        upper.append(uh)

        phi = getattr(self.model, f"con_phi_expr{suffix}")
        if casadi_length(phi) > 0:
            r_in_phi = getattr(self.model, f"con_r_in_phi{suffix}")
            r_expr = getattr(self.model, f"con_r_expr{suffix}")
            phi_o_r_expr = ca.substitute(phi, r_in_phi, r_expr)
            lphi = getattr(self.constraints, f"lphi{suffix}")
            uphi = getattr(self.constraints, f"uphi{suffix}")
            constraint_expr.append(phi_o_r_expr)
            lower.append(lphi)
            upper.append(uphi)

        constraint_expr = ca.vertcat(*constraint_expr)
        lower = ca.vertcat(*lower).full()
        upper = ca.vertcat(*upper).full()

        return constraint_expr, lower, upper


    def _get_cost_expression(self, stage: str, yref: Optional[ca.SX] = None):
        """
        Compute the cost expression for a given stage.

        :param stage: one of "initial", "path", "terminal"
        """
        suffix = {"initial": "_0", "path": "", "terminal": "_e"}[stage]
        is_terminal = stage == "terminal"

        cost_type = getattr(self.cost, f"cost_type{suffix}")
        W = getattr(self.cost, f"W{suffix}")
        yref_default = getattr(self.cost, f"yref{suffix}")
        yref = yref_default if yref is None else yref

        if cost_type == "LINEAR_LS":
            Vx = getattr(self.cost, f"Vx{suffix}")
            if is_empty(Vx): # uninitialized cost
                return 0.

            y = Vx @ self.model.x
            if not is_terminal:
                y = y + self.cost.Vu @ self.model.u if stage == "path" else y + self.cost.Vu_0 @ self.model.u
                Vz = getattr(self.cost, f"Vz{suffix}")
                if not is_empty(self.model.z):
                    y = y + Vz @ self.model.z if stage == "path" else y + self.cost.Vz_0 @ self.model.z

            residual = y - yref
            cost_dot = 0.5 * (residual.T @ W @ residual)

        elif cost_type == "NONLINEAR_LS":
            cost_y_expr = getattr(self.model, f"cost_y_expr{suffix}")
            residual = cost_y_expr - yref
            cost_dot = 0.5 * (residual.T @ W @ residual)

        elif cost_type == "EXTERNAL":
            cost_dot = getattr(self.model, f"cost_expr_ext_cost{suffix}")

        elif cost_type == "CONVEX_OVER_NONLINEAR":
            psi_expr = getattr(self.model, f"cost_psi_expr{suffix}")
            r_in_psi_expr = getattr(self.model, f"cost_r_in_psi_expr{suffix}")
            y_expr = getattr(self.model, f"cost_y_expr{suffix}")
            cost_dot = ca.substitute(psi_expr, r_in_psi_expr, y_expr)

        else:
            raise ValueError(f"Unknown cost type {cost_type}.")

        return cost_dot


    def get_initial_cost_expression(self, yref: Optional[ca.SX] = None):
        return self._get_cost_expression("initial", yref)


    def get_path_cost_expression(self, yref: Optional[ca.SX] = None):
        return self._get_cost_expression("path", yref)


    def get_terminal_cost_expression(self, yref: Optional[ca.SX] = None):
        return self._get_cost_expression("terminal", yref)


    def create_default_initial_iterate(self) -> AcadosOcpIterate:
        """
        Create a default initial iterate for the OCP.
        """
        self.make_consistent()
        dims = self.dims

        if self.constraints.has_x0:
            x_traj = (self.solver_options.N_horizon+1) * [self.constraints.x0]
        else:
            x_traj = (self.solver_options.N_horizon+1) * [np.zeros(dims.nx)]
        u_traj = self.solver_options.N_horizon * [np.zeros(self.dims.nu)]
        z_traj = self.solver_options.N_horizon * [np.zeros(self.dims.nz)]
        sl_traj = [np.zeros(self.dims.ns_0)] + (self.solver_options.N_horizon-1) * [np.zeros(self.dims.ns)] + [np.zeros(self.dims.ns_e)]
        su_traj = [np.zeros(self.dims.ns_0)] + (self.solver_options.N_horizon-1) * [np.zeros(self.dims.ns)] + [np.zeros(self.dims.ns_e)]

        pi_traj = self.solver_options.N_horizon * [np.zeros(self.dims.nx)]

        ni_0 = dims.nbu + dims.nbx_0 + dims.nh_0 + dims.nphi_0 + dims.ng + dims.ns_0
        ni = dims.nbu + dims.nbx + dims.nh + dims.nphi + dims.ng + dims.ns
        ni_e = dims.nbx_e + dims.nh_e + dims.nphi_e + dims.ng_e + dims.ns_e
        lam_traj = [np.zeros(2*ni_0)] + (self.solver_options.N_horizon-1) * [np.zeros(2*ni)] + [np.zeros(2*ni_e)]

        iterate = AcadosOcpIterate(
            x=x_traj,
            u=u_traj,
            z=z_traj,
            sl=sl_traj,
            su=su_traj,
            pi=pi_traj,
            lam=lam_traj,
        )
        return iterate

    def reformulate_with_time_transformation(self, dt_as_control: bool = True, dt_min: float = 1e-6, dt_max: float = ACADOS_INFTY):
        """
        Perform a time transformation.
        If dt_as_control is True, the time step dt is implemented as a control such that the time intervals might change for each node.
        Otherwise, dt is implemented as a state with free initial state.
        The new decision variable dt is appended to the state/control variable.
        NOTE: The lower and upper bounds are enforced at all stages (also if dt is implemented as a state).
        """
        if not isinstance(dt_as_control, (bool, np.bool_)):
            raise TypeError(f"dt_as_control must be a bool, got {type(dt_as_control)}.")
        if not isinstance(dt_min, (int, float, np.number)) or not isinstance(dt_max, (int, float, np.number)):
            raise TypeError("dt_min and dt_max must be real numbers.")
        if not np.isfinite(dt_min) or dt_min < 0:
            raise ValueError(f"dt_min must be finite and positive, got {dt_min}.")
        if dt_max <= dt_min:
            raise ValueError(f"dt_max must be greater than dt_min, got dt_min={dt_min}, dt_max={dt_max}.")
        if not is_empty(self.model.disc_dyn_expr):
            raise NotImplementedError("Time transformation is only supported for continuous-time dynamics.")

        model = self.model
        constraints = self.constraints
        old_nx = casadi_length(model.x)
        old_nu = casadi_length(model.u)
        dt = self.model.get_casadi_symbol()("dt", 1, 1)

        if dt_as_control:
            model.u = ca.vertcat(model.u, dt)
            constraints.idxbu = np.append(constraints.idxbu, old_nu)
            constraints.lbu = np.append(constraints.lbu, dt_min)
            constraints.ubu = np.append(constraints.ubu, dt_max)
        else:
            # Keep an existing x0 fixed for the original states, but leave dt free.
            if constraints.has_x0:
                constraints.remove_x0_elimination()

            model.x = ca.vertcat(model.x, dt)
            model.xdot = ca.vertcat(model.xdot, self.model.get_casadi_symbol()("dt_dot", 1, 1))
            constraints.idxbx_0 = np.append(constraints.idxbx_0, old_nx)
            constraints.lbx_0 = np.append(constraints.lbx_0, dt_min)
            constraints.ubx_0 = np.append(constraints.ubx_0, dt_max)
            constraints.idxbx = np.append(constraints.idxbx, old_nx)
            constraints.lbx = np.append(constraints.lbx, dt_min)
            constraints.ubx = np.append(constraints.ubx, dt_max)
            constraints.idxbx_e = np.append(constraints.idxbx_e, old_nx)
            constraints.lbx_e = np.append(constraints.lbx_e, dt_min)
            constraints.ubx_e = np.append(constraints.ubx_e, dt_max)

        if not is_empty(model.f_expl_expr):
            transformed_f_expl = dt * model.f_expl_expr
            model.f_expl_expr = ca.vertcat(transformed_f_expl, 0) if not dt_as_control else transformed_f_expl

        if not is_empty(model.f_impl_expr):
            warnings.warn("Automatic time transformation with implicit models might lead to unnecessary complex CasADi expressions. Please check or reformulate manually.")
            transformed_f_impl = ca.simplify(dt * ca.substitute(model.f_impl_expr, model.xdot, model.xdot / dt))
            model.f_impl_expr = ca.vertcat(transformed_f_impl, model.xdot[-1]) if not dt_as_control else transformed_f_impl

        self.solver_options.tf = self.solver_options.N_horizon


    def _remap_numerical_data_to_history_augmented_state(self, nx_original: int, n_history: int) -> None:
        """
        Map state-dependent numerical data from the original state x to the augmented state [x_hist, x],
        where x_hist has n_history entries: x0, idxbx_0, idxbx, idxbx_e, idxbinx, C, C_e, Vx_0, Vx, Vx_e.
        """
        constraints, cost = self.constraints, self.cost

        # check everything first, such that nothing is modified if the data is inconsistent
        padded = {}
        for owner, name in [(constraints, "C"), (constraints, "C_e"), (cost, "Vx_0"), (cost, "Vx"), (cost, "Vx_e")]:
            value = getattr(owner, name)
            if is_empty(value):
                continue
            value = np.asarray(value)
            if value.ndim != 2 or value.shape[1] != nx_original:
                raise ValueError(f"{type(owner).__name__}.{name} must have {nx_original} columns (the original state), "
                                 f"got shape {value.shape}.")
            padded[(owner, name)] = np.hstack((np.zeros((value.shape[0], n_history)), value))

        if constraints.has_x0:
            x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
            if x0.size != nx_original:
                raise ValueError(f"constraints.x0 must have length {nx_original} (the original state), got {x0.size}.")

        for (owner, name), value in padded.items():
            setattr(owner, name, value)

        def shift(idx) -> np.ndarray:
            idx = np.asarray(idx)
            return idx if idx.size == 0 else idx + n_history

        # initial state: x0 sets lbx_0, ubx_0, idxbx_0, idxbxe_0 consistently, the history is initialized with zeros
        if constraints.has_x0:
            constraints.x0 = np.concatenate((np.zeros(n_history), x0))
        else:
            constraints.idxbx_0 = shift(constraints.idxbx_0)
        constraints.idxbx = shift(constraints.idxbx)
        constraints.idxbx_e = shift(constraints.idxbx_e)
        constraints.idxbinx = shift(constraints.idxbinx)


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

        Limitations
        -----------
        Symbolic cost and constraint expressions that use the original state remain valid. Numerical data that
        refer to the state is remapped: This includes
        linear constraints (C, C_e),
        state-bound indices (idxbx_0, idxbx, idxbx_e, idxbinx), and
        LINEAR_LS costs (Vx_0, Vx, Vx_e).

        :param N_x_history: number of past states to remember
        :param N_u_history: number of past controls to remember
        :param idxx: indices of states to remember (default: all)
        :param idxu: indices of controls to remember (default: all)

        :return: tuple (x_blocks, u_blocks) of symbolic expressions that give access to the history within the augmented state `self.x`.
                 - x_blocks: list of length N_x_history. x_blocks[i] is the slice of the augmented state holding x_{k-1-i}[idxx], i.e. x_blocks[0] is the previous state and x_blocks[-1] is the oldest remembered one. Each entry has len(idxx) rows.
                 - u_blocks: list of length N_u_history. u_blocks[i] is the slice of the augmented state holding u_{k-1-i}[idxu], i.e. u_blocks[0] is the previous control and u_blocks[-1] is the oldest remembered one. Each entry has len(idxu) rows.
        """
        # Sanity checks
        if N_x_history < 0 or N_u_history < 0:
            raise ValueError("N_x_history and N_u_history must be non-negative.")
        if N_x_history == 0 and N_u_history == 0:
            return [], []

        if self.solver_options.integrator_type not in ["DISCRETE", "IRK", "IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE", "GNSF"]:
            raise ValueError(f'Can only reformulate OCPs with integrator type in "DISCRETE", "IRK", "IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE", "GNSF", got {self.solver_options.integrator_type}.')
        if getattr(self.model, "dyn_ext_fun_type", "casadi") != "casadi":
            raise NotImplementedError("reformulate_with_history only supports dyn_ext_fun_type='casadi'.")

        # Actual reformulation
        x_old = self.model.x
        nx = x_old.shape[0]
        nu = self.model.u.shape[0]

        idxx = check_idx(idxx, nx, "idxx")
        idxu = check_idx(idxu, nu, "idxu")
        nx_h = len(idxx)
        nu_h = len(idxu)

        n_x_hist = N_x_history * nx_h
        n_u_hist = N_u_history * nu_h
        n_hist = n_x_hist + n_u_hist
        if n_hist == 0:
            return [], []

        # done before the model is modified, such that inconsistent data does not leave a half-reformulated OCP
        self._remap_numerical_data_to_history_augmented_state(nx, n_hist)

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

            self.model.substitute(x_old, x_cur)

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
            u_hist_next = [self.model.u[idxu.tolist()]] + u_blocks[:-1]

        self.model.x = x_aug
        if self.solver_options.integrator_type in ["GNSF", "IRK"]:
            self.solver_options.integrator_type = f"{self.solver_options.integrator_type}_WITH_DISCRETE"

            if casadi_length(self.model.disc_dyn_expr) > 0:
                warnings.warn("Reformulation will override non-empty model.disc_dyn_expr.", UserWarning, stacklevel=2)
                self.model.disc_dyn_expr = []

        self.model.disc_dyn_expr = ca.vertcat(*x_hist_next, *u_hist_next, self.model.disc_dyn_expr)

        # labels
        x_labels = getattr(self.model, "x_labels", None)
        if x_labels is not None and len(x_labels) == nx:
            new_labels = []
            for i in range(1, N_x_history + 1):
                new_labels += [f"{x_labels[j]}_prev{i}" for j in idxx]
            u_labels = getattr(self.model, "u_labels", None)
            if u_labels is not None and len(u_labels) == nu:
                for i in range(1, N_u_history + 1):
                    new_labels += [f"{u_labels[j]}_prev{i}" for j in idxu]
            else:
                new_labels += [f"u_prev{i}_{j}" for i in range(1, N_u_history + 1) for j in idxu]
            # the original state comes last
            new_labels += list(x_labels)
            self.model.x_labels = new_labels

        return (x_blocks, u_blocks)


    def formulate_up_down_time_constraints(
        self,
        b_k: Union[ca.SX, ca.MX],
        b_hist: list,
        min_uptime: int = 0,
        min_downtime: int = 0,
        max_uptime: Optional[int] = None,
        max_downtime: Optional[int] = None,
        time_steps: Optional[np.ndarray] = None
    ) -> tuple:
        """
        Formulate minimum/maximum uptime/downtime constraints for ONE binary signal b as linear path constraints
        on a (possibly non-uniform) time grid. Call it once per binary signal to get individual dwell times.

        The rows are appended to constraints.C, D, lg, ug (via add_linear_constraint). Rows whose
        bounds are the same at all stages (always the case on a uniform grid) are registered with these bounds.
        Rows whose bounds vary along the horizon are registered with inactive bounds (+-ACADOS_INFTY): their bounds,
        which are returned stagewise, have to be set in the solver, see AcadosOcpSolver.constraints_set.

        Requires a model augmented with the history of b, see reformulate_with_history. The expressions must be
        scalar and affine in model.x and model.u. With b_hist[i] = b_{k-1-i}, the constraints at stage k are

            min uptime L:     b_{k-j} - b_{k-j-1} <= b_k      for j = 1..L-1, if the time from node k-j to k is < L
            min downtime L:   b_{k-j-1} - b_{k-j} <= 1 - b_k  for j = 1..L-1, if the time from node k-j to k is < L
            max uptime L:     sum_{i=0}^{m} b_{k-i} <= m      no run of ones lasting longer than L
            max downtime L:   sum_{i=0}^{m} b_{k-i} >= 1      no run of zeros lasting longer than L

        where m = m_k is the smallest window such that the nodes k-m, ..., k together last longer than L.
        On a uniform grid m_k = L for all k and a single row is added.

        Durations are measured in multiples of dt0 = solver_options.time_steps[0]. Every time step must be an
        integer multiple of dt0 and the time steps must be non-decreasing. Past (history) samples are assumed to
        be spaced by dt0. Requires solver_options.time_steps to be set (see _make_consistent_discretization).

        :param b_k: scalar expression of the current binary signal, e.g. model.u[0].
        :param b_hist: scalar expressions [b_{k-1}, b_{k-2}, ...] taken from the augmented state.
                       At least max(min_uptime, min_downtime, max_uptime, max_downtime) entries are needed
                       (min_* values <= 1 need no history).
        :param min_uptime: minimum number of dt0 the signal stays 1 after switching on (<= 1: no constraint).
        :param min_downtime: minimum number of dt0 the signal stays 0 after switching off (<= 1: no constraint).
        :param max_uptime: maximum number of dt0 the signal can stay 1 (None: no constraint).
        :param max_downtime: maximum number of dt0 the signal can stay 0 (None: no constraint).
        :param time_steps: optional time steps with respect to which the constraints should be formulated. If None, self.time_steps is used. This is needed to formulated MOCP problems.

        :return: (indices, lg_stagewise, ug_stagewise): indices of the added rows within g, and arrays of
                 shape (N, number of rows) with the lower/upper bounds of these rows at every stage.
        """
        min_uptime, min_downtime, max_uptime, max_downtime = check_up_down_times(
            min_uptime, min_downtime, max_uptime, max_downtime)

        # time grid, in multiples of dt0

        if time_steps is None:
            if self.solver_options.time_steps is None or np.size(self.solver_options.time_steps) == 0:
                self._make_consistent_discretization()
            time_steps = self.solver_options.time_steps

        time_steps = np.asarray(time_steps, dtype=float)
        if time_steps.ndim != 1 or not np.all(np.isfinite(time_steps)) or np.any(time_steps <= 0):
            raise ValueError("time_steps must be a 1D array of finite, strictly positive values.")
        if np.any(np.diff(time_steps) < 0):
            raise ValueError("time_steps must be monotonically non-decreasing.")

        multiples = time_steps / time_steps[0]
        q = np.rint(multiples).astype(int)

        if not np.allclose(multiples, q, rtol=1e-9, atol=1e-9):
            raise ValueError("Every time step must be an integer multiple of time_steps[0].")

        N = len(q)

        # history length: min up/down L reads b_{k-L}, max up/down L reads b_{k-L}
        n_required = up_down_time_history_length(min_uptime, min_downtime, max_uptime, max_downtime)

        if len(b_hist) < n_required:
            raise ValueError(f"Constraints need a history of length {n_required}, but only {len(b_hist)} past values were provided. "
                "Increase N_u_history in reformulate_with_history.")

        # start times of the nodes -n_required, ..., N in units of dt0; samples before the horizon are spaced by dt0
        t = np.concatenate((np.arange(-n_required, 0), np.cumsum(np.concatenate(([0], q)))))

        def start_times(shift: int) -> np.ndarray:
            """Start times of the nodes k + shift for k = 0, ..., N-1."""
            return t[n_required + shift:n_required + shift + N]

        rows = []  # (expression, lg over stages, ug over stages)

        def new_bounds():
            return np.full(N, -ACADOS_INFTY), np.full(N, ACADOS_INFTY)

        # minimum uptime / downtime: a switch at node k-j forces b_k to keep its value as long as less than L has elapsed
        for L, is_up in [(min_uptime, True), (min_downtime, False)]:
            for j in range(1, L):
                active = start_times(0) - start_times(-j) < L
                if not np.any(active):
                    continue
                lg, ug = new_bounds()
                if is_up:
                    lg[active] = 0.0
                    rows.append((b_k - b_hist[j - 1] + b_hist[j], lg, ug))
                else:
                    ug[active] = 1.0
                    rows.append((b_k + b_hist[j] - b_hist[j - 1], lg, ug))

        # maximum uptime / downtime: one row per window length that occurs along the horizon
        for L, is_up in [(max_uptime, True), (max_downtime, False)]:
            if L is None:
                continue
            # smallest m >= 0 such that the nodes k-m, ..., k together last longer than L (m <= L as steps are >= dt0)
            windows = np.argmax([start_times(1) - start_times(-m) > L for m in range(L + 1)], axis=0)
            for m in sorted(set(windows.tolist())):
                lg, ug = new_bounds()
                active = windows == m
                if is_up:
                    ug[active] = float(m)
                else:
                    lg[active] = 1.0
                rows.append((b_k + sum(b_hist[:m]), lg, ug))

        if len(rows) == 0:
            return np.array([], dtype=int), np.zeros((N, 0)), np.zeros((N, 0))

        # affine coefficients: g = C x + D u + offset
        x, u = self.model.x, self.model.u
        nx, nu = casadi_length(x), casadi_length(u)
        g = ca.vertcat(*[r[0] for r in rows])
        affine_fun = ca.Function("dwell_time_affine", [x, u], [g, ca.jacobian(g, x), ca.jacobian(g, u)])
        offset, C, D = [np.asarray(v.full()) for v in affine_fun(np.zeros(nx), np.zeros(nu))]
        offset = offset.reshape(-1)

        # the signals must be affine: compare with the linearization at a random point
        rng = np.random.default_rng(0)
        x_r, u_r = rng.standard_normal(nx), rng.standard_normal(nu)
        g_r = np.asarray(affine_fun(x_r, u_r)[0].full()).reshape(-1)
        if not np.allclose(g_r, C @ x_r + D @ u_r + offset, rtol=1e-9, atol=1e-9):
            raise ValueError("b_k and b_hist must be scalar affine expressions of model.x and model.u.")

        def shift(bound: np.ndarray, row: int) -> np.ndarray:
            """Account for a constant offset in the expression, keep inactive bounds inactive."""
            finite = np.abs(bound) < ACADOS_INFTY
            return np.where(finite, bound - offset[row], bound)

        lg_all = np.stack([shift(r[1], i) for i, r in enumerate(rows)], axis=1)  # (N, n_rows)
        ug_all = np.stack([shift(r[2], i) for i, r in enumerate(rows)], axis=1)

        constant = np.all((lg_all == lg_all[0]) & (ug_all == ug_all[0]), axis=0)
        indices = self.add_linear_constraint(C, D, np.where(constant, lg_all[0], -ACADOS_INFTY),
                                             np.where(constant, ug_all[0], ACADOS_INFTY))
        return indices, lg_all, ug_all

    @classmethod
    def from_dict(cls, dict: dict) -> 'AcadosOcp':

        ocp = cls()

        for field in dict.keys():
            if field in ('constraints', 'cost', 'solver_options', 'model', 'dims', 'code_gen_options'):
                field_dict = dict.get(field)

                if field_dict is not None:
                    setattr(ocp, field, type(getattr(ocp, field)).from_dict(field_dict))
                else:
                    raise Exception(f"Failed to load OCP from json. Field {field} is not provided.")
            elif field in ('simulink_opts', 'ros_opts'):
                val = dict.get(field)
                if not is_none_or_empty_list(val):
                    if field == 'simulink_opts':
                        setattr(ocp, 'simulink_opts', AcadosOcpSimulinkOptions.from_dict(val))
                    elif field == 'ros_opts':
                        setattr(ocp, 'ros_opts', AcadosOcpRosOptions.from_dict(val))
            elif isinstance(getattr(cls, field, None), RemovedAttribute):
                # e.g. top-level code_export_directory written by the MATLAB interface,
                # the values are contained in code_gen_options
                continue
            else:
                setattr(ocp, field, dict.get(field))

        # ocp.make_consistent()
        return ocp


    @classmethod
    def from_json(cls, json_file: str) -> 'AcadosOcp':
        """
        Loads json file to dict and calls from_dict method.

        NOTE: Loading an OCP from a json file and dumping it back to json might lead to small differences.
        In particular, regarding paths and when not calling make_consistent before dumping to json.
        """

        # load json
        with open(json_file, 'r') as f:
            acados_ocp_json = json.load(f)

        ocp = cls.from_dict(acados_ocp_json)

        # store absolute json path
        ocp.code_gen_options.json_file = os.path.abspath(json_file)

        return ocp
