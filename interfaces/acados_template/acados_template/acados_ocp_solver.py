#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import copy
import importlib
import json
import os
import shutil
import sys
import time
import warnings

from ctypes import (POINTER, byref, c_char_p, c_double, c_int, c_bool,
                    c_void_p, cast)
if os.name == 'nt':
    from ctypes import wintypes
    from ctypes import WinDLL as DllLoader
else:
    from ctypes import CDLL as DllLoader
from datetime import datetime
from typing import Union, Optional, List, Tuple, Sequence, Dict

import casadi as ca
import numpy as np
import scipy.linalg
from .builders import CMakeBuilder
from .acados_ocp import AcadosOcp
from .acados_multiphase_ocp import AcadosMultiphaseOcp
from .gnsf import detect_gnsf_structure
from .utils import RemovedAttribute
from .utils import (get_shared_lib_ext, get_shared_lib_prefix, get_shared_lib_dir, get_shared_lib,
                    make_object_json_dumpable, verbose_system_call,
                    acados_lib_is_compiled_with_openmp, set_directory, status_to_str, hash_class_instance,
                    compare_ocp_formulations, AcadosOcpQpDiagnostics)
from .acados_ocp_iterate import AcadosOcpIterate, AcadosOcpIterates, AcadosOcpFlattenedIterate


class AcadosOcpSolver:
    """
    Class to interact with the acados OCP solver C object.

    :param ocp: type :py:class:`~acados_template.acados_ocp.AcadosOcp` or :py:class:`~acados_template.acados_multiphase_ocp.AcadosMultiphaseOcp` (description of the OCP for acados)
    :param json_file: name for the json file used to render the templated code (default: ``acados_ocp_nlp.json``)
    """
    if os.name == 'nt':
        dlclose = DllLoader('kernel32', use_last_error=True).FreeLibrary
        dlclose.argtypes = [wintypes.HMODULE]
        winmode = 8 # why 8? what does that mean?
    else:
        dlclose = DllLoader(None).dlclose
        dlclose.argtypes = [c_void_p]
        winmode = None

    @property
    def acados_lib_uses_omp(self,):
        """``acados_lib_uses_omp`` - flag indicating whether the acados library has been compiled with openMP."""
        return self.__acados_lib_uses_omp

    @property
    def acados_lib(self,):
        """``acados_lib`` - acados shared library"""
        return self.__acados_lib

    @property
    def shared_lib(self,):
        """``shared_lib`` - solver shared library"""
        return self.__shared_lib

    @property
    def status(self) -> int:
        """
        Returns the status of the last solver call.

        Status codes:
            - 0: Success (ACADOS_SUCCESS)
            - 1: NaN detected (ACADOS_NAN_DETECTED)
            - 2: Maximum number of iterations reached (ACADOS_MAXITER)
            - 3: Minimum step size reached (ACADOS_MINSTEP)
            - 4: QP solver failed (ACADOS_QP_FAILURE)
            - 5: Solver created (ACADOS_READY)
            - 6: Problem unbounded (ACADOS_UNBOUNDED)
            - 7: Solver timeout (ACADOS_TIMEOUT)
            - 8: QP scaling could not satisfy bounds (ACADOS_QPSCALING_BOUNDS_NOT_SATISFIED); NOTE: this status is typically not returned by the solver, but can be checked via `get_stats('qpscaling_status')`
            - 9: Problem is infeasible (ACADOS_INFEASIBLE)
            - 10: Infeasibility detection failed, i.e. the feasibility stage could neither prove feasibility nor infeasibility (ACADOS_INFEASIBILITY_DETECTION_FAILED)

        See `return_values` in https://github.com/acados/acados/blob/main/acados/utils/types.h
        """
        return self._status

    @property
    def ocp(self,):
        """ The OCP description from which the solver was created."""
        return self.__ocp

    @staticmethod
    def generate(ocp: Union[AcadosOcp, AcadosMultiphaseOcp],
                 cmake_builder: Optional[CMakeBuilder] = None,
                 verbose: bool = True):
        """
        Generates the code for an acados OCP solver, given the description in ocp.

        :param ocp: type Union[AcadosOcp, AcadosMultiphaseOcp] - description of the OCP for acados
        :param cmake_builder: type :py:class:`~acados_template.builders.CMakeBuilder` generate a `CMakeLists.txt` and use
               the `CMake` pipeline instead of a `Makefile` (`CMake` seems to be the better option in conjunction with
               `MS Visual Studio`); default: `None`
        :param verbose: indicating if warnings are printed
        """

        # make consistent
        ocp.make_consistent(verbose=verbose)

        # module dependent post processing
        if isinstance(ocp, AcadosMultiphaseOcp):
            integrator_types = ocp.mocp_opts.integrator_type
            for i, integrator_type in enumerate(integrator_types):
                if integrator_type not in {'GNSF', 'GNSF_WITH_DISCRETE'}:
                    continue
                model = ocp.model[i]
                if model.gnsf_model is not None:
                    continue
                dims = ocp.phases_dims[i]
                if integrator_type == 'GNSF_WITH_DISCRETE' and dims.nx_cont > 0:
                    model_gnsf = copy.copy(model)
                    dims_gnsf = copy.copy(dims)
                    nx_discr = dims.nx_discr
                    model_gnsf.x = model.x[nx_discr:]
                    model_gnsf.u = ca.vertcat(model.u, model.x[:dims.nu_cont - dims.nu])
                    dims_gnsf.nx = dims.nx_cont
                    dims_gnsf.nu = dims.nu_cont
                    detect_gnsf_structure(model_gnsf, dims_gnsf)
                    model.gnsf_model = model_gnsf.gnsf_model
                elif integrator_type == 'GNSF':
                    detect_gnsf_structure(model, dims)
        elif ocp.solver_options.integrator_type in {'GNSF', 'GNSF_WITH_DISCRETE'}:
            if 'gnsf_model' in ocp.__dict__:
                raise ValueError("AcadosSim should not have gnsf_model, loading GNSF model functions from json is deprecated.")
            elif ocp.model.gnsf_model is not None:
                # user provided GNSF model
                pass
            else:
                model = ocp.model
                if ocp.solver_options.integrator_type == 'GNSF_WITH_DISCRETE' and ocp.dims.nx_cont > 0:
                    model = copy.copy(model)
                    dims = copy.copy(ocp.dims)
                    nx_discr = ocp.dims.nx_discr
                    model.x = ocp.model.x[nx_discr:]
                    model.u = ca.vertcat(ocp.model.u, ocp.model.x[:dims.nu_cont - dims.nu])
                    dims.nx = ocp.dims.nx_cont
                    dims.nu = ocp.dims.nu_cont
                    detect_gnsf_structure(model, dims)
                    ocp.model.gnsf_model = model.gnsf_model
                elif ocp.solver_options.integrator_type == 'GNSF':
                    detect_gnsf_structure(model, ocp.dims)

        if ocp.solver_options.qp_solver in ['PARTIAL_CONDENSING_QPDUNES']:
            print(f"NOTE: The selected QP solver {ocp.solver_options.qp_solver} does not support one-sided constraints yet.")

        # generate code (external functions and templated code)
        t0 = time.time()
        ocp.generate_external_functions()
        t1 = time.time()
        if verbose:
            print(f"External functions generated in {1000*(t1-t0):.3f} ms.")

        ocp.dump_to_json()

        t0 = time.time()
        ocp.render_templates(cmake_builder=cmake_builder)
        t1 = time.time()
        if verbose:
            print(f"Templated solver code generated in {1000*(t1-t0):.3f} ms.")

        # copy custom update function
        if ocp.solver_options.custom_update_filename != "" and ocp.solver_options.custom_update_copy:
            target_location = os.path.join(ocp.code_gen_options.code_export_directory, ocp.solver_options.custom_update_filename)
            shutil.copyfile(ocp.solver_options.custom_update_filename, target_location)
        if ocp.solver_options.custom_update_header_filename != "" and ocp.solver_options.custom_update_copy:
            target_location = os.path.join(ocp.code_gen_options.code_export_directory, ocp.solver_options.custom_update_header_filename)
            shutil.copyfile(ocp.solver_options.custom_update_header_filename, target_location)


    @staticmethod
    def build(code_export_dir, with_cython=False, cmake_builder: CMakeBuilder = None, verbose: bool = True):
        """
        Builds the code for an acados OCP solver, that has been generated in code_export_dir.

        :param code_export_dir: directory in which acados OCP solver has been generated, see generate()
        :param with_cython: option indicating if the cython interface is build, default: False.
        :param cmake_builder: type :py:class:`~acados_template.builders.CMakeBuilder` generate a `CMakeLists.txt` and use
                   the `CMake` pipeline instead of a `Makefile` (`CMake` seems to be the better option in conjunction with
                   `MS Visual Studio`); default: `None`
        :param verbose: indicating if build command is printed
        """
        t0 = time.time()
        with set_directory(code_export_dir):
            if os.name == 'nt':
                make_cmd = 'mingw32-make'
            else:
                make_cmd = 'make'

            if with_cython:
                verbose_system_call([make_cmd, 'clean_ocp_cython'], verbose)
                verbose_system_call([make_cmd, 'ocp_cython'], verbose)
            else:
                if cmake_builder is not None:
                    cmake_builder.exec(code_export_dir, verbose)
                else:
                    verbose_system_call([make_cmd, 'clean_ocp_shared_lib'], verbose)
                    verbose_system_call([make_cmd, 'ocp_shared_lib'], verbose)

        t1 = time.time()

        if verbose:
            print(f"Build completed in {1000*(t1-t0):.3f} ms.")


    @staticmethod
    def create_cython_solver(ocp: AcadosOcp, build: bool = True, generate: bool = True, cmake_builder: CMakeBuilder = None,
                             verbose=True, check_reuse_possible=True,
                tol_code_reuse: float = 1e-13):
        """
        Returns an `AcadosOcpSolverCython` object.

        This is an alternative Cython based Python wrapper to the acados OCP solver in C.
        This offers faster interaction with the solver, because getter and setter calls, which include shape checking are done in compiled C code.

        The default wrapper `AcadosOcpSolver` is based on ctypes.
        """
        ocp.make_consistent(verbose=verbose)

        if check_reuse_possible and (not generate or not build):
            # Check if existing code can be reused
            reuse_possible = AcadosOcpSolver.is_code_reuse_possible(ocp, verbose, tol_code_reuse)
            if not reuse_possible:
                generate = True
                build = True
                if verbose:
                    print("Code reuse not possible! Setting generate and build to True.")
            elif verbose:
                print("Code reuse possible, skipping code generation.")

        if generate:
            AcadosOcpSolver.generate(ocp, cmake_builder=cmake_builder, verbose=verbose)

        if build:
            AcadosOcpSolver.build(ocp.code_gen_options.code_export_directory, with_cython=True, cmake_builder=cmake_builder, verbose=verbose)

        importlib.invalidate_caches()
        sys.path.append(os.path.dirname(ocp.code_gen_options.code_export_directory))
        ocp_solver_pyx = importlib.import_module(f'{os.path.split(ocp.code_gen_options.code_export_directory)[1]}.acados_ocp_solver_pyx')

        AcadosOcpSolverCython = getattr(ocp_solver_pyx, 'AcadosOcpSolverCython')
        return AcadosOcpSolverCython(ocp.name, ocp.solver_options.nlp_solver_type, ocp.solver_options.N_horizon,
                                     ocp.solver_options.store_iterates)

    @property
    def save_p_global(self) -> bool:
        return self.__save_p_global

    @property
    def generated(self) -> bool:
        """Indicates whether code was generated or reused."""
        return self.__generated

    @property
    def N(self) -> int:
        return self.__N

    # removed after deprecation
    acados_ocp = RemovedAttribute("AcadosOcpSolver.ocp")
    get_optimal_value_gradient = RemovedAttribute("AcadosOcpSolver.eval_and_get_optimal_value_gradient()")

    def __init__(self, ocp: Union[AcadosOcp, AcadosMultiphaseOcp, None],
                 json_file: Optional[str] = None,
                 build: bool = True, generate: bool = True,
                 cmake_builder: CMakeBuilder = None, verbose: bool = True, save_p_global: bool = False, check_reuse_possible: bool = True,
                 tol_code_reuse: float = 1e-13):

        self.solver_created = False

        if ocp is None:
            raise TypeError(
                "Creating an AcadosOcpSolver without providing the `ocp` formulation (ocp=None) is deprecated. "
                "AcadosOcp/AcadosMultiphaseOcp objects can be loaded using Acados[Multiphase]Ocp.from_json()."
            )
        if not isinstance(ocp, (AcadosOcp, AcadosMultiphaseOcp)):
            raise TypeError('ocp should be of type AcadosOcp or AcadosMultiphaseOcp.')

        if json_file is not None:
            warnings.warn(" The `json_file` argument is deprecated in v0.5.6 and will be removed in a future release. Set AcadosOcp.code_gen_options.json_file instead.", DeprecationWarning, stacklevel=2)
            ocp.code_gen_options.json_file = json_file
        ocp.make_consistent(verbose=verbose)

        # Store a reference to the OCP formulation instead of re-loading its data from json.
        self.__ocp = ocp
        self.__save_p_global = save_p_global
        self.__p_global_values = ocp.p_global_values if save_p_global else np.array([])

        if check_reuse_possible and (not generate or not build):
            # Check if existing code can be reused
            reuse_possible = AcadosOcpSolver.is_code_reuse_possible(ocp, verbose, tol_code_reuse)
            if not reuse_possible:
                generate = True
                build = True
                if verbose:
                    print("Code reuse not possible! Setting generate and build to True.")
            elif verbose:
                print("Code reuse possible, skipping code generation.")

        if generate:
            self.generate(ocp, cmake_builder=cmake_builder, verbose=verbose)
            self.__generated = True
        else:
            self.__generated = False

        # store solver-relevant information directly from the OCP formulation object
        self.__problem_class = "OCP" if isinstance(ocp, AcadosOcp) else "MOCP"
        self.__N = ocp.solver_options.N_horizon

        if self.__problem_class == "OCP":
            self.__has_x0 = ocp.constraints.has_x0
            self.__nbxe_0 = ocp.dims.nbxe_0
        elif self.__problem_class == "MOCP":
            self.__has_x0 = ocp.constraints[0].has_x0
            self.__nbxe_0 = ocp.phases_dims[0].nbxe_0

        code_export_directory = ocp.code_gen_options.code_export_directory

        if build:
            self.build(code_export_directory, with_cython=False, cmake_builder=cmake_builder, verbose=verbose)

        # prepare library loading
        lib_ext = get_shared_lib_ext()
        lib_prefix = get_shared_lib_prefix()
        lib_dir = get_shared_lib_dir()

        # Load acados library to avoid unloading the library.
        # This is necessary if acados was compiled with OpenMP, since the OpenMP threads can't be destroyed.
        # Unloading a library which uses OpenMP results in a segfault (on any platform?).
        # see [https://stackoverflow.com/questions/34439956/vc-crash-when-freeing-a-dll-built-with-openmp]
        # or [https://python.hotexamples.com/examples/_ctypes/-/dlclose/python-dlclose-function-examples.html]
        libacados_name = f'{lib_prefix}acados{lib_ext}'
        libacados_filepath = os.path.join(ocp.code_gen_options.acados_lib_path, '..', lib_dir, libacados_name)
        self.__acados_lib = get_shared_lib(libacados_filepath, self.winmode)

        # find out if acados was compiled with OpenMP
        self.__acados_lib_uses_omp = acados_lib_is_compiled_with_openmp(self.__acados_lib, verbose)

        libocp_solver_name = f'{lib_prefix}acados_ocp_solver_{self.ocp.name}{lib_ext}'
        self.shared_lib_name = os.path.join(code_export_directory, libocp_solver_name)

        # get shared_lib
        self.__shared_lib = get_shared_lib(self.shared_lib_name, self.winmode)

        # create capsule
        getattr(self.__shared_lib, f"{self.ocp.name}_acados_create_capsule").restype = c_void_p
        self.capsule = getattr(self.__shared_lib, f"{self.ocp.name}_acados_create_capsule")()

        # create solver
        getattr(self.__shared_lib, f"{self.ocp.name}_acados_create").argtypes = [c_void_p]
        getattr(self.__shared_lib, f"{self.ocp.name}_acados_create").restype = c_int
        assert getattr(self.__shared_lib, f"{self.ocp.name}_acados_create")(self.capsule)==0
        self.solver_created = True

        # get pointers solver
        self.__get_pointers_solver()

        self._status = 0
        self.time_solution_sens_solve = 0.0
        self.time_solution_sens_lin = 0.0

        # gettable fields
        self.__qp_dynamics_fields = {'A', 'B', 'b'}
        self.__qp_cost_fields = {'Q', 'R', 'S', 'q', 'r', 'zl', 'zu', 'Zl', 'Zu'}
        self.__qp_constraint_fields = {'C', 'D', 'lg', 'ug', 'lbx', 'ubx', 'lbu', 'ubu', 'lls', 'lus', 'lg_mask', 'ug_mask', 'lbx_mask', 'ubx_mask', 'lbu_mask', 'ubu_mask', 'lls_mask', 'lus_mask'}
        self.__qp_constraint_int_fields = {'idxs', 'idxb', 'idxs_rev', 'idxe'}
        self.__qp_pc_hpipm_fields = {'P', 'K', 'Lr', 'p'}
        self.__qp_pc_fields = {'pcond_Q', 'pcond_R', 'pcond_S', 'pcond_A', 'pcond_B', 'pcond_b', 'pcond_q', 'pcond_r', 'pcond_C', 'pcond_D', 'pcond_lg', 'pcond_ug', 'pcond_lbx', 'pcond_ubx', 'pcond_lbu', 'pcond_ubu'}
        self.__qp_fc_fields = {'fcond_H'}
        self.__all_qp_fields = self.__qp_dynamics_fields | self.__qp_cost_fields | self.__qp_constraint_fields | self.__qp_constraint_int_fields | self.__qp_pc_hpipm_fields | self.__qp_pc_fields | self.__qp_fc_fields

        self.__relaxed_qp_dynamics_fields = {f'relaxed_{field}' for field in self.__qp_dynamics_fields}
        self.__relaxed_qp_cost_fields = {f'relaxed_{field}' for field in self.__qp_cost_fields}
        self.__relaxed_qp_constraint_fields = {f'relaxed_{field}' for field in self.__qp_constraint_fields}
        self.__relaxed_qp_constraint_int_fields = {f'relaxed_{field}' for field in self.__qp_constraint_int_fields}
        self.__all_relaxed_qp_fields = self.__relaxed_qp_dynamics_fields | self.__relaxed_qp_cost_fields | self.__relaxed_qp_constraint_fields | self.__relaxed_qp_constraint_int_fields

        # set arg and res types
        self.__acados_lib.ocp_nlp_dims_get_from_attr.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p]
        self.__acados_lib.ocp_nlp_dims_get_from_attr.restype = c_int
        self.__acados_lib.ocp_nlp_eval_params_jac.argtypes = [c_void_p, c_void_p, c_void_p]
        self.__acados_lib.ocp_nlp_eval_lagrange_grad_p.argtypes = [c_void_p, c_void_p, c_char_p, POINTER(c_double)]
        self.__acados_lib.ocp_nlp_out_get.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_in_get.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]

        self.__acados_lib.ocp_nlp_eval_param_sens.argtypes = [c_void_p, c_char_p, c_int, c_int, c_void_p]
        self.__acados_lib.ocp_nlp_eval_param_sens.restype = None

        self.__acados_lib.ocp_nlp_eval_solution_sens_adj_p.argtypes = [c_void_p, c_void_p, c_void_p, c_char_p, c_int, c_void_p]
        self.__acados_lib.ocp_nlp_eval_solution_sens_adj_p.restype = None

        self.__acados_lib.ocp_nlp_solver_opts_set.argtypes = [c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_solver_opts_get.argtypes = [c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_get.argtypes = [c_void_p, c_char_p, c_void_p]

        self.__acados_lib.ocp_nlp_eval_cost.argtypes = [c_void_p, c_void_p, c_void_p]
        self.__acados_lib.ocp_nlp_eval_residuals.argtypes = [c_void_p, c_void_p, c_void_p]
        self.__acados_lib.ocp_nlp_constraints_model_set.argtypes = [c_void_p, c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_constraints_model_get.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p] # TODO check again
        self.__acados_lib.ocp_nlp_cost_model_set.argtypes =  [c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_cost_model_get.argtypes =  [c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]

        self.__acados_lib.ocp_nlp_out_set.argtypes = [c_void_p, c_void_p, c_void_p, c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_set.argtypes = [c_void_p, c_int, c_char_p, c_void_p]

        self.__acados_lib.ocp_nlp_cost_dims_get_from_attr.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, POINTER(c_int)]
        self.__acados_lib.ocp_nlp_cost_dims_get_from_attr.restype = c_int

        self.__acados_lib.ocp_nlp_constraint_dims_get_from_attr.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, POINTER(c_int)]
        self.__acados_lib.ocp_nlp_constraint_dims_get_from_attr.restype = c_int

        self.__acados_lib.ocp_nlp_qp_dims_get_from_attr.argtypes = [c_void_p, c_void_p, c_void_p, c_int, c_char_p, POINTER(c_int)]
        self.__acados_lib.ocp_nlp_qp_dims_get_from_attr.restype = c_int

        self.__acados_lib.ocp_nlp_get_at_stage.argtypes = [c_void_p, c_int, c_char_p, c_void_p]

        self.__acados_lib.ocp_nlp_get_from_iterate.argtypes = [c_void_p, c_int, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_get_from_iterate.restype = c_void_p

        self.__acados_lib.ocp_nlp_dims_get_total_from_attr.argtypes = [c_void_p, c_void_p, c_void_p, c_char_p]
        self.__acados_lib.ocp_nlp_dims_get_total_from_attr.restype = c_int

        self.__acados_lib.ocp_nlp_get_all.argtypes = [c_void_p, c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_get_all.restype = None

        self.__acados_lib.ocp_nlp_set_all.argtypes = [c_void_p, c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_nlp_set_all.restype = None

        self.__acados_lib.ocp_nlp_out_set_values_to_zero.argtypes = [c_void_p, c_void_p, c_void_p]

        self.__acados_lib.ocp_nlp_dump_last_qp_to_json.argtypes = [c_void_p, c_char_p]
        self.__acados_lib.ocp_nlp_dump_last_qp_to_json.restype = None

        getattr(self.shared_lib, f"{self.ocp.name}_acados_solve").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_solve").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_setup_qp_matrices_and_factorize").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_setup_qp_matrices_and_factorize").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_reset").argtypes = [c_void_p, c_int, c_int, c_int, c_int]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_reset").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_custom_update").argtypes = [c_void_p, POINTER(c_double), c_int]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_custom_update").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_create_with_discretization").argtypes = [c_void_p, c_int, c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_create_with_discretization").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_free").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_free").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_free_capsule").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_free_capsule").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params_sparse").argtypes = [c_void_p, c_int, POINTER(c_int), POINTER(c_double), c_int]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params_sparse").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params").argtypes = [c_void_p, c_int, POINTER(c_double), c_int]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params").restype = c_int

        # zoRO getter (only present for zoRO builds)
        self.__zoro_getter = None
        if self.__problem_class == "OCP" and ocp.zoro_description is not None:
            self.__zoro_getter = getattr(self.__shared_lib, f"{self.ocp.name}_acados_get_zoRO_Pk_matrices")
            self.__zoro_getter.argtypes = [c_void_p, POINTER(c_double), c_int]
            self.__zoro_getter.restype  = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_set_p_global_and_precompute_dependencies").argtypes = [c_void_p, POINTER(c_double), c_int]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_set_p_global_and_precompute_dependencies").restype = c_int

        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_time_steps").argtypes = [c_void_p, c_int, c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_time_steps").restype = c_int

        # these do not work for multi phase OCPs
        if self.__problem_class == "OCP":
            getattr(self.shared_lib, f'{self.ocp.name}_acados_update_qp_solver_cond_N').argtypes = [c_void_p, c_int]
            getattr(self.shared_lib, f'{self.ocp.name}_acados_update_qp_solver_cond_N').restype = c_int

        return

    @staticmethod
    def is_code_reuse_possible(ocp: Union[AcadosOcp, AcadosMultiphaseOcp], verbose: bool, tol_code_reuse: float) -> bool:
        try:
            # Check if code_export_dir exists
            if not os.path.exists(ocp.code_gen_options.code_export_directory):
                return False

            # Check if JSON file exists
            if not os.path.exists(ocp.code_gen_options.json_file):
                return False

            # Load existing JSON and extract hash
            with open(ocp.code_gen_options.json_file, 'r') as f:
                existing_data = json.load(f)

            if 'hash' not in existing_data:
                return False

            existing_hash = existing_data['hash']

            # Create hash of current OCP
            current_hash = hash_class_instance(ocp)

            # Compare hashes
            if current_hash == existing_hash:
                print("OCP formulation matches previous via hash, code reuse possible.")
                return True

            if verbose or tol_code_reuse > 0:
                if verbose:
                    print(f"OCP formulation hashes don't match. Checking match with tol_code_reuse = {tol_code_reuse}")

                if not 'problem_class' in existing_data:
                    print('OCP json file has no entry problem_class, cannot load into object.')
                    return False
                elif existing_data['problem_class'] == 'OCP':
                    prev_ocp = AcadosOcp.from_dict(existing_data)
                elif existing_data['problem_class'] == 'MOCP':
                    prev_ocp = AcadosMultiphaseOcp.from_dict(existing_data)
                else:
                    print(f'OCP json file has problem_class entry {existing_data["problem_class"]}, should be OCP or MOCP.')
                    return False

                mismatch = compare_ocp_formulations(ocp, prev_ocp, tol_code_reuse)
                if len(mismatch) == 0:
                    if verbose:
                        print("no mismatches found with respect to tolerance. Continuing with code reuse.")
                    return True
                elif verbose:
                    print("Code reuse not possible\n")
                    print("List of mismatching fields:\n", mismatch)
            return False

        except Exception:
            # If any error occurs during comparison, return False to trigger regeneration
            return False

    def __get_pointers_solver(self):
        """
        Private function to get the pointers for solver
        """
        # get pointers solver
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_opts").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_opts").restype = c_void_p
        self.nlp_opts = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_opts")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_dims").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_dims").restype = c_void_p
        self.nlp_dims = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_dims")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_config").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_config").restype = c_void_p
        self.nlp_config = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_config")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_out").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_out").restype = c_void_p
        self.nlp_out = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_out")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_sens_out").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_sens_out").restype = c_void_p
        self.sens_out = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_sens_out")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_in").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_in").restype = c_void_p
        self.nlp_in = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_in")(self.capsule)

        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_solver").argtypes = [c_void_p]
        getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_solver").restype = c_void_p
        self.nlp_solver = getattr(self.shared_lib, f"{self.ocp.name}_acados_get_nlp_solver")(self.capsule)


    def solve_for_x0(self, x0_bar, fail_on_nonzero_status=True, print_stats_on_failure=True):
        """
        Wrapper around `solve()` which sets initial state constraint, solves the OCP, and returns u0.
        """
        self.set(0, "lbx", x0_bar)
        self.set(0, "ubx", x0_bar)

        self._status = self.solve()

        if self.status != 0:
            if print_stats_on_failure:
                self.print_statistics()
            if fail_on_nonzero_status:
                raise RuntimeError(f'AcadosOcpSolver returned status {self.status} ({status_to_str(self.status)})')
            elif print_stats_on_failure:
                warnings.warn(f'AcadosOcpSolver returned status {self.status} ({status_to_str(self.status)})')

        u0 = self.get(0, "u")
        return u0


    def solve(self) -> int:
        """
        Solve the ocp with current input.

        :return: status of the solver
        """
        self._status = getattr(self.shared_lib, f"{self.ocp.name}_acados_solve")(self.capsule)

        return self.status

    def setup_qp_matrices_and_factorize(self) -> int:
        """
        This function sets up the QP and factorizes Hessian matrix.

        The current NLP iterate is used to setup the QP iterate, which includes t-slacks.
        The t and lambda values are clipped according to `solution_sens_qp_t_lam_min` to avoid ill-conditioning.
        Then the Hessian matrix is factorized.

        To obtain accurate solution sensitivities from acados, this function should be called before calling `eval_solution_sensitivity`, or `eval_adjoint_solution_sensitivity()`.

        This is only implemented for HPIPM and PARTIAL_CONDENSING_DAQP without condensing.
        """
        if self.ocp.solver_options.qp_solver not in ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_DAQP']:
            raise NotImplementedError('This function is only implemented for PARTIAL_CONDENSING_HPIPM, FULL_CONDENSING_HPIPM and PARTIAL_CONDENSING_DAQP!')
        opts = self.ocp.code_gen_options
        if self.ocp.solver_options.qp_solver == 'PARTIAL_CONDENSING_DAQP' and not (opts.with_solution_sens_wrt_params_forw or opts.with_solution_sens_wrt_params_adj):
            raise ValueError("Solution sensitivities with PARTIAL_CONDENSING_DAQP are only available if with_solution_sens_wrt_params_forw or with_solution_sens_wrt_params_adj is set to True.")

        self._status = getattr(self.shared_lib, f"{self.ocp.name}_acados_setup_qp_matrices_and_factorize")(self.capsule)

        return self.status


    def get_dim_flat(self, field: str):
        """
        Get dimension of flattened iterate.
        """
        if field not in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p']:
            raise ValueError(f'AcadosOcpSolver.get_dim_flat(field={field}): \'{field}\' is an invalid argument.')

        return self.__acados_lib.ocp_nlp_dims_get_total_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, field.encode('utf-8'))


    def custom_update(self, data_: np.ndarray):
        """
        A custom function that can be implemented by a user to be called between solver calls.
        By default this does nothing.
        The idea is to have a convenient wrapper to do complex updates of parameters and numerical data efficiently in C,
        in a function that is compiled into the solver library and can be conveniently used in the Python environment.
        """
        data = np.ascontiguousarray(data_, dtype=np.float64)
        c_data = cast(data.ctypes.data, POINTER(c_double))
        data_len = len(data)

        status = getattr(self.shared_lib, f"{self.ocp.name}_acados_custom_update")(self.capsule, c_data, data_len)

        return status


    def reset(self, reset_qp_solver_mem: bool = True, reset_numerical_values: bool = False, reset_solver_options: bool = False, reset_x_to_x0_bar: bool = False):
        """
        Reset the solver.
        A reset sets all primal-dual iterates as well as the internal memory of the integrators to zero.
        It also resets the internal solver memory that is carried between solver calls, i.e. the memory of the globalization strategy,
        the adaptive Levenberg-Marquardt parameters, the memory of the oscillation detection and the memory of the timeout heuristic.
        Additional behavior can be specified with the reset flags:

        reset_qp_solver_mem: reset the memory of the QP solver, only implemented for PARTIAL_CONDENSING_HPIPM and DAQP. Default: True.
        reset_numerical_values: reset all numerical values including the parameters to the ones specified in the initial OCP description. Default: False.
        reset_solver_options: reset all solver options to the ones specified in the initial OCP description. Default: False.
        reset_x_to_x0_bar: reset the state trajectory to x0_bar (this can be used only if there is an initial state constraint, internally lbx_0 is used for the reset). For MOCPs with varying state dimension, this uses the first nx[i] entries of lbx_0 for setting x at stage i.

        NOTE: First, the numerical values are reset, then x is set to x0_bar.
        """

        if reset_x_to_x0_bar and not self.__has_x0:
            raise ValueError('reset_x_to_x0_bar can only be used if there is an initial state constraint!')
        getattr(self.shared_lib, f"{self.ocp.name}_acados_reset")(self.capsule, reset_qp_solver_mem, reset_numerical_values, reset_solver_options, reset_x_to_x0_bar)


    def set_new_time_steps(self, new_time_steps):
        """
        Set new time steps.
        Recreates the solver if N changes.

        :param new_time_steps: 1 dimensional np array of new time steps for the solver

        .. note:: This allows for different use-cases: either set a new size of time_steps or a new distribution of
                  the shooting nodes without changing the number, e.g., to reach a different final time. Both cases
                  do not require a new code export and compilation.
        """

        # unlikely but still possible
        if not self.solver_created:
            raise RuntimeError('Solver was not yet created!')

        # check if time steps really changed in value
        if np.array_equal(self.ocp.solver_options.time_steps, new_time_steps):
            return

        N = new_time_steps.size
        new_time_steps_data = cast(new_time_steps.ctypes.data, POINTER(c_double))

        # check if recreation of acados is necessary (no need to recreate acados if sizes are identical)
        if len(self.ocp.solver_options.time_steps) == N:
            assert getattr(self.shared_lib, f"{self.ocp.name}_acados_update_time_steps")(self.capsule, N, new_time_steps_data) == 0
        else:  # recreate the solver with the new time steps
            if self.__problem_class == "MOCP":
                raise ValueError('This function can only be used for single phase OCPs if changing the number of steps!')
            self.solver_created = False

            # delete old memory (analog to __del__)
            getattr(self.shared_lib, f"{self.ocp.name}_acados_free")(self.capsule)

            # create solver with new time steps
            assert getattr(self.shared_lib, f"{self.ocp.name}_acados_create_with_discretization")(self.capsule, N, new_time_steps_data) == 0

            self.solver_created = True

            # get pointers solver
            self.__get_pointers_solver()

        # store time_steps, N
        self.ocp.solver_options.time_steps = new_time_steps
        self.__N = N
        self.ocp.solver_options.Tsim = self.ocp.solver_options.time_steps[0]


    def update_qp_solver_cond_N(self, qp_solver_cond_N: int):
        """
        Recreate solver with new value `qp_solver_cond_N` with a partial condensing QP solver.
        This function is relevant for code reuse, i.e., if either `set_new_time_steps(...)` is used or
        the influence of a different `qp_solver_cond_N` is studied without code export and compilation.

        :param qp_solver_cond_N: new number of condensing stages for the solver

        .. note:: This function can only be used in combination with a partial condensing QP solver.

        .. note:: After `set_new_time_steps(...)` is used and depending on the new number of time steps it might be
                  necessary to change `qp_solver_cond_N` as well (using this function), i.e., typically
                  `qp_solver_cond_N < N`.
        """
        if self.__problem_class == "MOCP":
            raise ValueError('This function can only be used for single phase OCPs!')

        # unlikely but still possible
        if not self.solver_created:
            raise RuntimeError('Solver was not yet created!')
        if self.N < qp_solver_cond_N:
            raise ValueError('Setting qp_solver_cond_N to be larger than N does not work!')
        if self.ocp.solver_options.qp_solver_cond_N != qp_solver_cond_N:
            self.solver_created = False

            # recreate the solver
            assert getattr(self.shared_lib, f'{self.ocp.name}_acados_update_qp_solver_cond_N')(self.capsule, qp_solver_cond_N) == 0

            # store the new value
            self.ocp.solver_options.qp_solver_cond_N = qp_solver_cond_N
            self.solver_created = True

            # get pointers solver
            self.__get_pointers_solver()


    def eval_and_get_optimal_value_gradient(self, with_respect_to: str = "initial_state") -> np.ndarray:
        """
        Returns the gradient of the optimal value function w.r.t. what is specified in `with_respect_to`.

        .. note:: This function only returns reasonable values if the solver has converged for the current problem instance.

        Notes:

        - for field `initial_state`, the gradient is the Lagrange multiplier of the initial state constraint.
        The gradient computation consists of adding the Lagrange multipliers corresponding to the upper and lower bound of the initial state.

        - for field `initial_control`, the gradient is the Lagrange multiplier of the initial control constraint.
        The gradient computation consists of adding the Lagrange multipliers corresponding to the upper and lower bound of the initial control.
        This requires the OCP to have control bounds with lbu = ubu at the first stage, i.e. the gradient of the state-action value function or Q-function is computed.
        NOTE: requires non-slacked nbu constraints.

        - for field `p_global`, the gradient of the Lagrange function w.r.t. the global parameters is computed.

        :param with_respect_to: string in ["initial_state", "initial_control", "p_global"]
        """

        if with_respect_to == "initial_state":
            if not self.__has_x0:
                raise ValueError("OCP does not have an initial state constraint.")

            nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "x".encode('utf-8'))
            nbu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lbu".encode('utf-8'))
            ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "sl".encode('utf-8'))

            lam = self.get(0, 'lam')
            nlam_non_slack = lam.shape[0]//2 - ns
            grad = lam[nbu:nbu+nx] - lam[nlam_non_slack+nbu : nlam_non_slack+nbu+nx]

        elif with_respect_to == "initial_control":
            nu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "u".encode('utf-8'))
            nbu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lbu".encode('utf-8'))
            ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "sl".encode('utf-8'))
            lbu = self.get_from_qp_in(0, 'lbu')
            ubu = self.get_from_qp_in(0, 'ubu')

            if not (nbu == nu and np.all(lbu == ubu)):
                raise ValueError("OCP does not have an equality constraint on the initial control.")

            lam = self.get(0, 'lam')
            nlam_non_slack = lam.shape[0]//2 - ns
            grad = lam[:nbu] - lam[nlam_non_slack : nlam_non_slack+nbu]

        elif with_respect_to == "p_global":
            np_global = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "p_global".encode('utf-8'))

            field = "p_global".encode('utf-8')
            t0 = time.time()
            grad = np.zeros((np_global,), dtype=np.float64, order='C')
            c_grad_p = cast(grad.ctypes.data, POINTER(c_double))
            self.__acados_lib.ocp_nlp_eval_lagrange_grad_p(self.nlp_solver, self.nlp_in, field, c_grad_p)
            self.time_value_grad = time.time() - t0

        else:
            raise ValueError(f"AcadosOcpSolver.eval_and_get_optimal_value_gradient(): Unknown field: with_respect_to = {with_respect_to}")
        return grad


    def eval_and_get_optimal_value_hessian(self, with_respect_to: str = "initial_state") -> np.ndarray:
        """
        Computes and returns the hessian of the optimal value function w.r.t. what is specified in `with_respect_to`.

        .. note::  Correct computation of the optimal value hessian requires: \n
            (1) HPIPM or PARTIAL_CONDENSING_DAQP as QP solver, \n
            (2) the usage of an exact Hessian, \n
            (3) positive definiteness of the full-space Hessian if the square-root version of the Riccati recursion is used
                OR positive definiteness of the reduced Hessian if the classic Riccati recursion is used (compare: `solver_options.qp_solver_ric_alg`), \n
            (4) the last interaction before calling this function should involve the solution of the QP at the NLP solution.
                This can happen as call to `solve()` with at least 1 QP being solved or `setup_qp_matrices_and_factorize()`, \n

        :param with_respect_to: string in ["initial_state"]
        """

        if with_respect_to == "initial_state":

            if not self.__has_x0:
                raise ValueError("OCP does not have an initial state constraint.")

            res_dict = self.eval_solution_sensitivity(0, with_respect_to="initial_state", return_sens_x=False, return_sens_u=False, return_sens_lam=True)

            d_lam_d_initial_state = res_dict['sens_lam'] # Jacobian of all lambdas at initial stage w.r.t. the initial state

            # lbu lbx lg lh lphi ubu ubx ug uh uphi
            nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "x".encode('utf-8'))
            nbu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lbu".encode('utf-8'))
            ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "sl".encode('utf-8'))

            nlam = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lam".encode('utf-8'))
            nlam_non_slack = nlam // 2 - ns

            hess = d_lam_d_initial_state[nbu:nbu+nx, :] - d_lam_d_initial_state[nlam_non_slack+nbu : nlam_non_slack+nbu+nx, :]

        # elif with_respect_to == "initial_control":
        #     nbu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lbu".encode('utf-8'))
        #     ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "sl".encode('utf-8'))

        #     nlam = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "lam".encode('utf-8'))
        #     nlam_non_slack = nlam // 2 - ns

        #     res_dict = self.eval_solution_sensitivity(0, with_respect_to="initial_control", return_sens_x=False, return_sens_u=False, return_sens_lam=True)
        #     d_lam_d_initial_control = res_dict['sens_lam'] # Jacobian of all lambdas at initial stage w.r.t. the initial control

        #     hess = d_lam_d_initial_control[:nbu, :] - d_lam_d_initial_control[nlam_non_slack : nlam_non_slack+nbu, :]

        else:
            raise NotImplementedError(f"eval_and_get_optimal_value_hessian is not implemented for {with_respect_to=}.")

        return hess


    def _ensure_solution_sensitivities_available(self, parametric=True, forward=False) -> None:
        if self.__problem_class == "MOCP":
            raise ValueError("Solution sensitivities are not implemented for multiphase OCPs.")

        self.ocp.ensure_solution_sensitivities_available(parametric=parametric, forward=forward)


    def eval_solution_sensitivity(self,
                                  stages: Union[int, List[int]],
                                  with_respect_to: str,
                                  return_sens_x: bool = True,
                                  return_sens_u: bool = True,
                                  return_sens_pi: bool = False,
                                  return_sens_lam: bool = False,
                                  return_sens_su: bool = False,
                                  return_sens_sl: bool = False,
                                  sanity_checks: bool = True,
                                  ) \
                -> Dict:
        """
        Evaluate the sensitivity of the current solution x_i, u_i with respect to the initial state or the parameters for all stages i in `stages`.

        :param stages: stages for which the sensitivities are returned, int or list of int
        :param with_respect_to: string in ["initial_state", "p_global"]
        :param return_sens_x: Flag indicating whether sensitivities of x should be returned. Default: True.
        :param return_sens_u: Flag indicating whether sensitivities of u should be returned. Default: True.
        :param return_sens_pi: Flag indicating whether sensitivities of pi should be returned. Default: False.
        :param return_sens_lam: Flag indicating whether sensitivities of lam should be returned. Default: False.
        :param return_sens_su: Flag indicating whether sensitivities of su should be returned. Default: False.
        :param return_sens_sl: Flag indicating whether sensitivities of sl should be returned. Default: False.
        :param sanity_checks: bool - whether to perform sanity checks, turn off for minimal overhead, default: True

        :return: A dictionary with the solution sensitivities with fields sens_x, sens_u, sens_pi, sens_lam, sens_su, sens_sl if corresponding flags were set.
                  If stages is a list, sens_x, sens_lam, sens_su, sens_sl is a list of the same length.
                  For sens_u, sens_pi, the list has length len(stages) or len(stages)-1 depending on whether N is included or not.
                  If stages is a scalar, the returned sensitivities are np.ndarrays of shape (nfield[stages], ngrad).

        .. note::  Correct computation of sensitivities requires: \n
            (1) HPIPM or PARTIAL_CONDENSING_DAQP as QP solver, \n
            (2) the usage of an exact Hessian, \n
            (3) positive definiteness of the full-space Hessian if the square-root version of the Riccati recursion is used
                OR positive definiteness of the reduced Hessian if the classic Riccati recursion is used (compare: `solver_options.qp_solver_ric_alg`), \n
            (4) the last interaction before calling this function should involve the solution of the QP at the NLP solution.
                This can happen as call to `solve()` with at least 1 QP being solved or `setup_qp_matrices_and_factorize()`
                (required with DAQP and binary constraints), \n

        .. note:: Timing of the sensitivities computation consists of time_solution_sens_lin, time_solution_sens_solve.
        .. note:: Solution sensitivities with respect to parameters are currently implemented assuming the parameter vector p is global within the OCP, i.e. p=p_i with i=0, ..., N.
        .. note:: Solution sensitivities with respect to parameters are currently implemented only for parametric discrete dynamics, parametric external costs and parametric nonlinear constraints (h).
        """

        stages_is_list = isinstance(stages, list)
        stages_ = stages if stages_is_list else [stages]

        sens_x = []
        sens_u = []
        sens_pi = []
        sens_lam = []
        sens_sl = []
        sens_su = []

        if sanity_checks:
            for s in stages_:
                if not isinstance(s, int) or s < 0 or s > self.N:
                    raise TypeError(f"AcadosOcpSolver.eval_solution_sensitivity(): stages need to be int or list[int] and in [0, N], got stages = {stages_}.")

        if with_respect_to == "initial_state":
            nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "x".encode('utf-8'))
            ngrad = nx
            field = "ex"
            if sanity_checks:
                self._ensure_solution_sensitivities_available(parametric=False)

        elif with_respect_to == "p_global":
            np_global = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "p_global".encode('utf-8'))
            ngrad = np_global
            field = "p_global"
            if sanity_checks:
                self._ensure_solution_sensitivities_available(forward=True, parametric=True)

            # compute jacobians wrt params in all modules
            t0 = time.time()
            self.__acados_lib.ocp_nlp_eval_params_jac(self.nlp_solver, self.nlp_in, self.nlp_out)
            self.time_solution_sens_lin = time.time() - t0

        else:
            raise ValueError(f"AcadosOcpSolver.eval_solution_sensitivity(): Unknown field: with_respect_to = {with_respect_to}")

        # initialize jacobians with zeros
        for s in stages_:

            if return_sens_x:
                nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "x".encode('utf-8'))
                sens_x.append(np.zeros((nx, ngrad)))

            if return_sens_lam:
                nlam = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "lam".encode('utf-8'))
                sens_lam.append(np.zeros((nlam, ngrad)))

            if return_sens_sl:
                ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "sl".encode('utf-8'))
                sens_sl.append(np.zeros((ns, ngrad)))

            if return_sens_su:
                ns = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "su".encode('utf-8'))
                sens_su.append(np.zeros((ns, ngrad)))

            if s < self.N:
                if return_sens_u:
                    nu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "u".encode('utf-8'))
                    sens_u.append(np.zeros((nu, ngrad)))

                if return_sens_pi:
                    npi = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, s, "pi".encode('utf-8'))
                    sens_pi.append(np.zeros((npi, ngrad)))

        self.time_solution_sens_solve = 0.0
        for k in range(ngrad):
            # evaluate sensitivity
            self.__acados_lib.ocp_nlp_eval_param_sens(self.nlp_solver, field.encode('utf-8'), 0, k, self.sens_out)

            # get timing
            self.time_solution_sens_solve += self.get_stats("time_solution_sensitivities")

            # extract sensitivities
            for n, s in enumerate(stages_):

                if return_sens_x:
                    sens_x[n][:, k] = self.get(s, "sens_x")
                if return_sens_lam:
                    sens_lam[n][:, k] = self.get(s, "sens_lam")
                if return_sens_sl:
                    sens_sl[n][:, k] = self.get(s, "sens_sl")
                if return_sens_su:
                    sens_su[n][:, k] = self.get(s, "sens_su")

                if s < self.N:
                    if return_sens_u:
                        sens_u[n][:, k] = self.get(s, "sens_u")
                    if return_sens_pi:
                        sens_pi[n][:, k] = self.get(s, "sens_pi")

        out = {}

        if return_sens_x:
            out["sens_x"] = sens_x if stages_is_list else sens_x[0]

        if return_sens_u:
            out["sens_u"] = sens_u if stages_is_list else sens_u[0]

        if return_sens_pi:
            out["sens_pi"] = sens_pi if stages_is_list else sens_pi[0]

        if return_sens_lam:
            out["sens_lam"] = sens_lam if stages_is_list else sens_lam[0]

        if return_sens_sl:
            out["sens_sl"] = sens_sl if stages_is_list else sens_sl[0]

        if return_sens_su:
            out["sens_su"] = sens_su if stages_is_list else sens_su[0]

        return out


    def eval_adjoint_solution_sensitivity(self,
                                          seed_x: Optional[Sequence[Tuple[int, np.ndarray]]],
                                          seed_u: Optional[Sequence[Tuple[int, np.ndarray]]],
                                          with_respect_to: str = "p_global",
                                          sanity_checks: bool = True,
                                          ) -> np.ndarray:
        """
        Evaluate the adjoint sensitivity of the solution with respect to the parameters.

        :param seed_x: Sequence of tuples of the form (stage: int, seed_vec: np.ndarray).
                The stage is the stage at which the seed_vec is applied, and seed_vec is the seed for the states at that stage with shape (nx, n_seeds)
        :param seed_u: Sequence of tuples of the form (stage: int, seed_vec: np.ndarray).
                The stage is the stage at which the seed_vec is applied, and seed_vec is the seed for the controls at that stage with shape (nu, n_seeds).
        :param with_respect_to: string in ["p_global"]
        :param sanity_checks: bool - whether to perform sanity checks, turn off for minimal overhead, default: True

        The correct computation of solution of adjoint sensitivities has the same requirements as the computation of solution sensitivities, see the documentation of `eval_solution_sensitivity`.
        """

        # get n_seeds
        if seed_x is None:
            seed_x = []
        elif not isinstance(seed_x, Sequence):
            raise TypeError(f"seed_x should be a Sequence, got {type(seed_x)}")

        if seed_u is None:
            seed_u = []
        elif not isinstance(seed_u, Sequence):
            raise TypeError(f"seed_u should be a Sequence, got {type(seed_u)}")

        if len(seed_x) == 0 and len(seed_u) == 0:
            raise ValueError("seed_x and seed_u cannot both be empty.")
        if len(seed_x) > 0:
            if not isinstance(seed_x[0], tuple) or len(seed_x[0]) != 2:
                raise TypeError(f"seed_x[0] should be tuple of length 2, got seed_x[0] {seed_x[0]}")
            s = seed_x[0][1]
            if not isinstance(s, np.ndarray):
                raise TypeError(f"seed_x[0][1] should be np.ndarray, got {type(s)}")
            n_seeds = seed_x[0][1].shape[1]
        if len(seed_u) > 0:
            if not isinstance(seed_u[0], tuple) or len(seed_u[0]) != 2:
                raise ValueError(f"seed_u[0] should be tuple of length 2, got seed_u[0] {seed_u[0]}")
            s = seed_u[0][1]
            if not isinstance(s, np.ndarray):
                raise TypeError(f"seed_u[0][1] should be np.ndarray, got {type(s)}")
            n_seeds = seed_u[0][1].shape[1]

        if sanity_checks:
            self._ensure_solution_sensitivities_available(forward=False, parametric=True)
            nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "x".encode('utf-8'))
            nu = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "u".encode('utf-8'))

            # check seeds
            for seed, name, dim in [(seed_x, "seed_x", nx), (seed_u, "seed_u", nu)]:
                for stage, seed_stage in seed:
                    if not isinstance(stage, int) or stage < 0 or stage > self.N:
                        raise ValueError(f"AcadosOcpSolver.eval_adjoint_solution_sensitivity(): stage {stage} for {name} is not valid.")
                    if not isinstance(seed_stage, np.ndarray):
                        raise TypeError(f"{name} for stage {stage} should be np.ndarray, got {type(seed_stage)}")
                    if seed_stage.shape != (dim, n_seeds):
                        raise ValueError(f"{name} for stage {stage} should have shape (dim, n_seeds) = ({dim}, {n_seeds}), got {seed_stage.shape}.")

        if with_respect_to == "p_global":
            field = "p_global".encode('utf-8')

            nparam = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, field)

            grad_p = np.zeros((n_seeds, nparam), order='C', dtype=np.float64)
            # NOTE: linearization and solve are done together, full timing is reported as time_solution_sens_solve
            self.time_solution_sens_lin = 0.0

            self.time_solution_sens_solve = 0.0
            for i_seed in range(n_seeds):
                # set seed:
                self.reset_sens_out()
                for (stage, sx) in seed_x:
                    self.set(stage, 'sens_x', sx[:, i_seed])
                for (stage, su) in seed_u:
                    self.set(stage, 'sens_u', su[:, i_seed])

                c_grad_p = cast(grad_p[i_seed, :].ctypes.data, POINTER(c_double))

                # solve adjoint sensitivities
                self.__acados_lib.ocp_nlp_eval_solution_sens_adj_p(self.nlp_solver, self.nlp_in, self.sens_out, field, 0, c_grad_p)
                self.time_solution_sens_solve += self.get_stats("time_solution_sensitivities")

            return grad_p
        else:
            raise NotImplementedError(f"with_respect_to {with_respect_to} not implemented.")


    def get(self, stage_: int, field_: str):
        """
        Get the last solution of the solver.

        :param stage: integer corresponding to shooting node
        :param field: string in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p', 'sens_u', 'sens_pi', 'sens_x', 'sens_lam', 'sens_sl', 'sens_su', 'S_p']

        .. note:: regarding lam: \n
                the inequalities are organized in the following order: \n
                [ lbu lbx lg lh lphi ubu ubx ug uh uphi; \n
                  ls, us]

                If idxs_rev is used the order of [ls, us] is defined by the user.
                If idxs{bu, bx, g, h, phi} are used, the order is: \n
                ls = [lsbu lsbx lsg lsh lsphi] \n
                us = [usbu usbx usg ush usphi]

        .. note:: pi: multipliers for dynamics equality constraints \n
                      lam: multipliers for inequalities \n
                      sl: slack variables of soft lower inequality constraints \n
                      su: slack variables of soft upper inequality constraints \n
        """

        out_fields = ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su']
        in_fields = ['p']
        sens_fields = ['sens_u', 'sens_x', 'sens_pi', 'sens_lam', 'sens_sl', 'sens_su']
        all_fields = out_fields + in_fields + sens_fields + ['S_p', 'zoRO_Pk_mats']


        if (field_ not in all_fields):
            raise ValueError(f'AcadosOcpSolver.get(stage={stage_}, field={field_}): \'{field_}\' is an invalid argument.'
                             f'\n Possible values are {all_fields}.')

        if not isinstance(stage_, int):
            raise TypeError(f'AcadosOcpSolver.get(stage={stage_}, field={field_}): stage index must be an integer, got type {type(stage_)}.')

        if stage_ < 0 or stage_ > self.N:
            raise ValueError(f'AcadosOcpSolver.get(stage={stage_}, field={field_}): stage index must be in [0, {self.N}], got: {stage_}.')

        if stage_ == self.N and field_ == 'pi':
            raise KeyError(f'AcadosOcpSolver.get(stage={stage_}, field={field_}): field \'{field_}\' does not exist at final stage {stage_}.')

        if field_ == "zoRO_Pk_mats":
            # Get dimensions (nx is constant over stages in zoRO)
            nx = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, 0, "x".encode('utf-8'))
            N = self.N
            total_size = (N + 1) * nx * nx

            # Allocate buffer for all P matrices
            P_buffer = np.zeros(total_size, dtype=np.float64)
            P_buffer_ptr = P_buffer.ctypes.data_as(POINTER(c_double))

            # Call the generated function
            if self.__zoro_getter is None:
                raise KeyError("zoRO_Pk_mats not available: solver library has no zoRO getter symbol.")
            status = self.__zoro_getter(self.capsule, P_buffer_ptr, total_size)
            if status != 0:
                raise RuntimeError(f"Failed to get zoRO P matrices, status {status}")

            # Extract the requested stage - reshape with Fortran order since blasfeo writes column-major
            offset = stage_ * nx * nx
            Pk = P_buffer[offset: offset + nx * nx].reshape((nx, nx), order='F')
            return np.array(Pk, order='F', copy=True)

        if field_ == 'S_p':
            if stage_ == self.N:
                 raise ValueError(f'AcadosOcpSolver.get(stage={stage_}, field={field_}): field \'{field_}\' not available at final stage.')

            field = field_.encode('utf-8')

            # 1. Get dimensions
            # Rows = dim of x_{k+1} (stored in "pi" at stage k in acados memory structure)
            nx1 = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, stage_, "pi".encode('utf-8'))
            # Cols = dim of p_k
            np_ = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, stage_, "p".encode('utf-8'))
            # 2. Create output buffer
            out = np.zeros((nx1, np_), dtype=np.float64, order="F")
            out_data = cast(out.ctypes.data, POINTER(c_double))

            # 3. Call specific getter
            self.__acados_lib.ocp_nlp_get_at_stage(self.nlp_solver, stage_, field, out_data)
            return out

        field = field_.replace('sens_', '') if field_ in sens_fields else field_
        field = field.encode('utf-8')

        dims = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, stage_, field)

        out = np.zeros((dims,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        if field_ in in_fields:
            self.__acados_lib.ocp_nlp_in_get(self.nlp_config, self.nlp_dims, self.nlp_in, stage_, field, out_data)
        else:
            out_pointer = self.nlp_out if field_ in out_fields else self.sens_out
            self.__acados_lib.ocp_nlp_out_get(self.nlp_config, self.nlp_dims, out_pointer, stage_, field, out_data)

        return out


    def get_flat(self, field_: str) -> np.ndarray:
        """
        Get concatenation of all stages of last solution of the solver.

        :param field: string in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p', 'p_global']

        .. note:: The parameter 'p_global' has no stage-wise structure and is processed in a memory saving manner by default. \n
                In order to read the 'p_global' parameter, the option 'save_p_global' must be set to 'True' upon instantiation. \n
        """
        if field_ not in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p', 'p_global']:
            raise ValueError(f'AcadosOcpSolver.get_flat(field={field_}): \'{field_}\' is an invalid argument.')

        if field_ == 'p_global':
            if not self.__save_p_global:
                raise ValueError(f'The field \'{field_}\' is not stored within the solver by default. Please set the option \'save_p_global=True\' when instantiating the solver.')
            return self.__p_global_values

        field = field_.encode('utf-8')
        dims = self.__acados_lib.ocp_nlp_dims_get_total_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, field)

        out = np.zeros((dims,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))
        self.__acados_lib.ocp_nlp_get_all(self.nlp_solver, self.nlp_in, self.nlp_out, field, out_data)

        return out


    def set_flat(self, field_: str, value_: np.ndarray) -> None:
        """
        Set concatenation solver initialization .

        :param field: string in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p']
        """
        field = field_.encode('utf-8')
        if field_ not in ['x', 'u', 'z', 'pi', 'lam', 'sl', 'su', 'p']:
            raise ValueError(f'AcadosOcpSolver.get_flat(field={field_}): \'{field_}\' is an invalid argument.')
        dims = self.__acados_lib.ocp_nlp_dims_get_total_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, field)

        if len(value_) != dims:
            raise ValueError(f'AcadosOcpSolver.set_flat(field={field_}, value): value has wrong length, expected {dims}, got {len(value_)}.')

        value_ = value_.astype(float)
        value_data = cast(value_.ctypes.data, POINTER(c_double))
        value_data_p = cast((value_data), c_void_p)

        self.__acados_lib.ocp_nlp_set_all(self.nlp_solver, self.nlp_in, self.nlp_out, field, value_data_p)
        return


    def print_statistics(self):
        """
        prints statistics of previous solver run as a table:
            - iter: iteration number
            - res_stat: stationarity residual
            - res_eq: residual wrt equality constraints (dynamics)
            - res_ineq: residual wrt inequality constraints (constraints)
            - res_comp: residual wrt complementarity conditions
            - qp_stat: status of QP solver
            - qp_iter: number of QP iterations
            - alpha: SQP step size
            - qp_res_stat: stationarity residual of the last QP solution
            - qp_res_eq: residual wrt equality constraints (dynamics) of the last QP solution
            - qp_res_ineq: residual wrt inequality constraints (constraints)  of the last QP solution
            - qp_res_comp: residual wrt complementarity conditions of the last QP solution
            - lq: number of HPIPM iterations using LQ factorization
            - itref_c: number of HPIPM iterative refinement iterations for corrector steps
        """
        stat = self.get_stats("statistics")

        if self.ocp.solver_options.nlp_solver_type == 'SQP':
            header = '\niter\tres_stat\tres_eq\t\tres_ineq\tres_comp\tqp_stat\tqp_iter\talpha\t'
            if self.ocp.solver_options.nlp_solver_ext_qp_res == 1:
                header += '\tqp_res_stat\tqp_res_eq\tqp_res_ineq\tqp_res_comp'
            if 'HPIPM' in self.ocp.solver_options.qp_solver:
                header += '\tlq\titref_c'
            print(header)
            for jj in range(stat.shape[1]):
                line = (f'{int(stat[0][jj]):d}\t{stat[1][jj]:e}\t{stat[2][jj]:e}\t{stat[3][jj]:e}\t' +
                        f'{stat[4][jj]:e}\t{int(stat[5][jj]):d}\t{int(stat[6][jj]):d}\t{stat[7][jj]:.2e}')
                offset = 8
                if self.ocp.solver_options.nlp_solver_ext_qp_res == 1:
                    line += '\t{:e}\t{:e}\t{:e}\t{:e}'.format( \
                        stat[offset][jj], stat[offset+1][jj], stat[offset+2][jj], stat[offset+3][jj])
                    offset += 4
                if 'HPIPM' in self.ocp.solver_options.qp_solver:
                    line += '\t{:g}\t{:g}'.format(stat[offset][jj], stat[offset+1][jj])
                print(line)
            print('\n')
        elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
            header = '\niter\tqp_stat\tqp_iter'
            if self.ocp.solver_options.nlp_solver_ext_qp_res == 1:
                header += '\tqp_res_stat\tqp_res_eq\tqp_res_ineq\tqp_res_comp'
            if self.ocp.solver_options.rti_log_residuals == 1:
                header += '\tres_stat\tres_eq\t\tres_ineq\tres_comp'
            print(header)
            for jj in range(stat.shape[1]):
                line = '{:d}\t{:d}\t{:d}'.format( int(stat[0][jj]), int(stat[1][jj]), int(stat[2][jj]))
                offset = 2
                if self.ocp.solver_options.nlp_solver_ext_qp_res == 1:
                    line += '\t{:e}\t{:e}\t{:e}\t{:e}'.format( \
                         stat[offset+1][jj], stat[offset+2][jj], stat[offset+3][jj], stat[offset+4][jj])
                    offset += 4
                if self.ocp.solver_options.rti_log_residuals == 1:
                    line += '\t{:e}\t{:e}\t{:e}\t{:e}'.format( \
                         stat[offset+1][jj], stat[offset+2][jj], stat[offset+3][jj], stat[offset+4][jj])
                print(line)
            print('\n')
        elif self.ocp.solver_options.nlp_solver_type == 'DDP':
            for jj in range(stat.shape[1]):
                if jj % 10 == 0:
                    print(("{iter:>6} | {obj:>10} | {inf:>10} | {stat:>10} | "
                   "{alpha:>10} | {gamma:>10} | {qp_status:>10} | {qp_iter:>10}").format(
                        obj='objective',
                        iter='iter.',
                        inf='res_eq',
                        stat='res_stat',
                        alpha='alpha',
                        gamma='LM_reg.',
                        qp_status='qp_status',
                        qp_iter='qp_iter.'))
                print(("{iter:>6} | {obj:>10.4e} | {inf:>10.4e} | {stat:>10.4e} | "
                   "{alpha:>10.4e} | {gamma:>10.4e} | {qp_status:>10} | {qp_iter:>10}").format(
                     iter=int(stat[0][jj]),
                     stat=stat[1][jj],
                     inf=stat[2][jj],
                     obj=stat[3][jj],
                     gamma=stat[4][jj],
                     qp_status=int(stat[5][jj]),
                     qp_iter=int(stat[6][jj]),
                     alpha=stat[7][jj]))
            print('\n')
        elif self.ocp.solver_options.nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
            print(("{iter:>5}   {stat:>10}   {res_eq:>10}   "
                   "{res_ineq:>10}   {res_comp:>10}   {qp1_status:>8}   {qp1_iter:>6}   "
                   "{qp2_status:>8}   {qp2_iter:>6}   {qp3_status:>8}   {qp3_iter:>6}   "
                   "{alpha:>10}   {norm_pi:>8}   {norm_lam:>8}").format(
                        iter='#it',
                        stat='res_stat',
                        res_eq='res_eq',
                        res_ineq='res_ineq',
                        res_comp='res_comp',
                        qp1_status='qp1_stat',
                        qp1_iter='qp1_it',
                        qp2_status='qp2_stat',
                        qp2_iter='qp2_it',
                        qp3_status='qp3_stat',
                        qp3_iter='qp3_it',
                        alpha='alpha',
                        norm_pi='||pi||',
                        norm_lam='||lam||',))
            for jj in range(stat.shape[1]):
                print(("{iter:>5}   {stat:>10.4e}   {res_eq:>10.4e}   "
                   "{res_ineq:>10.4e}   {res_comp:>10.4e}   {qp1_status:>8}   {qp1_iter:>6}   "
                   "{qp2_status:>8}   {qp2_iter:>6}   {qp3_status:>8}   {qp3_iter:>6}   "
                   "{alpha:>10.4e}   {norm_pi:>8.2e}   {norm_lam:>8.2e}").format(
                        iter=int(stat[0][jj]),
                        stat=stat[1][jj],
                        res_eq=stat[2][jj],
                        res_ineq=stat[3][jj],
                        res_comp=stat[4][jj],
                        qp1_status=int(stat[5][jj]),
                        qp1_iter=int(stat[6][jj]),
                        qp2_status=int(stat[7][jj]),
                        qp2_iter=int(stat[8][jj]),
                        qp3_status=int(stat[9][jj]),
                        qp3_iter=int(stat[10][jj]),
                        alpha=int(stat[11][jj]),
                        norm_pi=stat[12][jj],
                        norm_lam=stat[13][jj]))
            print('\n')

        return


    def store_iterate(self, filename: str = '', overwrite: bool = False, verbose: bool = True):
        """
        Stores the current iterate of the OCP solver in a json file.
        Note: This does not contain the iterate of the integrators, and the parameters.

        :param filename: if not set, use f'{self.ocp.name}_iterate.json'
        :param overwrite: if false and filename exists add timestamp to filename
        """
        if filename == '':
            filename = f'{self.ocp.name}_iterate.json'

        if not overwrite:
            # append timestamp
            if os.path.isfile(filename):
                filename = filename[:-5]
                filename += datetime.now().strftime('%Y-%m-%d-%H:%M:%S.%f') + '.json'

        # get iterate:
        solution = dict()

        lN = len(str(self.N+1))
        for i in range(self.N+1):
            i_string = f'{i:0{lN}d}'
            for field in ["x", "u", "z", "sl", "su", "pi", "lam"]:
                if i < self.N or field in ["x", "sl", "su", "lam"]:
                    solution[field+'_'+i_string] = self.get(i, field)

        for k in list(solution.keys()):
            if len(solution[k]) == 0:
                del solution[k]

        # save
        with open(filename, 'w') as f:
            json.dump(solution, f, default=make_object_json_dumpable, indent=4, sort_keys=True)

        if verbose:
            print("stored current iterate in ", os.path.join(os.getcwd(), filename))


    def qp_diagnostics(self, hessian_type: str = 'FULL_HESSIAN', with_barrier:bool=True) -> AcadosOcpQpDiagnostics:
        """
        Compute some diagnostic values for the last QP.
        result = ocp_solver.qp_diagnostics(hessian_type).
        Possible values are 'FULL_HESSIAN' or 'PROJECTED_HESSIAN'.
        The Hessian is considered before condensing.

        Returns an AcadosOcpQpDiagnostics dataclass with the following fields:
        - min_eigv_stage: minimum eigenvalue for each Hessian block.
        - max_eigv_stage: maximum eigenvalue for each Hessian block.
        - condition_number_stage: condition number for each Hessian block.
        - condition_number_global: condition number for the full Hessian.
        - min_eigv_global: minimum eigenvalue for the full Hessian.
        - min_abs_eigv_global: minimum absolute eigenvalue for the full Hessian.
        - max_eigv_global: maximum eigenvalue for the full Hessian.

        For 'PROJECTED_HESSIAN' it also includes:
        - min_eigv_P_global: minimum eigenvalue of P matrices
        - min_abs_eigv_P_global: minimum absolute eigenvalue of P matrices

        Metrics are available as attributes. Dictionary-style indexing is also
        supported for compatibility with existing code.
        """
        if hessian_type not in ['FULL_HESSIAN', 'PROJECTED_HESSIAN']:
            raise TypeError("Input should be string with value FULL_HESSIAN, PROJECTED_HESSIAN")

        N_horizon = self.N

        min_eigv_global = np.inf
        max_eigv_global = -np.inf
        min_abs_eigv = np.inf
        max_abs_eigv = -np.inf

        min_eig_P_global = np.inf
        min_abs_eig_P_global = np.inf

        max_eigv_stage = []
        min_eigv_stage = []
        condition_number_stage = []

        if hessian_type == "PROJECTED_HESSIAN" and not with_barrier:
            P_mat_list = [None] * (N_horizon+1)
            M_mat_list = [None] * N_horizon

            P_mat = self.get_from_qp_in(N_horizon, 'Q')
            P_mat_list[N_horizon] = P_mat
            for i in reversed(range(N_horizon)):
                # P_{i+1}
                eigv = np.linalg.eigvalsh(P_mat)
                min_eig_P_global = min(min_eig_P_global, np.min(eigv))
                min_abs_eig_P_global = min(min_abs_eig_P_global, np.min(np.abs(eigv)))

                A_mat = self.get_from_qp_in(i, 'A')
                B_mat = self.get_from_qp_in(i, 'B')
                Q_mat = self.get_from_qp_in(i, 'Q')
                R_mat = self.get_from_qp_in(i, 'R')
                S_mat = self.get_from_qp_in(i, 'S')
                # from recursion
                M_mat = R_mat + B_mat.T @ P_mat @ B_mat
                M_mat_list[i] = M_mat
                L_mat, D_mat, perm = scipy.linalg.ldl(M_mat, lower=True)
                gamma_mat = S_mat + B_mat.T @ P_mat @ A_mat
                W_mat = scipy.linalg.solve_triangular(L_mat[perm], gamma_mat[perm], lower=True)
                P_mat = Q_mat + A_mat.T @ P_mat @ A_mat - W_mat.T @ np.linalg.solve(D_mat, W_mat)
                P_mat = 0.5 * (P_mat + P_mat.T)
                P_mat_list[i] = P_mat

        for i in range(N_horizon+1):
            if hessian_type == "FULL_HESSIAN":
                hess_block = self.get_hessian_block(i)

            elif hessian_type == "PROJECTED_HESSIAN":
                if with_barrier:
                    if i < N_horizon:
                        # Lr: lower triangular decomposition of reduced Hessian with curvature contribution
                        # Lr.T @ Lr = R + B.T @ P @ B + curvature contribution
                        Lr = self.get_from_qp_in(i, 'Lr')
                        hess_block = Lr.T @ Lr

                        # P
                        P_mat = self.get_from_qp_in(i+1, 'P')
                        eigv = np.linalg.eigvals(P_mat)
                        min_eig_P_global = min(min_eig_P_global, np.min(eigv))
                        min_abs_eig_P_global = min(min_abs_eig_P_global, np.min(np.abs(eigv)))
                    else:
                        hess_block = None
                else:
                    if i < N_horizon:
                        hess_block = M_mat_list[i]

                        P_mat = P_mat_list[i+1]
                        eigv = np.linalg.eigvals(P_mat)
                        min_eig_P_global = min(min_eig_P_global, np.min(eigv))
                        min_abs_eig_P_global = min(min_abs_eig_P_global, np.min(np.abs(eigv)))
                    else:
                        hess_block = None

            else:
                raise ValueError("Wrong input given to function! Possible inputs are FULL_HESSIAN, PROJECTED_HESSIAN")

            if hess_block is None:
                continue

            eigv = np.linalg.eigvalsh(hess_block)
            min_eigv = np.min(eigv)
            max_eigv = np.max(eigv)

            min_eigv_global = min(min_eigv, min_eigv_global)
            max_eigv_global = max(max_eigv, max_eigv_global)
            min_abs_eigv = min(min_abs_eigv, np.min(np.abs(eigv)))
            max_abs_eigv = max(max_abs_eigv, np.max(np.abs(eigv)))

            max_eigv_stage.append(max_eigv)
            min_eigv_stage.append(min_eigv)
            condition_number_stage.append(np.max(np.abs(eigv))/np.min(np.abs(eigv)))

        condition_number_global = max_abs_eigv/min_abs_eigv

        if hessian_type == "PROJECTED_HESSIAN":
            return AcadosOcpQpDiagnostics(
                max_eigv_global=max_eigv_global,
                min_eigv_global=min_eigv_global,
                min_abs_eigv_global=min_abs_eigv,
                condition_number_global=condition_number_global,
                max_eigv_stage=max_eigv_stage,
                min_eigv_stage=min_eigv_stage,
                condition_number_stage=condition_number_stage,
                min_eigv_P_global=min_eig_P_global,
                min_abs_eigv_P_global=min_abs_eig_P_global,
            )

        return AcadosOcpQpDiagnostics(
            max_eigv_global=max_eigv_global,
            min_eigv_global=min_eigv_global,
            min_abs_eigv_global=min_abs_eigv,
            condition_number_global=condition_number_global,
            max_eigv_stage=max_eigv_stage,
            min_eigv_stage=min_eigv_stage,
            condition_number_stage=condition_number_stage,
        )

    def dump_last_qp_to_json(self, filename: str = '', overwrite=False, backend: str = 'C'):
        """
        Dumps the latest QP data into a json file

        :param filename: if not set, use name + timestamp + '.json'
        :param overwrite: if false and filename exists add timestamp to filename
        :param backend: string in ['Python', 'C'], whether to get the QP data from the Python function or to call the C function, default is 'C'.
        """
        if filename == '':
            filename = f'{self.ocp.name}_QP.json'

        if not overwrite:
            # append timestamp
            if os.path.isfile(filename):
                filename = filename[:-5]
                filename += datetime.now().strftime('%Y-%m-%d-%H:%M:%S.%f') + '.json'

        if backend == 'Python':
            # get QP data:
            qp_data = self.get_last_qp()
            # save
            with open(filename, 'w') as f:
                json.dump(qp_data, f, default=make_object_json_dumpable, indent=4, sort_keys=True)
            print("stored qp from solver memory in ", os.path.join(os.getcwd(), filename))
        elif backend == 'C':
            self.__acados_lib.ocp_nlp_dump_last_qp_to_json(self.nlp_solver,
                                                           filename.encode('utf-8'))
            print("\nDumping last QP to JSON file with C backend:", os.path.join(os.getcwd(), filename))
        else:
            raise ValueError("backend should be string with value 'Python' or 'C'")

    def get_last_qp(self) -> dict:
        """
        Returns the latest QP data as a dict
        """
        # get QP data:
        qp_data = dict()

        lN = len(str(self.N+1))
        for field in self.__qp_dynamics_fields:
            for i in range(self.N):
                qp_data[f'{field}_{i:0{lN}d}'] = self.get_from_qp_in(i,field)

        for field in self.__qp_constraint_fields | self.__qp_cost_fields | self.__qp_constraint_int_fields:
            for i in range(self.N+1):
                qp_data[f'{field}_{i:0{lN}d}'] = self.get_from_qp_in(i,field)

        # remove empty fields
        for k in list(qp_data.keys()):
            if qp_data[k].size == 0:
                del qp_data[k]

        return qp_data


    def get_last_relaxed_qp(self) -> dict:
        """
        Returns the latest relaxed QP data as a dict
        """
        # get QP data:
        qp_data = dict()

        lN = len(str(self.N+1))
        for field in self.__relaxed_qp_dynamics_fields:
            for i in range(self.N):
                qp_data[f'{field}_{i:0{lN}d}'] = self.get_from_qp_in(i,field)

        for field in self.__relaxed_qp_constraint_fields | self.__relaxed_qp_cost_fields | self.__relaxed_qp_constraint_int_fields:
            for i in range(self.N+1):
                qp_data[f'{field}_{i:0{lN}d}'] = self.get_from_qp_in(i,field)

        # remove empty fields
        for k in list(qp_data.keys()):
            if qp_data[k].size == 0:
                del qp_data[k]

        return qp_data


    def load_iterate(self, filename:str, verbose: bool = True):
        """
        Loads the iterate stored in json file with filename into the ocp solver.
        Note: This does not contain the iterate of the integrators, and the parameters.
        """
        if not os.path.isfile(filename):
            raise FileNotFoundError('load_iterate: failed, file does not exist: ' + os.path.join(os.getcwd(), filename))

        with open(filename, 'r') as f:
            solution = json.load(f)

        if verbose:
            print(f"loading iterate {filename}")
        for key in solution.keys():
            (field, stage) = key.split('_')
            self.set(int(stage), field, np.array(solution[key]))


    def set_iterate(self, iterate: Union[AcadosOcpIterate, AcadosOcpFlattenedIterate]) -> None:
        """
        Loads the provided iterate into the OCP solver.
        Note: The iterate object does not contain the parameters.
        """

        is_flattened_iterate = isinstance(iterate, AcadosOcpFlattenedIterate)

        for key, traj in iterate.__dict__.items():
            if is_flattened_iterate:
                self.set_flat(key, getattr(iterate, key))
            else:
                for n, val in enumerate(traj):
                    self.set(n, key, val)


    def get_flat_iterate(self) -> AcadosOcpFlattenedIterate:
        """
        Returns the current iterate of the OCP solver as an AcadosOcpFlattenedIterate.
        """
        return AcadosOcpFlattenedIterate(x = self.get_flat("x"),
                                         u = self.get_flat("u"),
                                         z = self.get_flat("z"),
                                         sl = self.get_flat("sl"),
                                         su = self.get_flat("su"),
                                         pi = self.get_flat("pi"),
                                         lam = self.get_flat("lam"))


    def get_stats(self, field_: str) -> Union[int, float, np.ndarray]:
        """
        Get the information of the last solver call.

        :param field: string in ['statistics', 'time_tot', 'time_lin', 'time_sim', 'time_sim_ad', 'time_sim_la', 'time_qp', 'time_qp_solver_call', 'time_reg',  'time_qpscaling', 'nlp_iter', 'sqp_iter', 'residuals', 'qp_iter', 'alpha', 'lq', 'itref_c', 'hpipm_lq_sum', 'hpipm_itref_c_sum']

        Available fields:
            - time_tot: total CPU time previous call
            - time_lin: CPU time for linearization
            - time_sim: CPU time for integrator
            - time_sim_ad: CPU time for integrator contribution of external function calls
            - time_sim_la: CPU time for integrator contribution of linear algebra
            - time_qp: CPU time qp solution
            - time_qp_solver_call: CPU time inside qp solver (without converting the QP)
            - time_qp_xcond: Time for condensing
            - time_glob: CPU time globalization
            - time_qpscaling: CPU time for QP scaling
            - time_solution_sensitivities: CPU time for previous call to eval_param_sens
            - time_solution_sens_lin: CPU time for linearization in eval_param_sens
            - time_solution_sens_solve: CPU time for solving in eval_solution_sensitivity, respectively for all computations in eval_adjoint_solution_sensitivity
            - time_reg: CPU time regularization
            - time_preparation: CPU time for last preparation phase, relevant for (AS-)RTI, zero otherwise
            - time_feedback: CPU time for last feedback phase, relevant for (AS-)RTI, otherwise returns total computation time.
            - sqp_iter: number of SQP iterations
            - nlp_iter: number of NLP solver iterations (DDP or SQP)
            - qp_stat: vector of QP solver status for last NLP solver call
            - qp_iter: vector of QP iterations for last NLP solver call
            - qpscaling_status: status of last call to qpscaling module
            - qp_res_stat, qp_res_eq, qp_res_ineq, qp_res_comp: vectors of QP residuals, only available if nlp_solver_ext_qp_res is enabled and nlp_solver_type is SQP
            - qp_residuals: residuals of last QP solve [res_stat, res_eq, res_ineq, res_comp], only available if nlp_solver_ext_qp_res is enabled and nlp_solver_type is SQP
            - lq: number of HPIPM IPM iterations using LQ factorization, only available for SQP with HPIPM
            - itref_c: number of HPIPM iterative refinement corrector steps, only available for SQP with HPIPM
            - hpipm_lq_sum: total number of HPIPM IPM iterations using LQ factorization in the last SQP iteration, only available for SQP with HPIPM
            - hpipm_itref_c_sum: total number of HPIPM iterative refinement corrector steps in the last SQP iteration, only available for SQP with HPIPM
            - statistics: table with info about last iteration
            - stat_m: number of rows in statistics matrix
            - stat_n: number of columns in statistics matrix
            - residuals: residuals of current iterate
            - alpha: step sizes of SQP iterations, available for SQP and SQP_WITH_FEASIBLE_QP
        """

        if field_ == "time_solution_sens_lin":
            return self.time_solution_sens_lin
        elif field_ == "time_solution_sens_solve":
            return self.time_solution_sens_solve

        double_fields = ['time_tot',
                  'time_lin',
                  'time_sim',
                  'time_sim_ad',
                  'time_sim_la',
                  'time_qp',
                  'time_qp_solver_call',
                  'time_qp_xcond',
                  'time_qpscaling',
                  'time_glob',
                  'time_solution_sensitivities',
                  'time_reg',
                  'time_preparation',
                  'time_feedback',
                  'qp_tau_iter',
                  'hpipm_lq_sum',
                  'hpipm_itref_c_sum',
        ]
        int_fields = ['ddp_iter', 'sqp_iter', 'nlp_iter', 'stat_m', 'stat_n', 'qpscaling_status']
        fields = double_fields + int_fields + [
                  'qp_stat',
                  'qp_iter',
                  'qp_res_stat',
                  'qp_res_eq',
                  'qp_res_ineq',
                  'qp_res_comp',
                  'statistics',
                  'residuals',
                  'alpha',
                  'res_eq_all',
                  'res_stat_all',
                ]

        field = field_.encode('utf-8')

        if field_ in int_fields:
            out = c_int(0)
            self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, byref(out))
            return out.value

        elif field_ in double_fields:
            if field_ in ['hpipm_lq_sum', 'hpipm_itref_c_sum'] and (
                self.ocp.solver_options.nlp_solver_type != 'SQP' or
                'HPIPM' not in self.ocp.solver_options.qp_solver
            ):
                raise ValueError(f"{field_} is only available for SQP with HPIPM.")
            out = c_double(0)
            self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, byref(out))
            return out.value

        elif field_ == 'statistics':
            nlp_iter = self.get_stats("nlp_iter")
            stat_m = self.get_stats("stat_m")
            stat_n = self.get_stats("stat_n")
            min_size = min([stat_m, nlp_iter+1])
            out = np.zeros((stat_n+1, min_size), dtype=np.float64, order="C")
            out_data = cast(out.ctypes.data, POINTER(c_double))
            self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)
            return out

        elif field_ in ['primal_step_norm', 'dual_step_norm']:
            nlp_iter = self.get_stats("nlp_iter")
            out = np.zeros((nlp_iter,), dtype=np.float64, order="C")
            out_data = cast(out.ctypes.data, POINTER(c_double))
            self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)
            return out

        elif field_ == 'qp_stat':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[5, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                return full_stats[1, :]

        elif field_ == 'qp_iter':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[6, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                return full_stats[2, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
                return full_stats[6, :] + full_stats[8, :] + full_stats[10, :]
            else:
                raise ValueError(f"qp_iter is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ in ['qp_res_stat', 'qp_res_eq', 'qp_res_ineq', 'qp_res_comp']:
            if not self.ocp.solver_options.nlp_solver_ext_qp_res:
                raise ValueError(f"{field_} only supported if nlp_solver_ext_qp_res is enabled.")
            if self.ocp.solver_options.nlp_solver_type != 'SQP':
                raise ValueError(f"{field_} only supported for SQP solver.")
            full_stats = self.get_stats('statistics')
            stat_idx = {
                'qp_res_stat': 8,
                'qp_res_eq': 9,
                'qp_res_ineq': 10,
                'qp_res_comp': 11,
            }[field_]
            return full_stats[stat_idx, :]


        elif field_ == 'alpha':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[7, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
                return full_stats[11, :]
            else:
                raise ValueError(f"alpha values are not available for {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ == 'residuals':
            return self.get_residuals()

        elif field_ == 'qp_residuals':
            if self.ocp.solver_options.nlp_solver_ext_qp_res != 1 or self.ocp.solver_options.nlp_solver_type != 'SQP':
                raise ValueError("qp_residuals only supported if nlp_solver_ext_qp_res is enabled and nlp_solver_type is SQP.")
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                res_stat = full_stats[8, -1]
                res_eq = full_stats[9, -1]
                res_ineq = full_stats[10, -1]
                res_comp = full_stats[11, -1]
                return np.array([res_stat, res_eq, res_ineq, res_comp])

        elif field_ in ['lq', 'itref_c']:
            if self.ocp.solver_options.nlp_solver_type != 'SQP' or 'HPIPM' not in self.ocp.solver_options.qp_solver:
                raise ValueError(f"{field_} is only available for SQP with HPIPM.")
            full_stats = self.get_stats('statistics')
            stat_idx = {'lq': 8, 'itref_c': 9}[field_]
            if self.ocp.solver_options.nlp_solver_ext_qp_res == 1:
                stat_idx += 4
            return full_stats[stat_idx, :]

        elif field_ == 'res_eq_all':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[2, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                if self.ocp.solver_options.rti_log_residuals == 1:
                    return full_stats[4, :]
                else:
                    raise ValueError("res_eq_all is not available for SQP_RTI if rti_log_residuals is not enabled.")
            else:
                raise KeyError(f"res_eq_all is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ == 'res_stat_all':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[1, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                if self.ocp.solver_options.rti_log_residuals == 1:
                    return full_stats[3, :]
                else:
                    raise ValueError("res_stat_all is not available for SQP_RTI if rti_log_residuals is not enabled.")
            else:
                raise ValueError(f"res_stat_all is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ == 'res_ineq_all':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[3, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                if self.ocp.solver_options.rti_log_residuals == 1:
                    return full_stats[5, :]
                else:
                    raise ValueError("res_ineq_all is not available for SQP_RTI if rti_log_residuals is not enabled.")
            else:
                raise KeyError(f"res_ineq_all is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ == 'res_comp_all':
            full_stats = self.get_stats('statistics')
            if self.ocp.solver_options.nlp_solver_type == 'SQP':
                return full_stats[4, :]
            elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                if self.ocp.solver_options.rti_log_residuals == 1:
                    return full_stats[6, :]
                else:
                    raise ValueError("res_comp_all is not available for SQP_RTI if rti_log_residuals is not enabled.")
            else:
                raise KeyError(f"res_comp_all is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

        elif field_ == 'res_all':
            return np.concatenate((np.atleast_2d(self.get_stats('res_stat_all')),
                                   np.atleast_2d(self.get_stats('res_eq_all')),
                                   np.atleast_2d(self.get_stats('res_ineq_all')),
                                   np.atleast_2d(self.get_stats('res_comp_all'))), axis=0).transpose()

        else:
            raise ValueError(f'AcadosOcpSolver.get_stats(): \'{field}\' is not a valid argument.'
                    + f'\n Possible values are {fields}.')


    def get_cost(self, per_stage: bool = False, slacks_cost_only: bool = False) -> Union[np.ndarray, float]:
        """
        Evaluates and returns the cost value of the current solution.
        per_stage: if True return an np.ndarray of shape (N_horizon+1,) with the cost per stage instead of the scalar total cost. Default: False
        """
        # compute cost internally
        self.__acados_lib.ocp_nlp_eval_cost(self.nlp_solver, self.nlp_in, self.nlp_out)

        # create output array
        if per_stage:
            dim = self.ocp.solver_options.N_horizon + 1
        else:
            dim = 1

        out = np.zeros((dim,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        # call getter
        field = "slack_cost_value" if slacks_cost_only else "cost_value"
        field = field.encode('utf-8')

        if per_stage:
            self.__acados_lib.ocp_nlp_get_all(self.nlp_solver, self.nlp_in, self.nlp_out, field, out_data)
        else:
            self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)

        return out if per_stage else out[0]


    def get_residuals(self, recompute=False):
        """
        Returns an array of the form [res_stat, res_eq, res_ineq, res_comp].
        The residuals has to be computed for SQP_RTI solver, since it is not available by default.

        :param recompute: if True, recompute the residuals with respect to most recent problem data.

        Note: this can overwrite previous problem linearization in memory, such as values in qp_in, which are needed for AS-RTI to work properly!

        - res_stat: stationarity residual
        - res_eq: residual wrt equality constraints (dynamics)
        - res_ineq: residual wrt inequality constraints (constraints)
        - res_comp: residual wrt complementarity conditions
        """
        # compute residuals if RTI
        if recompute:
            if self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
                as_rti_level = self.options_get('as_rti_level')
                if as_rti_level != 4: # not standard RTI
                    warnings.warn(f"Calling get_residuals() with recompute==True for AS-RTI can overwrite previous problem linearization in memory which are needed for AS-RTI to work properly!")
            self.__acados_lib.ocp_nlp_eval_residuals(self.nlp_solver, self.nlp_in, self.nlp_out)

        # create output array
        out = np.zeros((4, 1), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        # call getters
        field = "res_stat".encode('utf-8')
        self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)

        out_data = cast(out[1].ctypes.data, POINTER(c_double))
        field = "res_eq".encode('utf-8')
        self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)

        out_data = cast(out[2].ctypes.data, POINTER(c_double))
        field = "res_ineq".encode('utf-8')
        self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)

        out_data = cast(out[3].ctypes.data, POINTER(c_double))
        field = "res_comp".encode('utf-8')
        self.__acados_lib.ocp_nlp_get(self.nlp_solver, field, out_data)
        return out.flatten()


    def get_initial_residuals(self) -> np.ndarray:
        """
        Returns an array of the form [res_stat, res_eq, res_ineq, res_comp].
        Residuals: residuals of initial iterate in previous solver call
        """
        full_stats = self.get_stats('statistics')
        if self.ocp.solver_options.nlp_solver_type == 'SQP':
            return full_stats[1:5, 0]
        elif self.ocp.solver_options.nlp_solver_type == 'SQP_RTI':
            if self.ocp.solver_options.rti_log_residuals == 1:
                return full_stats[3:7, 0]
            else:
                raise ValueError("initial_residuals is only available for SQP_RTI if rti_log_residuals is enabled, for efficiency the rti_log_only_available_residuals option is recommended.")
        else:
            raise ValueError(f"initial_residuals is not available for nlp_solver_type {self.ocp.solver_options.nlp_solver_type}.")

    # Note: this function should not be used anymore, better use cost_set, constraints_set
    def set(self, stage_: int, field_: str, value_: np.ndarray):
        """
        Set numerical data inside the solver.

        :param stage: integer corresponding to shooting node
        :param field: string in ['x', 'u', 'pi', 'lam', 'p', 'xdot_guess', 'z_guess', 'sens_x', 'sens_u']

        .. note:: regarding lam: \n
                    the inequalities are internally organized in the following order: \n
                    [ lbu lbx lg lh lphi ubu ubx ug uh uphi; \n
                      lsbu lsbx lsg lsh lsphi usbu usbx usg ush usphi]

        .. note:: pi: multipliers for dynamics equality constraints \n
                      lam: multipliers for inequalities \n
                      t: slack variables corresponding to evaluation of all inequalities (at the solution) \n
                      sl: slack variables of soft lower inequality constraints \n
                      su: slack variables of soft upper inequality constraints \n
        """
        cost_fields = ['y_ref', 'yref']
        constraints_fields = ['lbx', 'ubx', 'lbu', 'ubu']
        out_fields = ['x', 'u', 'pi', 'lam', 'z', 'sl', 'su']
        mem_fields = ['xdot_guess', 'z_guess']
        sens_fields = ['sens_x', 'sens_u']

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        # cast value_ to avoid conversion issues
        if isinstance(value_, (float, int)):
            value_ = np.array([value_])
        value_ = value_.astype(float)

        field = field_.replace("sens_", "").encode('utf-8')

        stage = c_int(stage_)

        # treat parameters separately
        if field_ == 'p':
            value_data = cast(value_.ctypes.data, POINTER(c_double))
            assert getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params")(self.capsule, stage, value_data, value_.shape[0])==0
        else:
            if field_ not in constraints_fields + cost_fields + out_fields + mem_fields + sens_fields:
                raise ValueError(f"AcadosOcpSolver.set(): '{field}' is not a valid argument.\n"
                    f" Possible values are {constraints_fields + cost_fields + out_fields + mem_fields + sens_fields + ['p']}.")

            dims = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, \
                self.nlp_dims, self.nlp_out, stage_, field)

            if value_.shape[0] != dims:
                msg = f'AcadosOcpSolver.set(): mismatching dimension for field "{field_}" '
                msg += f'with dimension {dims} (you have {value_.shape[0]})'
                raise RuntimeError(msg)

            value_data = cast(value_.ctypes.data, POINTER(c_double))
            value_data_p = cast((value_data), c_void_p)

            if field_ in constraints_fields:
                self.__acados_lib.ocp_nlp_constraints_model_set(self.nlp_config, \
                    self.nlp_dims, self.nlp_in, self.nlp_out, stage, field, value_data_p)
            elif field_ in cost_fields:
                self.__acados_lib.ocp_nlp_cost_model_set(self.nlp_config, \
                    self.nlp_dims, self.nlp_in, stage, field, value_data_p)
            elif field_ in out_fields:
                self.__acados_lib.ocp_nlp_out_set(self.nlp_config, \
                    self.nlp_dims, self.nlp_out, self.nlp_in, stage, field, value_data_p)
            elif field_ in mem_fields:
                self.__acados_lib.ocp_nlp_set(self.nlp_solver, stage, field, value_data_p)
            elif field_ in sens_fields:
                self.__acados_lib.ocp_nlp_out_set(self.nlp_config, \
                    self.nlp_dims, self.sens_out, self.nlp_in, stage, field, value_data_p)
            # also set z_guess, when setting z.
            if field_ == 'z':
                field = 'z_guess'.encode('utf-8')
                self.__acados_lib.ocp_nlp_set(self.nlp_solver, stage, field, value_data_p)
        return


    def reset_sens_out(self):
        self.__acados_lib.ocp_nlp_out_set_values_to_zero(self.nlp_config, self.nlp_dims, self.sens_out)


    def cost_get(self, stage_: int, field_: str) -> np.ndarray:
        """
        Get numerical data in the cost module of the solver.

        :param stage: integer corresponding to shooting node
        :param field: string in ['yref', 'W', 'ext_cost_num_hess', 'zl', 'zu', 'Zl', 'Zu', 'scaling']
        """

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        field = field_.encode('utf-8')
        stage = c_int(stage_)

        dims_ = np.zeros((2,), dtype=np.intc, order="C")
        dims_data = cast(dims_.ctypes.data, POINTER(c_int))

        self.__acados_lib.ocp_nlp_cost_dims_get_from_attr(self.nlp_config, \
            self.nlp_dims, self.nlp_out, stage_, field, dims_data)

        # vector-valued fields
        if field_ in ['yref', 'zl', 'zu', 'Zl', 'Zu', 'scaling']:
            dims = (dims_[0],)
        else:
            dims = tuple(dims_)

        out = np.zeros(dims, dtype=np.float64, order="F")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        self.__acados_lib.ocp_nlp_cost_model_get(self.nlp_config, \
            self.nlp_dims, self.nlp_in, stage, field, out_data)

        return out


    def cost_set(self, stage_: int, field_: str, value_, api='warn'):
        """
        Set numerical data in the cost module of the solver.

        :param stage: integer corresponding to shooting node
        :param field: string, e.g. 'yref', 'W', 'ext_cost_num_hess', 'zl', 'zu', 'Zl', 'Zu', 'scaling'
        :param value: of appropriate size

        Note: by default the cost is scaled with the time step, and the terminal cost term scaled with 1.
        This can be overwritten by setting the 'scaling' field.
        """
        # cast value_ to avoid conversion issues
        if isinstance(value_, (float, int)):
            value_ = np.array([value_])

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        value_ = value_.astype(float)
        field = field_.encode('utf-8')
        stage = c_int(stage_)

        dims = np.zeros((2,), dtype=np.intc, order="C")
        dims_data = cast(dims.ctypes.data, POINTER(c_int))

        self.__acados_lib.ocp_nlp_cost_dims_get_from_attr(self.nlp_config, \
            self.nlp_dims, self.nlp_out, stage_, field, dims_data)

        value_shape = value_.shape
        if len(value_shape) == 1:
            value_shape = (value_shape[0], 0)

        elif len(value_shape) == 2:
            if api=='old':
                pass
            elif api=='warn':
                if not np.all(np.ravel(value_, order='F')==np.ravel(value_, order='K')):
                    raise ValueError("Ambiguity in API detected.\n"
                                    "Are you making an acados model from scratch? Add api='new' to cost_set and carry on.\n"
                                    "Are you seeing this error suddenly in previously running code? Read on.\n"
                                    f"  You are relying on a now-fixed bug in cost_set for field '{field_}'.\n" +
                                    "  acados_template now correctly passes on any matrices to acados in column major format.\n" +
                                    "  Two options to fix this error: \n" +
                                    "   * Add api='old' to cost_set to restore old incorrect behaviour\n" +
                                    "   * Add api='new' to cost_set and remove any unnatural manipulation of the value argument " +
                                    "such as non-mathematical transposes, reshaping, casting to fortran order, etc... " +
                                    "If there is no such manipulation, then you have probably been getting an incorrect solution before.")
                # Get elements in column major order
                value_ = np.ravel(value_, order='F')
            elif api=='new':
                # Get elements in column major order
                value_ = np.ravel(value_, order='F')
            else:
                raise ValueError("Unknown api: '{}'".format(api))

        if value_shape != tuple(dims):
            raise ValueError('AcadosOcpSolver.cost_set(): mismatching dimension' +
                f' for field "{field_}" at stage {stage} with dimension {tuple(dims)} (you have {value_shape})')

        value_data = cast(value_.ctypes.data, POINTER(c_double))
        value_data_p = cast((value_data), c_void_p)

        self.__acados_lib.ocp_nlp_cost_model_set(self.nlp_config, \
            self.nlp_dims, self.nlp_in, stage, field, value_data_p)

        return


    def constraints_get(self, stage_: int, field_: str) -> np.ndarray:
        """
        Get numerical data in the constraint module of the solver.

        :param stage: integer corresponding to shooting node
        :param field: string in ['lbx', 'ubx', 'lbu', 'ubu', 'lg', 'ug', 'lh', 'uh', 'uphi', 'C', 'D']
        """

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        field = field_.encode('utf-8')
        stage = c_int(stage_)

        dims_ = np.zeros((2,), dtype=np.intc, order="C")
        dims_data = cast(dims_.ctypes.data, POINTER(c_int))

        self.__acados_lib.ocp_nlp_constraint_dims_get_from_attr(self.nlp_config, \
            self.nlp_dims, self.nlp_out, stage_, field, dims_data)

        # check whether field is vector-valued
        if field_ not in ['C', 'D']:
            dims = (dims_[0],)
        else:
            dims = tuple(dims_)

        out = np.zeros(dims, dtype=np.float64, order="F")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        self.__acados_lib.ocp_nlp_constraints_model_get(self.nlp_config, \
            self.nlp_dims, self.nlp_in, stage, field, out_data)

        return out


    def constraints_set(self, stage_: int, field_: str, value_: np.ndarray, api='warn'):
        """
        Set numerical data in the constraint module of the solver.

        :param stage: integer corresponding to shooting node
        :param field: string in ['lbx', 'ubx', 'lbu', 'ubu', 'lg', 'ug', 'lh', 'uh', 'uphi', 'C', 'D', 'idxs_rev']
        :param value: of appropriate size
        """
        # cast value_ to avoid conversion issues
        if isinstance(value_, (float, int)):
            value_ = np.array([value_])
        value_ = value_.astype(float)

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        constraint_int_fields = ['idxs_rev']
        constraint_double_fields = ['lbx', 'ubx', 'lbu', 'ubu', 'lg', 'ug', 'lh', 'uh', 'uphi', 'C', 'D']

        if not (field_ in constraint_double_fields or field_ in constraint_int_fields):
            raise ValueError(f"field {field_} not supported, supported values are {constraint_double_fields + constraint_int_fields}")

        field = field_.encode('utf-8')
        stage = c_int(stage_)

        dims = np.zeros((2,), dtype=np.intc, order="C")
        dims_data = cast(dims.ctypes.data, POINTER(c_int))

        self.__acados_lib.ocp_nlp_constraint_dims_get_from_attr(self.nlp_config, \
            self.nlp_dims, self.nlp_out, stage_, field, dims_data)

        value_shape = value_.shape
        if len(value_shape) == 1:
            value_shape = (value_shape[0], 0)
        elif len(value_shape) == 2:
            if api=='old':
                pass
            elif api=='warn':
                if not np.all(np.ravel(value_, order='F')==np.ravel(value_, order='K')):
                    raise RuntimeError("Ambiguity in API detected.\n"
                                    "Are you making an acados model from scratch? Add api='new' to constraints_set and carry on.\n"
                                    "Are you seeing this error suddenly in previously running code? Read on.\n"
                                    f"  You are relying on a now-fixed bug in constraints_set for field '{field}'.\n" +
                                    "  acados_template now correctly passes on any matrices to acados in column major format.\n" +
                                    "  Two options to fix this error: \n" +
                                    "   * Add api='old' to constraints_set to restore old incorrect behaviour\n" +
                                    "   * Add api='new' to constraints_set and remove any unnatural manipulation of the value argument " +
                                    "such as non-mathematical transposes, reshaping, casting to fortran order, etc... " +
                                    "If there is no such manipulation, then you have probably been getting an incorrect solution before.")
                # Get elements in column major order
                value_ = np.ravel(value_, order='F')
            elif api=='new':
                # Get elements in column major order
                value_ = np.ravel(value_, order='F')
            else:
                raise ValueError(f"Unknown api: '{api}'")

        if value_shape != tuple(dims):
            raise ValueError(f'AcadosOcpSolver.constraints_set(): mismatching dimension' +
                f' for field "{field_}" at stage {stage} with dimension {tuple(dims)} (you have {value_shape})')

        if field_ in constraint_double_fields:
            value_data = cast(value_.ctypes.data, POINTER(c_double))
        elif field_ in constraint_int_fields:
            value_ = np.ascontiguousarray(value_, dtype=np.intc)
            value_data = cast(value_.ctypes.data, POINTER(c_int))
        value_data_p = cast((value_data), c_void_p)

        self.__acados_lib.ocp_nlp_constraints_model_set(self.nlp_config, \
            self.nlp_dims, self.nlp_in, self.nlp_out, stage, field, value_data_p)

        return


    def get_hessian_block(self, stage: int) -> np.ndarray:
        """
        Get Hessian block from last QP at stage i
        In HPIPM form [[R, S^T], [S, Q]]
        """
        Q_mat = self.get_from_qp_in(stage, 'Q')
        R_mat = self.get_from_qp_in(stage, 'R')
        S_mat = self.get_from_qp_in(stage, 'S')
        hess_block = scipy.linalg.block_diag(R_mat, Q_mat)
        nu = R_mat.shape[0]
        hess_block[nu:, :nu] = S_mat.T
        hess_block[:nu, nu:] = S_mat
        return hess_block


    def get_from_qp_in(self, stage_: int, field_: str):
        """
        Get numerical data from the current QP.

        :param stage: integer corresponding to shooting node
        :param field: string in ['A', 'B', 'b', 'Q', 'R', 'S', 'q', 'r', 'C', 'D', 'lg', 'ug', 'lbx', 'ubx', 'lbu', 'ubu']

        Note:
        - additional supported fields are ['P', 'K', 'Lr', 'p'], which can be extracted form QP solver PARTIAL_CONDENSING_HPIPM.
        - for PARTIAL_CONDENSING_* QP solvers, the following additional fields are available: ['pcond_Q', 'pcond_R', 'pcond_S', 'pcond_A', 'pcond_B', 'pcond_b', 'pcond_q', 'pcond_r', 'pcond_C', 'pcond_D', 'pcond_lg', 'pcond_ug', 'pcond_lbx', 'pcond_ubx', 'pcond_lbu', 'pcond_ubu']
        - for PARTIAL_CONDENSING_* QP solvers, the following additional fields are available: ['fcond_H']

        """
        if not isinstance(stage_, int):
            raise TypeError("stage should be int")
        if stage_ > self.N:
            raise ValueError("stage should be <= self.N")
        if field_ in self.__qp_dynamics_fields and stage_ >= self.N:
            raise ValueError(f"dynamics field {field_} not available at terminal stage")
        if field_ not in self.__all_qp_fields | self.__all_relaxed_qp_fields:
            raise ValueError(f"field {field_} not supported.")
        if field_ in self.__qp_pc_hpipm_fields:
            if self.ocp.solver_options.qp_solver != "PARTIAL_CONDENSING_HPIPM" or self.ocp.solver_options.qp_solver_cond_N != self.N:
                raise ValueError(f"field {field_} only works for PARTIAL_CONDENSING_HPIPM QP solver with qp_solver_cond_N == N.")
            if field_ in ["P", "K", "p"] and stage_ == 0 and self.__nbxe_0 > 0:
                raise ValueError(f"getting field {field_} at stage 0 only works without x0 elimination (see nbxe_0).")
        if field_ in self.__qp_pc_fields:
            if not self.ocp.solver_options.qp_solver.startswith("PARTIAL_CONDENSING"):
                raise ValueError(f"field {field_} only works for PARTIAL_CONDENSING QP solvers.")
            if field_.split("_", 1)[1] in self.__qp_dynamics_fields and stage_ >= self.ocp.solver_options.qp_solver_cond_N:
                raise ValueError(f"dynamics field {field_} not available at last stage of partial condensing")
            elif stage_ > self.ocp.solver_options.qp_solver_cond_N:
                raise ValueError(f"stage should be <= qp_solver_cond_N for partial condensing fields")
        elif field_ in self.__all_relaxed_qp_fields and not self.ocp.solver_options.nlp_solver_type == "SQP_WITH_FEASIBLE_QP":
            raise ValueError(f"field {field_} only works for SQP_WITH_FEASIBLE_QP nlp_solver_type.")
        elif field_ in self.__qp_fc_fields:
            if stage_ != 0:
                raise ValueError(f"field {field_} only works for stage 0.")
            if not self.ocp.solver_options.qp_solver.startswith("FULL_CONDENSING"):
                raise ValueError(f"field {field_} only works for FULL_CONDENSING QP solvers.")

        field = field_.encode('utf-8')
        stage = c_int(stage_)

        # get dims
        dims = np.zeros((2,), dtype=np.intc, order="C")
        dims_data = cast(dims.ctypes.data, POINTER(c_int))

        self.__acados_lib.ocp_nlp_qp_dims_get_from_attr(self.nlp_config, \
            self.nlp_dims, self.nlp_out, stage_, field, dims_data)

        # create output data
        if field_ in self.__qp_constraint_int_fields | self.__relaxed_qp_constraint_int_fields:
            out = np.zeros((np.prod(dims),), dtype=np.int32, order="C")
        else:
            out = np.zeros((np.prod(dims),), dtype=np.float64, order="C")
        out = out.reshape(dims[0], dims[1], order='F')

        out_data = cast(out.ctypes.data, POINTER(c_double))
        out_data_p = cast((out_data), c_void_p)

        # call getter
        self.__acados_lib.ocp_nlp_get_at_stage(self.nlp_solver, stage, field, out_data_p)

        if field_.endswith(("Q", "R", "H")):
            # make symmetric: copy lower triangular part to upper triangular part
            out = np.tril(out) + np.tril(out, -1).T

        return out


    def get_qp_scaling_constraints(self, stage: int) -> np.ndarray:
        """
        If the solver performs QP scaling, this function returns the scaling factors for the constraints.
        Bounds are not scaled, so the dimension is ng + nh + nphi.
        Only available if qpscaling_scale_constraints != NO_CONSTRAINT_SCALING.
        """
        if self.ocp.solver_options.qpscaling_scale_constraints == "NO_CONSTRAINT_SCALING":
            raise ValueError(f"get_qp_scaling_constraints: only works if qpscaling_scale_constraints != NO_CONSTRAINT_SCALING.")

        # call getter
        field_ = "qpscaling_constr"
        field = field_.encode('utf-8')
        dims = self.dims_get(field_, stage)
        out = np.zeros((dims,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))
        out_data_p = cast((out_data), c_void_p)
        self.__acados_lib.ocp_nlp_get_at_stage(self.nlp_solver, stage, field, out_data_p)

        return out


    def get_qp_scaling_objective(self) -> float:
        """
        Returns the cost scaling value corresponding to the previous QP solution.
        Only available if qpscaling_scale_objective != NO_OBJECTIVE_SCALING.
        """
        if self.ocp.solver_options.qpscaling_scale_objective == "NO_OBJECTIVE_SCALING":
            raise ValueError("get_qp_scaling_objective: only works for QP solvers with qpscaling_scale_objective != NO_OBJECTIVE_SCALING.")

        # create output array
        out = np.zeros((1,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        # call getter
        field = "qpscaling_obj".encode('utf-8')
        self.__acados_lib.ocp_nlp_get_at_stage(self.nlp_solver, 0, field, out_data)

        return out[0]

    def __ocp_nlp_get_from_iterate(self, iteration_, stage_, field_):
        stage = c_int(stage_)
        field = field_.encode('utf-8')
        iteration = c_int(iteration_)
        dim = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out,
                    stage, field)

        out = np.zeros((dim,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))
        out_data_p = cast((out_data), c_void_p)
        self.__acados_lib.ocp_nlp_get_from_iterate(self.nlp_solver, iteration, stage, field, out_data_p)
        return out

    def get_iterate(self, iteration: int = -1) -> AcadosOcpIterate:
        """
        Returns the solver iterate from a given iteration (use -1 for the final one).
        If iterates other than the final one are requested, the ``store_iterates`` option must be set to True.
        """

        nlp_iter = self.get_stats('nlp_iter')

        get_final_iterate = iteration == -1 or iteration == nlp_iter
        if not get_final_iterate and (iteration > nlp_iter or iteration < 0):
            raise ValueError("get_iterate: iteration needs to be nonnegative and <= nlp_iter or -1.")

        if not get_final_iterate and not self.ocp.solver_options.store_iterates:
            raise ValueError("get_iterate: the solver option store_iterates needs to be true in order to get intermediate iterates.")

        if not get_final_iterate and self.ocp.solver_options.nlp_solver_type == "SQP_RTI":
            raise NotImplementedError("get_iterate: SQP_RTI not supported.")

        d = {}
        for field in ["x", "u", "z", "sl", "su", "pi", "lam"]:
            traj = []
            for n in range(self.N+1):
                if n < self.N or not (field in ["u", "pi", "z"]):
                    if get_final_iterate:
                        traj.append(self.get(n, field))
                    else:
                        traj.append(self.__ocp_nlp_get_from_iterate(iteration, n, field))

            d[field] = traj

        return AcadosOcpIterate(**d)


    def get_iterates(self) -> AcadosOcpIterates:
        """
        Return all stored NLP solver iterates from 0 to ``nlp_iter``.
        """
        return AcadosOcpIterates(iterate_list=[self.get_iterate(n) for n in range(self.get_stats('nlp_iter')+1)])


    def dims_get(self, field_, stage_):
        return self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out,
                    c_int(stage_), field_.encode('utf-8'))


    def options_set(self, field_, value_):
        """
        Set options of the solver.

        :param field: string, possible values are:
                'print_level', 'rti_phase', 'nlp_solver_max_iter', 'max_iter', 'as_rti_level',
                'tol_eq', 'tol_stat', 'tol_ineq', 'tol_comp',
                'qp_tol_stat', 'qp_tol_eq', 'qp_tol_ineq', 'qp_tol_comp', 'qp_tau_min',
                'qp_warm_start', 'qp_mu0', 'qp_t0_init', 'qp_print_level', 'warm_start_first_qp', 'warm_start_first_qp_from_nlp',
                'globalization_fixed_step_length', 'globalization_alpha_min', 'globalization_alpha_reduction',
                'globalization_eps_sufficient_descent',
                'globalization_line_search_use_sufficient_descent', 'globalization_full_step_dual', 'globalization_use_SOC',
                'globalization_funnel_init_upper_bound', 'globalization_funnel_sufficient_decrease_factor',
                'globalization_funnel_kappa', 'globalization_funnel_fraction_switching_condition',
                'globalization_funnel_initial_penalty_parameter', 'globalization_funnel_init_increase_factor',
                'force_full_step', 'anderson_activation_threshold',
                'levenberg_marquardt', 'with_adaptive_levenberg_marquardt',
                'adaptive_levenberg_marquardt_lam', 'adaptive_levenberg_marquardt_mu_min', 'adaptive_levenberg_marquardt_mu0',
                'tau_min',
                'qp_binary_horizon', 'qp_rel_subopt', 'qp_abs_subopt' (binary constraints, PARTIAL_CONDENSING_DAQP only)

        :param value: of type int, float, string, bool

            - qp_tol_stat: QP solver tolerance stationarity
            - qp_tol_eq: QP solver tolerance equalities
            - qp_tol_ineq: QP solver tolerance inequalities
            - qp_tol_comp: QP solver tolerance complementarity
            - qp_tau_min: for HPIPM QP solvers: minimum value of barrier parameter in HPIPM
            - qp_mu0: for HPIPM QP solvers: initial value for complementarity slackness
            - qp_binary_horizon: for PARTIAL_CONDENSING_DAQP with binary constraints: -1 (default): binaries at all stages,
              k > 0: binaries only at the stages t < k, 0: binaries relaxed (no branch and bound, with multipliers)
            - qp_rel_subopt, qp_abs_subopt: for PARTIAL_CONDENSING_DAQP with binary constraints: branch and bound stops
              when no node can improve the objective J of the best binary solution by more than qp_abs_subopt + qp_rel_subopt*|J|
              (default 0: optimal)
            - qp_t0_init: for HPIPM QP solvers: initialization scheme, see `AcadosOcpOptions.qp_solver_t0_init`
            - warm_start_first_qp: indicates if first QP in SQP is warm_started
            - warm_start_first_qp_from_nlp: indicates if first QP in SQP is initialized from the NLP iterate, see `AcadosOcpOptions.nlp_solver_warm_start_first_qp_from_nlp`
            - force_full_step: bool, if True globalization is bypassed and the full step is always taken, not supported for DDP and SQP_RTI, see :py:attr:`~acados_template.acados_ocp_options.AcadosOcpOptions.force_full_step`
            - rti_phase: 0: PREPARATION_AND_FEEDBACK, 1: PREPARATION, 2: FEEDBACK; only support for nlp_solver = 'SQP_RTI'
        """
        int_fields = ['print_level',
                      'rti_phase',
                      'globalization_line_search_use_sufficient_descent',
                      'globalization_full_step_dual',
                      'globalization_use_SOC',
                      'warm_start_first_qp',
                      'as_rti_level',
                      'max_iter',
                      'nlp_solver_max_iter',
                      'qp_warm_start',
                      'qp_print_level',
                      'qp_t0_init',
                      'qp_binary_horizon']
        double_fields = ['globalization_fixed_step_length',
                         'globalization_alpha_min',
                         'globalization_alpha_reduction',
                         'globalization_eps_sufficient_descent',
                         'globalization_funnel_init_increase_factor',
                         'globalization_funnel_init_upper_bound',
                         'globalization_funnel_sufficient_decrease_factor',
                         'globalization_funnel_kappa',
                         'globalization_funnel_fraction_switching_condition',
                         'globalization_funnel_initial_penalty_parameter',
                         'levenberg_marquardt',
                         'adaptive_levenberg_marquardt_lam',
                         'adaptive_levenberg_marquardt_mu_min',
                         'adaptive_levenberg_marquardt_mu0',
                         'tau_min',
                         'tol_eq',
                         'tol_stat',
                         'tol_ineq',
                         'tol_comp',
                         'qp_tol_stat',
                         'qp_tol_eq',
                         'qp_tol_ineq',
                         'qp_tol_comp',
                         'qp_tau_min',
                         'qp_mu0',
                         'qp_rel_subopt',
                         'qp_abs_subopt',
                         'anderson_activation_threshold']
        string_fields = []
        bool_fields = ['with_adaptive_levenberg_marquardt', 'warm_start_first_qp_from_nlp', 'warm_start_first_qp', 'force_full_step']

        # binary constraints: only PARTIAL_CONDENSING_DAQP (other QP solvers exit on these fields)
        if field_ in ['qp_binary_horizon', 'qp_rel_subopt', 'qp_abs_subopt'] and self.ocp.solver_options.qp_solver != 'PARTIAL_CONDENSING_DAQP':
            raise ValueError(f'solver option \'{field_}\' is only supported by PARTIAL_CONDENSING_DAQP '
                             f'(binary constraints), got {self.ocp.solver_options.qp_solver}.')

        # check field availability and type
        if field_ in int_fields:
            if not isinstance(value_, int):
                raise TypeError(f'solver option \'{field_}\' must be of type int. You have {type(value_)}.')
            else:
                value_ctypes = c_int(value_)
        elif field_ in double_fields:
            if not isinstance(value_, float):
                raise TypeError(f'solver option \'{field_}\' must be of type float. You have {type(value_)}.')
            else:
                value_ctypes = c_double(value_)
        elif field_ in bool_fields:
            if not isinstance(value_, bool):
                raise TypeError(f'solver option \'{field_}\' must be of type bool. You have {type(value_)}.')
            else:
                value_ctypes = c_bool(value_)
        elif field_ in string_fields:
            if not isinstance(value_, str):
                raise TypeError(f'solver option \'{field_}\' must be of type str. You have {type(value_)}.')
            else:
                value_ctypes = value_.encode('utf-8')
        else:
            # NOTE: dict.fromkeys removes duplicates and keeps the order
            fields = ', '.join(dict.fromkeys(int_fields + double_fields + string_fields + bool_fields))
            raise ValueError(f'AcadosOcpSolver.options_set() does not support field \'{field_}\'.\n'
                f' Possible values are {fields}.')


        if (field_ == 'max_iter' or field_ == 'nlp_solver_max_iter') and value_ > self.ocp.solver_options.nlp_solver_max_iter:
            raise ValueError('AcadosOcpSolver.options_set() cannot increase nlp_solver_max_iter' \
                    f' above initial value {self.ocp.solver_options.nlp_solver_max_iter} (you have {value_})')

        if field_ == 'force_full_step' and value_ and self.ocp.solver_options.nlp_solver_type in ['DDP', 'SQP_RTI']:
            raise NotImplementedError(f'AcadosOcpSolver.options_set(): force_full_step is not supported for {self.ocp.solver_options.nlp_solver_type} solver.')

        if field_ == 'rti_phase':
            if value_ < 0 or value_ > 2:
                raise ValueError('AcadosOcpSolver.options_set(): argument \'rti_phase\' can '
                    'take only values 0, 1, 2 for SQP-RTI-type solvers')
            if self.ocp.solver_options.nlp_solver_type != 'SQP_RTI' and value_ > 0:
                raise ValueError('AcadosOcpSolver.options_set(): argument \'rti_phase\' can '
                    'take only value 0 for SQP-type solvers')
            if self.ocp.solver_options.nlp_solver_type == 'SQP_RTI' and self.ocp.solver_options.as_rti_level != 4 and value_ == 0:
                raise ValueError('AcadosOcpSolver.options_set(): argument \'rti_phase\' can '
                    'take only values 1, 2 for AS-RTI.')

        # encode
        field = field_.encode('utf-8')

        # call C interface
        if field_ in string_fields:
            self.__acados_lib.ocp_nlp_solver_opts_set(self.nlp_config, \
                self.nlp_opts, field, value_ctypes)
        else:
            self.__acados_lib.ocp_nlp_solver_opts_set(self.nlp_config, \
                self.nlp_opts, field, byref(value_ctypes))
        return


    def options_get(self, field_: str) -> Union[int, float]:
        """
        Get options of the solver.

        :param field: string, possible values are:
                'as_rti_level', to be extended.
        """
        int_fields = ['as_rti_level']
        if field_ == 'as_rti_level':
            if self.ocp.solver_options.nlp_solver_type != "SQP_RTI":
                raise ValueError("as_rti_level only available for SQP_RTI")

        if field_ in int_fields:
            value_ctypes = c_int(0)
        else:
            raise RuntimeError(f"Unknown field {field_}")

        field = field_.encode('utf-8')
        self.__acados_lib.ocp_nlp_solver_opts_get(self.nlp_config, self.nlp_opts, field, byref(value_ctypes))

        return value_ctypes.value



    def set_params_sparse(self, stage_: int, idx_values_: np.ndarray, param_values_):
        """
        set parameters of the solvers external function partially:
        Pseudo: solver.param[idx_values] = param_values;
        Parameters:

        :param stage: integer corresponding to shooting node
        :param idx_values: 0 based np array (or iterable) of integers: indices of parameter to be set
        :param param_values: new parameter values as numpy array
        """

        if not isinstance(stage_, int):
            raise TypeError('stage should be integer.')
        elif stage_ < 0 or stage_ > self.N:
            raise ValueError(f'stage should be in [0, N], got {stage_}')

        # if not isinstance(idx_values_, np.ndarray) or not issubclass(type(idx_values_[0]), np.integer):
        #     raise TypeError('idx_values_ must be np.array of integers.')

        if not isinstance(param_values_, np.ndarray):
            raise TypeError('param_values_ must be np.array.')
        elif np.float64 != param_values_.dtype:
            raise TypeError('param_values_ must be np.array of float64.')

        if param_values_.shape[0] != len(idx_values_):
            raise ValueError(f'param_values_ and idx_values_ must be of the same size.' +
                 f' Got sizes idx {param_values_.shape[0]}, param_values {len(idx_values_)}.')

        p_dimension = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, self.nlp_dims, self.nlp_out, stage_, "p".encode('utf-8'))
        if any(idx_values_ >= p_dimension):
            raise ValueError(f'idx_values_ contains value >= np = {p_dimension} for stage {stage_}.')

        stage = c_int(stage_)
        n_update = c_int(len(param_values_))

        param_data = cast(param_values_.ctypes.data, POINTER(c_double))
        c_idx_values = np.ascontiguousarray(idx_values_, dtype=np.intc)
        idx_data = cast(c_idx_values.ctypes.data, POINTER(c_int))

        getattr(self.shared_lib, f"{self.ocp.name}_acados_update_params_sparse") \
                                    (self.capsule, stage, idx_data, param_data, n_update)

    def set_p_global_and_precompute_dependencies(self, data_: np.ndarray):
        """
        Sets values of p_global and precomputes all parts of the CasADi graphs of all other functions that only depend on p_global.
        """

        # checks
        np_global = self.__acados_lib.ocp_nlp_dims_get_from_attr(self.nlp_config, \
                self.nlp_dims, self.nlp_out, 0, "p_global".encode('utf-8'))
        if not isinstance(data_, np.ndarray):
            raise TypeError('data must be np.array.')
        if np.float64 != data_.dtype:
            raise TypeError('data must be np.array of float64.')
        if data_.ndim != 1:
            raise ValueError('data must be one-dimensional np array.')

        data = np.ascontiguousarray(data_, dtype=np.float64)
        c_data = cast(data.ctypes.data, POINTER(c_double))
        data_len = len(data)
        if data_len != np_global:
            raise ValueError(f'data must have length {np_global}, got {data_len}.')

        status = getattr(self.shared_lib, f"{self.ocp.name}_acados_set_p_global_and_precompute_dependencies")(self.capsule, c_data, data_len)
        if self.__save_p_global:
            self.__p_global_values = data_

        return status


    def __del__(self):
        if self.solver_created:
            getattr(self.shared_lib, f"{self.ocp.name}_acados_free")(self.capsule)
            getattr(self.shared_lib, f"{self.ocp.name}_acados_free_capsule")(self.capsule)

            try:
                self.dlclose(self.shared_lib._handle)
            except:
                warnings.warn(f"acados Python interface could not close shared_lib handle of AcadosOcpSolver {self.ocp.name}.\n"
                     "Attempting to create a new one with the same name will likely result in the old one being used!")
                pass
