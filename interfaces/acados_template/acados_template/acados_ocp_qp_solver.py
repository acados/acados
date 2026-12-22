#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import os
from typing import Optional, Union
import numpy as np

from ctypes import (POINTER, byref, c_char_p, c_double, c_int, c_void_p, cast)
if os.name == 'nt':
    from ctypes import wintypes
    from ctypes import WinDLL as DllLoader
else:
    from ctypes import CDLL as DllLoader

from .acados_ocp_qp import AcadosOcpQp
from .acados_ocp_options import AcadosOcpQpOptions

from .utils import (get_acados_path, get_shared_lib_ext, get_shared_lib_prefix, get_shared_lib_dir, get_shared_lib,
                    acados_lib_is_compiled_with_openmp)
from .acados_ocp_iterate import AcadosOcpIterate


class AcadosOcpQpSolver:
    if os.name == 'nt':
        dlclose = DllLoader('kernel32', use_last_error=True).FreeLibrary
        dlclose.argtypes = [wintypes.HMODULE]
        winmode = 8 # why 8? what does that mean?
    else:
        dlclose = DllLoader(None).dlclose
        dlclose.argtypes = [c_void_p]
        winmode = None

    @property
    def N(self) -> int:
        return self.__N

    @property
    def qp_solver_name(self) -> str:
        return self.__qp_solver_name

    @property
    def status(self) -> int:
        """Return the status of the last solver call."""
        return self._status

    def __init__(self, qp: AcadosOcpQp, opts: Optional[AcadosOcpQpOptions] = None, verbose: bool = False, acados_lib_path: str = None):

        self.__solver_created = False
        self.__N = qp.N
        self.qp = qp
        qp.make_consistent()
        if opts is None:
            opts = AcadosOcpQpOptions()
        opts.make_consistent(qp.N)
        self.__qp_solver_name = opts.qp_solver
        self.opts_fields = opts._supported_fields(opts.qp_solver)
        self.opts_double_fields = opts._double_fields

        # check compatibility of qp and opts
        if opts.qp_solver not in ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_DAQP']:
            if qp.has_idxs_rev_not_idxs():
                raise ValueError(f"Solver {opts.qp_solver} does not support idxs_rev formulations that idxs. Please convert idxs_rev to idxs in the QP formulation.")
        if opts.qp_solver in ['PARTIAL_CONDENSING_HPMPC', 'PARTIAL_CONDENSING_QPDUNES']:
            if qp.has_slacks():
                raise ValueError(f"Solver {opts.qp_solver} does not support slacks, but QP has slacks.")
        if opts.qp_solver not in ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_OSQP', 'PARTIAL_CONDENSING_CLARABEL', 'FULL_CONDENSING_QPOASES', 'PARTIAL_CONDENSING_DAQP']:
            if qp.has_masks():
                raise ValueError(f"Solver {opts.qp_solver} does not support masked constraints, but QP has masked constraints.")

        # prepare library loading
        lib_ext = get_shared_lib_ext()
        lib_prefix = get_shared_lib_prefix()
        lib_dir = get_shared_lib_dir()

        # Load acados library to avoid unloading the library.
        if acados_lib_path is None:
            acados_path = get_acados_path()
            acados_lib_path = os.path.join(acados_path, 'lib')

        libacados_name = f'{lib_prefix}acados{lib_ext}'
        libacados_filepath = os.path.join(acados_lib_path, '..', lib_dir, libacados_name)
        self.__acados_lib = get_shared_lib(libacados_filepath, self.winmode)

        # find out if acados was compiled with OpenMP
        self.__acados_lib_uses_omp = acados_lib_is_compiled_with_openmp(self.__acados_lib, verbose)

        self.__acados_lib.ocp_qp_xcond_solver_config_create_from_name.argtypes = [c_char_p]
        self.__acados_lib.ocp_qp_xcond_solver_config_create_from_name.restype = c_void_p
        self.c_config = self.__acados_lib.ocp_qp_xcond_solver_config_create_from_name(opts.qp_solver.encode('utf-8'))

        # Create dimensions structure
        self.__acados_lib.ocp_qp_xcond_solver_dims_create.argtypes = [c_void_p, c_int]
        self.__acados_lib.ocp_qp_xcond_solver_dims_create.restype = c_void_p
        self.c_dims = self.__acados_lib.ocp_qp_xcond_solver_dims_create(self.c_config, c_int(qp.N))

        # Set dimensions for each stage
        self._set_dimensions_in_c()
        self.__with_sparsity = opts.with_sparsity
        if opts.with_sparsity:
            with_sparsity = c_int(1)
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(0), 'with_sparsity'.encode('utf-8'), byref(with_sparsity))

        # Opts
        # void *ocp_qp_xcond_solver_opts_create(ocp_qp_xcond_solver_config *config, ocp_qp_xcond_solver_dims *dims)
        self.__acados_lib.ocp_qp_xcond_solver_opts_create.argtypes = [c_void_p, c_void_p]
        self.__acados_lib.ocp_qp_xcond_solver_opts_create.restype = c_void_p
        self.c_opts = self.__acados_lib.ocp_qp_xcond_solver_opts_create(self.c_config, self.c_dims)

        # void ocp_qp_xcond_solver_opts_set(ocp_qp_xcond_solver_config *config, ocp_qp_xcond_solver_opts *opts, const char *field, void* value)
        self.__acados_lib.ocp_qp_xcond_solver_opts_set.argtypes = [c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_qp_xcond_solver_opts_set.restype = None
        self._set_opts_from_class(opts)

        # ocp_qp_solver *ocp_qp_create(ocp_qp_xcond_solver_config *config, ocp_qp_xcond_solver_dims *dims, void *opts_)
        self.__acados_lib.ocp_qp_create.argtypes = [c_void_p, c_void_p, c_void_p]
        self.__acados_lib.ocp_qp_create.restype = c_void_p
        self.c_solver = self.__acados_lib.ocp_qp_create(self.c_config, self.c_dims, self.c_opts)

        # Create in and out
        self.__acados_lib.ocp_qp_in_create_from_xcond_dims.argtypes = [c_void_p]
        self.__acados_lib.ocp_qp_in_create_from_xcond_dims.restype = c_void_p
        self.c_in = self.__acados_lib.ocp_qp_in_create_from_xcond_dims(self.c_dims)

        self.__acados_lib.ocp_qp_out_create_from_xcond_dims.argtypes = [c_void_p]
        self.__acados_lib.ocp_qp_out_create_from_xcond_dims.restype = c_void_p
        self.c_out = self.__acados_lib.ocp_qp_out_create_from_xcond_dims(self.c_dims)

        # Set QP data in C structures
        self._set_initial_qp_data_in_c()

        ### initialize function prototypes
        # int ocp_qp_solve(ocp_qp_solver *solver, ocp_qp_in *qp_in, ocp_qp_out *qp_out)
        self.__acados_lib.ocp_qp_solve.argtypes = [c_void_p, c_void_p, c_void_p]
        self.__acados_lib.ocp_qp_solve.restype = c_int

        self.__acados_lib.ocp_qp_xcond_solver_inf_norm_residuals.argtypes = [c_void_p, c_void_p, c_void_p, POINTER(c_double)]
        self.__acados_lib.ocp_qp_xcond_solver_inf_norm_residuals.restype = None

        # void ocp_qp_out_get(ocp_qp_out *out, int stage, const char *field, void *value)
        self.__acados_lib.ocp_qp_out_get.argtypes = [c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_qp_out_get.restype = None

        # void ocp_qp_xcond_solver_get_scalar(ocp_qp_solver *solver, ocp_qp_out *qp_out, const char *field, void* value)
        self.__acados_lib.ocp_qp_xcond_solver_get_scalar.argtypes = [c_void_p, c_void_p, c_char_p, c_void_p]
        self.__acados_lib.ocp_qp_xcond_solver_get_scalar.restype = None

        # void ocp_qp_solver_get_stats(ocp_qp_solver *solver, double* stat)
        self.__acados_lib.ocp_qp_solver_get_stats.argtypes = [c_void_p, POINTER(c_double), c_char_p]
        self.__acados_lib.ocp_qp_solver_get_stats.restype = None

        # void ocp_qp_in_dump_to_json(ocp_qp_in *qp_in, const char *json_file)
        self.__acados_lib.ocp_qp_in_dump_to_json.argtypes = [c_void_p, c_char_p]
        self.__acados_lib.ocp_qp_in_dump_to_json.restype = None

        self.__solver_created = True
        self._status = 0

        return

    def _set_dimensions_in_c(self):
        """
        Set the dimensions in the C solver from the QP object.
        """
        N = self.qp.N
        dims = self.qp.dims

        self.__acados_lib.ocp_qp_xcond_solver_dims_set.argtypes = [c_void_p, c_void_p, c_int, c_char_p, POINTER(c_int)]
        self.__acados_lib.ocp_qp_xcond_solver_dims_set.restype = None

        # Set dimensions for each stage (0 to N)
        for i in range(N + 1):
            # Number of states
            nx_data = (c_int)(dims.nx[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'nx'.encode('utf-8'), byref(nx_data))

            # Number of inputs
            nu_data = (c_int)(dims.nu[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'nu'.encode('utf-8'), byref(nu_data))

            # Number of box constraints
            nbx_data = (c_int)(dims.nbx[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'nbx'.encode('utf-8'), byref(nbx_data))

            nbu_data = (c_int)(dims.nbu[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'nbu'.encode('utf-8'), byref(nbu_data))

            # Number of general constraints
            ng_data = (c_int)(dims.ng[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'ng'.encode('utf-8'), byref(ng_data))

            # Number of slack variables
            ns_data = (c_int)(dims.ns[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'ns'.encode('utf-8'), byref(ns_data))

            # Number of x equalities
            nbxe_data = (c_int)(dims.nbxe[i])
            self.__acados_lib.ocp_qp_xcond_solver_dims_set(self.c_config, self.c_dims, c_int(i), 'nbxe'.encode('utf-8'), byref(nbxe_data))

        return

    def opts_set(self, field: str, value):
        """
        Set option in the C solver.

        :param field: string - name of the option to set.
        :param value: value of the option to set.
        """
        if field not in self.opts_fields:
            raise ValueError(f'AcadosOcpQpSolver.opts_set(field={field}, value={value}): \'{field}\' is an invalid argument.'
                             f'\n Possible values are {self.opts_fields}.')
        if self.__solver_created and field in ['cond_N', 'cond_block_size', 'hpipm_mode', 'ric_alg']:
            raise RuntimeError(f'AcadosOcpQpSolver.opts_set(field={field}, value={value}): cannot set option \'{field}\' after solver creation.')
        if field == 'cond_block_size':
            value = np.ascontiguousarray(value, dtype=np.intc)
            value_ptr = cast(value.ctypes.data, POINTER(c_int))
        elif field == 'hpipm_mode':
            value_ptr = value.encode('utf-8')
        elif field in self.opts_double_fields:
            value_c = c_double(value)
            value_ptr = byref(value_c)
        else:
            value_c = c_int(value)
            value_ptr = byref(value_c)

        self.__acados_lib.ocp_qp_xcond_solver_opts_set(self.c_config, self.c_opts, field.encode('utf-8'), value_ptr)

    def _set_opts_from_class(self, opts: AcadosOcpQpOptions):
        # first set hpipm_mode, as it may override some other options otherwise.
        if 'hpipm_mode' in self.opts_fields:
            value = getattr(opts, 'hpipm_mode')
            self.opts_set('hpipm_mode', value)

        for field in self.opts_fields:
            if field == 'hpipm_mode':
                continue
            value = getattr(opts, field)
            if value is not None:
                self.opts_set(field, value)

    def _set_initial_qp_data_in_c(self):
        # void ocp_qp_in_set(ocp_qp_xcond_solver_config *config, ocp_qp_in *in, int stage, char *field, void *value)
        self.__acados_lib.ocp_qp_in_set.argtypes = [c_void_p, c_void_p, c_int, c_char_p, c_void_p]
        self.__acados_lib.ocp_qp_in_set.restype = None
        N = self.qp.N
        qp = self.qp

        # Define field-value list pairs outside the loop
        fieldname_list_pairs = [('A', qp.A), ('B', qp.B), ('b', qp.b),
                                ('Q', qp.Q), ('S', qp.S), ('R', qp.R), ('q', qp.q), ('r', qp.r),
                                ('idxb', qp.idxb),
                                ('lbx', qp.lbx), ('ubx', qp.ubx),
                                ('lbu', qp.lbu), ('ubu', qp.ubu),
                                ('lls', qp.lls), ('lus', qp.lus),
                                ('lbx_mask', qp.lbx_mask), ('ubx_mask', qp.ubx_mask),
                                ('lbu_mask', qp.lbu_mask), ('ubu_mask', qp.ubu_mask),
                                ('lls_mask', qp.lls_mask), ('lus_mask', qp.lus_mask),
                                ('ug_mask', qp.ug_mask), ('lg_mask', qp.lg_mask),
                                ('C', qp.C), ('D', qp.D), ('lg', qp.lg), ('ug', qp.ug),
                                ('Zl', qp.Zl), ('Zu', qp.Zu), ('zl', qp.zl), ('zu', qp.zu),
                                ('idxe', qp.idxe), ('idxs_rev', qp.idxs_rev)
                                ]
        int_fields = ['idxb', 'idxe', 'idxs_rev']

        for i in range(N + 1):
            for field_name, value_list in fieldname_list_pairs:
                if i == N and field_name in qp.dynamics_fields:
                    continue
                # Get elements in column major order
                if field_name in int_fields:
                    value_ = np.ravel(value_list[i].astype(np.int32), order='F')
                    value_data = cast(value_.ctypes.data, POINTER(c_int))
                else:
                    value_ = np.ravel(value_list[i].astype(float), order='F')
                    value_data = cast(value_.ctypes.data, POINTER(c_double))
                self.__acados_lib.ocp_qp_in_set(self.c_config, self.c_in, c_int(i), field_name.encode('utf-8'), cast(value_data, c_void_p))


    def solve(self) -> int:
        """
        Solve the ocp with current input.

        :return: status of the solver
        """
        self._status = self.__acados_lib.ocp_qp_solve(self.c_solver, self.c_in, self.c_out)

        return self._status


    def get_dim_flat(self, field: str):
        """
        Get dimension of flattened iterate.
        """
        raise NotImplementedError("get_dim_flat() not implemented yet.")


    def reset(self, reset_qp_solver_mem: bool = True):
        """
        Sets current iterate to all zeros.
        """
        raise NotImplementedError("reset() not implemented yet.")



    def get(self, stage_: int, field_: str, unique_duals: bool = True) -> np.ndarray:
        """
        Get the last solution of the solver.

        :param stage: integer - stage of OCP-QP.
        :param field: string in ['x', 'u', 'pi', 'lam', 'sl', 'su']
        """

        out_fields = ['x', 'u', 'pi', 'lam', 'sl', 'su']


        if (field_ not in out_fields):
            raise ValueError(f'AcadosOcpQpSolver.get(stage={stage_}, field={field_}): \'{field_}\' is an invalid argument.'
                             f'\n Possible values are {out_fields}.')

        if not isinstance(stage_, int):
            raise TypeError(f'AcadosOcpQpSolver.get(stage={stage_}, field={field_}): stage index must be an integer, got type {type(stage_)}.')

        if stage_ < 0 or stage_ > self.N:
            raise ValueError(f'AcadosOcpQpSolver.get(stage={stage_}, field={field_}): stage index must be in [0, {self.N}], got: {stage_}.')

        if stage_ == self.N and field_ == 'pi':
            raise KeyError(f'AcadosOcpQpSolver.get(stage={stage_}, field={field_}): field \'{field_}\' does not exist at final stage {stage_}.')

        field = field_.encode('utf-8')

        if field_ == 'x':
            dim = self.qp.dims.nx[stage_]
        elif field_ == 'u':
            dim = self.qp.dims.nu[stage_]
        elif field_ == 'pi':
            dim = self.qp.dims.nx[stage_+1]
        elif field_ == 'lam':
            dim = 2*(self.qp.dims.ng[stage_] + self.qp.dims.nbx[stage_] + self.qp.dims.nbu[stage_] + self.qp.dims.ns[stage_])
        elif field_ in ['sl', 'su']:
            dim = self.qp.dims.ns[stage_]

        out = np.zeros((dim,), dtype=np.float64, order="C")
        out_data = cast(out.ctypes.data, POINTER(c_double))

        self.__acados_lib.ocp_qp_out_get(self.c_out, c_int(stage_), field, cast(out_data, c_void_p))

        # Fallback for when setting remove_x_elimination == True
        if field_ == 'lam' and unique_duals and stage_ == 0:
            hard = self.qp.dims.ng[stage_] + self.qp.dims.nbx[stage_] + self.qp.dims.nbu[stage_]
            lam_0 = out[:2*hard]
            lb_ = len(lam_0) // 2
            unique_lam = lam_0[lb_:] - lam_0[:lb_]
            lb_lam = np.maximum(0.0, -unique_lam)
            ub_lam = np.maximum(0.0,  unique_lam)
            out[:lb_] = lb_lam
            out[lb_:2*lb_] = ub_lam

        return out


    def get_flat(self, field_: str) -> np.ndarray:
        raise NotImplementedError("get_flat() not implemented yet.")


    def set_flat(self, field_: str, value_: np.ndarray) -> None:
        raise NotImplementedError("set_flat() not implemented yet.")


    def print_statistics(self):
        """
        Print iteration statistics in user friendly format, currently for HPIPM only.
        """
        full_stat = self.get_stats("statistics")
        print('\niter\tres_stat\tres_eq\t\tres_ineq\tres_comp\tdual_gap\talpha_prim\talpha_dual\tobj')
        for i in range(full_stat.shape[0]):
            print(f'{i}\t'
                f'{full_stat[i, 7]:e}\t'
                f'{full_stat[i, 8]:e}\t'
                f'{full_stat[i, 9]:e}\t'
                f'{full_stat[i, 10]:e}\t'
                f'{full_stat[i, 6]:e}\t'
                f'{full_stat[i, 4]:e}\t'
                f'{full_stat[i, 5]:e}\t'
                f'{full_stat[i, 12]:e}')

    def get_stats(self, field_: str) -> Union[int, float, np.ndarray]:
        """
        Field supports: ['tau_iter', 'time_qp_solver_call', 'time_qp_xcond', 'time_tot', 'iter', 'statistics',
        'simplex_iter', 'simplex_status', 'simplex_time', 'simplex_setup_time']

        The simplex_* fields are statistics of the feasibility stage of FULL_CONDENSING_HPIPM
        (with_simplex_feas_detect = 1); simplex_time includes simplex_setup_time.
        If the feasibility stage neither proves feasibility nor infeasibility, the QP solver returns
        ACADOS_INFEASIBILITY_DETECTION_FAILED (10) and simplex_status holds the detailed status (e.g. 2: ACADOS_MAXITER).

        The index of each column in the statistics array for HPIPM is as follows:
        0: alpha_prim_aff
        1: alpha_dual_aff
        2: mu_aff
        3: sigma
        4: alpha_prim
        5: alpha_dual
        6: mu
        7: res_stat
        8: res_eq
        9: res_ineq
        10: res_comp
        11: dual gap
        12: obj
        13: lq fact
        14: itref pred
        15: itref corr
        16: lin res stat
        17: lin res eq
        18: lin res ineq
        19: lin res comp
        20: singular
        """
        int_fields = ['iter', 'simplex_iter', 'simplex_status']
        double_fields = ['tau_iter', 'time_qp_solver_call', 'time_qp_xcond', 'time_tot', 'simplex_time', 'simplex_setup_time']

        if field_.startswith('simplex_') and self.qp_solver_name != 'FULL_CONDENSING_HPIPM':
            raise ValueError(f'{field_} is only available for FULL_CONDENSING_HPIPM, got {self.qp_solver_name}.')

        if field_ in int_fields:
            value = c_int()
            value_data = byref(value)
            self.__acados_lib.ocp_qp_xcond_solver_get_scalar(self.c_solver, self.c_out, field_.encode('utf-8'), cast(value_data, c_void_p))
            return value.value
        elif field_ in double_fields:
            value = c_double(0)
            self.__acados_lib.ocp_qp_xcond_solver_get_scalar(self.c_solver, self.c_out, field_.encode('utf-8'), byref(value))
            return value.value
        elif field_ == 'statistics':
            if 'HPIPM' not in self.qp_solver_name:
                raise NotImplementedError("statistics is only implemented for HPIPM solver for now.")
            iter_qp = self.get_stats('iter')

            stat_m = c_int()
            stat_m_data = byref(stat_m)
            self.__acados_lib.ocp_qp_xcond_solver_get_scalar(self.c_solver, self.c_out, "stat_m".encode('utf-8'), cast(stat_m_data, c_void_p))

            out = np.zeros((iter_qp+1, stat_m.value), dtype=np.float64, order="C")
            out_data = cast(out.ctypes.data, POINTER(c_double))
            self.__acados_lib.ocp_qp_solver_get_stats(self.c_solver, out_data, self.qp_solver_name.encode('utf-8'))

            return out
        else:
            raise NotImplementedError(f"get_stats() does not support field '{field_}' yet.")


    def get_cost(self) -> float:
        """
        Returns the cost value of the current solution.
        """
        full_stat = self.get_stats("statistics")
        cost = full_stat[-1, 12]
        return cost


    def get_residuals(self):
        """
        Evaluate the inf norms of the QP residuals externally current QP data and iterate.
        In the order [stationarity, dynamics, inequality, complementarity].
        The inequality and complementarity residuals use the QP
        output's inequality slacks t.

        :return: Array of four residual norms.
        """
        out = np.zeros(4, dtype=np.float64)
        out_data = cast(out.ctypes.data, POINTER(c_double))
        self.__acados_lib.ocp_qp_xcond_solver_inf_norm_residuals(self.c_dims, self.c_in, self.c_out, out_data)
        return out


    def set(self, stage_: int, field_: str, value_: np.ndarray):
        """
        Set supported numerical data in the QP input.

        The fields ``A_sparsity``, ``B_sparsity``, ``Q_sparsity``, ``S_sparsity``, ``R_sparsity``, ``C_sparsity``, ``D_sparsity``
        set the sparsity pattern of the corresponding matrix: an array of the same shape, where a zero declares the entry as structurally zero.
        They require the option :code:`with_sparsity`.
        """
        dims = self.qp.dims
        field_dims = {'lbx': dims.nbx, 'ubx': dims.nbx, 'lbu': dims.nbu, 'ubu': dims.nbu,
                      'lg': dims.ng, 'ug': dims.ng, 'lls': dims.ns, 'lus': dims.ns,
                      'lbx_mask': dims.nbx, 'ubx_mask': dims.nbx, 'lbu_mask': dims.nbu, 'ubu_mask': dims.nbu,
                      'lg_mask': dims.ng, 'ug_mask': dims.ng, 'lls_mask': dims.ns, 'lus_mask': dims.ns}
        sparsity_fields = ['A_sparsity', 'B_sparsity', 'Q_sparsity', 'S_sparsity', 'R_sparsity', 'C_sparsity', 'D_sparsity']
        if field_ not in field_dims and field_ not in sparsity_fields:
            raise ValueError(f"AcadosOcpQpSolver.set(stage={stage_}, field={field_}): '{field_}' is an invalid argument."
                             f"\n Possible values are {list(field_dims.keys()) + sparsity_fields}.")

        if not isinstance(stage_, int):
            raise TypeError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): stage index must be an integer, got type {type(stage_)}.')

        if stage_ < 0 or stage_ > self.N:
            raise ValueError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): stage index must be in [0, {self.N}], got: {stage_}.')

        if field_ in sparsity_fields:
            # 0/1 matrix with the shape of the matrix it belongs to
            if not self.__with_sparsity:
                raise ValueError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): requires the option with_sparsity.')
            if stage_ == self.N and field_ in ['A_sparsity', 'B_sparsity']:
                raise KeyError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): field \'{field_}\' does not exist at final stage {stage_}.')
            nx, nu, ng = dims.nx[stage_], dims.nu[stage_], dims.ng[stage_]
            if field_ == 'A_sparsity':
                expected_shape = (dims.nx[stage_+1], nx)
            elif field_ == 'B_sparsity':
                expected_shape = (dims.nx[stage_+1], nu)
            elif field_ == 'Q_sparsity':
                expected_shape = (nx, nx)
            elif field_ == 'S_sparsity':
                expected_shape = (nu, nx)
            elif field_ == 'R_sparsity':
                expected_shape = (nu, nu)
            elif field_ == 'C_sparsity':
                expected_shape = (ng, nx)
            else:
                expected_shape = (ng, nu)
            value = np.asarray(value_, dtype=np.float64)
            # an empty matrix is accepted with any empty shape
            if value.shape != expected_shape and not (value.size == 0 and 0 in expected_shape):
                raise ValueError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): mismatching dimension; expected {expected_shape}, got {value.shape}.')
            # column major order
            value = np.ravel(value, order='F')
        else:
            value = np.asarray(value_, dtype=np.float64).reshape(-1)
            expected_dim = field_dims[field_][stage_]
            if value.size != expected_dim:
                raise ValueError(f'AcadosOcpQpSolver.set(stage={stage_}, field={field_}): mismatching dimension; expected {expected_dim}, got {value.size}.')

        value = np.ascontiguousarray(value)
        self.__acados_lib.ocp_qp_in_set(
            self.c_config,
            self.c_in,
            c_int(stage_),
            field_.encode('utf-8'),
            cast(value.ctypes.data, c_void_p),
        )


    def get_iterate(self,) -> AcadosOcpIterate:
        d = {}
        for field in ["x", "u", "sl", "su", "pi", "lam"]:
            traj = []
            for n in range(self.N+1):
                if n < self.N or not (field in ["pi"]):
                    traj.append(self.get(n, field))
            d[field] = traj
        d["z"] = [np.array([]) for _ in range(self.N)]  # z not supported
        return AcadosOcpIterate(**d)


    def dump_qp_to_json(self, json_file: str):
        """
        Dump the QP input data to a JSON file.

        :param json_file: string - path to the JSON file.
        """
        self.__acados_lib.ocp_qp_in_dump_to_json(self.c_in, json_file.encode('utf-8'))