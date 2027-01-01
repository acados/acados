#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.
import casadi as ca

import numpy as np

from .utils import casadi_length, is_casadi_SX, is_empty
from .acados_ocp import AcadosOcp
from .acados_sim import AcadosSim
from .acados_ocp_iterate import AcadosOcpIterate, AcadosOcpFlattenedIterate
import importlib.util

class AcadosCasadiOcp:

    def __init__(self, ocp: AcadosOcp, 
                 with_hessian=False, 
                 multiple_shooting=True, 
                 with_casados=False,):
        """
        Creates an equivalent CasADi NLP formulation of the OCP.

        Notes:
        g in CasADi is general nonlinear constraint, containing:
        - dynamic constraints/equality constraint: x_next - f(x, u, p) = 0
        - softened bounds on u and x, hard bounds are bounds on the NLP variables
        - general linear inequality constraints: lg <= g(x,u,p) = Ax + Bu + Cp <= ug
        - general nonlinear inequality constraints: lh <= h(x, u, p) <= uh
        - convex-over-nonlinear inequality constraints: lphi <= phi(r(x, u, p)) <= uphi
         in acados formulation
        A softened constraint lb <= c <= ub is split into lb <= c + sl and c - su <= ub.

        :return: nlp_dict, bounds_dict, w0 (initial guess)
        """
        ocp.make_consistent()

        # create index map for variables
        self._index_map = {

            ## indices of primal variables ##
            # indices of state and control variables within w
            'x_in_w': [],
            'u_in_w': [],
            # indices of all slack variables of a stage within w, in the order used in acados
            'sl_h_in_w': [],
            'su_h_in_w': [],
            # indices of parameters within p_nlp
            'p_in_p_nlp': [],
            'p_global_in_p_nlp': [],
            # single shooting only: indices of the initial state within p_nlp
            'x0_in_p_nlp': [],
            'yref_in_p_nlp': [],

            ## indices of dual variables ##
            # indices of dual variable for variables within lam_w in casadi formulation
            'lam_bx_in_lam_w':[],
            'lam_bu_in_lam_w': [],
            # positions of the softened bounds within bx and bu, these bounds are part of g
            'soft_bx': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            'soft_bu': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            'lam_sl_h_in_lam_w': [],
            'lam_su_h_in_lam_w': [],
            # indices of dual variable for dynamic constraints within lam_g in casadi formulation
            'pi_in_lam_g': [],
            # indices of dual variables for g/h/phi in acados formulation within lam_g in casadi formulation
            'lam_g_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            'lam_h_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            'lam_phi_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            # backward-compatible combined indices for [g, h, phi]
            'lam_gnl_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            # indices of dual variable for soften constraints within lam_g in casadi formulation
            'lam_gnl_sl_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
            'lam_gnl_su_in_lam_g': [[] for _ in range(ocp.solver_options.N_horizon+1)],
        }
        # indices of the lower and upper bound of each constraint within g, only the softened ones for bu and bx
        for gnl_type in ['bu', 'bx', 'g', 'h', 'phi']:
            for side in ['l', 'u']:
                self._index_map[f'{side}{gnl_type}_in_g'] = [[] for _ in range(ocp.solver_options.N_horizon+1)]
        self.offset_w = 0  # offset for the indices in index_map
        self.offset_gnl = 0
        self.offset_lam = 0
        self.offset_p = 0

        # unpack
        model = ocp.model
        dims = ocp.dims
        constraints = ocp.constraints
        cost = ocp.cost
        solver_options = ocp.solver_options
        N_horizon = solver_options.N_horizon

        # check what is not supported yet
        if dims.nz > 0:
            raise NotImplementedError("AcadosCasadiOcpSolver does not support algebraic variables (z) yet.")
        if with_casados:
            spec = importlib.util.find_spec("casados_integrator")
            if spec is None:
                raise ImportError("casados is not installed. Please install casados to use AcadosCasadiOcpSolver with casados.")
            else:
                from casados_integrator import CasadosIntegrator
        if not multiple_shooting and any([dims.nbx, dims.nbx_e]):
            raise NotImplementedError("AcadosCasadiOcpSolver with single shooting does not support state bounds on stages 1, ..., N yet.")
        if ocp.solver_options.integrator_type not in ["DISCRETE", "ERK"] and not with_casados:
            raise NotImplementedError(f"AcadosCasadiOcpSolver does not support integrator_type "f"{ocp.solver_options.integrator_type} without casados.")

        ### Slacks ###
        idxs_rev_nodes, ls_nodes, us_nodes = zip(*[self._get_slack_node(i, constraints, dims) for i in range(N_horizon+1)])
        if not multiple_shooting and any(np.any(idxs_rev['bx'] >= 0) for idxs_rev in idxs_rev_nodes):
            raise NotImplementedError("AcadosCasadiOcpSolver with single shooting does not support soft bounds on the initial state.")

        ### Variables and Parameters ###
        ## List for Symbolic variables
        # variables
        ca_symbol = model.get_casadi_symbol()
        xtraj_nodes = []
        utraj_nodes = []
        sl_nodes = []
        su_nodes = []
        ptraj_nodes = []
        ## Lists for NLP formulation
        w_sym_list = [] # w = [x0, u0, sl0, su0, x1, u1, ...]
        lbw_list = []
        ubw_list = []
        w0_list = []
        p_list = []
        x_guess = ocp.constraints.x0 if ocp.constraints.has_x0 else np.zeros((dims.nx,))

        # setup state and control nodes, and corresponding bounds and initial guess
        if multiple_shooting:
            for i in range(N_horizon+1):
                self._create_symbolic_with_bound_and_append('x', ca_symbol, xtraj_nodes,
                                                            w_sym_list, lbw_list, ubw_list, w0_list,
                                                            x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
                if i < N_horizon:
                    self._create_symbolic_with_bound_and_append('u', ca_symbol, utraj_nodes,
                                                      w_sym_list, lbw_list, ubw_list, w0_list,
                                                      x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
                self._create_symbolic_with_bound_and_append('sl', ca_symbol, sl_nodes,
                                                  w_sym_list, lbw_list, ubw_list, w0_list,
                                                  x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
                self._create_symbolic_with_bound_and_append('su', ca_symbol, su_nodes,
                                                  w_sym_list, lbw_list, ubw_list, w0_list,
                                                  x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
        else: # single_shooting
            # the initial state is a parameter of the NLP, such that it can be updated
            x0_node = ca_symbol('x0', dims.nx, 1)
            xtraj_nodes.append(x0_node)
            for i in range(N_horizon+1):
                if i < N_horizon:
                    self._create_symbolic_with_bound_and_append('u', ca_symbol, utraj_nodes,
                                                      w_sym_list, lbw_list, ubw_list, w0_list,
                                                      x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
                self._create_symbolic_with_bound_and_append('sl', ca_symbol, sl_nodes,
                                                  w_sym_list, lbw_list, ubw_list, w0_list,
                                                  x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])
                self._create_symbolic_with_bound_and_append('su', ca_symbol, su_nodes,
                                                  w_sym_list, lbw_list, ubw_list, w0_list,
                                                  x_guess, constraints, i, dims, idxs_rev_nodes[i], ls_nodes[i], us_nodes[i])

        # setup parameter nodes and values
        for i in range(N_horizon+1):
            self._append_node_and_value_for_params(ca_symbol, p_list, ptraj_nodes, i, ocp)
        p_list.append(ocp.p_global_values)
        self._index_map['p_global_in_p_nlp'].append(list(range(self.offset_p, self.offset_p+dims.np_global)))
        self.offset_p += dims.np_global
        if not multiple_shooting:
            p_list.append(x_guess)
            self._index_map['x0_in_p_nlp'] = list(range(self.offset_p, self.offset_p+dims.nx))
            self.offset_p += dims.nx

        # vectorize
        w = ca.vertcat(*w_sym_list)
        lbw = ca.vertcat(*lbw_list)
        ubw = ca.vertcat(*ubw_list)
        p_nlp = ca.vertcat(*ptraj_nodes, model.p_global)
        if not multiple_shooting:
            p_nlp = ca.vertcat(p_nlp, x0_node)
        nw = self.offset_w  # number of primal variables

        ### Constraints and Hessian ###
        g = []
        lbg = []
        ubg = []
        if with_hessian:
            lam_g = []
            hess_l = ca.DM.zeros((nw, nw))
        # dynamics constraints
        dt = ca_symbol('dt', 1, 1)
        param = ca.vertcat(model.p, model.p_global, dt)
        if not with_casados:
            if solver_options.integrator_type == "DISCRETE":
                self.__f_discr_fun = ca.Function('f_discr_fun', [model.x, model.u, param], [model.disc_dyn_expr])
            elif solver_options.integrator_type == "ERK":
                param_base = ca.vertcat(model.p, model.p_global)
                u_p_combined = ca.vertcat(model.u, param_base)
                ca_expl_ode = ca.Function('ca_expl_ode', [model.x, u_p_combined], [model.f_expl_expr])
                rk_fun = ca.simpleRK(ca_expl_ode, solver_options.sim_method_num_steps[0], solver_options.sim_method_num_stages[0])
                self.__f_discr_fun = ca.Function('f_discr_fun', [model.x, model.u, param], [rk_fun(model.x, u_p_combined, dt)])
            else:
                raise NotImplementedError(f"Integrator type {solver_options.integrator_type} not supported.")
        else:
            if solver_options.integrator_type == "DISCRETE":
                x_next = model.disc_dyn_expr
            elif solver_options.integrator_type in ["ERK", "IRK", "GNSF"]:
                sim = AcadosSim().from_ocp(ocp)
                sim.solver_options.sens_forw = True
                sim.solver_options.sens_algebraic = False
                sim.solver_options.sens_hess = True if solver_options.integrator_type != "GNSF" else False
                sim.solver_options.sens_adj = True
                casados_integrator = CasadosIntegrator(sim)
                x_next = casados_integrator(x0=model.x, u= model.u, p=param)["xf"]
                self._casados_integrator = casados_integrator
            else:
                raise NotImplementedError(f"Integrator type {solver_options.integrator_type} not supported.")
            self.__f_discr_fun = ca.Function('f_discr_fun', [model.x, model.u, param], [x_next])

        for i in range(N_horizon+1):
            # add dynamics constraints
            if multiple_shooting:
                if i < N_horizon:
                    utraj_node = utraj_nodes[i] if dims.nu > 0 else ca_symbol('dummy_u', 0, 1)
                    ptraj_node = ptraj_nodes[i][:dims.np] if dims.np > 0 else ca_symbol('dummy_p', 0, 1)
                    param = ca.vertcat(ptraj_node, model.p_global, solver_options.time_steps[i])
                    dyn_equality = xtraj_nodes[i+1] - self.__f_discr_fun(xtraj_nodes[i], utraj_node, param)

                    self._append_constraints(i, 'dyn', g, lbg, ubg,
                                            g_expr = dyn_equality,
                                            lbg_expr = np.zeros((dims.nx, 1)),
                                            ubg_expr = np.zeros((dims.nx, 1)),
                                            cons_dim=dims.nx)
                    if with_hessian:
                        # add hessian of dynamics constraints
                        lam_g_dyn = ca_symbol(f'lam_g_dyn{i}', dims.nx, 1)
                        lam_g.append(lam_g_dyn)
                        if ocp.solver_options.hessian_approx == 'EXACT' and ocp.solver_options.exact_hess_dyn:
                            adj = ca.jtimes(dyn_equality, w, lam_g_dyn, True)
                            hess_l += ca.jacobian(adj, w, {"symmetric": is_casadi_SX(model.x)})
            else: # single_shooting
                if i < N_horizon:
                    utraj_node = utraj_nodes[i] if dims.nu > 0 else ca_symbol('dummy_u', 0, 1)
                    ptraj_node = ptraj_nodes[i][:dims.np] if dims.np > 0 else ca_symbol('dummy_p', 0, 1)
                    param = ca.vertcat(ptraj_node, model.p_global, solver_options.time_steps[i])
                    x_next = self.__f_discr_fun(xtraj_nodes[i], utraj_node, param)
                    xtraj_nodes.append(x_next)

            # Nonlinear Constraints
            constraint_dict = self._get_constraint_node(i, N_horizon, xtraj_nodes, utraj_nodes, ptraj_nodes, model, constraints, dims)

            # add softened bounds on u and x
            idxs_rev, slacks = idxs_rev_nodes[i], (sl_nodes[i], su_nodes[i])
            for field, node, idxb, lb, ub in [('bu', utraj_nodes[i] if i < N_horizon else None, constraints.idxbu, constraints.lbu, constraints.ubu),
                                              ('bx', xtraj_nodes[i], constraint_dict['idxbx'], constraint_dict['lbx'], constraint_dict['ubx'])]:
                soft = np.flatnonzero(idxs_rev[field] >= 0)
                if len(soft) > 0:
                    lam_b = self._append_inequality(i, field, g, lbg, ubg, node[idxb[soft].tolist()], lb[soft], ub[soft], idxs_rev[field][soft], slacks, ca_symbol)
                    self._index_map[f'soft_{field}'][i] = soft.tolist()
                    if with_hessian:
                        lam_g.append(lam_b)

            # add linear constraints
            if constraint_dict['ng'] > 0:
                lam_lin = self._append_inequality(i, 'g', g, lbg, ubg, constraint_dict['linear_constr_expr'], constraint_dict['lg'], constraint_dict['ug'], idxs_rev['g'], slacks, ca_symbol)
                if with_hessian:
                    lam_g.append(lam_lin)

            # add nonlinear constraints using constraint_dict directly (no locals)
            if constraint_dict['nh'] > 0:
                lam_h_rows = self._append_inequality(i, 'h', g, lbg, ubg, constraint_dict['h_i_nlp_expr'], constraint_dict['lh'], constraint_dict['uh'], idxs_rev['h'], slacks, ca_symbol)
                if with_hessian:
                    # add hessian contribution
                    lam_g.append(lam_h_rows)
                    lam_h = self._sum_soft_multipliers(lam_h_rows, idxs_rev['h'])
                    if ocp.solver_options.hessian_approx == 'EXACT' and ocp.solver_options.exact_hess_constr:
                        adj = ca.jtimes(constraint_dict['h_i_nlp_expr'], w, lam_h, True)
                        hess_l += ca.jacobian(adj, w, {"symmetric": is_casadi_SX(model.x)})

            # add convex-over-nonlinear constraints
            if constraint_dict['nphi'] > 0:
                conl_constr_fun = constraint_dict['conl_constr_fun']
                if i < N_horizon:
                    utraj_node = utraj_nodes[i] if dims.nu > 0 else ca_symbol('dummy_u', 0, 1)
                else:
                    utraj_node = ca_symbol('dummy_u', 0, 1)
                ptraj_node = ptraj_nodes[i][:dims.np] if dims.np > 0 else ca_symbol('dummy_p', 0, 1)
                phi_i_nlp_expr = conl_constr_fun(xtraj_nodes[i], utraj_node, ptraj_node, model.p_global)
                lam_phi = self._append_inequality(i, 'phi', g, lbg, ubg, phi_i_nlp_expr, constraint_dict['lphi'], constraint_dict['uphi'], idxs_rev['phi'], slacks, ca_symbol)
                if with_hessian:
                    lam_g.append(lam_phi)
                    # always use CONL Hessian approximation here, disregarding inner second derivative
                    outer_hess_r = ca.vertcat(*[ca.hessian(constraint_dict['con_phi_expr'][j], constraint_dict['con_r_in_phi'])[0] for j in range(constraint_dict['nphi'])])
                    outer_hess_r = ca.substitute(outer_hess_r, constraint_dict['con_r_in_phi'], constraint_dict['con_r_expr'])
                    r_in_nlp = ca.substitute(constraint_dict['con_r_expr'], model.x, xtraj_nodes[-1])
                    dr_dw = ca.jacobian(r_in_nlp, w)
                    hess_l += dr_dw.T @ outer_hess_r @ dr_dw

        ### Cost and Hessian ###
        nlp_cost = 0
        residual_list = []
        for i in range(N_horizon+1):
            cost_dict = self._get_cost_node(i, N_horizon, xtraj_nodes, utraj_nodes, p_nlp, sl_nodes, su_nodes, ocp)

            cost_fun_i = ca.Function(f'cost_fun_{i}', [model.x, model.u, cost_dict['p_for_model'], model.p_global], [cost_dict['cost_expr']])
            cost_i = cost_fun_i(cost_dict['xtraj_node'], cost_dict['utraj_node'], cost_dict['ptraj_node'], model.p_global)
            nlp_cost += solver_options.cost_scaling[i] * cost_i

            if cost_dict['residual_expr'] is not None:
                residual_fun_i = ca.Function(f'residual_fun_{i}', [model.x, model.u, cost_dict['p_for_model'], model.p_global], [cost_dict['residual_expr']])
                residual_i = ca.sqrt(solver_options.cost_scaling[i]) * ca.sqrt(cost_dict['W_mat']) @ residual_fun_i(cost_dict['xtraj_node'], cost_dict['utraj_node'], cost_dict['ptraj_node'], model.p_global)
                residual_list.append(residual_i)
            if cost_dict['ns'] > 0:
                penalty_expr_i = 0.5 * ca.mtimes(cost_dict['sl_node'].T, ca.mtimes(np.diag(cost_dict['Zl']), cost_dict['sl_node'])) + \
                    ca.mtimes(cost_dict['zl'].reshape(-1, 1).T, cost_dict['sl_node']) + \
                    0.5 * ca.mtimes(cost_dict['su_node'].T, ca.mtimes(np.diag(cost_dict['Zu']), cost_dict['su_node'])) + \
                    ca.mtimes(cost_dict['zu'].reshape(-1, 1).T, cost_dict['su_node'])
                nlp_cost += solver_options.cost_scaling[i] * penalty_expr_i

        if with_hessian:
            lam_f = ca_symbol('lam_f', 1, 1)
            if (ocp.cost.cost_type == "LINEAR_LS" and ocp.cost.cost_type_0 == "LINEAR_LS" and ocp.cost.cost_type_e == "LINEAR_LS"):
                hess_l += lam_f * ca.hessian(nlp_cost, w)[0]
            elif (ocp.cost.cost_type == "NONLINEAR_LS" and ocp.cost.cost_type_0 == "NONLINEAR_LS" and ocp.cost.cost_type_e == "NONLINEAR_LS"):
                if  ocp.solver_options.hessian_approx == 'EXACT':
                    hess_l += lam_f * ca.hessian(nlp_cost, w)[0]
                elif ocp.solver_options.hessian_approx == 'GAUSS_NEWTON':
                    Gauss_Newton = 0
                    for i in range(len(residual_list)):
                        dr_dw = ca.jacobian(residual_list[i], w)
                        Gauss_Newton += dr_dw.T @ dr_dw
                    hess_l += lam_f * Gauss_Newton
            else:
                raise NotImplementedError("Hessian approximation not implemented for this cost type.")
            lam_g_vec = ca.vertcat(*lam_g)
            nlp_hess_l_custom = ca.Function('nlp_hess_l', [w, p_nlp, lam_f, lam_g_vec], [ca.triu(hess_l)])
            assert casadi_length(lam_g_vec) == casadi_length(ca.vertcat(*g)), f"Number of nonlinear constraints does not match the expected number, got {casadi_length(lam_g_vec)} != {casadi_length(ca.vertcat(*g))}."
        else:
            nlp_hess_l_custom = None
            hess_l = None

        ### Create NLP ###
        nlp = {"x": w, "p": p_nlp, "g": ca.vertcat(*g), "f": nlp_cost}
        if multiple_shooting:
            self.__x_traj_fun = None
        else:
            # states are eliminated in single shooting, they are obtained by simulating the dynamics
            self.__x_traj_fun = ca.Function('x_traj_fun', [w, p_nlp], [ca.horzcat(*xtraj_nodes)])
        bounds = {"lbx": lbw, "ubx": ubw, "lbg": ca.vertcat(*lbg), "ubg": ca.vertcat(*ubg)}
        w0 = np.concatenate(w0_list)
        p = np.concatenate(p_list)

        self.__nlp = nlp
        self.__bounds = bounds
        self.__w0 = w0
        self.__p = p
        self.__index_map = self._index_map
        self.__nlp_hess_l_custom = nlp_hess_l_custom
        self.__hess_approx_expr = hess_l

    def _create_symbolic_with_bound_and_append(self, _field, ca_symbol, node_list,
                                     w_sym_list, lbw_list, ubw_list, w0_list,
                                     x_guess, constraints, i, dims, idxs_rev, ls, us):
        """
        Helper function to append a node to the NLP formulation.
        """
        if i == 0:
            ns = dims.ns_0
            nx = dims.nx
            nu = dims.nu
        elif i < dims.N:
            ns = dims.ns
            nx = dims.nx
            nu = dims.nu
        else:
            ns = dims.ns_e
            nx = dims.nx
            nu = 0

        if _field == 'x':
            node_list.append(ca_symbol(f'x{i}', nx, 1))
            w_sym_list.append(node_list[i])
            lbx, ubx = self._set_bounds_indices('x', i, constraints, dims, idxs_rev, ls, us)
            lbw_list.append(lbx)
            ubw_list.append(ubx)
            w0_list.append(x_guess)
            self._index_map['x_in_w'].append(list(range(self.offset_w, self.offset_w + nx)))
            self.offset_w += nx
        elif _field == 'u':
            node_list.append(ca_symbol(f'u{i}', nu, 1))
            w_sym_list.append(node_list[i])
            lbu, ubu = self._set_bounds_indices('u', i, constraints, dims, idxs_rev, ls, us)
            lbw_list.append(lbu)
            ubw_list.append(ubu)
            w0_list.append(np.zeros((nu,)))
            self._index_map['u_in_w'].append(list(range(self.offset_w, self.offset_w + nu)))
            self.offset_w += nu
        elif _field == 'sl':
            lbsl, ubsl = self._set_bounds_indices('sl', i, constraints, dims, idxs_rev, ls, us)
            lbw_list.append(lbsl)
            ubw_list.append(ubsl)
            if ns > 0:
                node_list.append(ca_symbol(f'sl{i}', ns, 1))
                w_sym_list.append(node_list[i])
                w0_list.append(np.zeros((ns,)))
                self._index_map['sl_h_in_w'].append(list(range(self.offset_w, self.offset_w + ns)))
                self.offset_w += ns
            else:
                node_list.append([])
                self._index_map['sl_h_in_w'].append([])
        elif _field == 'su':
            lbsu, ubsu = self._set_bounds_indices('su', i, constraints, dims, idxs_rev, ls, us)
            lbw_list.append(lbsu)
            ubw_list.append(ubsu)
            if ns > 0:
                node_list.append(ca_symbol(f'su{i}', ns, 1))
                w_sym_list.append(node_list[i])
                w0_list.append(np.zeros((ns,)))
                self._index_map['su_h_in_w'].append(list(range(self.offset_w, self.offset_w + ns)))
                self.offset_w += ns
            else:
                node_list.append([])
                self._index_map['su_h_in_w'].append([])

    def _append_node_and_value_for_params(self, ca_symbol, p_list, node, stage, ocp:AcadosOcp):
        """
        Helper function to append parameter values to the NLP formulation.
        """
        if stage == 0:
            ny = ocp.dims.ny_0
            yref = ocp.cost.yref_0
        elif stage < ocp.solver_options.N_horizon:
            ny = ocp.dims.ny
            yref = ocp.cost.yref
        else:
            ny = ocp.dims.ny_e
            yref = ocp.cost.yref_e

        node.append(ca.vertcat(ca_symbol(f'p{stage}', ocp.dims.np, 1), ca_symbol(f'yref{stage}', ny, 1)))
        p_list.append(ocp.parameter_values)
        self._index_map['p_in_p_nlp'].append(list(range(self.offset_p, self.offset_p + ocp.dims.np)))
        self.offset_p += ocp.dims.np
        p_list.append(yref) if yref is not None else p_list.append([])
        self._index_map['yref_in_p_nlp'].append(list(range(self.offset_p, self.offset_p + ny)))
        self.offset_p += ny

    def _set_bounds_indices(self, _field, i, constraints, dims, idxs_rev, ls, us):
        """
        Helper function to set bounds and indices for the primal variables.
        """
        if i == 0:
            idxbx = constraints.idxbx_0
            idxbu = constraints.idxbu
            lbx = constraints.lbx_0
            ubx = constraints.ubx_0
            lbu = constraints.lbu
            ubu = constraints.ubu
            ns = dims.ns_0
        elif i < dims.N:
            idxbx = constraints.idxbx
            idxbu = constraints.idxbu
            lbx = constraints.lbx
            ubx = constraints.ubx
            lbu = constraints.lbu
            ubu = constraints.ubu
            ns = dims.ns
        elif i == dims.N:
            idxbx = constraints.idxbx_e
            lbx = constraints.lbx_e
            ubx = constraints.ubx_e
            ns = dims.ns_e

        if _field == 'x':
            lb_default = -np.inf * ca.DM.ones((dims.nx, 1))
            ub_default = np.inf * ca.DM.ones((dims.nx, 1))
            # softened bounds are part of g
            hard = idxs_rev['bx'] < 0
            lb_default[idxbx[hard]] = lbx[hard]
            ub_default[idxbx[hard]] = ubx[hard]
            self._index_map['lam_bx_in_lam_w'].append(list(self.offset_lam + idxbx))
            self.offset_lam += dims.nx
        elif _field == 'u':
            lb_default = -np.inf * ca.DM.ones((dims.nu, 1))
            ub_default = np.inf * ca.DM.ones((dims.nu, 1))
            # softened bounds are part of g
            hard = idxs_rev['bu'] < 0
            lb_default[idxbu[hard]] = lbu[hard]
            ub_default[idxbu[hard]] = ubu[hard]
            self._index_map['lam_bu_in_lam_w'].append(list(self.offset_lam + idxbu))
            self.offset_lam += dims.nu
        elif _field == 'sl':
            lb_default = ca.DM(ls)
            ub_default = np.inf * ca.DM.ones((ns, 1))
            self._index_map['lam_sl_h_in_lam_w'].append(list(self.offset_lam + np.arange(ns)))
            self.offset_lam += ns
        elif _field == 'su':
            lb_default = ca.DM(us)
            ub_default = np.inf * ca.DM.ones((ns, 1))
            self._index_map['lam_su_h_in_lam_w'].append(list(self.offset_lam + np.arange(ns)))
            self.offset_lam += ns
        return lb_default, ub_default

    def _get_slack_node(self, i, constraints, dims):
        """
        Helper function to get the slack formulation for a given stage.

        :return: idxs_rev, ls, us, where idxs_rev[field] contains for each constraint in field the index of its slack, or -1 if it is hard,
        and ls, us are the lower bounds on the slacks
        """
        c = constraints
        if i == 0 and dims.N > 0:
            n_constr = [dims.nbu, dims.nbx_0, dims.ng, dims.nh_0, dims.nphi_0]
            idxs_rev, ls, us = c.idxs_rev_0, c.ls_0, c.us_0
            # NOTE: bounds on x are not slacked at stage 0 in the idxs* formulation
            idxs = [c.idxsbu, np.array([]), c.idxsg, c.idxsh_0, c.idxsphi_0]
            ls_list, us_list = [c.lsbu, c.lsg, c.lsh_0, c.lsphi_0], [c.usbu, c.usg, c.ush_0, c.usphi_0]
        elif i < dims.N:
            n_constr = [dims.nbu, dims.nbx, dims.ng, dims.nh, dims.nphi]
            idxs_rev, ls, us = c.idxs_rev, c.ls, c.us
            idxs = [c.idxsbu, c.idxsbx, c.idxsg, c.idxsh, c.idxsphi]
            ls_list, us_list = [c.lsbu, c.lsbx, c.lsg, c.lsh, c.lsphi], [c.usbu, c.usbx, c.usg, c.ush, c.usphi]
        else:
            n_constr = [0, dims.nbx_e, dims.ng_e, dims.nh_e, dims.nphi_e]
            idxs_rev, ls, us = c.idxs_rev_e, c.ls_e, c.us_e
            idxs = [np.array([]), c.idxsbx_e, c.idxsg_e, c.idxsh_e, c.idxsphi_e]
            ls_list, us_list = [c.lsbx_e, c.lsg_e, c.lsh_e, c.lsphi_e], [c.usbx_e, c.usg_e, c.ush_e, c.usphi_e]

        offsets = np.cumsum([0] + n_constr)
        if is_empty(idxs_rev):
            idxs_in_stage = np.concatenate([offset + idx for offset, idx in zip(offsets, idxs)]).astype(int)
            idxs_rev = np.full(offsets[-1], -1)
            idxs_rev[idxs_in_stage] = np.arange(len(idxs_in_stage))
            ls, us = np.concatenate(ls_list), np.concatenate(us_list)

        idxs_rev_dict = {field: idxs_rev[offsets[j]:offsets[j+1]].astype(int) for j, field in enumerate(['bu', 'bx', 'g', 'h', 'phi'])}
        return idxs_rev_dict, ls, us

    def _append_inequality(self, i, field, g, lbg, ubg, expr, lb, ub, idxs_rev, slacks, ca_symbol):
        """
        Helper function to append the constraints lb <= expr <= ub to the NLP formulation.
        A softened constraint is split into lb <= expr + sl and expr - su <= ub.

        :return: symbolic multiplier for the appended rows of g
        """
        offset = self.offset_gnl
        if np.all(idxs_rev < 0):
            self._append_constraints(i, 'gnl', g, lbg, ubg, expr, lb, ub, cons_dim=len(lb), gnl_type=field)
        else:
            sl, su = slacks
            inf = np.inf * ca.DM.ones((1, 1))
            for j, idx_slack in enumerate(idxs_rev):
                if idx_slack < 0:
                    self._append_constraints(i, 'gnl', g, lbg, ubg, expr[j], lb[j], ub[j], cons_dim=1, gnl_type=field)
                else:
                    self._append_constraints(i, 'gnl', g, lbg, ubg, expr[j] + sl[idx_slack], lb[j], inf, cons_dim=1, sl=True, gnl_type=field)
                    self._append_constraints(i, 'gnl', g, lbg, ubg, expr[j] - su[idx_slack], -inf, ub[j], cons_dim=1, su=True, gnl_type=field)
        return ca_symbol(f'lam_{field}_{i}', self.offset_gnl - offset, 1)

    @staticmethod
    def _sum_soft_multipliers(lam_rows, idxs_rev):
        """
        Helper function to get one multiplier per constraint, by adding the two multipliers of each softened constraint.
        """
        lam = []
        row = 0
        for idx_slack in idxs_rev:
            n_rows = 1 if idx_slack < 0 else 2
            lam.append(ca.sum1(lam_rows[row:row+n_rows]))
            row += n_rows
        return ca.vertcat(*lam)

    def _append_constraints(self, i, _field, g, lbg, ubg, g_expr, lbg_expr, ubg_expr, cons_dim, sl=False, su=False, gnl_type=None):
        """
        Helper function to append constraints to the NLP formulation.
        """
        g.append(g_expr)
        lbg.append(lbg_expr)
        ubg.append(ubg_expr)
        if _field == 'dyn':
            self._index_map['pi_in_lam_g'].append(list(range(self.offset_gnl, self.offset_gnl + cons_dim)))
            self.offset_gnl += cons_dim
        elif _field == 'gnl':
            if gnl_type not in ['bu', 'bx', 'g', 'h', 'phi']:
                raise ValueError(f"Invalid gnl_type: {gnl_type}. Expected 'bu', 'bx', 'g', 'h', or 'phi'.")
            indices = list(range(self.offset_gnl, self.offset_gnl + cons_dim))
            if not su:
                self._index_map[f'l{gnl_type}_in_g'][i].extend(indices)
            if not sl:
                self._index_map[f'u{gnl_type}_in_g'][i].extend(indices)
            if gnl_type in ['bu', 'bx']:
                self.offset_gnl += cons_dim
            elif not sl and not su:
                target_key = f"lam_{gnl_type}_in_lam_g"
                self._index_map[target_key][i].extend(list(range(self.offset_gnl, self.offset_gnl + cons_dim)))
                self._index_map['lam_gnl_in_lam_g'][i].extend(list(range(self.offset_gnl, self.offset_gnl + cons_dim)))
                self.offset_gnl += cons_dim
            elif sl:
                self._index_map['lam_gnl_sl_in_lam_g'][i].append(self.offset_gnl)
                self.offset_gnl += 1
            elif su:
                self._index_map['lam_gnl_su_in_lam_g'][i].append(self.offset_gnl)
                self.offset_gnl += 1

    def _get_cost_node(self, i, N_horizon, xtraj_node, utraj_node, p_nlp, sl_node, su_node, ocp: AcadosOcp):
        """
        Helper function to get the cost node for a given stage.
        """
        cost_dict = {}
        dims = ocp.dims
        model = ocp.model
        cost = ocp.cost
        p_index = self._index_map['p_in_p_nlp'][i]
        yref_index = self._index_map['yref_in_p_nlp'][i]
        yref = p_nlp[yref_index]
        if i == 0:
            if cost.cost_type_0 == "NONLINEAR_LS" and not is_empty(ocp.model.cost_y_expr_0):
                y = ocp.model.cost_y_expr_0
                residual_expr = y - yref
            elif cost.cost_type_0 == "LINEAR_LS" and not is_empty(cost.Vx_0) and not is_empty(cost.Vu_0):
                y = cost.Vx_0 @ model.x + cost.Vu_0 @ model.u
                residual_expr = y - yref
            else:
                residual_expr = None
            cost_dict['xtraj_node'] = xtraj_node[0]
            cost_dict['utraj_node'] = utraj_node[0]
            cost_dict['ptraj_node'] = p_nlp[p_index + yref_index]
            cost_dict['sl_node'] = sl_node[0]
            cost_dict['su_node'] = su_node[0]
            cost_dict['cost_expr'] = ocp.get_initial_cost_expression(yref)
            cost_dict['residual_expr'] = residual_expr
            cost_dict['p_for_model'] = ca.vertcat(ocp.model.p, yref)
            cost_dict['ns'] = dims.ns_0
            cost_dict['W_mat'] = cost.W_0
            cost_dict['zl'] = cost.zl_0
            cost_dict['Zl'] = cost.Zl_0
            cost_dict['zu'] = cost.zu_0
            cost_dict['Zu'] = cost.Zu_0
        elif i < N_horizon:
            if cost.cost_type == "NONLINEAR_LS" and not is_empty(ocp.model.cost_y_expr):
                y = ocp.model.cost_y_expr
                residual_expr = y - yref
            elif cost.cost_type == "LINEAR_LS" and not is_empty(cost.Vx) and not is_empty(cost.Vu):
                y = cost.Vx @ model.x + cost.Vu @ model.u
                residual_expr = y - yref
            else:
                residual_expr = None
            cost_dict['xtraj_node'] = xtraj_node[i]
            cost_dict['utraj_node'] = utraj_node[i]
            cost_dict['ptraj_node'] = p_nlp[p_index + yref_index]
            cost_dict['sl_node'] = sl_node[i]
            cost_dict['su_node'] = su_node[i]
            cost_dict['cost_expr'] = ocp.get_path_cost_expression(yref)
            cost_dict['residual_expr'] = residual_expr
            cost_dict['p_for_model'] = ca.vertcat(ocp.model.p, yref)
            cost_dict['ns'] = dims.ns
            cost_dict['W_mat'] = cost.W
            cost_dict['zl'] = cost.zl
            cost_dict['Zl'] = cost.Zl
            cost_dict['zu'] = cost.zu
            cost_dict['Zu'] = cost.Zu
        else:
            if cost.cost_type_e == "NONLINEAR_LS" and not is_empty(ocp.model.cost_y_expr_e):
                y = ocp.model.cost_y_expr_e
                residual_expr = y - yref
            elif cost.cost_type_e == "LINEAR_LS" and not is_empty(cost.Vx_e):
                y = cost.Vx_e @ model.x
                residual_expr = y - yref
            else:
                residual_expr = None
            cost_dict['xtraj_node'] = xtraj_node[-1]
            cost_dict['utraj_node'] = utraj_node[-1]
            cost_dict['ptraj_node'] = p_nlp[p_index + yref_index]
            cost_dict['sl_node'] = sl_node[-1]
            cost_dict['su_node'] = su_node[-1]
            cost_dict['cost_expr'] = ocp.get_terminal_cost_expression(yref)
            cost_dict['residual_expr'] = residual_expr
            cost_dict['p_for_model'] = ca.vertcat(ocp.model.p, yref)
            cost_dict['ns'] = dims.ns_e
            cost_dict['W_mat'] = cost.W_e
            cost_dict['zl'] = cost.zl_e
            cost_dict['Zl'] = cost.Zl_e
            cost_dict['zu'] = cost.zu_e
            cost_dict['Zu'] = cost.Zu_e

        return cost_dict

    def _get_constraint_node(self, i, N_horizon, xtraj_node, utraj_node, ptraj_node, model, constraints, dims):
        """
        Helper function to get the constraint node for a given stage.
        """
        # dict to store constraint function for each node
        cons_dict = {}
        if i == 0 and N_horizon > 0:
            cons_dict['lg'], cons_dict['ug'] = constraints.lg, constraints.ug
            cons_dict['lh'], cons_dict['uh'] = constraints.lh_0, constraints.uh_0
            cons_dict['lphi'], cons_dict['uphi'] = constraints.lphi_0, constraints.uphi_0
            cons_dict['ng'], cons_dict['nh'], cons_dict['nphi'] = dims.ng, dims.nh_0, dims.nphi_0
            cons_dict['idxbx'], cons_dict['lbx'], cons_dict['ubx'] = constraints.idxbx_0, constraints.lbx_0, constraints.ubx_0

            # linear function
            if dims.ng > 0:
                cons_dict['C'] = constraints.C
                cons_dict['D'] = constraints.D
                cons_dict['linear_constr_expr'] = ca.mtimes(cons_dict['C'], xtraj_node[i]) + ca.mtimes(cons_dict['D'], utraj_node[i])
            # nonlinear function
            cons_dict['h_fun'] = ca.Function('h_0_fun', [model.x, model.u, model.p, model.p_global], [model.con_h_expr_0])
            cons_dict['h_i_nlp_expr'] = cons_dict['h_fun'](xtraj_node[i], utraj_node[i], ptraj_node[i][:dims.np], model.p_global)
            # compound nonlinear constraint
            cons_dict['conl_constr_fun'] = None
            if dims.nphi_0 > 0:
                cons_dict['con_phi_expr'], cons_dict['con_r_in_phi'], cons_dict['con_r_expr'] = model.con_phi_expr_0, model.con_r_in_phi_0, model.con_r_expr_0
                conl_expr = ca.substitute(model.con_phi_expr_0, model.con_r_in_phi_0, model.con_r_expr_0)
                cons_dict['conl_constr_fun'] = ca.Function('conl_constr_0_fun', [model.x, model.u, model.p, model.p_global], [conl_expr])

        elif i < N_horizon:
            # populate cons_dict for intermediate stage (mirror initial-stage style)
            cons_dict['lg'], cons_dict['ug'] = constraints.lg, constraints.ug
            cons_dict['lh'], cons_dict['uh'] = constraints.lh, constraints.uh
            cons_dict['lphi'], cons_dict['uphi'] = constraints.lphi, constraints.uphi
            cons_dict['ng'], cons_dict['nh'], cons_dict['nphi'] = dims.ng, dims.nh, dims.nphi
            cons_dict['idxbx'], cons_dict['lbx'], cons_dict['ubx'] = constraints.idxbx, constraints.lbx, constraints.ubx

            # linear function
            if dims.ng > 0:
                cons_dict['C'] = constraints.C
                cons_dict['D'] = constraints.D
                cons_dict['linear_constr_expr'] = ca.mtimes(cons_dict['C'], xtraj_node[i]) + ca.mtimes(cons_dict['D'], utraj_node[i])
            # nonlinear function
            cons_dict['h_fun'] = ca.Function('h_fun', [model.x, model.u, model.p, model.p_global], [model.con_h_expr])
            cons_dict['h_i_nlp_expr'] = cons_dict['h_fun'](xtraj_node[i], utraj_node[i], ptraj_node[i][:dims.np], model.p_global)
            # compound nonlinear constraint
            cons_dict['conl_constr_fun'] = None
            if dims.nphi > 0:
                cons_dict['con_phi_expr'], cons_dict['con_r_in_phi'], cons_dict['con_r_expr'] = model.con_phi_expr, model.con_r_in_phi, model.con_r_expr
                conl_expr = ca.substitute(model.con_phi_expr, model.con_r_in_phi, model.con_r_expr)
                cons_dict['conl_constr_fun'] = ca.Function('conl_constr_fun', [model.x, model.u, model.p, model.p_global], [conl_expr])

        else:
            # populate cons_dict for terminal stage
            cons_dict['lg'], cons_dict['ug'] = constraints.lg_e, constraints.ug_e
            cons_dict['lh'], cons_dict['uh'] = constraints.lh_e, constraints.uh_e
            cons_dict['lphi'], cons_dict['uphi'] = constraints.lphi_e, constraints.uphi_e
            cons_dict['ng'], cons_dict['nh'], cons_dict['nphi'] = dims.ng_e, dims.nh_e, dims.nphi_e
            cons_dict['idxbx'], cons_dict['lbx'], cons_dict['ubx'] = constraints.idxbx_e, constraints.lbx_e, constraints.ubx_e

            # linear function
            if dims.ng_e > 0:
                cons_dict['C'] = constraints.C_e
                cons_dict['linear_constr_expr'] = ca.mtimes(cons_dict['C'], xtraj_node[i])
            # nonlinear function
            cons_dict['h_fun'] = ca.Function('h_e_fun', [model.x, model.p, model.p_global], [model.con_h_expr_e])
            cons_dict['h_i_nlp_expr'] = cons_dict['h_fun'](xtraj_node[i], ptraj_node[i][:dims.np], model.p_global)
            # compound nonlinear constraint
            cons_dict['conl_constr_fun'] = None
            if dims.nphi_e > 0:
                cons_dict['con_phi_expr'], cons_dict['con_r_in_phi'], cons_dict['con_r_expr'] = model.con_phi_expr_e, model.con_r_in_phi_e, model.con_r_expr_e
                conl_expr = ca.substitute(model.con_phi_expr_e, model.con_r_in_phi_e, model.con_r_expr_e)
                cons_dict['conl_constr_fun'] = ca.Function('conl_constr_e_fun', [model.x, model.u, model.p, model.p_global], [conl_expr])

        return cons_dict

    @property
    def nlp(self):
        """
        Dict containing all symbolics needed to create a `casadi.nlpsol` solver, namely entries 'x', 'p', 'g', 'f'.
        """
        return self.__nlp

    @property
    def w0(self):
        """
        Default initial guess for primal variable vector w for given NLP.
        """
        return self.__w0

    @property
    def p_nlp_values(self):
        """
        Default parameter vector p_nlp in the form of [p_0,..., p_N, p_global] for given NLP.
        """
        return self.__p

    @property
    def bounds(self):
        """
        Dict containing all bounds needed to call a `casadi.nlpsol` solver.
        """
        return self.__bounds

    @property
    def index_map(self):
        """
        Dict containing indices corresponding to stage-wise values of the original OCP, specifically:
        - 'x_in_w': indices of x variables within primal variable vector w
        - 'u_in_w': indices of u variables within primal variable vector w
        - 'sl_h_in_w': indices of sl variables within primal variable vector w
        - 'su_h_in_w': indices of su variables within primal variable vector w
        - 'p_in_p_nlp': indices of p parameters within parameter vector p_nlp
        - 'p_global_in_p_nlp': indices of p_global parameters within parameter vector p_nlp
        - 'yref_in_p_nlp': indices of yref parameters within parameter vector p_nlp
        - 'lam_bx_in_lam_w': indices of state bounds multipliers within lam_w
        - 'lam_bu_in_lam_w': indices of input bounds multipliers within lam_w
        - 'soft_bx', 'soft_bu': positions of the softened bounds within bx and bu, these bounds are part of g
        - 'lam_sl_h_in_lam_w': indices of sl bounds multipliers within lam_w
        - 'lam_su_h_in_lam_w': indices of su bounds multipliers within lam_w
        - 'pi_in_lam_g': indices of dynamic constraints within g in casadi formulation
        - 'lam_g_in_lam_g': indices to hard linear g constraints within lam_g in casadi formulation
        - 'lam_h_in_lam_g': indices to hard nonlinear h constraints within lam_g in casadi formulation
        - 'lam_phi_in_lam_g': indices to hard conl phi constraints within lam_g in casadi formulation
        - 'lam_gnl_in_lam_g': combined indices for hard [g, h, phi] constraints within lam_g in casadi formulation
        - 'lam_gnl_sl_in_lam_g': indices to softened lower bounds of [g, h, phi] constraints within lam_g in casadi formulation
        - 'lam_gnl_su_in_lam_g': indices to softened upper bounds of [g, h, phi] constraints within lam_g in casadi formulation
        - 'lg_in_g', 'ug_in_g', and the same for h and phi: indices of the lower and upper bound of each constraint within g
        - 'lbx_in_g', 'ubx_in_g', and the same for bu: indices of the lower and upper bound of each softened bound within g
        """
        return self.__index_map

    @property
    def nlp_hess_l_custom(self):
        """
        CasADi Function that computes the Hessian approximation of the Lagrangian in the format required by `casadi.nlpsol`, i.e. as upper triangular matrix.
        The Hessian is set up to match the Hessian that would be used in acados and depends on the solver options.
        """
        return self.__nlp_hess_l_custom

    @property
    def hess_approx_expr(self):
        """
        CasADi expression corresponding to the Hessian approximation of the Lagrangian.
        Expression corresponding to what is output by the `nlp_hess_l_custom` function.
        """
        return self.__hess_approx_expr

    @property
    def f_discr_fun(self):
        """
        CasADi Function that computes the discrete dynamics of the system.
        """
        return self.__f_discr_fun

    @property
    def x_traj_fun(self):
        """
        Only for single shooting: CasADi Function that maps the NLP variables and parameters (w, p_nlp)
        to the state trajectory [x_0, ..., x_N], stacked as columns. None for multiple shooting.
        """
        return self.__x_traj_fun
