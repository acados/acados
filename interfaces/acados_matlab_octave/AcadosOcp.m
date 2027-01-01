%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.

%

classdef AcadosOcp < handle
    properties
        dims
        cost
        constraints
        solver_options
        model
        parameter_values % initial value of the parameter
        p_global_values % initial value of the parameter
        problem_class
        simulink_opts
        name
        zoro_description
        external_function_files_ocp
        external_function_files_model

        code_gen_options
        % moved to code_gen_options, kept for backward compatibility, remove in future
        code_export_directory
        json_file
    end


    properties (Dependent)
        code_gen_opts % deprecated, remove at some point
    end


    methods
        function value = get.code_gen_opts(obj)
            warning('code_gen_opts is deprecated; use code_gen_options instead.');
            value = obj.code_gen_options;
        end

        function obj = set.code_gen_opts(obj, value)
            warning('code_gen_opts is deprecated; use code_gen_options instead.');
            obj.code_gen_options = value;
        end

        function obj = AcadosOcp()
            obj.dims = AcadosOcpDims();
            obj.cost = AcadosOcpCost();
            obj.constraints = AcadosOcpConstraints();
            obj.solver_options = AcadosOcpOptions();
            obj.model = AcadosModel();
            obj.code_gen_options = AcadosCodeGenOptions();

            obj.parameter_values = [];
            obj.p_global_values = [];
            obj.zoro_description = [];

            obj.problem_class = 'OCP';
            obj.simulink_opts = [];
            obj.name = [];

            obj.json_file = '';
            obj.code_export_directory = '';
        end

        function obj = set.simulink_opts(obj, value)
            if isempty(value)
                obj.simulink_opts = [];
            elseif isa(value, 'AcadosOcpSimulinkOptions')
                obj.simulink_opts = value;
            elseif isstruct(value)
                obj.simulink_opts = AcadosOcpSimulinkOptions.from_struct(value);
            else
                error('simulink_opts must be empty, a struct, or an AcadosOcpSimulinkOptions object.');
            end
        end

        function s = to_struct(self)
            if exist('properties')
                publicProperties = eval('properties(self)');
            else
                publicProperties = fieldnames(self);
            end
            % TODO remove once code_gen_opts is removed
            publicProperties = setdiff(publicProperties, {'code_gen_opts'}, 'stable');
            %
            s = struct();
            for fi = 1:numel(publicProperties)
                s.(publicProperties{fi}) = self.(publicProperties{fi});
            end

            % TODO remove once top-level json_file is deprecated fully.
            if isfield(s, 'json_file')
                s = rmfield(s, 'json_file');
            end
            s = orderfields(s);

            % prepare struct for json dump
            s.parameter_values = reshape(num2cell(self.parameter_values), [1, self.dims.np]);
            s.p_global_values = reshape(num2cell(self.p_global_values), [1, self.dims.np_global]);
            s.model = s.model.to_struct();
            s.dims = orderfields(s.dims.to_struct());
            s.code_gen_options = orderfields(s.code_gen_options.to_struct());
            s.cost = orderfields(s.cost.convert_to_struct_for_json_dump());
            s.constraints = orderfields(s.constraints.convert_to_struct_for_json_dump());
            s.solver_options = orderfields(s.solver_options.convert_to_struct_for_json_dump());
            if ~isempty(self.simulink_opts)
                s.simulink_opts = orderfields(self.simulink_opts.to_struct());
            end

            if ~isempty(self.zoro_description)
                s.zoro_description = orderfields(self.zoro_description.convert_to_struct_for_json_dump());
            end
            s = orderfields(s);
        end

        function make_consistent_cost_initial(self, initial_node_relevant)
            cost = self.cost;
            dims = self.dims;
            model = self.model;
            if self.solver_options.N_horizon == 0
                return
            end
            if strcmp(cost.cost_type_0, 'LINEAR_LS')
                verify_weighting_matrix(cost.W_0, 'W_0');
                ny = size(cost.W_0, 1);

                if size(cost.Vx_0, 1) ~= ny || size(cost.Vu_0, 1) ~= ny
                    error('inconsistent dimension ny_0, regarding W_0, Vx_0, Vu_0.');
                end
                if ny ~= 0 && size(cost.Vx_0, 2) ~= dims.nx
                    error('inconsistent dimension: Vx_0 should have nx columns.');
                end
                if ny ~= 0 && size(cost.Vu_0, 2) ~= dims.nu
                    error('inconsistent dimension: Vu_0 should have nu columns.');
                end
                if isempty(cost.yref_0)
                    if initial_node_relevant && ny > 0
                        warning(['yref_0 not provided.' 10 'Using zeros(ny_0,1) by default.']);
                    end
                    self.cost.yref_0 = zeros(ny,1);
                end
                if size(cost.yref_0, 1) ~= ny
                    error('inconsistent dimension: regarding W_0, yref_0.');
                end
                dims.ny_0 = ny;
            elseif strcmp(cost.cost_type_0, 'NONLINEAR_LS')
                ny = size(cost.W_0, 1);
                verify_weighting_matrix(cost.W_0, 'W_0');
                if isempty(cost.yref_0)
                    if initial_node_relevant && ny > 0
                        warning(['yref_0 not provided.' 10 'Using zeros(ny_0,1) by default.']);
                    end
                    self.cost.yref_0 = zeros(ny,1);
                end
                if (isempty(model.cost_y_expr_0) && ny ~= 0) || length(model.cost_y_expr_0) ~= ny ...
                        || size(cost.yref_0, 1) ~= ny
                    error('inconsistent dimension ny_0, regarding W_0, cost_y_expr_0, yref_0.');
                end
                dims.ny_0 = ny;
            elseif strcmp(cost.cost_type_0, 'CONVEX_OVER_NONLINEAR')
                % MATLAB interface adaptation mirroring python _make_consistent_cost_initial
                % Required model fields: cost_y_expr_0, cost_r_in_psi_expr_0, cost_psi_expr_0
                if isempty(model.cost_y_expr_0)
                    error('cost_y_expr_0 not provided for CONVEX_OVER_NONLINEAR initial cost.');
                end
                % determine ny_0 from cost_y_expr_0 (casadi SX/MX => size); allow numeric vector too
                try
                    ny = length(model.cost_y_expr_0); % works for CasADi MX/SX (returns number of elements)
                catch
                    ny = numel(model.cost_y_expr_0);
                end
                if isempty(model.cost_r_in_psi_expr_0)
                    error('cost_r_in_psi_expr_0 not provided for CONVEX_OVER_NONLINEAR initial cost.');
                end
                if length(model.cost_r_in_psi_expr_0) ~= ny
                    error('inconsistent dimension ny_0: regarding cost_y_expr_0 and cost_r_in_psi_expr_0.');
                end
                if isempty(model.cost_psi_expr_0)
                    error('cost_psi_expr_0 not provided for CONVEX_OVER_NONLINEAR initial cost.');
                end
                if length(model.cost_psi_expr_0) ~= 1
                    error('cost_psi_expr_0 must be scalar-valued.');
                end
                if isempty(cost.yref_0)
                    if initial_node_relevant
                        warning(['yref_0 not provided.' 10 'Using zeros(ny_0,1) by default.']);
                    end
                    self.cost.yref_0 = zeros(ny,1);
                end
                if size(cost.yref_0,1) ~= ny
                    error('inconsistent dimension: regarding yref_0 and cost_y_expr_0, cost_r_in_psi_expr_0.');
                end
                dims.ny_0 = ny;
                % Hessian approximation check (mirror python): allow GAUSS_NEWTON or EXACT with exact_hess_cost == false
                opts = self.solver_options;
                if ~( (strcmp(opts.hessian_approx,'EXACT') && opts.exact_hess_cost == false) || strcmp(opts.hessian_approx,'GAUSS_NEWTON') )
                    error(['With CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:' 10 ...
                        'GAUSS_NEWTON or EXACT with exact_hess_cost == false.']);
                end
            end
        end

        function make_consistent_cost_path(self, path_nodes_relevant)
            cost = self.cost;
            dims = self.dims;
            model = self.model;
            if self.solver_options.N_horizon == 0
                return
            end
            if strcmp(cost.cost_type, 'LINEAR_LS')
                verify_weighting_matrix(cost.W, 'W');
                ny = size(cost.W, 1);

                if size(cost.Vx, 1) ~= ny || size(cost.Vu, 1) ~= ny
                    error('inconsistent dimension ny, regarding W, Vx, Vu.');
                end
                if ny ~= 0 && size(cost.Vx, 2) ~= dims.nx
                    error('inconsistent dimension: Vx should have nx columns.');
                end
                if ny ~= 0 && size(cost.Vu, 2) ~= dims.nu
                    error('inconsistent dimension: Vu should have nu columns.');
                end
                if isempty(cost.yref)
                    if path_nodes_relevant && ny > 0
                        warning(['yref not provided.' 10 'Using zeros(ny,1) by default.']);
                    end
                    self.cost.yref = zeros(ny,1);
                end
                if size(cost.yref, 1) ~= ny
                    error('inconsistent dimension: regarding W, yref.');
                end
                dims.ny = ny;
            elseif strcmp(cost.cost_type, 'NONLINEAR_LS')
                ny = size(cost.W, 1);
                verify_weighting_matrix(cost.W, 'W');
                if isempty(cost.yref)
                    if path_nodes_relevant && ny > 0
                        warning(['yref not provided.' 10 'Using zeros(ny,1) by default.']);
                    end
                    self.cost.yref = zeros(ny,1);
                end
                if (isempty(model.cost_y_expr) && ny ~= 0) || length(model.cost_y_expr) ~= ny ...
                        || size(cost.yref, 1) ~= ny
                    error('inconsistent dimension ny, regarding W, cost_y_expr, yref.');
                end
                dims.ny = ny;
            elseif strcmp(cost.cost_type, 'CONVEX_OVER_NONLINEAR')
                if isempty(model.cost_y_expr)
                    error('cost_y_expr not provided for CONVEX_OVER_NONLINEAR path cost.');
                end
                try
                    ny = length(model.cost_y_expr);
                catch
                    ny = numel(model.cost_y_expr);
                end
                if isempty(model.cost_r_in_psi_expr) || length(model.cost_r_in_psi_expr) ~= ny
                    error('inconsistent dimension ny: regarding cost_y_expr and cost_r_in_psi_expr.');
                end
                if isempty(model.cost_psi_expr) || length(model.cost_psi_expr) ~= 1
                    error('cost_psi_expr not provided or not scalar-valued.');
                end
                if isempty(cost.yref)
                    if path_nodes_relevant
                        warning(['yref not provided.' 10 'Using zeros(ny,1) by default.']);
                    end
                    self.cost.yref = zeros(ny,1);
                end
                if size(cost.yref,1) ~= ny
                    error('inconsistent dimension: regarding yref and cost_y_expr, cost_r_in_psi_expr.');
                end
                dims.ny = ny;
                opts = self.solver_options;
                if ~( (strcmp(opts.hessian_approx,'EXACT') && opts.exact_hess_cost == false) || strcmp(opts.hessian_approx,'GAUSS_NEWTON') )
                    error(['With CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:' 10 ...
                        'GAUSS_NEWTON or EXACT with exact_hess_cost == false.']);
                end
            end
        end

        function make_consistent_cost_terminal(self, terminal_node_relevant)
            cost = self.cost;
            dims = self.dims;
            model = self.model;

            if strcmp(cost.cost_type_e, 'LINEAR_LS')
                verify_weighting_matrix(cost.W_e, 'W_e');
                ny_e = size(cost.W_e, 1);

                if size(cost.Vx_e, 1) ~= ny_e
                    error('inconsistent dimension ny_e, regarding W_e, Vx_e.');
                end
                if ny_e ~= 0 && size(cost.Vx_e, 2) ~= dims.nx
                    error('inconsistent dimension: Vx_e should have nx columns.');
                end
                if isempty(cost.yref_e)
                    if terminal_node_relevant && ny_e > 0
                        warning(['yref_e not provided.' 10 'Using zeros(ny_e,1) by default.']);
                    end
                    self.cost.yref_e = zeros(ny_e,1);
                end
                if size(cost.yref_e, 1) ~= ny_e
                    error('inconsistent dimension: regarding W_e, yref_e.');
                end
                dims.ny_e = ny_e;
            elseif strcmp(cost.cost_type_e, 'NONLINEAR_LS')
                ny_e = size(cost.W_e, 1);
                verify_weighting_matrix(cost.W_e, 'W_e');
                if isempty(cost.yref_e)
                    if terminal_node_relevant && ny_e > 0
                        warning(['yref_e not provided.' 10 'Using zeros(ny_e,1) by default.']);
                    end
                    self.cost.yref_e = zeros(ny_e,1);
                end
                if (isempty(model.cost_y_expr_e) && ny_e ~= 0) || length(model.cost_y_expr_e) ~= ny_e ...
                        || size(cost.yref_e, 1) ~= ny_e
                    error('inconsistent dimension ny_e, regarding W_e, cost_y_expr_e, yref_e.');
                end
                dims.ny_e = ny_e;
            elseif strcmp(cost.cost_type_e, 'CONVEX_OVER_NONLINEAR')
                if isempty(model.cost_y_expr_e)
                    error('cost_y_expr_e not provided for CONVEX_OVER_NONLINEAR terminal cost.');
                end
                try
                    ny_e = length(model.cost_y_expr_e);
                catch
                    ny_e = numel(model.cost_y_expr_e);
                end
                if isempty(model.cost_r_in_psi_expr_e) || length(model.cost_r_in_psi_expr_e) ~= ny_e
                    error('inconsistent dimension ny_e: regarding cost_y_expr_e and cost_r_in_psi_expr_e.');
                end
                if isempty(model.cost_psi_expr_e) || length(model.cost_psi_expr_e) ~= 1
                    error('cost_psi_expr_e not provided or not scalar-valued.');
                end
                if isempty(cost.yref_e)
                    if terminal_node_relevant
                        warning(['yref_e not provided.' 10 'Using zeros(ny_e,1) by default.']);
                    end
                    self.cost.yref_e = zeros(ny_e,1);
                end
                if size(cost.yref_e,1) ~= ny_e
                    error('inconsistent dimension: regarding yref_e and cost_y_expr_e, cost_r_in_psi_expr_e.');
                end
                dims.ny_e = ny_e;
                opts = self.solver_options;
                if ~( (strcmp(opts.hessian_approx,'EXACT') && opts.exact_hess_cost == false) || strcmp(opts.hessian_approx,'GAUSS_NEWTON') )
                    error(['With CONVEX_OVER_NONLINEAR cost type, possible Hessian approximations are:' 10 ...
                        'GAUSS_NEWTON or EXACT with exact_hess_cost == false.']);
                end
            end
        end

        function make_consistent_constraints_initial(self)
            dims = self.dims;
            constraints = self.constraints;
            model = self.model;
            if self.solver_options.N_horizon == 0
                dims.nbxe_0 = 0;
                return
            end

            if ~isempty(constraints.idxbx_0) && ~isempty(constraints.lbx_0) && ~isempty(constraints.ubx_0)
                nbx_0 = length(constraints.lbx_0);
                if nbx_0 ~= length(constraints.ubx_0) || nbx_0 ~= length(constraints.idxbx_0)
                    error('inconsistent dimension nbx_0, regarding idxbx_0, lbx_0, ubx_0.');
                end
                if min(constraints.idxbx_0) < 0 || max(constraints.idxbx_0) > (dims.nx-1)
                    error(['idxbx_0 should contain (zero-based) indices between 0 and ', num2str(dims.nx-1)])
                end
            elseif ~isempty(constraints.idxbx_0) || ~isempty(constraints.lbx_0) || ~isempty(constraints.ubx_0)
                error('setting bounds on x: need idxbx_0, lbx_0, ubx_0, at least one missing.');
            else
                % no initial state constraint
                disp("OCP without constraints on initial state detected.")
                nbx_0 = 0;
            end
            dims.nbx_0 = nbx_0;

            dims.nbxe_0 = length(constraints.idxbxe_0);

            if ~isempty(model.con_h_expr_0) && ...
               ~isempty(constraints.lh_0) && ~isempty(constraints.uh_0)
                nh_0 = length(constraints.lh_0);
                if nh_0 ~= length(constraints.uh_0) || nh_0 ~= length(model.con_h_expr_0)
                    error('inconsistent dimension nh_0, regarding expr_h_0, lh_0, uh_0.');
                end
            elseif ~isempty(model.con_h_expr_0) || ...
                   ~isempty(constraints.lh_0) || ~isempty(constraints.uh_0)
                error('setting external constraint function h: need expr_h_0, lh_0, uh_0 at least one missing.');
            else
                nh_0 = 0;
            end
            dims.nh_0 = nh_0;
        end

        function make_consistent_constraints_path(self)
            dims = self.dims;
            constraints = self.constraints;
            model = self.model;
            if self.solver_options.N_horizon == 0
                return
            end

            if ~isempty(constraints.idxbx) && ~isempty(constraints.lbx) && ~isempty(constraints.ubx)
                nbx = length(constraints.lbx);
                if nbx ~= length(constraints.ubx) || nbx ~= length(constraints.idxbx)
                    error('inconsistent dimension nbx, regarding idxbx, lbx, ubx.');
                end
                if min(constraints.idxbx) < 0 || max(constraints.idxbx) > (dims.nx-1)
                    error(['idxbx should contain (zero-based) indices between 0 and ', num2str(dims.nx-1)])
                end
            elseif ~isempty(constraints.idxbx) || ~isempty(constraints.lbx) || ~isempty(constraints.ubx)
                error('setting bounds on x: need idxbx, lbx, ubx, at least one missing.');
            else
                nbx = 0;
            end
            dims.nbx = nbx;

            if ~isempty(constraints.idxbu) && ~isempty(constraints.lbu) && ~isempty(constraints.ubu)
                nbu = length(constraints.lbu);
                if nbu ~= length(constraints.ubu) || nbu ~= length(constraints.idxbu)
                    error('inconsistent dimension nbu, regarding idxbu, lbu, ubu.');
                end
                if min(constraints.idxbu) < 0 || max(constraints.idxbu) > (dims.nu-1)
                    error(['idxbu should contain (zero-based) indices between 0 and ', num2str(dims.nu-1)])
                end
            elseif ~isempty(constraints.idxbu) || ~isempty(constraints.lbu) || ~isempty(constraints.ubu)
                error('setting bounds on u: need idxbu, lbu, ubu, at least one missing.');
            else
                nbu = 0;
            end
            dims.nbu = nbu;

            if ~isempty(constraints.C) && ~isempty(constraints.D) && ...
               ~isempty(constraints.lg) && ~isempty(constraints.ug)
                ng = length(constraints.lg);
                if ng ~= length(constraints.ug) || ng ~= size(constraints.C, 1) || ng ~= size(constraints.D, 1)
                    error('inconsistent dimension ng, regarding C, D, lg, ug.');
                end
            elseif ~isempty(constraints.C) || ~isempty(constraints.D) || ...
                   ~isempty(constraints.lg) || ~isempty(constraints.ug)
                error('setting general linear constraints: need C, D, lg, ug, at least one missing.');
            else
                ng = 0;
            end
            dims.ng = ng;

            if ~isempty(model.con_h_expr) && ...
               ~isempty(constraints.lh) && ~isempty(constraints.uh)
                nh = length(constraints.lh);
                if nh ~= length(constraints.uh) || nh ~= length(model.con_h_expr)
                    error('inconsistent dimension nh, regarding expr_h, lh, uh.');
                end
            elseif ~isempty(model.con_h_expr) || ...
                   ~isempty(constraints.lh) || ~isempty(constraints.uh)
                error('setting external constraint function h: need expr_h, lh, uh at least one missing.');
            else
                nh = 0;
            end
            dims.nh = nh;
        end

        function make_consistent_constraints_terminal(self)
            dims = self.dims;
            constraints = self.constraints;
            model = self.model;

            if ~isempty(constraints.idxbx_e) && ~isempty(constraints.lbx_e) && ~isempty(constraints.ubx_e)
                nbx_e = length(constraints.lbx_e);
                if nbx_e ~= length(constraints.ubx_e) || nbx_e ~= length(constraints.idxbx_e)
                    error('inconsistent dimension nbx_e, regarding Jbx_e, lbx_e, ubx_e.');
                end
                if min(constraints.idxbx_e) < 0 || max(constraints.idxbx_e) > (dims.nx-1)
                    error(['idxbx_e should contain (zero-based) indices between 0 and ', num2str(dims.nx-1)])
                end
            elseif ~isempty(constraints.idxbx_e) || ~isempty(constraints.lbx_e) || ~isempty(constraints.ubx_e)
                error('setting bounds on x: need Jbx_e, lbx_e, ubx_e, at least one missing.');
            else
                nbx_e = 0;
            end
            dims.nbx_e = nbx_e;

            if ~isempty(constraints.C_e) && ...
               ~isempty(constraints.lg_e) && ~isempty(constraints.ug_e)
                ng_e = length(constraints.lg_e);
                if ng_e ~= length(constraints.ug_e) || ng_e ~= size(constraints.C_e, 1)
                    error('inconsistent dimension ng_e, regarding C_e, lg_e, ug_e.');
                end
            elseif ~isempty(constraints.C_e) || ...
                   ~isempty(constraints.lg_e) || ~isempty(constraints.ug_e)
                error('setting general linear constraints: need C_e, lg_e, ug_e, at least one missing.');
            else
                ng_e = 0;
            end
            dims.ng_e = ng_e;

            if ~isempty(model.con_h_expr_e) && ...
               ~isempty(constraints.lh_e) && ~isempty(constraints.uh_e)
                nh_e = length(constraints.lh_e);
                if nh_e ~= length(constraints.uh_e) || nh_e ~= length(model.con_h_expr_e)
                    error('inconsistent dimension nh_e, regarding expr_h_e, lh_e, uh_e.');
                end
            elseif ~isempty(model.con_h_expr_e) || ...
                   ~isempty(constraints.lh_e) || ~isempty(constraints.uh_e)
                error('setting external constraint function h: need expr_h_e, lh_e, uh_e at least one missing.');
            else
                nh_e = 0;
            end
            dims.nh_e = nh_e;
        end

        function make_consistent_slacks_rev_path(self)
            constraints = self.constraints;
            dims = self.dims;
            opts = self.solver_options;
            cost = self.cost;

            if opts.N_horizon == 0
                return
            end

            % constraints that are not slack bounds
            ni_no_s = dims.nbu + dims.nbx + dims.nh + dims.ng + dims.nphi;

            % sanity checks
            if length(constraints.idxs_rev) ~= ni_no_s
                error(['inconsistent dimension idxs_rev = ', num2str(length(constraints.idxs_rev)), ...
                    '. Should be equal to ni_no_s = ', num2str(ni_no_s), '.']);
            end
            possible_vals = -1:(ni_no_s-1);
            if any(~ismember(constraints.idxs_rev, possible_vals))
                error(['idxs_rev = [', num2str(constraints.idxs_rev(:).'), ...
                    '] contains value not in range -1:', num2str(ni_no_s-1), '.']);
            end

            ns = ns_from_idxs_rev(constraints.idxs_rev);

            % slack bounds
            if isempty(constraints.ls)
                constraints.ls = zeros(ns, 1);
            elseif length(constraints.ls) ~= ns
                error('inconsistent dimension ns, regarding idxs_rev, ls.');
            end
            if isempty(constraints.us)
                constraints.us = zeros(ns, 1);
            elseif length(constraints.us) ~= ns
                error('inconsistent dimension ns, regarding idxs_rev, us.');
            end

            % check cost penalty
            fields = {'Zl', 'Zu', 'zl', 'zu'};
            for i = 1:length(fields)
                field = fields{i};
                dim = size(cost.(field), 1);
                if dim ~= ns
                    error(['Inconsistent size for field ', field, ', with dimension ', num2str(dim), ...
                        ', Detected ns = ', num2str(ns), '.']);
                end
            end

            dims.ns = ns;
        end

        function make_consistent_slacks_path(self)
            constraints = self.constraints;
            dims = self.dims;
            cost = self.cost;
            if self.solver_options.N_horizon == 0
                return
            end

            nbx = dims.nbx;
            nsbx = length(constraints.idxsbx);
            if nsbx > nbx
                error(['inconsistent dimension nsbx = ', num2str(nsbx), '. Is greater than nbx = ', num2str(nbx), '.']);
            end
            if any(constraints.idxsbx >= nbx)
                error(['idxsbx = [', num2str(constraints.idxsbx(:).'), '] contains value >= nbx = ', num2str(nbx), '.']);
            end
            if any(constraints.idxsbx < 0)
                error(['idxsbx = [', num2str(constraints.idxsbx(:).'), '] contains value < 0.']);
            end

            nsbu = length(constraints.idxsbu);
            nbu = dims.nbu;
            if nsbu > nbu
                error(['inconsistent dimension nsbu = ', num2str(nsbu), '. Is greater than nbu = ', num2str(nbu), '.']);
            end
            if any(constraints.idxsbu >= nbu)
                error(['idxsbu = [', num2str(constraints.idxsbu(:).'), '] contains value >= nbu = ', num2str(nbu), '.']);
            end
            if any(constraints.idxsbu < 0)
                error(['idxsbu = [', num2str(constraints.idxsbu(:).'), '] contains value < 0.']);
            end

            nsg = length(constraints.idxsg);
            ng = dims.ng;
            if nsg > ng
                error(['inconsistent dimension nsg = ', num2str(nsg), '. Is greater than ng = ', num2str(ng), '.']);
            end
            if any(constraints.idxsg >= ng)
                error(['idxsg = [', num2str(constraints.idxsg(:).'), '] contains value >= ng = ', num2str(ng), '.']);
            end
            if any(constraints.idxsg < 0)
                error(['idxsg = [', num2str(constraints.idxsg(:).'), '] contains value < 0.']);
            end

            nsh = length(constraints.idxsh);
            nh = dims.nh;
            if nsh > nh
                error(['inconsistent dimension nsh = ', num2str(nsh), '. Is greater than nh = ', num2str(nh), '.']);
            end
            if any(constraints.idxsh >= nh)
                error(['idxsh = [', num2str(constraints.idxsh(:).'), '] contains value >= nh = ', num2str(nh), '.']);
            end
            if any(constraints.idxsh < 0)
                error(['idxsh = [', num2str(constraints.idxsh(:).'), '] contains value < 0.']);
            end

            nsphi = length(constraints.idxsphi);
            nphi = dims.nphi;
            if nsphi > nphi
                error(['inconsistent dimension nsphi = ', num2str(nsphi), '. Is greater than nphi = ', num2str(nphi), '.']);
            end
            if any(constraints.idxsphi >= nphi)
                error(['idxsphi = [', num2str(constraints.idxsphi(:).'), '] contains value >= nphi = ', num2str(nphi), '.']);
            end
            if any(constraints.idxsphi < 0)
                error(['idxsphi = [', num2str(constraints.idxsphi(:).'), '] contains value < 0.']);
            end

            ns = nsbx + nsbu + nsg + nsh + nsphi;
            wrong_field = '';

            if ns == 0
                expected_shape = [0, 0];
            else
                expected_shape = [ns, 1];
            end

            if ~all(size(cost.Zl) == expected_shape)
                wrong_field = 'Zl';
                dim = size(cost.Zl);
            elseif ~all(size(cost.Zu) == expected_shape)
                wrong_field = 'Zu';
                dim = size(cost.Zu);
            elseif ~all(size(cost.zl) == expected_shape)
                wrong_field = 'zl';
                dim = size(cost.zl);
            elseif ~all(size(cost.zu) == expected_shape)
                wrong_field = 'zu';
                dim = size(cost.zu);
            end

            if ~strcmp(wrong_field, '')
                error(['Inconsistent size for field ', wrong_field, ' with dimension ', num2str(dim),...
                      '. Detected ns = ', num2str(ns), ' = nsbx + nsbu + nsg + nsh + nsphi.',...
                      ' With nsbx = ', num2str(nsbx), ', nsbu = ', num2str(nsbu), ' nsg = ', num2str(nsg),...
                      ' nsh = ', num2str(nsh), ', nsphi = ', num2str(nsphi), '.'])
            end

            constraints.lsbu = zeros(nsbu, 1);
            constraints.usbu = zeros(nsbu, 1);
            constraints.lsbx = zeros(nsbx, 1);
            constraints.usbx = zeros(nsbx, 1);
            constraints.lsh = zeros(nsh, 1);
            constraints.ush = zeros(nsh, 1);
            constraints.lsphi = zeros(nsphi, 1);
            constraints.usphi = zeros(nsphi, 1);

            dims.ns = ns;
            dims.nsbx = nsbx;
            dims.nsbu = nsbu;
            dims.nsg = nsg;
            dims.nsh = nsh;
            dims.nsphi = nsphi;
        end

        function make_consistent_slacks_rev_initial(self)
            constraints = self.constraints;
            dims = self.dims;
            opts = self.solver_options;
            cost = self.cost;
            if opts.N_horizon == 0
                return
            end

            % constraints that are not slack bounds
            ni_no_s = dims.nbu + dims.nbx_0 + dims.nh_0 + dims.ng + dims.nphi_0;

            % sanity checks
            if length(constraints.idxs_rev_0) ~= ni_no_s
                error(['inconsistent dimension idxs_rev_0 = ', num2str(length(constraints.idxs_rev_0)), ...
                    '. Should be equal to ni_no_s = ', num2str(ni_no_s), '.']);
            end
            possible_vals = -1:(ni_no_s-1);
            if any(~ismember(constraints.idxs_rev_0, possible_vals))
                error(['idxs_rev_0 = [', num2str(constraints.idxs_rev_0(:).'), ...
                    '] contains value not in range -1:', num2str(ni_no_s-1), '.']);
            end

            ns_0 = ns_from_idxs_rev(constraints.idxs_rev_0);

            % slack bounds
            if isempty(constraints.ls_0)
                constraints.ls_0 = zeros(ns_0, 1);
            elseif length(constraints.ls_0) ~= ns_0
                error('inconsistent dimension ns_0, regarding idxs_rev_0, ls_0.');
            end
            if isempty(constraints.us_0)
                constraints.us_0 = zeros(ns_0, 1);
            elseif length(constraints.us_0) ~= ns_0
                error('inconsistent dimension ns_0, regarding idxs_rev_0, us_0.');
            end

            % check cost penalty
            fields = {'Zl_0', 'Zu_0', 'zl_0', 'zu_0'};
            for i = 1:length(fields)
                field = fields{i};
                dim = size(cost.(field), 1);
                if dim ~= ns_0
                    error(['Inconsistent size for field ', field, ', with dimension ', num2str(dim), ...
                        ', Detected ns_0 = ', num2str(ns_0), '.']);
                end
            end

            dims.ns_0 = ns_0;
        end

        function make_consistent_slacks_initial(self)
            constraints = self.constraints;
            dims = self.dims;
            cost = self.cost;
            nsbu = dims.nsbu;
            nsg = dims.nsg;
            if self.solver_options.N_horizon == 0
                return
            end

            nh_0 = dims.nh_0;
            nsh_0 = length(constraints.idxsh_0);
            if nsh_0 > nh_0
                error(['inconsistent dimension nsh_0 = ', num2str(nsh_0), '. Is greater than nh_0 = ', num2str(nh_0), '.']);
            end
            if any(constraints.idxsh_0 >= nh_0)
                error(['idxsh_0 = [', num2str(constraints.idxsh_0(:).'), '] contains value >= nh_0 = ', num2str(nh_0), '.']);
            end
            if any(constraints.idxsh_0 < 0)
                error(['idxsh_0 = [', num2str(constraints.idxsh_0(:).'), '] contains value < 0.']);
            end

            nphi_0 = dims.nphi_0;
            nsphi_0 = length(constraints.idxsphi_0);
            if nsphi_0 > nphi_0
                error(['inconsistent dimension nsphi_0 = ', num2str(nsphi_0), '. Is greater than nphi_0 = ', num2str(nphi_0), '.']);
            end
            if any(constraints.idxsphi_0 >= nphi_0)
                error(['idxsphi_0 = [', num2str(constraints.idxsphi_0(:).'), '] contains value >= nphi_0 = ', num2str(nphi_0), '.']);
            end
            if any(constraints.idxsphi_0 < 0)
                error(['idxsphi_0 = [', num2str(constraints.idxsphi_0(:).'), '] contains value < 0.']);
            end

            ns_0 = nsbu + nsg + nsh_0 + nsphi_0;
            wrong_field = '';
            if ns_0 == 0
                expected_shape = [0, 0];
            else
                expected_shape = [ns_0, 1];
            end

            if ~all(size(cost.Zl_0) == expected_shape)
                wrong_field = 'Zl_0';
                dim = size(cost.Zl_0);
            elseif ~all(size(cost.Zu_0) == expected_shape)
                wrong_field = 'Zu_0';
                dim = size(cost.Zu_0);
            elseif ~all(size(cost.zl_0) == expected_shape)
                wrong_field = 'zl_0';
                dim = size(cost.zl_0);
            elseif ~all(size(cost.zu_0) == expected_shape)
                wrong_field = 'zu_0';
                dim = size(cost.zu_0);
            end

            if ~strcmp(wrong_field, '')
                error(['Inconsistent size for field ', wrong_field, ' with dimension ', num2str(dim),...
                        '. Detected ns_0 = ', num2str(ns_0), ' = nsbu + nsg + nsh_0 + nsphi_0.',...
                        ' With nsg = ', num2str(nsg), ' nsh_0 = ', num2str(nsh_0), ', nsphi_0 = ', num2str(nsphi_0), '.'])
            end

            constraints.lsh_0 = zeros(nsh_0, 1);
            constraints.ush_0 = zeros(nsh_0, 1);
            constraints.lsphi_0 = zeros(nsphi_0, 1);
            constraints.usphi_0 = zeros(nsphi_0, 1);

            dims.ns_0 = ns_0;
            dims.nsh_0 = nsh_0;
            dims.nsphi_0 = nsphi_0;
        end

        function make_consistent_slacks_rev_terminal(self)
            constraints = self.constraints;
            dims = self.dims;
            cost = self.cost;

            % constraints that are not slack bounds
            ni_no_s = dims.nbx_e + dims.nh_e + dims.ng_e + dims.nphi_e;

            % sanity checks
            if length(constraints.idxs_rev_e) ~= ni_no_s
                error(['inconsistent dimension idxs_rev_e = ', num2str(length(constraints.idxs_rev_e)), ...
                    '. Should be equal to ni_no_s = ', num2str(ni_no_s), '.']);
            end
            possible_vals = -1:(ni_no_s-1);
            if any(~ismember(constraints.idxs_rev_e, possible_vals))
                error(['idxs_rev_e = [', num2str(constraints.idxs_rev_e(:).'), ...
                    '] contains value not in range -1:', num2str(ni_no_s-1), '.']);
            end

            ns_e = ns_from_idxs_rev(constraints.idxs_rev_e);

            % slack bounds
            if isempty(constraints.ls_e)
                constraints.ls_e = zeros(ns_e, 1);
            elseif length(constraints.ls_e) ~= ns_e
                error('inconsistent dimension ns_e, regarding idxs_rev_e, ls_e.');
            end
            if isempty(constraints.us_e)
                constraints.us_e = zeros(ns_e, 1);
            elseif length(constraints.us_e) ~= ns_e
                error('inconsistent dimension ns_e, regarding idxs_rev_e, us_e.');
            end

            % check cost penalty
            fields = {'Zl_e', 'Zu_e', 'zl_e', 'zu_e'};
            for i = 1:length(fields)
                field = fields{i};
                dim = size(cost.(field), 1);
                if dim ~= ns_e
                    error(['Inconsistent size for field ', field, ', with dimension ', num2str(dim), ...
                        ', Detected ns_e = ', num2str(ns_e), '.']);
                end
            end

            dims.ns_e = ns_e;
        end


        function make_consistent_slacks_terminal(self)
            constraints = self.constraints;
            dims = self.dims;
            cost = self.cost;

            nbx_e = dims.nbx_e;
            nsbx_e = length(constraints.idxsbx_e);
            if nsbx_e > nbx_e
                error(['inconsistent dimension nsbx_e = ', num2str(nsbx_e), '. Is greater than nbx_e = ', num2str(nbx_e), '.']);
            end
            if any(constraints.idxsbx_e >= nbx_e)
                error(['idxsbx_e = [', num2str(constraints.idxsbx_e(:).'), '] contains value >= nbx_e = ', num2str(nbx_e), '.']);
            end
            if any(constraints.idxsbx_e < 0)
                error(['idxsbx_e = [', num2str(constraints.idxsbx_e(:).'), '] contains value < 0.']);
            end

            ng_e = dims.ng_e;
            nsg_e = length(constraints.idxsg_e);
            if nsg_e > ng_e
                error(['inconsistent dimension nsg_e = ', num2str(nsg_e), '. Is greater than ng_e = ', num2str(ng_e), '.']);
            end
            if any(constraints.idxsg_e >= ng_e)
                error(['idxsg_e = [', num2str(constraints.idxsg_e(:).'), '] contains value >= ng_e = ', num2str(ng_e), '.']);
            end
            if any(constraints.idxsg_e < 0)
                error(['idxsg_e = [', num2str(constraints.idxsg_e(:).'), '] contains value < 0.']);
            end

            nh_e = dims.nh_e;
            nsh_e = length(constraints.idxsh_e);
            if nsh_e > nh_e
                error(['inconsistent dimension nsh_e = ', num2str(nsh_e), '. Is greater than nh_e = ', num2str(nh_e), '.']);
            end
            if any(constraints.idxsh_e >= nh_e)
                error(['idxsh_e = [', num2str(constraints.idxsh_e(:).'), '] contains value >= nh_e = ', num2str(nh_e), '.']);
            end
            if any(constraints.idxsh_e < 0)
                error(['idxsh_e = [', num2str(constraints.idxsh_e(:).'), '] contains value < 0.']);
            end


            nphi_e = dims.nphi_e;
            nsphi_e = length(constraints.idxsphi_e);
            if nsphi_e > nphi_e
                error(['inconsistent dimension nsphi_e = ', num2str(nsphi_e), '. Is greater than nphi_e = ', num2str(nphi_e), '.']);
            end
            if any(constraints.idxsphi_e >= nphi_e)
                error(['idxsphi_e = [', num2str(constraints.idxsphi_e(:).'), '] contains value >= nphi_e = ', num2str(nphi_e), '.']);
            end
            if any(constraints.idxsphi_e < 0)
                error(['idxsphi_e = [', num2str(constraints.idxsphi_e(:).'), '] contains value < 0.']);
            end


            ns_e = nsbx_e + nsg_e + nsh_e + nsphi_e;
            wrong_field = '';
            if ns_e == 0
                expected_shape = [0, 0];
            else
                expected_shape = [ns_e, 1];
            end

            if ~all(size(cost.Zl_e) == expected_shape)
                wrong_field = 'Zl_e';
                dim = size(cost.Zl_e);
            elseif ~all(size(cost.Zu_e) == expected_shape)
                wrong_field = 'Zu_e';
                dim = size(cost.Zu_e);
            elseif ~all(size(cost.zl_e) == expected_shape)
                wrong_field = 'zl_e';
                dim = size(cost.zl_e);
            elseif ~all(size(cost.zu_e) == expected_shape)
                wrong_field = 'zu_e';
                dim = size(cost.zu_e);
            end

            if ~strcmp(wrong_field, '')
                error(['Inconsistent size for field ', wrong_field, ' with dimension ', num2str(dim),...
                        '. Detected ns_e = ', num2str(ns_e), ' = nsbx_e + nsg_e + nsh_e + nsphi_e.',...
                        ' With nsbx_e = ', num2str(nsbx_e), ' nsg_e = ', num2str(nsg_e),...
                        ' nsh_e = ', num2str(nsh_e), ', nsphi_e = ', num2str(nsphi_e), '.'])
            end


            constraints.lsbx_e = zeros(nsbx_e, 1);
            constraints.usbx_e = zeros(nsbx_e, 1);
            constraints.lsh_e = zeros(nsh_e, 1);
            constraints.ush_e = zeros(nsh_e, 1);
            constraints.lsphi_e = zeros(nsphi_e, 1);
            constraints.usphi_e = zeros(nsphi_e, 1);

            dims.ns_e = ns_e;
            dims.nsbx_e = nsbx_e;
            dims.nsg_e = nsg_e;
            dims.nsh_e = nsh_e;
            dims.nsphi_e = nsphi_e;

        end

        function make_consistent_discretization(self)
            dims = self.dims;
            opts = self.solver_options;

            if opts.N_horizon == 0
                opts.shooting_nodes = zeros(1, 1);
                opts.time_steps = ones(1, 1);
                return
            end

            if length(opts.tf) ~= 1 || opts.tf < 0
                error('time horizon tf should be a nonnegative number');
            end
            if ~isempty(opts.time_steps)
                if opts.N_horizon ~= length(opts.time_steps)
                    error('inconsistent dimension N regarding time steps.');
                end
                sum_time_steps = sum(opts.time_steps);
                if abs((sum_time_steps - opts.tf) / opts.tf) > 1e-14
                    error(['time steps are not consistent with time horizon tf, ', ...
                        'got tf = ' num2str(opts.tf) '; sum(time_steps) = ' num2str(sum_time_steps) '.']);
                end
            elseif ~isempty(opts.shooting_nodes)
                if opts.N_horizon + 1 ~= length(opts.shooting_nodes)
                    error('inconsistent dimension N regarding shooting nodes.');
                end
                for i=1:opts.N_horizon
                    opts.time_steps(i) = opts.shooting_nodes(i+1) - opts.shooting_nodes(i);
                end
                sum_time_steps = sum(opts.time_steps);
                if abs((sum_time_steps - opts.tf) / opts.tf) > 1e-14
                    warning('shooting nodes are not consistent with time horizon tf, rescaling automatically');
                    opts.time_steps = opts.time_steps * opts.tf / sum_time_steps;
                end
            else
                opts.time_steps = opts.tf/opts.N_horizon * ones(opts.N_horizon,1);
            end
            % add consistent shooting_nodes e.g. for plotting;
            if isempty(opts.shooting_nodes)
                opts.shooting_nodes = zeros(opts.N_horizon+1, 1);
                for i = 1:opts.N_horizon
                    opts.shooting_nodes(i+1) = sum(opts.time_steps(1:i));
                end
            end
            if any(opts.time_steps < 0)
                error(['ocp discretization: time_steps between shooting nodes must all be > 0', ...
                    ' got: ' num2str(opts.time_steps)])
            end
        end

        function make_consistent_simulation(self)
            opts = self.solver_options;
            if opts.N_horizon == 0
                return
            end

            % set integrator time automatically
            opts.Tsim = opts.time_steps(1);

            if self.code_gen_options.sens_forw_p && ~any(strcmp(opts.integrator_type, {'ERK', 'IRK'}))
                error('Option sens_forw_p=true is currently only supported for integrator_type = ERK and IRK.');
            end

            % integrator: num_stages
            if ~isempty(opts.sim_method_num_stages)
                if (strcmp(opts.integrator_type, "ERK"))
                    if (any(opts.sim_method_num_stages < 1) || any(opts.sim_method_num_stages > 4))
                        error(['ERK: num_stages = ', num2str(opts.sim_method_num_stages) ' not available. Only number of stages = {1,2,3,4} implemented!']);
                    end
                end
                if (strcmp(opts.integrator_type, "IRK")) && (strcmp(opts.collocation_type, "SDIRK"))
                    for ns = opts.sim_method_num_stages
                        if ~ismember(ns, [1,2,3,5,9,11])
                            error(['SDIRK: num_stages = ', num2str(opts.sim_method_num_stages) ' not available. Only number of stages = {1,2,3,5,9,11} implemented!']);
                        end
                    end
                end
                if (strcmp(opts.integrator_type, "IRK")) && (strcmp(opts.collocation_type, "DIRK"))
                    for ns = opts.sim_method_num_stages
                        if ~ismember(ns, [6, 10])
                            error(['DIRK: num_stages = ', num2str(opts.sim_method_num_stages) ' not available. Only number of stages = {6,10} implemented!']);
                        end
                    end
                end
            end

            % options sanity checks
            if length(opts.sim_method_num_steps) == 1
                opts.sim_method_num_steps = opts.sim_method_num_steps * ones(1, opts.N_horizon);
            elseif length(opts.sim_method_num_steps) ~= opts.N_horizon
                error('sim_method_num_steps must be a scalar or a vector of length N');
            end
            if length(opts.sim_method_num_stages) == 1
                opts.sim_method_num_stages = opts.sim_method_num_stages * ones(1, opts.N_horizon);
            elseif length(opts.sim_method_num_stages) ~= opts.N_horizon
                error('sim_method_num_stages must be a scalar or a vector of length N');
            end
            if length(opts.sim_method_jac_reuse) == 1
                opts.sim_method_jac_reuse = opts.sim_method_jac_reuse * ones(1, opts.N_horizon);
            elseif length(opts.sim_method_jac_reuse) ~= opts.N_horizon
                error('sim_method_jac_reuse must be a scalar or a vector of length N');
            end
            if length(opts.sim_method_exploit_singly_implicit) == 1
                opts.sim_method_exploit_singly_implicit = opts.sim_method_exploit_singly_implicit * ones(1, opts.N_horizon);
            elseif length(opts.sim_method_exploit_singly_implicit) ~= opts.N_horizon
                error('sim_method_exploit_singly_implicit must be a scalar or a vector of length N');
            end

            % check dynamics expression for the specified integrator type
            switch opts.integrator_type
                case 'ERK'
                    assert(~isempty(self.model.f_expl_expr), 'For the ERK integrator, AcadosModel.f_expl_expr should be provided.')
                case 'ERK_WITH_COST'
                    assert(~isempty(self.model.f_expl_expr_with_cost), ['For the ', opts.integrator_type, ' integrator, AcadosModel.f_expl_expr_with_cost should be provided.'])
                case {'IRK', 'LIFTED_IRK', 'GNSF'}
                    assert(~isempty(self.model.f_impl_expr), ['For the ', opts.integrator_type, ' integrator, AcadosModel.f_impl_expr should be provided.'])
                case 'DISCRETE'
                    assert(~isempty(self.model.disc_dyn_expr), 'For the DISCRETE integrator, AcadosModel.disc_dyn_expr should be provided.')
                otherwise
                    error('Integrator type not recognized.')
            end

        end

        function make_consistent(self, mocp_info)
            % mocp_info: struct with info about multi-phase OCP
            if nargin < 2
                mocp_info = [];
            end
            self.model.make_consistent(self.dims);
            self.model.ensure_semi_explicit_if_needed(self.solver_options.integrator_type, ...
                self.solver_options.collocation_type, self.dims.nx);

            % problem formulation
            model = self.model;
            dims = self.dims;
            cost = self.cost;
            constraints = self.constraints;
            opts = self.solver_options;

            self.detect_cost_and_constraints(mocp_info);

            if isempty(opts.N_horizon) && isempty(dims.N)
                error('N_horizon not provided.');
            elseif isempty(opts.N_horizon) && ~isempty(dims.N)
                opts.N_horizon = dims.N;
                disp(['field AcadosOcpDims.N has been migrated to AcadosOcpOptions.N_horizon.',...
                      ' setting AcadosOcpOptions.N_horizon = N.',...
                      ' For future comppatibility, please use AcadosOcpOptions.N_horizon directly.']);
            elseif ~isempty(opts.N_horizon) && ~isempty(dims.N) && opts.N_horizon ~= dims.N
                error(['Inconsistent dimension N, regarding N = ', num2str(dims.N),...
                       ', N_horizon = ', num2str(opts.N_horizon), '.']);
            else
                dims.N = opts.N_horizon;
            end

            % check if nx != nx_next
            if dims.nx ~= dims.nx_next && ...
                ( (isempty(mocp_info) && opts.N_horizon > 1) || (~isempty(mocp_info) && mocp_info.N_list(mocp_info.phase_idx+1) > 1) )
                error(['nx_next = ', num2str(dims.nx_next), ' must be equal to nx = ', num2str(dims.nx), ' if more than one shooting interval is used.']);
            end

            % detect GNSF structure
            if strcmp(opts.integrator_type, 'GNSF') && opts.N_horizon > 0
                if model.gnsf_model.dims.nx1 + model.gnsf_model.dims.nx2 ~= dims.nx
                    % TODO: properly interface those.
                    gnsf_transcription_opts = struct();
                    detect_gnsf_structure(model, dims, gnsf_transcription_opts);
                else
                    warning('No GNSF model detected, assuming all required fields are set.')
                end
            end

            % sanity checks on options, which are done in setters in Python
            qp_solvers = {'PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_QPOASES', 'FULL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_QPDUNES', 'PARTIAL_CONDENSING_OSQP', 'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_DAQP'};
            if ~ismember(opts.qp_solver, qp_solvers)
                error(['Invalid qp_solver: ', opts.qp_solver, '. Available options are: ', strjoin(qp_solvers, ', ')]);
            end

            regularize_methods = {'NO_REGULARIZE', 'MIRROR', 'PROJECT', 'PROJECT_REDUC_HESS', 'CONVEXIFY', 'GERSHGORIN_LEVENBERG_MARQUARDT'};
            if ~ismember(opts.regularize_method, regularize_methods)
                error(['Invalid regularize_method: ', opts.regularize_method, '. Available options are: ', strjoin(regularize_methods, ', ')]);
            end
            hpipm_modes = {'BALANCE', 'SPEED_ABS', 'SPEED', 'ROBUST'};
            if ~ismember(opts.hpipm_mode, hpipm_modes)
                error(['Invalid hpipm_mode: ', opts.hpipm_mode, '. Available options are: ', strjoin(hpipm_modes, ', ')]);
            end
            if ~isscalar(opts.qp_solver_itref_corr_max) || opts.qp_solver_itref_corr_max < -1 || fix(opts.qp_solver_itref_corr_max) ~= opts.qp_solver_itref_corr_max
                error('qp_solver_itref_corr_max must be -1 or a nonnegative integer.');
            end
            if ~isscalar(opts.qp_solver_lq_fact) || ~ismember(opts.qp_solver_lq_fact, [-1, 0, 1, 2])
                error('qp_solver_lq_fact must be one of -1, 0, 1, or 2.');
            end
            INTEGRATOR_TYPES = {'ERK', 'ERK_WITH_COST', 'IRK', 'GNSF', 'DISCRETE', 'LIFTED_IRK'};
            if ~ismember(opts.integrator_type, INTEGRATOR_TYPES)
                error(['Invalid integrator_type: ', opts.integrator_type, '. Available options are: ', strjoin(INTEGRATOR_TYPES, ', ')]);
            end

            COLLOCATION_TYPES = {'GAUSS_RADAU_IIA', 'GAUSS_LEGENDRE', 'EXPLICIT_RUNGE_KUTTA', 'SDIRK', 'DIRK'};
            if ~ismember(opts.collocation_type, COLLOCATION_TYPES)
                error(['Invalid collocation_type: ', opts.collocation_type, '. Available options are: ', strjoin(COLLOCATION_TYPES, ', ')]);
            end

            COST_DISCRETIZATION_TYPES = {'EULER', 'INTEGRATOR'};
            if ~ismember(opts.cost_discretization, COST_DISCRETIZATION_TYPES)
                error(['Invalid cost_discretization: ', opts.cost_discretization, '. Available options are: ', strjoin(COST_DISCRETIZATION_TYPES, ', ')]);
            end

            search_direction_modes = {'NOMINAL_QP', 'BYRD_OMOJOKUN', 'FEASIBILITY_QP'};
            if ~ismember(opts.search_direction_mode, search_direction_modes)
                error(['Invalid search_direction_mode: ', opts.search_direction_mode, '. Available options are: ', strjoin(search_direction_modes, ', ')]);
            end

            qpscaling_scale_constraints_types = {'INF_NORM', 'NO_CONSTRAINT_SCALING'};
            if ~ismember(opts.qpscaling_scale_constraints, qpscaling_scale_constraints_types)
                error(['Invalid qpscaling_scale_constraints: ', opts.qpscaling_scale_constraints, '. Available options are: ', strjoin(qpscaling_scale_constraints_types, ', ')]);
            end

            qpscaling_scale_objective_types = {'OBJECTIVE_GERSHGORIN', 'NO_OBJECTIVE_SCALING'};
            if ~ismember(opts.qpscaling_scale_objective, qpscaling_scale_objective_types)
                error(['Invalid qpscaling_scale_objective: ', opts.qpscaling_scale_objective, '. Available options are: ', strjoin(qpscaling_scale_objective_types, ', ')]);
            end

            nlp_qp_tol_strategy_types = {'ADAPTIVE_CURRENT_RES_JOINT', 'ADAPTIVE_QPSCALING', 'FIXED_QP_TOL'};
            if ~ismember(opts.nlp_qp_tol_strategy, nlp_qp_tol_strategy_types)
                error(['Invalid nlp_qp_tol_strategy: ', opts.nlp_qp_tol_strategy, '. Available options are: ', strjoin(nlp_qp_tol_strategy_types, ', ')]);
            end

            % checks on values
            if opts.nlp_qp_tol_reduction_factor < 0.0 || opts.nlp_qp_tol_reduction_factor > 1.0
                error(['nlp_qp_tol_reduction_factor must be in [0, 1], got: ', num2str(opts.nlp_qp_tol_reduction_factor)]);
            end

            if opts.nlp_qp_tol_safety_factor < 0.0 || opts.nlp_qp_tol_safety_factor > 1.0
                error(['nlp_qp_tol_safety_factor must be in [0, 1], got: ', num2str(opts.nlp_qp_tol_safety_factor)]);
            end

            if strcmp(opts.nlp_qp_tol_strategy, "ADAPTIVE_QPSCALING")
                if strcmp(opts.qpscaling_scale_constraints, "NO_CONSTRAINT_SCALING") && strcmp(opts.qpscaling_scale_objective, "NO_OBJECTIVE_SCALING")
                    error('ADAPTIVE_QPSCALING only makes sense if QP scaling is used.');
                end
            end

            % RTI checks
            if strcmp(opts.nlp_solver_type, 'SQP_RTI')
                if ~strcmp(opts.nlp_qp_tol_strategy, 'FIXED_QP_TOL')
                    error('SQP_RTI only supports FIXED_QP_TOL nlp_qp_tol_strategy.');
                end
            end

            % parameters
            if isempty(self.parameter_values)
                if dims.np > 0
                    warning(['self.parameter_values are not set.', ...
                            10 'Using zeros(np,1) by default.' 10 'You can update them later using set().']);
                end
                self.parameter_values = zeros(self.dims.np,1);
            elseif length(self.parameter_values) ~= self.dims.np
                error(['parameter_values has the wrong shape. Expected: ' num2str(self.dims.np)])
            end


            % parameters
            if isempty(self.p_global_values)
                if dims.np_global > 0
                    warning(['self.p_global_values are not set.', ...
                            10 'Using zeros(np_global,1) by default.' 10 'You can update them later using set().']);
                end
                self.p_global_values = zeros(self.dims.np_global,1);
            elseif length(self.p_global_values) ~= self.dims.np_global
                error(['p_global_values has the wrong shape. Expected: ' num2str(self.dims.np_global)])
            end

            %% cost
            if isempty(mocp_info)
                terminal_node_relevant = 1;
                if opts.N_horizon > 0
                    initial_node_relevant = 1;
                else
                    initial_node_relevant = 0;
                end
                if opts.N_horizon > 1
                    path_nodes_relevant = 1;
                else
                    path_nodes_relevant = 0;
                end
            else
                % MOCP
                if mocp_info.phase_idx == 0
                    initial_node_relevant = 1;
                else
                    initial_node_relevant = 0;
                end
                if mocp_info.phase_idx == mocp_info.phase_idx == mocp_info.n_phases - 1
                    terminal_node_relevant = 1;
                else
                    terminal_node_relevant = 0;
                end
                if mocp_info.N_list(mocp_info.phase_idx+1) > 1
                    path_nodes_relevant = 1;
                else
                    path_nodes_relevant = 0;
                end
            end

            self.make_consistent_cost_initial(initial_node_relevant);
            self.make_consistent_cost_path(path_nodes_relevant);
            self.make_consistent_cost_terminal(terminal_node_relevant);

            % GN check
            gn_warning_0 = (opts.N_horizon > 0 && strcmp(cost.cost_type_0, 'EXTERNAL') && strcmp(opts.hessian_approx, 'GAUSS_NEWTON') && opts.ext_cost_num_hess == 0 && isempty(model.cost_expr_ext_cost_custom_hess_0));
            gn_warning_path = (opts.N_horizon > 0 && strcmp(cost.cost_type, 'EXTERNAL') && strcmp(opts.hessian_approx, 'GAUSS_NEWTON') && opts.ext_cost_num_hess == 0 && isempty(model.cost_expr_ext_cost_custom_hess));
            gn_warning_terminal = (strcmp(cost.cost_type_e, 'EXTERNAL') && strcmp(opts.hessian_approx, 'GAUSS_NEWTON') && opts.ext_cost_num_hess == 0 && isempty(model.cost_expr_ext_cost_custom_hess_e));
            if any([gn_warning_0, gn_warning_path, gn_warning_terminal])
                external_cost_types = {};
                if gn_warning_0
                    external_cost_types{end+1} = 'cost_type_0';
                end
                if gn_warning_path
                    external_cost_types{end+1} = 'cost_type';
                end
                if gn_warning_terminal
                    external_cost_types{end+1} = 'cost_type_e';
                end
                fprintf(['\nWARNING: Gauss-Newton Hessian approximation with EXTERNAL cost type not well defined!\n' ...
                    'got cost_type EXTERNAL for %s, hessian_approx: ''GAUSS_NEWTON''.\n' ...
                    'With this setting, acados will proceed computing the exact Hessian for the cost term and no Hessian contribution from constraints and dynamics.\n' ...
                    'If the external cost is a linear least squares cost, this coincides with the Gauss-Newton Hessian.\n' ...
                    'Note: There is also the option to use the external cost module with a numerical Hessian approximation (see `ext_cost_num_hess`).\n' ...
                    'OR the option to provide a symbolic custom Hessian approximation (see `cost_expr_ext_cost_custom_hess`).\n\n'], ...
                    strjoin(external_cost_types, ', '));
            end

            % cost integration
            if strcmp(opts.cost_discretization, "INTEGRATOR") && opts.N_horizon > 0
                self.make_consistent_cost_integration();
            end


            %% constraints
            % qpdunes
            if ~isempty(strfind(opts.qp_solver, 'QPDUNES'))
                constraints.idxbxe_0 = [];
                dims.nbxe_0 = 0;
            end
            if isempty(mocp_info) || mocp_info.phase_idx == 0
                self.make_consistent_constraints_initial();
            end
            self.make_consistent_constraints_path();
            if isempty(mocp_info) || mocp_info.phase_idx == mocp_info.n_phases - 1
                self.make_consistent_constraints_terminal();
            end

            % if idxs_rev formulation is used at initial or path, no idxs* should be defined
            if ~isempty(constraints.idxs_rev_0) || ~isempty(constraints.idxs_rev)
                idxs_names = {'idxsbx', 'idxsbu', 'idxsg', 'idxsh_0', 'idxsh', 'idxsphi_0', 'idxsphi'};
                for i = 1:length(idxs_names)
                    idxs_name = idxs_names{i};
                    idxs_val = constraints.(idxs_name);
                    if ~isempty(idxs_val)
                        error(['Mixing idxs_rev and idxs_* formulations for initial and intermediate nodes is not supported. Found non empty idxs_rev or idxs_rev_0 and non empty ', idxs_name]);
                    end
                end
            end

            % Check idxs_rev formulation compatibility
            if any([~isempty(constraints.idxs_rev_0), ~isempty(constraints.idxs_rev), ~isempty(constraints.idxs_rev_e)])
                if isempty(strfind(opts.qp_solver, 'HPIPM'))
                    error(['idxs_rev formulation is only supported with HPIPM QP solvers yet, got ', opts.qp_solver, '.']);
                end
                if strcmp(opts.nlp_solver_type, 'SQP_WITH_FEASIBLE_QP')
                    error('idxs_rev formulation is not compatible with SQP_WITH_FEASIBLE_QP yet.');
                end
            end

            %% slack dimensions
            if isempty(constraints.idxs_rev)
                self.make_consistent_slacks_path();
            else
                self.make_consistent_slacks_rev_path();
            end

            if isempty(constraints.idxs_rev_0)
                self.make_consistent_slacks_initial();
            else
                self.make_consistent_slacks_rev_initial();
            end

            if isempty(constraints.idxs_rev_e)
                self.make_consistent_slacks_terminal();
            else
                self.make_consistent_slacks_rev_terminal();
            end

            % check for ACADOS_INFTY
            if ~ismember(opts.qp_solver, {'PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_OSQP', 'PARTIAL_CONDENSING_CLARABEL', 'FULL_CONDENSING_QPOASES', 'PARTIAL_CONDENSING_DAQP'})
                ACADOS_INFTY = get_acados_infty();
                % loop over all bound vectors
                if opts.N_horizon > 0
                    fields = {'lbx_e', 'ubx_e', 'lg_e', 'ug_e', 'lh_e', 'uh_e', 'lphi_e', 'uphi_e'};
                else
                    fields = {'lbx_0', 'ubx_0', 'lbx', 'ubx', 'lbx_e', 'ubx_e', 'lg', 'ug', 'lg_e', 'ug_e', 'lh', 'uh', 'lh_e', 'uh_e', 'lbu', 'ubu', 'lphi', 'uphi', 'lphi_e', 'uphi_e'};
                end
                for i = 1:length(fields)
                    field = fields{i};
                    bound = constraints.(field);
                    if any(bound >= ACADOS_INFTY) || any(bound <= -ACADOS_INFTY)
                        error(['Field ', field, ' contains values outside the interval (-ACADOS_INFTY, ACADOS_INFTY) with ACADOS_INFTY = ', num2str(ACADOS_INFTY, '%.2e'), '. One-sided constraints are not supported by the chosen QP solver ', opts.qp_solver, '.']);
                    end
                end
            end

            self.make_consistent_discretization();

            % cost_scaling
            if isempty(opts.cost_scaling)
                opts.cost_scaling = [opts.time_steps(:); 1.0];
            elseif length(opts.cost_scaling) ~= opts.N_horizon+1
                error(['cost_scaling must have length N+1 = ', num2str(N+1)]);
            end

            self.make_consistent_simulation();

            if strcmp(opts.qp_solver, "PARTIAL_CONDENSING_HPMPC") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_QPDUNES") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_OOQP")
                if self.dims.ns > 0 || self.dims.ns_e > 0
                    error(['selected QP solver ', opts.qp_solver, ' does not support soft constraints (yet).'])
                end
            end

            if ~(strcmp(opts.qp_solver, "FULL_CONDENSING_HPIPM") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_HPIPM") || ...
                strcmp(opts.qp_solver, "FULL_CONDENSING_DAQP") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_OSQP") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_CLARABEL") || ...
                strcmp(opts.qp_solver, "FULL_CONDENSING_QPOASES") || ...
                strcmp(opts.qp_solver, "PARTIAL_CONDENSING_DAQP"))
                disp(['NOTE: The selected QP solver ', opts.qp_solver, ' does not support one-sided constraints yet.']);
            end

            % fixed hessian
            if opts.fixed_hess
                if opts.hessian_approx == 'EXACT'
                    error('fixed_hess and hessian_approx = EXACT are incompatible')
                end
                if ~strcmp(cost.cost_type_0, "LINEAR_LS") && opts.N_horizon > 0
                    error('fixed_hess requires LINEAR_LS cost_type_0')
                end
                if ~strcmp(cost.cost_type, "LINEAR_LS") && opts.N_horizon > 0
                    error('fixed_hess requires LINEAR_LS cost_type')
                end
                if ~strcmp(cost.cost_type_e, "LINEAR_LS")
                    error('fixed_hess requires LINEAR_LS cost_type_e')
                end
            end

            % TODO: add checks for solution sensitivities when brining them to MATLAB

            if strcmp(opts.regularize_method, 'PROJECT_REDUC_HESS')
                if opts.qp_solver_ric_alg ~= 0
                    opts.qp_solver_ric_alg = 0;
                    warning('For regularize_method PROJECT_REDUC_HESS, qp_solver_ric_alg should be 0, option was changed automatically.');
                end
                if opts.qp_solver_cond_ric_alg ~= 0
                    opts.qp_solver_cond_ric_alg = 0;
                    warning('For regularize_method PROJECT_REDUC_HESS, qp_solver_cond_ric_alg should be 0, option was changed automatically.');
                end
            end

            if opts.with_simplex_feas_detect && ~strcmp(opts.qp_solver, "FULL_CONDENSING_HPIPM")
                error("with_simplex_feas_detect is only supported for FULL_CONDENSING_HPIPM.")
            end

            % check if qp_solver_cond_N is set
            if isempty(opts.qp_solver_cond_N)
                opts.qp_solver_cond_N = opts.N_horizon;
            end
            if opts.qp_solver_cond_N > opts.N_horizon
                error('qp_solver_cond_N > N_horizon is not supported.');
            end

            if ~isempty(opts.qp_solver_cond_block_size)
                if sum(opts.qp_solver_cond_block_size) ~= opts.N_horizon
                    error(['sum(qp_solver_cond_block_size) =', num2str(sum(opts.qp_solver_cond_block_size)), ' != N = {opts.N_horizon}.']);
                end
                if length(opts.qp_solver_cond_block_size) ~= opts.qp_solver_cond_N+1
                    error('qp_solver_cond_block_size should have length qp_solver_cond_N+1.');
                end
            end

            if strcmp(opts.nlp_solver_type, "DDP")
                if opts.N_horizon == 0
                    error('DDP solver only supported for N_horizon > 0.');
                end
                if ~strcmp(opts.qp_solver, "PARTIAL_CONDENSING_HPIPM") || (opts.qp_solver_cond_N ~= opts.N_horizon)
                    error('DDP solver only supported for PARTIAL_CONDENSING_HPIPM with qp_solver_cond_N == N_horizon.');
                end
                if any([dims.nbu, dims.nbx, dims.ng, dims.nh, dims.nphi])
                    error('DDP only supports initial state constraints, got path constraints.')
                end
                if any([dims.ng_e, dims.nphi_e, dims.nh_e])
                    error('DDP only supports initial state constraints, got terminal constraints.')
                end
            end

            if ~ismember(opts.qp_solver_t0_init, [0, 1, 2, 3])
                error('qp_solver_t0_init must be one of [0, 1, 2, 3].');
            end

            if opts.tau_min > 0 && isempty(strfind(opts.qp_solver, 'HPIPM'))
                error('tau_min > 0 is only compatible with HPIPM.');
            end

            if opts.N_horizon == 0
                cost_types_to_check = [strcmp(cost.cost_type_e, {'LINEAR_LS', 'NONLINEAR_LS'})];
            else
                cost_types_to_check = [strcmp(cost.cost_type, {'LINEAR_LS', 'NONLINEAR_LS'}) ...
                                            strcmp(cost.cost_type_0, {'LINEAR_LS', 'NONLINEAR_LS'}) ...
                                            strcmp(cost.cost_type_e, {'LINEAR_LS', 'NONLINEAR_LS'})];
            end
            if (opts.as_rti_level == 1 || opts.as_rti_level == 2) && any(cost_types_to_check)
                error('as_rti_level in [1, 2] not supported for LINEAR_LS and NONLINEAR_LS cost type.');
            end

            if ~strcmp(opts.qpscaling_scale_constraints, "NO_CONSTRAINT_SCALING") || ~strcmp(opts.qpscaling_scale_objective, "NO_OBJECTIVE_SCALING")
                if strcmp(opts.nlp_solver_type, "SQP_RTI")
                    error('qpscaling_scale_constraints and qpscaling_scale_objective not supported for SQP_RTI solver.');
                end
            end

            % nlp_solver_warm_start_qp_from_nlp
            if opts.nlp_solver_warm_start_qp_from_nlp
                if ~strcmp(opts.qp_solver, 'PARTIAL_CONDENSING_HPIPM') || (opts.qp_solver_cond_N ~= opts.N_horizon)
                    error('nlp_solver_warm_start_qp_from_nlp only supported for PARTIAL_CONDENSING_HPIPM with qp_solver_cond_N == N_horizon.');
                end
                if ~strcmp(opts.nlp_solver_type, 'SQP')
                    error('nlp_solver_warm_start_qp_from_nlp only supported for nlp_solver_type SQP.');
                end
                if ~strcmp(opts.qpscaling_scale_constraints, 'NO_CONSTRAINT_SCALING') || ~strcmp(opts.qpscaling_scale_objective, 'NO_OBJECTIVE_SCALING')
                    error('nlp_solver_warm_start_qp_from_nlp not supported with QP scaling.');
                end
                if strcmp(opts.regularize_method, 'CONVEXIFY')
                    % CONVEXIFY restores the Hessian in the QP after a solve, so the fallback cold solve would use a different QP.
                    error('nlp_solver_warm_start_qp_from_nlp not supported with regularize_method CONVEXIFY.');
                end
                if ~ismember(opts.nlp_solver_warm_start_qp_shift_type, {'ROW_SCALED', 'UNIFORM'})
                    error('Invalid nlp_solver_warm_start_qp_shift_type. Available options are: ROW_SCALED, UNIFORM.');
                end
                if opts.nlp_solver_warm_start_qp_lam_t_min <= 0
                    error('nlp_solver_warm_start_qp_lam_t_min must be positive.');
                end
            end

            % QP solver defaults
            active_set = ~isempty(strfind(opts.qp_solver, 'DAQP')) || ~isempty(strfind(opts.qp_solver, 'QPOASES'));
            first_order = strcmp(opts.qp_solver, 'PARTIAL_CONDENSING_OSQP');
            if isempty(opts.qp_solver_iter_max)
                if active_set || first_order
                    opts.qp_solver_iter_max = 2000;
                else
                    opts.qp_solver_iter_max = 50;
                end
            end
            if isempty(opts.qp_solver_warm_start)
                opts.qp_solver_warm_start = double(active_set);
            end

            % Set default parameters for globalization
            ddp_with_merit_or_funnel = strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH') || (strcmp(opts.globalization, 'MERIT_BACKTRACKING') && strcmp(opts.nlp_solver_type, 'DDP'));

            if isempty(opts.globalization_alpha_min)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_alpha_min = 1e-17;
                else
                    opts.globalization_alpha_min = 0.05;
                end
            end

            if isempty(opts.globalization_eps_sufficient_descent)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_eps_sufficient_descent = 1e-6;
                else
                    opts.globalization_eps_sufficient_descent = 1e-4;
                end
            end

            if isempty(opts.eval_residual_at_max_iter)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.eval_residual_at_max_iter = true;
                else
                    opts.eval_residual_at_max_iter = false;
                end
            end

            if isempty(opts.globalization_full_step_dual)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_full_step_dual = 1;
                else
                    opts.globalization_full_step_dual = 0;
                end
            end

            % sanity check for Funnel globalization and SQP
            if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH') && ~strcmp(opts.nlp_solver_type, 'SQP')
                error('FUNNEL_L1PEN_LINESEARCH only supports SQP.');
            end

            % termination
            if isempty(opts.nlp_solver_tol_min_step_norm)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.nlp_solver_tol_min_step_norm = 1e-12;
                else
                    opts.nlp_solver_tol_min_step_norm = 0.0;
                end
            end

            %% Deprecated / migrated options
            if ~isempty(opts.nlp_solver_step_length)
                warning('nlp_solver_step_length is deprecated, use globalization_fixed_step_length instead.');
                if opts.globalization_fixed_step_length ~= 1.0
                    error('nlp_solver_step_length and globalization_fixed_step_length are both set, please use only globalization_fixed_step_length.');
                end
                opts.globalization_fixed_step_length = opts.nlp_solver_step_length;
            end

            if opts.globalization_fixed_step_length < 0.0 || opts.globalization_fixed_step_length > 1.0
                error('globalization_fixed_step_length must be in [0, 1].');
            end

            % Set default parameters for globalization
            if isempty(opts.globalization_alpha_min)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_alpha_min = 1e-17;
                else
                    opts.globalization_alpha_min = 0.05;
                end
            end

            if isempty(opts.globalization_eps_sufficient_descent)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_eps_sufficient_descent = 1e-6;
                else
                    opts.globalization_eps_sufficient_descent = 1e-4;
                end
            end

            if isempty(opts.globalization_full_step_dual)
                % if strcmp(opts.globalization, 'FUNNEL_L1PEN_LINESEARCH')
                if ddp_with_merit_or_funnel
                    opts.globalization_full_step_dual = 1;
                else
                    opts.globalization_full_step_dual = 0;
                end
            end

            if isa(self.zoro_description, 'ZoroDescription')
                if opts.N_horizon == 0
                    error('ZORO only supported for N_horizon > 0.');
                end
                self.zoro_description.make_consistent(self.dims, self.code_gen_options);
            end

            % oscillation detection
            if opts.with_oscillation_detection && strcmp(opts.nlp_solver_type, "SQP_RTI")
                error('with_oscillation_detection is not supported for SQP_RTI, only for SQP, SQP_WITH_FEASIBLE_QP and DDP.');
            end

            % force full step
            if opts.force_full_step && (strcmp(opts.nlp_solver_type, "DDP") || strcmp(opts.nlp_solver_type, "SQP_RTI"))
                error(['force_full_step is not supported for ', opts.nlp_solver_type, ' solver, only for SQP and SQP_WITH_FEASIBLE_QP.']);
            end

            % Anderson acceleration
            if opts.with_anderson_acceleration
                if strcmp(opts.nlp_solver_type, "DDP")
                    error('Anderson acceleration not supported for DDP solver.');
                end
                if ~strcmp(opts.globalization, "FIXED_STEP")
                    error('Anderson acceleration only supported for FIXED_STEP globalization for now.');
                end
            end
            if length(opts.anderson_activation_threshold) ~= 1
                error('anderson_activation_threshold must be a scalar.');
            end

            % check terminal stage
            fields = {'cost_expr_ext_cost_e', 'cost_expr_ext_cost_custom_hess_e', ...
                      'cost_y_expr_e', 'cost_psi_expr_e', 'cost_conl_custom_outer_hess_e', ...
                      'con_h_expr_e', 'con_phi_expr_e', 'con_r_expr_e'};
            for i = 1:length(fields)
                field = fields{i};
                val = model.(field);
                if ~isempty(val) && (depends_on(val, model.u) || depends_on(val, model.z))
                    error([field ' can not depend on u or z.'])
                end
            end
            % Simulink
            if ~isempty(self.simulink_opts)
                self.simulink_opts.make_consistent(self.solver_options, 'OCP');
            end

            % code generation options
            % migrate deprecated top-level fields into code_gen_options (backward compatibility)
            deprecated_fields = {'json_file', 'code_export_directory'};

            for i = 1:length(deprecated_fields)
                fld = deprecated_fields{i};

                old_val = self.(fld);
                new_val = self.code_gen_options.(fld);

                if ~isempty(old_val)
                    warning(['AcadosOcp.', fld, ' is deprecated, please use AcadosOcp.code_gen_options.', fld, '.']);
                    if ~isempty(new_val)
                        warning(['Both AcadosOcp.', fld, ' and AcadosOcp.code_gen_options.', fld, ' are set, using AcadosOcp.code_gen_options.', fld, '.']);
                    else
                        self.code_gen_options.(fld) = old_val;
                    end
                end
            end

            if isempty(self.name)
                self.name = strcat('ocp_', self.model.name, '_', self.get_id());
            end

            if length(self.name) - 25 > namelengthmax
                error('The OCP name %s exceeds the maximum namelength. Choose a shorter name.', self.name)
            end

            code_gen_options_defaults = AcadosCodeGenOptions();
            deprecated_fields_solver_opts = {...
                'ext_fun_compile_flags', ...
                'ext_fun_expand_dyn', ...
                'ext_fun_expand_cost', ...
                'ext_fun_expand_constr', ...
                'ext_fun_expand_precompute', ...
                'model_external_shared_lib_dir', ...
                'model_external_shared_lib_name', ...
                'with_value_sens_wrt_params', ...
                'sens_forw_p'};

            for i = 1:length(deprecated_fields_solver_opts)
                fld = deprecated_fields_solver_opts{i};

                old_val = self.solver_options.(fld);
                new_val = self.code_gen_options.(fld);
                default_val = code_gen_options_defaults.(fld);

                if ~(isempty(old_val) && isempty(default_val))
                    non_default_old_val = ~isequal(old_val, default_val);
                    non_default_new_val = ~isequal(new_val, default_val);
                    if non_default_old_val && non_default_new_val
                        warning(['Both AcadosOcpOptions.', fld, ' and AcadosOcp.code_gen_options.', fld, ' are set, using AcadosOcp.code_gen_options.', fld, '.']);
                    elseif non_default_old_val
                        self.code_gen_options.(fld) = old_val;
                    end
                end
            end
            self.code_gen_options.generate_hess = strcmp(self.solver_options.hessian_approx, 'EXACT');
            self.code_gen_options.make_consistent(self.name);
        end

        function reformulate_with_erk_with_cost(self)
            model = self.model;
            cost = self.cost;

            if ~isequal(model.cost_expr_ext_cost, model.cost_expr_ext_cost_0)
                error(['Cost integration with ERK_WITH_COST requires the initial cost to coincide with the path cost: ', ...
                    'model.cost_expr_ext_cost_0 must equal model.cost_expr_ext_cost.']);
            end

            % reformulate with cost_dynamics
            model.f_expl_expr_with_cost = [model.f_expl_expr; model.cost_expr_ext_cost];
            % remove EXTERNAL cost formulation and reformulate with LLS
            model.cost_expr_ext_cost = [];
            model.cost_expr_ext_cost_0 = [];
            cost.cost_type = 'LINEAR_LS';
            cost.Vu = zeros(0, 0);
            cost.Vx = zeros(0, 0);
            cost.W = zeros(0, 0);
            cost.yref = zeros(0, 1);

            cost.cost_type_0 = 'LINEAR_LS';
            cost.Vu_0 = zeros(0, 0);
            cost.Vx_0 = zeros(0, 0);
            cost.W_0 = zeros(0, 0);
            cost.yref_0 = zeros(0, 1);
        end

        function make_consistent_cost_integration(self)
            opts = self.solver_options;
            cost = self.cost;

            if strcmp(opts.integrator_type, 'IRK')
                if ~(strcmp(cost.cost_type, 'NONLINEAR_LS') || strcmp(cost.cost_type, 'CONVEX_OVER_NONLINEAR'))
                    error(['cost_discretization == INTEGRATOR with IRK only works with cost in ', ...
                        '["NONLINEAR_LS", "CONVEX_OVER_NONLINEAR"] costs, got cost_type ', cost.cost_type, '.']);
                end
                if ~(strcmp(cost.cost_type_0, 'NONLINEAR_LS') || strcmp(cost.cost_type_0, 'CONVEX_OVER_NONLINEAR'))
                    error(['cost_discretization == INTEGRATOR with IRK only works with cost in ', ...
                        '["NONLINEAR_LS", "CONVEX_OVER_NONLINEAR"] costs, got cost_type_0 ', cost.cost_type_0, '.']);
                end
                if ismember(opts.collocation_type, {"SDIRK", "DIRK", "ESDIRK"})
                    error('cost_discretization == INTEGRATOR with IRK only works with GAUSS_RADAU_IIA or GAUSS_LEGENDRE RK families.')
                end
            elseif strcmp(opts.integrator_type, 'ERK')
                if ~strcmp(cost.cost_type, 'EXTERNAL') || ~strcmp(cost.cost_type_0, 'EXTERNAL')
                    error(['cost_discretization INTEGRATOR with ERK only works with EXTERNAL cost, got cost_type_0 ', ...
                        cost.cost_type_0, ', cost_type ', cost.cost_type, '.']);
                end
                fprintf('Cost integration for ERK with EXTERNAL cost is implemented via integrator_type `ERK_WITH_COST`, reformulating automatically.\n');
                self.solver_options.integrator_type = 'ERK_WITH_COST';
                self.reformulate_with_erk_with_cost();
            elseif strcmp(opts.integrator_type, 'ERK_WITH_COST')
                % already formulated, as done in reformulate_with_erk_with_cost
                if ~strcmp(cost.cost_type_0, 'LINEAR_LS') || ~strcmp(cost.cost_type, 'LINEAR_LS')
                    error(['integrator_type ERK_WITH_COST requires cost_type_0 and cost_type to be LINEAR_LS with ny = 0, ', ...
                        'got cost_type_0 ', cost.cost_type_0, ', cost_type ', cost.cost_type, '.']);
                end
                if ~isempty(cost.yref_0) || ~isempty(cost.yref)
                    error('integrator_type ERK_WITH_COST requires cost_type_0 and cost_type to be LINEAR_LS with ny = 0, got non-empty yref or yref_0.');
                end
                if ~strcmp(opts.hessian_approx, 'EXACT')
                    error('integrator_type ERK_WITH_COST only works with hessian_approx == ''EXACT''');
                end
            else
                error(['integrator_type ', opts.integrator_type, ' does not support cost_discretization == INTEGRATOR.']);
            end

            if strcmp(opts.nlp_solver_type, 'SQP_WITH_FEASIBLE_QP')
                error('cost_discretization == INTEGRATOR is not compatible with SQP_WITH_FEASIBLE_QP yet.');
            end
        end

        function [] = detect_cost_and_constraints(self, mocp_info)
            % detect cost type
            N = self.solver_options.N_horizon;
            if N == 0
                if strcmp(self.cost.cost_type_e, 'AUTO')
                    detect_cost_type(self.model, self.cost, self.dims, 'terminal');
                end
                if strcmp(self.constraints.constr_type_e, 'AUTO')
                    detect_constraint_structure(self.model, self.constraints, 'terminal');
                end
                return
            end

            stage_types = {'initial', 'path', 'terminal'};
            cost_types = {self.cost.cost_type_0, self.cost.cost_type, self.cost.cost_type_e};

            for n=1:3
                if strcmp(cost_types{n}, 'AUTO')
                    detect_cost_type(self.model, self.cost, self.dims, stage_types{n});
                end
            end

            % if initial is empty, copy path cost
            if isempty(cost_types{1})
                if isempty(mocp_info) || mocp_info.phase_idx == 0
                    warning("cost_type_0 not set, using path cost");
                end
                self.cost.cost_type_0 = self.cost.cost_type;
                self.cost.Vx_0 = self.cost.Vx;
                self.cost.Vu_0 = self.cost.Vu;
                self.cost.Vz_0 = self.cost.Vz;
                self.model.cost_y_expr_0 = self.model.cost_y_expr;
                self.cost.cost_ext_fun_type_0 = self.cost.cost_ext_fun_type;
                self.model.cost_expr_ext_cost_0 = self.model.cost_expr_ext_cost;
                self.model.cost_expr_ext_cost_custom_hess_0 = self.model.cost_expr_ext_cost_custom_hess;
                self.cost.cost_source_ext_cost_0 = self.cost.cost_source_ext_cost;
                self.cost.cost_function_ext_cost_0 = self.cost.cost_function_ext_cost;
                self.cost.W_0 = self.cost.W;
                self.cost.yref_0 = self.cost.yref;
                self.model.cost_psi_expr_0 = self.model.cost_psi_expr;
                self.model.cost_r_in_psi_expr_0 = self.model.cost_r_in_psi_expr;
            end

            % detect constraint structure
            constraint_types = {self.constraints.constr_type_0, self.constraints.constr_type, self.constraints.constr_type_e};
            for n=1:3
                if strcmp(constraint_types{n}, 'AUTO')
                    detect_constraint_structure(self.model, self.constraints, stage_types{n});
                end
            end
        end

        function id = get_id(self)
            % Returns a hash of the OCP object to be used as a unique identifier.

            fields_used_for_hash = { ...
                'dims', ...
                'cost', ...
                'constraints', ...
                'model', ...
                'solver_options', ...
                'zoro_description', ...
                'simulink_opts' ...
            };

            hashes = struct();

            for i = 1:numel(fields_used_for_hash)
                field = fields_used_for_hash{i};
                val = self.(field);
                if ~ isempty(val)
                    hashes.(field) = hash_struct(val.to_struct());
                end
            end

            hash = hash_struct(hashes);

            id = hash(1:8);
        end

        function context = generate_external_functions(ocp, context)

            %% generate C code for CasADi functions / copy external functions
            if nargin < 2
                % options for CasADi code generation
                context = GenerateContext(ocp.model.p_global, ocp.name, ocp.code_gen_options);
            end
            context = setup_code_generation_context(ocp, context, false, false);
            context.finalize();
            ocp.external_function_files_model = context.get_external_function_file_list(false);
            ocp.external_function_files_ocp = context.get_external_function_file_list(true);
            ocp.dims.n_global_data = context.get_n_global_data();
        end

        function context = setup_code_generation_context(ocp, context, ignore_initial, ignore_terminal)
            code_gen_options = context.opts;
            constraints = ocp.constraints;
            cost = ocp.cost;
            dims = ocp.dims;

            setup_code_generation_context_dynamics(ocp, context);

            if ocp.solver_options.N_horizon == 0
                stage_type_indices = [3];
            else
                if ignore_initial && ignore_terminal
                    stage_type_indices = [2];
                elseif ignore_terminal
                    stage_type_indices = [1, 2];
                elseif ignore_initial
                    stage_type_indices = [2, 3];
                else
                    stage_type_indices = [1, 2, 3];
                end
            end

            stage_types = {'initial', 'path', 'terminal'};

            % cost
            cost_types = {cost.cost_type_0, cost.cost_type, cost.cost_type_e};
            cost_ext_fun_types = {cost.cost_ext_fun_type_0, cost.cost_ext_fun_type, cost.cost_ext_fun_type_e};
            cost_dir = fullfile(code_gen_options.code_export_directory, [ocp.model.name '_cost']);

            for n = 1:length(stage_type_indices)

                i = stage_type_indices(n);
                if strcmp(cost_ext_fun_types{i}, 'generic')
                    if strcmp(cost_types{i}, 'EXTERNAL')
                        setup_generic_cost(context, cost, cost_dir, stage_types{i})
                    else
                        error('Unknown cost_type for cost_ext_fun_types generic: got %s', cost_types{i});
                    end

                else
                    check_casadi_version();
                    switch cost_types{i}
                        case 'LINEAR_LS'
                            continue
                        case 'NONLINEAR_LS'
                            generate_c_code_nonlinear_least_squares(context, ocp.model, cost_dir, stage_types{i});

                        case 'CONVEX_OVER_NONLINEAR'
                            generate_c_code_conl_cost(context, ocp.model, cost_dir, stage_types{i});

                        case 'EXTERNAL'
                            generate_c_code_ext_cost(context, ocp.model, cost_dir, stage_types{i});
                        otherwise
                            error('Unknown value for cost_ext_fun_types %s', cost_ext_fun_types{i});
                    end
                end
            end

            % constraints
            constraints_types = {constraints.constr_type_0, constraints.constr_type, constraints.constr_type_e};
            constraints_dims = {dims.nh_0, dims.nh, dims.nh_e};
            constraints_dir = fullfile(code_gen_options.code_export_directory, [ocp.model.name '_constraints']);

            for n = 1:length(stage_type_indices)
                i = stage_type_indices(n);
                if strcmp(constraints_types{i}, 'BGH') && constraints_dims{i} > 0
                    generate_c_code_nonlinear_constr(context, ocp.model, constraints_dir, stage_types{i});
                end
            end
        end

        function setup_code_generation_context_dynamics(ocp, context)
            code_gen_options = context.opts;
            solver_opts = ocp.solver_options;
            if solver_opts.N_horizon == 0
                return
            end

            model_dir = fullfile(code_gen_options.code_export_directory, [ocp.model.name '_model']);

            if strcmp(ocp.model.dyn_ext_fun_type, 'generic')
                check_dir_and_create(model_dir);
                copyfile(fullfile(pwd, ocp.model.dyn_generic_source), model_dir);
                context.add_external_function_file(ocp.model.dyn_generic_source, model_dir);
            elseif strcmp(ocp.model.dyn_ext_fun_type, 'casadi')
                check_casadi_version();
                switch solver_opts.integrator_type
                    case 'ERK'
                        generate_c_code_explicit_ode(context, ocp.model, model_dir);
                    case 'ERK_WITH_COST'
                        generate_c_code_explicit_ode_with_cost_state(context, ocp.model, model_dir);
                    case 'IRK'
                        generate_c_code_implicit_ode(context, ocp.model, model_dir);
                    case 'LIFTED_IRK'
                        if ~(isempty(ocp.model.t) || length(ocp.model.t) == 0)
                            error('NOT LIFTED_IRK with time-varying dynamics not implemented yet.')
                        end
                        generate_c_code_implicit_ode(context, ocp.model, model_dir);
                    case 'GNSF'
                        generate_c_code_gnsf(context, ocp.model, model_dir);
                    case 'DISCRETE'
                        generate_c_code_discrete_dynamics(context, ocp.model, model_dir);
                    otherwise
                        error('Unknown integrator type.')
                end
            else
                error('Unknown dyn_ext_fun_type.')
            end
        end

        function render_templates(self)

            %% render templates
            json_fullfile = self.code_gen_options.json_file;
            main_dir = pwd;
            chdir(self.code_gen_options.code_export_directory);

            template_list = self.get_template_list();
            for i = 1:length(template_list)
                in_file = template_list{i}{1};
                out_file = template_list{i}{2};
                if length(template_list{i}) == 3
                    out_dir = template_list{i}{3};
                    if ~(exist(out_dir, 'dir'))
                        mkdir(out_dir);
                    end
                    out_file = fullfile(out_dir, out_file);
                end
                render_file( in_file, out_file, json_fullfile )
            end

            fprintf('Successfully rendered acados templates!\n');


            % Custom templates
            acados_folder = getenv('ACADOS_INSTALL_DIR');
            custom_template_glob = fullfile(acados_folder, 'interfaces', 'acados_template', 'acados_template', 'custom_update_templates', '*');

            template_list = self.solver_options.custom_templates;
            for i = 1:length(self.solver_options.custom_templates)
                in_file = template_list{i}{1};
                out_file = template_list{i}{2};
                if length(template_list{i}) == 3
                    out_dir = template_list{i}{3};
                    if ~(exist(out_dir, 'dir'))
                        mkdir(out_dir);
                    end
                    out_file = fullfile(out_dir, out_file);
                end
                render_file( in_file, out_file, json_fullfile, custom_template_glob )
            end

            cd(main_dir)
        end


        function template_list = get_template_list(self)
            % returns a cell of cells in the form:
            % (input_filename, output_filname)
            % or
            % (input_filename, output_filname, output_directory)
            template_list = {};
            template_list{end+1} = {'main.in.c', ['main_', self.name, '.c']};
            template_list{end+1} = {'acados_solver.in.h', ['acados_solver_', self.name, '.h']};
            template_list{end+1} = {'acados_solver.in.c', ['acados_solver_', self.name, '.c']};
            template_list{end+1} = {'CMakeLists.in.txt', ['CMakeLists.txt']};
            template_list{end+1} = {'Makefile.in', ['Makefile']};

            % integrator
            if ~strcmp(self.solver_options.integrator_type, 'DISCRETE') && ~strcmp(self.solver_options.integrator_type, 'ERK_WITH_COST')
                template_list{end+1} = {'acados_sim_solver.in.c', ['acados_sim_solver_', self.name, '.c']};
                template_list{end+1} = {'acados_sim_solver.in.h', ['acados_sim_solver_', self.name, '.h']};
                template_list{end+1} = {'main_sim.in.c', ['main_sim_', self.name, '.c']};
            end
            % MEX files
            matlab_template_path = 'matlab_templates';
            template_list{end+1} = {fullfile(matlab_template_path, 'mex_solver.in.m'), [self.name, '_mex_solver.m']};
            template_list{end+1} = {fullfile(matlab_template_path, 'make_mex.in.m'), ['make_mex_', self.name, '.m']};
            template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_create.in.c'), ['acados_mex_create_', self.name, '.c']};
            template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_free.in.c'), ['acados_mex_free_', self.name, '.c']};
            template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_solve.in.c'), ['acados_mex_solve_', self.name, '.c']};
            template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_set.in.c'), ['acados_mex_set_', self.name, '.c']};

            if ~isempty(self.solver_options.custom_update_filename)
                template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_custom_update.in.c'), ['acados_mex_custom_update_', self.name, '.c']};
                if ~isempty(self.zoro_description)
                    template_list{end+1} = {fullfile(matlab_template_path, 'acados_mex_get_zoRO_Pk.in.c'), ['acados_mex_get_zoRO_Pk_', self.name, '.c']};
                end
            end

            % append headers
            template_list = [template_list, self.get_external_function_header_templates()];

            if self.dims.n_global_data > 0
                template_list{end+1} = {'p_global_precompute_fun.in.h',  [self.name, '_p_global_precompute_fun.h']};
            end

            % Simulink
            if ~isempty(self.simulink_opts)
                template_list{end+1} = {fullfile(matlab_template_path, 'acados_solver_sfun.in.c'), ['acados_solver_sfunction_', self.name, '.c']};
                template_list{end+1} = {fullfile(matlab_template_path, 'make_sfun.in.m'), ['make_sfun.m']};
                if ~strcmp(self.solver_options.integrator_type, 'DISCRETE')
                    template_list{end+1} = {fullfile(matlab_template_path, 'acados_sim_solver_sfun.in.c'), ['acados_sim_solver_sfunction_', self.name, '.c']};
                    template_list{end+1} = {fullfile(matlab_template_path, 'make_sfun_sim.in.m'), ['make_sfun_sim.m']};
                end
            else
                disp("Not rendering Simulink-related templates, as simulink_opts are not specified.")
            end
        end

        function template_list = get_external_function_header_templates(self)
            template_list = {};

            if self.solver_options.N_horizon > 0
                template_list{end+1} = {'model.in.h', [self.model.name, '_model.h'], [self.model.name, '_model']};
            end

            dims = self.dims;
            if any([dims.nh, dims.nh_e, dims.nh_0, dims.nphi, dims.nphi_e, dims.nphi_0] > 0)
                template_list{end+1} = {'constraints.in.h', [self.model.name, '_constraints.h'], [self.model.name, '_constraints']};
            end

            if isempty(self.cost.cost_type) || ~strcmp(self.cost.cost_type, 'LINEAR_LS') || ...
                    isempty(self.cost.cost_type_0) || ~strcmp(self.cost.cost_type_0, 'LINEAR_LS') || ...
                    isempty(self.cost.cost_type_e) || ~strcmp(self.cost.cost_type_e, 'LINEAR_LS')
                template_list{end+1} = {'cost.in.h', [self.model.name, '_cost.h'], [self.model.name, '_cost']};
            end
        end

        function dump_to_json(self, json_file)
            if nargin < 2
                json_file = self.code_gen_options.json_file;
            end

            out_struct = self.to_struct();

            % add hash
            out_struct.hash = hash_struct(out_struct);

            % actual json dump
            json_string = savejson('', out_struct, 'ForceRootName', 0);
            fid = fopen(json_file, 'w');
            if fid == -1, error('Cannot create JSON file'); end
            fwrite(fid, json_string, 'char');
            fclose(fid);
        end
    end

    methods (Static)
        function obj = from_struct(s)
            % Create AcadosOcp from a struct (e.g. decoded from JSON).
            obj = AcadosOcp();

            if ~isstruct(s)
                error('from_struct input must be a struct.');
            end

            fields = fieldnames(s);
            for fi = 1:numel(fields)
                f = fields{fi};
                if ismember(f, {'simulink_opts', 'zoro_description'})
                    % fields that can be empty or of a specific class.
                    if isempty(s.(f))
                        obj.(f) = [];
                    elseif ismember(f, {'simulink_opts'})
                        obj.(f) = AcadosOcpSimulinkOptions.from_struct(s.(f));
                    elseif ismember(f, {'zoro_description'})
                        obj.(f) = ZoroDescription.from_struct(s.(f));
                    end
                elseif ismember(f, {'constraints', 'cost', 'solver_options', 'model', 'dims', 'code_gen_options', 'code_gen_opts'})
                    % Handle nested acados objects by trying to call their own from_struct
                    field_struct = s.(f);
                    if isempty(field_struct)
                        error('Failed to load OCP from struct. Field %s is not provided.', f);
                    end
                    % target object / class
                    target_obj = obj.(f);
                    target_class = class(target_obj);
                    % prefer a static from_struct constructor if available
                    % disp('Loading nested object of class from struct...');
                    % disp(target_class)
                    fh = str2func([target_class '.from_struct']);
                    obj.(f) = fh(field_struct);
                elseif ismember(f, {'ros_opts'})
                    if ~isempty(s.(f))
                        warning('Cannot load ros_opts in MATLAB, only supported in Python.')
                    end
                elseif strcmp(f, 'hash')
                    % skip hash field
                    if ischar(s.hash)
                        hash_str = s.hash;
                    else
                        hash_str = num2str(s.hash);
                    end
                    % disp(['Skipping hash field in AcadosOcp.from_struct, got ', hash_str]);
                    continue
                elseif strcmp(f, 'p_global_values')
                    % column vector
                    obj.(f) = s.(f)(:);
                else
                    % direct assignment for simple fields
                    try
                        obj.(f) = s.(f);
                    catch
                        % ignore unknown fields
                        warning(['Could not assign field ' f ' in AcadosOcp.from_struct']);
                    end
                end
            end
        end

        function obj = from_json(json_file)
            % Create AcadosOcp from a json file.

            % jsonlab
            acados_folder = getenv('ACADOS_INSTALL_DIR');
            addpath(fullfile(acados_folder, 'external', 'jsonlab'))

            if ~exist(json_file, 'file')
                error('json file "%s" not found.', json_file);
            end

            % decode json (expects loadjson available in repo)
            data = loadjson(fileread(json_file), 'SimplifyCell', 0);

            % set absolute-ish json_file path for consistency
            % json_full = which(json_file);
            % data.json_file = json_full;

            obj = AcadosOcp.from_struct(data);
        end

    end % methods
end

