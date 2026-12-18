%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.

%

classdef AcadosModel < handle
    properties
        name
        x
        xdot
        u
        z
        p
        p_global
        pi
        t
        f_impl_expr
        f_expl_expr
        f_expl_expr_with_cost
        disc_dyn_expr
        disc_dyn_custom_jac_ux_expr
        disc_dyn_custom_hess_ux_expr
        dyn_ext_fun_type
        dyn_generic_source
        dyn_disc_fun_jac_hess
        dyn_disc_fun_jac
        dyn_disc_fun
        dyn_impl_dae_fun_jac
        dyn_impl_dae_jac
        dyn_impl_dae_fun
        gnsf_model

        con_h_expr_0
        con_phi_expr_0
        con_r_expr_0
        con_r_in_phi_0

        con_h_expr
        con_phi_expr
        con_r_expr
        con_r_in_phi

        con_h_expr_e
        con_phi_expr_e
        con_r_expr_e
        con_r_in_phi_e

        cost_y_expr_0
        cost_y_expr
        cost_y_expr_e

        cost_expr_ext_cost_0
        cost_expr_ext_cost
        cost_expr_ext_cost_e

        cost_expr_ext_cost_custom_hess_0
        cost_expr_ext_cost_custom_hess
        cost_expr_ext_cost_custom_hess_e

        cost_psi_expr_0
        cost_psi_expr
        cost_psi_expr_e

        cost_r_in_psi_expr_0
        cost_r_in_psi_expr
        cost_r_in_psi_expr_e

        cost_conl_custom_outer_hess_0
        cost_conl_custom_outer_hess
        cost_conl_custom_outer_hess_e

        % GNSF
        sym_gnsf_y
        sym_gnsf_uhat
        dyn_gnsf_A
        dyn_gnsf_A_LO
        dyn_gnsf_B
        dyn_gnsf_B_LO
        dyn_gnsf_E
        dyn_gnsf_E_LO
        dyn_gnsf_C
        dyn_gnsf_c
        dyn_gnsf_c_LO
        dyn_gnsf_L_x
        dyn_gnsf_L_xdot
        dyn_gnsf_L_z
        dyn_gnsf_L_u
        dyn_gnsf_idx_perm_x
        dyn_gnsf_ipiv_x
        dyn_gnsf_idx_perm_z
        dyn_gnsf_ipiv_z
        dyn_gnsf_idx_perm_f
        dyn_gnsf_ipiv_f

        dyn_gnsf_expr_phi
        dyn_gnsf_expr_f_lo
    end
    methods
        function obj = AcadosModel()
            obj.name = 'acados_model';
            obj.x = [];
            obj.xdot = [];
            obj.u = [];
            obj.z = [];
            obj.p = [];
            obj.p_global = [];
            obj.pi = [];
            obj.t = [];

            obj.f_impl_expr = [];
            obj.f_expl_expr = [];
            obj.f_expl_expr_with_cost = [];
            obj.disc_dyn_expr = [];
            obj.disc_dyn_custom_jac_ux_expr = [];
            obj.disc_dyn_custom_hess_ux_expr = [];

            obj.dyn_ext_fun_type = 'casadi';
            obj.dyn_generic_source = [];
            obj.dyn_disc_fun_jac_hess = [];
            obj.dyn_disc_fun_jac = [];
            obj.dyn_disc_fun = [];
            obj.dyn_impl_dae_fun_jac = [];
            obj.dyn_impl_dae_jac = [];
            obj.dyn_impl_dae_fun = [];

            obj.con_h_expr_0 = [];
            obj.con_phi_expr_0 = [];
            obj.con_r_expr_0 = [];
            obj.con_r_in_phi_0 = [];

            obj.con_h_expr = [];
            obj.con_phi_expr = [];
            obj.con_r_expr = [];
            obj.con_r_in_phi = [];

            obj.con_h_expr_e = [];
            obj.con_phi_expr_e = [];
            obj.con_r_expr_e = [];
            obj.con_r_in_phi_e = [];

            obj.cost_y_expr_0 = [];
            obj.cost_y_expr = [];
            obj.cost_y_expr_e = [];

            obj.cost_expr_ext_cost_0 = [];
            obj.cost_expr_ext_cost = [];
            obj.cost_expr_ext_cost_e = [];

            obj.cost_expr_ext_cost_custom_hess_0 = [];
            obj.cost_expr_ext_cost_custom_hess = [];
            obj.cost_expr_ext_cost_custom_hess_e = [];

            obj.cost_psi_expr_0 = [];
            obj.cost_psi_expr = [];
            obj.cost_psi_expr_e = [];

            obj.cost_r_in_psi_expr_0 = [];
            obj.cost_r_in_psi_expr = [];
            obj.cost_r_in_psi_expr_e = [];

            obj.cost_conl_custom_outer_hess_0 = [];
            obj.cost_conl_custom_outer_hess = [];
            obj.cost_conl_custom_outer_hess_e = [];

            obj.gnsf_model = struct();
            obj.gnsf_model.nontrivial_f_LO = 1;
            obj.gnsf_model.purely_linear = 0;
        end


        function ensure_semi_explicit_if_needed(obj, integrator_type, collocation_type, nx)
            import casadi.*
            if ~strcmp(integrator_type, 'IRK')
                return;
            end
            if ~(strcmp(collocation_type, "DIRK") || strcmp(collocation_type, "SDIRK") || strcmp(collocation_type, "ESDIRK"))
                return;
            end
            if ~strcmp(obj.dyn_ext_fun_type, "casadi")
                warning("We cannot verify that generic function types correspond to semi-explicit dynamics, proceed with using (E)(S)DIRK methods at your own risk.");
                return;
            end

            jac_xdot = jacobian(obj.f_impl_expr, obj.xdot);

            if ~jac_xdot(1:nx, 1:nx).is_eye()
                error("Jacobian of f_impl[0:nx] with respect to xdot needs to be the identity.");
            end
            if jac_xdot(nx+1:end, nx+1:end).nnz() > 0
                error("Jacobian of f_impl[nx:] with respect to xdot should be empty.");
            end
        end


        function make_consistent(obj, dims)
            import casadi.*
            if isa(obj.x, 'casadi.SX')
                empty_var = SX.sym('empty_var', 0, 0);
                isSX = true;
            elseif isa(obj.x, 'casadi.MX')
                empty_var = MX.sym('empty_var', 0, 0);
                isSX = false;
            else
                error('Unsupported type: model.x must be casadi.SX or casadi.MX');
            end

            if iscolumn(obj.x)
                dims.nx = size(obj.x, 1);
            else
                error('model.x should be column vector of dimension > 0.');
            end

            if isempty(obj.p)
                dims.np = 0;
                obj.p = empty_var;
            elseif iscolumn(obj.p) || (isa(obj.p, 'casadi.SX') == isSX && length(obj.p) == 0)
                dims.np = size(obj.p, 1);
            else
                error('model.p should be column vector.');
            end

            if isempty(obj.p_global)
                dims.np_global = 0;
                obj.p_global = empty_var;
            elseif iscolumn(obj.p_global) || (isa(obj.p_global, 'casadi.SX') == isSX && length(obj.p_global) == 0)
                if any(which_depends(obj.p_global, obj.p))
                    error('model.p_global must not depend on model.p')
                end
                dims.np_global = size(obj.p_global, 1);
            else
                error('model.p_global should be column vector.');
            end

            if isempty(obj.xdot)
                obj.xdot = empty_var;
            elseif ~(isa(obj.xdot, 'casadi.SX') == isSX && length(obj.xdot) == 0) && (~iscolumn(obj.xdot) || size(obj.xdot, 1) ~= dims.nx)
                error('model.xdot should be a column vector of size nx.');
            end

            if isempty(obj.z)
                dims.nz = 0;
                obj.z = empty_var;
            elseif iscolumn(obj.z) || (isa(obj.z, 'casadi.SX') == isSX && length(obj.z) == 0)
                dims.nz = size(obj.z, 1);
            else
                error('model.z should be column vector.');
            end
            if isempty(obj.u)
                dims.nu = 0;
                obj.u = empty_var;
            elseif iscolumn(obj.u) || (isa(obj.u, 'casadi.SX') == isSX && length(obj.u) == 0)
                dims.nu = size(obj.u, 1);
            else
                error('model.u should be column vector.');
            end

            % mixed dynamics not implemented in MATLAB, still need dimensions for templates
            dims.nx_cont = dims.nx;
            dims.nx_discr = dims.nx;
            if isa(dims, 'AcadosOcpDims')
                dims.nu_cont = dims.nu;
            end

            % model output dimension nx_next: dimension of the next state
            if isa(dims, 'AcadosOcpDims')
                if ~isempty(obj.disc_dyn_expr)
                    dims.nx_next = length(obj.disc_dyn_expr);
                else
                    dims.nx_next = length(obj.x);
                end
                % Check custom jacobian shape if provided
                if ~isempty(obj.disc_dyn_custom_jac_ux_expr)
                    expected_shape = [dims.nx_next, dims.nu + dims.nx];
                    actual_shape = size(obj.disc_dyn_custom_jac_ux_expr);
                    if ~isequal(actual_shape, expected_shape)
                        error('model.disc_dyn_custom_jac_ux_expr must have shape (nx_next, nu + nx) = (%d, %d + %d), got [%d, %d]', ...
                              dims.nx_next, dims.nu, dims.nx, actual_shape(1), actual_shape(2));
                    end
                end
                nx_next = dims.nx_next;
            else
                nx_next = dims.nx;
            end

            % pi default
            if isempty(obj.pi)
                if isSX
                    obj.pi = SX.sym('pi', nx_next, 1);
                else
                    obj.pi = MX.sym('pi', nx_next, 1);
                end
            end

            % sanity checks
            vars_and_names = {obj.x, 'x'; obj.xdot, 'xdot'; obj.u, 'u'; obj.z, 'z'; obj.p, 'p'; obj.p_global, 'p_global'; obj.pi, 'pi'};
            for i = 1:size(vars_and_names, 1)
                symbol = vars_and_names{i, 1};
                var_name = vars_and_names{i, 2};
                if ~(isa(symbol, 'casadi.MX') || isa(symbol, 'casadi.SX'))
                    error(['model.' var_name ' must be casadi.MX or casadi.SX, got ' class(symbol)]);
                end
                if ~symbol.is_valid_input()
                    error(['model.' var_name ' must be valid CasADi symbol to be used as input for functions, got ' str(symbol)]);
                end
            end

            % check f_impl, f_expl
            if ~isempty(obj.f_impl_expr)
                if length(obj.f_impl_expr) ~= (dims.nx + dims.nz)
                    error(sprintf('model.f_impl_expr must have length nx + nz = %d + %d, got %d', dims.nx, dims.nz, length(obj.f_impl_expr)));
                end
            end

            if ~isempty(obj.f_expl_expr)
                if length(obj.f_expl_expr) ~= dims.nx
                    error(sprintf('model.f_expl_expr must have length nx = %d, got %d', dims.nx, length(obj.f_expl_expr)));
                end
            end

            if ~isempty(obj.f_expl_expr_with_cost)
                if length(obj.f_expl_expr_with_cost) ~= (dims.nx + 1)
                    error(sprintf('model.f_expl_expr_with_cost must have length nx+1 = %d, got %d', dims.nx + 1, length(obj.f_expl_expr_with_cost)));
                end
            end

            if isempty(obj.name)
                error("model.name cannot be empty")
            end
        end

        function substitute(self, var, expr_new)
            % Substitute var with expr_new in all CasADi expressions of the model
            if exist('properties')
                publicProperties = eval('properties(self)');
            else
                publicProperties = fieldnames(self);
            end

            for k = 1:numel(publicProperties)
                name = publicProperties{k};
                v = self.(name);

                if isa(v, 'casadi.SX') || isa(v, 'casadi.MX')
                    self.(name) = casadi.substitute(v, var, expr_new);
                end
            end
        end

        function m = to_struct(self)
            % Convert AcadosModel to a MATLAB struct, serializing CasADi expressions.
            if exist('properties')
                publicProperties = eval('properties(self)');
            else
                publicProperties = fieldnames(self);
            end
            m = struct();
            for k = 1:numel(publicProperties)
                name = publicProperties{k};
                v = self.(name);

                % handle CasADi expressions (store a readable representation)
                if isa(v, 'casadi.SX') || isa(v, 'casadi.MX')
                    % store char representation for debugging
                    try
                        m.(name) = char(v);
                    catch
                        m.(name) = [];
                    end
                else
                    % TODO: clean this up when GNSF is migrated!
                    if strcmp(name, 'gnsf_model')
                        m.gnsf_model = struct();

                        if ~isempty(self.gnsf_model)

                            if isfield(self.gnsf_model, 'dims')
                                m.gnsf_model.dims = self.gnsf_model.dims;
                            end
                            gnsf_fields = fieldnames(self.gnsf_model);
                            num_fields = length(gnsf_fields);
                            for n=1:num_fields
                                f = gnsf_fields{n};
                                v = self.gnsf_model.(f);
                                if ~strcmp(f, 'dims') && ~(isa(v, 'casadi.SX') || isa(v, 'casadi.MX'))
                                    m.gnsf_model.(f) = v;
                                end
                            end
                        end
                    elseif ~isempty(v) && isobject(v) && ismethod(v, 'to_struct')
                        try
                            m.(name) = v.to_struct();
                        catch
                            m.(name) = v;
                        end
                    else
                        m.(name) = v;
                    end
                end
            end
            [serialized_expressions, expression_names] = self.serialize();
            m.serialized_expressions = serialized_expressions;
            m.expression_names = expression_names;
            m.has_slack_cost_expr = struct('initial', false, 'path', false, 'terminal', false);
        end


        function [s, expression_names] = serialize(self)
            % Serialize CasADi SX/MX expressions in the model.
            serializer = casadi.StringSerializer();
            expression_names = {};
            if exist('properties')
                publicProperties = eval('properties(self)');
            else
                publicProperties = fieldnames(self);
            end
            for k = 1:numel(publicProperties)
                name = publicProperties{k};
                try
                    v = self.(name);
                catch
                    continue
                end
                if isa(v, 'casadi.SX') || isa(v, 'casadi.MX')
                    serializer.pack(v);
                    expression_names{end+1} = name;
                end
            end
            s = serializer.encode();
        end

        function deserialize(self, s, expression_names)
            % Deserialize CasADi expressions and set them on the object.
            deserializer = casadi.StringDeserializer(s);
            for i = 1:numel(expression_names)
                name = expression_names{i};
                val = deserializer.unpack();
                try
                    self.(name) = val;
                catch
                    % Ignore if property cannot be set
                end
            end
        end

        function new_obj = copy(self)
            % Create a deep copy of this AcadosModel object.
            % Necessary because AcadosModel is a handle class.
            new_obj = AcadosModel.from_struct(self.to_struct());
        end
    end
    methods (Static)

        function obj = from_struct(m)
            % Create AcadosModel from a struct produced by to_struct.
            if ~isstruct(m)
                error('from_struct input must be a struct.');
            end

            if ~isfield(m, 'serialized_expressions') || ~isfield(m, 'expression_names')
                error('Struct does not contain serialized expressions.');
            end

            obj = AcadosModel();

            props = eval('properties(obj)');
            expr_names = m.expression_names;
            serialized_expressions = m.serialized_expressions;

            for k = 1:numel(props)
                name = props{k};
                if ~isfield(m, name)
                    % expected to be an expression or missing field
                    if ~any(strcmp(name, expr_names))
                        warning('Attribute %s not in struct.', name);
                    end
                    continue
                end
                value = m.(name);
                try
                    % TODO: clean this up when GNSF is migrated!
                    % handle nested GnsfModel if detected (best-effort)
                    if ~isempty(value) && isstruct(value) && ismethod(obj.(name), 'from_struct')
                        try
                            nested = feval([class(obj.(name)) '.from_struct'], value);
                            obj.(name) = nested;
                        catch
                            % fallback: assign raw struct
                            obj.(name) = value;
                        end
                    else
                        % skip CasADi expressions here; they'll be restored by deserialize
                        if ~(ischar(value) && any(strcmp(name, expr_names)))
                            obj.(name) = value;
                        end
                    end
                catch
                    warning('Failed to set attribute %s from struct.', name);
                end
            end

            % restore CasADi expressions
            obj.deserialize(serialized_expressions, expr_names);
        end

    end
end
