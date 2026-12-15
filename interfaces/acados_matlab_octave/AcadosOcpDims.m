%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.


classdef AcadosOcpDims < handle
    properties
        N      % prediction horizon
        n_global_data
        np_global

        % model
        nx     % number of states
        nx_cont
        nx_discr
        nu     % number of inputs
        nu_cont
        nz     % number of algebraic variables
        np     % number of parameters
        nx_next % number of states at next time step

        % cost
        ny     % number of residuals in Lagrange term
        ny_0
        ny_e   % number of residuals in Mayer term

        % bounds
        nbu    % number of input bounds
        nbx    % number of state bounds
        nbx_0   % number of state bounds on x0
        nbx_e  % number of state bounds at t=T

        % nonlinear constraints
        nh     % number of nonlinear constraints
        nh_0   % number of nonlinear constraints at t=0
        nh_e   % number of nonlinear constraints at t=T
        nr %
        nr_e %
        nr_0
        nphi
        nphi_e
        nphi_0

        % general linear constraints
        ng     % number of general linear constraints
        ng_e   % number of general linear constraints at t=T

        % soft constraints
        nsbx   % number of soft state bounds
        nsbx_e % number of state bounds at t=T
        nsh    % number of soft bounds on nonlinear constraints
        nsh_0
        nsh_e  % number of soft bounds on nonlinear constraints at t=T
        nsphi
        nsphi_0
        nsphi_e
        nsbu   % number of soft state bounds
        ns     % total number of soft bounds
        ns_0   %
        ns_e   % total number of soft bounds at t=T
        nsg     % number of soft general linear constraints
        nsg_e   % number of soft general linear constraints at t=T
        % equalities within x bounds
        nbxe_0
    end

    methods
        function obj = AcadosOcpDims()
            obj.N = [];
            obj.np_global = 0;
            obj.n_global_data = 0;

            obj.nx = [];
            obj.nx_cont = 0;
            obj.nx_discr = 0;
            obj.nu = 0;
            obj.nu_cont = 0;
            obj.nz = 0;
            obj.np = 0;
            obj.nx_next = [];

            obj.ny = 0;
            obj.ny_0 = 0;
            obj.ny_e = 0;

            obj.nbu = 0;
            obj.nbx = 0;
            obj.nbx_0 = 0;
            obj.nbx_e = 0;

            obj.nh = 0;
            obj.nh_0 = 0;
            obj.nh_e = 0;

            obj.nr = 0;
            obj.nr_0 = 0;
            obj.nr_e = 0;
            obj.nphi = 0;
            obj.nphi_0 = 0;
            obj.nphi_e = 0;
            obj.ng = 0;
            obj.ng_e = 0;

            obj.nsbx = 0;
            obj.nsbx_e = 0;
            obj.nsbu = 0;
            obj.nsh = 0;
            obj.nsh_0 = 0;
            obj.nsh_e = 0;
            obj.nsphi = 0;
            obj.nsphi_0 = 0;
            obj.nsphi_e = 0;
            obj.ns = 0;
            obj.ns_0 = 0;
            obj.ns_e = 0;
            obj.nsg = 0;
            obj.nsg_e = 0;

            obj.nbxe_0 = 0;
        end

        function s = to_struct(self)
            if exist('properties')
                publicProperties = eval('properties(self)');
            else
                publicProperties = fieldnames(self);
            end
            s = struct();
            for fi = 1:numel(publicProperties)
                s.(publicProperties{fi}) = self.(publicProperties{fi});
            end
        end
    end
    methods (Static)
        function obj = from_struct(s)
            % Create AcadosOcpDims from a struct (e.g. decoded from JSON).
            obj = AcadosOcpDims();
            fields = fieldnames(s);
            for i = 1:length(fields)
                f = fields{i};
                % direct assignment for simple fields
                try
                    obj.(f) = s.(f);
                catch
                    % ignore unknown fields
                    warning(['Could not assign field ' f ' in AcadosOcpDims.from_struct']);
                end
            end
        end
    end
end

