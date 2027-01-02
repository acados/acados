%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.

%

% The bounds of h are shifted by the constant part of the linear constraints, and swapped for negative coefficients.

import casadi.*
check_acados_requirements()

x = SX.sym('x', 3);
u = SX.sym('u', 2);
ACADOS_INFTY = get_acados_infty();

model = AcadosModel();
model.x = x;
model.u = u;
model.con_h_expr = [2*x(2) + 1; 3 - x(1); -4*u(2) - 2; x(1) - x(3) + u(1) + 5; 1 - x(3); x(1)^2 + 1];

constraints = AcadosOcpConstraints();
constraints.lh = [-1; -2; -6; 1; -ACADOS_INFTY; 0];
constraints.uh = [5; 4; 10; 7; 8; 2];

detect_constraint_structure(model, constraints, 'path');

assert(isequal(constraints.idxbx, [1; 0; 2]));
assert(isequal(constraints.lbx, [-1; -1; -7]));
assert(isequal(constraints.ubx, [2; 5; ACADOS_INFTY]));
assert(isequal(constraints.idxbu, 1));
assert(isequal(constraints.lbu, -3));
assert(isequal(constraints.ubu, 1));
assert(isequal(constraints.C, [1, 0, -1]));
assert(isequal(constraints.D, [1, 0]));
assert(isequal(constraints.lg, -4));
assert(isequal(constraints.ug, 2));
assert(length(model.con_h_expr) == 1);
assert(isequal(constraints.lh, 0));
assert(isequal(constraints.uh, 2));
disp('test_detect_constraints: success');
