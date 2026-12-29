# Troubleshooting

``` eval_rst
.. meta::
   :description: Troubleshooting guide for acados solvers including solver status diagnostics, NLP residuals, QP diagnostics, solver initialization tips, and debugging strategies.
   :keywords: acados troubleshooting, solver diagnostics, QP diagnostics, solver initialization, NLP residuals, debugging acados, solver status, HPIPM status
```

As a first step, check the [solver status](https://docs.acados.org/python_interface/index.html#acados_template.acados_ocp_solver.AcadosOcpSolver.get_status) which is returned by `solve()` in Python and can be obtained with `solver.get_status()` and `solver.get('status')` in Python and MATLAB/Octave, respectively.

Next, check the NLP residuals by calling `solver.print_statistics()` in Python and `solver.print('stat')` in MATLAB/Octave.

In order to assess the QP solver status, look at the QP solver status of the last NLP solver call: in Python, `solver.get_stats('qp_stat')` returns it for each NLP solver iteration, and `solver.print_statistics()` shows it in the column `qp_stat`.
These are acados status codes, not the QP solver's own: the status of the QP solver is mapped to them.
The mappings for `HPIPM` and `qpOASES` are listed in the description of the option [`qp_solver`](https://docs.acados.org/python_interface/index.html#acados_template.acados_ocp_options.AcadosOcpOptions.qp_solver).
A status of a QP solver that has no acados equivalent is reported as `ACADOS_UNKNOWN` (-1); for HPIPM, the definitions of its own statuses are in [`hpipm_common.h`](https://github.com/giaf/hpipm/blob/master/include/hpipm_common.h).

The acados status codes are:

| code | name |
|-----:|------|
| -1 | `ACADOS_UNKNOWN` |
| 0 | `ACADOS_SUCCESS` |
| 1 | `ACADOS_NAN_DETECTED` |
| 2 | `ACADOS_MAXITER` |
| 3 | `ACADOS_MINSTEP` |
| 4 | `ACADOS_QP_FAILURE` |
| 5 | `ACADOS_READY` |
| 6 | `ACADOS_UNBOUNDED` |
| 7 | `ACADOS_TIMEOUT` |
| 8 | `ACADOS_QPSCALING_BOUNDS_NOT_SATISFIED` |
| 9 | `ACADOS_INFEASIBLE` |
| 10 | `ACADOS_INFEASIBILITY_DETECTION_FAILED` |

### Solver initialization
Use the `set` method of `AcadosOcpSolver` to provide different initializations.
Are all problem functions defined at the initial guess?
`NaN` errors can often be mitigated by solver initializations.

### QP diagnostics
- [Python](https://github.com/acados/acados/blob/main/examples/acados_python/pendulum_on_cart/solution_sensitivities/policy_gradient_example.py)
- [MATLAB/Octave](https://github.com/acados/acados/blob/main/examples/acados_matlab_octave/getting_started/extensive_example_ocp.m)


### Store iterates
One can always get the last iterate using `solver.get()`, see
- [Python](https://github.com/acados/acados/blob/main/examples/acados_python/linear_mass_model/linear_mass_test_problem.py)
- [MATLAB/Octave](https://github.com/acados/acados/blob/main/examples/acados_matlab_octave/getting_started/extensive_example_ocp.m)

In addition, one can set the solver option [`store_iterates`](https://docs.acados.org/python_interface/index.html#acados_template.acados_ocp_options.AcadosOcpOptions.store_iterates) to store all intermediate NLP solver iterates and get them after a solver call.
- [Python](https://github.com/acados/acados/blob/main/examples/acados_python/convex_ocp_with_onesided_constraints/main_convex_onesided.py)
- [MATLAB/Octave](https://github.com/acados/acados/blob/main/examples/acados_matlab_octave/getting_started/extensive_example_ocp.m)

