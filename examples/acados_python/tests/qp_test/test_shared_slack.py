import numpy as np
import pytest

from acados_template import AcadosOcpQp, AcadosOcpQpHpipmOptions, AcadosOcpQpOptions, AcadosOcpQpSolver


NUX_SIZES = (0, 1, 2, 3, 4)
FACTORIZATION_MODES = (("SPEED", 0.0), ("ROBUST", 1.0))


def _make_shared_slack_qp(nux, side):
    if nux == 0:
        constraint_matrix = np.zeros((2, 0))
        lower_bounds = np.ones(2)
        positive_x = np.zeros(0)
        expected_slack = 1.0
        penalty = 10.0
    elif nux == 1:
        constraint_matrix = np.array([[1.0], [-2.0]])
        lower_bounds = np.array([1.0, 0.0])
        positive_x = np.array([1.0 / 3.0])
        expected_slack = 2.0 / 3.0
        penalty = 10.0
    else:
        constraint_matrix = np.zeros((2, nux))
        constraint_matrix[0, 0] = 1.0
        constraint_matrix[1, 0] = 0.5
        constraint_matrix[1, 1] = np.sqrt(3.0) / 2.0
        lower_bounds = np.ones(2)
        positive_x = 0.5 * (constraint_matrix[0] + constraint_matrix[1])
        expected_slack = 0.25
        penalty = 1.0

    qp = AcadosOcpQp(N=0)
    qp.set("Q", 0, np.eye(nux))
    qp.set("q", 0, np.zeros(nux))
    qp.set("C", 0, constraint_matrix)
    qp.set("D", 0, np.zeros((2, 0)))
    qp.set("idxs_rev", 0, np.array([0, 0]))
    qp.set("lls", 0, np.zeros(1))
    qp.set("lus", 0, np.zeros(1))
    qp.set("lls_mask", 0, np.ones(1))
    qp.set("lus_mask", 0, np.ones(1))
    qp.set("Zl", 0, np.zeros(1))
    qp.set("Zu", 0, np.zeros(1))

    if side == "lower":
        qp.set("lg", 0, lower_bounds)
        qp.set("ug", 0, 10.0 * np.ones(2))
        qp.set("zl", 0, np.array([penalty]))
        qp.set("zu", 0, np.zeros(1))
        expected_x = positive_x
    else:
        qp.set("lg", 0, -10.0 * np.ones(2))
        qp.set("ug", 0, -lower_bounds)
        qp.set("zl", 0, np.zeros(1))
        qp.set("zu", 0, np.array([penalty]))
        expected_x = -positive_x

    qp.set("lg_mask", 0, np.ones(2))
    qp.set("ug_mask", 0, np.ones(2))
    return qp, expected_x, expected_slack


@pytest.mark.parametrize("nux", NUX_SIZES)
@pytest.mark.parametrize("side", ("lower", "upper"))
@pytest.mark.parametrize(("mode", "expected_lq"), FACTORIZATION_MODES)
def test_shared_slack_condensation_lq(nux, side, mode, expected_lq):
    qp, expected_x, expected_slack = _make_shared_slack_qp(nux, side)

    opts = AcadosOcpQpHpipmOptions()
    opts.qp_solver = "PARTIAL_CONDENSING_HPIPM"
    opts.hpipm_mode = mode
    opts.iter_max = 100
    opts.print_level = 0
    solver = AcadosOcpQpSolver(qp, opts=opts)

    assert solver.solve() == 0
    np.testing.assert_allclose(solver.get(0, "x"), expected_x, atol=1e-6, rtol=0.0)
    slack_field = "sl" if side == "lower" else "su"
    np.testing.assert_allclose(solver.get(0, slack_field), [expected_slack], atol=1e-6, rtol=0.0)

    iterations = int(solver.get_stats("iter"))
    iteration_stats = solver.get_stats("statistics")[1:iterations + 1]
    np.testing.assert_array_equal(iteration_stats[:, 13], expected_lq)

    # no itref pred
    np.testing.assert_array_equal(iteration_stats[:, 14], 0)
    # no itref corr
    np.testing.assert_array_equal(iteration_stats[:, 15], 0)


@pytest.mark.parametrize("nux", NUX_SIZES[1:])
@pytest.mark.parametrize("side", ("lower", "upper"))
def test_shared_slack_daqp(nux, side):
    qp, expected_x, expected_slack = _make_shared_slack_qp(nux, side)

    opts = AcadosOcpQpOptions()
    opts.qp_solver = "FULL_CONDENSING_DAQP"
    opts.iter_max = 1000
    solver = AcadosOcpQpSolver(qp, opts=opts)

    assert solver.solve() == 0
    np.testing.assert_allclose(solver.get(0, "x"), expected_x, atol=1e-6, rtol=0.0)
    # slack_field = "sl" if side == "lower" else "su"
    # np.testing.assert_allclose(solver.get(0, slack_field), [expected_slack], atol=1e-6, rtol=0.0)
