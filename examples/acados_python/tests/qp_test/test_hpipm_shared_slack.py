import numpy as np

from acados_template import AcadosOcpQp, AcadosOcpQpHpipmOptions, AcadosOcpQpSolver


def _make_shared_slack_qp(side):
    qp = AcadosOcpQp(N=0)
    qp.set("Q", 0, np.array([[1.0]]))
    qp.set("q", 0, np.zeros(1))
    qp.set("C", 0, np.array([[1.0], [-2.0]]))
    qp.set("D", 0, np.zeros((2, 0)))
    qp.set("idxs_rev", 0, np.array([0, 0]))
    qp.set("lls", 0, np.zeros(1))
    qp.set("lus", 0, np.zeros(1))
    qp.set("lls_mask", 0, np.ones(1))
    qp.set("lus_mask", 0, np.ones(1))
    qp.set("Zl", 0, np.zeros(1))
    qp.set("Zu", 0, np.zeros(1))

    if side == "lower":
        qp.set("lg", 0, np.array([1.0, 0.0]))
        qp.set("ug", 0, 10.0 * np.ones(2))
        qp.set("zl", 0, np.array([10.0]))
        qp.set("zu", 0, np.zeros(1))
        expected_x = 1.0 / 3.0
        expected_slack = 2.0 / 3.0
    else:
        qp.set("lg", 0, -10.0 * np.ones(2))
        qp.set("ug", 0, np.zeros(2))
        qp.set("zl", 0, np.zeros(1))
        qp.set("zu", 0, np.array([10.0]))
        expected_x = 0.0
        expected_slack = 0.0

    qp.set("lg_mask", 0, np.ones(2))
    qp.set("ug_mask", 0, np.ones(2))
    return qp, expected_x, expected_slack


def run_shared_slack_condensation_lq(side, mode, expected_lq):
    qp, expected_x, expected_slack = _make_shared_slack_qp(side)

    opts = AcadosOcpQpHpipmOptions()
    opts.qp_solver = "PARTIAL_CONDENSING_HPIPM"
    opts.hpipm_mode = mode
    opts.iter_max = 100
    opts.print_level = 1
    solver = AcadosOcpQpSolver(qp, opts=opts)

    assert solver.solve() == 0
    np.testing.assert_allclose(solver.get(0, "x"), [expected_x], atol=1e-7)
    slack_field = "sl" if side == "lower" else "su"
    np.testing.assert_allclose(solver.get(0, slack_field), [expected_slack], atol=1e-7)

    iterations = int(solver.get_stats("iter"))
    iteration_stats = solver.get_stats("statistics")[1:iterations + 1]
    np.testing.assert_array_equal(iteration_stats[:, 13], expected_lq)
    print(f"running with {side=}, {mode=} - took {iterations} iterations")
    # assert np.max(iteration_stats[-1, 16:20]) < 1e-8



def main():
    for side in ("lower", "upper"):
        for mode, expected_lq in (("SPEED", 0.0), ("ROBUST", 1.0)):
            run_shared_slack_condensation_lq(side, mode, expected_lq)


if __name__ == "__main__":
    main()