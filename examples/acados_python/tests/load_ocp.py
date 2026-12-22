#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import warnings
from acados_template import AcadosOcp, AcadosOcpSolver


def create_solver_from_json(json_file):

    warnings.filterwarnings("ignore", message=".*not in dictionary.*", category=UserWarning)
    ocp = AcadosOcp.from_json(json_file)

    solver = AcadosOcpSolver(ocp)
    solver.solve()
    solver.print_statistics()

    print("create_solver_from_json passed.")


if __name__ == "__main__":
    # created by test_qp_solver.py
    json_file = "c_generated_code/acados_ocp.json"
    create_solver_from_json(json_file)
