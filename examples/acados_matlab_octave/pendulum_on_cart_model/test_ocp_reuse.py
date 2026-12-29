#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import warnings, os
from acados_template import AcadosOcpSolver, AcadosOcp

def main_mocp_json_load(json_file: str):
    warnings.filterwarnings("ignore", message=".*not in dictionary.*", category=UserWarning)

    mocp = AcadosOcp.from_json(json_file)
    ocp_solver = AcadosOcpSolver(mocp, generate=False, build=False)

    _ = ocp_solver.solve()
    ocp_solver.print_statistics()


if __name__ == "__main__":
    main_mocp_json_load(os.path.join('c_generated_code', 'pendulum_ocp.json'))
