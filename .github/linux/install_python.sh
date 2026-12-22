#!/bin/bash
#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

set -euo pipefail

python3 --version

python3 -m venv "${GITHUB_WORKSPACE}/acadosenv"
"${GITHUB_WORKSPACE}/acadosenv/bin/python" -m pip install "${GITHUB_WORKSPACE}/interfaces/acados_template[test]"
