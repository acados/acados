#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import matplotlib

from test_paths import add_example_paths

# do not open (blocking) figure windows when running the tests
matplotlib.use("Agg")

add_example_paths()
