#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import sys
from pathlib import Path


def add_example_paths(prefer_chain_utils=False):
    examples_dir = Path(__file__).parents[1]
    directories = [
        examples_dir / "pendulum_on_cart" / "common",
        examples_dir / "chain_mass",
        examples_dir / "getting_started",
        examples_dir / "solution_sensitivities_convex_example",
    ]
    if prefer_chain_utils:
        directories[0], directories[1] = directories[1], directories[0]

    for directory in reversed(directories):
        path = str(directory)
        if path in sys.path:
            sys.path.remove(path)
        sys.path.insert(0, path)
