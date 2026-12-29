#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import importlib.util
import sys
from pathlib import Path

EXAMPLES_DIR = Path(__file__).parents[1]


def add_example_paths():
    directories = [
        EXAMPLES_DIR / "pendulum_on_cart" / "common",
        EXAMPLES_DIR / "chain_mass",
        EXAMPLES_DIR / "getting_started",
        EXAMPLES_DIR / "solution_sensitivities_convex_example",
    ]

    for directory in reversed(directories):
        path = str(directory)
        if path in sys.path:
            sys.path.remove(path)
        sys.path.insert(0, path)


def load_example_module(relative_path):
    """
    Load an example file under a unique module name.

    Several example folders contain a `utils.py`. Importing more than one of them as `utils`
    in the same pytest session would return whichever was cached in `sys.modules` first.
    """
    path = EXAMPLES_DIR / relative_path
    name = "_".join(path.relative_to(EXAMPLES_DIR).with_suffix("").parts)
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
