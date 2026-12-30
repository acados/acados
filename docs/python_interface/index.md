# Python Interface

``` eval_rst
.. meta::
   :description: Complete documentation for the acados Python interface (acados_template), including OCP solver setup, simulation interface, multi-phase OCPs, and API reference for nonlinear model predictive control (NMPC) in Python.
   :keywords: acados Python, Python MPC, acados_template, AcadosOcp, AcadosOcpSolver, Python optimal control, NMPC Python, CasADi Python, acados API, Python interface
```

<!-- ``` eval_rst
.. automodule:: acados_template.
    :members:
    :private-members:
    :undoc-members:
``` -->

`acados_template` is a Python package that can be used to specify optimal control problems from Python and to generate self-contained C code to solve them using `acados`.
The `pip` package is based on templated code (C files, Header files and Makefiles), which are rendered from Python using the template engine `Tera`.
The generated C code can be compiled into a self-contained C library that can be deployed on an embedded system.

One can interact with the generated solver using the Python wrapper.
There is a `ctypes` based wrapper which is the default and a `cython` based wrapper which allows for faster interaction with the C code, to allow deployment of the `acados` solver in a Python framework with less overhead.

## Examples
Examples for Python can be found in the [folder `examples/acados_python` of the `acados` repository](https://github.com/acados/acados/tree/main/examples/acados_python).


## Optimal Control Problem description
The Python interface relies on the same problem formulation as the MATLAB interface [see here](https://github.com/acados/acados/blob/main/docs/problem_formulation/problem_formulation_ocp_mex.pdf).
Currently, all tests are run with Python 3.12, while we aim to support Python >= 3.11.

## Installation
1. Compile and install `acados` as a shared library by following the [`CMake` installation instructions](../installation/index.md).

2. Optional: Recommended.
    Create a Python virtual environment using `virtualenv`.
    ```
    virtualenv env --python=/usr/bin/python3
    # Source the environment
    source env/bin/activate
    ```
    Note: There are known path issues with more high level virtual environment managers. Such as `conda`, `miniconda`, `Pycharm`.
    It is not recommended using them.
    However, if you need to do so and have issues, please have a look in the [`acados` forum](https://discourse.acados.org/).

2. Install `acados_template` Python package:
    ```
    pip install -e <acados_root>/interfaces/acados_template
    ```
    Note: The option `-e` makes the installation editable, so you can seamlessly switch to a later `acados` version and make changes in the Python interface yourself.

3. Add the path to the compiled shared libraries `libacados.so, libblasfeo.so, libhpipm.so` to `LD_LIBRARY_PATH` (default path is `<acados_root/lib>`) by running:
    ```bash
    export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:"<acados_root>/lib"
    export ACADOS_SOURCE_DIR="<acados_root>"
    ```
    NOTE: On MacOS `DYLD_LIBRARY_PATH` should be used instead of `LD_LIBRARY_PATH`.
    Hint: you can add these lines to your `.bashrc`/`.zshrc`.

4. Run a Python example to check that everything works.
    We suggest to get started with the example
    `<acados_root>/examples/acados_python/getting_started/minimal_example_ocp.py`.
    The example has to be run from the folder in which it is located.

5. Optional: Can be done automatically through the interface:
    In order to be able to successfully render C code templates, you need to download the `t_renderer` binaries for your platform from <https://github.com/acados/tera_renderer/releases/> and place them in `<acados_root>/bin`
    Please strip the version, platform and architecture from the binaries (e.g.`t_renderer-V-P-A -> t_renderer`).
    On Linux/MacOS, you might need to make `t_renderer` executable.
    On Windows, make sure you append `.exe` extension to the end (`t_renderer.exe`).
    Run `export ACADOS_SOURCE_DIR=<acados_root>` such that the location of acados will be known to the Python package at run time.

6. Optional: Set `code_gen_options.acados_lib_path`, `code_gen_options.acados_include_path`.
    If you want the generated Makefile to refer to a specific path (e.g. when cross-compiling or compiling from a location different from the one where you generate the C code), you will have to set these paths accordingly in the generating Python code.

### Windows 10+ (WSL) and VSCode

#### Virtual Environment

Follow the installation instructions above, using a virtual environment.

#### Connect to VS-Code

- Install VS-Code on Windows

- Install the [Remote Development Extension](https://marketplace.visualstudio.com/items?itemName=ms-vscode-remote.vscode-remote-extensionpack).

- Inside the WSL Ubuntu shell run

```bash
code .
```

to start VS-Code in the current folder.

- Select the created virtual environment as Python interpreter.

### Windows

The Python interface of acados can run natively under Windows using the CMake process.
Take a look at the [CMake installation instructions for Workflow with Microsoft Visual C Compiler (MSVC)](../installation/index.html#workflow-with-microsoft-visual-c-compiler-msvc).
We suggest getting started with the example
`<acados_root>/examples/acados_python/getting_started/minimal_example_ocp_cmake.py`. It uses CMake instead of Make by providing an instance of the [CMakeBuilder class](#acados_template.builders.CMakeBuilder) to the constructor of [`AcadosOcpSolver`](#acados_template.acados_ocp_solver.AcadosOcpSolver) or [`AcadosSimSolver`](#acados_template.acados_sim_solver.AcadosSimSolver). Depending on your Visual Studio Version the CMake generator might have to be adapted (see [`CMakeBuilder.generator`](#acados_template.builders.CMakeBuilder.generator)).

## Overview
The following image shows an overview of the available classes in the `acados` Python interface and their dependencies.
``` eval_rst
.. graphviz:: py_acados_classes.dot
    :name: sphinx.ext.graphviz.pyclasses
    :caption: Python API classes overview
    :alt: Overview of acados Python classes
    :align: center
```

## `acados` OCP solver interface

The class [`AcadosOcp`](#acados_template.acados_ocp.AcadosOcp) can be used to formulate optimal control problems (OCP), for which an `acados` solver ([`AcadosOcpSolver`](#acados_template.acados_ocp_solver.AcadosOcpSolver)) can be created.

The interface to interact with the `acados` OCP solver in C is based on [ctypes](https://cython.org/).

Additionally, there is the option to use a Cython based wrapper around the C part.
This offers faster interaction with the solver, because getter and setter calls, which include shape checking are done in compiled C code.
The cython based wrapper is called [`AcadosOcpSolverCython`](#acados_template.acados_ocp_solver.AcadosOcpSolverCython) and was added in [PR #791](https://github.com/acados/acados/pull/791).
`AcadosOcpSolverCython` and `AcadosOcpSolver` offer the same functionality and equivalent behavior is ensured in CI tests.


### `AcadosOcpSolver`
``` eval_rst
.. automodule:: acados_template.acados_ocp_solver
    :members:
    :private-members:
    :exclude-members: make_ocp_dims_consistent
```

### `AcadosOcp`
``` eval_rst
.. automodule:: acados_template.acados_ocp
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosOcpCost`
``` eval_rst
.. automodule:: acados_template.acados_ocp_cost
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosOcpConstraints`
``` eval_rst
.. automodule:: acados_template.acados_ocp_constraints
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosOcpOptions`
``` eval_rst
.. automodule:: acados_template.acados_ocp_options
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosOcpDims`
``` eval_rst
.. automodule:: acados_template.acados_dims
    :members: AcadosOcpDims
    :private-members:
    :exclude-members:
```

### OCP iterate classes
``` eval_rst
.. automodule:: acados_template.acados_ocp_iterate
    :members:
    :private-members:
    :exclude-members:
```


### `AcadosModel`
``` eval_rst
.. automodule:: acados_template.acados_model
    :members: AcadosModel
    :private-members:
    :exclude-members:
```


### `ZoroDescription`
``` eval_rst
.. automodule:: acados_template.zoro_description
    :members: ZoroDescription
    :private-members:
    :exclude-members:
```

### `Gnsf` structured dynamic system
``` eval_rst
.. automodule:: acados_template.gnsf
    :members:
    :private-members:
    :exclude-members:
```

### Simulink options
``` eval_rst
.. automodule:: acados_template.acados_simulink_opts
    :members:
    :private-members:
    :exclude-members:
```

### `acados` multi-phase OCP
Advanced feature interface to formulate multi-phase OCPs.

``` eval_rst
.. automodule:: acados_template.acados_multiphase_ocp
    :members:
    :private-members:
    :exclude-members:
```

## `acados` CasADi-based OCP/QP interface
Alternative solver backend built directly on CasADi, without generating C code.

### `AcadosCasadiOcp`
``` eval_rst
.. automodule:: acados_template.acados_casadi_ocp
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosCasadiOcpSolver`
``` eval_rst
.. automodule:: acados_template.acados_casadi_ocp_solver
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosCasadiOcpQp`
``` eval_rst
.. automodule:: acados_template.acados_casadi_ocp_qp
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosCasadiOcpQpSolver`
``` eval_rst
.. automodule:: acados_template.acados_casadi_ocp_qp_solver
    :members:
    :private-members:
    :exclude-members:
```

## Native fatrop OCP solver
[`AcadosFatropOcpSolver`](#acados_template.acados_fatrop_ocp_solver.AcadosFatropOcpSolver) is an `AcadosOcpSolver` that solves the OCP with [fatrop](https://github.com/meco-group/fatrop) instead of the acados NLP solver.
fatrop's NLP interface is implemented on top of the acados NLP modules, so the OCP is evaluated by the same code as in the acados SQP, and setting data and getting the solution work as for `AcadosOcpSolver`.
Multi-phase OCPs (`AcadosMultiphaseOcp`) are supported, including transition stages between phases with different state dimensions.
It needs fatrop built against the BLASFEO of acados: configure acados with `-DACADOS_WITH_FATROP=ON` (after `git submodule update --init external/fatrop`), which installs fatrop with acados, where it is found by default.
Another fatrop installation can be used by passing `fatrop_dir` (the directory containing `fatropConfig.cmake`), setting the environment variable `FATROP_DIR` or adding its install prefix to `CMAKE_PREFIX_PATH`; it has to be a static library built against the BLASFEO of acados.

### `AcadosFatropOcpSolver`
``` eval_rst
.. automodule:: acados_template.acados_fatrop_ocp_solver
    :members:
    :private-members:
    :exclude-members:
```

## Mixed-integer OCP solver
[`AcadosMixedIntegerOcpSolver`](#acados_template.acados_miocp_solver.AcadosMixedIntegerOcpSolver) is an `AcadosOcpSolver` for OCPs with binary inputs, which are declared via `ocp.constraints.idxbinu`.
Minimum and maximum up- and downtimes ([`DwellTime`](#acados_template.acados_miocp_solver.DwellTime)) and switching penalties ([`SwitchingPenalty`](#acados_template.acados_miocp_solver.SwitchingPenalty)) can be specified for each binary input.
The solver reformulates the OCP accordingly and solves one mixed-integer QP per call to `solve`.
It requires the QP solver `PARTIAL_CONDENSING_DAQP`.
Examples can be found in [`examples/acados_python/minmpc`](https://github.com/acados/acados/tree/main/examples/acados_python/minmpc) and [`examples/acados_python/parallel_chillers`](https://github.com/acados/acados/tree/main/examples/acados_python/parallel_chillers).

### `AcadosMixedIntegerOcpSolver`
``` eval_rst
.. automodule:: acados_template.acados_miocp_solver
    :members:
    :exclude-members:
```


## `acados` integrator interface

The class [`AcadosSim`](#acados_template.acados_sim.AcadosSim) can be used to formulate a simulation problem, for which an acados integrator, [`AcadosSimSolver`](#acados_template.acados_sim_solver.AcadosSimSolver), can be created.
The interface to interact with the acados integrator in C is based on ctypes.


### `AcadosSim`
``` eval_rst
.. automodule:: acados_template.acados_sim
    :members: AcadosSim
    :private-members:
    :exclude-members:
```

### `AcadosSimSolver`
``` eval_rst
.. automodule:: acados_template.acados_sim_solver
    :members:
    :private-members:
    :exclude-members: make_ocp_dims_consistent
```

### `AcadosSimOptions`
``` eval_rst
.. automodule:: acados_template.acados_sim
    :members: AcadosSimOptions
    :private-members:
    :exclude-members: make_ocp_dims_consistent
```

### `AcadosSimDims`
``` eval_rst
.. automodule:: acados_template.acados_dims
    :members: AcadosSimDims
    :private-members:
    :exclude-members: make_ocp_dims_consistent
```


## Builders
The default builder for `acados` is `make` using a `Makefile` generated by `acados`.
If cross-platform compatibility is required `CMake` can be used to build the binaries required by the solvers.
``` eval_rst
.. automodule:: acados_template.builders
    :members:
    :exclude-members:
```




## `acados` QP interface

### `AcadosOcpQp`
``` eval_rst
.. automodule:: acados_template.acados_ocp_qp
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosOcpQpSolver`
``` eval_rst
.. automodule:: acados_template.acados_ocp_qp_solver
    :members:
    :private-members:
    :exclude-members:
```


## Batch solvers

### `AcadosOcpBatchSolver`
``` eval_rst
.. automodule:: acados_template.acados_ocp_batch_solver
    :members:
    :private-members:
    :exclude-members:
```

### `AcadosSimBatchSolver`
``` eval_rst
.. automodule:: acados_template.acados_sim_batch_solver
    :members:
    :private-members:
    :exclude-members:
```

## Code generation options
``` eval_rst
.. automodule:: acados_template.acados_code_gen_options
    :members:
    :private-members:
    :exclude-members:
```

## Parameter manager
``` eval_rst
.. automodule:: acados_template.acados_param_manager
    :members:
    :private-members:
    :exclude-members:
```


## Utilities

### MPC utilities
``` eval_rst
.. automodule:: acados_template.mpc_utils
    :members:
    :exclude-members:
```

### Penalty utilities
``` eval_rst
.. automodule:: acados_template.penalty_utils
    :members:
    :exclude-members:
```

### Plotting utilities
``` eval_rst
.. automodule:: acados_template.plot_utils
    :members:
    :exclude-members:
```