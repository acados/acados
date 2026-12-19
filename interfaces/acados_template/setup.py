#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from setuptools import setup, find_packages

import sys
print(sys.version_info)

if sys.version_info < (3,8):
    sys.exit('Python version 3.8 or later required. Exiting.')

setup(name='acados_template',
    version='0.5.1',
    python_requires='>=3.8',
    description='A templating framework for acados',
    url='http://github.com/acados/acados',
    author='The acados authors.',
    maintainer="The acados authors.",
    license='BSD 2-Clause',
    packages = find_packages(),
    include_package_data = True,
    setup_requires=['setuptools_scm'],
    use_scm_version={
      "fallback_version": "0.1-local",
      "root": "../..",
      "relative_to": __file__
    },
    install_requires=[
       'numpy',
       'scipy',
       'casadi<=3.8.1',
       'matplotlib',
       'cython',
       'Deprecated',
    ],
    extras_require={
        'test': ['pytest'],
    },
    package_data={'': [
        'c_templates_tera/CMakeLists.in.txt',
        'c_templates_tera/Makefile.in',
        'c_templates_tera/acados_sim_solver.in.c',
        'c_templates_tera/acados_sim_solver.in.h',
        'c_templates_tera/acados_sim_solver.in.pxd',
        'c_templates_tera/acados_solver.in.c',
        'c_templates_tera/acados_solver.in.h',
        'c_templates_tera/acados_solver.in.pxd',
        'c_templates_tera/constraints.in.h',
        'c_templates_tera/cost.in.h',
        'c_templates_tera/main.in.c',
        'c_templates_tera/common/opts_set_common.in.c',
        'c_templates_tera/main_sim.in.c',
        'c_templates_tera/model.in.h',
        'c_templates_tera/p_global_precompute_fun.in.h',
        'c_templates_tera/acados_multi_solver.in.c',
        'c_templates_tera/acados_multi_solver.in.h',
        'c_templates_tera/multi_Makefile.in',
        'c_templates_tera/multi_CMakeLists.in.txt',
        'c_templates_tera/main_multi.in.c',
        'c_templates_tera/fatrop/CMakeLists.txt',
        'c_templates_tera/fatrop/acados_fatrop_adapter.cpp',
        'c_templates_tera/matlab_templates/acados_mex_create.in.c',
        'c_templates_tera/matlab_templates/acados_mex_free.in.c',
        'c_templates_tera/matlab_templates/acados_mex_set.in.c',
        'c_templates_tera/matlab_templates/acados_mex_solve.in.c',
        'c_templates_tera/matlab_templates/acados_sim_solver_sfun.in.c',
        'c_templates_tera/matlab_templates/acados_solver_sfun.in.c',
        'c_templates_tera/matlab_templates/make_mex.in.m',
        'c_templates_tera/matlab_templates/make_sfun.in.m',
        'c_templates_tera/matlab_templates/make_sfun_sim.in.m',
        'c_templates_tera/matlab_templates/mex_solver.in.m',
        'custom_update_templates/custom_update_function_zoro_template.in.c',
        'custom_update_templates/custom_update_function_zoro_template.in.h',
        'c_templates_tera/common/casadi_declarations.in.h',
        ]},
    zip_safe=False
)
