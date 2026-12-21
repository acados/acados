#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from deprecated.sphinx import deprecated
import warnings, inspect
import numpy as np


def _dims_to_string(dims, fields=None, header=None):
    if fields is None:
        fields = tuple(
            name for name, value in inspect.getmembers(type(dims))
            if isinstance(value, property) and name != "N"
        )

    lines = [header if header is not None else f"{type(dims).__name__}:"]
    for field in fields:
        value = getattr(dims, field)
        if isinstance(value, np.ndarray):
            value = np.array2string(value, separator=", ")
        else:
            value = repr(value)
        lines.append(f"  {field}: {value}")
    return "\n".join(lines)


class AcadosOcpQpDims:
    """
    Class containing the dimensions of an OCP-structured QP problem.
    """
    def __init__(self, N: int):
        self.__N = N
        self.__nx = np.zeros((N + 1,), dtype=int)
        self.__nu = np.zeros((N + 1,), dtype=int)
        self.__nbx = np.zeros((N + 1,), dtype=int)
        self.__nbu = np.zeros((N + 1,), dtype=int)
        self.__nb = np.zeros((N + 1,), dtype=int)
        self.__ng = np.zeros((N + 1,), dtype=int)
        self.__ns = np.zeros((N + 1,), dtype=int)
        self.__nbxe = np.zeros((N + 1,), dtype=int)

    @property
    def N(self):
        return self.__N

    @N.setter
    def N(self, N):
        self.__N = N

    @property
    def nx(self):
        return self.__nx

    @nx.setter
    def nx(self, value):
        self.__nx = value

    @property
    def nu(self):
        return self.__nu

    @nu.setter
    def nu(self, value):
        self.__nu = value

    @property
    def nbx(self):
        return self.__nbx

    @nbx.setter
    def nbx(self, value):
        self.__nbx = value

    @property
    def nbu(self):
        return self.__nbu

    @nbu.setter
    def nbu(self, value):
        self.__nbu = value

    @property
    def nb(self):
        return self.__nb

    @nb.setter
    def nb(self, value):
        self.__nb = value

    @property
    def ng(self):
        return self.__ng

    @ng.setter
    def ng(self, value):
        self.__ng = value

    @property
    def ns(self):
        return self.__ns

    @ns.setter
    def ns(self, value):
        self.__ns = value

    @property
    def nbxe(self):
        return self.__nbxe

    @nbxe.setter
    def nbxe(self, value):
        self.__nbxe = value

    def __str__(self) -> str:
        return _dims_to_string(
            self,
            header=f"{type(self).__name__}(N={self.N})",
        )

    def __repr__(self) -> str:
        return str(self)

def check_int_value(name, value, *, positive=False, nonnegative=False):
    if not isinstance(value, int):
        raise TypeError(f"Invalid {name} value: expected an integer, got {type(value).__name__}.")
    if positive and value <= 0:
        raise ValueError(f"Invalid {name} value: expected a positive integer, got {value}.")
    if nonnegative and value < 0:
        raise ValueError(f"Invalid {name} value: expected a nonnegative integer, got {value}.")


class AcadosSimDims:
    """
    Class containing the dimensions of the model to be simulated.
    """
    def __init__(self):
        self.__nx = None
        self.__nu = None
        self.__nz = 0
        self.__np = 0

    @property
    def nx(self):
        """:math:`n_x` - number of states. Type: int > 0"""
        return self.__nx

    @nx.setter
    def nx(self, nx):
        check_int_value("nx", nx, positive=True)
        self.__nx = nx

    @property
    def nz(self):
        """:math:`n_z` - number of algebraic variables. Type: int >= 0"""
        return self.__nz

    @nz.setter
    def nz(self, nz):
        check_int_value("nz", nz, nonnegative=True)
        self.__nz = nz

    @property
    def nu(self):
        """:math:`n_u` - number of inputs. Type: int >= 0"""
        return self.__nu

    @nu.setter
    def nu(self, nu):
        check_int_value("nu", nu, nonnegative=True)
        self.__nu = nu

    @property
    def np(self):
        """:math:`n_p` - number of parameters. Type: int >= 0"""
        return self.__np

    @np.setter
    def np(self, np):
        check_int_value("np", np, nonnegative=True)
        self.__np = np

    def __str__(self) -> str:
        return _dims_to_string(self)

    def __repr__(self) -> str:
        return str(self)



class AcadosOcpDims:
    """
    Class containing the dimensions of the optimal control problem.
    """
    def __init__(self):
        # number of shooting intervals
        self.__N = None
        # model
        self.__nx = None
        self.__nu = None
        self.__nz = 0
        self.__np = 0
        self.__nx_next = None

        self.__nx_cont = None
        self.__nu_cont = None
        self.__nx_discr = None

        # cost
        self.__ny = 0
        self.__ny_0 = 0
        self.__ny_e = 0
        # bounds
        self.__nbu = 0
        self.__nbx = 0
        self.__nbx_0 = 0
        self.__nbx_e = 0
        # nonlinear constraints
        self.__nh = 0
        self.__nh_0 = 0
        self.__nh_e = 0
        self.__nr = 0
        self.__nr_0 = 0
        self.__nr_e = 0
        self.__nphi = 0
        self.__nphi_0 = 0
        self.__nphi_e = 0
        # general linear constraints
        self.__ng = 0
        self.__ng_e = 0
        # soft constraints
        self.__nsbx = 0
        self.__nsbx_e = 0
        self.__nsbu = 0
        self.__nsh = 0
        self.__nsh_0 = 0
        self.__nsh_e = 0
        self.__nsphi = 0
        self.__nsphi_0 = 0
        self.__nsphi_e = 0
        self.__ns = 0
        self.__ns_0 = 0
        self.__ns_e = 0
        self.__nsg = 0
        self.__nsg_e = 0
        # equalities within x bounds
        self.__nbxe_0 = None
        # global parameters
        self.__np_global = 0
        self.__n_global_data = 0


    @property
    def nx(self):
        """:math:`n_x` - number of states.
        Type: int; default: None"""
        return self.__nx

    @nx.setter
    def nx(self, nx):
        check_int_value("nx", nx, positive=True)
        self.__nx = nx

    @property
    def nz(self):
        """:math:`n_z` - number of algebraic variables.
        Type: int; default: 0"""
        return self.__nz

    @nz.setter
    def nz(self, nz):
        check_int_value("nz", nz, nonnegative=True)
        self.__nz = nz

    @property
    def nu(self):
        """:math:`n_u` - number of inputs.
        Type: int; default: None"""
        return self.__nu

    @nu.setter
    def nu(self, nu):
        check_int_value("nu", nu, nonnegative=True)
        self.__nu = nu

    @property
    def np(self):
        """:math:`n_p` - number of parameters.
        Type: int; default: 0"""
        return self.__np

    @np.setter
    def np(self, np):
        check_int_value("np", np, nonnegative=True)
        self.__np = np

    @property
    def nx_next(self):
        r""":math:`n_{x, \text{next}}` - state dimension of next state.
        Type: int; default: None"""
        return self.__nx_next

    @nx_next.setter
    def nx_next(self, nx_next):
        check_int_value("nx_next", nx_next, positive=True)
        self.__nx_next = nx_next

    @property
    def nx_cont(self):
        r""":math:`n_{x, \text{cont}}` - number of continuous states.
        Only relevant for mixed continuous-discrete integrators. For other integrators, it is equal to nx.
        Type: int; default: None"""
        return self.__nx_cont

    @nx_cont.setter
    def nx_cont(self, nx_cont):
        check_int_value("nx_cont", nx_cont, nonnegative=True)
        self.__nx_cont = nx_cont

    @property
    def nu_cont(self):
        r""":math:`n_{u, \text{cont}}` - number of inputs to the continuous dynamics, including discrete states when needed.
        Only relevant for mixed continuous-discrete integrators. For other integrators, it is equal to nu.
        The continuous dynamics get (u, x_discr[:nu_cont - nu]) as controls: nu_cont - nu is the length of the
        shortest prefix of the discrete states that contains all discrete states the continuous dynamics depend on.
        If a gnsf_model is provided, nu_cont is the length of gnsf_model.u, which may contain a longer prefix.
        It takes values in [nu, nu + nx_discr].
        Type: int; default: None"""
        return self.__nu_cont

    @nu_cont.setter
    def nu_cont(self, nu_cont):
        check_int_value("nu_cont", nu_cont, nonnegative=True)
        self.__nu_cont = nu_cont

    @property
    def nx_discr(self):
        """:math:`n_{x, \text{discr}}` - number of discrete states.
        Only relevant for mixed continuous-discrete integrators. For other integrators, it is equal to nx.
        Type: int; default: None"""
        return self.__nx_discr

    @nx_discr.setter
    def nx_discr(self, nx_discr):
        check_int_value("nx_discr", nx_discr, nonnegative=True)
        self.__nx_discr = nx_discr

    @property
    def ny(self):
        """:math:`n_y` - number of residuals in Lagrange term.
        Type: int; default: 0"""
        return self.__ny

    @ny.setter
    def ny(self, ny):
        check_int_value("ny", ny, nonnegative=True)
        self.__ny = ny

    @property
    def ny_0(self):
        """:math:`n_{y}^0` - number of residuals in Mayer term.
        Type: int; default: 0"""
        return self.__ny_0

    @ny_0.setter
    def ny_0(self, ny_0):
        check_int_value("ny_0", ny_0, nonnegative=True)
        self.__ny_0 = ny_0

    @property
    def ny_e(self):
        """:math:`n_{y}^e` - number of residuals in Mayer term.
        Type: int; default: 0"""
        return self.__ny_e

    @ny_e.setter
    def ny_e(self, ny_e):
        check_int_value("ny_e", ny_e, nonnegative=True)
        self.__ny_e = ny_e

    @property
    def nh(self):
        """:math:`n_h` - number of nonlinear constraints.
        Type: int; default: 0"""
        return self.__nh

    @nh.setter
    def nh(self, nh):
        check_int_value("nh", nh, nonnegative=True)
        self.__nh = nh

    @property
    def nh_0(self):
        """:math:`n_{h}^e` - number of nonlinear constraints at initial shooting node.
        Type: int; default: 0"""
        return self.__nh_0

    @nh_0.setter
    def nh_0(self, nh_0):
        check_int_value("nh_0", nh_0, nonnegative=True)
        self.__nh_0 = nh_0

    @property
    def nh_e(self):
        """:math:`n_{h}^e` - number of nonlinear constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nh_e

    @nh_e.setter
    def nh_e(self, nh_e):
        check_int_value("nh_e", nh_e, nonnegative=True)
        self.__nh_e = nh_e

    @property
    def nr(self):
        r""":math:`n_{\pi}` - dimension of the image of the inner nonlinear function in positive definite constraints.
        Type: int; default: 0"""
        return self.__nr

    @nr.setter
    def nr(self, nr):
        check_int_value("nr", nr, nonnegative=True)
        self.__nr = nr

    @property
    def nr_e(self):
        r""":math:`n_{\pi}^e` - dimension of the image of the inner nonlinear function in positive definite constraints.
        Type: int; default: 0"""
        return self.__nr_e

    @nr_e.setter
    def nr_e(self, nr_e):
        check_int_value("nr_e", nr_e, nonnegative=True)
        self.__nr_e = nr_e

    @property
    def nr_0(self):
        r""":math:`n_{\pi}^0` - dimension of the image of the inner nonlinear function in positive definite constraints.
        Type: int; default: 0"""
        return self.__nr_0

    @nr_0.setter
    def nr_0(self, nr_0):
        check_int_value("nr_0", nr_0, nonnegative=True)
        self.__nr_0 = nr_0

    @property
    def nphi(self):
        r""":math:`n_{\phi}` - number of convex-over-nonlinear constraints.
        Type: int; default: 0"""
        return self.__nphi

    @nphi.setter
    def nphi(self, nphi):
        check_int_value("nphi", nphi, nonnegative=True)
        self.__nphi = nphi

    @property
    def nphi_0(self):
        r""":math:`n_{\phi}^0` - number of convex-over-nonlinear constraints at initial shooting node 0.
        Type: int; default: 0"""
        return self.__nphi_0

    @nphi_0.setter
    def nphi_0(self, nphi_0):
        check_int_value("nphi_0", nphi_0, nonnegative=True)
        self.__nphi_0 = nphi_0

    @property
    def nphi_e(self):
        r""":math:`n_{\phi}^e` - number of convex-over-nonlinear constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nphi_e

    @nphi_e.setter
    def nphi_e(self, nphi_e):
        check_int_value("nphi_e", nphi_e, nonnegative=True)
        self.__nphi_e = nphi_e

    @property
    def nbx(self):
        """:math:`n_{b_x}` - number of state bounds.
        Type: int; default: 0"""
        return self.__nbx

    @nbx.setter
    def nbx(self, nbx):
        check_int_value("nbx", nbx, nonnegative=True)
        self.__nbx = nbx

    @property
    def nbxe_0(self):
        """:math:`n_{be_{x0}}` - number of state bounds at initial shooting node that are equalities.
        Type: int; default: None"""
        return self.__nbxe_0

    @nbxe_0.setter
    def nbxe_0(self, nbxe_0):
        check_int_value("nbxe_0", nbxe_0, nonnegative=True)
        self.__nbxe_0 = nbxe_0

    @property
    def nbx_0(self):
        """:math:`n_{b_{x0}}` - number of state bounds for initial state.
        Type: int; default: 0"""
        return self.__nbx_0

    @nbx_0.setter
    def nbx_0(self, nbx_0):
        check_int_value("nbx_0", nbx_0, nonnegative=True)
        self.__nbx_0 = nbx_0

    @property
    def nbx_e(self):
        """:math:`n_{b_x}` - number of state bounds at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nbx_e

    @nbx_e.setter
    def nbx_e(self, nbx_e):
        check_int_value("nbx_e", nbx_e, nonnegative=True)
        self.__nbx_e = nbx_e

    @property
    def nbu(self):
        """:math:`n_{b_u}` - number of input bounds.
        Type: int; default: 0"""
        return self.__nbu

    @nbu.setter
    def nbu(self, nbu):
        check_int_value("nbu", nbu, nonnegative=True)
        self.__nbu = nbu

    @property
    def nsbx(self):
        """:math:`n_{{sb}_x}` - number of soft state bounds.
        Type: int; default: 0"""
        return self.__nsbx

    @nsbx.setter
    def nsbx(self, nsbx):
        check_int_value("nsbx", nsbx, nonnegative=True)
        self.__nsbx = nsbx

    @property
    def nsbx_e(self):
        """:math:`n_{{sb}^e_{x}}` - number of soft state bounds at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nsbx_e

    @nsbx_e.setter
    def nsbx_e(self, nsbx_e):
        check_int_value("nsbx_e", nsbx_e, nonnegative=True)
        self.__nsbx_e = nsbx_e

    @property
    def nsbu(self):
        """:math:`n_{{sb}_u}` - number of soft input bounds.
        Type: int; default: 0"""
        return self.__nsbu

    @nsbu.setter
    def nsbu(self, nsbu):
        check_int_value("nsbu", nsbu, nonnegative=True)
        self.__nsbu = nsbu

    @property
    def nsg(self):
        """:math:`n_{{sg}}` - number of soft general linear constraints.
        Type: int; default: 0"""
        return self.__nsg

    @nsg.setter
    def nsg(self, nsg):
        check_int_value("nsg", nsg, nonnegative=True)
        self.__nsg = nsg

    @property
    def nsg_e(self):
        """:math:`n_{{sg}^e}` - number of soft general linear constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nsg_e

    @nsg_e.setter
    def nsg_e(self, nsg_e):
        check_int_value("nsg_e", nsg_e, nonnegative=True)
        self.__nsg_e = nsg_e

    @property
    def nsh_0(self):
        """:math:`n_{{sh}}^0` - number of soft nonlinear constraints at shooting node 0.
        Type: int; default: 0"""
        return self.__nsh_0

    @nsh_0.setter
    def nsh_0(self, nsh_0):
        check_int_value("nsh_0", nsh_0, nonnegative=True)
        self.__nsh_0 = nsh_0

    @property
    def nsh(self):
        """:math:`n_{{sh}}` - number of soft nonlinear constraints.
        Type: int; default: 0"""
        return self.__nsh

    @nsh.setter
    def nsh(self, nsh):
        check_int_value("nsh", nsh, nonnegative=True)
        self.__nsh = nsh

    @property
    def nsh_e(self):
        """:math:`n_{{sh}}^e` - number of soft nonlinear constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nsh_e

    @nsh_e.setter
    def nsh_e(self, nsh_e):
        check_int_value("nsh_e", nsh_e, nonnegative=True)
        self.__nsh_e = nsh_e

    @property
    def nsphi_0(self):
        r""":math:`n_{{s\phi}^0}` - number of soft convex-over-nonlinear constraints at shooting node 0.
        Type: int; default: 0"""
        return self.__nsphi_0

    @nsphi_0.setter
    def nsphi_0(self, nsphi_0):
        check_int_value("nsphi_0", nsphi_0, nonnegative=True)
        self.__nsphi_0 = nsphi_0

    @property
    def nsphi(self):
        r""":math:`n_{{s\phi}}` - number of soft convex-over-nonlinear constraints.
        Type: int; default: 0"""
        return self.__nsphi

    @nsphi.setter
    def nsphi(self, nsphi):
        check_int_value("nsphi", nsphi, nonnegative=True)
        self.__nsphi = nsphi

    @property
    def nsphi_e(self):
        r""":math:`n_{{s\phi}^e}` - number of soft convex-over-nonlinear constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__nsphi_e

    @nsphi_e.setter
    def nsphi_e(self, nsphi_e):
        check_int_value("nsphi_e", nsphi_e, nonnegative=True)
        self.__nsphi_e = nsphi_e

    @property
    def ns_0(self):
        """:math:`n_{s}^0` - total number of slacks at shooting node 0.
        Type: int; default: 0"""
        return self.__ns_0

    @ns_0.setter
    def ns_0(self, ns_0):
        check_int_value("ns_0", ns_0, nonnegative=True)
        self.__ns_0 = ns_0

    @property
    def ns(self):
        """:math:`n_{s}` - total number of slacks at stages (1, N-1).
        Type: int; default: 0"""
        return self.__ns

    @ns.setter
    def ns(self, ns):
        check_int_value("ns", ns, nonnegative=True)
        self.__ns = ns

    @property
    def ns_e(self):
        """:math:`n_{s}^e` - total number of slacks at terminal shooting node N.
        Type: int; default: 0"""
        return self.__ns_e

    @ns_e.setter
    def ns_e(self, ns_e):
        check_int_value("ns_e", ns_e, nonnegative=True)
        self.__ns_e = ns_e

    @property
    def ng(self):
        """:math:`n_{g}` - number of general polytopic constraints.
        Type: int; default: 0"""
        return self.__ng

    @ng.setter
    def ng(self, ng):
        check_int_value("ng", ng, nonnegative=True)
        self.__ng = ng

    @property
    def ng_e(self):
        """:math:`n_{g}^e` - number of general polytopic constraints at terminal shooting node N.
        Type: int; default: 0"""
        return self.__ng_e

    @ng_e.setter
    def ng_e(self, ng_e):
        check_int_value("ng_e", ng_e, nonnegative=True)
        self.__ng_e = ng_e

    @property
    def np_global(self):
        """number of global parameters p_global; default: 0"""
        return self.__np_global

    @np_global.setter
    def np_global(self, np_global):
        check_int_value("np_global", np_global, nonnegative=True)
        self.__np_global = np_global

    @property
    def n_global_data(self):
        """size of global_data; expressions that only depend on p_global; detected automatically during code generation.
        Type: int; default: 0"""
        return self.__n_global_data

    @n_global_data.setter
    def n_global_data(self, n_global_data):
        check_int_value("n_global_data", n_global_data, nonnegative=True)
        self.__n_global_data = n_global_data

    @property
    @deprecated(version="0.4.0", reason="Use `ocp.solver_options.N` instead.")
    def N(self):
        """
        :math:`N` - Number of shooting intervals.
        Type: int; default: None"""
        return self.__N

    @N.setter
    def N(self, N):
        check_int_value("N", N, nonnegative=True)
        self.__N = N

    @classmethod
    def from_dict(cls, dict):
        """
        Load all properties from a given dictionary (obtained from loading a generated json).
        Values that correspond to the empty list are ignored.
        """

        dims = cls()

        # loop over all properties
        for attr, _ in inspect.getmembers(type(dims), lambda v: isinstance(v, property)):

            value = dict.get(attr)

            if value is None:
                warnings.warn(f"Attribute {attr} not in dictionary.")
            else:
                try:
                    # check whether value is not the empty list
                    if not (isinstance(value, list) and not value):
                        setattr(dims, attr, value)
                except Exception as e:
                    Exception("Failed to load attribute {attr} from dictionary:\n" + repr(e))

        return dims

    def __str__(self) -> str:
        return _dims_to_string(self)

    def __repr__(self) -> str:
        return str(self)
