#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


from acados_template import AcadosModel, AcadosOcpDims, AcadosSimDims
import numpy as np
import casadi as ca
from typing import Tuple, Union, List
import inspect, warnings

from .utils import casadi_length, is_empty, print_casadi_expression, cast_to_2d_nparray, cast_to_1d_nparray


class GnsfDims():

    def __init__(self, nx1: int, nz1: int, nuhat: int, ny: int, nout: int):

        self.__nx1 = nx1
        self.__nz1 = nz1
        self.__nuhat = nuhat
        self.__ny = ny
        self.__nout = nout

    @property
    def nx1(self):
        """GNSF: Dimension nx1."""
        return self.__nx1

    @property
    def nz1(self):
        """GNSF: Dimension nz1."""
        return self.__nz1

    @property
    def nuhat(self):
        """GNSF: Dimension nuhat."""
        return self.__nuhat

    @property
    def ny(self):
        """GNSF: Dimension ny."""
        return self.__ny

    @property
    def nout(self):
        """GNSF: Dimension nout."""
        return self.__nout

class GnsfModel():
    """
    Generalized Nonlinear Static Feedback (GNSF) model structure.

    This class represents the structured dynamic system formulation given by the
    Generalized Nonlinear Static Feedback structure (GNSF).

    The formulation couples two subsystems:

    - (i) a nonlinear static-feedback (NSF) type subsystem::

          E [x1dot; z1] = A x1 + B u + C φ(L_x x1 + L_xdot x1dot + L_z z1, L_u u) + c

    - (ii) a linear output system (LO)::

          E_LO [x2dot; z2] = A_LO x2 + B_LO u + f_LO(x1, x1dot, z1, u) + c_LO

    Differential states are partitioned as:

        x = [x1; x2]

    Algebraic variables are partitioned as:

        z = [z1; z2]

    φ(·) denotes the nonlinear static-feedback function, and f_LO(·) denotes the
    nonlinearity and linear-output function evaluated in the LO subsystem.
    L_x, L_xdot, L_z, and L_u are linear input maps characterizing the affine
    argument structure of φ(·). A, B, C, E, and c are constant system matrices
    and vectors for the NSF subsystem; A_LO, E_LO, B_LO, and c_LO correspond to
    the LO subsystem.
    """

    def __init__(self,
                x: Union[ca.SX, ca.MX],
                u: Union[ca.SX, ca.MX],
                z: Union[ca.SX, ca.MX],
                xdot: Union[ca.SX, ca.MX],
                p: Union[ca.SX, ca.MX],
                p_global: Union[ca.SX, ca.MX],
                y: Union[ca.SX, ca.MX],
                uhat: Union[ca.SX, ca.MX],
                phi: Union[ca.SX, ca.MX],
                f_LO: Union[ca.SX, ca.MX],
                A: np.ndarray,
                B: np.ndarray,
                C: np.ndarray,
                E: np.ndarray,
                A_LO: np.ndarray,
                c: np.ndarray,
                E_LO: np.ndarray,
                B_LO: np.ndarray,
                c_LO: np.ndarray,
                idx_perm_x: np.ndarray,
                idx_perm_z: np.ndarray,
                ):

        # symbolics
        self.__x = x
        self.__u = u
        self.__z = z
        self.__xdot = xdot
        self.__p = p
        self.__p_global = p_global

        # expressions
        self.__y = y
        self.__uhat = uhat
        self.__phi = phi
        self.__f_LO = f_LO

        # matrices and vectors
        self.__A = cast_to_2d_nparray(A, "A")
        self.__B = cast_to_2d_nparray(B, "B")
        self.__C = cast_to_2d_nparray(C, "C")
        self.__E = cast_to_2d_nparray(E, "E")
        self.__A_LO = cast_to_2d_nparray(A_LO, "A_LO")
        self.__c = cast_to_1d_nparray(c, "c")
        self.__E_LO = cast_to_2d_nparray(E_LO, "E_LO")
        self.__B_LO = cast_to_2d_nparray(B_LO, "B_LO")
        self.__c_LO = cast_to_2d_nparray(c_LO, "c_LO")

        self.__idx_perm_x = idx_perm_x
        self.__idx_perm_z = idx_perm_z

        # everything below will be detected
        self.__x1 = None
        self.__z1 = None
        self.__x1dot = None

        self.__L_x = None
        self.__L_xdot = None
        self.__L_u = None
        self.__L_z = None

        self.__purely_linear = None
        self.__nontrivial_f_LO = None

        self.__dims = None

        self._detect_dims()
        self._make_consistent()

    @property
    def x(self):
        """Symbolic state vector x (CasADi SX/MX)."""
        return self.__x

    @property
    def u(self):
        """Symbolic control vector u (CasADi SX/MX)."""
        return self.__u

    @property
    def z(self):
        """Symbolic algebraic variable vector z (CasADi SX/MX)."""
        return self.__z

    @property
    def xdot(self):
        """Symbolic state derivative vector xdot (CasADi SX/MX)."""
        return self.__xdot

    @property
    def p(self):
        """Symbolic parameter vector p (CasADi SX/MX)."""
        return self.__p

    @property
    def p_global(self):
        """Symbolic global parameter vector p_global (CasADi SX/MX)."""
        return self.__p_global

    @property
    def y(self):
        """Symbolic expression y used as input to the static nonlinearity φ(·)."""
        return self.__y

    @property
    def uhat(self):
        """Symbolic expression uhat = L_u * u used as input to φ(·)."""
        return self.__uhat

    @property
    def x1(self):
        """Symbolic subvector x1 (CasADi SX/MX) of differential states used in the NSF subsystem."""
        return self.__x1

    @property
    def z1(self):
        """Symbolic subvector z1 (CasADi SX/MX) of algebraic variables used in the NSF subsystem."""
        return self.__z1

    @property
    def x1dot(self):
        """Symbolic time-derivative of x1 (CasADi SX/MX)."""
        return self.__x1dot

    @property
    def phi(self):
        """Symbolic static nonlinearity φ(·) (CasADi SX/MX)."""
        return self.__phi

    @property
    def f_LO(self):
        """Symbolic nonlinear term f_LO(·) of the linear-output subsystem (CasADi SX/MX)."""
        return self.__f_LO

    @property
    def A(self):
        """
        Matrix A ∈ R^{(n_x1 + n_z1) x n_x1} of the NSF subsystem.
        Type: numpy.ndarray
        """
        return self.__A

    @property
    def B(self):
        """
        Matrix B ∈ R^{(n_x1 + n_z1) x n_u} of the NSF subsystem.
        Type: numpy.ndarray
        """
        return self.__B

    @property
    def C(self):
        """
        Matrix C ∈ R^{(n_x1 + n_z1) x n_out} selecting components of φ into the NSF equations.
        Type: numpy.ndarray
        """
        return self.__C

    @property
    def E(self):
        """
        Matrix E ∈ R^{(n_x1 + n_z1) x (n_x1 + n_z1)} multiplying [x1dot; z1] on the NSF left-hand side.
        Type: numpy.ndarray
        """
        return self.__E

    @property
    def L_x(self):
        """
        Linear input matrix L_x ∈ R^{n_y x n_x1} mapping x1 into y (input to φ).
        Type: numpy.ndarray
        """
        return self.__L_x

    @property
    def L_xdot(self):
        """
        Linear input matrix L_xdot ∈ R^{n_y x n_x1} mapping x1dot into y (input to φ).
        Type: numpy.ndarray
        """
        return self.__L_xdot

    @property
    def L_u(self):
        """
        Linear input matrix L_u ∈ R^{n_y x n_u} mapping u into uhat (input to φ).
        Type: numpy.ndarray
        """
        return self.__L_u

    @property
    def L_z(self):
        """
        Linear input matrix L_z ∈ R^{n_y x n_z1} mapping z1 into y (input to φ).
        Type: numpy.ndarray
        """
        return self.__L_z

    @property
    def A_LO(self):
        """Matrix A_LO of the linear-output (LO) subsystem (numpy.ndarray)."""
        return self.__A_LO

    @property
    def c(self):
        """
        Constant vector c ∈ R^{n_x1 + n_z1} appearing in the NSF subsystem.
        Type: numpy.ndarray
        """
        return self.__c

    @property
    def E_LO(self):
        """Matrix E_LO of the linear-output (LO) subsystem (numpy.ndarray)."""
        return self.__E_LO

    @property
    def B_LO(self):
        """Matrix B_LO of the linear-output (LO) subsystem (numpy.ndarray)."""
        return self.__B_LO

    @property
    def nontrivial_f_LO(self):
        """
        Boolean flag indicating whether f_LO contains a nontrivial nonlinear contribution.
        Type: bool
        """
        return self.__nontrivial_f_LO

    @property
    def purely_linear(self):
        """
        Boolean flag indicating whether the model contains no nonlinear φ(·) component.
        Type: bool
        """
        return self.__purely_linear

    @property
    def idx_perm_x(self):
        """
        Permutation / pivot indices for x-partitioning: ordering of states in the GNSF formulation.
        Type: numpy.ndarray or list-like
        """
        return self.__idx_perm_x

    @property
    def idx_perm_z(self):
        """
        Permutation / pivot indices for z-partitioning: ordering of algebraic variables in the GNSF formulation.
        Type: numpy.ndarray or list-like
        """
        return self.__idx_perm_z

    @property
    def c_LO(self):
        """Constant vector c_LO of the linear-output subsystem (numpy.ndarray)."""
        return self.__c_LO

    @property
    def dims(self):
        """Dimensions object describing sizes (nx1, nz1, nuhat, ny, nout) of the GNSF model (GnsfDims)."""
        return self.__dims


    def _detect_dims(self,):
        """
        Detect dimensions of GNSF model.
        """

        nx1 = self.A.shape[1]
        nz1 = self.A.shape[0] - nx1
        nuhat = self.uhat.rows()
        ny = self.y.rows()
        nout = self.C.shape[1]

        self.__dims = GnsfDims(nx1, nz1, nuhat, ny, nout)


    def _make_consistent(self,):
        """
        Make sure the GNSF model is consistent.
        """

        if isinstance(self.x, ca.MX):
            casadi_symbol = ca.MX.sym
        elif isinstance(self.x, ca.SX):
            casadi_symbol = ca.SX.sym
        # empty z
        if is_empty(self.z):
            self.__z = casadi_symbol("z", 0, 0)

        self.__x1 = self.x[self.idx_perm_x[:self.dims.nx1]]
        self.__x1dot = self.xdot[self.idx_perm_x[:self.dims.nx1]]
        if self.dims.nz1 > 0:
            self.__z1 = self.z[self.idx_perm_z[:self.dims.nz1]]
        else:
            self.__z1 = casadi_symbol("z1", 0, 0)

        # detect linear input system
        if not (ca.is_linear(self.y, self.x) and ca.is_linear(self.y, self.xdot) and ca.is_linear(self.y, self.z)):
            raise ValueError("y must be linear in x, xdot, z")

        if ca.depends_on(self.y, self.p) or ca.depends_on(self.y, self.p_global):
            raise ValueError("y must not depend on parameters.")

        if not (ca.is_linear(self.uhat, self.u)):
            raise ValueError("uhat must be linear in u")

        self.__L_x = ca.evalf(ca.jacobian(self.y, self.x1)).full()
        self.__L_xdot = ca.evalf(ca.jacobian(self.y, self.x1dot)).full()

        if not is_empty(self.z):
            self.__L_z = ca.evalf(ca.jacobian(self.y, self.z1)).full()
        else:
            self.__L_z = np.zeros((self.dims.ny, 0))
        self.__L_u = ca.evalf(ca.jacobian(self.uhat, self.u)).full()

        # detect flags
        # TODO refactor to use boolean
        if not is_empty(self.f_LO) and not self.f_LO.is_zero():
            self.__nontrivial_f_LO = 1
        else:
            self.__nontrivial_f_LO = 0


        if self.dims.nx1 == 0 and self.dims.nz1 == 0 and not self.nontrivial_f_LO:
            self.__purely_linear = 1
        else:
            self.__purely_linear = 0

        # dimension checks for consistency
        nx = casadi_length(self.x)
        nu = casadi_length(self.u)
        nz = casadi_length(self.z)

        nx1 = self.dims.nx1
        nz1 = self.dims.nz1
        nuhat = self.dims.nuhat
        ny = self.dims.ny
        nout = self.dims.nout

        nx2 = nx - nx1
        nz2 = nz - nz1

        if self.A.shape != (nx1 + nz1, nx1):
            raise ValueError(f"A shape mismatch: expected {(nx1 + nz1, nx1)}, got {self.A.shape}")
        if self.B.shape != (nx1 + nz1, nu):
            raise ValueError(f"B shape mismatch: expected {(nx1 + nz1, nu)}, got {self.B.shape}")
        if self.C.shape != (nx1 + nz1, nout):
            raise ValueError(f"C shape mismatch: expected {(nx1 + nz1, nout)}, got {self.C.shape}")
        if self.E.shape != (nx1 + nz1, nx1 + nz1):
            raise ValueError(f"E shape mismatch: expected {(nx1 + nz1, nx1 + nz1)}, got {self.E.shape}")
        if self.A_LO.shape != (nx2 + nz2, nx2):
            raise ValueError(f"A_LO shape mismatch: expected {(nx2 + nz2, nx2)}, got {self.A_LO.shape}")
        if self.E_LO.shape != (nx2 + nz2, nx2 + nz2):
            raise ValueError(f"E_LO shape mismatch: expected {(nx2 + nz2, nx2 + nz2)}, got {self.E_LO.shape}")
        if self.B_LO.shape != (nx2 + nz2, nu):
            raise ValueError(f"B_LO shape mismatch: expected {(nx2 + nz2, nu)}, got {self.B_LO.shape}")
        if self.c.shape != (nx1 + nz1,):
            raise ValueError(f"c shape mismatch: expected {(nx1 + nz1,)}, got {self.c.shape}")

        # permutations
        if self.idx_perm_x is not None:
            if len(self.idx_perm_x) != nx:
                raise ValueError(f"idx_perm_x length mismatch: expected {nx}, got {len(self.idx_perm_x)}")
        if self.idx_perm_z is not None:
            if len(self.idx_perm_z) != nz:
                raise ValueError(f"idx_perm_z length mismatch: expected {nz}, got {len(self.idx_perm_z)}")

        pass


    @classmethod
    def detect(cls, model: AcadosModel, dims: Union[AcadosOcpDims, AcadosSimDims]):
        """
        Detect GnsfModel from AcadosModel.
        """

        gnsf_model = cls()

        return gnsf_model


    def to_dict(self):
        """
        Convert GnsfModel to dictionary.

        Returns:
            dict: dictionary representation of GnsfModel
        """

        model_dict = {}

        for k, _ in inspect.getmembers(type(self), lambda v: isinstance(v, property)):
            v = getattr(self, k)
            if isinstance(v, (ca.SX, ca.MX)):
                model_dict[k] = repr(v) # only for debugging
            elif isinstance(v, GnsfDims):
                model_dict[k] = dict(getattr(self, k).__dict__)
            else:
                model_dict[k] = v

        model_dict['serialized_expressions'], model_dict['expression_names'] = self.serialize()

        return model_dict


    def serialize(self) -> Tuple[str, List[str]]:
        """
        Serialize the CasADi expressions.
        """

        serializer = ca.StringSerializer()
        expression_names = []

        for k, _ in inspect.getmembers(type(self), lambda v: isinstance(v, property)):
            v = getattr(self, k)
            if isinstance(v, (ca.SX, ca.MX)):
                serializer.pack(v)
                expression_names.append(k)

        return serializer.encode(), expression_names


    def deserialize(self, s: str, expression_names: list) -> None:
        """
        Deserialize the CasADi expressions.
        """

        deserializer = ca.StringDeserializer(s)

        for name in expression_names:
            setattr(self, name, deserializer.unpack())


    @classmethod
    def from_dict(cls, model_dict: dict) -> 'GnsfModel':
        """
        Create an GnsfModel from a dictionary.
        Values that correspond to the empty list are ignored.
        """

        model = cls()

        expression_names =  model_dict.get('expression_names')
        serialized_expressions = model_dict.get('serialized_expressions')

        if expression_names is None or serialized_expressions is None:
            raise ValueError("Dictionary does not contain serialized expressions.")

        # loop over all properties
        for attr, _ in inspect.getmembers(type(model), lambda v: isinstance(v, property)):

            value = model_dict.get(attr)

            # expressions are expected to be None
            if value is None and attr not in expression_names:
                warnings.warn(f"Attribute {attr} not in dictionary.")
            else:
                try:
                    # check whether value is not the empty list and not a CasADi symbol/expression
                    if not (isinstance(value, list) and not value) and not attr in expression_names:
                        setattr(model, attr, value)
                except Exception as e:
                    Exception("Failed to load attribute {attr} from dictionary:\n" + repr(e))

        model.deserialize(model_dict['serialized_expressions'], model_dict['expression_names'])

        return model



def check_reformulation(model, gnsf, print_info):

    ## Description:
    # this function takes the implicit ODE/ index-1 DAE and a gnsf structure
    # to evaluate both models at num_eval random points x0, x0dot, z0, u0
    # if for all points the relative error is <= TOL, the function will return::
    # 1, otherwise it will give an error.

    TOL = 1e-14
    num_eval = 10

    # get dimensions
    nx = gnsf["nx"]
    nu = gnsf["nu"]
    nz = gnsf["nz"]
    nx1 = gnsf["nx1"]
    nx2 = gnsf["nx2"]
    nz1 = gnsf["nz1"]
    n_out = gnsf["n_out"]

    # get model matrices
    A = gnsf["A"]
    B = gnsf["B"]
    C = gnsf["C"]
    E = gnsf["E"]
    c = gnsf["c"]

    L_x = gnsf["L_x"]
    L_xdot = gnsf["L_xdot"]
    L_z = gnsf["L_z"]
    L_u = gnsf["L_u"]

    A_LO = gnsf["A_LO"]
    E_LO = gnsf["E_LO"]
    B_LO = gnsf["B_LO"]
    c_LO = gnsf["c_LO"]

    I_x1 = range(nx1)
    I_x2 = range(nx1, nx)

    I_z1 = range(nz1)
    I_z2 = range(nz1, nz)

    idx_perm_f = gnsf["idx_perm_f"]

    # get casadi variables
    x = gnsf["x"]
    xdot = gnsf["xdot"]
    z = gnsf["z"]
    u = gnsf["u"]
    y = gnsf["y"]
    uhat = gnsf["uhat"]
    p = gnsf["p"]

    # create functions
    impl_dae_fun = ca.Function("impl_dae_fun", [x, xdot, u, z, p], [model.f_impl_expr])
    phi_fun = ca.Function("phi_fun", [y, uhat, p], [gnsf["phi_expr"]])
    f_lo_fun = ca.Function(
        "f_lo_fun", [x[range(nx1)], xdot[range(nx1)], z, u, p], [gnsf["f_lo_expr"]]
    )

    for i_check in range(num_eval):
        # generate random values
        x0 = np.random.rand(nx, 1)
        x0dot = np.random.rand(nx, 1)
        z0 = np.random.rand(nz, 1)
        u0 = np.random.rand(nu, 1)

        if gnsf["ny"] > 0:
            y0 = L_x @ x0[I_x1] + L_xdot @ x0dot[I_x1] + L_z @ z0[I_z1]
        else:
            y0 = []
        if gnsf["nuhat"] > 0:
            uhat0 = L_u @ u0
        else:
            uhat0 = []

        # eval functions
        p0 = np.random.rand(gnsf["np"], 1)
        f_impl_val = impl_dae_fun(x0, x0dot, u0, z0, p0).full()
        phi_val = phi_fun(y0, uhat0, p0)
        f_lo_val = f_lo_fun(x0[I_x1], x0dot[I_x1], z0[I_z1], u0, p0)

        f_impl_val = f_impl_val[idx_perm_f]
        # eval gnsf
        if n_out > 0:
            C_phi = C @ phi_val
        else:
            C_phi = np.zeros((nx1 + nz1, 1))
        try:
            gnsf_val1 = (
                A @ x0[I_x1] + B @ u0 + C_phi + c - E @ ca.vertcat(x0dot[I_x1], z0[I_z1])
            )
            # gnsf_1 = (A @ x[I_x1] + B @ u + C_phi + c - E @ ca.vertcat(xdot[I_x1], z[I_z1]))
        except:
            breakpoint()

        if nx2 > 0:  # eval LOS:
            gnsf_val2 = (
                A_LO @ x0[I_x2]
                + B_LO @ u0
                + c_LO
                + f_lo_val
                - E_LO @ ca.vertcat(x0dot[I_x2], z0[I_z2])
            )
            gnsf_val = ca.vertcat(gnsf_val1, gnsf_val2).full()
        else:
            gnsf_val = gnsf_val1.full()
        # compute error and check
        rel_error = np.linalg.norm(f_impl_val - gnsf_val) / np.linalg.norm(f_impl_val)

        if rel_error > TOL:
            print("transcription failed rel_error > TOL")
            abs_error = gnsf_val - f_impl_val
            # T = table(f_impl_val, gnsf_val, abs_error)
            # print(T)
            print("abs_error:", abs_error)
            #         error('transcription failed rel_error > TOL')
            #         check = 0
            breakpoint()

    if print_info:
        print(" ")
        print("model reformulation checked: relative error <= TOL = ", str(TOL))
        print(" ")
        check = 1
    ## helpful for debugging:
    # # use in calling function and compare
    # # compare f_impl(i) with gnsf_val1(i)
    #

    #     nx  = gnsf['nx']
    #     nu  = gnsf['nu']
    #     nz  = gnsf['nz']
    #     nx1 = gnsf['nx1']
    #     nx2 = gnsf['nx2']
    #
    #         A  = gnsf['A']
    #     B  = gnsf['B']
    #     C  = gnsf['C']
    #     E  = gnsf['E']
    #     c  = gnsf['c']
    #
    #     L_x    = gnsf['L_x']
    #     L_z    = gnsf['L_z']
    #     L_xdot = gnsf['L_xdot']
    #     L_u    = gnsf['L_u']
    #
    #     A_LO = gnsf['A_LO']
    #
    #     x0 = rand(nx, 1)
    #     x0dot = rand(nx, 1)
    #     z0 = rand(nz, 1)
    #     u0 = rand(nu, 1)
    #     I_x1 = range(nx1)
    #     I_x2 = nx1+range(nx)
    #
    #     y0 = L_x @ x0[I_x1] + L_xdot @ x0dot[I_x1] + L_z @ z0
    #     uhat0 = L_u @ u0
    #
    #     gnsf_val1 = (A @ x[I_x1] + B @ u + #         C @ phi_current + c) - E @ [xdot[I_x1] z]
    #     gnsf_val1 = gnsf_val1.ca.simplify()
    #
    # #     gnsf_val2 = A_LO @ x[I_x2] + gnsf['f_lo_fun'](x[I_x1], xdot[I_x1], z, u) - xdot[I_x2]
    #     gnsf_val2 =  A_LO @ x[I_x2] + gnsf['f_lo_fun'](x[I_x1], xdot[I_x1], z, u) - xdot[I_x2]
    #
    #
    #     gnsf_val = [gnsf_val1 gnsf_val2]
    #     gnsf_val = gnsf_val.ca.simplify()
    #     dyn_expr_f = dyn_expr_f.ca.simplify()

    return check


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def _banner(title: str, char: str = "*") -> None:
    line = char * (len(title) + 10)
    print()
    print(line)
    print(f"{char * 3}  {title}  {char * 3}")
    print(line)
    print()


def _head(vec, n: int):
    """First n entries of a CasADi vector (works for n == 0)."""
    return vec[list(range(n))]


def _select(vec, idx):
    """vec[idx] as a CasADi column; empty SX if idx is empty."""
    return vec[list(idx)] if len(idx) > 0 else ca.SX(0, 1)


def _is_identity_perm(perm, n: int) -> bool:
    return list(perm) == list(range(n))


def _has_full_rank_block(E, ind) -> bool:
    ind = list(ind)
    return len(ind) == 0 or np.linalg.matrix_rank(E[np.ix_(ind, ind)]) == len(ind)


# --------------------------------------------------------------------------- #
# main entry point
# --------------------------------------------------------------------------- #
def detect_gnsf_structure(
    model: AcadosModel,
    dims: Union[AcadosSimDims, AcadosOcpDims],
    print_info: bool = True,
    detect_LOS: bool = True,
    check_E_invertibility: bool = True,
):
    """
    Detect GNSF structure of an implicit ODE / index-1 DAE model.

    Takes a CasADi implicit model with expression f_impl in the symbolic
    variables x, xdot, u, z (and possibly parameters p), builds an equivalent
    GNSF reformulation (permuting x, z and f_impl if needed) and attaches the
    result to `model` (phi_fun, phi_fun_jac_y, phi_jac_y_uhat, gnsf_model).

    Args:
        print_info: print extensive information on the processing to the console.
        detect_LOS: try to move as many states as possible into the linear
            output system (LOS).
        check_E_invertibility: check that the main blocks of gnsf["E"] are
            invertible; if not, try to reformulate the model such that they are.
    """
    if not is_empty(model.p_global) and ca.depends_on(model.f_impl_expr, model.p_global):
        raise NotImplementedError("GNSF does not support global parameters")

    gnsf = determine_trivial_gnsf_transcription(model, dims, print_info)
    gnsf = detect_affine_terms_reduce_nonlinearity(gnsf, model, print_info)

    if detect_LOS:
        gnsf = reformulate_with_LOS(model, gnsf, print_info)

    if check_E_invertibility:
        gnsf = reformulate_with_invertible_E_mat(gnsf, model, print_info)

    gnsf["purely_linear"] = int(
        gnsf["nx1"] == 0 and gnsf["nz1"] == 0 and gnsf["nontrivial_f_LO"] == 0
    )

    structure_detection_print_summary(gnsf, model)
    check_reformulation(model, gnsf, print_info)

    _attach_gnsf_to_model(model, gnsf)


def _attach_gnsf_to_model(model: AcadosModel, gnsf: dict) -> None:
    """Copy the relevant fields of the gnsf dict to the model."""
    phi, y, uhat, p = gnsf["phi_expr"], gnsf["y"], gnsf["uhat"], gnsf["p"]

    jac_phi_y = ca.jacobian(phi, y)
    jac_phi_uhat = ca.jacobian(phi, uhat)

    model.phi_fun = ca.Function(f"{model.name}_gnsf_phi_fun", [y, uhat, p], [phi])
    model.phi_fun_jac_y = ca.Function(
        f"{model.name}_gnsf_phi_fun_jac_y", [y, uhat, p], [phi, jac_phi_y]
    )
    model.phi_jac_y_uhat = ca.Function(
        f"{model.name}_gnsf_phi_jac_y_uhat", [y, uhat, p], [jac_phi_y, jac_phi_uhat]
    )

    model.gnsf_model = GnsfModel(
        x=model.x,
        u=model.u,
        z=model.z,
        xdot=model.xdot,
        p=model.p,
        p_global=model.p_global,
        y=gnsf["y"],
        uhat=gnsf["uhat"],
        phi=gnsf["phi_expr"],
        f_LO=gnsf["f_lo_expr"],
        A=gnsf["A"],
        B=gnsf["B"],
        C=gnsf["C"],
        E=gnsf["E"],
        A_LO=gnsf["A_LO"],
        c=gnsf["c"],
        E_LO=gnsf["E_LO"],
        B_LO=gnsf["B_LO"],
        c_LO=gnsf["c_LO"],
        idx_perm_x=gnsf["idx_perm_x"],
        idx_perm_z=gnsf["idx_perm_z"],
    )


# --------------------------------------------------------------------------- #
# step 1: trivial transcription
# --------------------------------------------------------------------------- #
def determine_trivial_gnsf_transcription(
    model: AcadosModel, dims: Union[AcadosSimDims, AcadosOcpDims], print_info
):
    """
    Set up an equivalent GNSF model with empty linear output system and trivial
    model matrices (A, B, E, c = 0, C = I). No structure is exploited.
    """
    print("**************************************************")
    print(f"***      Restructuring {model.name} model    ")
    print("**************************************************")

    if not isinstance(model.x, ca.SX):
        raise TypeError("GNSF detection only works for SX CasADi type!")

    nx, nu, nz = dims.nx, dims.nu, dims.nz

    # avoid SX of size 0x1
    if nu == 0 or casadi_length(model.u) == 0:
        u, nu = ca.SX.sym("u", 0, 0), 0
    else:
        u = model.u
    z = ca.SX.sym("z", 0, 0) if nz == 0 else model.z

    gnsf = {
        "nx": nx, "nu": nu, "nz": nz, "np": dims.np,
        "nx1": nx, "nx2": 0, "nz1": nz, "nz2": 0,
        "nuhat": nu, "ny": 2 * nx + nz,
        "phi_expr": model.f_impl_expr,
        "A": np.zeros((nx + nz, nx)),
        "B": np.zeros((nx + nz, nu)),
        "E": np.zeros((nx + nz, nx + nz)),
        "c": np.zeros((nx + nz, 1)),
        "C": np.eye(nx + nz),
        "name": model.name,
        "x": model.x, "xdot": model.xdot, "z": z, "u": u, "p": model.p,
    }

    gnsf = determine_input_nonlinearity_function(gnsf)

    gnsf["A_LO"] = []
    gnsf["E_LO"] = []
    gnsf["B_LO"] = []
    gnsf["c_LO"] = []
    gnsf["f_lo_expr"] = []

    gnsf["idx_perm_x"] = list(range(nx))
    gnsf["idx_perm_z"] = list(range(nz))
    gnsf["idx_perm_f"] = list(range(nx + nz))

    gnsf["nontrivial_f_LO"] = 0

    check_reformulation(model, gnsf, print_info)
    if print_info:
        print("Success: Set up equivalent GNSF model with trivial matrices")
        print(" ")
        print("-----------------------------------------------------------")
        print(" ")
        print(f"reduced input ny    of phi from  {2 * nx + nz}   to  {gnsf['ny']}")
        print(f"reduced input nuhat of phi from  {nu}   to  {gnsf['nuhat']}")
        print("-----------------------------------------------------------")
    return gnsf


# --------------------------------------------------------------------------- #
# step 2: detect affine terms
# --------------------------------------------------------------------------- #
def _constant_jacobian(expr, var, var_label: str, print_info: bool):
    """
    Jacobian of `expr` w.r.t. `var` as numpy array. Entries that are not
    constant are set to zero (they stay in the nonlinearity).
    """
    n_expr, n_var = casadi_length(expr), casadi_length(var)
    jac = ca.jacobian(expr, var)
    J = np.zeros((n_expr, n_var))
    for ii in range(n_expr):
        for jj in range(n_var):
            entry = jac[ii, jj]
            if entry.is_constant():
                J[ii, jj] = float(ca.evalf(entry))
            elif print_info:
                print(f"phi({ii}) is nonlinear in {var_label}({jj}) = {var[jj].name()}")
                print(expr[ii])
                print("-----------------------------------------------------")
    return J


def _peel_affine_term(gnsf, model, var, var_label, key, negate, print_info):
    """
    Move the constant-jacobian part of phi w.r.t. `var` into gnsf[key]
    (phi <- phi - J @ var; gnsf[key] = J, or -J if `negate`).
    """
    n_nodes_current = ca.n_nodes(gnsf["phi_expr"])

    J = _constant_jacobian(gnsf["phi_expr"], var, var_label, print_info)
    gnsf[key] = -J if negate else J

    phi_next = ca.simplify(gnsf["phi_expr"] - J @ var)
    n_nodes_next = ca.n_nodes(phi_next)

    if print_info:
        print("\n")
        print(f"determined matrix {key}:")
        print(gnsf[key])
        print(f"reduced nonlinearity from  {n_nodes_current} to {n_nodes_next} nodes")

    gnsf["phi_expr"] = phi_next
    check_reformulation(model, gnsf, print_info)


def _peel_constant_term(gnsf, model, print_info):
    """Move the constant part of phi into gnsf["c"]."""
    n_nodes_current = ca.n_nodes(gnsf["phi_expr"])

    for ii in range(casadi_length(gnsf["phi_expr"])):
        fii = gnsf["phi_expr"][ii]
        if fii.is_constant():
            gnsf["c"][ii] = float(ca.evalf(fii))
        else:
            gnsf["c"][ii] = 0
            if print_info:
                print(f"phi({ii}) is NOT constant")
                print(fii)
                print("-----------------------------------------------------")

    gnsf["phi_expr"] = ca.simplify(gnsf["phi_expr"] - gnsf["c"])
    n_nodes_next = ca.n_nodes(gnsf["phi_expr"])

    if print_info:
        print("\n")
        print("determined vector c:")
        print(gnsf["c"])
        print(f"reduced nonlinearity from {n_nodes_current} to {n_nodes_next} nodes")

    check_reformulation(model, gnsf, print_info)


def detect_affine_terms_reduce_nonlinearity(gnsf, model: AcadosModel, print_info):
    """
    Take a gnsf dict with trivial model matrices and detect all affine-linear
    terms. Afterwards all of them are modeled through A, B, E, c; phi only
    contains the remaining nonlinearity, and the LOS is still empty.

    `model` is only used to check equivalence of the models.
    """
    if print_info:
        _banner("Detect affine-linear dependencies")

    nx, nz = gnsf["nx"], gnsf["nz"]
    ny_old, nuhat_old = gnsf["ny"], gnsf["nuhat"]

    k = ca.vertcat(gnsf["xdot"], gnsf["z"])

    _peel_affine_term(gnsf, model, gnsf["x"], "x", "A", negate=False, print_info=print_info)
    _peel_affine_term(gnsf, model, gnsf["u"], "u", "B", negate=False, print_info=print_info)
    _peel_affine_term(gnsf, model, k, "xdot_z", "E", negate=True, print_info=print_info)
    _peel_constant_term(gnsf, model, print_info)

    ## determine nonlinearity & corresponding matrix C (reduce dimension of phi)
    n_nodes_current = ca.n_nodes(gnsf["phi_expr"])
    ind_non_zero = [
        ii
        for ii in range(casadi_length(gnsf["phi_expr"]))
        if not ca.simplify(gnsf["phi_expr"][ii]).is_zero()
    ]
    gnsf["phi_expr"] = gnsf["phi_expr"][ind_non_zero]

    gnsf["C"] = np.zeros((nx + nz, len(ind_non_zero)))
    gnsf["C"][ind_non_zero, np.arange(len(ind_non_zero))] = 1

    gnsf = determine_input_nonlinearity_function(gnsf)
    n_nodes_next = ca.n_nodes(gnsf["phi_expr"])

    if print_info:
        print(" ")
        print("determined matrix C:")
        print(gnsf["C"])
        print("---------------------------------------------")
        print("--- Success: Affine linear terms detected ---")
        print("---------------------------------------------")
        print(f"reduced nonlinearity dimension n_out from {nx + nz} to {gnsf['n_out']}")
        print(f"reduced nonlinearity from  {n_nodes_current} to {n_nodes_next} nodes")
        print(" ")
        print("phi now reads as:")
        print_casadi_expression(gnsf["phi_expr"])

    check_reformulation(model, gnsf, print_info)

    if print_info:
        print("-----------------------------------------------------------------------------------")
        print(f"reduced input ny    of phi from  {ny_old}   to  {gnsf['ny']}")
        print(f"reduced input nuhat of phi from  {nuhat_old}   to  {gnsf['nuhat']}")
        print("-----------------------------------------------------------------------------------")

    return gnsf


def determine_input_nonlinearity_function(gnsf):
    """
    Given phi_expr, which may depend on (x1, x1dot, z1, u), determine
        y    = all components of (x1, x1dot, z1) entering phi_expr,
        uhat = all components of u entering phi_expr,
    and the selection matrices L_x, L_xdot, L_z, L_u with
        y    = L_x * x + L_xdot * xdot + L_z * z
        uhat = L_u * u.
    Also updates ny, nuhat, n_out.
    """
    phi = gnsf["phi_expr"]
    nx1, nz1, nu = gnsf["nx1"], gnsf["nz1"], gnsf["nu"]

    def entering(syms, n):
        return [syms[i] for i in range(n) if ca.which_depends(phi, syms[i])[0]]

    y = ca.vertcat(
        ca.SX.sym("y", 0, 0),
        *entering(gnsf["x"], nx1),
        *entering(gnsf["xdot"], nx1),
        *entering(gnsf["z"], nz1),
    )
    uhat = ca.vertcat(ca.SX.sym("uhat", 0, 0), *entering(gnsf["u"], nu))

    if is_empty(y):
        for key in ("L_x", "L_xdot", "L_u", "L_z"):
            gnsf[key] = []
    else:

        def linear_map(expr, vec):
            return ca.evalf(ca.jacobian(expr, vec)).full()

        gnsf["L_x"] = linear_map(y, _head(gnsf["x"], nx1))
        gnsf["L_xdot"] = linear_map(y, _head(gnsf["xdot"], nx1))
        gnsf["L_z"] = linear_map(y, _head(gnsf["z"], nz1))
        gnsf["L_u"] = linear_map(uhat, gnsf["u"])

    gnsf["y"] = y
    gnsf["uhat"] = uhat
    gnsf["ny"] = casadi_length(y)
    gnsf["nuhat"] = casadi_length(uhat)
    gnsf["n_out"] = casadi_length(phi)

    return gnsf


# --------------------------------------------------------------------------- #
# shared helper for steps 3 and 4: add 1 * k to both sides of an equation
# --------------------------------------------------------------------------- #
def _add_unit_term_to_E(gnsf, row: int, col: int, k_expr):
    """
    Add 1 * k_expr to the lhs of equation `row` (E[row, col] += 1) and
    compensate on the rhs by adding it to the corresponding entry of phi
    (appending a new entry to phi / column to C if the row has none yet).
    C is assumed to be a selection matrix.
    """
    gnsf["E"][row, col] += 1

    cols = np.flatnonzero(gnsf["C"][row, :])
    if len(cols) == 0:
        gnsf["C"] = np.hstack([gnsf["C"], np.zeros((gnsf["C"].shape[0], 1))])
        gnsf["C"][row, -1] = 1
        gnsf["phi_expr"] = ca.vertcat(gnsf["phi_expr"], k_expr)
    elif len(cols) == 1:
        i_phi = int(cols[0])
        phi = ca.SX(gnsf["phi_expr"])
        phi[i_phi] = phi[i_phi] + k_expr / gnsf["C"][row, i_phi]
        gnsf["phi_expr"] = phi
    else:
        raise ValueError("C is assumed to be a selection matrix")

    gnsf["n_out"] = casadi_length(gnsf["phi_expr"])


# --------------------------------------------------------------------------- #
# step 3: linear output system
# --------------------------------------------------------------------------- #
def _split_nsf_and_los_candidates(gnsf, print_info):
    """
    Components (x, then z shifted by nx) that enter y -> NSF part;
    all remaining ones are candidates for the LOS.
    """
    x, xdot, z, y = gnsf["x"], gnsf["xdot"], gnsf["z"], gnsf["y"]
    nx, nz = gnsf["nx"], gnsf["nz"]

    if gnsf["ny"] == 0:
        return set(), set(range(nx + nz))

    nsf, los = set(), set()
    for ii in range(nx):
        if ca.which_depends(y, x[ii])[0] or ca.which_depends(y, xdot[ii])[0]:
            nsf.add(ii)
            if print_info:
                print(f"x_{ii} is part of x1")
        else:
            los.add(ii)
    for ii in range(nz):
        if ca.which_depends(y, z[ii])[0]:
            nsf.add(nx + ii)
            if print_info:
                print(f"z_{ii} is part of x1")
        else:
            los.add(nx + ii)
    return nsf, los


def _pick_equation_with_fewest_dependencies(candidates, gnsf, I_LOS_candidates):
    """Pick the equation that depends linearly on the fewest LOS candidates."""
    E, A, nx = gnsf["E"], gnsf["A"], gnsf["nx"]
    I_x2_candidates = {i for i in I_LOS_candidates if i < nx}

    def n_dependencies(eq):
        deps = {j for j in I_LOS_candidates if E[eq, j] != 0}
        deps |= {j for j in I_x2_candidates if A[eq, j] != 0}
        return len(deps)

    if len(candidates) == 0:
        raise ValueError("No remaining equation available for LOS detection.")
    return min(sorted(candidates), key=n_dependencies)


def _find_equation_for_component(gnsf, ii, unsorted_dyn, I_LOS_candidates, xdot_z, print_info):
    """
    Find the (still unassigned) equation that is associated with component ii
    of (xdot, z). If there is none that contains it linearly, the term
    1 * xdot_z[ii] is added to both sides of the best candidate equation.
    """
    E, C = gnsf["E"], gnsf["C"]

    candidates = unsorted_dyn & set(np.flatnonzero(E[:, ii]).tolist())
    if len(candidates) == 1:
        i_eq = next(iter(candidates))
    elif len(candidates) > 1:
        # xdot_z[ii] occurs linearly in several equations
        i_eq = _pick_equation_with_fewest_dependencies(candidates, gnsf, I_LOS_candidates)
    else:
        # xdot_z[ii] does not occur linearly in any unsorted equation:
        # try equations where it enters the nonlinearity
        phi = gnsf["phi_expr"]
        for j in sorted(unsorted_dyn):
            idx_phi = np.flatnonzero(C[j, :]).tolist()
            if idx_phi and ca.which_depends(phi[idx_phi], xdot_z[ii])[0]:
                candidates.add(j)
        if not candidates:
            candidates = set(unsorted_dyn)
        i_eq = _pick_equation_with_fewest_dependencies(candidates, gnsf, I_LOS_candidates)

        if print_info:
            print(f"adding 1 * {xdot_z[ii].name()} to both sides of equation {i_eq}.")
        _add_unit_term_to_E(gnsf, i_eq, ii, xdot_z[ii])

    if print_info:
        print(f"component {i_eq} is associated with state {ii}")
    return int(i_eq)


def _associate_equations_with_components(gnsf, I_nsf_components, I_LOS_candidates, print_info):
    """
    Iteratively determine the maximal set of components that can be written as
    a LOS. Returns (I_nsf_eq, I_nsf_components, I_LOS_components) as sets.
    """
    nx, nz = gnsf["nx"], gnsf["nz"]
    xdot_z = ca.vertcat(gnsf["xdot"], gnsf["z"])

    I_nsf_components = set(I_nsf_components)
    I_LOS_candidates = set(I_LOS_candidates)
    new_nsf_components = set(I_nsf_components)
    I_nsf_eq = set()
    unsorted_dyn = set(range(nx + nz))

    while True:
        for ii in sorted(new_nsf_components):
            i_eq = _find_equation_for_component(
                gnsf, ii, unsorted_dyn, I_LOS_candidates, xdot_z, print_info
            )
            I_nsf_eq.add(i_eq)
            unsorted_dyn.remove(i_eq)

        # components that enter the NSF equations linearly belong to the NSF part
        for eq in I_nsf_eq:
            I_nsf_components |= set(np.flatnonzero(gnsf["A"][eq, :]).tolist())
            I_nsf_components |= set(np.flatnonzero(gnsf["E"][eq, :]).tolist())

        new_nsf_components = I_LOS_candidates & I_nsf_components
        if not new_nsf_components:
            if print_info:
                print("new_nsf_components is empty")
            break
        I_LOS_candidates -= new_nsf_components

    return I_nsf_eq, I_nsf_components, I_LOS_candidates


def reformulate_with_LOS(model: AcadosModel, gnsf, print_info):
    """
    Reformulate the initial transcription `gnsf` with a linear output system
    (LOS) containing as many states of the model as possible. The state vector
    and the implicit function vector may therefore be permuted
    (idx_perm_x, idx_perm_z, idx_perm_f).
    """
    x, xdot, z = gnsf["x"], gnsf["xdot"], gnsf["z"]
    nx, nz = gnsf["nx"], gnsf["nz"]
    phi_old = gnsf["phi_expr"]

    if print_info:
        _banner("Detect Linear Output System")

    ## split components into NSF part and LOS candidates, then grow the LOS
    I_nsf_components, I_LOS_candidates = _split_nsf_and_los_candidates(gnsf, print_info)
    if print_info:
        print(f"\nI_LOS_candidates {I_LOS_candidates}")

    I_nsf_eq, I_nsf_components, I_LOS_components = _associate_equations_with_components(
        gnsf, I_nsf_components, I_LOS_candidates, print_info
    )

    I_nsf_eq = sorted(I_nsf_eq)
    I_LOS_eq = sorted(set(range(nx + nz)) - set(I_nsf_eq))
    I_nsf_components = sorted(I_nsf_components)
    I_LOS_components = sorted(I_LOS_components)

    I_x1 = [i for i in I_nsf_components if i < nx]
    I_z1 = [i - nx for i in I_nsf_components if i >= nx]
    I_x2 = [i for i in I_LOS_components if i < nx]
    I_z2 = [i - nx for i in I_LOS_components if i >= nx]

    if print_info:
        print(f"I_x1 {set(I_x1)}, I_x2 {set(I_x2)}")

    ## permute x, xdot, z
    x1, x2 = _select(x, I_x1), _select(x, I_x2)
    x1dot, x2dot = _select(xdot, I_x1), _select(xdot, I_x2)
    z1, z2 = _select(z, I_z1), _select(z, I_z2)

    gnsf["x"] = ca.vertcat(x1, x2)
    gnsf["xdot"] = ca.vertcat(x1dot, x2dot)
    gnsf["z"] = ca.vertcat(z1, z2)
    gnsf["nx1"], gnsf["nx2"] = len(I_x1), len(I_x2)
    gnsf["nz1"], gnsf["nz2"] = len(I_z1), len(I_z2)

    gnsf["idx_perm_x"] = I_x1 + I_x2
    gnsf["idx_perm_z"] = I_z1 + I_z2
    gnsf["idx_perm_f"] = I_nsf_eq + I_LOS_eq

    ## rewrite I_LOS_eq as LOS
    # (re-read A, C, E, phi: the equation search may have modified them)
    A, B, C, E, c = gnsf["A"], gnsf["B"], gnsf["C"], gnsf["E"], gnsf["c"]
    phi = gnsf["phi_expr"]
    n_tot = nx + nz

    C_phi = C @ phi if gnsf["n_out"] > 0 else ca.SX.zeros(n_tot, 1)
    Ax1 = A[:, I_x1] @ x1 if gnsf["nx1"] > 0 else ca.SX.zeros(n_tot, 1)
    lhs_nsf = (
        E[:, I_nsf_components] @ ca.vertcat(x1, z1)
        if gnsf["nx1"] + gnsf["nz1"] > 0
        else ca.SX.zeros(n_tot, 1)
    )
    rhs = Ax1 + C_phi - lhs_nsf

    if I_LOS_eq:
        f_LO = ca.simplify(rhs[I_LOS_eq])
    else:
        f_LO = ca.SX.zeros((gnsf["nx2"] + gnsf["nz2"], 1))

    ix_eq = np.asarray(I_LOS_eq, dtype=int)
    gnsf["A_LO"] = A[np.ix_(ix_eq, np.asarray(I_x2, dtype=int))]
    gnsf["E_LO"] = E[np.ix_(ix_eq, np.asarray(I_LOS_components, dtype=int))]
    gnsf["B_LO"] = B[ix_eq, :]
    gnsf["c_LO"] = c[ix_eq, :]
    gnsf["f_lo_expr"] = f_LO

    ## remove I_LOS_eq from the NSF type system
    ix_nsf_eq = np.asarray(I_nsf_eq, dtype=int)
    ix_nsf_comp = np.asarray(I_nsf_components, dtype=int)
    gnsf["A"] = A[np.ix_(ix_nsf_eq, np.asarray(I_x1, dtype=int))]
    gnsf["B"] = B[ix_nsf_eq, :]
    gnsf["C"] = C[ix_nsf_eq, :]
    gnsf["E"] = E[np.ix_(ix_nsf_eq, ix_nsf_comp)]
    gnsf["c"] = c[ix_nsf_eq, :]

    ## reduce phi, C: drop nonlinearity entries that are no longer used
    I_nonzero = np.flatnonzero(np.any(gnsf["C"] != 0, axis=0)).tolist()
    gnsf["C"] = gnsf["C"][:, I_nonzero]
    gnsf["phi_expr"] = gnsf["phi_expr"][I_nonzero]

    gnsf = determine_input_nonlinearity_function(gnsf)

    n_f_LO = casadi_length(f_LO)
    gnsf["nontrivial_f_LO"] = int(any(not f_LO[ii].is_zero() for ii in range(n_f_LO)))
    if n_f_LO > 0 and not gnsf["nontrivial_f_LO"] and print_info:
        print("f_LO is fully trivial (== 0)")

    check_reformulation(model, gnsf, print_info)

    if print_info:
        print("")
        print("--------------------------------------------------------------")
        print("----- Success: Linear Output System (LOS) detected -----------")
        print("--------------------------------------------------------------")
        print("")
        print(f"==>>  moved  {gnsf['nx2']} differential states and {gnsf['nz2']} algebraic variables to the Linear Output System")
        print(f"==>>  reduced output dimension of phi from  {casadi_length(phi_old)} to {casadi_length(gnsf['phi_expr'])}")
        print(" ")
        print("Matrices defining the LOS read as")
        print(" ")
        for name in ("E_LO", "A_LO", "B_LO", "c_LO"):
            print(f"{name} =")
            print(gnsf[name])

    return gnsf


# --------------------------------------------------------------------------- #
# step 4: invertible E
# --------------------------------------------------------------------------- #
def _make_block_invertible(gnsf, k, ind, block_name, print_info, max_iter=100):
    """
    Heuristically make the diagonal block E[ind, ind] invertible by adding 1 to
    the diagonal wherever a leading principal submatrix is rank deficient (and
    compensating in phi, so the model stays equivalent).
    """
    ind = list(ind)
    for _ in range(max_iter):
        if _has_full_rank_block(gnsf["E"], ind):
            return
        if print_info:
            print(" ")
            print(f"the rank of {block_name} is not full")
            print("the algorithm will try to reformulate the model with an invertible matrix instead")
            print("NOTE: this feature is not super stable and might need more testing!!!!!!")

        for sub_max in ind:
            sub_ind = list(range(min(ind), sub_max + 1))
            if not _has_full_rank_block(gnsf["E"], sub_ind):
                _add_unit_term_to_E(gnsf, sub_max, sub_max, k[sub_max])

    if not _has_full_rank_block(gnsf["E"], ind):
        raise RuntimeError(f"Could not make {block_name} invertible after {max_iter} iterations.")


def reformulate_with_invertible_E_mat(gnsf, model, print_info):
    """
    Check the necessary condition for the GNSF integrator that the blocks E11
    and E22 of gnsf["E"] are invertible. If not, make them invertible and add
    corresponding terms to C * phi, such that the model stays equivalent.
    """
    nx1, nz1 = gnsf["nx1"], gnsf["nz1"]
    blocks = {
        "E11": range(nx1),
        "E22": range(nx1, nx1 + nz1),
    }

    if print_info:
        print(" ")
        print("----------------------------------------------------")
        print("checking rank of E11 and E22")
        print("----------------------------------------------------")

    if all(_has_full_rank_block(gnsf["E"], ind) for ind in blocks.values()):
        if print_info:
            print(" ")
            print("the rank of both E11 and E22 is naturally full after the reformulation ")
            print("==>  model reformulation finished")
            print(" ")
    else:
        # print warning (always)
        print("the rank of E11 or E22 is not full after the reformulation")
        print("")
        print("the script will try to reformulate the model with an invertible matrix instead")
        print("NOTE: this feature is based on a heuristic, it should be used with care!!!")

        k = ca.vertcat(_head(gnsf["xdot"], nx1), _head(gnsf["z"], nz1))
        for name, ind in blocks.items():
            _make_block_invertible(gnsf, k, ind, name, print_info)

        gnsf = determine_input_nonlinearity_function(gnsf)
        check_reformulation(model, gnsf, print_info)
        print("successfully reformulated the model with invertible matrices E11, E22")

    if gnsf["nx2"] > 0 or gnsf["nz2"] > 0:
        E_LO = gnsf["E_LO"]
        if np.linalg.matrix_rank(E_LO) < E_LO.shape[0]:
            print("_______________________________________")
            print(" ")
            print("TAKE CARE ")
            print("E_LO matrix is NOT regular after automatic transcription!")
            print("->> this means the model CANNOT be used with the gnsf integrator")
            print("->> it probably means that one entry (of xdot or z) that was moved to the linear output type system")
            print("    does not appear in the model at all (zero column in E_LO)")
            print(" OR: the columns of E_LO are linearly dependent ")
            print(" ")
            print(" SOLUTIONS: a) go through your model & check equations the method wanted to move to LOS")
            print("            b) deactivate the detect_LOS option")
            print("________________________________________")
    return gnsf


# --------------------------------------------------------------------------- #
# output
# --------------------------------------------------------------------------- #
def structure_detection_print_summary(gnsf, model):
    """Print the most important info after determining the GNSF reformulation."""
    nx, nu, nz = gnsf["nx"], gnsf["nu"], gnsf["nz"]
    nx1, nx2, nz1, nz2 = gnsf["nx1"], gnsf["nx2"], gnsf["nz1"], gnsf["nz2"]
    n_out, ny, nuhat = gnsf["n_out"], gnsf["ny"], gnsf["nuhat"]

    n_nodes_initial = ca.n_nodes(model.f_impl_expr)
    n_nodes_phi = ca.n_nodes(gnsf["phi_expr"])

    print(" ")
    print("*************************************************************")
    print("****   SUCCESS: GNSF STRUCTURE DETECTION COMPLETE !!! *******")
    print("*************************************************************")
    print(" ")
    print(" ")
    print("=========== STRUCTURE DETECTION SUMMARY ======================")
    print(" ")
    print("-------- Nonlinear Static Feedback type system --------")
    print(" ")
    print(f"reduced dimension of nonlinearity phi from        {nx + nz} to {n_out}")
    print(" ")
    print(f"reduced input dimension of nonlinearity phi from {2 * nx + nz + nu} to {ny + nuhat}")
    print(" ")
    print(f"reduced number of nodes in CasADi expression of nonlinearity phi from  {n_nodes_initial}  to  {n_nodes_phi}\n")
    print("----------- Linear Output System (LOS) ---------------")
    if nx2 + nz2 > 0:
        print(" ")
        print(f"introduced Linear Output System of size           {nx2 + nz2}")
        print(" ")
        if nx2 > 0:
            print("consisting of the states:")
            print(" ")
            print(gnsf["x"][list(range(nx1, nx))])
            print(" ")
        if nz2 > 0:
            print("and algebraic variables:")
            print(" ")
            print(gnsf["z"][list(range(nz1, nz))])
            print(" ")
        if gnsf["purely_linear"] == 1:
            print(" ")
            print("Model is fully linear!")
            print(" ")

    perms = [
        ("idx_perm_x", nx, "differential state vector x, such that x_gnsf = x(idx_perm_x)"),
        ("idx_perm_z", nz, "algebraic state vector z, such that z_gnsf = z(idx_perm_z)"),
        ("idx_perm_f", nx + nz, "rhs expression vector f, such that f_gnsf = f(idx_perm_f)"),
    ]
    for key, n, text in perms:
        if n != 0 and not _is_identity_perm(gnsf[key], n):
            print(" ")
            print("----------------------------------------------------")
            print(f"NOTE: permuted {text} with {key} =")
            print(" ")
            print(gnsf[key])

    print("----------------------------------------------------")
    print(" ")
    print("The dimensions of the GNSF reformulated model read as:")
    print(" ")
    print(f"nx    {nx}")
    print(f"nu    {nu}")
    print(f"nz    {nz}")
    print(f"nx1   {nx1}")
    print(f"nz1   {nz1}")
    print(f"n_out {n_out}")
    print(f"ny    {ny}")
    print(f"nuhat {nuhat}")


def idx_perm_to_ipiv(idx_perm):
    """Convert a permutation vector to LAPACK-style pivot indices."""
    n = len(idx_perm)
    vec = list(range(n))
    ipiv = np.zeros(n)

    for ii, idx0 in enumerate(idx_perm):
        idx1 = vec.index(idx0, ii)  # raises ValueError if idx_perm is not a permutation
        vec[ii], vec[idx1] = vec[idx1], vec[ii]
        ipiv[ii] = idx1

    return ipiv