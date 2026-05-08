"""Energy-conserving Hamiltonian integrator for the Kerr ADM system.

Bacchini et al. rewrite the coordinate-time geodesic equations as a
Hamiltonian system with

    H(x, p) = alpha * sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i.

The functions here solve the implicit discrete-gradient step

    (y_{n+1} - y_n) / dt = J * discrete_gradient(H),

where y = (r, theta, phi, p_r, p_theta, p_phi).  This keeps the Hamiltonian
energy constant up to the nonlinear solver tolerance and avoids the fragile
hand-expanded difference quotients used in the old notebooks.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np
from scipy.optimize import least_squares, root

try:  # Support both package imports and direct script execution.
    from .kerr_adm import energy, rhs, rk4_step
except ImportError:  # pragma: no cover - exercised when run as loose files.
    from kerr_adm import energy, rhs, rk4_step


STATE_SIZE = 6
DEFAULT_ORDER = tuple(range(STATE_SIZE))


@dataclass(frozen=True)
class HamiltonianStepInfo:
    """Diagnostics from one implicit Hamiltonian step."""

    converged: bool
    solver: str
    nfev: int
    residual_norm: float
    energy_error: float
    message: str


def _state_array(y: Iterable[float]) -> np.ndarray:
    arr = np.asarray(y, dtype=float)
    if arr.size != STATE_SIZE:
        raise ValueError("state must have six components")
    return arr.reshape(STATE_SIZE).copy()


def hamiltonian(y: Iterable[float], a: float, M: float = 1.0, epsilon: float = 1.0) -> float:
    """Hamiltonian H = E = -u_t for the coordinate-time ADM equations."""
    return energy(y, a=a, M=M, epsilon=epsilon)


def canonical_vector_field_from_gradient(gradient: Iterable[float]) -> np.ndarray:
    """Return J grad(H) for y = (x1, x2, x3, p1, p2, p3)."""
    g = _state_array(gradient)
    return np.array([g[3], g[4], g[5], -g[0], -g[1], -g[2]], dtype=float)


def _validate_order(order: Sequence[int] | None) -> tuple[int, ...]:
    if order is None:
        return DEFAULT_ORDER
    result = tuple(int(i) for i in order)
    if sorted(result) != list(DEFAULT_ORDER):
        raise ValueError("coordinate_order must be a permutation of 0, 1, 2, 3, 4, 5")
    return result


def _central_difference(
    y: np.ndarray,
    index: int,
    a: float,
    M: float,
    epsilon: float,
    derivative_step: float,
) -> float:
    h = derivative_step * max(1.0, abs(float(y[index])))
    if h <= 0.0:
        raise ValueError("derivative_step must be positive")

    y_plus = y.copy()
    y_minus = y.copy()
    y_plus[index] += h
    y_minus[index] -= h

    try:
        return (hamiltonian(y_plus, a, M, epsilon) - hamiltonian(y_minus, a, M, epsilon)) / (
            2.0 * h
        )
    except ValueError:
        y_plus = y.copy()
        y_plus[index] += h
        return (hamiltonian(y_plus, a, M, epsilon) - hamiltonian(y, a, M, epsilon)) / h


def coordinate_increment_discrete_gradient(
    y_old: Iterable[float],
    y_new: Iterable[float],
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    coordinate_order: Sequence[int] | None = None,
    singular_tol: float = 1e-12,
    derivative_step: float = 1e-6,
) -> np.ndarray:
    """Coordinate-increment discrete gradient of the ADM Hamiltonian.

    Each component is a finite Hamiltonian difference while only one state
    coordinate is changed.  When that coordinate change is zero, the quotient is
    replaced by the local derivative, which is the same regularization idea used
    in Bacchini et al. to avoid singular denominators.
    """
    y0 = _state_array(y_old)
    y1 = _state_array(y_new)
    order = _validate_order(coordinate_order)
    if singular_tol < 0.0:
        raise ValueError("singular_tol must be non-negative")

    z = y0.copy()
    gradient = np.zeros(STATE_SIZE, dtype=float)

    for index in order:
        z_next = z.copy()
        z_next[index] = y1[index]
        delta = y1[index] - y0[index]

        if abs(float(delta)) > singular_tol:
            h0 = hamiltonian(z, a, M, epsilon)
            h1 = hamiltonian(z_next, a, M, epsilon)
            gradient[index] = (h1 - h0) / delta
        else:
            gradient[index] = _central_difference(z, index, a, M, epsilon, derivative_step)

        z = z_next

    return gradient


def symmetric_discrete_gradient(
    y_old: Iterable[float],
    y_new: Iterable[float],
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    singular_tol: float = 1e-12,
    derivative_step: float = 1e-6,
) -> np.ndarray:
    """Symmetric coordinate-increment discrete gradient.

    Averaging the forward and reverse coordinate orders removes the directional
    bias of the raw coordinate-increment construction while retaining the
    Hamiltonian conservation property within the quotient/solver tolerance.
    """
    forward = coordinate_increment_discrete_gradient(
        y_old,
        y_new,
        a=a,
        M=M,
        epsilon=epsilon,
        coordinate_order=DEFAULT_ORDER,
        singular_tol=singular_tol,
        derivative_step=derivative_step,
    )
    reverse = coordinate_increment_discrete_gradient(
        y_old,
        y_new,
        a=a,
        M=M,
        epsilon=epsilon,
        coordinate_order=tuple(reversed(DEFAULT_ORDER)),
        singular_tol=singular_tol,
        derivative_step=derivative_step,
    )
    return 0.5 * (forward + reverse)


def hamiltonian_residual(
    y_new: Iterable[float],
    y_old: Iterable[float],
    dt: float,
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    singular_tol: float = 1e-12,
    derivative_step: float = 1e-6,
) -> np.ndarray:
    """Implicit residual for one energy-conserving Hamiltonian step."""
    if dt == 0.0:
        raise ValueError("dt must be non-zero")

    y0 = _state_array(y_old)
    y1 = _state_array(y_new)
    gradient = symmetric_discrete_gradient(
        y0,
        y1,
        a=a,
        M=M,
        epsilon=epsilon,
        singular_tol=singular_tol,
        derivative_step=derivative_step,
    )
    return y1 - y0 - dt * canonical_vector_field_from_gradient(gradient)


def _initial_guess(
    t: float,
    y_old: np.ndarray,
    dt: float,
    a: float,
    M: float,
    epsilon: float,
    predictor: str,
) -> np.ndarray:
    if predictor == "rk4":
        return rk4_step(t, y_old, dt, a=a, M=M, epsilon=epsilon)
    if predictor == "euler":
        return y_old + dt * rhs(t, y_old, a=a, M=M, epsilon=epsilon)
    if predictor == "same":
        return y_old.copy()
    raise ValueError("predictor must be 'rk4', 'euler', or 'same'")


def hamiltonian_step(
    t: float,
    y_old: Iterable[float],
    dt: float,
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    predictor: str = "rk4",
    initial_guess: Iterable[float] | None = None,
    nonlinear_tol: float = 1e-10,
    singular_tol: float = 1e-12,
    derivative_step: float = 1e-6,
    max_nfev: int = 200,
) -> tuple[np.ndarray, HamiltonianStepInfo]:
    """Solve one implicit Hamiltonian step.

    The RK4 predictor is only an initial guess for the nonlinear solve; the
    returned state is determined by the Hamiltonian discrete-gradient residual.
    """
    y0 = _state_array(y_old)
    if dt == 0.0:
        raise ValueError("dt must be non-zero")
    if nonlinear_tol <= 0.0:
        raise ValueError("nonlinear_tol must be positive")

    guess = (
        _state_array(initial_guess)
        if initial_guess is not None
        else _initial_guess(t, y0, dt, a, M, epsilon, predictor)
    )

    penalty = np.full(STATE_SIZE, 1e30, dtype=float)

    def objective(candidate: np.ndarray) -> np.ndarray:
        try:
            residual = hamiltonian_residual(
                candidate,
                y0,
                dt,
                a=a,
                M=M,
                epsilon=epsilon,
                singular_tol=singular_tol,
                derivative_step=derivative_step,
            )
        except (FloatingPointError, OverflowError, ValueError):
            return penalty
        if not np.all(np.isfinite(residual)):
            return penalty
        return residual

    def residual_norm(candidate: np.ndarray) -> float:
        return float(np.linalg.norm(objective(candidate), ord=np.inf))

    root_result = root(
        objective,
        guess,
        method="hybr",
        options={"xtol": nonlinear_tol, "maxfev": max_nfev},
    )
    candidate = np.asarray(root_result.x, dtype=float)
    norm = residual_norm(candidate)
    solver = "root"
    message = str(root_result.message)
    nfev = int(getattr(root_result, "nfev", 0))
    solver_success = bool(getattr(root_result, "success", False))

    if not np.isfinite(norm) or norm > nonlinear_tol:
        refine_guess = candidate if np.all(np.isfinite(candidate)) else guess
        lsq_result = least_squares(
            objective,
            refine_guess,
            xtol=nonlinear_tol,
            ftol=nonlinear_tol,
            gtol=nonlinear_tol,
            max_nfev=max_nfev,
        )
        lsq_candidate = np.asarray(lsq_result.x, dtype=float)
        lsq_norm = residual_norm(lsq_candidate)
        if np.isfinite(lsq_norm) and lsq_norm < norm:
            candidate = lsq_candidate
            norm = lsq_norm
            solver = "least_squares"
            message = str(lsq_result.message)
            nfev = int(getattr(lsq_result, "nfev", 0))
            solver_success = bool(getattr(lsq_result, "success", False))

    try:
        energy_error = hamiltonian(candidate, a, M, epsilon) - hamiltonian(y0, a, M, epsilon)
    except ValueError:
        energy_error = float("nan")
    energy_tol = max(100.0 * nonlinear_tol, 1e-11)
    acceptance_tol = max(10.0 * nonlinear_tol, 1e-9)
    converged = bool(
        np.isfinite(norm)
        and (
            norm <= nonlinear_tol
            or (
                solver_success
                and norm <= acceptance_tol
                and np.isfinite(energy_error)
                and abs(float(energy_error)) <= energy_tol
            )
        )
    )

    return candidate, HamiltonianStepInfo(
        converged=converged,
        solver=solver,
        nfev=nfev,
        residual_norm=norm,
        energy_error=float(energy_error),
        message=message,
    )


def integrate_hamiltonian(
    y0: Iterable[float],
    t_span: tuple[float, float],
    dt: float,
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    predictor: str = "rk4",
    nonlinear_tol: float = 1e-10,
    singular_tol: float = 1e-12,
    derivative_step: float = 1e-6,
    max_nfev: int = 200,
    fail_on_nonconvergence: bool = True,
    return_info: bool = False,
) -> tuple[np.ndarray, np.ndarray] | tuple[np.ndarray, np.ndarray, list[HamiltonianStepInfo]]:
    """Integrate with fixed-size implicit Hamiltonian steps."""
    if dt <= 0.0:
        raise ValueError("dt must be positive")
    t0, t1 = t_span
    if t1 <= t0:
        raise ValueError("t_span must satisfy t1 > t0")

    n_steps = int(np.ceil((t1 - t0) / dt))
    t_values = t0 + np.arange(n_steps + 1, dtype=float) * dt
    t_values[-1] = t1

    y_values = np.empty((n_steps + 1, STATE_SIZE), dtype=float)
    y_values[0] = _state_array(y0)
    infos: list[HamiltonianStepInfo] = []

    for i in range(n_steps):
        h = float(t_values[i + 1] - t_values[i])
        y_next, info = hamiltonian_step(
            t=float(t_values[i]),
            y_old=y_values[i],
            dt=h,
            a=a,
            M=M,
            epsilon=epsilon,
            predictor=predictor,
            nonlinear_tol=nonlinear_tol,
            singular_tol=singular_tol,
            derivative_step=derivative_step,
            max_nfev=max_nfev,
        )
        if fail_on_nonconvergence and not info.converged:
            raise RuntimeError(
                "Hamiltonian step failed at index "
                f"{i}, t={t_values[i]:.16g}: residual={info.residual_norm:.3e}, "
                f"solver={info.solver}, message={info.message}"
            )
        y_values[i + 1] = y_next
        infos.append(info)

    if return_info:
        return t_values, y_values, infos
    return t_values, y_values
