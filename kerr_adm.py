"""Kerr geodesic integration using the ADM equations from Bacchini et al.

The state vector is

    y = (r, theta, phi, p_r, p_theta, p_phi)

where p_i is the spatial covariant momentum u_i used in Bacchini et al.,
Equations (6)-(8).  The independent variable is Boyer-Lindquist coordinate
time t, not proper time or Mino time.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import cos, sin, sqrt
from typing import Iterable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass(frozen=True)
class ADMQuantities:
    sigma: float
    delta: float
    a_func: float
    alpha: float
    beta: np.ndarray
    gamma_inv: np.ndarray
    d_alpha_dr: float
    d_alpha_dtheta: float
    d_beta_dr: np.ndarray
    d_beta_dtheta: np.ndarray
    d_gamma_inv_dr: np.ndarray
    d_gamma_inv_dtheta: np.ndarray


def _as_state(y: Iterable[float]) -> tuple[float, float, float, float, float, float]:
    r, theta, phi, p_r, p_theta, p_phi = np.asarray(y, dtype=float)
    return float(r), float(theta), float(phi), float(p_r), float(p_theta), float(p_phi)


def horizon_radius(a: float, M: float = 1.0) -> float:
    """Outer Boyer-Lindquist horizon radius for |a| <= M."""
    if abs(a) > M:
        raise ValueError("Kerr black hole requires |a| <= M")
    return M + sqrt(M * M - a * a)


def adm_quantities(r: float, theta: float, a: float, M: float = 1.0) -> ADMQuantities:
    """Return Kerr ADM quantities and their r/theta partial derivatives."""
    s = sin(theta)
    c = cos(theta)
    if abs(s) < 1e-14:
        raise ValueError("Boyer-Lindquist coordinates are singular on the rotation axis")

    sigma = r * r + a * a * c * c
    delta = r * r - 2.0 * M * r + a * a
    if sigma <= 0.0:
        raise ValueError("Invalid Kerr coordinates: Sigma must be positive")
    if delta <= 0.0:
        raise ValueError("Boyer-Lindquist coordinate-time integration requires Delta > 0")

    a_func = (r * r + a * a) ** 2 - a * a * delta * s * s
    if a_func <= 0.0:
        raise ValueError("Invalid Kerr coordinates: A must be positive")

    d_sigma_dr = 2.0 * r
    d_sigma_dtheta = -2.0 * a * a * s * c
    d_delta_dr = 2.0 * r - 2.0 * M
    d_a_dr = 4.0 * r * (r * r + a * a) - a * a * d_delta_dr * s * s
    d_a_dtheta = -2.0 * a * a * delta * s * c

    alpha = sqrt(sigma * delta / a_func)
    d_alpha_dr = 0.5 * alpha * (
        d_sigma_dr / sigma + d_delta_dr / delta - d_a_dr / a_func
    )
    d_alpha_dtheta = 0.5 * alpha * (
        d_sigma_dtheta / sigma - d_a_dtheta / a_func
    )

    beta_phi = -2.0 * M * a * r / a_func
    d_beta_phi_dr = -2.0 * M * a * (a_func - r * d_a_dr) / (a_func * a_func)
    d_beta_phi_dtheta = 2.0 * M * a * r * d_a_dtheta / (a_func * a_func)

    gamma_rr = delta / sigma
    gamma_thth = 1.0 / sigma
    gamma_phph = sigma / (a_func * s * s)
    gamma_inv = np.array([gamma_rr, gamma_thth, gamma_phph], dtype=float)

    d_gamma_rr_dr = (d_delta_dr * sigma - delta * d_sigma_dr) / (sigma * sigma)
    d_gamma_rr_dtheta = -delta * d_sigma_dtheta / (sigma * sigma)
    d_gamma_thth_dr = -d_sigma_dr / (sigma * sigma)
    d_gamma_thth_dtheta = -d_sigma_dtheta / (sigma * sigma)
    d_gamma_phph_dr = (
        d_sigma_dr * a_func - sigma * d_a_dr
    ) / (a_func * a_func * s * s)
    d_gamma_phph_dtheta = (
        d_sigma_dtheta / (a_func * s * s)
        - sigma * d_a_dtheta / (a_func * a_func * s * s)
        - 2.0 * sigma * c / (a_func * s**3)
    )

    return ADMQuantities(
        sigma=sigma,
        delta=delta,
        a_func=a_func,
        alpha=alpha,
        beta=np.array([0.0, 0.0, beta_phi], dtype=float),
        gamma_inv=gamma_inv,
        d_alpha_dr=d_alpha_dr,
        d_alpha_dtheta=d_alpha_dtheta,
        d_beta_dr=np.array([0.0, 0.0, d_beta_phi_dr], dtype=float),
        d_beta_dtheta=np.array([0.0, 0.0, d_beta_phi_dtheta], dtype=float),
        d_gamma_inv_dr=np.array(
            [d_gamma_rr_dr, d_gamma_thth_dr, d_gamma_phph_dr], dtype=float
        ),
        d_gamma_inv_dtheta=np.array(
            [d_gamma_rr_dtheta, d_gamma_thth_dtheta, d_gamma_phph_dtheta],
            dtype=float,
        ),
    )


def u0_from_state(y: Iterable[float], a: float, M: float = 1.0, epsilon: float = 1.0) -> float:
    """Compute u^0 = dt/dtau from Bacchini et al., Equation (8)."""
    r, theta, _, p_r, p_theta, p_phi = _as_state(y)
    adm = adm_quantities(r, theta, a, M)
    p = np.array([p_r, p_theta, p_phi], dtype=float)
    w = sqrt(float(np.dot(adm.gamma_inv * p, p)) + epsilon)
    return w / adm.alpha


def energy(y: Iterable[float], a: float, M: float = 1.0, epsilon: float = 1.0) -> float:
    """Conserved energy E = -u_t for a stationary Kerr metric."""
    r, theta, _, p_r, p_theta, p_phi = _as_state(y)
    adm = adm_quantities(r, theta, a, M)
    p = np.array([p_r, p_theta, p_phi], dtype=float)
    w = sqrt(float(np.dot(adm.gamma_inv * p, p)) + epsilon)
    return adm.alpha * w - float(np.dot(adm.beta, p))


def carter_constant(
    y: Iterable[float], a: float, M: float = 1.0, epsilon: float = 1.0
) -> float:
    """Carter constant for the ADM state, useful for diagnostics."""
    _, theta, _, _, p_theta, p_phi = _as_state(y)
    e = energy(y, a, M=M, epsilon=epsilon)
    s = sin(theta)
    c = cos(theta)
    return p_theta * p_theta + c * c * (
        a * a * (epsilon - e * e) + p_phi * p_phi / (s * s)
    )


def rhs(t: float, y: Iterable[float], a: float, M: float = 1.0, epsilon: float = 1.0) -> np.ndarray:
    """Right-hand side of Bacchini et al., Equations (6)-(8), for Kerr."""
    del t
    r, theta, _, p_r, p_theta, p_phi = _as_state(y)
    adm = adm_quantities(r, theta, a, M)
    p = np.array([p_r, p_theta, p_phi], dtype=float)
    u0 = sqrt(float(np.dot(adm.gamma_inv * p, p)) + epsilon) / adm.alpha

    dx_dt = adm.gamma_inv * p / u0 - adm.beta
    dp_r_dt = (
        -adm.alpha * u0 * adm.d_alpha_dr
        + float(np.dot(p, adm.d_beta_dr))
        - 0.5 * float(np.dot(adm.d_gamma_inv_dr * p, p)) / u0
    )
    dp_theta_dt = (
        -adm.alpha * u0 * adm.d_alpha_dtheta
        + float(np.dot(p, adm.d_beta_dtheta))
        - 0.5 * float(np.dot(adm.d_gamma_inv_dtheta * p, p)) / u0
    )

    return np.array([dx_dt[0], dx_dt[1], dx_dt[2], dp_r_dt, dp_theta_dt, 0.0])


def rk4_step(
    t: float, y: Iterable[float], dt: float, a: float, M: float = 1.0, epsilon: float = 1.0
) -> np.ndarray:
    """One explicit RK4 step in coordinate time."""
    y = np.asarray(y, dtype=float)
    k1 = rhs(t, y, a, M, epsilon)
    k2 = rhs(t + 0.5 * dt, y + 0.5 * dt * k1, a, M, epsilon)
    k3 = rhs(t + 0.5 * dt, y + 0.5 * dt * k2, a, M, epsilon)
    k4 = rhs(t + dt, y + dt * k3, a, M, epsilon)
    return y + dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0


def integrate_rk4(
    y0: Iterable[float],
    t_span: tuple[float, float],
    dt: float,
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Integrate with fixed-step RK4 and return (t_values, y_values)."""
    if dt <= 0.0:
        raise ValueError("dt must be positive")
    t0, t1 = t_span
    if t1 <= t0:
        raise ValueError("t_span must satisfy t1 > t0")

    n_steps = int(np.ceil((t1 - t0) / dt))
    t_values = t0 + np.arange(n_steps + 1, dtype=float) * dt
    t_values[-1] = t1
    y_values = np.empty((n_steps + 1, 6), dtype=float)
    y_values[0] = np.asarray(y0, dtype=float)

    for i in range(n_steps):
        h = t_values[i + 1] - t_values[i]
        y_values[i + 1] = rk4_step(t_values[i], y_values[i], h, a, M, epsilon)

    return t_values, y_values


def integrate_solve_ivp(
    y0: Iterable[float],
    t_span: tuple[float, float],
    a: float,
    M: float = 1.0,
    epsilon: float = 1.0,
    method: str = "DOP853",
    rtol: float = 1e-10,
    atol: float = 1e-12,
    max_step: float = np.inf,
    t_eval: np.ndarray | None = None,
):
    """High-accuracy SciPy integration wrapper."""
    return solve_ivp(
        lambda t, y: rhs(t, y, a, M, epsilon),
        t_span,
        np.asarray(y0, dtype=float),
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        t_eval=t_eval,
    )


def radial_potential(
    r: float, a: float, E: float, L: float, Q: float = 0.0, M: float = 1.0, epsilon: float = 1.0
) -> float:
    """Kerr radial potential R(r) for constants E, L, Q."""
    delta = r * r - 2.0 * M * r + a * a
    p = E * (r * r + a * a) - a * L
    return p * p - delta * (epsilon * r * r + (L - a * E) ** 2 + Q)


def radial_turning_points(
    a: float,
    E: float,
    L: float,
    Q: float = 0.0,
    M: float = 1.0,
    epsilon: float = 1.0,
    r_min: float | None = None,
    r_max: float = 100.0,
    samples: int = 20000,
) -> list[float]:
    """Find positive radial turning points outside the outer horizon."""
    if r_min is None:
        r_min = horizon_radius(a, M) + 1e-9
    if r_max <= r_min:
        raise ValueError("r_max must be larger than r_min")

    def f(x: float) -> float:
        return radial_potential(x, a, E, L, Q, M, epsilon)

    grid = np.linspace(r_min, r_max, samples)
    values = np.array([f(float(x)) for x in grid])
    roots: list[float] = []

    for x0, x1, f0, f1 in zip(grid[:-1], grid[1:], values[:-1], values[1:]):
        if not np.isfinite(f0) or not np.isfinite(f1):
            continue
        if f0 == 0.0:
            roots.append(float(x0))
        elif f0 * f1 < 0.0:
            roots.append(float(brentq(f, float(x0), float(x1))))

    unique: list[float] = []
    for root in sorted(roots):
        if not unique or abs(root - unique[-1]) > 1e-7:
            unique.append(root)
    return unique


def state_at_equatorial_turning_point(r: float, L: float) -> np.ndarray:
    """Convenience state for theta=pi/2, phi=0, p_r=p_theta=0, p_phi=L."""
    return np.array([r, np.pi / 2.0, 0.0, 0.0, 0.0, L], dtype=float)


def standard_ut_uphi_from_constants(
    r: float, theta: float, a: float, E: float, L: float, M: float = 1.0
) -> tuple[float, float, float]:
    """Standard Kerr geodesic u^t, u^phi, and dphi/dt for comparison."""
    s = sin(theta)
    c = cos(theta)
    sigma = r * r + a * a * c * c
    delta = r * r - 2.0 * M * r + a * a
    p = E * (r * r + a * a) - a * L
    u_t = ((r * r + a * a) * p / delta + a * L - a * a * E * s * s) / sigma
    u_phi = (a * p / delta + L / (s * s) - a * E) / sigma
    return u_t, u_phi, u_phi / u_t


def spherical_to_cartesian(y_values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert trajectory array columns (r, theta, phi, ...) to Cartesian arrays."""
    y_values = np.asarray(y_values, dtype=float)
    r = y_values[:, 0]
    theta = y_values[:, 1]
    phi = y_values[:, 2]
    x = r * np.sin(theta) * np.cos(phi)
    y = r * np.sin(theta) * np.sin(phi)
    z = r * np.cos(theta)
    return x, y, z
