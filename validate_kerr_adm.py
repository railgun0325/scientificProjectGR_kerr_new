"""Validation checks for the fixed Kerr ADM implementation."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np

from kerr_adm import (
    energy,
    integrate_solve_ivp,
    radial_turning_points,
    rhs,
    standard_ut_uphi_from_constants,
    state_at_equatorial_turning_point,
    u0_from_state,
)


def schwarzschild_reference_rhs(t, y, M=1.0, epsilon=1.0):
    """Reference Schwarzschild equations matching the original notebooks."""
    del t
    r, theta, phi, p_r, p_theta, p_phi = np.asarray(y, dtype=float)
    s = np.sin(theta)
    csc2 = 1.0 / (s * s)
    f = 1.0 - 2.0 * M / r
    w = np.sqrt(p_r * p_r * f + p_theta * p_theta / (r * r) + p_phi * p_phi * csc2 / (r * r) + epsilon)

    dx_r = p_r * np.sqrt(f) * (r - 2.0 * M) / (r * w)
    dx_theta = p_theta * np.sqrt(f) / (r * r * w)
    dx_phi = p_phi * csc2 * np.sqrt(f) / (r * r * w)

    dp_r = (
        4.0 * M * M * r * p_r * p_r
        - M * (r * r * (2.0 * p_r * p_r + epsilon) + 3.0 * p_theta * p_theta)
        + p_phi * p_phi * csc2 * (r - 3.0 * M)
        + r * p_theta * p_theta
    ) / (
        r**4
        * np.sqrt(f)
        * np.sqrt((r * (p_r * p_r * (r - 2.0 * M) + r * epsilon) + p_theta * p_theta + p_phi * p_phi * csc2) / (r * r))
    )
    dp_theta = (
        p_phi
        * p_phi
        * (1.0 / np.tan(theta))
        * csc2
        * np.sqrt(f)
    ) / (
        r
        * r
        * np.sqrt((r * (p_r * p_r * (r - 2.0 * M) + r * epsilon) + p_theta * p_theta + p_phi * p_phi * csc2) / (r * r))
    )

    return np.array([dx_r, dx_theta, dx_phi, dp_r, dp_theta, 0.0])


def old_expanded_rhs_from_notebook(t, y, a, M=1.0, epsilon=1.0):
    """The hand-expanded Kerr formula style used in the old notebooks.

    This is intentionally kept only for diagnostics.  It reproduces the type of
    expression in the original Kerr notebooks and demonstrates the a-dependent
    mismatch against the ADM implementation.
    """
    del t
    r, theta, phi, p_r, p_theta, p_phi = np.asarray(y, dtype=float)
    c = np.cos(theta)
    s = np.sin(theta)
    cot = 1.0 / np.tan(theta)
    csc2 = 1.0 / (s * s)

    u0 = np.sqrt(
        ((a * a * c * c + r * r)
        * (a * a * c * c * (a * a + r * (r - 2.0 * M)) + a * a * r * (2.0 * M + r) + r**4))
        /
        (
            2.0 * a * a * r * r * c * c * (a * a + 2.0 * M * M - 2.0 * M * r + r * r)
            + r * r * (-8.0 * a * a * M * M * np.cos(2.0 * theta) + a * a * (4.0 * M * M + r * r) + r**3 * (r - 2.0 * M))
            + a**4 * c**4 * (a * a + r * (r - 2.0 * M))
        )
    ) * np.sqrt(
        ((p_r * p_r * (a * a - 2.0 * M * r + r * r) + p_theta * p_theta) / (a * a * c * c + r * r))
        + p_phi * p_phi * csc2 / ((2.0 * M * r * (a * a + r * r)) / (a * a * c * c + r * r) + a * a - 2.0 * M * r + r * r)
        + epsilon
    )

    dx_r = ((a * a + r * (-2.0 * M + r)) * p_r) / (u0 * (r * r + a * a * c * c))
    dx_theta = p_theta / (u0 * (r * r + a * a * c * c))
    dx_phi = (
        a * a * p_phi * cot * cot + r * (4.0 * a * M * u0 + r * p_phi * csc2)
    ) / (
        u0 * (r**4 + a * a * r * (2.0 * M + r) + a * a * (a * a + r * (-2.0 * M + r)) * c * c)
    )

    common_den = a**4 + 2.0 * r**4 + a * a * r * (2.0 * M + 3.0 * r) + a * a * (a * a + r * (-2.0 * M + r)) * np.cos(2.0 * theta)
    dp_r = (1.0 / u0) * (
        4.0 * r * (6.0 * M * r * u0 * u0 + a * a * p_r * p_r + r * (-2.0 * M + r) * p_r * p_r + p_theta * p_theta)
        / (a * a + 2.0 * r * r + a * a * np.cos(2.0 * theta)) ** 2
        + (-6.0 * M * u0 * u0 + 2.0 * (M - r) * p_r * p_r)
        / (a * a + 2.0 * r * r + a * a * np.cos(2.0 * theta))
        - 8.0 * M * r * (r * r * (-3.0 * M + r) + a * a * (M + r)) * (-2.0 * (a * a + r * r) * u0 + a * p_phi) ** 2
        / ((a * a + r * (-2.0 * M + r)) * common_den**2)
        + 2.0 * M * (2.0 * (a * a + r * r) * u0 - a * p_phi)
        * (2.0 * (a * a + r * r) * (a**4 + 2.0 * a * a * r * r + r**3 * (-4.0 * M + r)) * u0 - a * (a**4 - 2.0 * a * a * r * r + (4.0 * M - 3.0 * r) * r**3) * p_phi)
        / ((a * a + r * r) ** 2 * (a * a + r * (-2.0 * M + r)) * common_den)
        + r * p_phi * p_phi * csc2 / (a * a + r * r) ** 2
    )

    dp_theta = (1.0 / u0) * (
        p_phi * p_phi * cot * csc2 / (a * a + r * r)
        + 2.0 * a * a * (
            -(6.0 * M * r * u0 * u0 + a * a * p_r * p_r + r * (-2.0 * M + r) * p_r * p_r + p_theta * p_theta)
            / (a * a + 2.0 * r * r + a * a * np.cos(2.0 * theta)) ** 2
            + 2.0 * M * r * (a * a + r * (-2.0 * M + r)) * (-2.0 * (a * a + r * r) * u0 + a * p_phi) ** 2
            / ((a * a + r * r) * common_den**2)
        )
        * np.sin(2.0 * theta)
    )

    return np.array([dx_r, dx_theta, dx_phi, dp_r, dp_theta, 0.0])


def _assert_close(name, got, expected, atol=1e-10, rtol=1e-10):
    if not np.allclose(got, expected, atol=atol, rtol=rtol):
        raise AssertionError(f"{name} failed\n got      = {got}\n expected = {expected}")
    print(f"PASS {name}")


def run_all_checks():
    M = 1.0
    epsilon = 1.0

    y_sw = np.array([4.20277, np.pi / 2.0, 0.0, 0.0, 0.0, 3.9])
    _assert_close(
        "Schwarzschild a=0 regression",
        rhs(0.0, y_sw, a=0.0, M=M, epsilon=epsilon),
        schwarzschild_reference_rhs(0.0, y_sw, M=M, epsilon=epsilon),
        atol=2e-13,
        rtol=2e-13,
    )

    a = 0.995
    E = 0.920250
    L = 2.0
    Q = 0.0
    roots = radial_turning_points(a, E, L, Q, M=M, epsilon=epsilon, r_max=20.0)
    if len(roots) < 1:
        raise AssertionError("No radial turning point found")
    r0 = roots[-1]
    print(f"Outer turning point: r = {r0:.13f}")
    if abs(r0 - 10.649753539480939) > 5e-10:
        raise AssertionError("Unexpected Kerr outer turning point")

    y_kerr = state_at_equatorial_turning_point(r0, L)
    e_calc = energy(y_kerr, a, M=M, epsilon=epsilon)
    _assert_close("Kerr energy from ADM state", e_calc, E, atol=2e-12, rtol=2e-12)

    u0_adm = u0_from_state(y_kerr, a, M=M, epsilon=epsilon)
    dphi_adm = rhs(0.0, y_kerr, a, M=M, epsilon=epsilon)[2]
    u0_geo, uphi_geo, dphi_geo = standard_ut_uphi_from_constants(r0, np.pi / 2.0, a, E, L, M=M)
    _assert_close("Kerr u^t standard formula", u0_adm, u0_geo, atol=2e-12, rtol=2e-12)
    _assert_close("Kerr dphi/dt standard formula", dphi_adm, dphi_geo, atol=2e-12, rtol=2e-12)

    old_at_a0 = old_expanded_rhs_from_notebook(0.0, y_sw, a=0.0, M=M, epsilon=epsilon)
    _assert_close("Old expanded formula also works when a=0", old_at_a0, rhs(0.0, y_sw, 0.0), atol=2e-12, rtol=2e-12)

    old = old_expanded_rhs_from_notebook(0.0, y_kerr, a=a, M=M, epsilon=epsilon)
    fixed = rhs(0.0, y_kerr, a=a, M=M, epsilon=epsilon)
    print("Old expanded formula at a=0.995:")
    print(f"  dphi/dt = {old[2]: .15e}, dp_r/dt = {old[3]: .15e}")
    print("Fixed ADM formula at a=0.995:")
    print(f"  dphi/dt = {fixed[2]: .15e}, dp_r/dt = {fixed[3]: .15e}")
    print(f"  dphi relative error in old formula = {(old[2] - fixed[2]) / fixed[2]: .6e}")

    sol = integrate_solve_ivp(
        y_kerr,
        (0.0, 500.0),
        a,
        M=M,
        epsilon=epsilon,
        rtol=1e-10,
        atol=1e-12,
        max_step=0.5,
    )
    if not sol.success:
        raise AssertionError(sol.message)
    e_values = np.array([energy(sol.y[:, i], a, M=M, epsilon=epsilon) for i in range(sol.y.shape[1])])
    energy_drift = float(np.max(np.abs(e_values - e_values[0])))
    p_phi_drift = float(np.max(np.abs(sol.y[5] - sol.y[5, 0])))
    theta_drift = float(np.max(np.abs(sol.y[1] - np.pi / 2.0)))
    print(f"Integration points: {sol.y.shape[1]}")
    print(f"Energy drift over t=500: {energy_drift:.3e}")
    print(f"p_phi drift over t=500: {p_phi_drift:.3e}")
    print(f"equatorial theta drift over t=500: {theta_drift:.3e}")
    if energy_drift > 2e-9:
        raise AssertionError("Energy drift is larger than expected")
    if p_phi_drift > 1e-13:
        raise AssertionError("p_phi should be exactly constant in this RHS")
    if theta_drift > 1e-12:
        raise AssertionError("Equatorial orbit left theta=pi/2")
    print("PASS integration conservation diagnostics")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    run_all_checks()
