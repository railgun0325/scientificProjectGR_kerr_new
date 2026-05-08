"""Validation checks for the Hamiltonian energy-conserving integrator."""

from __future__ import annotations

import numpy as np

from hamiltonian_integrator import (
    canonical_vector_field_from_gradient,
    hamiltonian_step,
    integrate_hamiltonian,
    symmetric_discrete_gradient,
)
from kerr_adm import (
    energy,
    integrate_rk4,
    radial_turning_points,
    rhs,
    state_at_equatorial_turning_point,
)


def _assert_close(name: str, got, expected, atol: float = 1e-10, rtol: float = 1e-10) -> None:
    if not np.allclose(got, expected, atol=atol, rtol=rtol):
        raise AssertionError(f"{name} failed\n got      = {got}\n expected = {expected}")
    print(f"PASS {name}")


def _energy_values(y_values: np.ndarray, a: float, M: float, epsilon: float) -> np.ndarray:
    return np.array([energy(row, a=a, M=M, epsilon=epsilon) for row in y_values])


def _check_local_hamiltonian_vector_field() -> None:
    M = 1.0
    epsilon = 1.0

    samples = [
        (0.0, np.array([4.20277, np.pi / 2.0, 0.0, 0.01, 0.0, 3.9])),
        (
            0.995,
            state_at_equatorial_turning_point(
                radial_turning_points(0.995, 0.920250, 2.0, 0.0, r_max=20.0)[-1],
                2.0,
            ),
        ),
    ]

    for a, state in samples:
        gradient = symmetric_discrete_gradient(state, state, a=a, M=M, epsilon=epsilon)
        hamiltonian_field = canonical_vector_field_from_gradient(gradient)
        adm_field = rhs(0.0, state, a=a, M=M, epsilon=epsilon)
        _assert_close(
            f"Hamiltonian vector field matches ADM RHS at a={a}",
            hamiltonian_field,
            adm_field,
            atol=8e-10,
            rtol=8e-10,
        )


def _check_one_step() -> None:
    a = 0.995
    E = 0.920250
    L = 2.0
    r0 = radial_turning_points(a, E, L, 0.0, r_max=20.0)[-1]
    y0 = state_at_equatorial_turning_point(r0, L)
    y1, info = hamiltonian_step(0.0, y0, 1.0, a=a, nonlinear_tol=1e-10)

    if not info.converged:
        raise AssertionError(f"One Hamiltonian step did not converge: {info}")
    if abs(info.energy_error) > 2e-12:
        raise AssertionError(f"One-step energy error too large: {info.energy_error:.3e}")
    if abs(y1[5] - y0[5]) > 1e-13:
        raise AssertionError("p_phi should remain constant for axisymmetric Kerr")

    print("PASS one implicit Hamiltonian step")
    print(
        f"  solver={info.solver}, residual={info.residual_norm:.3e}, "
        f"energy error={info.energy_error:.3e}"
    )


def _check_integration_case(name: str, y0: np.ndarray, a: float, t_end: float, dt: float) -> None:
    M = 1.0
    epsilon = 1.0

    t_ham, y_ham, infos = integrate_hamiltonian(
        y0,
        (0.0, t_end),
        dt,
        a=a,
        M=M,
        epsilon=epsilon,
        nonlinear_tol=1e-10,
        return_info=True,
    )
    del t_ham

    e_ham = _energy_values(y_ham, a, M, epsilon)
    ham_energy_drift = float(np.max(np.abs(e_ham - e_ham[0])))
    ham_residual = float(max(info.residual_norm for info in infos))
    p_phi_drift = float(np.max(np.abs(y_ham[:, 5] - y_ham[0, 5])))
    theta_drift = float(np.max(np.abs(y_ham[:, 1] - np.pi / 2.0)))

    t_rk4, y_rk4 = integrate_rk4(y0, (0.0, t_end), dt, a=a, M=M, epsilon=epsilon)
    del t_rk4
    e_rk4 = _energy_values(y_rk4, a, M, epsilon)
    rk4_energy_drift = float(np.max(np.abs(e_rk4 - e_rk4[0])))

    print(f"{name}:")
    print(f"  Hamiltonian energy drift: {ham_energy_drift:.3e}")
    print(f"  RK4 energy drift:         {rk4_energy_drift:.3e}")
    print(f"  max implicit residual:    {ham_residual:.3e}")
    print(f"  p_phi drift:              {p_phi_drift:.3e}")
    print(f"  equatorial theta drift:   {theta_drift:.3e}")

    if not all(info.converged for info in infos):
        raise AssertionError(f"{name}: at least one implicit step failed to converge")
    if ham_energy_drift > 1e-11:
        raise AssertionError(f"{name}: Hamiltonian energy drift is too large")
    if ham_residual > 1e-9:
        raise AssertionError(f"{name}: implicit residual is too large")
    if p_phi_drift > 1e-13:
        raise AssertionError(f"{name}: p_phi drift is too large")
    if theta_drift > 1e-12:
        raise AssertionError(f"{name}: equatorial orbit left theta=pi/2")

    print(f"PASS {name}")


def _check_outer_turning_point_case() -> None:
    a = 0.995
    E = 0.91623509
    L = 2.0
    Q = 0.0
    roots = radial_turning_points(a, E, L, Q, r_max=100.0)
    y0 = state_at_equatorial_turning_point(roots[-1], L)
    t_ham, y_ham, infos = integrate_hamiltonian(
        y0,
        (0.0, 600.0),
        0.3,
        a=a,
        nonlinear_tol=1e-10,
        return_info=True,
    )
    del t_ham

    e_ham = _energy_values(y_ham, a, 1.0, 1.0)
    energy_drift = float(np.max(np.abs(e_ham - e_ham[0])))
    residual = float(max(info.residual_norm for info in infos))
    print("Kerr outer-turning-point stress case:")
    print(f"  Hamiltonian energy drift: {energy_drift:.3e}")
    print(f"  max implicit residual:    {residual:.3e}")
    print(f"  p_phi drift:              {np.max(np.abs(y_ham[:, 5] - y_ham[0, 5])):.3e}")

    if not all(info.converged for info in infos):
        raise AssertionError("outer-turning-point case: at least one step failed")
    if residual > 1e-9:
        raise AssertionError("outer-turning-point case: implicit residual is too large")
    if energy_drift > 1e-11:
        raise AssertionError("outer-turning-point case: energy drift is too large")
    print("PASS Kerr outer-turning-point stress case")


def run_all_checks() -> None:
    _check_local_hamiltonian_vector_field()
    _check_one_step()

    y_sw = np.array([4.20277, np.pi / 2.0, 0.0, 0.0, 0.0, 3.9])
    _check_integration_case(
        "Schwarzschild Hamiltonian integration",
        y_sw,
        a=0.0,
        t_end=100.0,
        dt=1.0,
    )

    a = 0.995
    E = 0.920250
    L = 2.0
    r0 = radial_turning_points(a, E, L, 0.0, r_max=20.0)[-1]
    y_kerr = state_at_equatorial_turning_point(r0, L)
    _check_integration_case(
        "Kerr Hamiltonian integration",
        y_kerr,
        a=a,
        t_end=200.0,
        dt=1.0,
    )
    _check_outer_turning_point_case()


if __name__ == "__main__":
    run_all_checks()
