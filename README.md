# Fixed Kerr ADM Orbit Integrator

This folder is independent from the original project at
`D:/study/scientificProjectGR`.  The original files are not modified.

## Files

- `kerr_adm.py` implements the Kerr Boyer-Lindquist ADM quantities and the
  coordinate-time equations from Bacchini et al., Equations (6)-(8).
- `validate_kerr_adm.py` runs regression checks against the Schwarzschild
  limit, the Kerr turning point case from the paper, and the standard Kerr
  geodesic formulas for `u^t` and `dphi/dt`.
- `kerr_adm_validation.ipynb` repeats the same checks interactively and plots
  the corrected trajectory.

## State Vector

The integrator uses

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

where `p_i = u_i` is the spatial covariant momentum used in the ADM equations.
For equatorial orbits, `p_phi` is the conserved angular momentum `L`.

## Run Checks

```powershell
cd D:/study/scientificProjectGR_kerr_fixed
python validate_kerr_adm.py
```

Expected highlights:

- The `a=0` right-hand side matches the Schwarzschild equations.
- For `a=0.995, E=0.920250, L=2, Q=0`, the outer turning point is
  `r = 10.6497535394809`.
- The ADM energy computed from that state returns `E = 0.920250`.
- The corrected `u^t` and `dphi/dt` match the standard Kerr geodesic formulas.
- The old hand-expanded Kerr formula agrees when `a=0`, but disagrees when
  `a != 0`, because the problematic terms are spin-dependent.

## Main Cause of the Old Kerr Mismatch

The old notebooks used manually expanded Kerr equations.  In the Kerr case the
lapse factor in `u^0` and the frame-dragging contribution in `dphi/dt` depend on
the spin `a`.  Those terms vanish or collapse to the Schwarzschild form when
`a=0`, which explains why the old implementation passed the Schwarzschild test
but failed for rotating black holes.
