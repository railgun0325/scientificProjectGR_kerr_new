# SWBH/KBH Particle Orbit ADM Integrator

Languages: English / 中文 | [日本語](README_ja.md)

This repository is a cleaned-up and improved version of
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-).
It focuses on the numerical integration of test-particle orbits around
Schwarzschild and Kerr black holes using the ADM form of the geodesic equations
from Bacchini et al. (2018).

The main improvement is the Kerr implementation.  Instead of relying on long
hand-expanded equations, this version evaluates the ADM quantities directly and
then applies the general equations of motion.  This makes the code easier to
read, easier to verify, and less likely to hide sign or factor errors in the
spin-dependent Kerr terms.

## What Is Included

- `kerr_adm.py` implements Kerr Boyer-Lindquist ADM quantities, coordinate-time
  equations of motion, RK4 integration, high-accuracy `solve_ivp` integration,
  and diagnostics for conserved quantities.
- `hamiltonian_integrator.py` implements an implicit Hamiltonian
  discrete-gradient integrator for the same ADM Hamiltonian.  It is intended
  for long integrations where energy conservation is more important than raw
  step speed.
- `validate_kerr_adm.py` runs reproducible checks for the Schwarzschild limit,
  the Kerr turning-point example, standard Kerr geodesic formulas, and
  conservation diagnostics.
- `validate_hamiltonian_integrator.py` checks the Hamiltonian vector field,
  one implicit step, and long-step energy conservation against RK4.
- `kerr_adm_validation.ipynb` provides an interactive validation and plotting
  workflow.
- `hamiltonian_integrator_validation.ipynb` demonstrates the energy-conserving
  Hamiltonian integrator and plots a sample orbit.

## State Vector

The integrator uses

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

where `p_i = u_i` is the spatial covariant momentum used in the ADM equations.
For equatorial orbits, `p_phi` is the conserved angular momentum `L`.

## Equations

The code implements Bacchini et al.'s ADM form:

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

For Kerr spacetime in Boyer-Lindquist coordinates, the implementation uses

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

## Hamiltonian Integrator

Bacchini et al. also write the same coordinate-time equations in Hamiltonian
form:

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

The new Hamiltonian module solves an implicit discrete-gradient step,

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H),
```

with `y = (r, theta, phi, p_r, p_theta, p_phi)`.  This is the corrected
replacement for the old failed attempts that manually expanded the finite
difference equations: the implicit nonlinear system is actually solved at every
step, and near-zero coordinate increments are handled by derivative fallback
instead of direct division by a small denominator.

## Quick Start

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

## Validation Highlights

The validation script checks that:

- the `a=0` Kerr ADM right-hand side reduces to the Schwarzschild equations;
- for `a=0.995, E=0.920250, L=2, Q=0`, the outer radial turning point is
  `r = 10.6497535394809`;
- the ADM energy computed from that state returns `E = 0.920250`;
- the corrected `u^t` and `dphi/dt` match the standard Kerr geodesic formulas;
- `p_phi` remains constant and an equatorial initial condition remains in the
  equatorial plane during integration.
- the Hamiltonian integrator preserves the ADM Hamiltonian near machine
  precision in the included Schwarzschild and Kerr checks.

The old hand-expanded Kerr expression agrees in the Schwarzschild limit, but
deviates once `a != 0`.  In the tested Kerr case, the old `dphi/dt` has a
relative error of about `9.59%`, while the corrected ADM implementation keeps
the energy drift near machine precision over the validation run.

For the Hamiltonian test with `a=0.995`, `dt=1`, and `t=100`, the included
validation script reports Hamiltonian energy drift around `2e-15`, while RK4 at
the same step size is around `4e-7`.

## Notes

- The independent variable is Boyer-Lindquist coordinate time `t`.
- The implementation is intended for exterior Boyer-Lindquist coordinates
  where `Delta > 0`.
- KerrGeoPy can be used as an optional reference for trajectory shapes, but it
  is not required by this integrator.

---

# SWBH/KBH 粒子轨道 ADM 积分器

语言：English / 中文 | [日本語](README_ja.md)

本仓库是
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-)
项目的整理与完善版本。项目目标是用 Bacchini 等人 2018 年论文中的 ADM 形式测地线方程，
数值模拟 Schwarzschild 黑洞和 Kerr 黑洞周围的测试粒子轨道。

主要改进集中在 Kerr 黑洞部分。旧实现依赖手动展开后的复杂公式，这类公式很难检查，
尤其容易在含自旋参数 `a` 的项中出现符号或系数错误。本版本直接计算 ADM 量，再代入
通用运动方程，因此结构更清晰，也更适合作为可复现的公开代码。

## 文件说明

- `kerr_adm.py`：Kerr Boyer-Lindquist 坐标下的 ADM 量、坐标时间运动方程、RK4 积分、
  高精度 `solve_ivp` 积分和守恒量诊断。
- `hamiltonian_integrator.py`：同一个 ADM Hamiltonian 的隐式离散梯度积分器。它适合
  更重视长期能量守恒、而不是单步计算速度的积分任务。
- `validate_kerr_adm.py`：可重复运行的验证脚本，检查 Schwarzschild 极限、Kerr 转折点、
  标准 Kerr 测地线公式以及守恒量。
- `validate_hamiltonian_integrator.py`：验证 Hamiltonian 向量场、单步隐式求解，以及相对
  RK4 的长期能量守恒表现。
- `kerr_adm_validation.ipynb`：交互式验证和画图 notebook。
- `hamiltonian_integrator_validation.ipynb`：Hamiltonian 能量守恒积分器的验证和示例画图
  notebook。

## 状态向量

积分器使用的状态向量为：

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

其中 `p_i = u_i` 是 ADM 方程中使用的空间协变动量。对于赤道面轨道，`p_phi` 就是守恒角动量 `L`。

## 核心方程

本项目实现 Bacchini 等论文中的 ADM 形式：

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

对于 Boyer-Lindquist 坐标下的 Kerr 时空，代码中使用：

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

## Hamiltonian 积分器

Bacchini 等人也把同一组坐标时间方程写成 Hamiltonian 形式：

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

新增模块求解隐式离散梯度步：

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H)
```

其中 `y = (r, theta, phi, p_r, p_theta, p_phi)`。这部分是对旧失败尝试的替代：旧
notebook 中只是把很长的差分公式手动展开并代入预测值，但没有真正逐步求解隐式非线性方程，
而且容易在坐标增量接近 0 时出现除以小量的问题。新实现每一步都会求解隐式方程，并在增量
过小时用局部导数替代直接差分商。

## 快速开始

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

## 验证内容

验证脚本会检查：

- `a=0` 时 Kerr ADM 方程能退化为 Schwarzschild 方程；
- 对于 `a=0.995, E=0.920250, L=2, Q=0`，外侧径向转折点为
  `r = 10.6497535394809`；
- 从该初始状态重新计算得到的 ADM 能量为 `E = 0.920250`；
- 修正后的 `u^t` 和 `dphi/dt` 与标准 Kerr 测地线公式一致；
- 积分过程中 `p_phi` 保持常数，赤道面初值不会离开赤道面。
- Hamiltonian 积分器在包含的 Schwarzschild 和 Kerr 测试中能把 ADM Hamiltonian 能量漂移
  保持在接近机器精度的量级。

旧的手动展开 Kerr 公式在 Schwarzschild 极限下可以通过检查，但当 `a != 0` 时会偏离正确
结果。在测试案例中，旧公式的 `dphi/dt` 相对误差约为 `9.59%`；修正后的 ADM 实现在验证
积分中的能量漂移保持在接近机器精度的量级。

在 Hamiltonian 测试中，`a=0.995`、`dt=1`、`t=100` 时，验证脚本报告的 Hamiltonian
能量漂移约为 `2e-15`，而同样步长下 RK4 约为 `4e-7`。

## 说明

- 积分自变量是 Boyer-Lindquist 坐标时间 `t`。
- 当前实现适用于 `Delta > 0` 的 Boyer-Lindquist 外部区域。
- KerrGeoPy 可以作为可选参考来比较轨道形状，但不是本积分器的必要依赖。
