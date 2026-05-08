# SWBH/KBH Particle Orbit Integrators

Languages: [English](#english) | [中文](#中文) | [日本語](#日本語)

---

## English

This repository is a cleaned-up and extended version of
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-).
It provides numerical tools for test-particle orbits around Schwarzschild and
Kerr black holes using the ADM form of the coordinate-time geodesic equations
from Bacchini et al. (2018).

The project now contains two related integration modes in one codebase:

- **ADM geodesic integration**: direct evaluation of the Kerr ADM quantities,
  then integration with RK4 or high-accuracy `solve_ivp`.
- **Hamiltonian energy-conserving integration**: an implicit discrete-gradient
  method for the same ADM Hamiltonian, intended for long integrations where
  energy conservation is important.

### Main Files

- `kerr_adm.py`: Kerr Boyer-Lindquist ADM quantities, equations of motion,
  RK4 integration, `solve_ivp` wrapper, and conserved-quantity diagnostics.
- `hamiltonian_integrator.py`: implicit Hamiltonian discrete-gradient
  integrator based on
  `H = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i`.
- `validate_kerr_adm.py`: checks the corrected ADM equations, Schwarzschild
  limit, Kerr turning point, standard Kerr geodesic formulas, and conservation
  diagnostics.
- `validate_hamiltonian_integrator.py`: checks the Hamiltonian vector field,
  implicit-step convergence, energy conservation, and a long near-turning-point
  stress case.
- `kerr_adm_validation.ipynb`: notebook for ADM validation and trajectory plots.
- `hamiltonian_integrator_validation.ipynb`: notebook for Hamiltonian
  energy-conservation validation and trajectory plots.

### State Vector

Both integration modes use

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

where `p_i = u_i` is the spatial covariant momentum.  For equatorial orbits,
`p_phi` is the conserved angular momentum `L`.

### ADM Equations

The ADM implementation uses

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

For Kerr spacetime in Boyer-Lindquist coordinates:

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

### Hamiltonian Integrator

Bacchini et al. also express the same coordinate-time system as a Hamiltonian
system:

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

The Hamiltonian module solves the implicit discrete-gradient step

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H)
```

This replaces the fragile hand-expanded finite-difference formulas from the
older experiments.  The nonlinear implicit system is solved at every step, and
near-zero coordinate increments use a derivative fallback instead of direct
division by a small denominator.

### Quick Start

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

To open the notebooks:

```bash
jupyter notebook kerr_adm_validation.ipynb
jupyter notebook hamiltonian_integrator_validation.ipynb
```

### Validation Highlights

The validation scripts check that:

- the Kerr ADM equations reduce to the Schwarzschild case when `a=0`;
- for `a=0.995, E=0.920250, L=2, Q=0`, the outer radial turning point is
  `r = 10.6497535394809`;
- the corrected `u^t` and `dphi/dt` match standard Kerr geodesic formulas;
- `p_phi` remains constant and equatorial initial data remain equatorial;
- the Hamiltonian integrator keeps energy near machine precision in the
  included long-time checks.

For the stress case `a=0.995, E=0.91623509, L=2, Q=0, dt=0.3, t=1000`, the
Hamiltonian validation currently gives a maximum residual below `1e-10` and
global energy drift around `5e-14`.

### Notes

- The independent variable is Boyer-Lindquist coordinate time `t`.
- The implementation targets exterior Boyer-Lindquist coordinates where
  `Delta > 0`.
- KerrGeoPy can be used as an optional trajectory reference, but it is not a
  dependency of this project.

---

## 中文

本仓库是
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-)
的整理、修正和扩展版本。项目用于数值计算 Schwarzschild 黑洞和 Kerr 黑洞周围的测试粒子轨道，
核心方程来自 Bacchini 等人 2018 年论文中的坐标时间 ADM 形式测地线方程。

现在本项目把两类积分方法统一在同一个代码库中：

- **ADM 测地线积分**：直接计算 Kerr 的 ADM 量，然后用 RK4 或高精度 `solve_ivp` 积分。
- **Hamiltonian 能量守恒积分**：对同一个 ADM Hamiltonian 使用隐式离散梯度方法，适合更重视
  长时间能量守恒的计算。

### 主要文件

- `kerr_adm.py`：Kerr Boyer-Lindquist 坐标下的 ADM 量、运动方程、RK4 积分、`solve_ivp`
  封装和守恒量诊断。
- `hamiltonian_integrator.py`：隐式 Hamiltonian 离散梯度积分器，使用
  `H = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i`。
- `validate_kerr_adm.py`：验证修正后的 ADM 方程、Schwarzschild 极限、Kerr 转折点、标准
  Kerr 测地线公式和守恒量。
- `validate_hamiltonian_integrator.py`：验证 Hamiltonian 向量场、隐式步收敛、能量守恒，以及
  外侧转折点附近的长时间压力测试。
- `kerr_adm_validation.ipynb`：ADM 验证和轨道画图 notebook。
- `hamiltonian_integrator_validation.ipynb`：Hamiltonian 能量守恒验证和轨道画图 notebook。

### 状态向量

两种积分方法都使用

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

其中 `p_i = u_i` 是空间协变动量。对于赤道面轨道，`p_phi` 是守恒角动量 `L`。

### ADM 方程

ADM 实现使用

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

对于 Boyer-Lindquist 坐标下的 Kerr 时空：

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

### Hamiltonian 积分器

Bacchini 等人也把同一组坐标时间方程写成 Hamiltonian 系统：

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

Hamiltonian 模块求解隐式离散梯度步：

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H)
```

这部分替代旧实验中手动展开的有限差分长公式。新代码每一步都会真正求解隐式非线性系统，
并且在坐标增量接近 0 时使用局部导数作为回退，避免直接除以很小的数。

### 快速开始

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

打开 notebook：

```bash
jupyter notebook kerr_adm_validation.ipynb
jupyter notebook hamiltonian_integrator_validation.ipynb
```

### 验证内容

验证脚本会检查：

- `a=0` 时 Kerr ADM 方程能退化为 Schwarzschild 情况；
- 对于 `a=0.995, E=0.920250, L=2, Q=0`，外侧径向转折点为
  `r = 10.6497535394809`；
- 修正后的 `u^t` 和 `dphi/dt` 与标准 Kerr 测地线公式一致；
- `p_phi` 保持常数，赤道面初值不会离开赤道面；
- Hamiltonian 积分器在项目包含的长时间测试中能把能量漂移保持在接近机器精度的量级。

对于压力测试 `a=0.995, E=0.91623509, L=2, Q=0, dt=0.3, t=1000`，当前 Hamiltonian
验证的最大残差低于 `1e-10`，全局能量漂移约为 `5e-14`。

### 说明

- 积分自变量是 Boyer-Lindquist 坐标时间 `t`。
- 当前实现适用于 `Delta > 0` 的 Boyer-Lindquist 外部区域。
- KerrGeoPy 可以作为可选参考来比较轨道形状，但不是本项目的必要依赖。

---

## 日本語

このリポジトリは
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-)
を整理、修正、拡張したものです。Bacchini らの 2018 年論文で使われている座標時刻の ADM
形式の測地線方程式に基づき、Schwarzschild ブラックホールおよび Kerr ブラックホール周囲の
テスト粒子軌道を数値計算します。

現在、このプロジェクトには 2 種類の積分方法が同じコードベースに含まれています。

- **ADM 測地線積分**：Kerr の ADM 量を直接計算し、RK4 または高精度 `solve_ivp` で積分します。
- **Hamiltonian エネルギー保存積分**：同じ ADM Hamiltonian に対して陰的な離散勾配法を使い、
  長時間積分でのエネルギー保存を重視します。

### 主なファイル

- `kerr_adm.py`：Kerr Boyer-Lindquist 座標での ADM 量、運動方程式、RK4 積分、`solve_ivp`
  ラッパー、保存量診断を実装しています。
- `hamiltonian_integrator.py`：陰的 Hamiltonian 離散勾配積分器です。
  `H = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i` を使います。
- `validate_kerr_adm.py`：修正済み ADM 方程式、Schwarzschild 極限、Kerr の転回点、標準的な
  Kerr 測地線公式、保存量を検証します。
- `validate_hamiltonian_integrator.py`：Hamiltonian ベクトル場、陰的ステップの収束、エネルギー
  保存、外側転回点付近の長時間ストレスケースを検証します。
- `kerr_adm_validation.ipynb`：ADM 検証と軌道描画用の notebook です。
- `hamiltonian_integrator_validation.ipynb`：Hamiltonian エネルギー保存検証と軌道描画用の
  notebook です。

### 状態ベクトル

両方の積分方法で次の状態ベクトルを使います。

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

ここで `p_i = u_i` は空間共変運動量です。赤道面軌道では、`p_phi` が保存角運動量 `L` です。

### ADM 方程式

ADM 実装では次を使います。

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

Boyer-Lindquist 座標の Kerr 時空では次の量を使います。

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

### Hamiltonian 積分器

Bacchini らは同じ座標時刻の方程式を Hamiltonian 系としても表しています。

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

Hamiltonian モジュールでは、次の陰的な離散勾配ステップを解きます。

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H)
```

これは、以前の実験で使っていた手展開の長い有限差分式を置き換えるものです。各ステップで
陰的な非線形方程式を実際に解き、座標増分が 0 に近い場合は小さな分母で割らず、局所微分を
フォールバックとして使います。

### クイックスタート

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

notebook を開く場合:

```bash
jupyter notebook kerr_adm_validation.ipynb
jupyter notebook hamiltonian_integrator_validation.ipynb
```

### 検証内容

検証スクリプトでは次を確認します。

- `a=0` のとき Kerr ADM 方程式が Schwarzschild の場合へ退化すること。
- `a=0.995, E=0.920250, L=2, Q=0` の場合、外側の動径転回点が
  `r = 10.6497535394809` になること。
- 修正後の `u^t` と `dphi/dt` が標準的な Kerr 測地線公式と一致すること。
- `p_phi` が保存され、赤道面初期条件が赤道面に留まること。
- Hamiltonian 積分器が、同梱の長時間テストでエネルギー誤差をほぼ機械精度に保つこと。

ストレスケース `a=0.995, E=0.91623509, L=2, Q=0, dt=0.3, t=1000` では、現在の
Hamiltonian 検証で最大残差は `1e-10` 未満、全体のエネルギードリフトは約 `5e-14` です。

### 注意

- 独立変数は Boyer-Lindquist 座標時刻 `t` です。
- 現在の実装は `Delta > 0` の Boyer-Lindquist 外部領域を対象にしています。
- KerrGeoPy は軌道形状の任意の参照として利用できますが、本プロジェクトの必須依存関係ではありません。
