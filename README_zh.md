# 修复版 Kerr ADM 轨道积分器

这个文件夹独立于原始项目 `D:/study/scientificProjectGR`。原始代码没有被修改。

## 文件说明

- `kerr_adm.py`：实现 Kerr 黑洞 Boyer-Lindquist 坐标下的 ADM 量，并按照 Bacchini 等论文中的公式 (6)-(8) 计算测地线方程。
- `validate_kerr_adm.py`：自动验证脚本，用来检查 Schwarzschild 极限、Kerr 论文初始条件、标准 Kerr 测地线公式，以及积分过程中的守恒量。
- `kerr_adm_validation.ipynb`：交互式验证和画图 notebook，包含旧公式与新 ADM 公式的数值对比。
- `README.md`：英文说明。
- `README_zh.md`：本中文说明。

## 状态向量定义

积分器使用的状态向量为：

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

其中 `p_i = u_i`，是 ADM 方程中使用的空间协变动量。对于赤道面轨道，`p_phi` 就是守恒角动量 `L`。

## 核心修复

原来的 Kerr notebook 使用了手动展开后的六个复杂方程。问题主要出现在 Kerr 自旋项相关的部分：

- `u^0` 中的 lapse 因子展开不正确。
- `dphi/dt` 中的 frame-dragging 项与标准 Kerr ADM 分解不一致。
- 这些错误项都依赖自旋参数 `a`，所以当 `a=0` 时会自动退化消失，导致原代码在 Schwarzschild 情况下看起来是正确的。

修复版不再依赖手工展开的长公式，而是直接实现 ADM 原方程：

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

这样公式结构更清楚，也更容易检查每一项。

## 运行验证

在 PowerShell 中运行：

```powershell
cd D:/study/scientificProjectGR_kerr_fixed
python validate_kerr_adm.py
```

通过验证时会看到：

- `a=0` 时，新 Kerr ADM 方程与 Schwarzschild 方程逐项一致。
- 对于论文中的 Kerr 例子 `a=0.995, E=0.920250, L=2, Q=0`，外侧径向转折点为：

```text
r = 10.6497535394809
```

- 从该初始状态重新计算得到的 ADM 能量为：

```text
E = 0.920250
```

- 修复后的 `u^t` 和 `dphi/dt` 与标准 Kerr 测地线公式一致。
- 旧展开式在 `a=0` 时仍然能通过，但在 `a=0.995` 时会与修复版明显不同。

## 当前验证结果

本目录中的代码已运行过验证脚本，关键输出为：

```text
PASS Schwarzschild a=0 regression
Outer turning point: r = 10.6497535394809
PASS Kerr energy from ADM state
PASS Kerr u^t standard formula
PASS Kerr dphi/dt standard formula
PASS Old expanded formula also works when a=0
dphi relative error in old formula = 9.589454e-02
Energy drift over t=500: 9.992e-16
p_phi drift over t=500: 0.000e+00
equatorial theta drift over t=500: 1.332e-15
PASS integration conservation diagnostics
```

也就是说，旧公式在 `a=0.995` 时 `dphi/dt` 的相对误差约为 `9.59%`，而修复后的 ADM 实现在长时间积分中能量漂移约为 `1e-15` 量级。

## 使用建议

- 继续保留原项目作为记录和对照。
- 后续 Kerr 轨道计算优先使用 `kerr_adm.py` 中的 ADM 实现。
- 如果需要快速检查公式或画轨道，打开 `kerr_adm_validation.ipynb`。
- KerrGeoPy 可以继续作为参考解或轨道形状对照，但不再作为本修复版积分器的主依赖。
