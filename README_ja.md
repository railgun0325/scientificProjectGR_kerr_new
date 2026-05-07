# SWBH/KBH 粒子軌道 ADM 積分器

言語: [English / 中文](README.md) | 日本語

このリポジトリは
[railgun0325/SWBH_KBH-particle-orbit-](https://github.com/railgun0325/SWBH_KBH-particle-orbit-)
の整理・改良版です。Bacchini らの 2018 年の論文で用いられている ADM 形式の測地線方程式に
基づき、Schwarzschild ブラックホールおよび Kerr ブラックホール周囲のテスト粒子軌道を
数値的に計算します。

主な改良点は Kerr ブラックホール部分です。以前の実装では、手作業で展開した非常に長い
式を直接使っていました。この方法では、スピンパラメータ `a` を含む項で符号や係数の誤りを
見つけにくくなります。本版では ADM 量を直接計算し、それを一般的な運動方程式へ代入する
ため、式の構造が明確で、検証もしやすくなっています。

## 内容

- `kerr_adm.py`：Kerr 時空の Boyer-Lindquist 座標における ADM 量、座標時刻での運動方程式、
  RK4 積分、高精度 `solve_ivp` 積分、保存量の診断を実装しています。
- `hamiltonian_integrator.py`：同じ ADM Hamiltonian に対する陰的な離散勾配積分器です。
  長時間積分でエネルギー保存を重視する場合に使います。
- `validate_kerr_adm.py`：Schwarzschild 極限、Kerr の転回点、標準的な Kerr 測地線公式、
  保存量を検証するスクリプトです。
- `validate_hamiltonian_integrator.py`：Hamiltonian ベクトル場、1 ステップの陰的解法、
  RK4 とのエネルギー保存比較を検証します。
- `kerr_adm_validation.ipynb`：検証と軌道描画を対話的に確認するための notebook です。
- `hamiltonian_integrator_validation.ipynb`：Hamiltonian 積分器の検証とサンプル軌道描画用の
  notebook です。

## 状態ベクトル

積分器で用いる状態ベクトルは次の通りです。

```text
y = (r, theta, phi, p_r, p_theta, p_phi)
```

ここで `p_i = u_i` は ADM 方程式で用いる空間共変運動量です。赤道面軌道では、`p_phi` は
保存角運動量 `L` に対応します。

## 方程式

本コードは Bacchini らの ADM 形式を実装しています。

```text
dx^i/dt = gamma^ij p_j / u^0 - beta^i

dp_i/dt = -alpha u^0 partial_i alpha
          + p_k partial_i beta^k
          - (p_j p_k / 2u^0) partial_i gamma^jk

u^0 = sqrt(gamma^ij p_i p_j + epsilon) / alpha
```

Boyer-Lindquist 座標の Kerr 時空では、次の量を使います。

```text
Sigma = r^2 + a^2 cos^2(theta)
Delta = r^2 - 2Mr + a^2
A = (r^2 + a^2)^2 - a^2 Delta sin^2(theta)
alpha = sqrt(Sigma Delta / A)
beta^phi = -2Mar / A
gamma^ij = diag(Delta/Sigma, 1/Sigma, Sigma/(A sin^2(theta)))
```

## Hamiltonian 積分器

Bacchini らは同じ座標時刻の方程式を Hamiltonian 形式でも書いています。

```text
H(x, p) = alpha sqrt(gamma^ij p_i p_j + epsilon) - beta^i p_i
```

新しいモジュールでは、次の陰的な離散勾配ステップを解きます。

```text
(y_{n+1} - y_n) / dt = J * discrete_gradient(H)
```

ここで `y = (r, theta, phi, p_r, p_theta, p_phi)` です。これは、以前の notebook で失敗
していた手展開の差分式を置き換えるものです。各ステップで陰的な非線形方程式を実際に解き、
座標増分が 0 に近い場合は小さい分母で割らず、局所微分で正則化します。

## クイックスタート

```bash
git clone https://github.com/railgun0325/scientificProjectGR_kerr_new.git
cd scientificProjectGR_kerr_new
python -m pip install numpy scipy matplotlib nbformat nbclient
python validate_kerr_adm.py
python validate_hamiltonian_integrator.py
```

## 検証内容

検証スクリプトでは次を確認します。

- `a=0` のとき、Kerr ADM 方程式が Schwarzschild 方程式へ正しく退化すること。
- `a=0.995, E=0.920250, L=2, Q=0` の場合、外側の動径方向転回点が
  `r = 10.6497535394809` になること。
- その初期状態から計算される ADM エネルギーが `E = 0.920250` に戻ること。
- 修正後の `u^t` と `dphi/dt` が標準的な Kerr 測地線公式と一致すること。
- 積分中に `p_phi` が保存され、赤道面初期条件が赤道面に留まること。
- Hamiltonian 積分器が、同梱の Schwarzschild および Kerr テストで ADM Hamiltonian の
  エネルギー誤差をほぼ機械精度に保つこと。

以前の手展開された Kerr 式は Schwarzschild 極限では正しく見えますが、`a != 0` では正しい
結果から外れます。検証ケースでは、以前の式の `dphi/dt` には約 `9.59%` の相対誤差があり、
修正後の ADM 実装では検証積分中のエネルギー誤差がほぼ機械精度に保たれます。

Hamiltonian テストでは、`a=0.995`、`dt=1`、`t=100` の条件で Hamiltonian のエネルギー
誤差は約 `2e-15`、同じステップ幅の RK4 では約 `4e-7` になります。

## 注意

- 独立変数は Boyer-Lindquist 座標時刻 `t` です。
- 現在の実装は `Delta > 0` の Boyer-Lindquist 外部領域を対象としています。
- KerrGeoPy は軌道形状の任意の参照として利用できますが、本積分器の必須依存関係ではありません。
