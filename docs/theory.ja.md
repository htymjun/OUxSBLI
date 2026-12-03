# 数値計算法

本ページでは、OUxSBLI に実装されている支配方程式、離散化スキーム、時間積分法を説明する。

---

## 支配方程式

OUxSBLI は保存形の圧縮性 Navier-Stokes 方程式を解く。状態量ベクトルと流束は次のとおりである。

$$
\mathbf{Q} = \begin{pmatrix} \rho \\ \rho u \\ \rho v \\ \rho w \\ \rho E \end{pmatrix}, \qquad
\frac{\partial \mathbf{Q}}{\partial t} + \frac{\partial \mathbf{E}}{\partial x} + \frac{\partial \mathbf{F}}{\partial y} + \frac{\partial \mathbf{G}}{\partial z} = \frac{\partial \mathbf{E}_v}{\partial x} + \frac{\partial \mathbf{F}_v}{\partial y} + \frac{\partial \mathbf{G}_v}{\partial z}
$$

ここで ρ は密度、(u, v, w) は速度成分、E は単位質量あたりの全エネルギーである。

### 配列レイアウト

保存変数は `Q(nx, 5, ny, nz)` = [ρ, ρu, ρv, ρw, ρE] として格納する。流束配列は添字範囲を切り詰めて使う。E 流束は y/z 方向、F 流束は x/z 方向、G 流束は x/y 方向の境界点を除く。

### 物理モデル

| `VISC` | 解く方程式 |
|--------|-----------------|
| `'Euler'` | 非粘性の圧縮性 Euler 方程式(粘性項なし) |
| `'NS'` | Sutherland 粘性を用いた圧縮性 Navier-Stokes 方程式 |
| `'LES'` | selective mixed-scale サブグリッド応力モデルを加えた NS |

---

## 対流スキーム

4 つのスキームはすべてコンパイル時に `calc_flux_base.f90.fypp` から振り分けられる。各スキームは、ゴーストセルを扱う境界用カーネルと、内部専用のカーネル(冗長な境界判定を省いて GPU の占有率を上げる)を持つ。

### KEEP — Kinetic Energy and Entropy Preserving

`SCHEME = 'KEEP'`

KEEP スキームは、等間隔格子上で運動エネルギーとエントロピーを離散的に保存する分離形の差分法である。数値散逸を生じないため、人工散逸が物理を損なう滑らかな渦流れ(Taylor-Green 渦)に最適である。

- **ファイル:** `calc_keep_kernel.f90.fypp`, `calc_keep_kernel_internal.f90.fypp`
- **適するケース:** ETGV
- **適さないケース:** 衝撃波を含む流れ(風上化を行わないため)

### SLAU — Simple Low-dissipation AUSM

`SCHEME = 'SLAU'` または `SCHEME = 'SLAU'` と `SLAU_VARIANT = 'HRSLAU2'`

SLAU は AUSM 系の圧力ベースの全速度 Riemann ソルバーである。HRSLAU2(High Resolution SLAU2)は人工散逸がより小さい。どちらの変種も風上型の散逸を加え、衝撃波や接触不連続での数値不安定を抑える。

- **ファイル:** `calc_slau_kernel.f90.fypp`, `calc_slau_kernel_internal.f90.fypp`
- **変種:** `SLAU_VARIANT = 'SLAU'` または `'HRSLAU2'`(既定)
- **適するケース:** SBLI、TBL、BL、OS など衝撃波を含むケース全般

### Hybrid — Ducros センサーによる KEEP ↔ SLAU

`SCHEME = 'Hybrid'`

Hybrid スキームは、膨張に基づく Ducros センサーを用いて KEEP(滑らかな領域)と SLAU(衝撃波近傍)をブレンドする。

$$
\Phi_D = \frac{(\nabla \cdot \mathbf{u})^2}{(\nabla \cdot \mathbf{u})^2 + |\nabla \times \mathbf{u}|^2 + \epsilon}
$$

Φ_D ≈ 0(渦度が支配的な滑らかな流れ)ではスキームは KEEP に帰着し、Φ_D ≈ 1(膨張が支配的な衝撃波近傍)では SLAU に切り替わる。このため Hybrid スキームは、衝撃波を含む乱流(TBL、高解像度の SBLI)に適する。

- **ファイル:** `calc_hybrid_kernel.f90.fypp`, `calc_hybrid_kernel_internal.f90.fypp`
- **適するケース:** TBL、滑らかな領域と衝撃波が混在する流れ

---

## 粘性スキーム

### Gaitonde-Visbal 2 次精度 (`ORDER = 2` または `VISC_ORDER = 2`)

Gaitonde と Visbal の曲線座標と整合する定式化に従い、粘性流束を中心差分で離散化する。直交格子ソルバー(`calc_visc2.f90.fypp`)と曲線座標ソルバー(`calc_visc2_curv.f90`)の両方で使う。

### ME4-Base 4 次/6 次精度 (`ORDER = 4` または `6`、あるいは `VISC_ORDER = 4` または `6`)

ME4-Base スキームに基づく高次精度のコンパクトな粘性ステンシルである。ステンシル幅と MPI ハロー幅が広がる代わりに、十分に解像された DNS/LES でより高い精度が得られる。

- **3D 直交格子ソルバー (`3D_solver/`):** `calc_visc_high.f90.fypp` / `calc_visc_high_internal.f90.fypp` — 4 次と 6 次で共通の、境界を考慮したカーネル対を 1 組持ち、`VISC_ORDER` で振り分ける。
- **2D ソルバー (`2D_solver/`):** `calc_visc4.f90.fypp` / `calc_visc4_internal.f90.fypp` — 4 次精度のみ。2D ソルバーは共通の `_high` カーネルへのリファクタリングを行っていない。

粘性ステンシルの次数は、`config.fypp` の `VISC_ORDER` により対流項の次数とは独立に設定できる。

---

## 時間積分

### TVD Runge-Kutta 3 (`RK = 3`)

Shu-Osher の 3 段 3 次精度 TVD(total-variation-diminishing)Runge-Kutta 法である。全ケースの既定。安定限界は CFL ≤ 1(高次精度ステンシルと陽的な粘性項を用いる場合、実用上は CFL ≈ 0.03)。

### 古典的 Runge-Kutta 4 (`RK = 4`)

標準的な 4 段 4 次精度の古典的 RK 法である。1 ステップあたりの精度は高いが TVD 性はない。安定性が主な懸念とならない、滑らかな非粘性問題に用いる。

---

## MPI 領域分割

### オーバーラップ付き z 方向分割 (`COMMZ = True`)

検証ケース STZ で有効にしている。非ブロッキングの MPI ハロー交換を発行し、MPI 通信中に内部の流束カーネルを実行し、交換完了後にハロー部の流束を計算する。オーバーラップ深さは `ORDER // 2` に等しい(2 次、4 次、6 次精度でそれぞれゴーストセル 1、2、3 個)。

> **制約:** `COMMZ = True` と `RESCALE = True` は併用できない。

---

## 曲線座標ソルバー

`3D_solver_curv/` は、2 次元の O 型格子 (ξ, η) とスパン方向に一様な z 方向からなる格子を扱う。直交格子ソルバーとの主な違いは以下のとおりである。

- 格子メトリック係数(ξ_x, ξ_y, η_x, η_y)とヤコビアンをデバイス上に保持する。
- 保存変数は Q × J_2D × Δz として格納し、カーネルに渡す前に基本変数に変換する。
- E 流束と F 流束は面積でスケーリングされる(面積因子 S_ξ または S_η を含む)が、G 流束はされない。
- 対応するのは KEEP、SLAU、Hybrid のみである。`calc_flux_base_curv.f90` には LES は実装されていない。
