[![DOI](https://zenodo.org/badge/761651757.svg)](https://doi.org/10.5281/zenodo.19396475)
![CUDA Fortran](https://img.shields.io/badge/CUDA_Fortran-GPU_Accelerated-76B900)
![Modern Fortran](https://img.shields.io/badge/Modern_Fortran-yes-success)
[![Python](https://img.shields.io/badge/Python-3.10+-3776ab?style=flat&logo=python&logoColor=white)](https://python.org)

# OUxSBLI

**OUxSBLI** は CUDA Fortran で書かれた、GPU で高速化した圧縮性流れの CFD ソルバーである。パラメトリックな計算を実行するための Python API を備える。

構造格子上で圧縮性 Euler / Navier-Stokes / LES 方程式を陽的な高次精度差分法で解き、HPC SDK を用いて NVIDIA GPU 上で MPI 並列により実行する。

---

## クイックスタート

```bash
# Install fypp (required at build time)
pip install fypp

# Build the NS Taylor-Green vortex case
cd 3D_solver/NSTGV
cmake -B build && cmake --build build -j

# Run with 2 MPI ranks
cd build && mpirun -n 2 ./a.out
```

Python API を使うこともできる。

```python
from ouxsbli import Case

case = Case(
    source   = "3D_solver/NSTGV",
    workdir  = "/tmp/my_run",
    visc     = "NS",
    scheme   = "SLAU",
    accuracy = 6,
    nx = 128, ny = 128, nz = 128,
)
case.build()
case.run(nranks=2)
```

---

## 主な機能

| 機能 | 説明 |
|---------|-------------|
| **KEEP スキーム** | 運動エネルギーとエントロピーを保存する。滑らかな渦流れに最適 |
| **SLAU / HRSLAU2** | 低散逸 AUSM。衝撃波を含む圧縮性乱流に対して頑健 |
| **Hybrid スキーム** | Ducros の膨張センサーによる KEEP ↔ SLAU のブレンド |
| **高次精度ステンシル** | 2 次、4 次、6 次精度の空間離散化 |
| **TVD 再構成** | tvd および hybrid リミッター |
| **TVD-RK3 / RK4** | 3 段および 4 段の時間積分 |
| **MPI 領域分割** | 通信をオーバーラップさせた z 方向分割 |
| **精度モード** | FP64(既定)、double-float (DF)(`PREC='DF'`)、FP32(`PREC='FP32'`、2D)、および混合精度の KEEP/WENO。[精度モード](precision.md)を参照 |
| **曲線座標ソルバー** | 翼・翼型ケース向けの O 型格子(NACA 0012、圧縮コーナー) |
| **Python API** | パラメトリック計算と収束性検証のための `Case` クラス |

---

## ソルバーとケース

### 3D 直交格子 (`3D_solver/`)

| ケース | 物理モデル | 説明 |
|------|---------|-------------|
| BL   | NS | 準 2 次元の層流平板境界層(2D_solver/BL を押し出したもの。Blasius 解で検証) |
| DHIT | NS | 減衰一様等方性乱流 |
| ETGV | Euler | エントロピー保存 Taylor-Green 渦 |
| EVC  | Euler | 準 2 次元の Euler 渦移流(2D_solver/EVC を押し出したもの。格子収束の検証) |
| IVST | Euler | 非粘性の滑らかな渦のテストケース |
| KHI  | Euler | Kelvin-Helmholtz 不安定性 |
| NSTGV | NS | NS Taylor-Green 渦(Re=1600、M=1.25) |
| OS   | Euler | 準 2 次元の斜め衝撃波と壁面反射(2D_solver/OS を押し出したもの。Rankine-Hugoniot 関係で検証) |
| SBLI | NS | 衝撃波・境界層干渉 |
| STZ  | NS | z 方向 MPI ハロー交換の検証 |
| TBL  | LES | 乱流境界層 |

### 2D ソルバー (`2D_solver/`)

| ケース | 物理モデル | 説明 |
|------|---------|-------------|
| BL   | NS | 超音速層流境界層 |
| DSL  | Euler | 二重せん断層 |
| EVC  | Euler | Euler 渦移流 |
| OS   | Euler | 斜め衝撃波(M=2、θ=8°) |
| SBLI | NS | 2 次元衝撃波・境界層干渉 |
| ST   | Euler | Sod 衝撃波管 |
| TURB | NS | 強制された弱圧縮性 2 次元乱流(Ma 0.3、周期境界) |

### 曲線座標 (`3D_solver_curv/`)

| ケース | 物理モデル | 説明 |
|------|---------|-------------|
| NACA | NS | O 型格子上の NACA 0012 翼型 |
| CORN | NS | 圧縮コーナー(M=2、θ=8°) |

---

## 検証

### 超音速 Taylor-Green 渦

結果は Lusher & Sandham (2021) と整合する。設定は Re=1600、M=1.25、格子 512³ である。

<div align="center">
  <img src="img/Ek.png" alt="TGV の運動エネルギー" width="420">
  <img src="img/enstrophy.png" alt="TGV の全エンストロフィー" width="420">
</div>

### 衝撃波・境界層干渉 (SBLI)

<div align="center">
  <img src="img/sbli_2d.png" alt="SBLI" width="800">
</div>

### NACA 0012 翼型

<div align="center">
  <img src="img/naca_p.gif" alt="NACA 0012 の圧力" width="800">
</div>

---

## 関連論文

Jun Hatayama, Kento Tanaka, and Toshinori Kouchi. "Nonlinear causal relationship between separation bubbles and reflected shock wave in shock wave/turbulent boundary layer interaction based on information theory." *Computers & Fluids* (2026): 107016.

```bibtex
@article{hatayama2026nonlinear,
  title={Nonlinear causal relationship between separation bubbles and reflected shock wave
         in shock wave/turbulent boundary layer interaction based on information theory},
  author={Hatayama, Jun and Tanaka, Kento and Kouchi, Toshinori},
  journal={Computers \& Fluids},
  pages={107016},
  year={2026},
  publisher={Elsevier}
}
```

---

## ライセンス

BSD 3-Clause License.
