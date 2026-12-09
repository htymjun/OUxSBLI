# 設定ガイド

OUxSBLI は [fypp](https://fypp.readthedocs.io/) を使い、ビルド時に Fortran ソースを特殊化する。物理モデル、対流スキーム、空間精度、境界条件といったコンパイル時の選択は、各ケースディレクトリ内の `config.fypp` に記述する。格子サイズ、物理パラメータ、GPU のスレッドブロックサイズは別ファイルの `mod_globals.f90` が保持する。

## 仕組み

```
config.fypp          ← edit this to change physics/scheme/BCs
     │
     ▼ cmake --build (fypp runs automatically)
src/calc_flux_base.f90.fypp ──► build/calc_flux_base.f90
src/calc_time_dev.f90.fypp  ──► build/calc_time_dev.f90
src/mod_constant.f90.fypp   ──► build/mod_constant.f90
     ...
```

CMake は `config.fypp` の変更を検出し、影響を受けるすべてのテンプレートに対して fypp を再実行する。`build/` 内に生成される `.f90` ファイルはビルドのたびに上書きされるため、**直接編集してはならない**。

---

## config.fypp リファレンス

コンパイル時のオプションはすべてここで設定する。`config.fypp` にないスイッチは「省略時」列の
既定値をとる。「必須」はすべてのケースで設定が必要であることを意味する。値は大文字と小文字を
区別する（`'df'` ではなく `'DF'`）。

### 物理モデルと離散化

| 変数 | 値 | 省略時 | 対応ソルバー | 効果 |
|----------|--------|------------|---------|--------|
| `VISC` | `'Euler'`, `'NS'`, `'LES'` | 必須 | すべて | 物理モデル |
| `SCHEME` | `'KEEP'`, `'SLAU'`, `'Hybrid'` | 必須 | すべて | 対流流束スキーム |
| `ORDER` | `2`, `4`, `6` | 必須 | すべて | 空間精度（対流・粘性ステンシル、ゴーストセル） |
| `VISC_ORDER` | `2`, `4`, `6` | 3D：`ORDER`；2D：`ORDER` ≥ 4 なら `4`、それ以外は `2` | すべて | 粘性ステンシルの次数 |
| `TVD` | `'none'`, `'tvd'`, `'hybrid'` | 必須 | すべて | MUSCL 再構成の TVD リミタ |
| `SLAU_VARIANT` | `'SLAU'`, `'HRSLAU2'` | 必須 | すべて | SLAU 流束の種類 |
| `RECON` | `'MUSCL'`, `'WENO'` | `'MUSCL'` | 3D, 2D | SLAU 系の面再構成。`'WENO'`（WENO5-Z）には `ORDER = 6` と `SCHEME = 'SLAU'` または `'Hybrid'` が必要 |
| `RIEMANN` | `'SLAU'`, `'LF'` | `'SLAU'` | 3D, 2D | SLAU 系カーネルの面流束：SLAU（`SLAU_VARIANT`）または局所 Lax-Friedrichs。`'LF'` には `SCHEME = 'SLAU'` または `'Hybrid'` が必要 |
| `RK` | `3`, `4` | 必須 | すべて | Runge-Kutta の段数（TVD-RK3 または古典的 RK4） |
| `RESCALE` | `True`, `False` | 必須 | すべて（`True`：3D のみ） | SBLI の参照状態リスケーリング |

### 精度

使い方と許される組み合わせは [精度モード](precision.md) を参照。

| 変数 | 値 | 省略時 | 対応ソルバー | 効果 |
|----------|--------|------------|---------|--------|
| `PREC` | `'FP64'`, `'DF'`, `'FP32'` | `'FP64'` | DF：3D, 2D；FP32：2D | ソルバー全体の状態量の精度。`'DF'`：double-float (DF)（FmaX）；`'FP32'`：単精度 (FP32) |
| `KEEP_PREC` | `'FP64'`, `'MIXED'` | `'FP64'` | 3D | 差分先行の混合精度による KEEP 流束（状態量は FP64）。`SCHEME = 'KEEP'`、`PREC = 'FP64'` が必要 |
| `WENO_PREC` | `'FP64'`, `'W32P64'`, `'MIXED'` | `'FP64'` | 3D, 2D | WENO5-Z 内部の精度。`RECON = 'WENO'` のときのみ効果がある。`PREC = 'FP64'` が必要 |
| `OUTPUT_PRECISION` | `4`, `8` | `4` | すべて | VTK 出力の浮動小数点サイズ（real*4 または real*8）。`PREC` とは独立。単精度では 6 次精度の収束傾向や厳しい Cf の許容値を解像できないため、EVC/BL/OS の検証テストは `8` を設定する |

### 境界、並列化、入出力

| 変数 | 値 | 省略時 | 対応ソルバー | 効果 |
|----------|--------|------------|---------|--------|
| `BC_X` | `True`, `False` | `True` | すべて | x 方向の壁面/流入境界条件（`False` → 周期） |
| `BC_Y` | `True`, `False` | `True` | すべて | y 方向について同様 |
| `BC_Z` | `True`, `False` | `False` | 3D | z 方向について同様 |
| `COMMZ` | `True`, `False` | `False` | 3D | 通信を重ね合わせた z 方向 MPI ハロー分割。`RESCALE = True` とは併用できない |
| `MPI` | `'CPU'`, `'GPU'` | `'CPU'` | 3D | `COMMZ` での z ハローの転送方式：ピン留めホストバッファ経由（`'CPU'`）、またはデバイスバッファを CUDA-aware MPI に直接渡す（`'GPU'`） |
| `BC_FORCING` | `True`, `False` | `False` | 3D（SWLBLI） | `set_bc` における時間依存の吹き出し/吸い込みストリップ。`RESCALE = True` は非対応 |
| `RESTART` | `True`, `False` | 必須 | すべて | チェックポイントから初期条件を読み込む |
| `ORDER_IO` | int | — | すべて | 入出力の補間に用いるゴーストセル数。`ORDER // 2 - 1` に設定する |

### 2D_solver のみ

| 変数 | 値 | 省略時 | 効果 |
|----------|--------|------------|--------|
| `VISCOSITY` | `'Sutherland'`, `'Const'` | `'Sutherland'` | 粘性則。`'Const'` は `mod_globals.f90` の `mu0` を使う |
| `SOURCE` | `True`, `False` | `False` | セルのソース項（体積力、摩擦、冷却）。`VISC = 'NS'` と x, y 周期が必要。ケースが `set_force` と `fric`、`cool`、`p0` を与える |
| `OUTPUT_RAW` | `True`, `False` | `False` | VTK の代わりに内部の状態量を raw float64 の `data/Q#####.dat` として書き出す |
| `FLUCT` | `True`, `False` | `False` | 熱揺らぎ（Landau-Lifshitz の確率的流束）。`VISC = 'NS'`、`VISCOSITY = 'Const'`、`VISC_ORDER = 2`、`RK = 3`、x, y 周期が必要。`kB` と `seed` は `mod_globals.f90` に置く |

許されない組み合わせ（例：`RECON = 'WENO'` と `ORDER = 4`）では、`src/mod_constant.f90.fypp` の
メッセージとともにビルドが停止する。

### 例：NSTGV の config.fypp

```python
#:set VISC         = 'NS'
#:set SCHEME       = 'SLAU'
#:set ORDER        = 6
#:set BC_X         = False
#:set BC_Y         = False
#:set BC_Z         = False
#:set RESCALE      = False
#:set RK           = 3
#:set COMMZ        = False
#:set RESTART      = False
#:set TVD          = 'hybrid'
#:set SLAU_VARIANT = 'HRSLAU2'
#:set ORDER_IO     = ORDER // 2 - 1
#:set OUTPUT_PRECISION = 4
```

---

## mod_globals.f90 リファレンス

このファイルは fypp による前処理を**受けない**。通常の Fortran としてコンパイルされるので、直接編集する。

### 格子

| パラメータ | 説明 |
|-----------|-------------|
| `nx`, `ny`, `nz` | 格子点数（ゴーストセルを含む） |
| `Lx`, `Ly`, `Lz` | 計算領域の長さ |

### 物理パラメータ

| パラメータ | 説明 |
|-----------|-------------|
| `Re` | レイノルズ数 |
| `M0` | マッハ数 |
| `gamma` | 比熱比 |
| `Pr` | プラントル数 |
| `R` | 気体定数 (J/kg/K) |

### 時間進行

| パラメータ | 説明 |
|-----------|-------------|
| `CFL` | CFL 数（`dt` を間接的に決める） |
| `dt` | 時間ステップ幅 |
| `np` | 出力間隔（VTK 書き出しの間のステップ数） |
| `nt` | 出力間隔の総数（総ステップ数 = `np * nt`） |

### GPU スレッドブロックサイズ

| パラメータ | カーネルの方向 | 典型値 |
|-----------|-----------------|---------------|
| `threadsE` | x 方向の流束 | `dim3(32,1,1)` |
| `threadsF` | y 方向の流束 | `dim3(32,4,1)` |
| `threadsG` | z 方向の流束 | `dim3(32,1,4)` |
| `threadsEv` | x 方向の粘性 | `dim3(32,1,1)` |
| `threadsFv` | y 方向の粘性 | `dim3(32,4,1)` |
| `threadsGv` | z 方向の粘性 | `dim3(32,1,4)` |

最適な占有率を得るには、スレッドブロックサイズを GPU アーキテクチャと格子サイズに合わせて調整する必要がある。

---

## 内部ディスパッチの符号化 (mod_constant.f90)

`src/mod_constant.f90.fypp` はケースごとに `build/mod_constant.f90` として生成される。`config.fypp` の選択を Fortran の `parameter` 定数として符号化し、値ではなく**型の kind** をディスパッチのフラグとして使う。値はすべて `0` であり、コンパイル時には kind のみが意味を持つ。

| パラメータ | kind=2 | kind=4 | kind=8 |
|-----------|--------|--------|--------|
| `id_visc` (integer) | Euler | Navier-Stokes | LES |
| `id_accuracy` (integer) | 2 次精度 | 4 次精度 | 6 次精度 |
| `id_tvd` (integer) | TVD なし | tvd | hybrid |
| `id_slau` (integer) | SLAU | HRSLAU2 | LF (`RIEMANN = 'LF'`) |
| `id_rescale` (integer) | off | on | — |
| `id_bc_x/y/z` (integer) | 周期 | 壁面/流入 | — |
| `id_scheme` | integer(2) = KEEP | real(2) = SLAU | real(8) = Hybrid |

`id_recal`（リスタートのフラグ）は Fortran の `logical`（`.true.` / `.false.`）である。

---

## リビルドの手順

`config.fypp` を編集した後：

```bash
cmake --build build -j
```

CMake は変更を検出し、再コンパイルの前に影響を受けるすべてのテンプレートに対して fypp を再実行する。フルリビルドは不要で、変更されたモジュールのみが再コンパイルされる。

`mod_globals.f90` を編集した後：

```bash
cmake --build build -j
```

このモジュールが再コンパイルされ、`use mod_globals` するすべてのファイルが再リンクされる。

---

## 実例：NSTGV を SLAU から Hybrid スキームに切り替える

Hybrid スキームは Ducros の膨張センサーを用いて KEEP と SLAU を混合する。滑らかな領域と衝撃波を含む領域が混在する流れに適している。

1. `3D_solver/NSTGV/config.fypp` を開く。
2. `SCHEME` の行を変更する。

```diff
-#:set SCHEME = 'SLAU'
+#:set SCHEME = 'Hybrid'
```

3. リビルドする。

```bash
cd 3D_solver/NSTGV
cmake --build build -j
```

4. 実行する。

```bash
cd build && mpirun -n 2 ./a.out
```

CMake は自動的に `calc_hybrid_kernel.f90.fypp` と `calc_hybrid_kernel_internal.f90.fypp` をコンパイル対象に選ぶ。ほかのファイルを変更する必要はない。

---

## 新しいケースの追加

### 3D 直交格子

```bash
cp -r 3D_solver/NSTGV 3D_solver/MYCASE
```

次に以下を編集する。
1. `mod_globals.f90` — 格子サイズ、計算領域の長さ、物理パラメータ、スレッドブロック
2. `set.f90` — 格子生成、初期条件、境界条件の呼び出し
3. `config.fypp` — VISC、SCHEME、ORDER、BC_X/Y/Z など
4. `calc.sh` — MPI ランク数

ビルドと実行：

```bash
cd 3D_solver/MYCASE
cmake -B build && cmake --build build -j
cd build && mpirun -n 2 ./a.out
```

### 2D

```bash
cp -r 2D_solver/OS 2D_solver/MYCASE
```

編集の手順は同じである。`mpirun -n 2 ./a.out` で実行する。偶数ランクが計算し、奇数ランクが出力を書き出すため、1 ランクではファイルが出力されない。
