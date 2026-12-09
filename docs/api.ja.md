# Python API リファレンス

Python パッケージ `ouxsbli` は、パラメトリックな計算のための高水準インターフェースを提供する。ケースのコピー、`config.fypp` と `mod_globals.f90` の書き換え、CMake によるビルド、MPI による実行をすべて Python から行える。

## インストール

```bash
pip install -e ".[dev]"
```

これにより `ouxsbli` が `numpy`、`scipy`、`vtk`、`pytest` とともに editable モードでインストールされ、
`ouxsbli` コマンドも使えるようになる([コマンドライン](#command-line)を参照)。

### 任意のディレクトリからの実行

ソルバーのソース(`2D_solver/`、`3D_solver/`、`3D_solver_curv/`、`src/`、`extern/`)は Python 環境には
コピーされない。実行時に次の順で探す。

1. 環境変数 `OUXSBLI_ROOT`(設定されていれば。複数のチェックアウトから 1 つを選ぶのに使う)
2. それ以外の場合、import したパッケージを含むチェックアウト。すなわち
   `pip install -e` を実行したチェックアウトである。

いずれかが有効であれば、スクリプトや `ouxsbli` コマンドはどのディレクトリからでも動作する。
`ouxsbli root`(または `ouxsbli.repo_root()`)は使用中のツリーを表示する。インストールは editable でなければならない。通常の
`pip install .` は Python ファイルしかコピーしないため、`OUXSBLI_ROOT` を設定しない限りソルバーのソースを見つけられない。

---

## Case クラス

```python
from ouxsbli import Case
```

`Case` は 1 回のシミュレーション実行のライフサイクル全体を管理する。

### コンストラクタ

```python
Case(source: str, workdir: str, verbose: bool = False, **params) -> Case
```

| パラメータ | 型 | 説明 |
|-----------|------|-------------|
| `source` | str | 元のケースディレクトリ。変更されることはない。 |
| `workdir` | str | 新たに作成する作業ディレクトリのパス(相対パスはカレントディレクトリ基準)。既存のディレクトリは `build()` の際に削除して作り直される。 |
| `verbose` | bool | cmake、make、mpirun の出力を取り込まずに表示する。 |
| `**params` | キーワード引数 | パラメータの上書き。以下の表を参照。 |

`source` は次の順で探索される。絶対パスはそのまま使う。次にソースツリーからの相対パス
(`"3D_solver/NSTGV"`)、最後にカレントディレクトリからの相対パス(任意の場所にある独自のケースディレクトリ。
ツリー内のケースと同様に `CMakeLists.txt`、`config.fypp`、`mod_globals.f90`、`set.f90` が必要)。

`Case.from_dir(path=".", verbose=False)` は既存のケースディレクトリをそのまま(コピーも書き換えもせずに)
`build()` と `run()` に使う。

### config.fypp のパラメータ

以下はコピーした `config.fypp` に書き込まれる。

| キーワード | fypp 変数 | 型 | 値の例 |
|---------|---------------|------|----------------|
| `visc` | `VISC` | str | `'Euler'`, `'NS'`, `'LES'` |
| `scheme` | `SCHEME` | str | `'KEEP'`, `'SLAU'`, `'Hybrid'` |
| `accuracy` | `ORDER` | int | `2`, `4`, `6` |
| `visc_order` | `VISC_ORDER` | int | `2`, `4`, `6` |
| `tvd` | `TVD` | str | `'none'`, `'tvd'`, `'hybrid'` |
| `slau` | `SLAU_VARIANT` | str | `'SLAU'`, `'HRSLAU2'` |
| `rescale` | `RESCALE` | bool | `True`, `False` |
| `recal` | `RESTART` | bool | `True`, `False` |
| `rk` | `RK` | int | `3`, `4` |
| `bc_x` | `BC_X` | bool | `True`, `False` |
| `bc_y` | `BC_Y` | bool | `True`, `False` |
| `commz` | `COMMZ` | bool | `True`, `False` |
| `gpumpi` | `GPUMPI` | bool | `True`, `False` |
| `output_precision` | `OUTPUT_PRECISION` | int | `4`, `8` |
| `recon` | `RECON` | str | `'MUSCL'`, `'WENO'` |
| `riemann` | `RIEMANN` | str | `'SLAU'`, `'LF'` |
| `prec` | `PREC` | str | `'FP64'`, `'DF'`, `'FP32'`(FP32 は 2D のみ) |
| `keep_prec` | `KEEP_PREC` | str | `'FP64'`, `'MIXED'`(3D、KEEP のみ) |
| `weno_prec` | `WENO_PREC` | str | `'FP64'`, `'W32P64'`, `'MIXED'` |
| `viscosity` | `VISCOSITY` | str | `'Sutherland'`, `'Const'`(2D のみ) |
| `sources` | `SOURCE` | bool | `True`, `False`(2D のみ。`source` はケースディレクトリを指すため別名) |
| `output_raw` | `OUTPUT_RAW` | bool | `True`, `False`(2D のみ) |
| `fluct` | `FLUCT` | bool | `True`, `False`(2D のみ) |

`scheme`、`visc`、`tvd`、`slau`、`recon`、`riemann`、`prec`、`keep_prec`、`weno_prec`、`viscosity` の文字列値は大文字・小文字を区別しない(`'slau'` → `'SLAU'`、`'ns'` → `'NS'`、`'df'` → `'DF'`)。ケースの `config.fypp` にあるパラメータの行がない場合(たとえば `PREC`)、`Case` は `#:set` 行を追記する。

#### すべての Case の上書き: `OUXSBLI_CONFIG`

環境変数 `OUXSBLI_CONFIG` にはカンマ区切りの `key=value` の組を指定し、これがすべての `Case` のキーワード引数に追加される。既存のスクリプトやテストを編集せずに別の設定で実行するのに使う。

```bash
OUXSBLI_CONFIG="prec=df" pytest ouxsbli/tests/test_etgv.py
OUXSBLI_CONFIG="keep_prec=mixed" python my_study.py
```

[精度モード](precision.md)を参照。

> **注:** `bc_z` は上の別名表に載っていないが使える。別名として認識されないキーワードは `config.fypp` のマクロ名と大文字・小文字を区別せずに照合されるため、`bc_z=True` は任意の `mod_globals.f90` パラメータと同じ仕組みで `BC_Z` に反映される。

### mod_globals.f90 のパラメータ

`config.fypp` に見つからないキーワードは、Fortran の `parameter` 宣言と照合して `mod_globals.f90` に書き込まれる。

| キーワード | 説明 |
|---------|-------------|
| `nx`, `ny`, `nz` | 格子サイズ |
| `Re` | Reynolds 数 |
| `M0` | Mach 数 |
| `CFL` | CFL 数 |
| `np` | 出力間隔(VTK 書き出しの間のステップ数) |
| `nt` | 出力間隔の回数 |
| `mod_globals.f90` 内のその他の `parameter` 名 | 名前で照合(大文字・小文字を区別しない) |

---

### 初期条件と境界条件 (`ic=`, `bc=`)

`Case` はキーワード引数 `ic=` と `bc=` を受け付ける。これらは `mod_globals.f90`/`config.fypp` の個別パラメータに展開され、`set.f90` が実行時に `select case(ic_type)` で読み取る。

```python
from ouxsbli import Case, UniformIC, TaylorGreenIC, RiemannIC, PeriodicBC

case = Case(
    source  = "3D_solver/ETGV",
    workdir = "/tmp/tgv_run",
    ic = TaylorGreenIC(Ma=0.1, rho0=1.0, p0=0.71429),
    bc = PeriodicBC(),
)
```

| クラス | 用途 | 主なフィールド |
|-------|---------|-----------|
| `UniformIC` | 空間的に一様な状態量 | `rho`, `u`, `v`, `w`, `p` |
| `TaylorGreenIC` | 3 次元 Taylor-Green 渦(非圧縮極限) | `Ma`, `rho0`, `p0`。領域は `[0, 2π]³` とする |
| `RiemannIC` | `x = x0 * Lx` で分割した 1 次元 Riemann / Sod 衝撃波管 | `rho_l`, `u_l`, `p_l`, `rho_r`, `u_r`, `p_r`, `x0` |
| `PeriodicBC` | 全方向周期境界条件(`BC_X=BC_Y=BC_Z=False`) | — |

`ic=`/`bc=` は辞書による簡略記法(`ic={"type": "riemann", "rho_l": 1.0, ...}`)も受け付け、`bc=` は文字列 `"periodic"` も受け付ける。

---

### メソッド

#### `case.build()`

`source` を `workdir` にコピーし、`config.fypp` と `mod_globals.f90` を書き換えてから CMake でビルドする。

```python
case.build()
```

等価なシェル操作:
```bash
cp -r source workdir
# patch config.fypp and mod_globals.f90
cmake -S workdir -B workdir/build -DOUXSBLI_ROOT=<source tree>
make -C workdir/build
```

作業ディレクトリは完結したケースであり、同じ 2 つのコマンドで手動で再ビルドできる
(`-DOUXSBLI_ROOT` は環境変数 `OUXSBLI_ROOT` で代替できる)。

CMake または make が失敗すると `RuntimeError` を送出する(メッセージに stdout/stderr を含む)。

#### `case.run(nranks=2)`

`mpirun` でシミュレーションを起動する。

```python
case.run(nranks=2)
```

| パラメータ | 型 | 既定値 | 説明 |
|-----------|------|---------|-------------|
| `nranks` | int | `2` | MPI ランク数 |

先に `build()` を呼ぶ必要がある。`build()` が呼ばれていない場合や `mpirun` が失敗した場合は `RuntimeError` を送出する。

VTK 出力ファイルは `workdir/data/` に出力される。

---

## コマンドライン {#command-line}

同じライフサイクルを、シェルから任意のディレクトリで実行できる。

```bash
ouxsbli root                                   # the source tree in use
ouxsbli list                                   # template cases of that tree
ouxsbli init 2D_solver/EVC ./evc nx=66 ny=66   # copy a template and patch it
ouxsbli build ./evc                            # cmake + make in ./evc/build
ouxsbli run ./evc -n 2                         # build if needed, then mpirun
```

`init` の `key=value` 引数は `Case` のキーワード引数である(数値、`true`/`false`、または文字列)。
`build` と `run` は任意のケースディレクトリ(既定はカレントディレクトリ)を受け付け、ソースツリー外のディレクトリでもよい。

---

## 完全な例

```python
import pathlib
from ouxsbli import Case

case = Case(
    source  = "3D_solver/NSTGV",
    workdir = "/tmp/nstgv_slau6",
    # config.fypp settings
    visc     = "NS",
    scheme   = "SLAU",
    accuracy = 6,
    tvd      = "hybrid",
    # mod_globals.f90 settings
    nx = 65,
    ny = 65,
    nz = 65,
    Re = 1600.0,
    np = 50,
)

case.build()
case.run(nranks=2)

print("Output written to:", pathlib.Path("/tmp/nstgv_slau6") / "data")
```

---

## 出力の読み込み

`ouxsbli.tests.utils` モジュールは軽量な VTK リーダーを提供する。

```python
from ouxsbli.tests.utils.vtk_reader import read_vtk

data = read_vtk("/tmp/nstgv_slau6/data/Q00010.vtr")
# data is a dict: {"rho": array, "rhou": array, "rhov": array, "rhow": array, "rhoE": array}
```

本格的な後処理には、`.vtr` ファイルを ParaView で時系列として開く。

---

## テストスイート

結合テストと収束性テストは `ouxsbli/tests/` にある。リポジトリのルートから pytest で実行する。

```bash
pytest ouxsbli/tests/ -v
```

| テストファイル | 検証内容 |
|-----------|----------------|
| `test_etgv.py` | 超音速 Taylor-Green 渦 — 運動エネルギーの減衰 |
| `test_st.py` | Sod 衝撃波管 — Riemann 問題の厳密解(密度、圧力、速度) |
| `test_evc.py` | Euler 渦移流の収束性 — KEEP の 2 次/4 次/6 次精度 |
| `test_os.py` | 2 次元斜め衝撃波 — 衝撃波前後の状態量を Rankine-Hugoniot 関係と比較(許容誤差 2% / 5%) |
| `test_corn.py` | 3D_solver_curv/CORN — 圧力比と密度比を θ-β-M 理論と比較(許容誤差 5%) |
| `test_bl.py` | 2 次元層流境界層 — Cf と u 分布を Blasius 解と比較(約 4 分) |
| `test_sbli.py` | 2 次元衝撃波・境界層干渉 — Cp と剥離泡を Moro et al. の参照データと比較(約 8 分、`slow`) |
| `test_evc_3d.py` | 準 2 次元の 3D_solver/EVC — 格子収束と z 方向一様性(合計約 16.5 分、`slow`) |
| `test_bl_3d.py` | 準 2 次元の 3D_solver/BL — Cf と u 分布を Blasius 解と比較、および z 方向一様性(約 13 分、`slow`) |
| `test_os_3d.py` | 準 2 次元の 3D_solver/OS — 衝撃波前後の状態量を Rankine-Hugoniot 関係と比較、および z 方向一様性(約 16 分、`slow`) |
| `test_patcher.py` | `patcher.patch()` の単体テスト(GPU 不要) |

結合テストには `@pytest.mark.integration` が付いており、GPU または HPC SDK がない環境では自動的にスキップされる。`test_sbli.py` と 3 つの `_3d.py` テストには `slow` マーカーも付いている。これらを除外するには `pytest -m "not slow"` とする。

### 解析解ユーティリティ

| モジュール | 内容 |
|--------|----------|
| `ouxsbli/tests/utils/oblique_shock.py` | θ-β-M 関係の二分法による `beta_from_theta()`、`post_shock_state()` |
| `ouxsbli/tests/utils/sod_exact.py` | Sod 衝撃波管の厳密 Riemann ソルバー |
| `ouxsbli/tests/utils/vtk_reader.py` | VTK 出力リーダー |
| `ouxsbli/tests/utils/bl_common.py` | `test_bl.py`/`test_bl_3d.py` で共有する Blasius 解の許容誤差と `test_*` のアサーション |
| `ouxsbli/tests/utils/evc_common.py` | `test_evc.py`/`test_evc_3d.py` で共有する格子リスト、物理パラメータ、`l2_rho_error()`、`assert_grid_convergence()` |
| `ouxsbli/tests/utils/os_common.py` | `test_os.py`/`test_os_3d.py` で共有する物理パラメータと `assert_pre_post_shock_matches_analytical()` |

### 後処理ユーティリティ

テストとユーザー向けの描画スクリプトで共有するもので、`ouxsbli/analysis/` にある。

| モジュール | 内容 |
|--------|----------|
| `wall.py` | Sutherland 粘性、`compute_cf_cp()` / `wall_coeffs_from_vtr()`、`edge_state()`、`find_zero_crossings()`、`load_reference()` |
| `blasius.py` | RK4 で積分した Blasius 相似解(`fprime()`、`eta()`、`cf_blasius()`) |
| `plot_style.py` | 参照データを重ねる描画スクリプトで共有する matplotlib のスタイル設定 |
| `dhit_decay_report.py` | DHIT の運動エネルギー減衰レポートを生成する |

---
