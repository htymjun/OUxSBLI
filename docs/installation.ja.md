# インストールとセットアップ

## システム要件

| 項目 | 要件 |
|-----------|-------------|
| OS | Linux(Ubuntu 22.04 で動作確認) |
| GPU | NVIDIA GPU(Ampere 以降を推奨) |
| CUDA | 12.x |
| コンパイラ | NVIDIA HPC SDK 25.5 以降(`mpif90`) |
| MPI | HPC SDK 同梱の OpenMPI |
| CMake | 3.18 以降 |
| fypp | バージョン不問(`pip install fypp`) |
| Python | 3.10 以降(任意。Python API とテストに必要) |

---

## 1. NVIDIA HPC SDK のインストール

ソルバーには NVIDIA HPC SDK の `mpif90` が必要である。インストーラーは以下から入手する。

```
https://developer.nvidia.com/hpc-sdk
```

インストール後、ツールが `PATH` 上にあることを確認する。

```bash
mpif90 --version
mpirun --version
```

---

## 2. CMake のインストール

多くの Linux ディストリビューションには新しめの CMake が含まれている。含まれていない場合は次のようにする。

```bash
# Ubuntu 22.04+
sudo apt-get install cmake

# Or download from https://cmake.org/download/
```

確認:

```bash
cmake --version   # must be 3.18 or newer
```

---

## 3. fypp のインストール

CMake はビルド時に fypp を呼び出し、Fortran テンプレート `.f90.fypp` を展開する。

```bash
pip install fypp
```

---

## 4. リポジトリのクローン

```bash
git clone https://github.com/htymjun/OUxSBLI.git
cd OUxSBLI
```

---

## 5. Python パッケージのインストール(任意)

Python パッケージ `ouxsbli` とテスト用の依存パッケージをインストールする。

```bash
pip install -e ".[dev]"
```

これにより以下がインストールされる。
- `ouxsbli` — パラメトリック計算用の Python API(editable インストール)
- `numpy` — 配列演算
- `scipy` — 解析的な参照解(Blasius、斜め衝撃波、Sod)
- `vtk` — VTK ファイルの読み込み
- `pytest` — テストスイートの実行

editable インストールは意図的である。ソルバーのソースはチェックアウト内に置かれたまま、パッケージの場所を
手がかりに参照されるため、`import ouxsbli` と `ouxsbli` コマンドはどのディレクトリからでも動作する。再インストール
せずに別のチェックアウトを使うには `OUXSBLI_ROOT=<checkout>` を設定する。editable でない古い `ouxsbli` が
環境に入っている場合は、先に削除しておく(`pip uninstall ouxsbli`)。

> **ヒント:** 依存関係を分離するには仮想環境を使うとよい。
> ```bash
> python -m venv .venv
> source .venv/bin/activate
> pip install -e ".[dev]"
> ```

---

## 6. テストケースのビルド

各ケースのディレクトリには `CMakeLists.txt` がある。NS Taylor-Green 渦のケースをビルドするには次のようにする。

```bash
cd 3D_solver/NSTGV
cmake -B build && cmake --build build -j
```

CMake はすべての `.f90.fypp` テンプレートに fypp を適用し、`mpif90` でコンパイルする。実行ファイル `a.out` は `build/` に生成される。

---

## 7. シミュレーションの実行

```bash
cd build
mpirun -n 2 ./a.out
```

VTK 出力ファイル(`Q00000.vtr`、`Q00001.vtr`、…)が `data/` に出力される。ParaView で時系列として開く。

---

## 利用可能なケース {#available-cases}

### 2D ソルバー (`2D_solver/`)

| ディレクトリ | 物理モデル | 説明 |
|-----------|---------|-------------|
| `BL/` | Navier-Stokes | 超音速層流境界層(M=2) |
| `DSL/` | Euler | 二重せん断層 |
| `EVC/` | Euler | Euler 渦移流(格子収束の検証) |
| `OS/` | Euler | 2 次元斜め衝撃波(M=2、θ=8°) |
| `SBLI/` | Navier-Stokes | 2 次元衝撃波・境界層干渉 |
| `ST/` | Euler | Sod 衝撃波管 |

### 3D 直交格子ソルバー (`3D_solver/`)

| ディレクトリ | 物理モデル | 説明 |
|-----------|---------|-------------|
| `BL/` | Navier-Stokes | 準 2 次元の層流平板境界層(2D_solver/BL を押し出したもの。Blasius 解で検証) |
| `DHIT/` | Navier-Stokes | 減衰一様等方性乱流 |
| `ETGV/` | Euler | エントロピー保存 Taylor-Green 渦 |
| `EVC/` | Euler | 準 2 次元の Euler 渦移流(2D_solver/EVC を押し出したもの。格子収束の検証) |
| `IVST/` | Euler | 非粘性の滑らかな渦のテストケース |
| `KHI/` | Euler | Kelvin-Helmholtz 不安定性 |
| `NSTGV/` | Navier-Stokes | NS Taylor-Green 渦(Re=1600、M=1.25) |
| `OS/` | Euler | 準 2 次元の斜め衝撃波と壁面反射(2D_solver/OS を押し出したもの。Rankine-Hugoniot 関係で検証) |
| `SBLI/` | Navier-Stokes | 衝撃波・境界層干渉(RESCALE=True) |
| `STZ/` | Navier-Stokes | z 方向 MPI ハロー交換の検証 |
| `TBL/` | LES | 乱流境界層(Hybrid スキーム) |

### 曲線座標ソルバー (`3D_solver_curv/`)

| ディレクトリ | 物理モデル | 説明 |
|-----------|---------|-------------|
| `NACA/` | Navier-Stokes | O 型格子上の NACA 0012 翼型 |
| `CORN/` | Navier-Stokes | 圧縮コーナー(M=2、θ=8°) |

> **注:** 曲線座標ソルバーも CMake を使う。ビルド方法は同じで `cmake -B build && cmake --build build -j` である。

---

## 設定リファレンス

コンパイル時に決まるスキームと物理モデルの選択は `mod_globals.f90` ではなく `config.fypp` で設定する。詳細は[設定](configuration.md)を参照。

`mod_constant.f90` が内部で用いるディスパッチ用の符号化の概要を示す。

| パラメータ | kind=2 | kind=4 | kind=8 |
|-----------|--------|--------|--------|
| `id_visc` | Euler | Navier-Stokes | LES |
| `id_accuracy` | 2 次精度 | 4 次精度 | 6 次精度 |
| `id_tvd` | リミッターなし | tvd | hybrid |

| `id_scheme` | 型 | スキーム |
|-------------|------|--------|
| `integer(2)` | KEEP | Kinetic Energy & Entropy Preserving |
| `real(2)` | SLAU | Simple Low-dissipation AUSM |
| `real(8)` | Hybrid | Ducros センサーによる KEEP ↔ SLAU |

これらの Fortran パラメータは `config.fypp` から**自動生成**されるため、直接編集しない。
