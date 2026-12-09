# クイックスタート {#quick-start}

OUxSBLI を 10 分以内に動かすための手順である。NVIDIA HPC SDK がインストール済みであることを前提とする。未導入の場合は [インストール](installation.md) から始めること。

## 前提条件 {#prerequisites}

| 要件 | 最低バージョン |
|-------------|-----------------|
| NVIDIA HPC SDK (`mpif90`) | 25.5 以降 |
| CMake | 3.18 |
| fypp | 任意 (`pip install fypp`) |
| GPU | NVIDIA Ampere 以降 |
| 使用可能な MPI ランク数 | 2 |

## 1. リポジトリをクローンする {#1-clone-the-repository}

```bash
git clone https://github.com/htymjun/OUxSBLI.git
cd OUxSBLI
```

## 2. fypp をインストールする {#2-install-fypp}

CMake はビルド時に fypp を使って Fortran テンプレートを前処理する。

```bash
pip install fypp
```

## 3. NS Taylor-Green 渦ケースをビルドする {#3-build-the-ns-taylor-green-vortex-case}

最初に試すケースとしては `3D_solver/NSTGV` を推奨する。十分に検証された 3D ケースであり、特殊な境界条件を必要としない。

```bash
cd 3D_solver/NSTGV
cmake -B build && cmake --build build -j
```

CMake はすべての `.f90.fypp` テンプレートに自動で fypp を適用し、生成結果をコンパイルする。実行ファイル `a.out` は `build/` に置かれる。

## 4. シミュレーションを実行する {#4-run-the-simulation}

```bash
cd build
mpirun -n 2 ./a.out
```

VTK 出力ファイル (`Q00000.vtr`, `Q00001.vtr`, …) はビルドディレクトリ内の `data/` に出力される。既定の設定では数百タイムステップを計算する。簡単な動作確認だけなら `mod_globals.f90` の `nt` を小さくすればよい。

## 5. ParaView で可視化する {#5-visualise-in-paraview}

1. ParaView を起動し、**File → Open** を選ぶ。
2. `3D_solver/NSTGV/build/data/` に移動して `Q00000.vtr` を選択する (ParaView は時系列全体をまとめて開くよう提案する)。
3. **Apply** をクリックし、変数のドロップダウンから表示する場 (密度や速度の大きさなど) を選ぶ。

## 6. 次のステップ {#6-next-steps}

| 目的 | 参照先 |
|------|---------------|
| 対流スキームや空間精度の次数を変更する | [設定](configuration.md) |
| 別のテストケースを実行する | [インストール → 利用可能なケース](installation.md#available-cases) |
| Python API でパラメトリック計算を行う | [Python API](api.md) |
| 数値解法を理解する | [理論](theory.md) |
| 新しいマシンで環境を構築する | [インストール](installation.md) |
