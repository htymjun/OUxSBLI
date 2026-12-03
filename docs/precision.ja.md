# 精度モード

OUxSBLI は既定ではすべての計算を FP64（倍精度）で行う。`config.fypp` の次の 3 つのスイッチで
これを変更できる。

| スイッチ | 値 | 変更される内容 |
|---|---|---|
| `PREC` | `'FP64'`（既定）、`'DF'`、`'FP32'` | ソルバー全体の状態量の精度：保存変数、RK ステージ、基本変数、流束 |
| `KEEP_PREC` | `'FP64'`（既定）、`'MIXED'` | KEEP 流束内部の演算のみ。状態量は FP64 のまま |
| `WENO_PREC` | `'FP64'`（既定）、`'W32P64'`、`'MIXED'` | WENO5-Z 再構成内部の演算のみ。状態量は FP64 のまま |

`config.fypp` に記述のないスイッチは既定値をとるため、既存のケースは変更なしで FP64 で動作する。
モードを使うには `#:set` の行を 1 行追加してリビルドする。

計測した精度とコストは [精度の計測結果](precision_results.md) のページにまとめている。

---

## ソルバーごとの対応状況

| モード | `3D_solver` | `2D_solver` | `3D_solver_curv` |
|---|---|---|---|
| `PREC = 'DF'` | 対応 | 対応 | 非対応 |
| `PREC = 'FP32'` | 非対応 | 対応 | 非対応 |
| `KEEP_PREC = 'MIXED'` | 対応 | 非対応 | 非対応 |
| `WENO_PREC = 'W32P64'` | 対応 | 対応 | 非対応（curv には WENO が組み込まれていない） |
| `WENO_PREC = 'MIXED'` | 対応 | 対応 | 非対応 |

### 各モードで何をどの精度で保持するか

| モード | 状態量、RK ステージ、流束 | メトリクス、係数、定数 | 演算 |
|---|---|---|---|
| `PREC = 'FP64'` | real(8) | real(8) | FP64 |
| `PREC = 'DF'` | double-float (DF) `type(fltflt)`（FP32 値 2 つで約 FP64 の精度；[FmaX](https://github.com/htymjun/FmaX)） | real(8)（2D カーネル：あらかじめ FP32 値 2 つに分割） | 主に FP32 命令で、ペア単位で演算（一部の real(8) 定数の分割には FP64 パイプを使う） |
| `PREC = 'FP32'` | real(4) | real(4) | FP32 のみ。どのカーネルにも FP64 命令はない |
| `KEEP_PREC = 'MIXED'` | real(8) | real(8) | KEEP 流束：左セルの FP64 点流束 + FP32 の偏差（差分先行形式） |
| `WENO_PREC = 'W32P64'` | real(8) | real(8) | WENO：滑らかさ指標と重みは FP32、多項式と結合は FP64 |
| `WENO_PREC = 'MIXED'` | real(8) | real(8) | WENO：FP64 の基準値に対する FP32 の重みと増分 |

`PREC = 'DF'` および `'FP32'` では、FP64 との変換は GPU へのアップロード時と出力時にのみ行う。
したがって出力ファイルの形式は変わらず、`OUTPUT_PRECISION`（VTK ファイル中の 4 または 8 バイト）は
`PREC` とは独立に選べる。

---

## 設定方法

### double-float (DF)（`PREC = 'DF'`）、3D または 2D

ケースの `config.fypp`（例：`3D_solver/ETGV/config.fypp`）に 1 行追加する。

```python
#:set PREC = 'DF'
```

その後リビルドする。

```bash
cd 3D_solver/ETGV
cmake -B build && cmake --build build -j
cd build && mpirun -n 2 ./a.out
```

CMake は `PREC` の行を自ら読み取り、DF ビルドでは次の 2 つを追加で行う。

* git サブモジュールである `extern/FmaX/FmaX/fltflt.f90` をコンパイルする。このディレクトリが
  空の場合は、先に取得する。

    ```bash
    git submodule update --init
    ```

* `-fast` を `-O1 -Mflushz` に置き換える。nvfortran は `-O2` では double-float 配列要素の更新を
  黙って削除してしまう。`-O1` でもカーネルの速度は変わらない。

この行は行頭から始まる単純な `#:set PREC = 'DF'` でなければならない。CMake は正規表現で
この行を照合する。

!!! warning "3D DF ビルドに必要な HPC SDK のバージョン"
    HPC SDK 25.5 では、`set.f90` が `!$cuf` ループ内で状態量の演算を行う 3D ケース
    （例：SWTBLI、BL、OS、STZ）は `PREC = 'DF'` でビルドできない。
    HPC SDK 26.5 ではビルドできる。2D ソルバーは 25.5 で全ケースがビルドできる。

### 単精度 (FP32)（`PREC = 'FP32'`）、2D のみ

```python
#:set PREC = 'FP32'
```

ケースの `mod_globals.f90` は、`PREC_FP32` が定義されているときに 4 バイトの sensor kind を選択する必要がある。
`2D_solver/` に含まれる全ケースには、すでに次の行がある。

```fortran
#ifdef PREC_FP32
  integer, parameter         :: sp          = kind(1.e0) ! PREC = 'FP32' (config.fypp)
#else
  integer, parameter         :: sp          = kind(1.d0) ! single or double
#endif
```

これらの行がない場合（例：古いテンプレートから作った新しいケース）、コンパイルは
`mod_constant.f90` の `fp32_needs_sp_4` で invalid-kind エラーとなり停止する。

ケース固有の `set.f90` では、デバイスコードの FP32 演算に real(8) リテラルを混ぜてはならない。
CMake が定義する `REAL_T`（状態量）と `REAL_W`（メトリクスと定数）のマクロを使い、
同梱のケースと同様に定数は `REAL_W, parameter` の局所変数として宣言する。

### 混合精度 KEEP（`KEEP_PREC = 'MIXED'`）、3D KEEP のみ

```python
#:set SCHEME    = 'KEEP'
#:set KEEP_PREC = 'MIXED'
```

状態量は FP64 のままで、スキームは保存的なままである。すべての KEEP カーネル（周期、壁面、
COMMZ、KEEP+NS 融合）が対応している。

### WENO の精度（`WENO_PREC`）、3D および 2D

`WENO_PREC` は WENO5-Z 再構成にのみ作用するため `RECON = 'WENO'` が必要であり、
さらにそれには `ORDER = 6` と `SCHEME = 'SLAU'` または `'Hybrid'` が必要である。

```python
#:set SCHEME    = 'SLAU'
#:set ORDER     = 6
#:set RECON     = 'WENO'
#:set WENO_PREC = 'W32P64'   # or 'MIXED'
```

`RECON = 'MUSCL'`（既定）では、`WENO_PREC` は受け付けられるが効果はない。

### Python から

`Case` API は小文字の名前を受け付け、コピーした `config.fypp` に不足している `#:set` 行を
追加する。

```python
from ouxsbli import Case

case = Case(source="3D_solver/ETGV", workdir="/tmp/etgv_df", prec="DF")
case.build()
case.run(nranks=2)

Case(source="2D_solver/EVC", workdir="/tmp/evc_fp32", prec="FP32")
Case(source="3D_solver/ETGV", workdir="/tmp/etgv_mix", keep_prec="MIXED")
Case(source="2D_solver/EVC", workdir="/tmp/evc_weno", scheme="SLAU",
     recon="WENO", weno_prec="W32P64")
```

既存のテストを編集せずに別のモードで実行するには `OUXSBLI_CONFIG` を設定する。
カンマ区切りの上書き設定が、テストが作成するすべての `Case` に追加される。

```bash
OUXSBLI_CONFIG=prec=df pytest ouxsbli/tests/test_etgv.py
OUXSBLI_CONFIG=keep_prec=mixed pytest ouxsbli/tests/test_etgv.py
```

---

## 許される組み合わせ

`src/mod_constant.f90.fypp` は fypp の実行時に組み合わせを検査し、ここに示すメッセージで
ビルドを停止する。

| 規則 | メッセージ |
|---|---|
| `PREC` は `'FP64'`、`'DF'`、`'FP32'` のいずれか。`KEEP_PREC` は `'FP64'` または `'MIXED'` | `PREC must be 'FP64', 'DF' or 'FP32'; KEEP_PREC 'FP64' or 'MIXED'` |
| `PREC = 'DF'` または `'FP32'` には `KEEP_PREC = 'FP64'` と `WENO_PREC = 'FP64'` が必要 | `PREC=DF/FP32 replace the mixed modes: KEEP_PREC and WENO_PREC must be 'FP64'` |
| `PREC = 'FP32'` は `2D_solver` のみ | `PREC='FP32' is implemented in 2D_solver only` |
| `KEEP_PREC = 'MIXED'` は `3D_solver` のみ | `KEEP_PREC is implemented in 3D_solver only` |
| `KEEP_PREC = 'MIXED'` には `SCHEME = 'KEEP'` が必要 | `KEEP_PREC needs SCHEME=KEEP` |
| `WENO_PREC` は `'FP64'`、`'W32P64'`、`'MIXED'` のいずれか | `WENO_PREC must be 'FP64', 'W32P64' or 'MIXED'` |
| `RECON = 'WENO'` には `ORDER = 6` が必要 | `RECON=WENO (WENO5-Z, 6-point window) needs ORDER=6` |
| `RECON = 'WENO'` には `SCHEME = 'SLAU'` または `'Hybrid'` が必要 | `RECON=WENO only affects the SLAU-family face reconstruction: needs SCHEME=SLAU or Hybrid` |

値は大文字と小文字を区別する。`'df'` ではなく `'DF'` と書く（Python の `Case` API は
大文字小文字を自動で正規化する）。

---

## どのモードを使うか

RTX PRO 6000 Blackwell（FP64:FP32 = 1:64）と RTX 4060 Laptop で計測した。詳細は
[精度の計測結果](precision_results.md) のページにある。

| モード | FP64 に対する誤差 | 速度 |
|---|---|---|
| `PREC = 'DF'` | 40 ステップ後に相対 1e-15〜1e-13（plain SLAU または KEEP）。格子収束の誤差は FP64 と同じ | FP64 の遅い GPU では KEEP6 カーネルが FP64 の 0.73 倍の時間。FP64 の速い GPU（H100、GH200）では FP64 より遅い |
| `PREC = 'FP32'`（2D） | 40 ステップ後に相対 1e-7〜1e-5 | FP64 の処理はまったくない |
| `KEEP_PREC = 'MIXED'` | KEEP2 では FP64 と同等。KEEP4 と KEEP6 では L2(rho) が約 3e-10 で頭打ち（Euler 渦） | KEEP6 では効果なし（1.01 倍）、KEEP2 では遅くなる（1.47 倍） |
| `WENO_PREC = 'W32P64'` | 表示桁まで FP64 に一致し、5 次精度 | FP64 の WENO より命令数が少ない |
| `WENO_PREC = 'MIXED'` | 約 3e-10 で頭打ち（再構成単体） | |

指針：

* FP64 の速い GPU（H100、GH200、A100）では FP64 が最速と見込まれる。既定のままにする。
* FP64 の遅い GPU（コンシューマ向け・ワークステーション向けカード）では、高次 KEEP に対して
  `PREC = 'DF'` が FP64 並みの結果をより低いコストで与える。
* 1e-6 程度の誤差が許容できる場面（手早いパラメータ探索、非常に大規模な 2D 計算）では
  `PREC = 'FP32'` を使う。
* `KEEP_PREC = 'MIXED'` は研究用のオプションである。高次では FP64 の精度に達せず、
  KEEP6 では時間も短縮しない。

!!! note "DF と FP32 では HR-SLAU2 が 1e-9〜1e-3 の差を生じる"
    HR-SLAU2 の wiggle 検出器は、圧力差の積の符号で切り替わる 0/1 のスイッチである。
    FP64 でこの積がちょうど 0 になる箇所（対称面、一様領域）では、DF や FP32 の丸めにより
    約 ±1e-30 となり、スイッチが反転する。そのため `SLAU_VARIANT = 'HRSLAU2'` の計算は
    FP64 と 1e-9〜1e-3 の差を生じる。これは精度モードの誤りではない。DF や FP32 の計算を
    FP64 と比較するには `SLAU_VARIANT = 'SLAU'` を使う。

!!! note "FP32 でのテスト"
    `OUXSBLI_CONFIG=prec=fp32` では、`test_evc`（KEEP4/6 の次数：渦の密度振幅 2e-7 が
    FP32 の丸めの水準にある）と `test_bl` の速度分布の検査が失敗する。
    これらの許容値は FP64 向けに書かれており、変更していない。

---

## 精度のテスト

| テスト | 検査内容 |
|---|---|
| `ouxsbli/tests/test_prec_2d.py`（`slow`、約 18 分） | 2D の `PREC = 'DF'` / `'FP32'` を FP64 と比較（ST、OS、BL、EVC Hybrid、EVC WENO+LF を 40 ステップ）：DF < 1e-11、FP32 < 1e-4、かつ FP32 の SASS に FP64 命令がないこと |
| `ouxsbli/tests/test_prec_difffp32.py`（`slow`） | DF と `KEEP_PREC = 'MIXED'` を FP64 と比較。規則は 2 つ：n = 64/128/256 の 3D Euler 渦で FP64 の誤差（1.5 倍以内）と次数（0.1 以内）を保つこと、および長時間の ETGV 計算が FP64 と同じ期間 `test_etgv` の範囲内に収まること。DF は合格、MIXED は KEEP4/6 で渦の規則に不合格 |
| `python -m ouxsbli.analysis.bench_prec --n 256 --steps 20` | KEEP カーネルの 1 ステップあたりのコストと SASS 命令の集計 |

```bash
pytest -m slow ouxsbli/tests/test_prec_2d.py
```
