# 精度の計測結果

[精度モード](precision.md) のガイドの根拠となる計測結果である。`PREC = 'DF'`、
`PREC = 'FP32'`、`KEEP_PREC = 'MIXED'`、`WENO_PREC` の FP64 に対する精度と、そのコストを示す。
これらのモードは FP32/FP64 の配置に関する別の研究（diffFP32）を受けたものである。実装の詳細は
`3D_solver/CLAUDE.md` と `2D_solver/CLAUDE.md` の "Precision modes" にある。

!!! note "MIXED_CELL"
    以下の表の `MIXED_CELL` は、混合精度 KEEP 流束のセル形式であり、計測後に削除された
    （[後述の判断](#difffp32-rules) を参照）。
    現在は選択できないが、その比較の記録として行を残している。

## 3D_solver：DF と混合精度 KEEP

計算機：NVIDIA RTX PRO 6000 Blackwell Max-Q（sm_120、FP64:FP32 = 1:64）、ドライバ 595.58.03、
NVIDIA HPC SDK 26.5、2 MPI ランク（計算ランク 1 つ）。ブランチ `fp32fp64-dfmix`。

### FP64 に対する正しさ

同じビルドで DF と混合精度の各形式を FP64 と比較した。指標は最終スナップショットの
max |q - q_FP64| / max |q_FP64|（`OUTPUT_PRECISION=8`）。DF（`PREC='DF'`）、40 ステップ（SWLBLI は 2 ステップ、解析解から
開始；NSTGV は 65^3）：

| ケース | 特徴 | rho | p | 速度 |
|---|---|---|---|---|
| ETGV | Euler KEEP6、RK4、周期 | 5.5e-14 | 2.9e-14 | 4.0e-14 |
| EVC | Euler KEEP6 | 3.8e-14 | 3.9e-14 | 1.4e-12 |
| KHI | Euler KEEP6、RK3 | 1.9e-13 | 3.8e-13 | 9.9e-14 |
| DHIT | NS 融合 KEEP6 | 8.6e-14 | 6.6e-14 | 4.4e-14 |
| IVST | NS、壁面 | 8.7e-14 | 1.6e-13 | 5.4e-14 |
| STZ | NS KEEP4、COMMZ (MPI='GPU') | 1.2e-15 | 4.2e-15 | (u = 0) |
| TBL | NS KEEP6、RESCALE、壁面 | 2.0e-13 | 2.3e-13 | 1.4e-13 |
| NSTGV、1 ステップ | NS 融合 SLAU（plain SLAU） | 1.1e-14 | 9.1e-15 | 1.1e-14 |
| BL、1 ステップ | NS SLAU、壁面（plain SLAU） | 7.4e-15 | 8.2e-15 | 2.4e-14 |
| OS、1 ステップ | Euler SLAU、衝撃波（plain SLAU） | 2.3e-15 | 9.8e-15 | 6.2e-15 |
| SWTBLI、1 ステップ | 2 領域、RESCALE（plain SLAU） | 1.1e-14 | 3.8e-14 | 1.4e-14 |
| SWLBLI | NS SLAU、BC_FORCING（plain SLAU） | 2.1e-14 | 2.8e-14 | 1.3e-14 |
| DHIT、1 ステップ | LES | 9.3e-15 | 1.4e-14 | 1.2e-14 |
| EVC、1 ステップ | Hybrid / WENO+LF | 4.8e-15 / 5.4e-15 | 6.3e-15 / 7.1e-15 | 1.2e-13 / 7.5e-14 |
| NSTGV、1 ステップ | VISC_ORDER=4（粘性カーネル分離） | 1.1e-14 | 9.1e-15 | 1.1e-14 |

設定どおりの HR-SLAU2 では、NSTGV / BL / OS / SWTBLI は 1e-9..1e-3 の差を生じる。HR-SLAU2 の wiggle
検出器は圧力差の積の符号による 0/1 のスイッチであり、この積は FP64 では対称面や一様領域でちょうど 0、
DF では +-1e-30 となるためである。FP64 の既定ビルド：全ケースで出力が d911d5a とビット単位で一致
（SWTBLI の第 2 領域は d911d5a の時点ですでに非決定的）。2D_solver と 3D_solver_curv の SASS は同一。

混合精度の各形式（FP64 状態量）、ETGV 66^3 KEEP6、200 ステップ：MIXED 1.1e-8（rho）、MIXED_CELL 1.5e-8。
KEEP6 の面流束単体（単体テスト、1 % の変動を与えた 6 点ステンシル）：MIXED は相対 4e-10。

## 2D_solver：DF と FP32（`PREC = 'DF' | 'FP32'`）

計算機：RTX 4060 Laptop（sm_89）、WSL2、NVIDIA HPC SDK 25.5、2 MPI ランク。各設定で
40 ステップ計算する（`prec2d` の計算；nx、ny はケースの既定値）。指標は上と同じ。`slau1` =
`SLAU_VARIANT='SLAU'`。全 21 設定の FP64 出力は、精度関連の作業前の出力とビット単位で一致する
（`recal/Q00001.dat` の md5）。

| ケース | 特徴 | DF rho | DF p | DF 速度 | FP32 rho | FP32 p | FP32 速度 |
|---|---|---|---|---|---|---|---|
| EVC | Euler KEEP2 / KEEP4 / KEEP6（RK4） | 2.9e-14 / 3.3e-14 / 3.3e-14 | 2.0e-14 / 3.0e-14 / 3.3e-14 | 2.4e-13 / 1.0e-12 / 1.4e-12 | 8.7e-7 / 9.2e-7 / 8.8e-7 | 9.8e-7 / 8.4e-7 / 8.9e-7 | 1.7e-5 / 2.9e-5 / 2.8e-5 |
| EVC | KEEP6、RK3 | 2.2e-13 | 7.6e-14 | 1.5e-12 | 2.0e-6 | 1.9e-6 | 2.6e-5 |
| EVC | SLAU slau1 / Hybrid / WENO+LF | 2.3e-14 / 2.9e-14 / 2.6e-14 | 1.1e-14 / 3.3e-14 / 1.4e-14 | 1.8e-13 / 1.3e-12 / 1.7e-13 | 6.6e-7 / 8.0e-7 / 3.4e-7 | 2.3e-7 / 8.3e-7 / 3.0e-7 | 1.4e-5 / 2.8e-5 / 6.4e-6 |
| DSL | Euler KEEP6、周期 | 5.2e-14 | 2.1e-14 | 1.0e-13 | 1.3e-6 | 1.3e-6 | 3.5e-6 |
| ST | NS KEEP6、壁面、`calc_div` | 6.8e-14 | 7.1e-14 | 2.2e-14 | 1.8e-6 | 2.5e-6 | 1.9e-6 |
| ST | `VISC_ORDER=2` / RK4 | 6.9e-14 / 1.8e-14 | 8.3e-14 / 1.7e-14 | 2.2e-14 / 1.2e-14 | 1.4e-6 / 5.4e-7 | 2.2e-6 / 6.5e-7 | 9.7e-7 / 3.0e-7 |
| OS | Euler SLAU slau1、衝撃波、TVD hybrid | 4.8e-12 | 6.0e-12 | 1.7e-12 | 1.1e-5 | 1.4e-5 | 8.9e-6 |
| SBLI | NS SLAU slau1、衝撃波 / 境界層 | 3.2e-12 | 3.3e-12 | 1.7e-12 | 6.0e-6 | 8.5e-6 | 3.3e-6 |
| SBLI | NS KEEP+SLAU（設定どおり） | 2.3e-13 | 2.8e-13 | 2.0e-13 | 5.4e-6 | 7.7e-6 | 4.8e-6 |
| BL | NS SLAU slau1、圧力一定の遠方場 | 1.2e-13 | 6.7e-14 | 1.8e-13 | 2.2e-6 | 1.4e-6 | 4.9e-6 |
| SWLBLI | NS SLAU slau1、2700 x 480 | 1.4e-13 | 2.2e-13 | 1.1e-13 | 2.0e-6 | 4.1e-6 | 3.1e-6 |

DF で 1e-12 を超える 2 ケース（OS、SBLI slau1）は、2〜4 点でのみ超える（OS は上側境界付近、
SBLI は前縁）。差の中央値は 1e-15 である。設定どおりの HR-SLAU2 では、上で述べた wiggle 検出器の理由により、
DF / FP32 の差は 1e-9..1e-6（OS、BL）および 1e-3（SWLBLI、解析解から 40 ステップ後）となる。
HR-SLAU2 の EVC は DF で 5e-11（速度）。

TVD-RK3 のステージ 2 と 3（`calc_step2_3`）は増分形式
Q^(n+1) = Q^(*) + (alpha (Q^n - Q^(*)) - gamma R) / (alpha + beta) で評価する。以前の形式
(alpha Q^n + beta Q^(*) - gamma R) / (alpha + beta) は状態量全体に丸められた 1/3 を掛けていた。
一様な気体（beta = 0 の EVC、150 ステップ）：FP32 では旧形式で最初の 50 ステップ以内に rho が 1 ulp 変化したが、
増分形式では変化しない。FP64：RK4 の設定は変化なし、RK3 の設定は 3e-15..9e-14 の差
（HR-SLAU2：BL 2e-6、SWLBLI 8e-4）。
`OUXSBLI_CONFIG=prec=df` での既存テスト群：test_st、test_os、test_bl、test_evc で 9 passed。
`prec=fp32` では、test_evc（KEEP4/6 の次数；渦の密度振幅 2e-7 が FP32 の丸めの水準にある）と
test_bl の速度分布が失敗する。これらの許容値はそのままにしている。

FP32 の SASS（`cuobjdump -sass`、`bench_prec.FP64_OP`）：上記のどの設定のどのカーネルにも FP64 命令はない。
3D_solver TBL（RESCALE、65 x 49 x 22、20 ステップ；`calc_rescale` の
`calc_mean` / `copy` と TBL の境界条件を手書きカーネル化）：FP64 出力は以前とビット単位で一致。
DF と FP64 の差は rho 5.7e-14、p 3.5e-13、速度 1.1e-13。HPC SDK 25.5 では、
`set.f90` が `!$cuf` ループ内に状態量の演算を持つ 3D ケース（例：SWTBLI、BL、OS、STZ）は
依然として `PREC='DF'` でビルドできない。冒頭の表は HPC SDK 26.5 で計測した。

## diffFP32 の規則（`ouxsbli/tests/test_prec_difffp32.py`、slow） { #difffp32-rules }

3D EVC（Euler 渦、密度振幅約 2e-7、1 周期）、n = 64/128/256 での L2(rho)：

| KEEP | モード | n=64 | n=128 | n=256 | 次数 | 最大 / FP64 | 規則 |
|---|---|---|---|---|---|---|---|
| 2 | FP64 | 5.078e-07 | 1.056e-07 | 3.191e-08 | 2.00 | 1.00 | |
| 2 | DF, MIXED, MIXED_CELL | 5.078e-07 | 1.056e-07 | 3.191e-08 | 2.00 | 1.00 | 合格 |
| 4 | FP64 | 3.210e-08 | 2.533e-09 | 1.994e-10 | 3.67 | 1.00 | |
| 4 | DF | 3.210e-08 | 2.533e-09 | 1.993e-10 | 3.67 | 1.00 | 合格 |
| 4 | MIXED | 3.210e-08 | 2.543e-09 | 3.086e-10 | 3.35 | 1.55 | 不合格 |
| 4 | MIXED_CELL | 3.210e-08 | 2.541e-09 | 3.075e-10 | 3.35 | 1.54 | 不合格 |
| 6 | FP64 | 3.782e-09 | 1.478e-10 | 1.375e-12 | 5.71 | 1.00 | |
| 6 | DF | 3.782e-09 | 1.478e-10 | 1.384e-12 | 5.71 | 1.01 | 合格 |
| 6 | MIXED | 3.774e-09 | 3.406e-10 | 2.601e-10 | 1.93 | 189 | 不合格 |
| 6 | MIXED_CELL | 3.755e-09 | 2.936e-10 | 3.040e-10 | 1.81 | 221 | 不合格 |

判断：`KEEP_PREC='MIXED'`（面形式）は残し、セル形式（`MIXED_CELL`、上下の表の行）は
この比較の後に削除した。密度の頭打ちの水準は同じで、速度誤差が 5 倍大きく、保存的でないためである。

混合精度の頭打ちの原因（EVC KEEP6、n = 256）：

* 代数は厳密である。real(8) 成分の `type(dev)` は FP64 を再現する（L2 1.3754e-12）。
  頭打ちは偏差項の FP32 丸めによる。
* 誤差は計算中に蓄積する。1/4、1/2、3/4、1 周期後の L2(rho_MIXED - rho_FP64) は
  0.86、1.46、2.07、2.54 x 1e-10（MIXED_CELL は 0.96、1.72、2.40、2.97 x 1e-10）。各ステップで
  約 eps32 x |1 方向の流束差| が加わる。この低マッハ数の渦では x/y/z の流束差は相対 1e-2 程度で
  ほぼ打ち消し合う（div u ~ 0）ため、それぞれの丸めが正味の変化に比べて大きい。
  diffFP32 のエントロピー波にはこの打ち消しがない。
* したがって制約になるのは次数ではなく誤差の水準である。KEEP2（n = 256 で 3e-8）は頭打ちに達せず、
  KEEP4 は n = 256 で、KEEP6 は n = 128 で達する。
* 面形式とセル形式：密度の頭打ちは同じ。1 周期後の速度誤差は 1.1e-7（MIXED）
  対 5.5e-7（MIXED_CELL）。MIXED は保存的で、すべての KEEP カーネル（壁面、COMMZ、
  NS 融合）で動作する。MIXED_CELL は Euler/周期のみで、8-13 % 安価（KEEP6 で FP64 の 0.92 対 1.01）。
  推奨：MIXED（面形式）を残す。

ETGV 66^3、RK4、dt = 0.01、20000 ステップ（t = 200）、KEEP2 と KEEP6：どのモードも
test_etgv の範囲（ke/ke0 <= 1.01、|entropy| < 3e-3）を外れない。FP64、DF、混合精度の各形式はすべて
計算全体を通じて範囲内にある。計算全体での max |ke/ke0 - FP64|：KEEP2 DF 6.1e-3、MIXED
5.2e-3、MIXED_CELL 5.8e-3；KEEP6 DF 2.2e-3、MIXED 6.2e-3、MIXED_CELL 5.9e-3（非粘性 TGV の
丸め誤差の成長による。diffFP32 と同様に DF も FP64 から離れる）。

DF での既存テスト群（`OUXSBLI_CONFIG=prec=df`、コミット 4ff0ee0）：test_etgv 1 passed、
test_evc_3d 2 passed（KEEP4/6 の次数）、test_os_3d 1 passed（Rankine-Hugoniot）、test_bl_3d 6
passed（Blasius）、test_nstgv_ke_eps 2 passed（KEEP と SLAU の収支）。test_tbl はスキップ（参照
データがこのチェックアウトにない）。
既存テスト群：`pytest -m "not slow"` 33 passed / 14 skipped（d911d5a と同じ）。
`OUXSBLI_CONFIG=keep_prec=mixed|keep_prec=mixed_cell|prec=df pytest test_etgv.py` は合格。
`OUXSBLI_CONFIG=keep_prec=mixed pytest test_nstgv_ke_eps.py`（KEEP+NS 融合）は合格。
`OUXSBLI_CONFIG=weno_prec=mixed pytest test_weno.py -m "not slow"` は合格（EVC WENO+LF の次数
>= 3.0、OS Rankine-Hugoniot）。WENO 再構成単体（`weno_order.cuf`、O(1) のデータ）：MIXED は
2.7e-10 で頭打ち（FP64 は N = 1024 で 5e-13）、W32P64 は FP64 に一致する。diffFP32 の
`tools/check_identities.py`：すべての恒等式が成り立つ。

## 3D_solver：コスト（`python -m ouxsbli.analysis.bench_prec --n 256 --steps 20`）

ETGV 256^3、RK4、20 ステップ。1 ステップあたりの GPU 時間 [ms] は nsys による。「ops」は
`calc_keep_x_in` の SASS 命令の集計（FP64 パイプ：D* と F64 オペランドを持つ F2F/I2F；FP32：FADD/FMUL/FFMA/FSETP/
FMNMX/FSEL/MUFU）。モデルは集計値を FP64:FP32 のスループット比 1:64（この GPU）と
1:2（GH200/H100）で換算したもので、メモリ転送は考慮しない。

| KEEP | モード | KEEP カーネル | 全カーネル | KEEP / FP64 | FP64 ops | FP32 ops | 1:64 モデル | 1:2 モデル |
|---|---|---|---|---|---|---|---|---|
| 2 | FP64 | 12.202 | 29.578 | 1.00 | 27 | 8 | 1.00 | 1.00 |
| 2 | DF | 12.467 | 30.024 | 1.02 | 12 | 447 | 0.70 | 7.60 |
| 2 | MIXED | 17.966 | 35.257 | 1.47 | 57 | 71 | 2.14 | 2.98 |
| 2 | MIXED_CELL | 15.669 | 32.912 | 1.28 | 50 | 125 | 1.92 | 3.63 |
| 6 | FP64 | 30.305 | 47.931 | 1.00 | 113 | 8 | 1.00 | 1.00 |
| 6 | DF | 22.164 | 40.125 | 0.73 | 12 | 2003 | 0.38 | 8.66 |
| 6 | MIXED | 30.552 | 48.175 | 1.01 | 111 | 285 | 1.02 | 2.17 |
| 6 | MIXED_CELL | 27.755 | 45.327 | 0.92 | 98 | 467 | 0.93 | 2.83 |

読み取り：

* この GPU では DF が最速の KEEP6 である（0.73 倍）。diffFP32 と同様である（そちらでは KEEP2 が 0.44 倍。
  ここでは KEEP2 はメモリ律速で 1.0 倍）。
* 混合精度の各形式は KEEP6 で FP64 パイプの処理を減らさない。各面で 7 変数の 6 点 FP64
  差分をとって狭める（約 90 DADD/F2F）ため、FP64 パイプ命令数は FP64 KEEP6 の積和そのもの（113）と
  同程度になる。さらに偏差の演算に、単純な FP32 KEEP の 2.5〜4 倍の FP32 命令がかかる。
* 1:2 モデル：ネイティブ FP64 が最も安価である。MIXED（2.2 倍）と MIXED_CELL（2.8 倍）は DF（8.7 倍）より速く、
  混合精度 < DF という予想された順序はそこでは成り立つが、どちらも FP64 を上回るとは見込まれない。
  Miyabi（GH200）で同じコマンドにより確認する予定。
* 混合精度の形式に対する次の改善策：タイル内の面の間で狭めた差分を共有する
  （面とステンシル点ごとではなく、セルと変数ごとに DADD+F2F を 1 回）。これにより
  KEEP6 の FP64 パイプ命令数は約 40 に減る見込みである。
