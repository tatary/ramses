# 刻み幅を決めた条件とセルの診断 (dt limit diag、2027-01-02)

## 目的

`music_M5e10_in_M1e12` (job 373579) で fine step の平均が 3.7e-7 から 2.0e-7 に縮み、coarse step が通常の 1/35 になる区間
(step 859〜873 など) が出た。ログでは高温の超新星 (球の最高温度 1e9〜1e12 K) の直後に見えるが、どのセルの何が刻みを
決めているかは分からない。それを coarse step ごとに記録する。計算結果は変えない。

## スイッチ

`timer_sf_wait=.true.` のときだけ動く (新しい namelist 変数は無い)。

## 記録するもの

`newdt_fine` が level ごとに求める刻み (`dt_own`) を最後に短くした条件を分類する。

| 番号 | 名前 | 条件 |
|---|---|---|
| 1 | tff | 自由落下時間 (`rho_max` と sink) |
| 2 | aexp | 膨張 (0.1/H) |
| 3 | vsink | sink の速度 |
| 4 | acc | sink の降着 |
| 5 | rt | RT の Courant 条件 × `rt_nsubcycle` |
| 6 | part | 粒子の速度 |
| 7 | hydro | 流体の Courant 条件 (`courant_fine`) |

level の step のうち、その level 自身の条件が使われたもの (`dt_own <= dtnew`、つまり粗い level から渡された刻みより
自分の条件のほうが短いか等しい) を「own」として条件別に数える。own の中で最短の step について、条件と fine step の番号、
流体の条件ならそのセルを残す。

rt の条件は level ごとに半分になるので、rt が決めているときは全 level が own に数えられる。

## セルの求め方

`courant_fine` (新しく `hydro/` から patch に写した) は、各ランクで最短の刻みを出したベクトル (`cmpdt` の後の値) を
覚えておく。流体の条件がその level の最短で、かつその coarse step の記録より短いときだけ、`MPI_MINLOC` で持ち主の
ランクを決め、そのランクがセルの値を `MPI_BCAST` で配る。追加の通信はこのときだけ。

## 出力 (標準出力、coarse step ごとに step した level につき 1 行)

` DT diag: step N level L steps n own m by tff/aexp/vsink/acc/rt/part/hydro c1..c7 min dt X NAME fine S C*dx/dt[km/s] V`

流体の条件のときは続けて

` cell x X Y Z nH .. T2[K] .. cs[km/s] .. |v| .. v VX VY VZ gratio .. Z .. rank R`

- `C*dx/dt`: その刻みを Courant 条件として読んだときの信号速度 (流体なら 3 cs + |vx| + |vy| + |vz|)。
- `x` はコードの長さの単位 (セルの中心)、`T2` = T/mu、`v` は km/s、`gratio` は `cmpdt` の重力の比、`Z` は金属の質量比。
- `fine` は記録したときの `nstep`。

## 試験 (2027-01-02、GNU、DICE の円盤 + 星風、4 ランク、5 step)

- 変更前のビルドと出力 68 ファイルを比べ、`compilation.txt`、`patches.txt`、timer の 8 ファイル以外は一致。
- step 1 で流体の条件 (cs = 118 km/s、3 cs = 353 km/s が `C*dx/dt` と一致、持ち主はランク 1 と 2)、以後は rt。
- 確かめていないこと: Intel のビルド、`dynamic_subcycle=.true.`、sink や粒子の条件が決める場合、本番の規模での費用。

## 変更したファイル

- `amr_commons.f90`: カウンタ。
- `courant_fine.f90` (新規、`hydro/courant_fine.f90` の写し): セルの特定と `dt_diag_report`。
- `newdt_fine.f90`: 条件の分類。
- `amr_step.f90`: own の計数と最短の記録。
- `adaptive_loop.f90`: coarse step ごとの `dt_diag_report`。
