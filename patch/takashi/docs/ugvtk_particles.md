# ugvtk の範囲内の粒子の出力 (2026-12-23)

`output_analysis.f90` の `ugvtk_output_particles`。SFC / SFC marker の形成時の ugvtk (入れ子の一様格子) と
一緒に、同じ範囲にある粒子と sink を 1 ファイルに書く。既定は off。

## 動機

ugvtk を星団形成シミュレーションの初期条件に使いたい。格子のファイルにはガス、輻射場、重力ポテンシャル、
粒子の密度 (`rhoDM`, `rhostar`) はあるが、粒子そのものは無い: ダークマターの速度、個々の星の質量と年齢、
Pop III / BH / sink は密度にも入っていない。

## namelist (`&OUTPUT_PARAMS`)

| 変数 | 既定 | 内容 |
|---|---|---|
| `ugvtk_part` | `.false.` | 形成時の組に `ugvtk/SFC<idp>.<nstep>.part.vtk` を足す |
| `ugvtk_part_lrange` | `12` | 範囲 = level `nlevelmax - ugvtk_part_lrange + 1` の立方体 (組のいちばん粗い level より粗くはしない; 0 以下: 組全体) |

## いつ出るか

- 出る: `output_around_SFC` が形成時に呼ばれたとき (SFC marker、`pop2_model` 4/5 の SFC 粒子。条件は格子と同じ
  `SFC_output_minmass`)。
- 出ない: 年齢ごとの出力 (`SFC_output_at_given_age`; suffix 付きの呼び出し)、星のまわりの出力
  (`output_around_star`: Pop III の形成時、`idp_ugvtk`)。
- 形成時の出力は marker を作る前に書くので、その marker 自身はファイルに入らない (位置は格子の中心)。

## 範囲

事象の位置を中心に、level `lpart` のセル `NI_ugvtk` 個分を一辺とする立方体を箱で切ったもの
(`BOXMIN[pc]`, `BOXMAX[pc]`)。同じ level の格子ファイルはこれをセルに合わせてずらした立方体なので、端で
セル 1 個分までずれる。周期境界は越えない (格子と同じ)。

## 中身

legacy VTK の POLYDATA、binary (big endian)、倍精度 (level 24 のセルは箱の 1e-7 で単精度では足りない)。

- 表題の行: `levels=<組の level>`, `level_part`, `nstep_coarse`, `nstep`, `NI`, `nsink`
- FIELD: `REDSHIFT`, `TIME` (Myr、格子と同じ定義), `BOXMIN[pc]`, `BOXMAX[pc]`
- `POINTS`: 位置 [物理 pc、箱の角から。格子の `ORIGIN` と同じ座標]
- `VERTICES`: 粒子 1 個に頂点 1 個 (これが無いと表示ソフトで何も出ない)
- `velocity[km/s]` (`vp * scale_v`。ガスの `vx` などと同じ換算), `mass[Msun]`, `id`, `family` (int),
  `age[Myr]`, `tp_code`, `zp`, `mass0[Msun]`

入る粒子: tracer と sink の cloud 粒子 (family 9。sink を標本化しているだけ) 以外の全部。そのあとに sink を
family 100 として足す (`xsink`, `vsink`, `msink`, `idsink`)。

- `age[Myr]`: family 2-8 (Pop II、Pop III、SN、dead、BH、SFC、PSC) は `tp` からの固有時間、sink は `tsink`
  (元になった星の `tp`) から。それ以外は -1。
- `tp_code`, `zp` は配列のまま (SFC marker の `zp` は -半径、family 10 の `tp` は残りの待ち時間)。
- `mass0` は `mp0` (INIT_STELLAR_MASS が無ければ 0)。marker では雲の質量。
- 質量 0 の粒子も入る: marker (7, 8, 10)、sink になった BH 粒子 (`mp = 0` にされて sink が引き継ぐ)。
  質量を数えるときは BH 粒子と sink を両方足してよい (二重にはならない)。
- `id` は倍精度で書いている (2^53 まで正確)。粒子の `id` と sink の `id` は別の番号付け。
- 粒子は粒子の時間積分が持っているその時点の値。位置はその粒子のいる level のガスと同時刻、速度は配列のまま
  (leapfrog の半 step のずれは直していない)。

読み方 (Python):

```python
b = open(fn, 'rb').read()          # 行は '\n' 区切り、配列は直後に big endian で続く
# "POINTS n double" -> >f8 が 3n、"VERTICES n 2n" -> >i4 が 2n、"VECTORS name double" -> >f8 が 3n、
# "SCALARS name double|int 1" + "LOOKUP_TABLE default" -> >f8 / >i4 が n、
# FIELD の "name ncomp ntuple double" -> >f8 が ncomp*ntuple
```

## 実装

- 各ランクが自分の grid に付いている粒子 (`headl` → `headp` → `nextp`) から範囲内のものを 13 列の倍精度に詰め、
  `MPI_GATHERV` でランク 1 に集めて書く。sink は全ランクが同じ配列を持つのでランク 1 で足す。
- 一時ファイルに書いて完成後に改名する (格子と同じ `ugvtk_finish_file`)。名前が `*.*.*.vtk` の形なので、
  再開時に捨てた枝のファイルを `orphan_<nstep>/` へ移す処理にもそのまま乗る。解析側の
  `ugvtk_load.py` は level が数字のファイルだけ読むので影響しない。
- 総数 × 13 が既定の整数に収まらないときは書かずに警告する (`ugvtk_part_lrange` を下げる)。
- ログ: `(ugvtk_output_particles) <file>: N particles + M sinks inside the level L cube, t s`

## 試験 (GNU、4 ランク、領域型の初期条件に Pop II marker; 3 step)

| 比較 | 結果 |
|---|---|
| 変更前 (HEAD) と `ugvtk_part=.true.` | 格子の vtk 28833 本、`logSFC`、`logSFC_1Dprof`、step の要約が一致 |
| 組の数 | SFC の 9348 組すべてに粒子ファイル、Pop III の 263 組には無し |
| 中身 | 全粒子が `BOXMIN`-`BOXMAX` の内側、id の重複なし、family 2/3/6/7/8 |
| 格子の `rhostar` との照合 (同じ事象) | level 7 の格子の範囲では Pop II の質量の和が一致 (比 1.000000) |
| sink あり (`bhpop3`) | sink 28 個が family 100 で入り、cloud 粒子 (family 9) は入らない |

## 限界・未確認

- 宇宙論ラン (ダークマター粒子、`use_proper_time=.false.` での年齢の換算) では未実行。
- Intel のビルドは未確認。
- 粒子数の多い範囲での時間とメモリは未確認 (ランク 1 に全部集める)。M5e10 (DM の最小質量は約 4e2 Msun) で
  level 13 の立方体 (z = 25 で一辺 5.8 kpc) なら 1e5-1e6 個、1 個 108 byte の見込み。
- 上の照合で、粗い level の格子では `rhostar` の積分が粒子の和より小さかった (level 6 で 0.03%、level 5 で 1.5%)。
  粒子ファイルではなく格子側 (`set_particle_density` の上の level への集約) の性質で、原因は調べていない。

## 格子の `rhoDM` / `rhostar` の修正 (2026-12-30)

`set_particle_density` は、細かい level の粒子の密度を親セルへ足し上げるとき、他ランクの写し (virtual) の値を
更新していなかった (足し上げが全部終わってから `make_virtual_reverse_dp` だけ)。子の格子が別のランクにあると
0 を足すので、`two_tier_balance=.true.` では level <= Ls の箱から、それより細かい level にいる粒子の質量が落ちた。
two-tier なしでも、格子の外へ出た粒子を親の隣のセル (写しのことがある) に載せた分が、さらに粗い level へ届かなかった。

修正: 各 level を足し上げる直前に、その level で `make_virtual_reverse_dp` (写しに載った分を持ち主へ) と
`make_virtual_fine_dp` (持ち主の値を写しへ) を呼ぶ。計算には影響しない (ugvtk の 2 変数だけ)。

試験 (上と同じ初期条件、sink あり、GNU、24 組): 格子の `rhostar` の和 ÷ 粒子ファイルの Pop II の和

| 箱の level | 1 ランク | 4 ランク | 4 ランク two-tier Ls=5 | 4 ランク two-tier Ls=6 |
|---|---|---|---|---|
| 7 (星のいる level) | 1.00002 → 1.00002 | 0.9999 → 1.00002 | 1.00002 → 1.00002 | 1.00002 → 1.00002 |
| 6 | 1.00002 → 1.00002 | 0.9946 → 1.00002 | 0.9975 → 1.00002 | 0 → 1.00002 |

- two-tier は `two_tier_test_shift=1` (2 つの分割がいちばん食い違う設定)。
- level 5 の箱は比べていない: 格子の箱はセルの境界に合わせてずれるので、粒子ファイルの範囲 (印を中心にした立方体) から
  はみ出す。
- 変更前後 (4 ランク、two-tier Ls=6 の 2 通り) で、`rhostar` 以外の格子の変数、粒子ファイル、`logSFC`、スナップショットは一致。
- 未確認: 暗黒物質のあるラン (`rhoDM` は同じコードを通る)、Intel、OpenMP、本番のランク数。
- この修正より前の ugvtk の `rhoDM` / `rhostar` は少なく出ていることがある (`music_M5e10_in_M1e12` の SFC1126 で、
  Pop II 2600 Msun に対して level 21 の箱 900、20 の箱 100、19 以下 0)。質量は粒子ファイルから数える。
- 格子ファイルの `ORIGIN` は最初のセルの中心 (角ではない)。
