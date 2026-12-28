# cooling の substep が多いセルの診断 (cool_diag、2026-12-27)

## 目的

`music_M5e10_in_M1e12` (job 369521) では、星形成前の同期の 40% で、いちばん遅いランクが cooling のいちばん長いランクだった。
`sf_wait_steps_*.dat` の `loopmax` (1 つのセル列の反復回数の最大) は中央値 713 で、ほぼ常に 700 回前後の substep を要求するセルがある。
どのセルが、どの刻み幅の判定で substep を短くされているかを記録する。計算結果は変えない。

## スイッチ

`timer_sf_wait=.true.` のときだけ動く (新しい namelist 変数は無い)。
`cooling_fine` が最初に呼ばれたときに `cool_diag_init` がカウンタを確保し、`rt_solve_cooling` は確保済みかどうかで記録の有無を決める。

## 数えるもの (`rt_solve_cooling` の 1 回の呼び出しの中の 1 セルごと)

- substep の数 (`cool_step` を呼んだ回数。採用と棄却の両方)。
- 採用された substep のうち、次の刻みを 2 倍にできたもの (`fracMax < 0.5`)。
- 採用されたが 2 倍にできなかった substep を、`fracMax` を決めた判定ごとに (held)。
- 棄却された substep を、棄却した判定ごとに (rejected)。

substep の数 = doubled + held の合計 + rejected の合計。

判定の番号 (`cdg_ncat = 2 nGroups + 6`):

| 番号 | 判定 |
|---|---|
| 1 … nGroups | その group の光子密度 `Np` (code 1) |
| nGroups+1 … 2 nGroups | その group の flux `Fp` (code 2) |
| 2 nGroups+1 | 温度 `T2` (code 3) |
| 2 nGroups+2, +3, +4 | `xH2`, `xHI`, `xHII` (code 6 の 3 つの項のうち最大のもの) |
| 2 nGroups+5 | He (code 7、種は分けない) |
| 2 nGroups+6 | 電子密度 (code 8) |

code 6 は 3 つの項の最大値で判定するので、記録するときだけ 3 項を別々に計算し直してどれが最大かを決める (`dUU` は触らない)。

## 集計

スレッドごとの列に足し、coarse step ごとに `cool_diag_report` (`adaptive_loop` から) がスレッド番号順、続いてランクで合計して書き出し、0 に戻す。

- substep 数の分布: bin b = [2^(b-1), 2^b) のセル数と substep の合計 (20 bin)。
- 「硬いセル」 (1 回の呼び出しで `cdg_nstiff = 64` substep 以上) のセル数、substep の合計、doubled、held と rejected の判定別の合計。
- ランクごとに、その coarse step で substep が最大だったセル 1 個の記録。

## 出力

### `cool_stiff_<job>.dat` (ランク 1 が書く。job 番号は `sf_wait_steps_<job>.dat` と同じ決め方)

coarse step ごとに `S` の行 1 つと `C` の行が最大 8 つ。列の意味は先頭の `#` 行にもある。

`S nstep_coarse nstep aexp cells substeps stiff_cells stiff_substeps stiff_doubled max_rank_stiff_substeps rank | cells(nbin) | substeps(nbin) | held(ncat) | rejected(ncat)`

- `cells`: セル × 呼び出しの数。`max_rank_stiff_substeps rank`: 硬いセルの substep がいちばん多いランクの値とそのランク。

`C nstep_coarse rank level x y z nstep substeps doubled dt ddt_min nH Zsolar T2_start T2_end cooling_on dx_SS xion_start(nIons) xion_end(nIons) Np_start(nGroups) Np_end(nGroups) reduced_flux_start(nGroups) dNpdt(nGroups) held(ncat) rejected(ncat) rank_stiff_substeps rank_substeps`

- そのランクで substep が最大だったセル。substep の多いランクから 8 個。
- `x y z` はコードの長さの単位 (粒子の `xp` と同じ)、`nstep` はそのときの fine step、`dt`、`ddt_min` は秒、`nH` は cm^-3、`T2` = T/mu [K]、`Np` は cm^-3、`reduced_flux` = |F|/(c_red N)、`dNpdt` は cm^-3 s^-1 (`rt_smooth` の項)。
- `start` は呼び出しの最初 (値を正当な範囲に直した後)、`end` は呼び出しの最後。
- `rank_stiff_substeps`、`rank_substeps`: そのランクの硬いセルの substep と全 substep (その coarse step の合計)。

### 標準出力 (coarse step ごとに 1 行)

` Cool diag: cells with >= 64 substeps: N, P % of all substeps, max M (rank R), main test NAME (Q % of their substeps)`

`NAME` は硬いセルの held + rejected がいちばん多い判定 (`Np3`、`Fp1`、`T`、`xH2`、`xHI`、`xHII`、`He`、`ne`)。

## 費用

セルごとに整数の加算が数個と、呼び出しの最初に状態の写し (1 セルあたり倍精度 20 個ほど)。`cool_step` 1 回 (表の補間が 10 回以上) に比べて小さい。
判定ごとの `if(dUU > fracMax) klim = …` は `timer_sf_wait` に関係なく通る (整数の代入 1 つ)。

## 変更したファイル

- `rt_parameters.f90`: カウンタの宣言。
- `rt_cooling_module.f90`: `rt_solve_cooling` と `cool_step` の計数、`cool_diag_init` / `cool_diag_new` / `cool_diag_where` / `cool_diag_report`。
- `cooling_fine.f90`: `cool_diag_init` の呼び出し、記録されたセルの level と位置。
- `adaptive_loop.f90`: coarse step ごとの `cool_diag_report`。
