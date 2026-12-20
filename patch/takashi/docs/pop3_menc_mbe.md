# Pop III は Menc/M_BE が下限以上の雲でだけ作る (`pop3_MencMBE_min`、2026-12-20)

`&SF_PARAMS` の `pop3_MencMBE_min` (既定 -1 = 条件なし)。`pop3_model` 4-6 (雲スケールの降着率から質量を決めるモデル) で効く。

## 動機

M1e10_in_M5e11 (z = 22.4 まで) と M5e10_in_M1e12 (z = 25 まで) で、Pop III の形成イベントが 305 / 214 回あり、
その 46% / 29% が雲の Menc/M_BE < 1 でできていた (中央値 1.4 / 2.3)。Ramses-FG の 4sigmaM10 / 5sigmaM5e10 では
中央値 10 / 14、1 未満は 148 回中 1 回 / 185 回中 0 回。

Menc/M_BE < 0.3 のイベント (M1e10 で 56 回) の中身:

- 91% は、3 Myr 以内に 10 pc 以内で別の Pop III ができている。
- 中心の 1-数セルだけが冷たく高密度 (約 350 K、nH 約 2e6 cm^-3) で、0.5 pc では 7000 K、2 pc では 1.8e4 K、
  86% は 2 pc で外向き (中央値 +8 km/s)。直前の Pop III の HII 領域に残った塊。
- 「雲」は R_cloud 0.05 pc (セル 1-2 個)、M_cloud 約 40 Msun なのに、降着率の式から約 240 Msun の星ができる。

セルの条件 (Jeans 長による密度の閾値、27 セルの密度の極大、div v < 0) だけでは、こういう塊を落とせない。
Ramses-FG の前のランは `loc_vir=1d0` (27 セルの速度分散を含むビリアル条件) で、2026-11-24 にそれを外して
div v < 0 に替えた (merge_ks.md「速度分散の条件を外し…」)。前のランで低い Menc/M_BE が無かったのはこの条件の
ためと考えているが、`loc_vir` を戻したランで確かめてはいない。

## 仕様

`get_mdot_dependent_pop3_mass` で、雲 (落下している殻のうち Menc/M_BE が最大の殻; `cloud_from_shells`) の
Menc/M_BE が `pop3_MencMBE_min` 未満なら `Mpop3 = 0` にする。`pop3_model=6` の質量の下限 (5 Msun) と同じ経路:
その step では星を作らず、ガスも減らさない。候補のセルは次の step でまた判定される。

- M_BE は殻の熱圧と密度から (`1.18 P^1.5 / (rho^2 G^1.5)`)。乱流は入っていない。
- 雲の定義は変えていない。条件を満たして星になるときの R_cloud、Mdot_cloud、Mpop3 の式も同じ。
- 起動時に `Pop III formation only in a cloud with Menc/M_BE >= ...` を出す。
- 落とした候補は殻の表と要約の行 (1 回 8 kB) を出さない。落とした回数が 1, 10, 100, ... 回目のときだけ
  `Pop III candidates dropped by pop3_MencMBE_min so far` を 1 行出す。殻の表 (KS DEBUG) は要約の直前に移した
  ので、候補が同時に複数あるときは行の順番だけ変わる。

## 落とした候補の印 (`pop3_wait_ff`, `pop3_wait_dist_pc`)

落とした候補をそのままにすると、最高 level の毎 step 判定し直す。判定 1 回は、`set_ufront` (全 level の全セルを
`unew` から写し、変数ごと level ごとに逆向きの境界通信) と殻の集計で、12 ランク・1 ランク 25 万セルの試験で
38 ms + 60 ms。本番 (M1e10、1 ランク 140 万セル、平均 0.3 s / step) では step が数倍になる見積もり。

そこで落とした候補の位置に質量 0 の粒子 (family 10 `FAM_P3WAIT`、header の表では `pop3_wait`) を置く。

- 待ち時間は `pop3_wait_ff` (既定 0.1) × 候補セルの自由落下時間 `sqrt(3 pi / (32 G rho))`。nH = 3e6 cm^-3 で
  2.6 万年の 0.1 倍。`pop3_wait_ff <= 0` なら印を置かず毎 step 判定する。
- 印から `pop3_wait_dist_pc` (既定 1 pc、物理) 以内のセルは Pop III の候補にならない。若い Pop III の近くを
  除外するリスト (`get_pop3_pos_list`) に、印を別の半径つきで加えている。候補にならないので `set_ufront` も
  殻の集計も走らない。
- 粒子の `tp` は誕生時刻ではなく **残り時間** (コード単位)。`get_pop3_pos_list` が最高 level の step ごとに
  `dtnew(nlevelmax)` を引く (コードの時刻 `t` は粗い step でしか進まないので使えない)。0 以下になったら
  除外をやめ、`thermal_feedback` がその粒子を消す (その level の次の呼び出しで。期限切れの印が 1 step 残る)。
- 印は置いたセルのガスの速度で動く。`idp = 0`、`zp` = 落としたときの Menc/M_BE、`mp0` = M_cloud、
  `msp0` = 条件が無ければできた Pop III の質量。output に書かれるので再開しても続きから数える。
- `NFAMILIES` を 9 から 10 にした。header の 11 行の表は変わらず、`FG family` の表に `pop3_wait` の行が増える。
  解析側は `ramses_compat.FG_FAMILIES` に `pop3_wait` を足した。

## 殻の集計を最外殻の内側だけに (`get_shell_quantities`)

殻は最高 level のセル幅の 1000 倍 (本番で 40 pc) までなのに、全 level の全セルを 60 個の殻と突き合わせていた
(2 回)。最外殻より遠いグリッドとセルを飛ばすようにした。数えるセルと足す順番は同じで、結果は変わらない。
Pop III の質量、SFC の印、ガスの除去の集計が同じだけ軽くなる。手元の試験は殻が箱の大半を覆うので、速さの
効果は測れていない。


## 試験 (2026-12-20)

`l5_14_test.nml` の宇宙論試験 (12 ランク) を、最初の Pop III (Menc/M_BE = 3.6e4、粗い箱なので大きい) の前の
output から再開。下限は 1e5 にして落とす。

| | 結果 |
|---|---|
| 変更前のバイナリ | Pop III 8 個 (8 連星、2413 Msun) |
| 変更後、既定値 (下限なし) | 同じ。output の 72 ファイル (amr, hydro, part, rt, grav, sink) と `pop3prof` がバイナリ一致 |
| 下限 1e5、殻の集計を速くする前 / 後 | Pop III 0 個。2 つの output の 144 ファイルがバイナリ一致 |
| 下限 1e5、`pop3_wait_ff=-1` (印なし) | 上と一致。候補は 6 step 続けて判定される |
| 下限 1e5、`pop3_wait_ff=0.1` | 判定は step 377 と 381 の 2 回。output に印 1 個 (残り時間 > 0、zp = 3.6e4) |
| 下限 1e5、`pop3_wait_ff=1d-3` | 毎 step 判定 (6 回)。output に印 2 個 (期限切れで消える前の 1 個と新しい 1 個) |

印ありの試験は `pop3_wait_dist_pc=1d2` (セルが 34 pc の粗い箱なので)。

## 残り

- 本番での効果 (イベント数、質量、同じ場所での繰り返し) と時間 (`sf - candidates`、印の数) は未確認。
- 印の距離 1 pc と待ち時間 0.1 t_ff は目安。塊が待ち時間のうちに 1 pc 以上動けば別の候補として判定される。
- 最高 level が無くなると印は数えられない (候補も出ないので害はない)。
- SFC の印 (`pop2_SFC_marker`) と Pop II には課していない。
