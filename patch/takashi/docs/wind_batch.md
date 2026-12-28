# 星風エネルギーをまとめて球に入れる (`E_wind_batch`、2026-11-26)

## 動機

DICE のやり直しラン (`hu_lv15_lsig/hu_lv15`、dx = 3 pc) で、fine step の dt (中央値 0.3 kyr) を決めていたのは
SN でも RT でもなく、若い星の星風で温まったガスだった。

- `STELLAR_POPULATION_MASS=1` では 15 Msun の星粒子の 15% が `msp0 = 100 Msun` になり、その粒子だけが 44 Myr
  (`agemax`) まで星風のエネルギーを `msp0/mp0` (= 6.7) 倍して出す。質量放出は倍しない (意図した設計: `msp0 > 0` の
  粒子にだけ質量放出を負わせると星の質量が負になり得る)。
- エネルギーは毎 step、星のいる 1 セルに熱として入る。星の周り 17 pc 以内に nH ~ 1e-4、T/μ = 1e8-5e8 K のガス
  (合計 0.1 Msun 未満) ができ、その Courant 条件が levelmax の dt を決める。星形成の開始 (90 Myr) と同時に dt が
  5 kyr から 0.3 kyr に落ち、最初の SN (101 Myr) を待たない。
- 星風の周り 20 pc を除いて計算した dt は 100-130 Myr で 5 kyr、210 Myr で 1.3 kyr (RT の上限は 2.65 kyr)。
- `msp0 = 100 Msun` の粒子 1 個の星風エネルギーは 44 Myr で 2.6e49 erg (Z = 0.1 Zsun; 99% が最初の 10 Myr)、
  同じ星団の SN 約 1 発 (1e51 erg) の 2.5%。

## 方式

`&FEEDBACK_PARAMS` の `E_wind_batch` [erg] (既定 0 = 無効、今までどおり) を正にすると、

1. `msp0/mp0` 倍される星風エネルギー (年齢 `agemax` 以下) は星のセルに入れない。
2. 粒子が生まれてから出した累積エネルギー `msp0 × W(年齢, Z)` が `E_wind_batch` の倍数を越えた step で、越えた
   回数 × `E_wind_batch` を 1 つのパケットにする。`agemax` に達した step で端数を出す。
3. パケットは粒子の位置を中心とする半径 `Ncell_wind` × (星のいるセルの幅) の球 (セル中心が球に入る葉セル) に
   体積重みで入れる (星風は等方的なので体積重み; ユーザー 2026-11-26)。既定 `Ncell_wind = 4`。経路は SN reservoir
   (`sn_pending`) で、その level が次に動き出すとき (`prepare_sn_reservoir`) に `uold` に足される。半径の探索はしない。

質量・金属の放出、`agemax` より古い星の星風 (倍率なし、全粒子)、`msp0 = 0` の粒子は変えていない。

### 状態を持たない

`W(年齢, Z) = ∫ ½ mdot v² f da` [(km/s)²] は `get_wind_mass_loss_rate` の式の積分で、`f = mp/mp0` は残っている質量の
割合 (`d ln f/da = −(mdot + CC の率 × 放出質量)`; feedbk の質量放出は SN も期待値で連続的に引く。`agemax` までは
SN Ia はない)。年齢と金属量だけの関数なので、`module wind_batch` (`feedback.f90`) が初回に表 (log Z 65 点 ×
年齢 4401 点、双線形補間) を作る。パケットを出す step は `tp`, `zp`, `msp0` だけで決まり、粒子の属性も restart
ファイルの追加もない。放出待ちのエネルギーは `sn_pending` として既に restart に入っている。

- 今までの方式との差: 実際の粒子質量は dt の刻みで表の `f` とわずかにずれるので、エネルギーの総量は刻み誤差の
  分だけ違う。
- step の境界: step の始めの年齢を `a1 − dteff` で作るので、前の step の終わりの年齢と丸めの分だけずれる。累積
  エネルギーがちょうど倍数に乗る (確率 ~1e-16) とパケットが 1 個増減しうる。
- `agemax` をまたぐ step: ホストセルに入れる側は mid-step の年齢で切り替わる (元のコードのまま) ので、半 step 分の
  倍率なしの星風が重複するか抜ける (44 Myr の星風エネルギーは無視できる)。

## 条件

- `SN_reservoir=.true.` が必要 (`sn_pending` の経路を使う)。`STELLAR_POPULATION_MASS=1` のビルドが必要。
- ログ: `WIND_BATCH coarse/fine/level=... E_erg/r_pc/M_sphere_Msun=...` (パケットごと、rank 1)。
  `SN reservoir: released` の行は SN と星風の合計になる。

## 効かなくなること

球 (4 dx = 12 pc、nH 1-100 なら 200-2e4 Msun) に 1e48 erg を入れても数百 K 程度しか上がらず、すぐ冷える。星風は
実質的に効かなくなり、SN の前に nH ~ 1e-4 の空洞を掘る働きもなくなる。SN の空洞 (nH ~ 1e-4) の中にいる若い星の
パケットは今までどおり高温になりうる。

## 確認 (2026-11-26)

`run/fb6` の設定 (DICE dw1、levelmax 8、`sf_fg`、`SN_reservoir`、4 ランク 14 step) で

- `E_wind_batch = 0`: 変更前 (03ffcf10) と `amr/hydro/part/grav/rt` の 92 ファイルが bit 一致。
- `E_wind_batch = 1d48`: パケット 6243 個、合計 4.984200e52 erg。最終出力の星 280 個について
  `Σ aint(msp0 W / 1e48) × 1e48` を表から計算した値 4.984200e52 erg と一致 (端数込みの合計は 5.004e52 erg)。
  reservoir の放出は SN 4.370e53 + 星風 4.984e52 = 4.868e53 erg。

本番の解像度 (dx = 3 pc) での dt の伸びは未確認。ランク数を変えたときの一致、restart をまたぐ一致も未確認。

## 運動量で入れる (`wind_momentum`、2026-12-21)

`&FEEDBACK_PARAMS` の `wind_momentum=.true.` (既定 `.false.`、`E_wind_batch > 0` が必要) で、パケットは星風の
エネルギーの代わりに運動量を運ぶ。熱は入れない。

- 分解できない星風の泡は境界の混合で熱の大半を失い、殻が受け取るのはほぼ星風が運んできた運動量 `mdot v` になる
  (Lancaster et al. 2021 などでは 1-4 倍)。倍率は入れていない (1 倍)。
- 運動量の表は元からは無い。`get_wind_mass_loss_rate` の `mdot` と `v` から、エネルギーの表と同じ刻みで
  `P(年齢, Z) = ∫ mdot v f da` [km/s、単位質量あたり] を作る (`module wind_batch` の `pcum_wb`、`wind_cum_mass(..., 3)`)。
  金属量依存は fit のもの: 44 Myr までで Z = 0.01 / 0.074 / 0.1 / 1 Zsun に対して 5.2 / 18 / 22 / 81 km/s
  (`f` = 1 のとき; エネルギーは 4.7e46 / 2.1e47 / 2.6e47 / 1.2e48 erg/Msun)。
- パケットを出す step は今までどおり `E_wind_batch` (累積エネルギー) で決まる。パケットの運動量は、その step の前に
  最後に越えた閾値の年齢から、この step で最後に越えた閾値の年齢 (`agemax` に達した step は `agemax`) までの
  `msp0 × ΔP`。`wind_ejecta_sphere` の質量と同じ区間で、状態を持たない。`msp0` 倍はエネルギーと同じ。
- 球 (半径 `Ncell_wind` × dx) の全セルに同じ運動量密度 `p / V_sphere` を、粒子からセル中心への向きで入れる (体積重み)。
  経路は SN reservoir で、`sn_pending_ej` の列を `ndim` 本増やして持つ (`nej+1..nej+ndim`)。`apply_sn_reservoir` は
  運動量を足す前後の運動エネルギーの差を全エネルギーに足すので、内部エネルギーは変わらない。
- 正味の運動量 (ベクトル和) は厳密には 0 にならない。一様な格子で粒子の位置を乱数で振ると、|正味| / p は中央値 0.9%、
  最大 3% (球のセル数 約 268)。補正はしていない。
- restart: reservoir の trailer (v3) の列数が `nej + ndim` になる。`wind_momentum` なしで書いたファイルは読める。
  `wind_momentum` ありで書いたファイルを `wind_momentum` なしで読むと、保留中の運動量が 0 でなければ止まる。
- ログ: パケットごとに `WIND_MOM ... p_Msun_kms/E_erg_of_packet/r_pc/M_sphere_Msun=` (`WIND_BATCH` の行は出ない)。
  coarse step ごとに `SN reservoir: wind momentum deposited ... Msun km/s`。
- `agemax` より古い星の星風 (倍率なし、遅い) と `msp0 = 0` の粒子は今までどおり (熱でホストセルへ)。

### 確認 (`run/wm_*`: `wb_on` の設定、DICE dw1、levelmax 8、4 ランク 14 step)

- 既定値: 変更前 (572b10b7) と `amr/hydro/part/grav/rt` の 80 ファイルが bit 一致。
- `wind_momentum=.true.`: パケット 6243 個 (エネルギーのときと同じ数)、運動量の合計 3.956e6 Msun km/s。
  reservoir に入れた |dp| の合計との比 0.99994 (ログの桁の範囲)。最終出力の星 280 個から `f` = 1 として計算した
  値は 4.026e6 Msun km/s (エネルギーも同じ計算で 5.039e52 erg に対しコード 4.984e52 erg; どちらも 1-2% の差は `f`)。
  2E/p の中央値 1140 km/s。
- `wind_momentum` + `wind_ejecta_sphere`: 同じパケットで最後まで走る。

未確認: restart をまたぐ run、本番の解像度での効き (dx = 3 pc、球 200-2e4 Msun に対し粒子 1 個で約 1800 Msun km/s)。
宇宙論的な run (`aexp` の入る単位) では確かめていない。

## wind_momentum: 速度の形と星風の質量の温度 (2026-12-21)

ks M5e10 を `wind_momentum` 入りのバイナリで再開すると 8 分で止まった (job 365705、level 24、
`invalid dual energy for pressure rescue`)。直前のパケットは半径 0.18 pc、球の中のガス 2.2e-7 Msun、
運動量 124 Msun km/s。星のまわりがほぼ空で、球の中身が星風の質量だけになる状況。

変更は 2 つ。両方必要 (下のテスト)。

- **運動量密度を距離に比例させる** (`deposit_sn_reservoir`): セルの運動量密度は
  `p/V_sphere * r/(0.75 R)`、向きは星からセル中心。以前は全セル同じ大きさ (向きだけ放射状) で、星の位置での
  発散が div v ~ 2 sqrt(3) v/dx になる。冷たいガスでは Courant の 1 step で (gamma-1) div v dt ~ 1.07 > 1 となり、
  dual energy の -P div v dt の更新が符号を変える。一様膨張 (v ∝ r) なら同じ量は 0.2 程度。
  0.75 R は球の中の距離の体積平均。運動量の合計はセルの離散化のぶんだけずれる (下の DICE テストで 0.988)。
- **`T_wind_ejecta`** (`&FEEDBACK_PARAMS`、既定 1e4 K、0 で無効): `wind_ejecta_sphere` と併用するとき、星風の
  質量に電離ガス (mu = 0.6) のその温度の内部エネルギーを付けて入れる。

テスト (DICE dw1、levelmax 8、4 ランク 14 step、`pressure_fix_cond=3`)。テスト用ビルドだけの細工で、1 つの星の
パケットだけを残し、球のガスを 1e-19 倍に薄め、星風の質量と運動量を 1e6 倍にして「星風の質量 >> ガス」を作った。

| 速度の形 | T_wind_ejecta | 結果 |
|---|---|---|
| 一様 (変更前) | 0 | 2 step 目に同じエラーで停止 |
| 一様 (変更前) | 1e4 K | 7 step 目に同じエラーで停止 |
| r に比例 | 0 | 2 step 目に同じエラーで停止 |
| r に比例 | 1e4 K | 最後まで走る (内部エネルギー <= 0 のセルなし) |

細工なしの同じ run: 6243 パケット、入れた運動量 / パケットの合計 = 0.988。
未確認: ks の解像度 (level 24) での実行、restart をまたぐ場合。

### pressure_fix_cond=3 の safety net (2026-12-21、`godunov_fine.f90` の `set_uold`)

保存形の熱エネルギーが 0 以下で、dual energy も正でない (有限) セル、および dual energy が正でも運動エネルギーに
足すと消えるセルは、run を止めずに T/mu = T2_min_fix (0.01 K、冷却ルーチンの下限; 2026-12-23 に 10 K から変更) の内部エネルギーに置き換える。置き換えた回数は coarse step ごとに
`pressure rescue: N cell updates ...` と 1 行出る (0 のときは出ない)。NaN / 無限大は今までどおり止める。

テスト: 上の表の「r に比例、T_wind_ejecta=0」(2 step 目に停止していた) が最後まで走り、coarse step あたり
20–94 回の置き換え。「r に比例、1e4 K」と細工なしの run は置き換え 0 回で、細工なしの run の出力は変更前と
bit 一致 (92 ファイル)。

### pressure fix の集計と dual energy の -P dV (2026-12-23、`godunov_fine.f90`)

- **集計**: 全エネルギーを置き換えたセル更新の数と足した熱エネルギーを coarse step ごとに
  `pressure fix: N cell updates replaced, thermal energy added X erg` と出す (どの `pressure_fix_cond` でも、0 回なら出さない)。
- **最低温度**: safety net の温度を冷却ルーチンの下限 `T2_min_fix` (T/mu = 0.01 K) にそろえた (10 K から変更)。
- **-P dV**: dual energy の変化を `-eold*a` から `eold*(exp(-a)-1)` に変えた (a = (gamma-1) div v dt、eold > 0 のとき)。
  de/dt = -(gamma-1) e div v の 1 step の解で、a の 1 次までは同じ、a > 1 でも符号が変わらない。
  この値が使われるのは pressure fix が置き換えたセルだけ。

テスト (上と同じ再現ケース、14 coarse step の合計):

| ケース | 式 | 最低温度への置き換え | 置き換え全体 |
|---|---|---|---|
| T_wind_ejecta=0 | -eold*a | 372 | 1477 |
| T_wind_ejecta=0 | 1/(1+a) (試しただけ) | 350 | 1476 |
| T_wind_ejecta=0 | exp(-a) | 371 | 1480 |
| T_wind_ejecta=1e4 K | exp(-a) | 0 | 1456 |

細工なしの run は置き換え 0 回で、出力は変更前と bit 一致 (92 ファイル)。

## wind_momentum: セルごとの速度の上限、`f_ewind`、放出質量の温度 (2026-12-28)

### 何が起きていたか (hu_lv15_lsig/hu_lv15_nofb の流し直し、output 37)

最高 1.3e9 K、T > 1e6 K のセルが 28242 個 (level 12-15、nH の中央値 6e-6、質量は合計 4.8 Msun)。修正前の run
(星風は熱で入れていた) は最高 1.4e6 K。時間刻みは 1/18 (t = 24.0-24.2 の fine step が 1129 → 20740 回)。SN only の
output 46 も最高 3.6e8 K。full (放射あり) の output 88 は 4.8e6 K で出ていない。

運動量は体積あたり一様 (距離に比例) に入るので、速度の増分は dp/rho で、球の中の密度が桁違いに低いセルだけが
極端に加速される。球全体が空である必要はない (球の質量が 1 Msun 未満だったパケットは 31251 個中 6 個)。下限は同じ
セルに入る星風の質量だが、運動量は `msp0`、質量は `mp0` でスケールしているので (本番は msp0/mp0 = 6.67)、
速度は (4/3) x 6.67 x v_w (v_w = 2E/p ~ 1e3 km/s) ~ 1e4 km/s まで行き、熱化すると ~1e9 K。

### 速度の上限 (`sn_energy_reservoir.f90` の `deposit_sn_reservoir`、引数 `kick_vmax`)

各セルの運動量密度を (セルの密度 + そのパケットの星風の質量密度) x v_w までに制限する。v_w = 2E/p はパケットごとの
星風速度 (`feedback.f90` で計算; E も p も msp0 倍なので比は実際の星風の速度)。超えた分は捨て、coarse step ごとに
`SN reservoir: wind momentum removed by the velocity cap ... Msun km/s` と出す (0 なら出さない)。

- どのセルも dv <= v_w なので、入る運動エネルギーは sum (1/2) dp dv <= (1/2) p v_w = E。パケットのエネルギーを超えない。
- 「運動エネルギーの合計を E に合わせて全体を一律に縮める」形は採らなかった: 配分が変わらず、エネルギーの大半が
  いちばん薄いセルに入るので高温ガスが残る。
- 上限は deposit の時点の密度で決める (reservoir から出るときではない)。同じセルに複数のパケットが入れば和は v_w を超えうる。

### `f_ewind`、`T_wind_ejecta` の既定、`T_sn_ejecta` (`&FEEDBACK_PARAMS`)

- **`f_ewind`** (既定 1): 星風のエネルギーと運動量に掛ける係数 (パケットの判定に使う累積エネルギーにも掛かる)。
  0 でパケットは出ず、星風の質量と金属は毎 step ホストセルに入る (`f_esn=0` の SN と同じ扱い)。
- **`T_wind_ejecta`** の既定: 指定しないと `f_ewind>0` で 1e4 K、`f_ewind=0` で 10 K。`f_ewind=0` のとき、毎 step
  入る星風の質量がこの温度の熱を持つ (以前は内部エネルギー 0)。明示した値はそのまま使う (0 は熱なし)。
- **`T_sn_ejecta`** (既定 10 K、0 で熱なし): `f_esn=0` のとき毎 step ホストセルに入る CC / Ia の放出質量の温度。
  `f_esn>0` では使わない (質量は SN の熱と一緒に球に入る)。
- T/mu への換算の mu (`mu_ejecta`): 1e4 K 以上は 0.6、未満は 1.22 (中性原子、X = 0.76)。H2 の多いセルまでは見ていない。

これで「no FB」は `f_esn=0`、`f_ewind=0` と書ける (それまでの nofb / SN only は新旧とも星風つきだった)。

### テスト (DICE dw1、levelmax 8、4 ランク、14 coarse step; `claude_scratch/run/cap*`)

変更前 (6f8caa7b の 1 つ前の HEAD の写し) と、今回の変更だけを重ねたビルドの比較。

| ケース | 結果 |
|---|---|
| 既定値 (最終版) | 変更前と 80 ファイル bit 一致、パケット 6243 個、上限にかかった回数 0 |
| 蹴られるセルの 5 個に 1 個を密度 1e-8 倍 (テスト用の細工)、上限なし | 与えた速度の最大 3508 km/s = v_w の 1.333 倍 (球の端の 4/3; このテストの星は msp0/mp0 = 1) |
| 同、上限あり | 最大 2633 km/s = v_w の 1.000 倍。落とした運動量は 14 step で 9.1e3 Msun km/s (入れた量の 0.24%) |
| 細工なしで与えた速度の最大 | 3.2 km/s (v_w の 0.12%) |
| `f_ewind=0.5` | 運動量 0.497 倍、パケットで出る質量 0.99 倍、パケット 5541 個 (古い星が年齢の上限で残りを出す分が多い) |
| `f_ewind=0` | パケット 0 個、完走 |
| `f_esn=0`、`f_ewind=0` (10 K) | 完走。温度 0 の run との熱エネルギーの差 3.9e44 erg |
| 同、両方 1e7 K | 温度 0 との差 8.6e50 erg = 10 K の場合の 2.2e6 倍 (入れた比 (1e7/0.6)/(10/1.22) = 2.0e6) |

未確認: 本番の解像度 (msp0/mp0 = 6.67、空洞のある状態) で高温ガスと時間刻みが直ること。
