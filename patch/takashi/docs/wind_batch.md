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
