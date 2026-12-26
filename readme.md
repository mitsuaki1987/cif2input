# cif2input

CIF ファイル (など pymatgen が読める結晶構造) から、Quantum ESPRESSO (QE) と SCTK による
一連の計算 (構造緩和 → SCF → フォノン/電子格子 → 状態密度・バンド → 超伝導密度汎関数理論)
の入力ファイルとバッチジョブスクリプトをまとめて作るスクリプト群。

## 必要なもの

- Python 3
- [pymatgen](https://pymatgen.org/), [seekpath](https://github.com/giovannipizzi/seekpath), numpy
- 擬ポテンシャル: `~/espresso/pseudo/` (pw.x の既定の探索先) に、使うライブラリのファイルを置く。
  入力ファイルには擬ポテンシャルのファイル名だけを書く。

## 使い方

計算用のディレクトリに CIF を置き、そのディレクトリで実行する。
**ファイルはカレントディレクトリに書き出され、同名ファイルは上書きされる。**

```
python3 ~/program/cif2input/cif2input.py CIF [pseudo_kind] [host] [rel] [uc] [dk_path] [dq_grid]
```

引数は位置で指定する (途中を省略して後ろだけを指定することはできない)。

| 引数 | 既定値 | 意味 |
|---|---|---|
| `CIF` | (必須) | 結晶構造ファイル |
| `pseudo_kind` | `sssp` | 擬ポテンシャルのライブラリ: `sssp`, `sssp_us`, `ssspsol`, `sg15`, `pslibrary` |
| `host` | `wisteria` | ジョブスクリプトを作る計算機: `wisteria`, `ohtaka`, `kugui`, `imr` |
| `rel` | `0` | `0`: スカラー相対論 (非相対論)、`1`: スピン軌道相互作用あり (`sg15`, `pslibrary` のみ) |
| `uc` | `1` | `1`: seekpath で基本単位胞に変換する、`0`: CIF のセルをそのまま使う |
| `dk_path` | `0.1` | バンド計算の k 点経路の刻み (逆格子空間での長さ) |
| `dq_grid` | `0.0465` | 粗い k/q グリッドの刻み。小さいほどグリッドが細かくなる |

例 (MgB2、すべて既定値):

```
cd ~/work/MgB2
python3 ~/program/cif2input/cif2input.py 1000026.cif
```

## 内部で決めていること

- **セル**: `uc=1` なら seekpath の基本単位胞。分率座標で 1/6 の倍数に近い値はそこに丸める。
- **カットオフ**: 含まれる元素について、擬ポテンシャルの辞書 (`sssp.py` など) にある
  `ecutwfc`/`ecutrho` の最大値をとる。
- **k/q グリッド**: 粗いグリッド `nq_i = round(c / |a_i| / dq_grid)`
  (`c = (|a_1||a_2||a_3|/V)^(1/3)`)。これを基準に、2 倍 (中くらい) と 4 倍 (細かい) のグリッドを使う。
- **バンド経路**: seekpath の標準の経路。
- **バンド数**: `nbnd0` = 辞書の `band_dict` の和 (占有バンド程度)。
  `nbnd` = 価電子数の和 + 20×原子数 (スピン軌道ありなら 2 倍)。高エネルギー側まで必要な計算に使う。
- **ジョブの規模**: 波動関数のメモリを見積もり (経験的な係数 50 を掛ける)、ノード数を決める。
  プール並列の数は既約 k 点数とコア数から決める。

## 生成されるファイル

### pw.x の入力

| ファイル | calculation | k 点 (MgB2 の場合) | 用途 |
|---|---|---|---|
| `rx.in` | vc-relax | 2× グリッド (14 14 12) | 構造緩和 |
| `scf.in` | scf | 2× グリッド | 電荷密度 |
| `nscf_p.in` | nscf | 2× グリッド | フォノン計算の前準備 |
| `nscf_pd.in` | nscf | 4× グリッド (28 28 24) | 電子格子 (細かい k) の前準備 |
| `nscf_pc.in` | nscf | 粗いグリッド (7 7 6) | 電子格子行列の前準備 |
| `nscf.in` | nscf | 4× グリッド | DOS・射影 DOS・フェルミ面 |
| `band.in` | bands | 経路 | バンド構造 |
| `nscf_w.in` | bands | 粗いグリッドの全点 | Wannier 化 |
| `nscf_r.in` | nscf | 粗いグリッド | RESPACK |
| `twin.in` | bands | 粗いグリッドの全点 ×2 | SCTK のクーロン行列 (kel) |

### その他の入力

- ph.x: `ph.in` (フォノン), `elph.in` (電子格子), `epmat.in` (電子格子行列), `phdos.in`, `q2r.in`
- SCTK: `sctk.in` (`calculation` はジョブスクリプトの中で sed で書き換える)
- 後処理: `bands.in`, `plotband.in`, `proj.in`, `dos.in`, `pp.in`, `pw2wan.in`
- その他: `band.gp` (gnuplot), `wannier.win`, `respack.in`, `disp.in`, `dcore.ini`, `openmx.dat`,
  `new.xsf` (使ったセルの構造; VESTA や XCrySDen で確認できる)

### ジョブスクリプト (wisteria の場合は `*_w.sh`)

おおむね以下の順に投入する。各スクリプトは前のスクリプトの結果 (`pwscf.save` など) を使う。

| スクリプト | 内容 | 完了の印 |
|---|---|---|
| `rx_w.sh` | 構造緩和 (緩和後の構造を `rx.in` に戻す手順がコメントで入っている) | |
| `scf_w.sh` | SCF | |
| `ph_w.sh` | `nscf_p` → q 点ごとに ph.x (`matdyn${i}` がある q は飛ばすので再投入できる) | `PH_DONE` |
| `elph_w.sh` | `nscf_pd` → q 点ごとに電子格子 | `ELPH_DONE` |
| `proj_w.sh` | `nscf` → `fermi_velocity.x` → `projwfc.x` → 射影 DOS・射影フェルミ面 | |
| `epmat_w.sh` | `nscf_pc` → q 点ごとに電子格子行列 (`vfermi.out` などからバンド範囲を読む) | `EPMAT_DONE` |
| `band_w.sh` | バンド → `bands.x` → 射影バンド | |
| `kel_w.sh` | `twin` → q 点ごとに SCTK の kel (`pwscf.vel${i}` を出力する) | `KEL_DONE` |
| `scdft0_w.sh` | SCTK: `lambda_mu_k` → `scdft` → `deltaf` | |
| `scdft_w.sh` | SCTK: `scdft_tc` (転移温度) | |

wisteria (Odyssey) 用スクリプトの特徴:

- ノード数が 72 以下なら `short-o` (最大 8 時間)、それより大きければ `regular-o`。
- `#PJM -g gm21`、`-x PJM_FEFS_CACHE_MODE=3`、標準出力は `mpiexec -of` でファイルに出す。
- 実行ファイルは `~/bin/pw.x` など **`~/bin/` にあるもの** を使う。
- 各計算の後で波動関数 (`pwscf.wfc*`, `wfc*.dat`) などを消す。

## MgB2 (1000026.cif) での実行例

```
 Bravais lattice :  hP
 Space group :  P6/mmm
 Coarse grid :  7 7 6
 Number of Bands with high-energy :  68
 Number of Bands :  12
 Number of irreducible k :  32 168 1040
 Estimated memory for WFC (GB) :  103.9
 Required node : 3.25
```

この場合、ジョブスクリプトは `short-o`, 3 ノード, 144 プロセスになる。

## 既知の問題・注意 (2026-12-27 時点)

- wisteria: Odyssey のグループの制限で、ジョブ 1 本あたりの最大ノード数は 256。
  `write_sh.py` は 2304 ノードまでスクリプトを作るので、256 を超えたら手で直す必要がある。
- wisteria の `~/bin/pw.x`, `~/bin/ph.x` はシンボリックリンクではなく、2024-12 にコピーされた実ファイル。
  `~/bin/sctk.x` は無い (`kel_w.sh`, `scdft*_w.sh` はそのままでは動かない)。バイナリは差し替える予定。
- ジョブスクリプトは実行情報 (ジョブ ID、使ったバイナリ、QE の git コミット) を記録していない。
  → `~/work/CLAUDE.md` の方針に沿って追加予定。

### 修正履歴

- 2026-12-27: 引数なしで表示される Usage の既定値を実際の値に合わせた。
  不正な `uc` を指定したときのエラーメッセージを修正した。
  wisteria で 72 ノードを超えるときのリソースグループ名を `regular` から `regular-o` に直した。
