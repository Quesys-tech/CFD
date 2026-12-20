# 3次元圧縮性 Euler ソルバー PoC

固定した対称翼の格子と初期状態を共用し、遠方の流向を変えると翼面の圧力分布と揚力が変わることを確認した。Mach 0.3 の全4ケースで定常判定を満たし、粗格子では迎角反転に対する圧力の鏡映対称性と揚力の反対称性を確認した。揚力には格子差が残り、前縁の壁面圧力係数には過大なピークがある。

## 再現

リポジトリのルートで実行する。VTK の書き出しには WriteVTK を使用する。以下の結果は Julia 1.13.4、CPU 4 スレッド、Float64 で計算した。

```sh
julia --project=Euler3D -e 'using Pkg; Pkg.instantiate()'
julia --project=Euler3D --threads=4 Euler3D/run.jl all
julia --project=Euler3D Euler3D/analyze.jl
julia --project=. Euler3D/plot.jl
```

図の生成にはルートプロジェクトの Plots を使用する。必要なら先に `julia --project=. -e 'using Pkg; Pkg.instantiate()'` を実行する。CSV と PNG の出力先は [results](results/) で、環境変数 `EULER3D_OUTPUT` で変更できる。個別実行は以下のとおり。翼ケースの末尾に対流時間の上限を指定できる。既定値は 40。

```sh
julia --project=Euler3D --threads=4 Euler3D/run.jl uniform
julia --project=Euler3D Euler3D/run.jl metrics
julia --project=Euler3D --threads=4 Euler3D/run.jl sod
julia --project=Euler3D --threads=4 Euler3D/run.jl wing coarse 0
julia --project=Euler3D --threads=4 Euler3D/run.jl wing coarse 4
julia --project=Euler3D --threads=4 Euler3D/run.jl wing coarse -4
julia --project=Euler3D --threads=4 Euler3D/run.jl wing fine 4
```

## ParaView で時系列を見る

各ケースの `Euler3D/results/vtk/<ケース名>/flow.pvd` を開いて Apply を押す。たとえば細格子の +4° は [wing_fine_p4/flow.pvd](results/vtk/wing_fine_p4/flow.pvd)。同じフォルダにある翼の `.vts`、一様流・Sod の `.vti` は、zlib 圧縮した追記形式のバイナリ。3次元セルデータとして `Density`、`Momentum`、`TotalEnergyDensity`、`Pressure`、`Velocity`、`Mach` を保存する。翼面 Cp は既存の CSV に出力する。

翼ケースでは同じ座標の翼面メッシュを別ファイル `airfoil.vtu` に保存する。上下面を四角形で構成し、周期端にふたを付けていない。翼面だけが必要なら `julia --project=Euler3D Euler3D/run.jl geometry fine` で出力できる。 [細格子の翼面](results/vtk/airfoil_fine/airfoil.vtu)

開始・終了状態に加え、非粘性翼は対流時間およそ 0.5 ごと、粘性翼は 0.25 ごと、一様流は10ステップごと、Sod は計算時間およそ 0.01 ごとに保存する。PVD の時刻は保存した状態の計算時刻 `t`（翼では `t* = 0.3t`）。図と CSV を含め、既定出力先の `Euler3D/results/` は Git の無視対象。

## 粘性後流

```sh
julia --project=Euler3D --threads=8 Euler3D/run.jl viscous coarse 28 1000 18
```

引数は格子、迎角、弦長 Reynolds 数、対流時間の上限。上記は Mach 0.3、迎角 28°、Re = 1000、96×44×3 セルで、指定迎角の一様流から始める。高迎角を選んで後流の渦放出を観察した。スパンは周期境界で、この実行では初期状態と境界条件がスパン一様。 [低Re数のNACA 0012後流の安定性・遷移](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/0B88D20DB5F9D7EC777AB6B17537FBC7/S0022112022009582a.pdf)

圧縮性 Navier–Stokes の Newton 粘性応力、粘性仕事、Fourier 熱伝導を面流束に加える。動粘度の基準は μ/ρ∞、粘性係数は μ = ρ∞U∞c/Re、Pr = 0.72。翼面は静止・滑りなし・断熱とし、粘性ケースの CL には圧力と粘性応力を両方含める。遠方は特性条件を用い、粘性流束をゼロとする。 [圧縮性Navier–Stokes方程式の流束](https://www.nas.nasa.gov/assets/nas/pdf/staff/Murman_S_AIAA2015_0294.pdf#page=3)

粘性ケースでは距離で重み付けした最小二乗勾配から内部面の左右状態を線形再構成し、Rusanov 流束と組み合わせる。粘性面勾配は左右勾配の平均をセル間の状態差で補正する。時間積分は SSPRK2 で、時間刻みの局所分母に波速項と粘性・熱拡散項を含める。各段で勾配を全セルに前計算し、面更新では隣接セルの勾配も読む。SSPRK2 の合成用にステップ開始時の保存変数を別途保持する。周期箱での正弦せん断波の振幅は、64セル・262ステップで解析的な指数減衰に対し相対差 2.74×10⁻⁵ だった（`julia --project=Euler3D Euler3D/test/viscous_shear.jl`）。

ParaView では [粘性流れの flow.pvd](results/vtk/viscous_coarse_p28_re1000/flow.pvd) と [同じ格子の airfoil.vtu](results/vtk/viscous_coarse_p28_re1000/airfoil.vtu) を開く。中間スパンの断面を `Vorticity` の Z 成分で色分けすると回転方向を見られる。`QCriterion = (‖Ω‖² − ‖S‖²)/2` もセルデータに含めた。

CFL 0.8 で対流時間 18 まで83,371ステップを計算し、73フレームを保存した。負の渦度を持つ正 Q の後流コアは、対流時間 15.75 から 17.25 にかけて、後縁から主流方向へ約 0.27c から 0.85c まで移動した。後半の CL のピークは対流時間 8.75、12.25、15.75 で、最後は CL = 0.6980、残差は 6.58×10⁻²。粗格子での観察値で、周期や荷重を定量評価するには格子依存性の確認が必要。 [渦度アニメーション](results/viscous_wake.gif) · [CL・残差履歴](results/viscous_coarse_p28_re1000_history.csv)

### Re = 10000、fine 格子

```sh
julia --project=Euler3D --threads=8 Euler3D/run.jl viscous fine 28 10000 18
```

Mach 0.3、迎角 28°、144×60×3 セル、CFL 0.8 で、対流時間 18 まで104,894ステップを計算した。73フレームを読み戻し、全出力セルで密度・圧力の正値を確認した。対流時間 14〜18 の CL は 0.8693〜1.5330、最終残差は 0.3462。渦度分布と正 Q の後流コアが時間変動し、今回もスパン方向の渦度分布は一様だった。 [流れ場のVTK時系列](results/vtk/viscous_fine_p28_re10000/flow.pvd) · [翼面VTK](results/vtk/viscous_fine_p28_re10000/airfoil.vtu) · [渦度アニメーション](results/viscous_wake_re10000_fine.gif) · [CL・残差履歴](results/viscous_fine_p28_re10000_history.csv)

## 計算方法

- 保存変数は `(ρ, ρu, ρv, ρw, ρE)`、理想気体の γ は 1.4。セル中心有限体積法で、区分一定再構成、6面の Rusanov 流束、陽的 Euler を全ケースで共用する。各面の波速 λ は左右状態の `|u·n| + a` の最大値。時間刻みは `Δt = CFL × min_cell[V / Σ_face(A λ)]` とし、時刻上限に当たる最後のステップだけ短縮する。
- +x は前縁から後縁、+y は翼上面側、+z はスパン方向。閉じた後縁の NACA 0012 を円形遠方境界（中心 x/c = 0.5、半径 12c）につなぐ O 型格子を、長さ 0.75c、3セルで z に押し出す。z と O 格子の周方向は周期接続。弦長 c、遠方密度 ρ∞、遠方音速 a∞ はいずれも 1。正迎角 α では一様流が +y 側に傾き、速度は `U∞(cos α, sin α, 0)`。全ケースを同じ 0° の一様流から開始し、迎角は遠方条件の速度ベクトルで設定する。 [NASA NACA 0012 Euler ベンチマーク](https://www1.grc.nasa.gov/wp-content/uploads/case_c1.2.pdf)
- 亜音速遠方境界では外向き法線に沿う音響不変量 `J+ = uₙ + 2a/(γ−1)` を内部から、`J− = uₙ − 2a/(γ−1)` を一様流から取る。両者から境界の法線速度と音速を求め、エントロピーと接線速度は流入時に一様流、流出時に内部から取る。この外部状態を Rusanov 流束に渡す。 [NASA の特性遠方境界条件](https://ntrs.nasa.gov/api/citations/20110022658/downloads/20110022658.pdf#page=8)
- 翼面では法線速度を反転した鏡映ゴースト状態を用いる。質量・エネルギー流束はゼロ、運動量流束は `p_wall n`。面圧力は `p_wall = p_cell + ρuₙ(uₙ + λ)` で、`Cp = (p_wall − p∞)/q∞`。流体セルの外向き法線 n を使用し、翼への力は `Σ(p_wall − p∞) n A`。方向 `(−sin α, cos α, 0)` に射影し、`q∞ c b`（`q∞ = ρ∞U∞²/2`、b は周期幅）で割って CL を求める。
- 格子生成時に符号付きセル体積の正値を検査する。密度・圧力の非正値や非有限値はケース名・ステップ・セルの添字を出力して停止する。更新状態に密度 0、負圧、NaN をそれぞれ注入した確認でも停止した。

## 一様流保存と Sod 衝撃波管

CFL は全ケースで 0.8。一様流は周期直交格子 12×9×7 で100ステップ進め、5保存変数の最大偏差と、体積積分した質量・3成分の運動量・全エネルギーの誤差はすべて 0。翼格子の最小セル体積は粗・細でそれぞれ 3.94×10⁻⁵、8.91×10⁻⁶。面積ベクトル和の最大ノルムは 6.21×10⁻¹⁷、3.10×10⁻¹⁷、面積和で正規化した最大値は 4.72×10⁻¹⁷、6.16×10⁻¹⁷。 [一様流 CSV](results/uniform.csv) · [格子指標 CSV](results/mesh_metrics.csv)

Sod は長さ 1 の管の中央で初期状態を分割し、管端はゼロ勾配、横方向は周期境界とした。時刻 0.2 で、厳密リーマン解のセル平均を基準に全セルの体積重み付き密度 L1 を比較した。細分化で誤差は約 30% 減少し、横方向の密度差は 0 だった。 [Sod の厳密解](https://www.clawpack.org/riemann_book/html/Euler.html) · [重ね描き](results/sod_density.png) · [数値結果 CSV](results/sod_summary.csv)

| 管軸セル数 | x・y・z の格子形状 | ステップ | 密度 L1（x / y / z） | x 方向解との差の最大値 |
| ---: | --- | ---: | --- | ---: |
| 100 | 100×3×3 / 3×100×3 / 3×3×100 | 224 | 0.0250865 / 0.0250865 / 0.0250865 | 4.44×10⁻¹⁶ |
| 200 | 200×3×3 / 3×200×3 / 3×3×200 | 460 | 0.0175194 / 0.0175194 / 0.0175194 | 5.55×10⁻¹⁶ |

## 対称翼と解像度依存性

対流時間 `t* = t U∞/c` の間隔およそ 0.25 で履歴を保存した。残差 R は半離散右辺の全セル・全5成分に対する最大絶対値で、各成分を `ρ∞, ρ∞a∞, ρ∞a∞, ρ∞a∞, ρ∞a∞²` で正規化する（時間の基準は `c/a∞ = 1`）。直近4対流時間以上の標本すべてで `R ≤ 5×10⁻⁵`、かつ同じ区間の CL の最大値と最小値の差が `1×10⁻⁴` 以下なら定常と判定する。 [Cp 分布](results/wing_cp.png) · [CL・残差履歴](results/wing_history.png)

| 格子 | 迎角 | ステップ | 最終 t* | 最終 R | CL | 判定窓の最大 R | 判定窓の CL 幅 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 粗 72×26×3 | [0°](results/wing_coarse_p0_history.csv) | 24,710 | 10.25 | 1.42×10⁻⁵ | 2.30×10⁻¹⁵ | 4.96×10⁻⁵ | 4.83×10⁻¹⁵ |
| 粗 72×26×3 | [+4°](results/wing_coarse_p4_history.csv) | 87,563 | 36.25 | 2.99×10⁻⁷ | 0.470780 | 1.82×10⁻⁶ | 9.61×10⁻⁵ |
| 粗 72×26×3 | [−4°](results/wing_coarse_m4_history.csv) | 87,563 | 36.25 | 2.99×10⁻⁷ | −0.470780 | 1.82×10⁻⁶ | 9.61×10⁻⁵ |
| 細 144×52×3 | [+4°](results/wing_fine_p4_history.csv) | 189,952 | 34.00 | 1.64×10⁻⁶ | 0.452653 | 5.03×10⁻⁶ | 7.90×10⁻⁵ |

全4ケースが定常判定を満たし、スパン内の翼面 Cp 差は 0。粗格子の 0° で上下 Cp の最大差は 7.44×10⁻¹⁵。+4° 上面と −4° 下面の最大差は 5.00×10⁻¹⁵、+4° 下面と −4° 上面は 7.11×10⁻¹⁵。±4° の CL の和の絶対値は 3.83×10⁻¹⁵。 [対称性・格子差 CSV](results/wing_comparison.csv)

+4° の CL は細格子で 0.01813（3.85%）低下した。小迎角での薄翼理論の傾斜 2π/rad から求めた目安は CL = 0.43865 で、細格子値はこれより 3.19% 高い。2格子の比較では定量精度に限界が残る。+4° の前縁付近では翼面 Cp の最大値が粗格子で約 3.16、細格子で約 2.12。粗格子 0° の前縁に最も近い面では翼面 Cp が 3.12、隣接セルの静圧から求めた Cp が 0.61 で、鏡映 Rusanov 壁流束の補正項が差を生む。Mach 0.3 の等エントロピーよどみ点の目安は Cp ≈ 1.023 で、前縁には局所的な過大評価が残る。 [粗 0° Cp](results/wing_coarse_p0_cp.csv) · [粗 +4° Cp](results/wing_coarse_p4_cp.csv) · [細 +4° Cp](results/wing_fine_p4_cp.csv) · [薄翼理論](https://ocw.mit.edu/courses/16-100-aerodynamics-fall-2005/ff4a132896f0cf896b9f82929a55a40a_16100lectre16_cg.pdf) · [等エントロピー式](https://www.grc.nasa.gov/WWW/K-12/airplane/isentrop.html)

### 1セル更新とシェーダ移植

| 種類 | 必要な参照または処理 |
| --- | --- |
| 旧状態の参照 | 自セルと面を共有する最大6セル（i±1、j±1、k±1）。対角・2セル先の参照は不要。周期端は折り返し、物理境界の外部状態は自セルと境界データから局所的に構成する。 |
| 状態バッファ | 各セル5保存変数の旧・新2バッファ。Julia 版では新バッファを右辺の一時置き場にし、時間刻み決定後に新状態で上書きして交換する。圧力・音速・速度のキャッシュは各セルの保存変数から局所計算できる。 |
| 格子・境界データ | セル体積、各面の面積と外向き単位法線、隣接番号または境界種別を前計算する。遠方状態はケース全体で共有する。 |
| 大域演算 | 毎ステップに CFL 用局所時間尺度の最小値を集約する。診断の標本時刻では残差最大値の集約と翼面圧力の力積分を行い、履歴から定常を判定する。一様流では初期・最終時刻の体積積分と偏差最大値も集約する。 |
