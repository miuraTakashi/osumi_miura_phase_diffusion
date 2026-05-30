# 離散位相拡散モデルの波長選択メモ

> 図は `fig/`、Python ソースは `src/`（1D と 2D の比較図は `src/phase_diffusion_compare_1d2d.py`、巻き数の時間発展は `src/plot_winding_vs_time.py`、2D の支配スケールの時間発展は `src/plot_dominant_scale_2d_vs_time.py`）。PDF 出力は `python3 src/export_notes_pdf.py`（math フェンスと HTML 画像を Pandoc 用に変換してから XeLaTeX で組版）。

## モデルの導出（現象論）

各格子点の **配向角** $\phi_i$（または複素表示 $z_i=e^{i\phi_i}$）が、近傍との **二倍角差** $(2\phi_j)-(2\phi_i)$ に比例するトルクで整列する。

- **仮説**: 位相のみの自由度；相互作用は $\sin(2\phi_j-2\phi_i)$ 型（向きの二重周期性）。
- **近似**: 連続極限・線形安定性は本メモ後半；ここでは離散位相拡散として記述。
- 詳細な導出・波長選択・1D/2D 比較は **以下各節**（特に「支配方程式」以降）を参照。

## 支配方程式

### 角度表示と複素数表示のまとめ

このメモで扱う1次元の離散位相拡散モデルは、各サイトの矢印角度を $\phi_i$ と書き、相互作用は**常に二倍角の差** $(2\phi_j)-(2\phi_i)$ を通じて入る（時間微分は等価に $2\phi_i$ についても書けるが、ここでは $\phi_i$ に対する形を主に示す）。

```math
\frac{d\phi_i}{dt}
=
A\sum_j
\sin\left((2\phi_j)-(2\phi_i)\right)
```

である。最近接1次元リングでは

```math
\frac{d\phi_i}{dt}
=
A\left[
\sin\left((2\phi_{i+1})-(2\phi_i)\right)
+
\sin\left((2\phi_{i-1})-(2\phi_i)\right)
\right].
```

### $\sin$ 項の直感的な意味

この式の

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
```

は、隣のサイト $j$ との角度差に応じて、サイト $i$ の角度を回転させる復元トルクを表している。直感的には、隣同士の配向をそろえようとする力である。

角度差が小さいときは

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
\simeq
(2\phi_j)-(2\phi_i)
```

なので、普通のばねのように、ずれが大きいほど強く戻そうとする。つまり

```text
少しずれている -> ずれに比例して戻そうとする
```

という働きをする。

このモデルはネマティック配向を扱う。棒の向きには向きがなく、

```math
\phi \equiv \phi + \pi
```

と同一視する（「polar と nematic の違い」の節）。したがって隣接差を $\phi_j-\phi_i$ のまま結合に使うと、同じ配向なのに大きなずれとみなされてしまう。例えば $\phi_i\simeq 0$ と $\phi_j\simeq \pi$ では矢印は逆向きだがネマティックには同じ向きである。ところが生の差は $\phi_j-\phi_i\simeq \pi$ と大きい。支配方程式は代わりに

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
```

を使う。二倍角差は $(2\phi_j)-(2\phi_i)\simeq 2\pi$ なので $\sin$ は $0$ となり、$\pi$ の同定（$\phi\equiv\phi+\pi$）と $2\pi$ 周期性の両方を自然に扱える。

<img src="fig/angle_periodicity_cut.png" alt="ネマティック結合の説明図。(a) $\phi_j\simeq\phi_i+\pi$ で矢印は逆向きだが $e^{i(2\phi)}$ は同じ。(b) $\phi_j-\phi_i=\pi$ で生の差は大きいが $\sin(2(\phi_j-\phi_i))=0$。`src/plot_angle_periodicity_cut.py` で再生成。" width="75%" />

したがって一言で言えば、

```text
sin(二倍角差 (2φ_j)-(2φ_i))
=
角度の周期性と phi ≡ phi + pi の同一視を保ちながら、
隣同士の配向をそろえる復元トルク
```

である。

この復元トルクは、エネルギー

```math
E
=
-\frac{A}{2}
\sum_{\langle i,j\rangle}
\cos\left((2\phi_i)-(2\phi_j)\right)
```

を下げる方向の運動としても理解できる。各結合項 $\cos\left((2\phi_i)-(2\phi_j)\right)$ は、二倍角差が $0 \mod 2\pi$ のときに最大になる。これは矢印が同じ向きの $\phi_i=\phi_j$ だけでなく、反平行な $\phi_j=\phi_i+\pi$ も含む。反平行な場合も二倍角差は $2\pi$ ずれているだけなので、ネマティックには同じ配向として安定になる。

### 複素数表示での支配方程式

$\phi_i$ を単位複素数

```math
p_i
=
e^{i\phi_i}
=
a_i+i b_i,
\quad
|p_i|=1
```

で表すと、同じ方程式は

```math
\frac{dp_i}{dt}
=
iA p_i
\sum_j
\operatorname{Im}
\left(
p_j^2\bar{p}_i^2
\right)
```

と書ける。ここで $\operatorname{Im}[\cdot]$ は複素数の虚部を取り出す記号であり、$\bar{p}_i$ は $p_i$ の複素共役である。成分表示では

```math
\frac{da_i}{dt}
=
-A b_i
\sum_j
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j),
```

```math
\frac{db_i}{dt}
=
A a_i
\sum_j
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j).
```

この成分表示は、初期条件で $a_i^2+b_i^2=1$ なら連続時間ではその制約を保存する。

## 複素数で角度を表すミニチュートリアル

### 複素数と単位円

複素数

```math
z = x + iy
```

は、複素平面上の点 $(x, y)$ と見なせる。原点からその点までの長さを $r$、角度を $\phi$ とすると

```math
x = r\cos\phi,
\quad
y = r\sin\phi
```

なので

```math
z = r(\cos\phi + i\sin\phi)
```

と書ける。オイラーの公式

```math
e^{i\phi} = \cos\phi + i\sin\phi
```

を使うと

```math
z = r e^{i\phi}
```

となる。つまり複素数は

```text
r      : 大きさ
phi    : 角度
```

を同時に持つ数である。

<img src="fig/complex_plane_z.png" alt="複素平面と $z=re^{i\phi}$ の例（$r=0.72$, $\phi=\pi/4$）。実軸・虚軸、原点から $z$ へのベクトル、偏角 $\phi$、単位円を示す。" width="75%" />


角度だけを表したいときは、大きさを1にして

```math
z = e^{i\phi}
```

を使う。これは単位円上の点である。

```text
phi = 0      -> e^{i phi} = 1
phi = pi/2   -> e^{i phi} = i
phi = pi     -> e^{i phi} = -1
phi = 3pi/2  -> e^{i phi} = -i
phi = 2pi    -> e^{i phi} = 1
```

したがって $\phi = 0$ と $\phi = 2\pi$ は同じ複素数になる。これにより、位相の $2\pi$ 周期性を自然に扱える。

### polar と nematic の違い

向きのあるベクトル的な角度では

```math
z = e^{i\phi}
```

を使う。この場合、$\phi$ と $\phi + 2\pi$ は同じだが、$\phi$ と $\phi + \pi$ は反対向きなので異なる。

一方、ネマティックでは director に向きがないため

```math
\phi \equiv \phi + \pi
```

である。これを複素数で表すには

```math
z = e^{i(2\phi)}
```

を使う。実際に

```math
e^{i(2(\phi+\pi))}
= e^{i(2\phi)+2i\pi}
= e^{i(2\phi)}
```

なので、$\phi$ と $\phi + \pi$ が同じ値になる。

```text
polar vector      : z = exp(i phi)
nematic director  : z = exp(i (2 phi))
```

今回のモデルは $\sin\bigl((2\phi_j)-(2\phi_i)\bigr)$ を使っているので、$\phi$ と $\phi + \pi$ を同じ配向として扱うネマティック的なモデルである。

### 掛け算は角度の足し算

複素指数では

```math
e^{i\alpha}e^{i\beta}
= e^{i(\alpha+\beta)}
```

が成り立つ。つまり複素数の掛け算は角度の足し算に対応する。

<img src="fig/complex_multiply_angles.png" alt="単位円上の $e^{i\alpha}$, $e^{i\beta}$, および積 $e^{i(\alpha+\beta)}$（$\alpha=2\pi/5$, $\beta=\pi/4$）。弧は各偏角を表す。" width="75%" />


角度 $\phi$ の向きを $\alpha$ だけ回転させたいときは

```math
e^{i\phi} \times e^{i\alpha}
= e^{i(\phi+\alpha)}
```

とすればよい。

### 複素共役は角度の符号反転

複素数

```math
p_i = a_i + i b_i
```

の複素共役は

```math
\bar{p}_i
=
\overline{p_i}
=
a_i - i b_i
```

である。ここで $\bar{p}_i$ は、添字 $i$ を持つ変数 $p_i$ の複素共役を表す。

複素共役を取ると

```math
\overline{e^{i\phi}}
= e^{-i\phi}
```

となる。

<img src="fig/complex_conjugate_reflect.png" alt="$e^{i\phi}$ とその複素共役 $e^{-i\phi}$ は実軸に関して鏡対称（偏角の符号反転）。" width="75%" />


したがって2つの角度差は

```math
e^{i\phi_j}
\overline{e^{i\phi_i}}
= e^{\frac{i}{2}\left((2\phi_j)-(2\phi_i)\right)}
```

として取り出せる。

ネマティックの場合は

```math
e^{i(2\phi_j)}
\overline{e^{i(2\phi_i)}}
= e^{i\left((2\phi_j)-(2\phi_i)\right)}
```

である。

今回の相互作用

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
```

は

```math
e^{i\left((2\phi_j)-(2\phi_i)\right)}
```

の虚部である。

```math
\operatorname{Im}
\left[
e^{i\left((2\phi_j)-(2\phi_i)\right)}
\right]
=
\sin\left((2\phi_j)-(2\phi_i)\right)
```

この意味で、$\sin\bigl((2\phi_j)-(2\phi_i)\bigr)$ 型の相互作用は複素数表示と相性がよい。

### 位相場のフーリエ変換

位相場 $\phi(x)$ は $2\pi$ 周期なので、$\phi$ そのものをフーリエ変換すると、$0$ と $2\pi$ の境界で人工的なジャンプが入ることがある。

そのため、位相場の周波数成分を見るときは

```math
z(x) = e^{i\phi(x)}
```

またはネマティックなら

```math
z(x) = e^{i(2\phi(x))}
```

を作り、この複素数値の場をフーリエ変換する。

連続系なら

```math
Z(k) = \int z(x)e^{-ikx}\,dx
```

離散系なら

```math
Z_m =
\sum_{n=0}^{N-1}
z_n
\exp\left(-\frac{2\pi i mn}{N}\right)
```

である。$z_n$ が複素数でも、定義は通常のフーリエ変換と同じである。

$z_n = a_n + i b_n$ と書けば

```math
\mathcal{F}[z_n]
=
\mathcal{F}[a_n]
+ i\mathcal{F}[b_n]
```

であり、実部と虚部をそれぞれフーリエ変換して組み合わせているだけである。

パワースペクトルは

```math
P_m = |Z_m|^2
```

で見る。これは

```math
|Z_m|^2
=
\operatorname{Re}(Z_m)^2
+
\operatorname{Im}(Z_m)^2
```

である。

Pythonでは、ネマティック場なら例えば

```python
z = np.exp(2j * phi)
Z = np.fft.fft(z)
power = np.abs(Z) ** 2
```

と書ける。2次元なら

```python
z = np.exp(2j * phi)
Z = np.fft.fft2(z)
power = np.abs(Z) ** 2
```

である。

## モデル

### 角度表示の支配方程式

考えている1次元の離散システムは

```math
\frac{d\phi_i}{dt}
= A \sum_j \sin\left((2\phi_j)-(2\phi_i)\right)
```

であり、最近接1次元リングでは

```math
\frac{d\phi_i}{dt}
= A\left[
\sin\left((2\phi_{i+1})-(2\phi_i)\right)
+ \sin\left((2\phi_{i-1})-(2\phi_i)\right)
\right].
```

ここで $i$ は格子点の番号である。このメモでは角度を $\phi_i$ と書く。

### 角度方程式の複素数表示

角度そのものを単位複素数

```math
p_i
:= e^{i\phi_i}
= a_i + i b_i,
\quad
a_i^2+b_i^2=1
```

で表す。ここで $p_i$ は $\phi_i$ によって決まるので、$\phi_i$ が時間変化すると $p_i$ も時間変化する。つまり

```math
p_i(t)
=
e^{i\phi_i(t)}
```

である。これを時間で微分すると、指数関数の微分と連鎖律から

```math
\frac{dp_i}{dt}
=
\frac{d}{dt}
e^{i\phi_i(t)}
=
e^{i\phi_i(t)}
\frac{d}{dt}
\left(\frac{i}{2}\bigl(2\phi_i(t)\bigr)\right)
```

となる。したがって

```math
\frac{dp_i}{dt}
= \frac{i}{2}\frac{d(2\phi_i)}{dt}p_i
```

である。ここで $\bar{p}_i$ は $p_i$ の複素共役であり、$p_i=a_i+i b_i$ なら $\bar{p}_i=a_i-i b_i$ である。角度差は

```math
p_j\bar{p}_i
= e^{\frac{i}{2}\left((2\phi_j)-(2\phi_i)\right)}
```

なので、今回の相互作用は

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
=
\operatorname{Im}\left[
p_j^2\bar{p}_i^2
\right].
```

ここで虚部が出てくることには幾何学的な意味がある。複素数

```math
p_j^2\bar{p}_i^2
=
e^{i\left((2\phi_j)-(2\phi_i)\right)}
=
\cos\left((2\phi_j)-(2\phi_i)\right)
+
i\sin\left((2\phi_j)-(2\phi_i)\right)
```

は、サイト $i$ を基準に見たときのサイト $j$ の**相対的な二倍角**を表している。実部
$\cos((2\phi_j)-(2\phi_i))$ は「どれだけ向きがそろっているか」を表す量で、回転方向の符号は失っている。一方、虚部
$\sin((2\phi_j)-(2\phi_i))$ は「反時計回りに回すべきか、時計回りに回すべきか」という**接線方向のずれ**を持っている。単位円上では角度を変える運動は半径方向ではなく接線方向なので、角度の時間変化を決めるのは虚部の方である。

小さい角度差 $\theta=(2\phi_j)-(2\phi_i)$ なら

```math
e^{i\theta}\simeq 1+i\theta
```

なので、虚部は

```math
\operatorname{Im}(e^{i\theta})\simeq \theta
```

となる。つまり虚部は、小さいずれに対しては**角度差そのもの**になり、位相拡散の「差に比例して戻す」という性質をそのまま表している。

したがって角度方程式

```math
\frac{d\phi_i}{dt}
= A\sum_j \sin\left((2\phi_j)-(2\phi_i)\right)
```

は、複素数表示では

```math
\frac{dp_i}{dt}
=
iA p_i
\sum_j
\operatorname{Im}\left[
p_j^2\bar{p}_i^2
\right]
```

と書ける。虚部を使わずに代数的に書くと

```math
\frac{dp_i}{dt}
=
\frac{A}{2}p_i
\sum_j
\left(
p_j^2\bar{p}_i^2
-
\bar{p}_j^2p_i^2
\right).
```

この変形では、任意の複素数 $z$ に対する恒等式

```math
\operatorname{Im}(z)
=
\frac{z-\bar{z}}{2i}
```

を使っている。ここで

```math
z
=
p_j^2\bar{p}_i^2
```

と置くと、その複素共役は

```math
\bar{z}
=
\overline{p_j^2\bar{p}_i^2}
=
\bar{p}_j^2p_i^2
```

である。したがって

```math
\operatorname{Im}
\left(
p_j^2\bar{p}_i^2
\right)
=
\frac{
p_j^2\bar{p}_i^2
-
\bar{p}_j^2p_i^2
}{2i}.
```

これを

```math
\frac{dp_i}{dt}
=
iA p_i
\sum_j
\operatorname{Im}
\left(
p_j^2\bar{p}_i^2
\right)
```

に代入すると

```math
\frac{dp_i}{dt}
=
iA p_i
\sum_j
\frac{
p_j^2\bar{p}_i^2
-
\bar{p}_j^2p_i^2
}{2i}
```

となる。前にある $i$ と分母の $i$ が打ち消し合うので、

```math
\frac{dp_i}{dt}
=
\frac{A}{2}p_i
\sum_j
\left(
p_j^2\bar{p}_i^2
-
\bar{p}_j^2p_i^2
\right)
```

が得られる。つまり、これは新しい近似ではなく、虚部を使う書き方を複素共役だけで書き直した同じ方程式である。

ここで使っているのは $p_i=e^{i\phi_i}$ であり、ネマティックな二倍角そのものを複素数にしたい場合は

```math
q_i
:= e^{i(2\phi_i)}
= p_i^2
```

と置けばよい。このとき

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
=
\operatorname{Im}\left(q_j\bar{q}_i\right)
```

であり、$q_i$ の時間発展は

```math
\frac{dq_i}{dt}
=
2iA q_i
\sum_j
\operatorname{Im}\left(q_j\bar{q}_i\right).
```

$p_i$ 表示は元の角度 $\phi_i$ を保持し、$q_i$ 表示は $\phi_i$ と $\phi_i+\pi$ を同一視する。本メモでは **$q_i$（または $q(\mathbf{x})$）はネマティック秩序変数**、**$W$ は 1 次元リングの二倍角巻き数（整数）** と区別する。

### 成分表示

$p_i=a_i+i b_i$ と書くと

```math
a_i=\cos\phi_i,
\quad
b_i=\sin\phi_i.
```

また

```math
\cos\left(\frac{(2\phi_j)-(2\phi_i)}{2}\right)
=
a_i a_j+b_i b_j,
```

```math
\sin\left(\frac{(2\phi_j)-(2\phi_i)}{2}\right)
=
a_i b_j-b_i a_j.
```

したがって

```math
\sin\left((2\phi_j)-(2\phi_i)\right)
=
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j).
```

角速度を

```math
\Omega_i
:=
A\sum_j
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j)
```

と書けば、成分の時間発展は

```math
\frac{da_i}{dt}
=
-b_i\Omega_i,
\quad
\frac{db_i}{dt}
=
a_i\Omega_i.
```

つまり明示的には

```math
\frac{da_i}{dt}
=
-A b_i
\sum_j
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j),
```

```math
\frac{db_i}{dt}
=
A a_i
\sum_j
2(a_i b_j-b_i a_j)(a_i a_j+b_i b_j).
```

この形は各点で単位円制約を保存する。実際、

```math
\frac{d}{dt}(a_i^2+b_i^2)
=
2a_i\frac{da_i}{dt}+2b_i\frac{db_i}{dt}
```

に上の式を代入すると

```math
\frac{d}{dt}(a_i^2+b_i^2)
=
2a_i(-b_i\Omega_i)
+
2b_i(a_i\Omega_i)
=0.
```

したがって初期条件で $a_i^2+b_i^2=1$ なら、連続時間の方程式では常に $|p_i|=1$ が保たれる。ただし数値計算では丸め誤差で少しずれることがあるので、必要なら各ステップ後に

```math
p_i \leftarrow \frac{p_i}{|p_i|}
```

と正規化する。

### 二倍角相互作用としての見方

ここで重要なのは、相互作用が単純な角度差 $\phi_j - \phi_i$ ではなく、二倍角の差

```math
(2\phi_j)-(2\phi_i)
```

に作用している点である。そのため、この支配方程式では $\phi$ と $\phi + \pi$ が同じ配向として扱われる。つまり、向き付きベクトルというより、ネマティックな配向場の位相拡散として見るのが自然である。

## 一様ねじれ状態

### 周期境界での静止解

周期境界条件の1次元リングでは、一様ねじれ状態

```math
\phi_i = \phi_0 + \delta i
```

を考えることができる。この状態では右隣との差が $\delta$、左隣との差が $-\delta$ なので

```math
\sin\bigl((2\phi_{i+1})-(2\phi_i)\bigr)+\sin\bigl((2\phi_{i-1})-(2\phi_i)\bigr)=0
```

（一様ねじれでは隣接二倍角差が一定で $(2\phi_{i+1})-(2\phi_i)=2\delta$、$(2\phi_{i-1})-(2\phi_i)=-2\delta$ となるので、従来の $\sin(2\delta)+\sin(-2\delta)=0$ と同じである。）

<img src="fig/periodic_uniform_twist_stationary.png" alt="一様ねじれ $\phi_i=\phi_0+\delta i$ の例（$N=40$, $m=2$, $\delta=2\pi m/N$）。左: 各サイトの $\phi_i$（$(-\pi,\pi]$ に折り返し表示）。右: $e^{i\phi_i}$ が単位円上を等間隔に回る様子。" width="75%" />

リングを一周したときに $\phi$ が $m$ 回転するなら

```math
\delta = \frac{2\pi m}{N},
```

1回転あたりのサイト数は

```math
\lambda_\phi = \frac{N}{|m|}.
```

ただし、このモデルでは二倍角 $2\phi$ の巻き数を見る方が自然である。その巻き数を $W$ とすると

```math
W = 2m
```

であり、$\phi$ の矢印が1回転する波長は

```math
\lambda_\phi = \frac{2N}{|W|}.
```

そのため、二倍角 $2\phi$ がリング一周で1回転する状態は、矢印 $\phi$ では半回転に対応し、$\lambda_\phi = 2N$ のような見かけの長い波長として現れる。

## 線形安定性

### 摂動の導入と安定条件

一様ねじれ状態に小さい摂動を加える。ここで $\eta_i(t)$ はサイト $i$ における小さな摂動であり、時間とともに変化する量である。

```math
\phi_i(t)
=
\phi_0
+
\delta i
+
\eta_i(t).
```

一様ねじれの基準状態では各結合の二倍角差は一定であり、$\delta_{2\phi}:=(2\phi_{i+1})-(2\phi_i)=2\delta$ と書ける。

#### 元の方程式への代入と1次展開

最近接リングの支配方程式

```math
\frac{d\phi_i}{dt}
=
A\left[
\sin\left((2\phi_{i+1})-(2\phi_i)\right)
+
\sin\left((2\phi_{i-1})-(2\phi_i)\right)
\right]
```

に $\phi_i(t)=\phi_0+\delta i+\eta_i(t)$ を代入する。隣接サイトでは

```math
(2\phi_{i+1})-(2\phi_i)
=
2\delta
+
2\bigl(\eta_{i+1}(t)-\eta_i(t)\bigr),
\qquad
(2\phi_{i-1})-(2\phi_i)
=
-2\delta
+
2\bigl(\eta_{i-1}(t)-\eta_i(t)\bigr).
```

$\eta$ が小さいとき $\sin(a+\varepsilon)\simeq\sin(a)+\varepsilon\cos(a)$ を使うと

```math
\sin\left(2\delta+2(\eta_{i+1}-\eta_i)\right)
\simeq
\sin(2\delta)
+
2\cos(2\delta)\bigl(\eta_{i+1}-\eta_i\bigr),
```

```math
\sin\left(-2\delta+2(\eta_{i-1}-\eta_i)\right)
\simeq
\sin(-2\delta)
+
2\cos(2\delta)\bigl(\eta_{i-1}-\eta_i\bigr)
=
-\sin(2\delta)
+
2\cos(2\delta)\bigl(\eta_{i-1}-\eta_i\bigr).
```

ここで $\cos(-2\delta)=\cos(2\delta)$、$\sin(-2\delta)=-\sin(2\delta)$ を用いた。2本を足すと、一様ねじれ背景の項は

```math
\sin(2\delta)+\sin(-2\delta)=0
```

で打ち消される（静止解 $\phi_i=\phi_0+\delta i$ では右辺が $0$ になることと同じ）。残るのは $\eta$ の1次項だけである:

```math
\frac{d\phi_i}{dt}
\simeq
2A\cos(2\delta)
\left[
\bigl(\eta_{i+1}-\eta_i\bigr)
+
\bigl(\eta_{i-1}-\eta_i\bigr)
\right]
=
2A\cos(2\delta)
\left(
\eta_{i+1}+\eta_{i-1}-2\eta_i
\right).
```

左辺は $\phi_i=\phi_0+\delta i+\eta_i(t)$ より $\dfrac{d\phi_i}{dt}=\dfrac{d\eta_i}{dt}$（背景 $\phi_0+\delta i$ は時間に依存しない）なので、

```math
\frac{d\eta_i}{dt}
\simeq
2A\cos(\delta_{2\phi})
\left(
\eta_{i+1}(t)
+
\eta_{i-1}(t)
-
2\eta_i(t)
\right).
```

（$\delta_{2\phi}=2\delta$ なので $\cos(\delta_{2\phi})=\cos(2\delta)$。$\eta^2$ 以上は省略した。）

括弧内は離散ラプラシアンである。したがって、摂動が普通の拡散として減衰する条件は

```math
2A\cos(\delta_{2\phi}) > 0.
```

$A > 0$ なら安定条件は

```math
\cos(\delta_{2\phi}) > 0.
```

$\phi$ が1回転する波長を $\lambda_\phi$ とすると $\delta = 2\pi / \lambda_\phi$、したがって $\delta_{2\phi}=4\pi/\lambda_\phi$ なので

```math
\cos\left(\frac{4\pi}{\lambda_\phi}\right) > 0.
```

長波長側の安定領域では

```math
\lambda_\phi > 8
```

が最短安定波長の目安になる。これは「最頻波長」ではなく、「これより短い一様ねじれは線形不安定になりやすい」という下限である。

二倍角 $2\phi$ の巻き数 $W$ で書くと、安定条件は

```math
|W| < \frac{N}{4}
```

と表せる。

### 複素数表示での dispersion relation

同じ線形安定性は、複素数表示からも見ることができる。角度を

```math
p_i(t)
=
e^{i\phi_i(t)}
```

で表す。最近接相互作用では支配方程式は

```math
\frac{dp_i}{dt}
=
iA p_i
\left[
\operatorname{Im}
\left(
p_{i+1}^2\bar{p}_i^2
\right)
+
\operatorname{Im}
\left(
p_{i-1}^2\bar{p}_i^2
\right)
\right].
```

一様ねじれ状態は

```math
p_i^{(0)}
=
e^{i(\phi_0+\delta i)}
```

である。単位円制約 $|p_i|=1$ を保つ小さい摂動は、半径方向ではなく単位円の接線方向に入る。したがって

```math
p_i(t)
=
p_i^{(0)} e^{i\eta_i(t)}
\simeq
p_i^{(0)}
\left(
1+i\eta_i(t)
\right)
```

と書ける。ここで $\eta_i(t)$ は実数の小さい摂動である。

この形を複素数表示の支配方程式に代入し、$\eta_i(t)$ の1次だけを残すと、角度表示で得たものと同じ線形化方程式

```math
\frac{d\eta_i(t)}{dt}
\simeq
2A\cos(\delta_{2\phi})
\left(
\eta_{i+1}(t)
+
\eta_{i-1}(t)
-
2\eta_i(t)
\right)
```

が得られる。

dispersion relation を出すには、摂動をフーリエモード

```math
\eta_i(t)
=
\eta_k
e^{\sigma(k)t}
e^{iki}
```

と置く。ここで $\sigma(k)$ は波数 $k$ の摂動の成長率である。$\sigma(k)<0$ ならそのモードは減衰し、$\sigma(k)>0$ なら成長する。

この形を離散ラプラシアンに代入すると

```math
\eta_{i+1}
+
\eta_{i-1}
-
2\eta_i
=
\left(
e^{ik}
+
e^{-ik}
-
2
\right)
\eta_i
```

である。さらに

```math
e^{ik}+e^{-ik}-2
=
2\cos k-2
=
-4\sin^2\left(\frac{k}{2}\right)
```

なので、

```math
\frac{d\eta_i}{dt}
=
-8A\cos(\delta_{2\phi})
\sin^2\left(\frac{k}{2}\right)
\eta_i.
```

したがって dispersion relation は

```math
\sigma(k)
=
-8A\cos(\delta_{2\phi})
\sin^2\left(\frac{k}{2}\right).
```

例えば $A=1$ のとき、$\delta=\pi/8$（$\delta_{2\phi}=\pi/4$）では $k\neq0$ の全モードで $\sigma(k)<0$ となり摂動は減衰する。$\delta=\pi/4$（$\delta_{2\phi}=\pi/2$）は境界である。$\delta=3\pi/8$（$\delta_{2\phi}=3\pi/4$）では一部のモードで $\sigma(k)>0$ となり不安定である（いずれも上式の $\cos(\delta_{2\phi})$ と $\sin^2(k/2)$ から読み取れる）。

このメモでは波長に $\lambda_\phi$ を使っているため、成長率には $\lambda(k)$ ではなく $\sigma(k)$ を使う。すべての $k\neq0$ で $\sigma(k)<0$ なら安定である。したがって $A>0$ では

```math
\cos(\delta_{2\phi})>0
```

が安定条件になり、先ほどの最短安定波長 $\lambda_\phi>8$ と同じ結論になる。

## 系のサイズと巻き数

### 周期境界で許される巻き数

周期境界条件では、許される巻き数は整数に制限される。したがって系のサイズ $N$ は、許される波長候補を離散化する。

```math
\lambda_\phi = \frac{N}{|m|}
```

または二倍角 $2\phi$ の巻き数 $W$ を使えば

```math
\lambda_\phi = \frac{2N}{|W|}.
```

したがって、系のサイズ $N$ が大きくなるほど取り得る巻き数と波長候補が増える。一方で、どの巻き数に落ちるかはランダム初期条件と緩和中の位相すべりに依存する。

ここで位相すべりとは、緩和の途中で局所的な位相差が大きくなり、リング全体の巻き数が整数だけ変わる現象である。連続的に滑らかな状態が保たれている間は、リングを一周した総位相変化は簡単には変わらない。しかし、二倍角で見た局所位相差が主値の境界付近、例えば $\pi$ や $-\pi$ の近くをまたぐと、$\operatorname{wrap}$ で数えた二倍角の局所位相差の和が $2\pi$ だけ飛ぶことがある。これは $\phi$ の隣接差で言えば、$\pm\pi/2$ 付近の分岐をまたぐことに対応する。

二倍角 $2\phi$ の巻き数で見れば、この変化は

```math
W
\rightarrow
W\pm1
```

のように表される。これは二倍角場が局所的に1回すべることで、二倍角の全体巻き数が1つ変わるという意味である。

直感的には、リング上の二倍角のねじれが緩和している途中で、どこか1箇所の位相差が大きくなり、その場所を境に二倍角のねじれ本数が1本減る、または増える現象である。もし通常の $\phi$ の整数巻き数 $m$ が1つ変わるようなすべりを考えるなら、$W=2m$ なので二倍角の巻き数 $W$ は2つ変わる。初期緩和の早い段階では位相差が大きい場所が残りやすいため、位相すべりが起きやすい。十分に滑らかな一様ねじれ状態に落ちた後は、ノイズや強い摂動がなければ巻き数は変わりにくい。

次の図は、モデル方程式のみを **Euler 法で時間発展**（`src/phase_diffusion_1d.py` と同様の右辺・\(a=1\)、\(\Delta t=0.02\)、\(T=80\)）させ、一様ランダム初期位相の多数試行について **二倍角の巻き数 \(W(0)\) と \(W(T)\)** を比較したものである（`src/relax_compare_winding.py`）。

<img src="fig/phase_slip_q_init_vs_final.png" alt="緩和のみでの \(W\) の変化（\(N=80\)、試行1200、Euler、\(T=80\)、\(\Delta t=0.02\)）: 左は \((W(0),W(T))\) の2次元ヒストグラム（赤破線は変化なし）。右は \(\Delta W=W(T)-W(0)\) の分布。" width="75%" />


同じ右辺・Euler 設定で、**各時刻の \(\phi_i(t)\) から巻き数 \(W(t)\) を毎ステップ再計算**した例を次に示す。\(W\) は整数なので、軌道は階段状になる。灰色は多数試行のうち終了時に \(\Delta W=0\) のもの、色付きは \(\Delta W\neq 0\) の試行を強調したものである（試行数はスクリプト冒頭の定数で変更可能）。

<img src="fig/winding_q_vs_time.png" alt="二倍角巻き数 \(W(t)\) の時間発展（左）と \(\Delta W\) のヒストグラム（右）。例では \(N=500\)、\(a=1\)、\(\Delta t=0.02\)、\(T=80\)、ランダム初期位相を200通り。`src/plot_winding_vs_time.py` で再生成。" width="75%" />


まとめると、

- $N$ は許される波長候補を決める。
- 初期条件は、そのうちどの巻き数に落ちるかを決める。
- $A$ は主に緩和速度を決める。
- 線形安定性は、短すぎる波長が残れない下限を決める。

## 固定境界条件の場合

### 境界角度が決めるねじれ

固定境界条件では、リングではなく有限区間を考え、両端の角度を外から固定する。例えば

```math
\phi_0(t)=\phi_{\rm L},
\quad
\phi_{N-1}(t)=\phi_{\rm R}
```

とする。時間発展するのは内部のサイト $i=1,\ldots,N-2$ だけである。

この場合、周期境界条件のように「リングを一周したときの巻き数」は定義されない。したがって、巻き数が整数に量子化されるという制約もない。代わりに、全体のねじれは両端の固定角度 $\phi_{\rm L}$ と $\phi_{\rm R}$ によって決まる。

境界で与えられた全体の角度差を

```math
\Delta\phi_{\rm B}
=
\phi_{\rm R}-\phi_{\rm L}
```

とすると、滑らかな定常状態では、おおよそこの角度差が区間全体に分配される。単純な一様ねじれ近似では

```math
\phi_i
\simeq
\phi_{\rm L}
+
\frac{i}{N-1}
\Delta\phi_{\rm B}.
```

ただし今回の支配方程式は二倍角 $2\phi$ に作用するので、実際には $\phi$ と $\phi+\pi$ が同じ配向として扱われる。そのため、境界が課す有効な角度差は二倍角で見た

```math
\Delta_{\rm B}^{(2)}
=
\operatorname{wrap}
\left[
(2\phi_{\rm R})-(2\phi_{\rm L})
\right]
```

で考えるのが自然である。このとき一様な二倍角の勾配は

```math
\delta_{2\phi}
\simeq
\frac{\Delta_{\rm B}^{(2)}}{N-1}
```

であり、$\phi$ 自身の隣接角度差はおおよそ

```math
\delta_\phi
\simeq
\frac{1}{2}
\frac{\Delta_{\rm B}^{(2)}}{N-1}
```

になる。

周期境界条件では、初期条件によってどの整数巻き数に落ちるかが重要だった。一方、固定境界条件では、両端がねじれを外から指定するため、最終状態は境界角度に強く支配される。位相すべりが起きても、リングのように保存すべき全体巻き数があるわけではなく、余分なねじれは境界へ逃げる、または境界条件に合う形へ再配分される。

まとめると、

```text
周期境界条件:
  巻き数が整数で、最終状態の候補を制限する

固定境界条件:
  両端の角度差が全体のねじれを決める
  巻き数分布より、境界が課す角度差と緩和過程が重要
```

固定境界条件でも、局所的な一様ねじれが安定に残るには隣接角度差が大きすぎない必要がある。1次元の線形安定性から、目安として

```math
\cos(\delta_{2\phi})>0
```

が必要である。したがって、境界が非常に大きなねじれを強制すると、内部で不安定化や位相すべりが起こり、より滑らかな配置へ緩和しようとする。

## ランダム初期条件からの最頻波長

### 基本的な考え方

以下、この節では **初期配置から計算した巻き数を \(W(0)\)**、**観測終了時刻 \(T\) での巻き数を \(W(T)\)** と書く。時間発展のない初期分布の議論では、単に \(W\) と書いたときも \(W(0)\) を指す。

ランダム初期条件からの最終波長分布を厳密に求めるには、各巻き数状態の吸引域の体積を求める必要がある。これは一般に難しい。

ただし、二倍角 $2\phi$ の巻き数 $W$ が初期緩和の早い段階で決まり、その後保存されやすいと仮定すると、ランダム初期条件からどの程度の巻き数が出やすいかを大まかに見積もることができる。考え方は、ランダムな局所位相差をリング全体で足し合わせると、$W=0$ を中心に広がった分布になる、というものである。

### 巻き数の定義

ここでいう巻き数は、リングを一周したときに二倍角 $2\phi$ が全体として何回転したかを表す量である。隣同士の局所位相差を

```math
\Delta_i
:=
\operatorname{wrap}\left(2\,\operatorname{wrap}\!\left(\frac{(2\phi_{i+1})-(2\phi_i)}{2}\right)\right)
```

と書く。ここで使っている $\operatorname{wrap}$ を定義するために、まず主値を説明する。歴史・よく使われる場面の概説は文末の「背景：巻き数・主値はいつ・なぜ使うか」の節を参照。一様ねじれによる位相 $\phi_i$ の具体例は、下記「局所位相差の和としての巻き数」の式の直後の図を参照。

### 主値と wrap

角度は $2\pi$ だけ足したり引いたりしても同じ向きを表す。つまり、ある角度 $\alpha$ と

```math
\alpha + 2\pi n
\quad
(n\in\mathbb{Z})
```

は同じ向きを表す。これらの無限個の角度の中から、あらかじめ決めた代表範囲に入るものを1つ選んだ値を主値と呼ぶ。

このメモの数式では代表範囲として

```math
(-\pi,\pi]
```

を使う。例えば $3\pi/2$ は正の向きに $270^\circ$ 回る角度だが、$-\pi/2$ と同じ向きを表す。代表範囲 $(-\pi,\pi]$ では、$3\pi/2$ ではなく $-\pi/2$ を主値として採用する。なお、Python スクリプトの `wrap_to_pi` は実装上 $[-\pi,\pi)$ を返す。連続的な乱数や通常の時間発展では端点にちょうど乗る確率はほぼゼロなので結果に影響しにくいが、$\pi$ ちょうどの扱いだけは数式上の約束と反対側に折り返される。

この主値への変換を行う関数を $\operatorname{wrap}$ と書く。つまり $\operatorname{wrap}$ は、任意の角度差 $\alpha$ に対して、$2\pi$ の整数倍を足し引きして主値に戻す操作である。局所的な角度差を足し合わせるときは、この $\operatorname{wrap}$ で短い向きの差に直してから使う。

$\operatorname{Arg}$ は、複素数の偏角を主値で返す関数である。複素数 $z$ を

```math
z
=
r e^{i\varphi}
```

と書けるとき、$\operatorname{Arg}(z)$ は角度 $\varphi$ を $(-\pi,\pi]$ のような代表範囲に選び直した値である。例えば

```math
\operatorname{Arg}(1)=0,
\quad
\operatorname{Arg}(i)=\frac{\pi}{2},
\quad
\operatorname{Arg}(-1)=\pi.
```

したがって

```math
\operatorname{wrap}(\alpha)
=
\operatorname{Arg}(e^{i\alpha})
```

と書ける。同じことを $\operatorname{atan2}$ で書けば

```math
\operatorname{wrap}(\alpha)
=
\operatorname{atan2}(\sin\alpha,\cos\alpha).
```

$\operatorname{atan2}(y,x)$ は数学的にも使われる二引数の逆正接関数である。通常の

```math
\arctan\left(\frac{y}{x}\right)
```

だけでは、点 $(x,y)$ がどの象限にあるかを区別できない。例えば $(1,1)$ と $(-1,-1)$ はどちらも $y/x=1$ だが、偏角は異なる。

そこで $\operatorname{atan2}(y,x)$ は、点 $(x,y)$ の偏角を象限まで含めて返す関数として定義される。複素数で書けば

```math
\operatorname{atan2}(y,x)
=
\operatorname{Arg}(x+iy).
```

したがって

```math
\operatorname{atan2}(\sin\alpha,\cos\alpha)
=
\operatorname{Arg}(\cos\alpha+i\sin\alpha)
=
\operatorname{Arg}(e^{i\alpha})
```

であり、これは $\alpha$ を主値に戻す操作そのものである。

具体例として

```math
\operatorname{wrap}\left(\frac{3\pi}{2}\right)
=
-\frac{\pi}{2},
```

```math
\operatorname{wrap}\left(-\frac{5\pi}{4}\right)
=
\frac{3\pi}{4}
```

である。これは、角度差を常に短い向きの差として扱う操作である。

### 局所位相差の和としての巻き数

巻き数 $W$ は、局所位相差をリング全体で足し合わせて

```math
W
=
\frac{1}{2\pi}
\sum_{i=0}^{N-1}
\Delta_i
```

で定義される。したがって

```math
W
=
\frac{1}{2\pi}
\sum_{i=0}^{N-1}
\operatorname{wrap}
\left[
2\,\operatorname{wrap}\!\left(\frac{(2\phi_{i+1})-(2\phi_i)}{2}\right)
\right].
```

つまり「初期の局所位相差を足し合わせて得られる巻き数」とは、初期配置から計算した \(W(0)\) のことである。

<img src="fig/winding_number_definition.png" alt="二倍角の巻き数の例となる一様ねじれ $\phi_i=2\pi m i/N$（$N=16$, $m=1$）。各 $\phi_i$ を主値に折り返して表示。この配置では $\Delta_i$ の和から $W=2$。" width="75%" />


### ランダム一様初期位相での $\Delta_i$ の分布

初期条件として各サイトの $\phi_i$ を $(-\pi,\pi]$ 上で独立一様に取り、周期境界 $\phi_N=\phi_0$（添字は $\bmod N$）とする。局所位相差は

```math
\frac{(2\phi_{i+1})-(2\phi_i)}{2}
=
\phi_{i+1}-\phi_i
```

なので、実装上も

```math
\Delta_i
=
\operatorname{wrap}\!\left(2\,\operatorname{wrap}(\phi_{i+1}-\phi_i)\right)
```

と書ける（`src/` の `wrap_to_pi` と同じ二段の $\operatorname{wrap}$）。

#### 周辺分布は $(-\pi,\pi]$ 上の一様

**結論:** 各結合 $i$ について、$\Delta_i$ の**周辺分布**は

```math
f_{\Delta_i}(\delta)=\frac{1}{2\pi},
\qquad
\delta\in(-\pi,\pi]
```

（平均 $0$、分散 $\mathrm{Var}(\Delta_i)=\pi^2/3$、標準偏差 $\pi/\sqrt{3}$）。

**導出（2 段階）:**

1. $W_i:=\operatorname{wrap}(\phi_{i+1}-\phi_i)$。$\phi_i,\phi_{i+1}$ が円周上で独立一様なら、最短角差 $W_i$ は $(-\pi,\pi]$ 上で一様である（$\phi_{i+1}$ を $\phi_i$ 固定下で一様 → 差も一様）。

2. $V_i:=2W_i$ は $(-2\pi,2\pi]$ 上で $f_{V_i}(v)=1/(4\pi)$ の一様。$\Delta_i=\operatorname{wrap}(V_i)$ は、$|v|>\pi$ の部分を $\pm 2\pi$ で折り返す。任意の $\delta\in(-\pi,\pi)$ について、元の $v=\delta$ と $v=\delta\mp 2\pi$ の **2 本**が $(-\pi,\pi]$ に重なるので、$f_{\Delta_i}(\delta)=1/(4\pi)+1/(4\pi)=1/(2\pi)$。

#### 混同しやすい点

| 量 | 分布 |
|:---|:---|
| 生の差 $\phi_{i+1}-\phi_i$（$\operatorname{wrap}$ なし） | $(-2\pi,2\pi)$ 上の**三角分布** $f(d)\propto 2\pi-\|d\|$ |
| $W_i=\operatorname{wrap}(\phi_{i+1}-\phi_i)$ | $(-\pi,\pi]$ 上の**一様** |
| $\Delta_i=\operatorname{wrap}(2W_i)$ | $(-\pi,\pi]$ 上の**一様**（$W_i$ と同じ周辺） |

$\operatorname{wrap}$ は円周上の最短角差に直す操作なので、生の差とは別物である。

#### 結合間の相関

各 $\Delta_i$ の**周辺**は同じ一様だが、$\Delta_i$ と $\Delta_{i+1}$ は **独立ではない**（共通の $\phi_{i+1}$ を共有する）。リング全体では $\sum_i\Delta_i=2\pi W$ という制約があり、巻き数 $W$ はこの和から読み取る。

#### 巻き数ガウス近似の幅

$\Delta_i$ を独立同分布とみなす近似（相関はあるが、下の分散はモンテカルロとよく一致する）では、

```math
W
=
\frac{1}{2\pi}\sum_{i=0}^{N-1}\Delta_i
```

の平均は $\langle W\rangle=0$、分散は

```math
\mathrm{Var}(W)
=
\frac{N}{(2\pi)^2}\,\mathrm{Var}(\Delta_i)
=
\frac{N}{(2\pi)^2}\cdot\frac{\pi^2}{3}
=
\frac{N}{12},
\qquad
\sigma_W
:=
\sqrt{\mathrm{Var}(W)}
=
\sqrt{\frac{N}{12}}
=
\frac{\sqrt{N}}{2\sqrt{3}}
\approx
0.29\sqrt{N}.
```

$N$ が大きいとき $W$ は離散だが、中心極限定理により **平均 $0$・分散 $N/12$ のガウス型**に近づく。

後述の $\exp(-CW^2/N)$ 形の連続ガウスと比べると、$\langle W^2\rangle=N/(2C)$ なので $\sigma_W^2=N/12$ は

```math
C=6
```

に対応する。メモ中の **$C\sim 1$** は「$CW^2/N\sim 1$ でまだ出やすい $|W|$」という**尾のスケール**の話であり、この **$\sigma_W=\sqrt{N/12}$（RMS の幅）** とは区別する（「初期配置でいくつになりやすいか」の節）。

### 初期巻き数分布の近似

上のとおり $\Delta_i$ は $(-\pi,\pi]$ 上で一様（周辺）であり、その和から得る $W$ はランダムウォークの変位のような量になる。$N$ が大きいとおおよそガウス分布になり、幅は $\sigma_W=\sqrt{N/12}$ が目安である。

```math
P_N(W)
\approx
\frac{1}{Z_N}
\exp\left(-C\frac{W^2}{N}\right)
```

ここで **規格化定数** $Z_N$ は、すべての整数巻き数 $W$ について $\sum_W P_N(W)=1$ となるように決める係数である。すなわち未規格化の重み $\exp(-CW^2/N)$ を確率に直すためのスケールで、離散和では $Z_N=\sum_W \exp(-CW^2/N)$ と書ける。$C$ は初期条件や緩和過程の詳細に依存する定数である。この式は、巻き数が大きいほど出にくく、分布の幅が $N$ とともに広がることを表す近似である。

<img src="fig/initial_winding_distribution_approx.png" alt="ランダム一様初期位相から得た $W$ の経験分布（左）と $\mathrm{std}(W)$ 対 $\sqrt{N}$（右）。左は $N=140$ でモンテカルロ；曲線はメモの $\propto\exp(-CW^2/N)$ 形を分散で合わせたもの。右は「幅が $\sim\sqrt{N}$」の目安。" width="75%" />


重要なのは、$W=0$ を中心とするガウス型の分布になるという点である。

したがって単一の巻き数としては $W = 0$ が最頻であり、非ゼロに限るなら $|W| = 1$ が最も出やすい。$\phi$ の矢印の1回転波長に直すと

```math
\lambda_\phi = \frac{2N}{|W|}.
```

### $W=0$ が最頻であることの意味

ここで述べているのは、あくまで初期配置から計算した巻き数 \(W(0)\) の分布である。\(W(0)=0\) が最頻であることは、ランダム初期配置のほとんどが \(W(0)=0\) を持つ、という意味ではない。分布

```math
P_N(W)
\propto
\exp\left(-C\frac{W^2}{N}\right)
```

の幅は

```math
\sigma_W \sim \sqrt{N}
```

で広がる。そのため $N$ が大きいと、$W=0$ は分布の山の頂点であっても、$W\neq 0$ の候補がたくさんあり、初期配置全体で見た合計確率

```math
P(W\neq 0)
=
1-P(W=0)
```

は大きくなりうる。この「$W=0$ の確率が $N$ とともに小さくなる」という見積もりを、次に式で示す。

#### 離散の巻き数と連続ガウス近似

巻き数 $W$ は**整数**である。求めたいのは離散確率 $P_N(0)=\Pr[W=0]$ であり、連続変数 $Q$ の「ちょうど $Q=0$」の確率 $\Pr[Q=0]=0$ とは別の問いである。混同しやすいので順に整理する。

**ステップ 1：未規格化の重みを積分で足す**

離散分布 $P_N(W)\propto \exp(-CW^2/N)$ の規格化定数は $Z_N=\sum_W \exp(-CW^2/N)$ である。$|W|$ が $\sqrt{N/C}$ より十分小さい範囲に確率が集中するので、和を積分で近似する（リーマン和）:

```math
Z_N
=
\sum_{W\in\mathbb{Z}}
\exp\left(-C\frac{W^2}{N}\right)
\;\simeq\;
\int_{-\infty}^{\infty}
\exp\left(-C\frac{W^2}{N}\right)\,dq
=
\sqrt{\frac{\pi N}{C}}.
```

**ステップ 2：連続ガウス密度**

上の積分から、規格化された**連続**密度を

```math
p(W)
=
\frac{1}{Z_N}\exp\left(-C\frac{W^2}{N}\right)
\simeq
\sqrt{\frac{C}{\pi N}}
\exp\left(-C\frac{W^2}{N}\right)
```

と書ける。これは平均 $0$、分散

```math
\langle W^2\rangle
=
\int_{-\infty}^{\infty} W^2\,p(W)\,dq
=
\frac{N}{2C},
\qquad
\sigma_W
=
\sqrt{\langle W^2\rangle}
=
\sqrt{\frac{N}{2C}}
\sim
\sqrt{N}
```

のガウス分布である（$\sigma_W\sim\sqrt{N}$ はここで厳密に出る）。

**ステップ 3：整数 $W=0$ の確率＝「幅 1 のビン」の面積**

連続密度 $p(W)$ だけでは、一点 $W=0$ の「確率」はゼロである。整数 $W$ への確率は、**幅 1 の区間** $[-\tfrac12,\tfrac12)$ に対応する面積で近似する:

```math
P_N(0)
=
\frac{\exp(0)}{Z_N}
\simeq
\int_{-1/2}^{1/2} p(W)\,dq
\approx
p(0)\times 1
\simeq
\sqrt{\frac{C}{\pi N}}.
```

最後の $\approx p(0)\times 1$ は、標準偏差 $\sigma_W$ が 1 より十分大きい（すなわち $N$ が十分大きい）とき、$[-\tfrac12,\tfrac12)$ 上で $p(W)$ がほぼ一定だからである。定数 $C$ を無視したスケーリングだけ見れば

```math
P_N(0)\sim \frac{1}{\sqrt{N}},
\qquad
P(W\neq 0)=1-P_N(0)\sim 1-\frac{1}{\sqrt{N}}.
```

**ステップ 4：なぜ「最頻なのに $W=0$ は稀」になりうるか**

連続密度 $p(W)$ の**最大**は $W=0$ にある（最頻）。しかし $N$ が大きいと $\sigma_W\sim\sqrt{N}$ が広がり、$W=\pm1,\pm2,\ldots$ 用の幅 1 ビンに分配される確率の**総和**

```math
P(W\neq 0)
=
\sum_{W\neq 0} P_N(W)
\approx
1-\int_{-1/2}^{1/2}p(W)\,dq
\;\to\; 1
\quad (N\to\infty)
```

は大きくなる。図式的には「山の頂点は $W=0$ だが、山が広がるほど頂上の 1 ビンに載る割合は相対的に小さくなる」という話である。連続極限では $\Pr[Q=0]=0$ だが、**整数で数える**と $P_N(0)\propto 1/\sqrt{N}$ が残る。

同様に、非ゼロ全体と $W=0$ の比は

```math
\frac{P(W\neq 0)}{P_N(0)}
\sim
\sqrt{\frac{\pi N}{C}}
\sim
\sqrt{N}.
```

したがって

```text
W=0 は最も高い山
しかし N が大きいと山が広がる
そのため非ゼロ巻き数全体の確率は大きくなる
```

ということが起きる。これは「初期分布の中では $W=0$ が最頻」と「大きい系では非ゼロ巻き数を持つ初期配置も多い」が矛盾しない理由である。

時間発展後の巻き数 \(W(T)\) は、この初期配置の巻き数 \(W(0)\) だけで完全に決まるわけではない。緩和中に位相すべりが起きると、\(W(0)\) から \(W(T)\) へ変化しうる。したがって、ここでの分布は \(W(T)\) そのものの厳密な予測ではなく、どの巻き数に落ちやすいかを考えるための初期条件側の目安である。

### $W=0$ が起こりにくくなる目安

上の連続ガウス近似から $P_N(0)\simeq \sqrt{C/(\pi N)}$ が得られている。ここではその式を使って、$W=0$ がどのくらい起こりにくくなるかを数値目安にする。$W=0$ の確率を $\epsilon$ 以下にしたいなら

```math
\sqrt{\frac{C}{\pi N}}
\lesssim
\epsilon
```

すなわち

```math
N
\gtrsim
\frac{C}{\pi\epsilon^2}
```

が目安になる。例えば $C$ が $1$ 程度だと仮定すると、

```text
P_N(0) < 10%  ->  N が 30 程度以上
P_N(0) < 5%   ->  N が 130 程度以上
P_N(0) < 1%   ->  N が 3000 程度以上
```

となる。ただし、これは初期配置から計算した巻き数分布、すなわち \(W(0)\) の分布に基づく粗い見積もりである。時間発展後の \(W(T)=0\) の確率は、位相すべりがどの程度起こるかに依存する。位相すべりが巻き数を減らす方向に多く起きるなら、最終的な \(W(T)=0\) はこの見積もりより増える可能性がある。逆に、初期緩和の早い段階で巻き数がほぼ固定されるなら、この見積もりに近い振る舞いが期待される。

### 出やすい巻き数と波長

また、数値計算で有限波長の卓越フーリエピークだけを見ている場合、$W=0$ は空間一様状態なので有限波長ピークとしては見えない。有限波長に限って観測すれば、FFT では非ゼロのピーク番号 $k_{\rm peak}=1,2,3,\ldots$ のどれかが選ばれる。これを一様ねじれ候補に対応させて読む場合、二倍角の巻き数候補 $|W|=1,2,3,\ldots$ と同じスケール感を持つ。

許される波数は

```math
k_W
=
\frac{2\pi W}{N}.
```

一様ねじれ状態の線形安定条件は

```math
|W| < \frac{N}{4}
```

なので、安定に残れる巻き数候補はおおよそ

```math
W
=
0,\pm1,\pm2,\ldots,
\pm\left\lfloor\frac{N}{4}\right\rfloor
```

である。一方、出やすい巻き数の幅は、上で仮定した分布

```math
P_N(W)
\propto
\exp\left(-C\frac{W^2}{N}\right)
```

から見積もれる。指数の中身

```math
C\frac{W^2}{N}
```

が $1$ 程度より十分小さい範囲では、確率はまだあまり小さくならない。一方、この量が $1$ よりずっと大きくなると、指数関数で強く抑えられる。したがって、出やすい範囲の端は大まかに

```math
\frac{W^2}{N}
\sim
1
```

で決まり、

```math
W_{\rm typical}
\sim
\sqrt{N}
```

となる。これが「出やすい巻き数の幅」が $\sqrt{N}$ で広がる、という意味である。

正規近似 $P_N(W)\propto \exp(-CW^2/N)$ を連続ガウス $\mathcal{N}(0,\sigma_W^2)$ と見ると、**標準偏差**

```math
\sigma_W
=
\sqrt{\langle W^2\rangle}
\quad
\left(\langle W\rangle\approx 0\ \text{なので}\ \mathrm{Var}(W)=\langle W^2\rangle\right)
```

が「出やすい $|W|$」のスケールになる。$\langle W\rangle=\sum_W W\,P_N(W)$ のような**一次モーメント**は対称性でほぼ $0$ に潰れ、典型値には使わない。$|W|\sim\sigma_W$ のオーダー（$\pm\sigma_W,\pm2\sigma_W$ の範囲）で分布の幅を読む（$\Delta_i$ 一様から $\sigma_W=\sqrt{N/12}$、「ランダム一様初期位相での $\Delta_i$ の分布」の節）。

<img src="fig/winding_gaussian_sigma.png" alt="初期巻き数 $W$ の正規近似と $\sigma_W$。対称な $P(W)$、$\langle W\rangle\approx 0$、幅 $\sigma_W$（$N=100$ の MC）。`src/plot_winding_gaussian_sigma.py` で再生成。" width="75%" />

したがって、典型的な波数は

```math
k_{\rm typical}
=
\frac{2\pi W_{\rm typical}}{N}
\sim
\frac{1}{\sqrt{N}}.
```

対応する波長は

```math
\lambda_{2\phi}
=
\frac{N}{|W|}
\sim
\sqrt{N}
```

であり、元の $\phi$ の矢印が1回転する波長なら

```math
\lambda_\phi
=
\frac{2N}{|W|}
\sim
2\sqrt{N}.
```

したがって大まかには

```text
安定に残れる最大巻き数: |W| < N/4
出やすい巻き数の幅  : |W| ~ sqrt(N)
出やすい波数        : k ~ 1/sqrt(N)
出やすい波長        : lambda_phi ~ 2 sqrt(N)
```

と見積もれる。ここでの $W_{\rm typical}\sim\sqrt{N}$ は、指数の中身 $CW^2/N\sim 1$（$C\sim 1$ のスケッチ）による**分布の幅**の目安である。「初期配置で実際にいくつになりやすいか」を答えるときは、次の **3 種類の「典型」** を区別する。

#### 初期配置で「いくつになりやすいか」（$W$ と特徴長さの目安）

巻き数 $W$ は整数なので、「典型」によって答えが変わる。

| 読み方 | 巻き数 $|W|$ の目安 | 備考 |
|:---|:---|:---|
| **最頻の単一値** | $W=0$ | $P_N(W)$ の頂点。$P(W\neq 0)$ が大きい系では「ほとんどの試行が $W=0$」とは限らない（「$W=0$ が最頻であることの意味」の節）。 |
| **$W\neq 0$ に限った最頻の $\|W\|$** | おおよそ **$1$**（$N$ が大きいと $2,3,\ldots$ も増える） | 非ゼロでは低次ねじれが最多。 |
| **RMS** $\sqrt{\langle W^2\rangle}$ | $\sim c\sqrt{N}$、$c\approx 0.3$（下表の MC） | 分布全体の振幅。`src/plot_winding_scaling_laws.py` のフィット係数と同じオーダー。 |
| **$CW^2/N\sim 1$ の幅** | $\|W\|\sim\sqrt{N/C}$、$C\sim 1$ なら $\sim\sqrt{N}$ | 上の $W_{\rm typical}$。確率が $1/e$ 程度まで残るスケール。 |

一様ランダム初期位相 $\phi_i\in[0,2\pi)$ から $W$ を数えたモンテカルロ（`winding_2phi` と同じ定義、各 $N$ で 12\,000 試行、種固定）の例を示す。$N$ が大きいほど $P(W\neq 0)$ は 1 に近づき、RMS は $\sqrt{N}$ に比例するが、係数は $C\sim 1$ のガウス公式 $\sqrt{N/(2C)}$ より小さい（実効的に分布は理論スケッチより鋭い）。

| $N$ | $\sqrt{\langle W^2\rangle}$ | $\mathrm{median}\,\|W\|$ | $P(W\neq 0)$ |
|:---:|:---:|:---:|:---:|
| 80 | 2.6 | 2 | 0.85 |
| 100 | 2.9 | 2 | 0.87 |
| 400 | 5.8 | 4 | 0.93 |
| 1000 | 9.2 | 6 | 0.96 |

線形安定の上限 $|W|<N/4$ に比べ、典型 RMS はずっと小さい（例: $N=1000$ で RMS $\approx 9$、上限は $250$）。

**特徴長さ**は一様ねじれの読み方 $\lambda_\phi=2N/|W|$（$\phi$ が 1 回転するサイト数）で、**どの $|W|$ を入れるか**でスケールが変わる。

```math
\lambda_\phi = \frac{2N}{|W|},
\qquad
\lambda_{2\phi} = \frac{N}{|W|}.
```

| $|W|$ の取り方 | $\lambda_\phi$ のスケール | $N=100$ の例 |
|:---|:---|:---:|
| $\|W\|\sim\sqrt{N}$（$CW^2/N\sim 1$、$C\sim 1$） | $\lambda_\phi\sim 2\sqrt{N}$ | $\approx 20$ サイト |
| $\|W\|\sim\sqrt{\langle W^2\rangle}\sim c\sqrt{N}$（$c\approx 0.3$） | $\lambda_\phi\sim \dfrac{2}{c}\sqrt{N}\sim 7\sqrt{N}$ | $\approx 70$ サイト |
| $\|W\|=1$（$W\neq 0$ で最多） | $\lambda_\phi=2N$ | $200$ サイト |

図 `fig/winding_scaling_laws.png` の (d) は、RMS から $\lambda_{\phi,{\rm est}}=2N/\sqrt{\langle W^2\rangle}$ をプロットしたもので、**第 2 行**のスケール（$\lambda_\phi/\sqrt{N}$ がほぼ一定）に対応する。一方、上の要約 $\lambda_\phi\sim 2\sqrt{N}$ は **第 1 行**（$|W|\sim\sqrt{N}$ の幅）である。

**FFT の卓越波長**（`src/phase_diffusion_1d.py` の $k_{\rm peak}$ から換算）は、巻き数分布そのものとは一般に一致しない。$W=0$ は空間一様なので有限波長ピークとしては出ない。$N=100$ では卓越 $\lambda_\phi$ は主に

```text
200, 100, 66.7, 50, 40, ...
```

のように、$2\sqrt{N}\sim 20$ より**ずっと長い**値が多い（下の数値実験の節）。これは「低い $|W|$ のモードが強い」という別の選び方である。

**実用的な整理**（初期ランダム配置）:

```text
巻き数  :  単一値としては W=0 が最頻。幅は sqrt<W^2> ~ 0.3 sqrt(N) 前後。
          「1/e まで出る」スケールは |W| ~ sqrt(N)（C~1 のとき）。
特徴長さ:  理論幅から lambda_phi ~ 2 sqrt(N)；
          RMS からは lambda_phi ~ 7 sqrt(N) 程度；
          |W|=1 だけを典型にすると lambda_phi = 2N と非常に長い。
```

培養の「長さ 8 程度のパッチ」（「紡錘形細胞培養」の節）は、線形安定の**下限** $\lambda_\phi\gtrsim 8$ の話であり、上の初期統計の最頻スケール $2\sqrt{N}$ や RMS ベースの $\sim 7\sqrt{N}$ とは役割が異なる。

<img src="fig/winding_scaling_laws.png" alt="一様ランダム初期位相からの $2\phi$ 巻き数 $W$ のモンテカルロ（`src/plot_winding_scaling_laws.py`）。**(a)** 理論の安定上限 $|W|<N/4$ と $|\,W\,|$ の99パーセンタイル。**(b)** $\sqrt{\langle W^2\rangle}\sim\sqrt{N}$。**(c)** $k_{\rm typ}=2\pi\sqrt{\langle W^2\rangle}/N$ が $1/\sqrt{N}$ に比例。**(d)** $\lambda_{\phi,{\rm est}}=2N/\sqrt{\langle W^2\rangle}$ は $\sqrt{N}$ に比例（$\lambda/\sqrt{N}$ がほぼ一定）。メモの $\lambda_\phi\sim 2\sqrt{N}$ の係数2は $C\sim 1$ のスケッチ用で、実データの水平レベルは分布の $C$ に依存。" width="75%" />


ただし正確な確率分布は $N$ だけでは決まらず、初期条件の分布、緩和時間、数値ノイズ、位相すべりの起き方にも依存する。

例えば $N = 100$ なら、非ゼロの低次巻き数は

```text
|W| = 1  -> lambda_phi = 200
|W| = 2  -> lambda_phi = 100
|W| = 3  -> lambda_phi = 66.7
|W| = 4  -> lambda_phi = 50
```

となる。これは数値計算で見られた卓越波長分布と整合的である。

一方、最短安定波長は $\lambda_\phi \approx 8$ なので、最頻波長とは別の概念である。

```text
最頻波長       : 初期条件と吸引域の大きさで決まる
最短安定波長   : 線形安定性で決まる
```

## 数値計算での確認

### 1次元数値実験の内容

`src/phase_diffusion_1d.py` では、次の2つの実験を行った。

1. $N = 50,100,200,400$ でランダム初期条件200通りを走らせ、最終状態の卓越波長を見る。
2. 指定巻き数の一様ねじれ状態に小さい摂動を加え、摂動が減衰するか増幅するかを見る。

ランダム初期条件では、$\exp\bigl(i(2\phi)\bigr)$ の卓越フーリエピーク番号 $k_{\rm peak}$ を測り、$\phi$ の矢印の1回転波長へ換算した。例えば $N=100$ では結果は主に

```text
lambda_phi = 200, 100, 66.7, 50, 40
```

に分布した。

指定巻き数の安定性実験では、$N = 100$ に対して

```text
m <= 12  では摂動が減衰
m >= 13  では摂動が増幅
```

となった。これは

```text
m = 12 -> lambda_phi = 8.33
m = 13 -> lambda_phi = 7.69
```

なので、理論的な境界 $\lambda_\phi \approx 8$ と一致する。

結果図は `fig/phase_diffusion_1d_experiments.png` に保存した（リポジトリ直下で `python3 src/phase_diffusion_1d.py` を実行すると再生成される）。

<img src="fig/phase_diffusion_1d_experiments.png" alt="`src/phase_diffusion_1d.py` の結果：左はランダム初期条件からの卓越フーリエモードの確率、右は指定ねじれに対する摂動成長比と線形予測。" width="75%" />


## 2次元の場合

### 2次元で重要になる量

2次元では、1次元リングのような単一の巻き数だけではなく、渦や欠陥の密度が重要になる。ランダム初期条件から始めると欠陥が生成され、それらが消滅しながら粗視化する。

そのため、最終的な見かけの波長は

- 系のサイズ
- 境界条件
- 初期条件
- 残った欠陥の数と配置
- シミュレーション時間

に依存する。1次元の巻き数分布に対応するものは、2次元では渦・反渦の統計や欠陥密度の時間発展になる。

### 2次元での点欠陥と polar–nematic の関係

2次元で議論する**点欠陥**は、まず「**どの秩序変数に対するトポロジーか**」を決める必要がある。本メモでは角度 $\phi$ に対して極性（polar）とネマティック（nematic）を次のように対比している（「polar と nematic の違い」の節）。

| 区分 | 複素表示（単位元） | $\phi$ の同一視 | 典型的な点欠陥の見方（2次元） |
| :--- | :--- | :--- | :--- |
| **polar** | $p=e^{i\phi}$ | $\phi\equiv\phi+2\pi$ のみ | $p$ の位相が小さなループ周りで $2\pi$ 巻き付く**整数渦**（$+1$ 渦と $-1$ 反渦の対消滅など）。欠陥は**$p$ の零点／位相の分岐**として点に局在しやすい。 |
| **nematic** | $q=e^{i(2\phi)}=p^2$ | さらに $\phi\equiv\phi+\pi$（向きなし棒） | 物理配向は $q$ で見るのが素直で、**$q$ の位相**がループ周りで $2\pi$ 巻き付くことが、$\phi$ だけを見ると**半整数ディスクリネーション**（$\pm1/2$ など）に相当することが多い。**本メモの相互作用は二倍角差で入る**ので、粗視化や渦の対消滅の議論は、**$e^{i(2\phi)}$ に対する XY 的な渦**として整理するのが一貫している。 |

したがって「2次元の欠陥は点か」という問いに対しては、**連続対称性の位相場として数える基本形は点（コア）**が典型である。ただし可視化で色を付けているのが**生の $\phi$**だと、$\pi$ 同一視の境目で**急な境界のように見える**ことがあり、Allen–Cahn 的な**壁**と混同しやすい。**$2\phi$ や $q=e^{i(2\phi)}$ で見ると、パッチ内部は滑らかでトポロジーは点に集約**、という整理になる。

**polar と nematic を同時に別物として共存**させているわけではなく、**同じ $\phi$ を、極性ベクトルとして見るか、向きなしの棒として見るか**の違いである。本モデルの結合はネマティック側（$2\phi$）に寄っているので、2次元シミュレーションで数えるべき**渦密度・対消滅**は、原則として **$2\phi$（すなわち $q$）の位相場**に対する欠陥として解釈するのが本質に近い。

### 数値計算による1次元との比較

同じ結合強度 $a$、Euler の時間刻み $\Delta t$、積分時間 $T$、および一様ランダム初期位相を用いて、**1次元周期リング**と**2次元周期正方格子**（最近接4近傍）を並行して時間発展させ、代表スナップショットと支配的な空間スケールの分布を比較した結果を次に示す（支配スケールは、$\exp(2i\phi)$ の離散フーリエで最も強いモードから読み取った目安 $\lambda_{\rm dom}$。2次元では $|k|$ が最大のピークに対応する $L/\|\mathbf{k}\|$ を同じ横軸に載せている）。

<img src="fig/phase_diffusion_1d_vs_2d.png" alt="同一パラメータで1次元リングと2次元格子をEuler積分した比較（上左: 1D の $\phi_i$、上右: 2D の $\cos(2\phi)$、下: $\lambda_{\rm dom}$ の密度ヒストグラム）。`src/phase_diffusion_compare_1d2d.py` で再生成。" width="75%" />


試行回数や格子サイズはスクリプト冒頭の定数で変更できる。2次元はサイト数 $L^2$ が大きいので、手元では $L$ と試行数を下げると短時間で再現実験しやすい。

2次元だけを見たときの**支配スケールの時間発展**を次に示す。各時刻で $\exp(2i\phi)$ の2次元FFTから最強の非ゼロモードを取り、$\lambda_{\rm dom}(t)\approx L/\|\mathbf{k}_{\rm peak}\|$ と読んだ。薄い線は個別試行、青の太線は試行間の中央値、帯は25–75パーセンタイルである。赤・橙の理論曲線は、メモの粗視化則 $\lambda\sim\sqrt{at}$ および $\lambda\sim\sqrt{at/\log(at)}$ を、初期値 $\lambda_{\rm dom}(0)$ を固定して中央値に最小二乗フィットしたものである（点線は $\min(L,\cdot)$ の有限サイズ飽和の目安）。

<img src="fig/dominant_scale_2d_vs_time.png" alt="2次元での $\lambda_{\rm dom}(t)$（左）と $\Delta\lambda_{\rm dom}$ のヒストグラム（右）。$L=64$、$a=1$、$\Delta t=0.02$、$T=80$、ランダム初期位相40通り。`src/plot_dominant_scale_2d_vs_time.py` で再生成。" width="75%" />


### 2次元での最短安定波長

正方格子の最近接結合で、平面波状の状態

```math
\phi(x,y) = k_x x + k_y y
```

を考える。この状態の周りで小さい摂動 $\eta$ を線形化すると

```math
\frac{d\eta}{dt}
\simeq
2A\left[
\cos(2k_x)\Delta_x\eta
+ \cos(2k_y)\Delta_y\eta
\right]
```

となる。したがって安定条件は、各格子方向について

```math
\cos(2k_x) > 0,
\quad
\cos(2k_y) > 0.
```

つまり

```math
|k_x| < \frac{\pi}{4},
\quad
|k_y| < \frac{\pi}{4}
```

が必要である。格子軸方向に沿って見た1回転波長では、1次元と同じく

```math
\lambda_x > 8,
\quad
\lambda_y > 8
```

が最短安定波長の目安になる。

ただし斜め方向の平面波では、条件は波数ベクトル全体の大きさではなく、最近接結合方向への射影 $k_x, k_y$ にかかる。そのため、45度方向で測った見かけの最短波長は

```math
\lambda_{\rm diag,min} \simeq 4\sqrt{2} \simeq 5.66
```

まで短く見えることがある。

まとめると、

```text
格子軸方向の最短安定波長: 約8サイト
斜め方向の見かけの最短波長: 方向依存
ランダム初期条件からの典型サイズ: 欠陥密度と粗視化で決まる
```

### 粗視化長の見積もり

2次元のランダム初期条件では、二倍角 $2\phi$ の渦・反渦が生成される。渦密度を $\rho_v(t)$ とすると、典型的な領域サイズは

```math
L(t) \sim \rho_v(t)^{-1/2}
```

で見積もれる。

2次元XY模型や位相場でよく使われる粗視化の見方では、渦・反渦の対消滅により

```math
L(t) \sim \sqrt{A t}
```

または、2次元渦の対数相互作用と移動度の効果を含めて

```math
L(t) \sim \sqrt{\frac{A t}{\log(A t)}}
```

のような成長則が使われる。対数補正の有無や符号の扱いは、温度、初期条件、渦の有無、観測している長さの定義によって文献上も注意が必要である。実用的には、まず $L(t) \sim \sqrt{t}$ を基準にし、データが系統的に遅い場合に対数補正を見るのがよい。

有限サイズ $L_{\rm box}$ の周期境界では、粗視化は最終的に

```math
L(t) \lesssim L_{\rm box}
```

で飽和する。最終状態は完全一様とは限らず、全体のねじれ、少数の欠陥、または局所最小に対応する凍結配置が残ることがある。

### なぜ数値計算で動かなくなるか

この系はポテンシャル

```math
E = -\frac{A}{2}\sum_{\langle ij\rangle}
\cos\left((2\phi_i)-(2\phi_j)\right)
```

を単調に下げる勾配流として見られる。したがって

```math
\frac{dE}{dt} \le 0
```

であり、ノイズなしではエネルギー障壁を越えて別の状態へ移ることができない。ランダム初期条件から急速に欠陥が減った後、局所最小に入るとそこで止まる。

**ピン止め**（pinning）とは、渦・ドメイン壁・欠陥などのトポロジカルな構造が、不純物・基板の凹凸・ランダム場・格子の不均一性などに引っ掛かって特定の位置に留められ、自由に移動したり対消滅したりしにくくなる現象をいう。数値計算では、離散格子や丸め誤差が実質的な不均一性として同じ役割を果たすことがある。

2次元で止まりやすい理由は次の通りである。

- 渦・反渦が遠く離れると相互作用が弱くなり、対消滅まで非常に長い時間がかかる。
- 周期境界では全体の巻き数やトポロジカルな制約が残る。
- 格子の離散性や不均一性で欠陥がピン止めされる。
- 有限精度やEuler法では、力が小さいと更新量がほぼゼロになって見える。
- $\sin\bigl((2\phi_j)-(2\phi_i)\bigr)$ のため、$\phi$ と $\phi + \pi$ が同一視され、ネマチック的な欠陥が残りやすい。

したがって停止は数値バグではなく、

```text
ランダム初期条件
-> 欠陥の急速な消滅
-> 残った欠陥・巻き数・ピン止めによる局所最小
-> ノイズなしでは脱出できない
```

という自然な流れである。

### 実験で観測されたサイズの見積もり

実験で特徴的な領域サイズ $L_{\rm obs}$ が確認された場合、完全な第一原理予測は難しいが、有効モデルとして見積もることはできる。

まず欠陥密度を測る。二倍角 $2\phi$ の渦密度を $\rho_{\rm defect}$ とすると

```math
L_{\rm obs} \sim \rho_{\rm defect}^{-1/2}
```

が基本的な見積もりである。

### 紡錘形細胞培養：長さ 8 程度の配向パッチと、全体一様にならない理由

**オリジナルクエスチョン**は次の2点である。

```text
紡錘形細胞の培養で、長さ 8 程度の方向が揃ったパッチが出現するのはなぜか。
なぜ全体は一様配向にならないのか。
```

このメモの離散位相拡散モデルは培養系の第一原理モデルではない。それでも、細胞の長軸配向をネマティックな位相 $\phi$（または二倍角 $2\phi$）の秩序変数とみなし、**1 細胞 $\approx$ 格子 1 サイト**として粗く写像すると、上で整理した **線形安定性**・**巻き数分布**・**2 次元粗視化**の議論で、定性的な答えを一つの段落にまとめられる。

#### 対応づけ（何を何に読むか）

| 培養で見るもの | モデル側の読み方 |
|:---|:---|
| 細胞の長軸がほぼ平行な領域 | 位相 $\phi$（棒の向き）が空間的にゆっくり変化する **ドメイン／パッチ** |
| パッチの特徴長さ $L_{\rm obs}\sim 8$（細胞数） | 格子定数を細胞直径とみなしたときの **サイト数で測った長さ** |
| 培養面全体が同じ向き | 空間一様な $\phi$、二倍角の巻き数 $W=0$、有限波長の卓越モードなし |
| ランダムな初期配向・増殖によるばらつき | ランダム初期位相、欠陥・ドメインの生成 |

$\phi$ と $\phi+\pi$ は同一視される（紡錘形細胞の向きの $\pi$ 回転同一視に対応）。可視化で「急な境目」に見えるものの一部は、生の $\phi$ の表示上の壁であり、$2\phi$ や $q=e^{i(2\phi)}$ では滑らかなドメイン内部＋点欠陥、という整理は「2次元での点欠陥と polar–nematic の関係」の節と同じである。

#### なぜ「長さ 8 程度」のパッチが出やすいか（線形安定性）

一様ねじれ $\phi_i=\phi_0+\delta i$ の周りでの線形安定性から、$\phi$ が 1 回転する波長 $\lambda_\phi$ は

```math
\lambda_\phi > 8
```

（格子サイト数）より **長くないと**、小さい摂動が減衰しない、すなわち **それより短い一様ねじれは線形不安定**である（1 次元・格子軸方向の 2 次元で同じ目安）。数値実験でも指定ねじれの安定境界は $\lambda_\phi\approx 8$ と一致している。

培養面を 2 次元格子とみなすと、これは次の意味を持つ。

```text
「数細胞分だけ向きが揃った」極端に短い一様領域は、
この有効モデルでは背景として安定に残りにくい。
```

したがって、観測される配向パッチの **下限スケール**として、**おおよそ 8 細胞（8 サイト）前後**が自然な目安になる。これは「最頻で必ず 8 になる」という予測ではなく、

```text
最短安定波長  :  これより短い一様ねじれは不安定（下限）
最頻波長      :  初期条件・系のサイズ・粗視化で決まる（典型値）
```

のうち **前者**に対応する。実際のパッチ長 $L_{\rm obs}$ が 8 付近で止まって見える場合は、

1. 粗視化の途中で **線形安定の下限付近**まで縮んだドメインが残った、
2. ピン止め・有限観測時間・増殖不均一などで **それ以上は粗視化しない**、

のいずれか（または両方）と一緒に解釈するのがよい。2 次元では斜め方向の見かけの最短波長は軸方向より短く（$\lambda_{\rm diag,min}\sim 5.7$ サイト）なりうるので、**厳密に 8 より大きい／小さい**は観測の取り方（軸に沿った長さか、斜めか）にも依存する。

系が十分大きく、ランダム初期条件からの **典型的**な $\phi$ 波長は別スケール

```math
\lambda_\phi \sim 2\sqrt{N_{\rm sites}}
```

（$N_{\rm sites}$ は培養面のサイト数）で広がる。$L_{\rm obs}\sim 8$ が **系全体の典型スケール**というより **局所パッチの下限・凍結スケール**として現れるのは、上の安定下限と、下記の「一様にならない」要因が重なった結果、と整理できる。

#### なぜ全体は一様にならないか（巻き数・サイズ・2 次元）

「一様」はこのモデルでは主に **$W=0$**（二倍角 $2\phi$ が培養面全体でねじれていない）ことと同値である。ランダム初期位相からの巻き数分布は

```math
P_N(W)\propto \exp\left(-C\frac{W^2}{N}\right),
\qquad
\sigma_W\sim\sqrt{N},
```

であり、**$W=0$ は単一値として最頻でも**、系が大きいと

```math
P(W=0)\simeq \sqrt{\frac{C}{\pi N}},
\qquad
P(W\neq 0)\simeq 1-\sqrt{\frac{C}{\pi N}}
```

となる（$N$ はサイト数）。したがって培養面が十分広い（$N\gg 1$）とき、

```text
全体が一つの向きに揃った状態（W=0）は、
初期条件から見れば「ほとんど起きない」に近い。
```

というのが、**なぜ一様にならないか**の第一の答えである。例えば $P(W=0)<10\%$ 程度を目安にするなら $N\gtrsim 30$ サイト、$1\%$ なら $N\gtrsim 3000$ 程度（$C\sim 1$ の粗い見積もり；「$W=0$ が起こりにくくなる目安」の節）。

第二に、**2 次元**では単一の $W$ だけでなく **渦・反渦・ドメイン壁**が残る。粗視化 $L(t)\sim\sqrt{At}$（対数補正あり）の途中で、ピン止め・トポロジー・有限サイズ・ノイズなしの数値計算では **局所最小で停止**し、完全一様にはならない（「なぜ数値計算で動かなくなるか」「粗視化長の見積もり」の節）。培養では増殖・走化性・基板不均一が実質的なピン止めや外乱になり、**観測時刻までに一様化が終わらない**状況は普通に起こりうる。

第三に、線形安定性の $|W|<N/4$ は **一様ねじれ背景**の話である。$N<4$ では $W\neq 0$ の一様ねじれは線形不安定で **$W=0$ だけが安定**だが、これは「ランダム培養が必ず一様になる」とは言わない（小さな系ではそもそも $W$ の取りうる値が少ない、という別の話）。**大きな培養面**では $|W|\sim\sqrt{N}$ 程度のねじれが初期から出やすく、**一様背景としての $W=0$ に落ちる確率は小さい**、という方が実験のスケール感に合う。

まとめると、一様にならない理由は層になっている。

```text
(1) 統計：広い系では P(W≠0) が大きく、全体ねじれ W=0 が稀
(2) 2 次元动力学：欠陥・ドメインの粗視化とピン止めで複数パッチが残る
(3) 実験要因：増殖・不均一・有限時間（有効モデル外だが相補的）
```

#### 2 つの問いを一文ずつ結ぶ

| 問い | このメモでの答え（定性的） |
|:---|:---|
| なぜ長さ 8 程度のパッチか | 格子 1 サイト $\approx$ 1 細胞とすると、**線形安定性の最短波長 $\lambda_\phi\gtrsim 8$** が、一様配向パッチの **下限スケール**を与える。観測 $L_{\rm obs}\sim 8$ は、粗視化・ピン止めでその付近で止まった可能性が高い。 |
| なぜ一様にならないか | 培養面が大きいと **$P(W=0)\sim 1/\sqrt{N}$** で全体ねじれなしは稀。加えて 2 次元では **複数ドメイン・欠陥**が残り、完全一様化は一般に期待しない。 |

#### 注意（モデルの限界）

- 細胞密度、接触抑制、走化性、分裂は式に入っていない。**配向の粗視化**だけを切り取った有効記述である。
- 「8」は **無次元のサイト数**；実際の $\mu$m 換算には細胞長・間隔のキャリブレーションが要る。
- パッチ長が 8 **よりずっと大きい**場合は、$\lambda_\phi\sim 2\sqrt{N}$ や粗視化則 $L(t)\sim\sqrt{t}$、ピン止め $L_{\rm pin}\sim K/F_{\rm pin}$ など、下の分類に従って別メカニズムを検討する。

実験データから切り分ける手順は、次節以降の分類（観測時間・ピン止め・ノイズ・クエンチ）と、巻き数・卓越波長の測定を組み合わせる。

次に、サイズが何で決まっているかを分類する。

### 観測時間で止まって見える場合

粗視化がまだ続いているが遅いだけなら

```math
L_{\rm obs} \sim \sqrt{\frac{A t_{\rm obs}}{\log(A t_{\rm obs})}}
```

または大づかみに

```math
L_{\rm obs} \sim \sqrt{A t_{\rm obs}}
```

で見積もる。長く待つと $L_{\rm obs}$ はさらに大きくなる。

### ピン止めで止まる場合

渦対の典型的な引力は距離 $L$ に対して

```math
F_{\rm vortex} \sim \frac{K}{L}
```

と見積もれる。ピン止め力を $F_{\rm pin}$ とすると、停止条件は

```math
\frac{K}{L_{\rm pin}} \sim F_{\rm pin}
```

なので

```math
L_{\rm pin} \sim \frac{K}{F_{\rm pin}}
```

となる。相互作用が強いほど大きく粗視化し、ピン止めが強いほど小さいサイズで凍結する。

### ノイズで局所最小から脱出できる場合

有効温度や外乱がある場合、局所最小からの脱出時間は

```math
\tau_{\rm escape}
\sim
\exp\left(\frac{\Delta E}{T_{\rm eff}}\right)
```

で見積もれる。観測時間内に脱出できない障壁を持つ状態が凍結して見える。

### クエンチ速度で初期欠陥密度が決まる場合

相互作用や秩序パラメータを急に立ち上げる実験では、Kibble-Zurek 的に初期ドメインサイズがクエンチ速度で決まる場合がある。ゆっくり準備するほど初期欠陥密度が小さく、最終的な領域サイズも大きくなりやすい。

Kibble-Zurek 的とは、相転移や秩序化を有限の速さで通過すると、系が完全には平衡状態に追随できず、その時点で凍結した相関長によって初期ドメインサイズや欠陥密度が決まる、という考え方である。

相転移点の近くでは緩和時間が長くなる。これは critical slowing down と呼ばれる。外部パラメータを有限速度で変えると、ある時点から系は平衡に追随できなくなり、その時点の相関長が初期ドメインサイズの目安になる。

```math
L_{\rm KZ}
\sim
\xi(\hat{t})
```

ここで $\hat{t}$ は平衡に追随できなくなる時刻、$\xi$ は相関長である。模式的には

```text
速いクエンチ -> 小さいドメイン、多い欠陥
遅いクエンチ -> 大きいドメイン、少ない欠陥
```

となる。

今回の離散位相拡散モデルそのものに、必ず Kibble-Zurek 則がそのまま当てはまるとは限らない。ただし、実験で相互作用や秩序パラメータを有限時間で立ち上げている場合、初期にできる二倍角 $2\phi$ のドメインサイズや欠陥密度を決める候補メカニズムとして考えられる。

実験データから逆に見積もる場合は、次の順番が実用的である。

```text
1. 二倍角 2 phi の欠陥密度 rho_defect を測る
2. L_obs ~ rho_defect^(-1/2) を計算する
3. L(t) の時間依存性を見る
4. sqrt(t) または sqrt(t/log t) 的に伸びるか、飽和するかを判定する
5. 飽和する場合は L_pin ~ K/F_pin で有効ピン止め力を推定する
```

## 背景：巻き数・主値はいつ・なぜ使うか

このメモで使っている **主値**・**$\operatorname{wrap}$**・**巻き数（ねじれの整数）** は、単一の人が一度に「発明」した道具ではなく、**複素解析・位相の周期姓・トポロジー**の議論が、のちに **位相場・同期・液晶・欠陥物理** に引き継がれたものである。以下は「誰が最初か」より **どんな問題で標準装備になったか** の短い背景である。

### 主値（principal value）と $\operatorname{wrap}$

**何をしているか**  
角度や位相は $2\pi$ 周期なので、測定値・計算値は $\alpha+2\pi n$ の無数通りに書ける。**主値**は、そのうち代表区間（このメモでは $(-\pi,\pi]$）に入る1つを選ぶ約束である。$\operatorname{wrap}$ や $\operatorname{Arg}(z)$、$\operatorname{atan2}$ は同じ操作の実装違いである。

**いつ必要になるか**

- **複素対数・偏角**（$\log z$、$\operatorname{Arg} z$）で枝を切るとき（多価関数を1価にする **branch cut**）。
- **信号処理・画像**の **位相アンラップ**（wrapped phase から連続位相を復元する／その逆）。
- **離散格子**で隣接差を足し合わせるとき、各ステップで「最短の角差」に直す（本メモの $\Delta_i$）。

**歴史のざっくりした位置づけ**  
19世紀の複素関数論（Cauchy 以降の対数・積分の主値、Riemann 面の考え方）で体系化された。現代の数値計算では $\operatorname{atan2}(y,x)$ が偏角の主値を返す標準 API になっている。**「発明者が1人」というより、解析の標準作法**として定着した概念である。

### 巻き数（winding number）・ねじれ

**何をしているか**  
1次元では、局所角差をリング上で足して **一周で何回ねじれたか** を整数で数える（本メモの $W$ や $\phi$ の整数 $m$）。2次元では、位相場の **渦（vortex）** のトポロジカル荷が同族の量になる。周期境界では整数に量子化され、**大域のねじれは位相すべりがない限り変わりにくい**。

**いつ必要になるか**

| 文脈 | 典型例 |
|:---|:---|
| **トポロジー・複素解析** | 曲線が原点の周りを何回回るか（指数・指標 $n$） |
| **統計力学・凝縮系** | XY 模型、超流動ヘリウム、KT 転移（渦の対消滅） |
| **軟物質・液晶** | ネマティックの向き場、$\phi\equiv\phi+\pi$、線欠陥・点欠陥 |
| **非線形波・同期** | Kuramoto 振子鎖、位相拡散、ドメイン壁 |
| **生体・材料** | DNA のねじれ、ポリマー、配向パターンのドメイン |

**歴史のざっくりした位置づけ**  
「曲線の回転数」は19世紀末から20世紀初頭のトポロジー（Poincaré らの指数・ホモトピー）と結びついた。物理学では **超流動の渦線**、**XY 模型**（Kosterlitz–Thouless）、**液晶の向き場** で「整数のねじれ・渦荷」が実験・理論の中心になった。本メモの $\sin\bigl((2\phi_j)-(2\phi_i)\bigr)$ は **ネマティック**（$\pi$ 周期）側の位相場の例である。

### 本メモの議論との対応

```text
主値・wrap     :  周期変数の「差」と「足し算」を数値的に一貫させる
巻き数 W, m    :  周期境界リングの大域トポロジー（初期条件の統計・位相すべり）
ガウス型 P(W)  :  多くの局所差の和（ランダムウォーク）の中心極限
線形安定 λ>8  :  一様ねじれ背景の短波長不安定（波数選択の下限）
```

紡錘形細胞培養のパッチ長など **実験スケール** を読むときは、これらが **厳密に同じ模型** だと決めつけず、**配向場の粗視化・欠陥・ピン止め** の有効記述として使う、という立場が安全である（「紡錘形細胞培養」の節）。

### さらに読むときの入口

このメモ末尾の文献が、そのまま入り口になる。

- **主値・位相・欠陥の教科書的整理:** Chaikin & Lubensky；液晶・トポロジーなら Kleman & Lavrentovich
- **パターン形成・線形安定・波数選択:** Cross & Greenside
- **2次元粗視化・渦:** Bray (1994)；Rutenberg & Bray (1995)
- **KT・渦の物理:** 統計力学の XY 模型の標準テキスト（上記 Cross & Greenside の該当章など）

## 関連する文献

### Cross & Greenside (2009)

M. Cross and H. Greenside,
Pattern Formation and Dynamics in Nonequilibrium Systems,
Cambridge University Press, 2009.

今回の離散リングの議論そのものではないが、以下の概念の背景として有用である。

- 線形安定性
- 波数選択
- Eckhaus instability
- phase dynamics
- defects

特に

- Chapter 6.4.2: Eckhaus instability
- Chapter 6.4.3: Phase dynamics

が、位相拡散係数の符号による安定性判定に対応する。

## 2次元粗視化・欠陥・ピン止めに関する文献

### Bray (1994)

A. J. Bray,
“Theory of phase-ordering kinetics,”
Advances in Physics 43, 357-459 (1994).
https://doi.org/10.1080/00018739400101505

相分離、粗視化、欠陥密度、領域サイズ $L(t)$、スケーリング則を包括的に扱うレビューである。2次元XY模型の渦消滅や、領域サイズ成長則の背景を見るための基本文献。

### Yurke et al. (1993)

B. Yurke, A. N. Pargellis, T. Kovacs, and D. A. Huse,
“Coarsening dynamics of the XY model,”
Physical Review E 47, 1525 (1993).
https://doi.org/10.1103/PhysRevE.47.1525

2次元XY模型の粗視化ダイナミクスを扱う。渦密度、渦対消滅、長さスケールの時間発展に関する数値・実験寄りの文献。

### Rutenberg & Bray (1995)

A. D. Rutenberg and A. J. Bray,
“Phase ordering of two-dimensional XY systems below the Kosterlitz-Thouless transition temperature,”
Physical Review E 51, R1641 (1995).
https://doi.org/10.1103/PhysRevE.51.R1641

2次元XY系の相秩序化を扱い、渦の有無や対数補正を含む粗視化長の議論に近い。

### Corberi, Lippiello & Zannetti (2015)

F. Corberi, E. Lippiello, and M. Zannetti,
“Coarsening dynamics in disordered systems,”
Comptes Rendus Physique 16, 332-343 (2015).
https://doi.org/10.1016/j.crhy.2015.01.002

不純物、ランダム場、ピン止めなどによって粗視化が遅くなる、または実験時間内で凍結して見える場合のレビュー。局所最小やピン止めによるサイズ決定を考える際に有用。

### del Campo & Zurek (2014)

A. del Campo and W. H. Zurek,
“Universality of phase transition dynamics: Topological defects from symmetry breaking,”
International Journal of Modern Physics A 29, 1430018 (2014).
https://doi.org/10.1142/S0217751X1430018X

Kibble-Zurek機構のレビュー。クエンチ速度から初期欠陥密度やドメインサイズを見積もる議論に対応する。

### Chaikin & Lubensky

P. M. Chaikin and T. C. Lubensky,
Principles of Condensed Matter Physics,
Cambridge University Press.

XY模型、KT転移、渦、欠陥、相関長の物理的説明に強い教科書。

### Kleman & Lavrentovich

M. Kleman and O. D. Lavrentovich,
Soft Matter Physics: An Introduction,
Springer.

液晶・ネマチック欠陥の教科書。今回の $\sin\bigl((2\phi_j)-(2\phi_i)\bigr)$ は $\phi$ と $\phi + \pi$ を同一視するため、ネマチック的な欠陥の解釈に役立つ。

## 記号一覧（変数表）

本メモで繰り返し出る量を用途別に整理した。複数の意味を持つ記号は、下の「同一記号の対照」で重複を明示してある。

### 格子・時間

| 記号 | 意味 |
| :--- | :--- |
| $N$ | 1次元格子のサイト数。離散フーリエの和の上限でも同じ。 |
| $i,\,j$ | 格子点の添字（最近接なら $j=i\pm1$）。 |
| $t$ | 連続時間。 |
| $\Delta t,\,T$ | 数値積分の時間刻み、シミュレーション総時間。 |

### 位相・順序変数・相互作用

| 記号 | 意味 |
| :--- | :--- |
| $\phi_i$ | サイト $i$ の矢印角度（$2\pi$ 周期性。主値は多くの図で $(-\pi,\pi]$）。 |
| $2\phi_i$ | 二倍角（ネマティック配向の位相）。相互作用は常に二倍角差を通じて入る。 |
| $(2\phi_j)-(2\phi_i)$ | 隣接サイト間の二倍角差（結合に入る基本組合せ）。 |
| $A$ | 相互作用の強さ（結合エネルギー・トルクの係数）。数値章ではしばしば $A=1$（またはコード中の `a`）に正規化。 |
| $E$ | 全エネルギー $-\frac{A}{2}\sum_{\langle i,j\rangle}\cos\bigl((2\phi_i)-(2\phi_j)\bigr)$。 |
| $p_i$ | 極性順序の複素表示 $p_i=e^{i\phi_i}=a_i+i b_i$（$|p_i|=1$）。 |
| $a_i,\,b_i$ | $p_i$ の実部・虚部。 |
| $\bar{p}_i$ | $p_i$ の複素共役。 |
| $q_i$ | ネマティック順序の複素表示 $q_i=e^{i(2\phi_i)}=p_i^2$（サイトごとの複素数）。 |
| $z,\,x,\,y,\,r$ | ミニチュートリアルでの任意の複素数 $z=x+iy$ とその極形式の半径 $r$。 |
| $\alpha,\,\beta$ | ミニチュートリアルでの任意の偏角（掛け算の例など）。 |
| $\varphi$ | $\operatorname{Arg}$ の説明用の偏角（$\phi_i$ とは別のダミー）。 |

### 一様ねじれ・線形安定性

| 記号 | 意味 |
| :--- | :--- |
| $\phi_0$ | 一様ねじれの位相オフセット。 |
| $\delta$ | 一様ねじれ $\phi_i=\phi_0+\delta i$ における、$\phi$ のサイトあたりの空間勾配（ラジアン／サイト）。$\delta=2\pi m/N$ など。 |
| $\delta_{2\phi}$ | 隣接二倍角差。一様背景では $\delta_{2\phi}=(2\phi_{i+1})-(2\phi_i)=2\delta$。固定境界の節では $\Delta_{\rm B}^{(2)}/(N-1)$ の目安としても現れる。 |
| $\eta_i(t)$ | 一様ねじれ周りの実摂動。 |
| $\sigma(k)$ | 波数 $k$ のモードの線形成長率（dispersion relation）。 |
| $k$ | 摂動の波数（離散フーリエモード）。 |
| $\eta_k$ | 摂動 $\eta_i(t)$ の空間フーリエモード振幅（$\eta_i=\eta_k e^{\sigma t}e^{iki}$ など）。 |
| $m$ | **（ねじれ）** 周期境界で $\phi$ がリング一周で何回転するかの整数巻き数。$\delta=2\pi m/N$、$W=2m$。 |
| $\lambda_\phi$ | $\phi$ の矢印が空間的に1回転するのに要するサイト数の目安（定義の節に依存して $N/|m|$ または $2N/|W|$）。 |

### 巻き数・分布・波数（1次元）

| 記号 | 意味 |
| :--- | :--- |
| $W$ | **（巻き数）** 二倍角 $2\phi$ がリング一周で何回転するかの整数（$\sum_i\Delta_i=2\pi W$ など）。$W=2m$。 |
| $\Delta_i$ | 巻き数の定義に使う局所的な位相増分（$\operatorname{wrap}$ を二重にかけた量）。$\phi_i$ 一様ランダムなら周辺は $(-\pi,\pi]$ 上の一様、$\mathrm{Var}(\Delta_i)=\pi^2/3$。 |
| $P_N(W)$ | 初期巻き数 $W$ の（経験的または近似）分布。 |
| $Z_N$ | $P_N(W)$ の規格化定数。 |
| $C$ | ガウス近似 $\propto\exp(-CW^2/N)$ の指数係数。$\sigma_W^2=N/(2C)$；$\Delta_i$ 一様からは $C\approx 6$。$CW^2/N\sim 1$ の尾の目安では $C\sim 1$ も使う（別スケール）。 |
| $\sigma_W$ | 巻き数分布の RMS 幅。$\phi_i$ 一様なら $\sigma_W=\sqrt{N/12}\approx 0.29\sqrt{N}$；$CW^2/N\sim 1$ の $|W|$ スケールは $\sim\sqrt{N}$。 |
| $k_W,\,k_{\rm typical}$ | 巻き数 $W$ に対応する波数 $2\pi W/N$、および典型的な波数の目安。 |
| $\lambda_{2\phi}$ | 二倍角場の空間繰り返しの波長目安 $N/|W|$。 |

### 境界（固定端）

| 記号 | 意味 |
| :--- | :--- |
| $\phi_{\rm L},\,\phi_{\rm R}$ | 左端・右端で固定される角度。 |
| $\Delta\phi_{\rm B}$ | 境界で与えられた $\phi$ の差 $\phi_{\rm R}-\phi_{\rm L}$。 |
| $\Delta_{\rm B}^{(2)}$ | 二倍角で見た有効境界差 $\operatorname{wrap}\bigl((2\phi_{\rm R})-(2\phi_{\rm L})\bigr)$。 |
| $\delta_\phi$ | 固定境界の一様近似での、$\phi$ のサイトあたり勾配の目安（$\Delta_{\rm B}^{(2)}/(2(N-1))$）。 |

### フーリエ（信号処理）

| 記号 | 意味 |
| :--- | :--- |
| $z(x),\,z_n$ | フーリエする複素場（連続・離散）。ネマティックなら多くの例で $e^{i(2\phi)}$ に相当。 |
| $Z(k),\,Z_m$ | 連続・離散フーリエ変換係数（巻き数の規格化 $Z_N$ とは別用途）。 |
| $P_m$ | 離散パワースペクトル $|Z_m|^2$。 |
| $k_{\rm peak}$ | $\exp(i(2\phi))$ のパワースペクトルで最大になる非ゼロのフーリエピーク番号。トポロジカル巻き数 $W$ とは区別する。 |
| $n$ | 離散和 $\sum_{n=0}^{N-1}$ の空間インデックス。 |
| $m$ | **（フーリエ）** 離散フーリエのモード番号 $Z_m$ の $m$（$0\le m\le N-1$）。ねじれの整数 $m$ とは別用途。 |

### 2次元・粗視化・実験見積もり

| 記号 | 意味 |
| :--- | :--- |
| $k_x,\,k_y$ | 正方格子に対する平面波状位相の波数成分。 |
| $\Delta_x,\,\Delta_y$ | 2次元線形化で出る、格子方向の離散作用素（摂動の空間結合）。 |
| $\lambda_x,\,\lambda_y,\,\lambda_{\rm diag,min}$ | 軸方向・斜め方向の最短安定波長の目安。 |
| $L(t),\,L_{\rm box},\,L_{\rm obs},\,L_{\rm pin},\,L_{\rm KZ}$ | 粗視化長、系の箱サイズ、観測で得た特徴長（紡錘形培養の配向パッチ長など；1 細胞 $\approx$ 1 サイトと読めばサイト数）、ピン止めで飽和する長さ、Kibble–Zurek 的なドメインサイズ目安。 |
| $\rho_v(t),\,\rho_{\rm defect}$ | 渦密度、欠陥密度。 |
| $F_{\rm vortex},\,F_{\rm pin}$ | 渦対の引力の目安、ピン止め力。 |
| $K$ | 渦相互作用の強さの目安（有効剛性）。 |
| $\tau_{\rm escape}$ | ノイズ下で局所最小から脱出する時間の目安。 |
| $\Delta E,\,T_{\rm eff}$ | 局所最小間の有効障壁高さ、有効温度（外乱の強さの代理）。 |
| $\hat{t},\,\xi$ | クエンチ問題で平衡に追随できなくなる時刻、相関長。 |

### 演算子・補助記号

| 記号 | 意味 |
| :--- | :--- |
| $\sum_{\langle i,j\rangle}$ | 最近接結合の和（各結合を一度ずつ）。 |
| $\operatorname{Im},\,\operatorname{Re},\,\operatorname{Arg}$ | 虚部、実部、偏角（主値）。 |
| $\operatorname{wrap}(\alpha)$ | 角度 $\alpha$ を数式上の代表区間 $(-\pi,\pi]$ へ折り返す写像。Python 実装では端点だけ異なる $[-\pi,\pi)$ を使う。 |
| $\operatorname{atan2}(y,x)$ | 二引数逆正接（象限付き偏角）。 |
| $\Omega_i$ | 成分方程式の導出で用いる右辺のまとまり（角速度に比例する量）。 |

### 同一記号の対照（重複チェック）

| 記号 | 用法の整理 |
| :--- | :--- |
| $i$ | **虚数単位**（$e^{i\phi}$）と**格子番号**（$\phi_i$）の両方に使う。式の並びで紛らわしいときは、格子番号を $j,k$ 側に寄せるか成分表示に切り替える。 |
| $j$ | **隣接サイト**の添字と、Python の**虚数単位** `1j`（本文の数値例）で別物。 |
| $m$ | **ねじれの整数巻き数**（$\phi$ がリングで何回転するか）と、**離散フーリエのモード番号** $Z_m$。定義域も意味も異なる。 |
| $q_i$ | **（秩序変数）** 各サイトのネマティック複素表示 $q_i=e^{i(2\phi_i)}$。連続場では $q(\mathbf{x})=e^{i(2\phi(\mathbf{x}))}$。巻き数 $W$ とは別記号。 |
| $\sigma$ | **$\sigma(k)$**（dispersion の成長率）と **$\sigma_W$**（巻き数分布の幅）。ギリシャ文字は同じでも別量。 |
| $z$ | チュートリアルでの**任意の複素数**と、**場の値** $z_n$ や $z(x)$。 |
| $\delta,\,\delta_{2\phi},\,\delta_\phi$ | それぞれ $\phi$ の一様勾配、隣接二倍角差、固定境界での $\phi$ 勾配の目安。関係は一様ねじれで $\delta_{2\phi}=2\delta$、固定境界の近似で $\delta_\phi=\delta_{2\phi}/2$。 |
| $n$ | **$\alpha+2\pi n$** の整数 $n\in\mathbb{Z}$ と、**離散フーリエの空間インデックス** $z_n$。 |
| $a$ | **相互作用の数値正規化**（$a=1$）と、**$p_i$ の実部** $a_i$。後者は常に添字付き。 |
| $Z$ | **$Z_N$**（巻き数分布の規格化定数）と **$Z_m,\,Z(k)$**（フーリエ係数）。添字・引数で区別する。 |
| $\Delta$ | **$\Delta_i$**（局所巻き数用の増分）、**$\Delta\phi_{\rm B}$**（境界の $\phi$ 差）、**$\Delta_{\rm B}^{(2)}$**（二倍角の境界差）、**$\Delta_x,\,\Delta_y$**（2次元の離散作用素）、**$\Delta E$**（脱出障壁）など、下付き・上付きで別物。 |
