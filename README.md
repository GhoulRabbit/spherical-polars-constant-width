# Spherical polars and the volume of bodies of constant width

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/spherical-polars-constant-width/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/spherical-polars-constant-width/) · [Version 1.0](https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v1.0)

[VERIFICATION.md](VERIFICATION.md) · [checks.txt](checks.txt) · [verify.py](verify.py)

For Schramm's Problem 2, we raise the lower bound on the limiting minimum volume radius of bodies of width two from **0.85607 to 0.86328840**. For the illumination number of constant-width bodies, we lower the upper bound on the exponential base from **1.18468 to 1.17741089**. The exact limiting radius remains open.

The link between these two bounds is a function $p(t)$ determined by the conic intrinsic volumes of self-dual cones. It gives the limiting minimum volumes of intersections of Euclidean balls for all radii. Conversely, these volumes recover the entire function $p$.

## Schramm's Problem 2

Let $\kappa_n$ be the volume of the unit Euclidean ball. A convex body has constant width two if the two supporting hyperplanes orthogonal to any fixed direction have distance two. Put $r_n=\inf_K (|K|/\kappa_n)^{1/n}$ over all such bodies in $\mathbb R^n$.

Oded Schramm, [*On the volume of sets having constant width*](https://doi.org/10.1007/BF02765037), *Israel Journal of Mathematics* **63** (1988), 178–182, [p. 181, Problem 2](https://scispace.com/pdf/on-the-volume-of-sets-having-constant-width-19y7xh7284.pdf#page=4), asks “Show that $\lim_{n\to\infty}r_n$ exists and compute it.” The separate Problem 1 asks about monotonicity in the dimension.

**中文原题**　Schramm 1988 年论文第 181 页问题 2。令 $r_n$ 为 $\mathbb R^n$ 中所有宽度为 2 的等宽凸体的最小等体积球半径。证明 $\lim_{n\to\infty}r_n$ 存在，并求出它的值。问题 1 另问该序列是否单调递减。

**本稿进展**　已有工作证明了极限存在。本稿将极限的下界从 $0.85607$ 提高到 $0.86328840$，并给出自对偶锥、球面极体与欧氏等球交集之间的双向公式。另将 $k$ 维自对偶锥的内蕴体积分布方差下界从 $k/6$ 提高到 $29k/150$。低阶内蕴体积的首项由平均二维投影面积决定。文中还给出等宽体与其镜像的混合体积在全部重数上的渐近最大值。对每一维，体积还满足 $r_n^n\ge\sqrt{37817/54648}\,r_\infty^n$。等宽凸体照明数的指数底数上界由 $1.18468$ 改进到 $1.17741089$。精确极限值及问题 1 均未在本稿解决。

## Theorems and notation

Write $P_n(c,a)$ for the infimum of the normalized area of an intersection of caps $\langle x,u\rangle\ge a$ on the unit sphere in $\mathbb R^n$. The centers $u$ form a nonempty compact set with pairwise inner products at least $c$. For $1\le t<\infty$ define

$$
p(t)=\lim_{n\to\infty} P_n(1-1/t,0)^{1/n}.
$$

Let $D_n(R)$ be the infimum of the volume radius of the intersection of balls of radius $R$ with a nonempty compact set of centers of diameter at most two in $\mathbb R^n$. Write $D(R)=\lim_nD_n(R)$. Theorem 1.1 proves existence of these limits and the following identities.

* For a closed convex cone $C$, set $C^+=\{y:\langle y,x\rangle\ge0\ \forall x\in C\}$ and $\mathcal W_C(h)=\sum_{j=0}^k v_j(C)h^j$, where $v_j$ are conic intrinsic volumes. Then

$$
p(t)=\inf_{k\ge1,\ C=C^+\subset\mathbb R^k}\mathcal W_C(\sqrt{1-1/t})^{1/k}.
$$

* For $0<c<1$, $0<a<\sqrt c$ and $d=1-c$,

$$
\lim_{n\to\infty}P_n(c,a)^{1/n}
=\max_{1\le t\le(1-a^2)/d}p(t)\sqrt{\frac{1-a^2-dt}{1-dt}}.
$$

* For $R>\sqrt2$ and $t\ge1$ the two profiles determine one another,

$$
D(R)=\max_{1\le u\le R^2/2}\sqrt{R^2-2u}\,p(u),
\qquad
p(t)=\inf_{R>\sqrt{2t}}\frac{D(R)}{\sqrt{R^2-2t}} .
$$

The other radii satisfy $D(R)=0$ for $0<R\le\sqrt2$. In particular $D(2)=r_\infty$. Taking $a=c$ and $a=0$ gives the acute and obtuse regimes of the spherical Blaschke–Lebesgue problem.

**Theorems 1.2 and 1.3** give the finite-dimensional comparison and the two numerical bounds. Write $I_n$ for the supremum of the illumination numbers of constant-width bodies in $\mathbb R^n$. Then

$$
0.86328840<r_\infty\le0.89071159,\qquad
r_n^n\ge\sqrt{37817/54648}\,r_\infty^n,
$$

$$
I_n=O(n^{3/2}\log(n+1)\,p(2)^{-n}),\qquad 1/p(2)<1.17741089.
$$

The upper bound on $r_\infty$ is the construction of Arman, Bondarenko, Nazarov, Prymak and Radchenko. The common lower estimate for $p$ in the two applications uses $s=1/(2t-1)$ and $0<s\le\sqrt{47}/10$.

$$
p(t)\ge\frac{(1-s^2)^{19/135}}{\sqrt{1+s}}
 \exp\left(-\frac{7s^2}{270}-\frac{s^4}{280}+\frac{1-(1-s)^8(1+8s)}{34560}\right).
$$

Take $s=6831/10000$ for volume and $s=1/3$ for illumination. The scalar comparison is proved in [Section 10.4](paper.pdf#page=33). The [verification program](verify.py) checks the polynomial coefficients and both strict comparisons with rational arithmetic.

**Theorem 8.1** determines the limits of the minimum normalized intrinsic volume radii of degree $j$ whenever $j/n\to\theta\in[0,1]$. The transform uses the outer parallel volumes $D(2+\rho)$. It includes the endpoints $1$ at $\theta=0$ and $r_\infty$ at $\theta=1$.

**Theorem 1.4** gives a variance bound for every closed convex cone $C$ in $\mathbb R^k$. Let $\mathbb P(J=j)=v_j(C)$, let $A_C$ be the expected derivative of the metric projection at a standard Gaussian point, and set $a=\operatorname{tr}(A_C-A_C^2)$. Then

$$
\operatorname{Var}J \ge a-\frac{k}{6}\big(\sqrt{1+4a/k}-1\big),
\qquad
\operatorname{Var}J \ge \frac{29}{150}k \quad\text{if }C=C^+.
$$

The first estimate improves $2a/3$ for $a>0$. The second raises the self-dual bound from $k/6$ to $29k/150$. The orthant gives $k/4$. In [Section 9](paper.pdf#page=23) the Gaussian coefficients of a Hessian are symmetric in all indices. Pairing four indices in three ways makes it possible to bound the error of affine approximation in terms of its linear part.

**Theorems 1.5–1.7** link projection areas and reflected mixed volumes to the same extremal conic variance. Put

$$
\nu_*=\inf_{k\ge1,\ C=C^+\subset\mathbb R^k}\frac{\operatorname{Var}J}{k},\qquad
\beta=\frac14-\frac{\nu_*}{2},\qquad \gamma=1-2\beta.
$$

Then $1/8\le\beta\le23/150$. If $a_j=V_j(K)/V_j(B^n)$ for a body $K$ of width two and $b_K=(n-1)(1-a_2)/2$, then uniformly along sequences with $2\le j=o(n)$,

$$
-\log a_j=(b_K+o(1))\frac{j(j-1)}{n},\qquad
\max_K b_K\longrightarrow\beta.
$$

Here $a_2$ is the mean area of an orthogonal projection on a two-plane divided by $\pi$. In particular, if $d_{n,j}=\min_K a_j^{1/j}$, then $1-d_{n,j}\sim\beta(j-1)/n$. The limiting curve in Theorem 8.1 has right derivative $-\beta$ at zero. The same constant determines the first correction in $D(R)=R-1-\beta/(R-1)+O(R^{-2})$.

Write $x=(2j-n)/\sqrt n$ and $v=\min(1,\max(\gamma,x^2))$. Uniformly over **all** multiplicities $0\le j\le n$,

$$
\max_K\frac{V(K[j],(-K)[n-j])}{\kappa_n}=
v^{-1/2}\exp\!\big((1-1/v)x^2/2\big)+o(1).
$$

The denominator is the volume of $(K-K)/2$. The central maximum tends to $\gamma^{-1/2}$. For $|x|\ge1$ the ball is asymptotically optimal. [Section 11](paper.pdf#page=37) proves a uniform expansion of parallel volumes, a central limit theorem and the local ratio estimate used here.

## Earlier work and scope

Two presentations document the related questions. In a [July 2025 talk at the Max Planck Institute for Mathematics](https://www.mpim-bonn.mpg.de/node/14387/index.html), Andriy Bondarenko described exponential separation in volume from the unit ball. At [Algebraic and Geometric Methods of Analysis 2023, Section A](https://imath.kiev.ua/~topology/conf/agma2023/contents/en/program.php), Andriy Prymak discussed the same constant-width illumination number and Schramm's upper bound on [PDF page 23 of his slides](https://imath.kiev.ua/~topology/conf/agma2023/contents/slides/prymak/prymak.pdf#page=23). Schramm's original Problem 2 above asks for the exact volume-radius limit.

* [Arman, Bondarenko, Nazarov, Prymak and Radchenko, Remark 1 and Claim 6](https://arxiv.org/abs/2405.18501) give the upper construction. [Hall, Prymak and Sujsuntinukul, Theorem 1.1](https://arxiv.org/abs/2606.30960v2) give spherical bounds. [Radchenko](https://hexagonmath.org/2612.02091v1) gives the sharp solid angle at a right angle.
* [Nazarov Problems N122, curated by Ivanisvili, fixed manuscript](https://github.com/paatai/nazarov-problems/blob/707e85bf90573c06d81d9ef7c9feb257b1cc33f6/paper/constant-width-minimal-volume/main.pdf) contains convergence, including the spherical width limits. [Eriksson, 26 December, v1, Theorems 1 and 6](https://airr.science/papers/ARR-2026-6ZP38XJ71V8SEVX8/ARR-2026-6ZP38XJ71V8SEVX8-v1.pdf) gives convergence, an analytic variational formula, the $0.85607$ bound and the finite-dimensional factor $1/\sqrt2$. His Proposition 8 and Corollary 9 give the one-dimensional extremum and single-parameter criterion.
* [Pullagurla, Theorem 2](https://doi.org/10.5281/zenodo.24733815) gives the earlier illumination base $1.20399724\ldots$. The later [Hexagon 2612.08201v3, p. 32, Theorem 15](https://hexagonmath.org/pdf/2612.08201v3#page=32), by Alexander Kolpakov, gives $1.18468$ for illumination and Borsuk partitions. The new estimate here applies to illumination. The conic polynomial is the [McCoy–Tropp Wills functional](https://arxiv.org/abs/1308.5265). [Kabluchko, Propositions 5.3 and 5.12](https://arxiv.org/abs/2611.39126v1) gives the variance bound $2a/3$ and gives $A_C=I/2$ in the self-dual case. Our Theorem 1.4 improves these lower estimates. Section 10 controls the generating function on a positive interval. For the maximum of the conic variance see [Kabluchko, Theorem 1.3 and Corollary 1.7](https://arxiv.org/abs/2612.27645).

The [N122 working notes, line 61](https://github.com/paatai/nazarov-problems/blob/57ef9bd7f276a213618235e6f058e9435a0f9268/targets/constant-width-minimal/SKETCH.md#L61) and [line 93](https://github.com/paatai/nazarov-problems/blob/57ef9bd7f276a213618235e6f058e9435a0f9268/targets/constant-width-minimal/SKETCH.md#L93) already state the conjecture that $\mathcal W_C(h)\ge((1+h)/2)^k$ for every self-dual cone and $0\le h\le1$. In [Section 12](paper.pdf#page=45) we prove its equivalence at each interior parameter to the sharp integral inequality and to the corresponding sharp spherical polar rate. The exact Euclidean limit would follow from the conjecture at one specific parameter.

The new reduction constructs a self-dual cone in one extra dimension from a product of convex potentials. A converse construction uses centers on one latitude. The numerical improvement comes from a Gaussian interpolation whose variances are chosen in the eigenbasis of a mean Hessian. A related equal-variance projection estimate appears in [the note on Borsuk partitions curated by Prymak, equation (33)](https://prymak.net/aiomn/2610-02v1.pdf#page=12). Here the coordinate variances are chosen separately to exploit the spectral interval in each column.

**Search terms**　Schramm Problem 2, high-dimensional Blaschke–Lebesgue problem, minimum volume of constant-width bodies, spherical polars, illumination number, self-dual cone, conic intrinsic volumes, Wills functional, mixed volumes with a reflection, mean projection area, 等宽体最小体积，等宽凸体照明数，球面布拉施克–勒贝格问题，球面极体，自对偶锥，锥内蕴体积，平均投影面积，镜像混合体积。

## Reproduction

Compile `paper.tex` with Times New Roman and TeX Gyre Termes Math installed. Run `xelatex -interaction=nonstopmode -halt-on-error paper.tex` three times. Run `python verify.py` with Python 3.11 or later. It uses only the standard library. The paper contains the proofs. The program checks rational comparisons and selected examples. No formal certification or external review is claimed.

## 球面极体与等宽凸体的体积

Schramm 1988 年问题 2 询问宽度为 2 的等宽凸体在高维下的最小等体积球半径是否收敛以及极限的精确值。已有工作证明收敛。本稿把下界从 0.85607 提高到 0.86328840，上界仍为 0.89071159。球面极体与等半径球交集的双向公式还把等宽凸体照明数的指数底数上界从 1.18468 降到 1.17741089。对 k 维自对偶锥，内蕴体积分布的方差下界从 k/6 提高到 29k/150。文中给出低阶内蕴体积与平均二维投影面积的关系，并求出等宽体与镜像的混合体积在全部重数下的渐近最大值。

## Citation

Zirun Nie. Spherical polars and the volume of bodies of constant width. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@unpublished{Nie2026SphericalPolars,
  author = {Nie, Zirun},
  title = {Spherical polars and the volume of bodies of constant width},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v1.0}
}
```
