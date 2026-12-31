# Spherical polars and the volume of bodies of constant width

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/spherical-polars-constant-width/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/spherical-polars-constant-width/) · [Version 2.0](https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v1.0)

In the spherical Blaschke–Lebesgue problem a right angle is a strict local minimum of volume precisely in ambient dimensions at least seven. For Schramm’s Problem 2 the limiting volume-radius lower bound rises to 0.86328840.

## Problem and results

How does the minimum volume of a spherical body of constant width change at a right angle? In which dimensions is this width a local minimum? What is the limiting minimum volume radius for Euclidean bodies of width two?

The two one-sided first variations at width π/2 are computed in every ambient dimension n ≥ 3. For n ≥ 7, decreasing the width slightly increases the minimum spherical volume. For n from three through six it decreases the minimum. In all n ≥ 1250, width arccos(1/256) has a larger minimum than π/2.

Relative to the cap of the same width, the radius has a strict local minimum at π/2 for every n ≥ 3. The limiting relative radius is minimized uniquely there, at 1/√2. Convergence is uniform over all spherical widths. The two limiting branches are strictly increasing and strictly concave in the absolute cosine of the width.

The limiting minimum volume radius lies between 0.86328840 and 0.89071159. In dimension n, the minimum volume divided by unit ball volume is at least √(37817/54648) times the nth power of the limiting radius. Its exact value remains open.

A reduction to self-dual cones and a converse construction on one latitude give mutually inverse formulas for the exponential rates of spherical polars and intersections of equal balls. The same polar rate at parameter two gives an upper bound below 1.17741089 on the exponential base for illumination.

The intrinsic-volume variance of a self-dual cone in dimension k is at least 29k/150. The paper also determines the limiting minimum intrinsic volume radii and the asymptotic maximum of each mixed volume with the reflected body.

## 球面极体与等宽凸体的体积

球面 Blaschke–Lebesgue 问题中，环境维数 n≥7 时，宽度从直角略微减小，最小体积反而上升。3≤n≤6 时方向相反。第二版求出直角两侧的精确一阶变化。除以同宽球冠体积后，所有 n≥3 都在直角取得严格局部极小。相对等体积半径在全部宽度上一致收敛，极限唯一的全局最小值为 1/√2。Schramm 1988 年问题 2 询问宽度为 2 的等宽凸体在高维下的最小等体积球半径是否收敛以及极限的精确值。已有工作证明收敛。本稿把下界从 0.85607 提高到 0.86328840，上界仍为 0.89071159。球面极体与等半径球交集的双向公式还把等宽凸体照明数的指数底数上界从 1.18468 降到 1.17741089。对 k 维自对偶锥，内蕴体积分布的方差下界从 k/6 提高到 29k/150。文中给出低阶内蕴体积与平均二维投影面积的关系，并求出等宽体与镜像的混合体积在全部重数下的渐近最大值。

## Problem sources and related work

- [Schramm, On the volume of sets having constant width, p. 181, Problem 2](https://doi.org/10.1007/BF02765037)
- [Hall, Prymak and Sujsuntinukul, Exponential bounds for the spherical Blaschke–Lebesgue problem](https://arxiv.org/abs/2606.30960v2)
- [Radchenko, The solid angle of a self-dual cone, Theorem and formula (2)](https://hexagonmath.org/pdf/2612.02091v1)
- [Bondarenko, talk at the Max Planck Institute for Mathematics, July 2025](https://www.mpim-bonn.mpg.de/node/14387/index.html)
- [Arman, Bondarenko, Nazarov, Prymak and Radchenko, Remark 1 and Claim 6](https://arxiv.org/abs/2405.18501)
- [Eriksson, The limit of minimum effective radii for bodies of constant width, Theorems 1 and 6](https://airr.science/papers/ARR-2026-6ZP38XJ71V8SEVX8/)
- [Nazarov Problem N122, manuscript curated by Ivanisvili](https://github.com/paatai/nazarov-problems/blob/7e9db6b9aba722df7980f0d1a2b66d04c9727de9/paper/constant-width-minimal-volume/main.pdf)
- [N122 working notes, orthant conjecture, lines 61 and 93](https://github.com/paatai/nazarov-problems/blob/57ef9bd7f276a213618235e6f058e9435a0f9268/targets/constant-width-minimal/SKETCH.md#L61)
- [Kolpakov, Theorem 15, p. 32, constant-width illumination](https://hexagonmath.org/pdf/2612.08201v3#page=32)
- [Kabluchko, conic variance, Propositions 5.3 and 5.12](https://arxiv.org/abs/2611.39126v1)

## Supplementary files

- [VERIFICATION.md](VERIFICATION.md)
- [checks.txt](checks.txt)
- [verify.py](verify.py)

## Verification

The paper contains the proofs. The companion program checks the right-angle signs, the explicit example in every ambient dimension at least 1250, both decimal bounds, and selected integral and tensor identities. There is no Lean formalization.

## Search terms

- spherical Blaschke Lebesgue problem minimum volume constant width near right angle first variation
- spherical constant width relative effective radius monotonicity orthant dimension seven
- Schramm problem 2 minimum volume radius constant width high dimensions
- 球面等宽体 最小体积 直角 正交象限 维数

## Citation

Zirun Nie. Spherical polars and the volume of bodies of constant width. Preprint, version 2.0, 31 December 2026. https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v2.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026SphericalPolarsConstantWidth,
  author = {Nie, Zirun},
  title = {{Spherical polars and the volume of bodies of constant width}},
  year = {2026},
  note = {Preprint, version 2.0},
  url = {https://github.com/GhoulRabbit/spherical-polars-constant-width/tree/v2.0}
}
```
