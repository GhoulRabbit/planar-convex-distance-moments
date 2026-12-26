# All distance moments inside and on the boundary of planar convex bodies

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

For every planar convex body and real p ≥ 1, two independent uniform boundary points have a strictly larger p-th distance moment than two independent uniform interior points.

This resolves [the first question in Section 6 of Kukushkin](https://arxiv.org/pdf/2608.14833#page=17) and extends the first and second moment results in the plane. We compare uniform area measure with normalized arclength.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run `node verify.cjs` with Node.js. The [integer certificate](verification.txt) covers 799 simplices. Of 5,844,685 homogeneous coefficients, 5,353,515 are positive and 491,170 vanish. The proof of strictness is separate.

## Problem and version links

[Lotnikov, Conjecture 2 in the plane, and Kukushkin, Section 6](https://arxiv.org/pdf/2608.14848#page=5) · [Paper page](https://ghoulrabbit.github.io/planar-convex-distance-moments/) · [Version 1.0](https://github.com/GhoulRabbit/planar-convex-distance-moments/tree/v1.0) · [Citation](CITATION.cff)

For a convex body in the plane, do boundary distances dominate interior distances at every moment order p ≥ 1? We prove the planar all-moments extension of the Zaporozhets–Tarasov inequality. In each direction, the projected distance is larger in increasing convex order. The inequality is strict for every positive-part cost at a nonnegative threshold below the width in that direction.

平面凸体边界上两独立均匀点的距离，其任意实数 p ≥ 1 阶矩是否都严格大于内部均匀采样的对应值？答案是肯定的。每一投影方向还满足递增凸序比较。

Zirun Nie. All distance moments inside and on the boundary of planar convex bodies. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/planar-convex-distance-moments/tree/v1.0
