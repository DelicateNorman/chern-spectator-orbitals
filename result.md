# Can more orbitals flatten a single Chern band?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions / 19 December 2026 / Question and results for review

Use $x,y$ modulo $2\pi$, oriented by $dx\wedge dy$, and a fixed periodic basis. Let $H$ be an $N$-by-$N$ Hermitian trigonometric polynomial, $2\le N<\infty$, with frequencies in $\{-1,0,1\}^2$. List eigenvalues in descending order. Write
$$
 E(H)=\max_{x,y}\max\{|\lambda_1-1|,|\lambda_2|,\ldots,|\lambda_N|\}.
$$
For $E<1/2$ the top line projection $P$ is smooth; require
$$
                 \frac{1}{2\pi i}\int
                    \operatorname{tr} P[P_x,P_y]\,dx\,dy=1 .
$$

**Question.** Is there any such model with $N\ge 3$ and
$$
                 E(H)<e=\frac{49-20\sqrt6}{2}\,?
$$
The upper rank is always **one**. A strict improvement at $N=2$ would also work by adjoining a zero orbital. Our [proposed two-orbital solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404) claims to rule out $N=2$; additional bands can now cross freely within the lower cluster. This asks about the first term of the sequence in [PC-90317](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90317), not its asymptotic exponent.

Here we prove a uniform obstruction close to *any* two-orbital reduction, allowing arbitrarily many additional levels. We also give topologically forced planar confinement on two circles, and a proposed verifier of a strict improvement in arbitrary finite dimension. We do not know the answer away from the obstruction.
