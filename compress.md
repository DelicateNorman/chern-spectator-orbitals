# Small mean leakage forces a good frame

Suppose (1) fails with $L_j=L(P_j)\to0$ and $E_j< e+L_j/57$. Use constant two-planes realizing $L_j$ and move them to the first two coordinates. These are preliminary frames; they need not maximize the overlap.

The pointwise leakage tends to zero **uniformly**. Indeed, $\|\partial H_j\|$ is uniformly bounded in each coordinate by the fixed support and the operator sup bound, by integrating Fourier coefficients. The upper gap is at least $1-2E_j$. The simple eigenprojection derivative has operator norm bounded by $\|\partial H_j\|/(1-2E_j)$: differentiate on the top line and invert the gap on its orthogonal complement. The derivative of the leakage is also uniformly bounded, since $\partial P_j$ has rank at most two. A nonnegative uniformly Lipschitz function with vanishing average on this fixed torus has vanishing supremum.

Let $A_j$ be the two-by-two compression and $R_j$ the line obtained by projecting the top eigenline to that plane. It is isomorphic to the original line for large $j$ and has Chern number one. With $\ell$ the pointwise leakage, the compressed $P_j$ equals $(1-\ell)R_j$. Since $\|H_j-P_j\|\le E_j$,
$$
                    \|A_j-R_j\|\le E_j+\ell .
$$
The segment from $R_j$ to $A_j$ stays gapped about $1/2$, so the top projection of $A_j$ also has Chern number one. Its two-level error is at most $E_j+o(1)$.

By boundedness of the active coefficients, pass to a subsequence with uniform limit $A_\infty$. The gap and Chern number persist. Now use [#3404](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404): $E_j\to e$ and after a fixed translation and basis change $A_\infty=A_*$. This is the only invocation of the global two-orbital theorem.
