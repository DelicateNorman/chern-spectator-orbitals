# A global restriction on slices

Somewhere, $P(x,y)$ and $P(x+\pi,y)$ are orthogonal. Otherwise their sum has a simple leading eigenvalue everywhere: its nonzero candidates are $1\pm|\langle a,b\rangle|$ for unit spanning vectors $a,b$. Its top line is never orthogonal to the original line, so projection is an isomorphism of these bundles. But the sum is periodic in $x$ with period $\pi$, so its leading line has even Chern number on the original torus by integration over two periods. This argument works for any odd Chern number.

Let $\Pi$ project onto the span of that orthogonal pair at $(x_0,y_0)$ and $(x_0+\pi,y_0)$. For every $x$ on the same horizontal circle,
$$
 \|P(x,y_0)+P(x+\pi,y_0)-\Pi\|\le4E.                     \tag{2}
$$
Indeed $\|H-P\|\le E$, and $H(x,y_0)+H(x+\pi,y_0)$ is independent of $x$. By the same two-line spectrum and Weyl's inequality the absolute overlap of the opposite lines is at most $4E$ along this entire circle.

For $4E<1$ the two lines span a plane with projection $Q$. On that plane their sum has inverse norm at most $1/(1-4E)$. Multiply (2) on the left by $I-\Pi$ and invert on the plane to obtain
$$
               \|(I-\Pi)Q\|\le \frac{4E}{1-4E}.
$$
There is a corresponding vertical circle. Their controlling planes need not agree. But at their intersection the actual top line is common, and each actual antipodal-pair plane there contains it. These latter two planes together span at most three dimensions. By (2) applied at two points on the same slice, their sum operators differ by at most $4E$ directly by cancellation of the Hamiltonian sums. Consequently a single subspace of dimension at most three controls both circles with the same $4E/(1-4E)$ bound.
