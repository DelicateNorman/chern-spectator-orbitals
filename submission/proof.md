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

# Distance from a fixed orbital plane

Write $\langle\cdot\rangle$ for normalized torus average, $\|\cdot\|$ for operator norm and $\|\cdot\|_F$ for Frobenius norm. Define
$$
   L(P)=\min_{\Pi}\langle\operatorname{tr}((I-\Pi)P)\rangle
             =1-\mu_1-\mu_2,
$$
where $\Pi$ ranges over **constant** orthogonal projections of rank two and $\mu_1,\mu_2$ are the two largest eigenvalues of $\langle P\rangle$. The equality follows by diagonalizing the average: the diagonal entries of $\Pi$ are in $[0,1]$ and sum to two.

**Theorem.** Using the two-orbital classification of [#3404](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404) as input, there exists $\delta>0$, independent of $N$, such that
$$
              L(P)<\delta\quad\Longrightarrow\quad
                       E(H)\ge e+ L(P)/57 .                  \tag{1}
$$
In particular, any strict improvement would require a fixed positive amount of mean weight outside every constant orbital plane. The proof gives no numerical value of $\delta$.

In fact we first prove a local estimate around the benchmark with arbitrary lower blocks of norm at most $e$. That estimate and the slice result do not need the global classification. The classification is used to pass from small $L(P)$ to that neighborhood.

### Benchmark and notation

Put $u=\cos x,\ X=\sin x,\ v=\cos y,\ Y=\sin y,\ c=5+\sqrt{24}$. With the usual Pauli matrices set
$$
 \begin{aligned}
 d&=(-(3+2v)X,\ (3+2u)Y,\ \sqrt6(1-u-v-uv)),\\
 A_*&=I/2+d\cdot\sigma/c .
 \end{aligned}
$$
Then $|d|^2=(49-\cos(2x)\cos(2y))/2$. The upper line has Chern number one by the unique south preimage at the origin with positive local degree.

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

# A signed contact test

Use the sixteen contacts $t=(i\pi/2,j\pi/2)$ with $0\le i,j<4$. Put $s=(-1)^{i+j}$ locally at each contact. The two eigenvalues of $A_*(t)$ are $1-se,se$, with projections $P_t,Q_t$ respectively. Write $g_t=1-2se$. Define two tables
$$
 W=\begin{pmatrix}5&6&25&6\\6&10&30&10\\25&30&55&30\\6&10&30&10\end{pmatrix},\qquad
 D=\frac1{10}\begin{pmatrix}-49&-6&246&-6\\-6&61&-301&61\\246&-301&541&-301\\-6&61&-301&61\end{pmatrix}.
$$
Take $w_t=g_t W_{ij}$ and give the two levels weights
$$
       a_t=w_t-sD_{ij},\qquad b_t=w_t+sD_{ij}.
$$
Both are strictly positive. Moreover $\sum_t w_t=294-12e$.

For any scalar $f$ and vector $p$ in the nine-mode space,
$$
     \sum_t D_{ij} f(t)=0,\qquad
     \sum_t s W_{ij}\, d(t)\cdot p(t)=0 .                 \tag{3}
$$
One can check each by the $4$-point tables of cosine and sine; exact code is supplied. Thus for any two-by-two allowed perturbation $U=fI+p\cdot\sigma/c$,
$$
            \sum_t s\operatorname{tr}
                       ((a_tP_t-b_t Q_t)U(t))=0
$$
by $P_t-Q_t=d(t)\cdot\sigma/|d(t)|$ and $2|d(t)|=c g_t$. The gap factor in $w_t$ is necessary in converting the squared-length test to eigenvalue tests. The freedom in $D$ will be used for coupling to the extra orbitals.

# Cost of deforming the two active levels

Here we recall the finite-dimensional calculation behind the local test in our [earlier paper, pp. 7–10](https://github.com/DelicateNorman/chern-flatness-rate/blob/332fcf4788a93e8ce56610d8ecaf73511e435b97/unit/proof.pdf). Let $p$ be a real three-vector perturbation in the nine modes, and $F=d\cdot p$. On the kernel
$$
                  \mathcal K=\{p:F(t)=0\text{ at all contacts}\}
$$
the quadratic form
$$
       \mathcal Q(p)=\sum_t W_{ij}
                        (|\nabla F(t)|^2-s |p(t)|^2)
$$
is nonnegative and has kernel exactly the five tangent directions from translations and proper target rotations.

Here are reproducible integer instructions. Reflect coordinate one and divide coordinate three by $\sqrt6$ on both $d,p$; the new metric is $B=\operatorname{diag}(1,1,6)$. In tensor order $(1,u,X)\otimes(1,v,Y)$ per component write $A_t$ for three-row evaluation, and $d_0$ for the transformed coefficient column of $d$. Form
$$
 M_t=A_t^T B A_t,\qquad
 L_t=2s d_0^T M_t,\qquad
 N_{t,j}=d_0^T\partial_j M_t .
$$
Compute the derivatives by the product rule, taking the derivative of $A_t$ by half the difference at adjacent contacts. The rows $L_t$ have rank 15. For a rational basis matrix $K$ of their nullspace, form
$$
   K^T\sum_t W_{ij}\left(\sum_{\nu=x,y} N_{t,\nu}^T N_{t,\nu}
                                            -s M_t\right)K .
$$
It has rank seven, with no negative eigenvalues: the polynomial $\det(zI+\text{matrix})$ has nonnegative coefficients. The five independent generators are null by substitution. See **active.py** for the exact loops.

# The extra-column inequality

For a two-component complex column $v$ of the nine modes set
$$
 \begin{aligned}
 \mathcal L(v)&=\sum_t\left(
 \frac{s a_t}{1-2se}\|P_t v(t)\|^2
             -\frac{b_t}{2e}\|Q_t v(t)\|^2\right),\\
 G(v)&=\langle A_* v\rangle .
 \end{aligned}
$$
The second finite calculation is
$$
       \mathcal L(v)\le100\|G(v)\|^2
                       -\frac{53}{5}\langle\|v\|^2\rangle .  \tag{4}
$$
It is valid for **every** such column. Thus for any rectangular matrix $V$ of these columns with $\langle A_* V\rangle=0$, their sum costs at least $(53/5)\langle\|V\|_F^2\rangle$ with negative sign.

### Exact check

Use the rephased row $f=(1,u,X)\otimes(1,v_y,iY)$ where $v_y=\cos y$, and $C_t=\operatorname{diag}(f(t),f(t))$. The columns have form $C_t z$ on the grid. Compute the matrix of $\mathcal L$ by inserting $C_t$ in each term. The matrix of $G$ is $\sum_t A_*(t)C_t/16$ by exact quadrature of degree two. The mean-square matrix $J$ is diagonal with entries $1,1/2,1/2,1/2,1/4,1/4,1/2,1/4,1/4$ repeated twice.

All entries of $6000(100G^*G-\mathcal L-53J/5)$ in this basis are real in $\mathbb Z[\sqrt6]$. All 18 leading principal minors are positive. **column.py** checks (3), the signs, and these determinants exactly by comparing rational squares. **interval.py** independently accumulates the unrephased complex matrices and tests pivots by ball arithmetic. Rephasing is only a change of coefficient coordinates.

# Aligning a constant frame

Use the mean-square real inner product of Hermitian matrix functions $\langle\operatorname{tr} UV\rangle$. For the given $H$, maximize
$$
             \left\langle\operatorname{tr}
                    A_*(x) J^* H(x+\theta)J\right\rangle
$$
over translations $\theta$ and constant isometries $J:\mathbb C^2\to\mathbb C^N$. Here $x$ denotes both momenta. Complete a maximizing frame to a constant unitary and use that translation, writing
$$
            H=\begin{pmatrix} A & V\\ V^* & B\end{pmatrix},
             \qquad A=A_*+fI+p\cdot\sigma/c .
$$
We reuse letters for the moving frame and its blocks. A maximizing choice exists by compactness.

Vary the first two columns into the other columns by arbitrary infinitesimal off-diagonal skew-Hermitian generators. The real pairing with each variation vanishes, which gives
$$
                          \langle A_* V\rangle=0 .         \tag{5}
$$
Indeed the change of $A$ has the form $VZ+Z^*V^*$ for arbitrary constant $Z$. Unitary rotations in the first two columns and integration by parts for translations show that $p$ is perpendicular in real mean square to the five tangent directions on p. 5; the scalar term drops out since $\operatorname{tr} A_*$ is constant.

Define
$$
       \rho^2=\langle f^2+|p|^2+\|V\|_F^2\rangle .
$$
Every fixed-order derivative of these three terms' underlying fields is bounded pointwise by $C_j\rho$ (Frobenius norm for $V$), by Cauchy–Schwarz on just nine coefficients. These and all estimates below are uniform in $N$. We bound $B$ by operator norm, never by the total number of lower levels.

# Both lower thresholds, including degeneracy

Consider a sequence with $E=E(H)\to e$ and $\rho\to0$ in maximizing frames. All $O$ and $o$ estimates in this step hold uniformly in momentum. Use the instantaneous eigenbasis of $A$, with eigenvalues $a_+>a_-$ and corresponding coupling rows $V_+,V_-$. The upper eigenvalue remains near one. No choice of eigenvector phases matters.

Since $H$ has exactly one eigenvalue above $E$, elimination of $a_+-E>0$ in $H-EI$ yields
$$
 \begin{pmatrix}
 a_--E&V_-\\V_-^*& B-EI-\dfrac{V_+^*V_+}{a_+-E}
 \end{pmatrix}\preceq0 .
$$
In particular $B\preceq(E+C\rho^2)I$, while $H\succeq-EI$ gives $B\succeq-EI$. The negative of the displayed lower-right block lies between zero and $(2E+C\rho^2)I$. Positivity on two-dimensional restrictions gives
$$
          E-a_-\ge\frac{\|V_-\|^2}{2E+C\rho^2}.
$$
Applying the same test to the compression of $H+EI$ to the lower active vector and all auxiliary coordinates gives
$$
           E+a_-\ge\frac{\|V_-\|^2}{2E+C\rho^2}.
$$
For example, test the auxiliary unit vector parallel to $V_-^*$ when it is nonzero; then the two-by-two determinant is nonnegative. Thus
$$
             s\, a_-\le E-\frac{\|V_-\|^2}{2e}+o(\rho^2)
                         \qquad (s=\pm1).                    \tag{6}
$$
No inverse of the gap between $a_-$ and an auxiliary band occurs. This includes coincident lower levels, in contrast to a nondegenerate second-order perturbation formula.

# The top threshold

Near a contact $t$ consider momenta $z=t+O(\rho)$ and its sign $s$. Let $\lambda=\lambda_1(H(z))$. The block consisting of the lower active vector and all auxiliaries has norm at most $E+O(\rho)$: $|a_-|\le E$ by interlacing and the preceding page controls $B$. Hence it is separated from $\lambda$. By Schur complementation,
$$
 \lambda-a_+
     = V_+(\lambda I-B)^{-1}V_+^*+O(\rho^3).
$$
Indeed the resolvent of the complementary block changes by $O(\rho)$ upon deleting its off-diagonal row $V_-$. In particular $\lambda=1-se+O(\rho)$, using the benchmark value.

For $s=+1$ bound this nonnegative correction from **above** using $B\preceq(E+C\rho^2)I$. For $s=-1$ bound it from **below** using $B\succeq-EI$. Thus
$$
 s(\lambda-a_+)\le
                  \frac{s\|V_+\|^2}{1-2se}+o(\rho^2).
$$
Let $\Delta=E-e$. Combining with (6), at $z$ we have
$$
\begin{aligned}
 s(a_+-(1-se)) &\ge-\Delta-
          \frac{s\|P_t V(t)\|_F^2}{1-2se}+o(\rho^2),\\
 -s(a_--se) &\ge-\Delta+
          \frac{\|Q_t V(t)\|_F^2}{2e}+o(\rho^2).
\end{aligned}                                                   \tag{7}
$$
In the quadratic terms we used $V(z)-V(t)=O(\rho^2)$ and the active projections at $z$ differing from $P_t,Q_t$ by $O(\rho)$ by the fixed gap. All constants are independent of the dimension of the complementary block.

# First-order constraints

We first prove the following local statement: along any sequence with $E\to e$, $0<\rho\to0$ and $\Delta\le C_0\rho^2$ for a fixed $C_0$, the following lower bound holds:
$$
 2\Big(\sum_t w_t\Big)\Delta
    \ \ge\ \frac{53}{5}\langle\|V\|_F^2\rangle+
           \frac{2}{c^2}\mathcal Q(p)+o(\rho^2).            \tag{8}
$$
Moreover, each subsequential coefficient limit of $(f,p)/\rho$ has the form $(0,p_0)$, with $p_0\in\mathcal K$ perpendicular to the five orbit directions. This last fact is needed since the quadratic form is not claimed positive on all perturbations.

At $z=t$ the left sides of (7) have linear parts
$$
      s\left(f(t)+\frac{F(t)}{c |d(t)|}\right),\qquad
      s\left(-f(t)+\frac{F(t)}{c |d(t)|}\right),
       \qquad F=d\cdot p .
$$
The remainders are $O(\rho^2)$. The sum of these linear parts with weights $a_t,b_t$ vanishes by (3). Each term is bounded below by $-C\rho^2$ by (7) and the upper bound on $\Delta$. All weights are fixed and positive, so each linear part is also $O(\rho^2)$ from above.

Thus $F(t)=O(\rho^2)$ and $f(t)=O(\rho^2)$ at all contacts. The grid determines a nine-mode scalar, giving $f=O(\rho^2)$ also in each fixed derivative norm. Compactness for the normalized active coefficients and the orthogonality of p. 7 now give the limit assertion. We did not need to assume $\Delta$ nonnegative.

# Testing displaced contacts

At each contact use (7) with the same point for the two levels:
$$
                  z=t+\xi,\qquad \xi=-s\nabla F(t) .
$$
Since the signed reference square $s|d|^2$ has Hessian $2I$ and zero gradient there, Taylor expansion gives
$$
\begin{aligned}
 s(|d+p|^2(z)-|d(t)|^2)
  = 2s F(t)+s |p(t)|^2-|\nabla F(t)|^2+O(\rho^3).
\end{aligned}
$$
Indeed $|\xi|^2+2s\nabla F(t)\cdot\xi=-|\nabla F(t)|^2$. Put $n(z)=|(d+p)(z)|/c$, $n_t=|d(t)|/c=g_t/2$. The first-order constraints give $n(z)-n_t=O(\rho^2)$.

The sum at this point of the left sides of (7) with weights $a_t,b_t$ is
$$
     -2 D_{ij} f(z)+2s w_t(n(z)-n_t).
$$
Here $f(z)=f(t)+O(\rho^3)$. Also
$$
  2s w_t(n(z)-n_t)=
   2s W_{ij}\left(n(z)^2-n_t^2-(n(z)-n_t)^2\right).
$$
Summing over the grid cancels both linear terms by (3). The result on the left is $-2\mathcal Q(p)/c^2+O(\rho^3)$.

The right sides of (7) sum with those weights to
$$
     -2\Big(\sum_t w_t\Big)\Delta-
          \sum_{\text{columns }v\text{ of }V}\mathcal L(v)+o(\rho^2).
$$
Apply (4) and (5), obtaining (8). In particular the same displacement tests the two bands even when their scalar center is free to move.

# From couplings to leakage

In the aligned frame, let a unit top eigenvector have components $z_1,z_2$ in the two active and all remaining coordinates respectively. The block equation yields
$$
 \|z_2\|\le(1-2e-o(1))^{-1}\|V\|_F
$$
since $\lambda\ge1-E$ and $B\preceq(E+C\rho^2)I$. Use this particular frame to bound the optimum:
$$
 L(P)\le ((1-2e)^{-2}+o(1))\langle\|V\|_F^2\rangle .           \tag{9}
$$
We claim that for sufficiently small $|E-e|$ and $\rho$, uniformly over all maximizing frames and sizes, one has
$$
             E-e\ge L(P)/57+\gamma\rho^2                       \tag{10}
$$
for some $\gamma>0$. At $\rho=0$ the top line is that of $A_*$ in the chosen plane and the estimate follows (the other eigenvalues cannot enter the top cluster).

Otherwise, failure of such constants gives a sequence with $E\to e$, $0<\rho\to0$ and $\Delta\le L(P)/57+o(\rho^2)$. By (9) the hypothesis for (8) holds. Take a subsequence with $(f,p)/\rho\to(0,p_0)$ and $\langle\|V\|_F^2\rangle/\rho^2\to b$. Then $b+\langle|p_0|^2\rangle=1$ and (8) gives
$$
  0\ge\left(\frac{53}{5}-\frac{2(294-12e)}{57(1-2e)^2}\right)b
             +\frac{2}{c^2}\mathcal Q(p_0).
$$
The parenthesis is strictly positive by direct substitution. The second term is positive unless $p_0=0$ by p. 5 and orthogonality. This is a contradiction. The proof of (10) has not used the global two-orbital classification.

# Small mean leakage forces a good frame

Suppose (1) fails with $L_j=L(P_j)\to0$ and $E_j< e+L_j/57$. Use constant two-planes realizing $L_j$ and move them to the first two coordinates. These are preliminary frames; they need not maximize the overlap.

The pointwise leakage tends to zero **uniformly**. Indeed, $\|\partial H_j\|$ is uniformly bounded in each coordinate by the fixed support and the operator sup bound, by integrating Fourier coefficients. The upper gap is at least $1-2E_j$. The simple eigenprojection derivative has operator norm bounded by $\|\partial H_j\|/(1-2E_j)$: differentiate on the top line and invert the gap on its orthogonal complement. The derivative of the leakage is also uniformly bounded, since $\partial P_j$ has rank at most two. A nonnegative uniformly Lipschitz function with vanishing average on this fixed torus has vanishing supremum.

Let $A_j$ be the two-by-two compression and $R_j$ the line obtained by projecting the top eigenline to that plane. It is isomorphic to the original line for large $j$ and has Chern number one. With $\ell$ the pointwise leakage, the compressed $P_j$ equals $(1-\ell)R_j$. Since $\|H_j-P_j\|\le E_j$,
$$
                    \|A_j-R_j\|\le E_j+\ell .
$$
The segment from $R_j$ to $A_j$ stays gapped about $1/2$, so the top projection of $A_j$ also has Chern number one. Its two-level error is at most $E_j+o(1)$.

By boundedness of the active coefficients, pass to a subsequence with uniform limit $A_\infty$. The gap and Chern number persist. Now use [#3404](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404): $E_j\to e$ and after a fixed translation and basis change $A_\infty=A_*$. This is the only invocation of the global two-orbital theorem.

# Why compression controls the coupling

In these preliminary coordinates write the other blocks as $V_j,B_j$. The top eigenvalue of $A_j$ differs from that of $H_j$ uniformly by $o(1)$. Indeed the latter is an upper bound, and testing on the normalized projection of a top eigenvector loses at most $(1+2E_j)\ell$ by the squared overlap $1-\ell$. Moreover the top line of $A_j$ approaches $R_j$ uniformly: the projected vector's Rayleigh quotient is within $o(1)$ of the top eigenvalue, and the two-by-two gap stays separated from zero.

Consequently the compression of $P_j$ converges uniformly to the upper projection of $A_*$. At each contact $t$,
$$
          \|A_j(t)-(1-\ell(t))R_j(t)\|_F^2\longrightarrow 2e^2,
$$
because both spectral errors of $A_*$ are tight there. On the other hand the first two columns of $H_j-P_j$ have total squared norm at most $2E_j^2$. Their portion below the first two rows must therefore tend to zero there. The corresponding off-diagonal block of $P_j$ has squared Frobenius norm $\ell(1-\ell)$, also tending to zero. Thus $V_j(t)\to0$ in Frobenius norm at **all** contacts.

Tensor interpolation on this grid implies $\sup\|V_j\|_F\to0$, with dimension-independent constants. Finally $\sup\|B_j\|\le E_j+\sup\ell=e+o(1)$. We have
$$
                    H_j=A_*\oplus B_j+o(1)
$$
uniformly in operator norm. This does not require convergence of $B_j$ in any fixed ambient dimension.

Control on the top eigenspace alone did not directly control the coupling of the lower active vector to the other lower bands. The simultaneous contact saturation supplies that missing information.

# The maximizing frame also converges

For a maximizing frame write $J=\binom{U}{Y}$ in the preliminary coordinates, so $U$ is a two-by-two contraction and $I-U^*U=Y^*Y$. Put $A_\theta(x)=A_*(x+\theta)$,
$$
       M=\langle A_*^2\rangle,\quad m=\lambda_{\min}(M),
           \qquad C_*=\operatorname{tr} M.
$$
From the benchmark,
$$
             m=\tfrac14+24.5/c^2-\sqrt6/c>0.24.
$$
The active contribution for $A_*\oplus B_j$ satisfies
$$
\begin{aligned}
 \left\langle\operatorname{tr} A_* U^* A_\theta U\right\rangle
 &=\tfrac12\operatorname{tr} M(U^*U+UU^*)\\
 &\quad-\tfrac12\left\langle\|UA_*-A_\theta U\|_F^2\right\rangle\\
 &\le C_*-m\|Y\|_F^2-
          \tfrac12\left\langle\|UA_*-A_\theta U\|_F^2\right\rangle .
\end{aligned}
$$
The absolute spectator contribution is at most $(1+e)(e+o(1))\|Y\|_F^2$, with coefficient strictly below $m$. The overlap error from replacing $H_j$ by its block approximation is $o(1)$ uniformly over frames because only two columns are tested. The preliminary frame already achieves $C_*+o(1)$.

Thus $\|Y\|_F\to0$ and the displayed intertwining error tends to zero, also uniformly by fixed Fourier support. It follows that $H_j(\cdot+\theta)J-JA_*\to0$ uniformly in Frobenius norm, by multiplying out the two blocks. In maximizing coordinates this error consists precisely of $A-A_*$ and $V^*$. Thus $\rho\to0$. Equation (10) contradicts the assumed violation of (1), completing the proof.

# Sources and scope

- [Our #3377](https://github.com/OpenRSI-Foundation/physics-commons/issues/3377) and the [original finite contact analysis](https://github.com/DelicateNorman/chern-flatness-rate/tree/332fcf4788a93e8ce56610d8ecaf73511e435b97/unit). The active block calculation here is checked again by a nullspace and characteristic polynomial test.
- [Our #3404](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404), [proof](https://github.com/DelicateNorman/chern-two-orbitals/blob/25b28ae1bc18de57714ba98d19e228450ecaf607/proof.pdf) and [rational checks](https://github.com/DelicateNorman/chern-two-orbitals/blob/25b28ae1bc18de57714ba98d19e228450ecaf607/checks.md). We use its proposed closed-shell classification on p. 13. Pending review when this note was prepared.
- [PC-90317 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935), [Xiao Huang #3219](https://github.com/OpenRSI-Foundation/physics-commons/issues/3219), [our review #3361](https://github.com/OpenRSI-Foundation/physics-commons/issues/3361) and [our area bound #3366](https://github.com/OpenRSI-Foundation/physics-commons/issues/3366). Dimension compression with an error increase does not directly address strict improvement by an arbitrarily small margin.
- [Chen et al.](https://arxiv.org/abs/1311.4956v2) rule out exact flatness in the isolated nontrivial setting. [Lee, Arovas and Thomale](https://arxiv.org/abs/1511.03295v2) study flatness and the imaginary gap. The critical flat bands discussed by [Li et al.](https://arxiv.org/abs/2603.12258) allow touching, excluded by the two spectral windows used here.

Our new statements concern the nontrivial cost near fixed two-dimensional orbital subspaces and global restrictions on opposite pairs. They are not lower bounds by $e$ for general $N$.
