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
