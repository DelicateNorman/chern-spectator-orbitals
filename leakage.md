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
