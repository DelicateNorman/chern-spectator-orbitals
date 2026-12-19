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
