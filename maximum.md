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
