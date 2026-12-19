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
