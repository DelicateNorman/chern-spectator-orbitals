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
