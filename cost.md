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
