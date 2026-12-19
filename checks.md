# Independent checks and scope

[Paper](proof.pdf) · [Outputs](check_output.txt) · [Certificate specification](verifier.md)

### The local inequality

- Page 5: [active.py](submission/active.py) computes a rational basis of the kernel of the 16 linear tests. Rank 15 leaves dimension 12. The restricted form is real symmetric and the coefficients of its sign-reversed characteristic polynomial exclude positive roots, so the original form has no negative eigenvalues. Seven directions cost strictly positive energy, and the five tangent vectors span the rest. This recomputes the contact calculation by a different test than the [earlier reduction](https://github.com/DelicateNorman/chern-flatness-rate/tree/332fcf4788a93e8ce56610d8ecaf73511e435b97/unit).
- Pages 4 and 6: [column.py](submission/column.py) uses the cosine and sine tables, rephased columns, and exact determinants in the real quadratic field. Signs are tested before decimal output. [interval.py](submission/interval.py) instead evaluates trigonometric functions at ball arguments, recovers both projections from eigenvalues, and uses unrephased complex columns and elimination. The two precisions give overlapping determinant enclosures consistent with the exact determinant (about $3.43749531\cdot10^{51}$). Increasing the margin from $53/5$ to $11$ or omitting the term $100G^*G$ produces a negative pivot at both precisions.
- Pages 8–11: the signs can be checked directly. For the upper level at an even contact use the **smallest** top-to-auxiliary separation; at an odd contact the sign reverses and one needs the **largest** separation. The lower contribution is adverse at both signs. Both estimates hold at a displaced contact; the displacement affects a squared coupling only to third order. The two active eigenvalues always stay separated; the auxiliary and lower active ones need not.
- Pages 12–15: for zero perturbation the benchmark itself forces $E\ge e$. In the other cases the proof takes limits only in the fixed active coefficients and in a scalar squared norm. The Frobenius norm is taken on couplings with just two active rows. Saturation uses the full two-column budget $2E^2$, not a bound proportional to the ambient dimension. The comparison on p. 15 is strict even for a spectator block of norm $e+o(1)$.

The estimate near an aligned model does not require [#3404](https://github.com/OpenRSI-Foundation/physics-commons/issues/3404). Its use in passing to arbitrary small mean leakage is explicit. No numerical radius of validity is inferred. The proof on p. 3 controls two circles and their intersection, not all momenta.

### Independent verifier tests

[controls.py](submission/controls.py) compares the exact Fourier sum with floating-point product quadrature at two resolutions using the matrix product rule for both derivatives. For two purification steps the integrand has coordinate degrees at most 27, so 28 and 43 points per direction suffice in exact arithmetic. It also checks that conjugation exactly reverses the Fourier expression and leaves the average trace invariant.

The target error is below $0.005103$. The coupled three-orbital [sample](submission/sample.json) passes only at a **relaxed** tolerance of $0.007$; the standard command rejects this tolerance. Changing the tolerance to $0.005$ fails the spectral test. Additional negative controls include a trivial line, two upper bands, orientation reversal, insufficient iterations, bad types and entries, and insufficient subdivision. For the scalar top level $1+h(\cos x+\sin x)$ with tolerance $0.005$, the four axial samples miss the violation at $h=0.004$; subdivision detects it. At $h=0.0035$ the spectral test succeeds after subdivision. Neither scalar example has Chern number one.

These tests check finite claims and the behavior of a proposed one-sided verifier. No successful strict improvement is claimed.
