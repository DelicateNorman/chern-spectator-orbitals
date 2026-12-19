# One-sided finite test for additional orbitals

[Program](submission/check.py) · [Sample](submission/sample.json) · [Controls](submission/controls.py) · [Output](check_output.txt)

With Python 3.12 and python-flint 0.9.0 run:

~~~sh
python3 -B submission/check.py input.json
~~~

Supply a JSON object with exactly the following fields:

- **n**, integer orbital count at least 2 (a two-orbital witness could be extended to three with a zero block); **den**, common positive integer denominator.
- **terms**, nonempty array of integer rows $[k,r,s,a,b]$. Add $(a+ib)/\text{den}$ to matrix entry $(r,s)$ of mode $k$, where $i^2=-1$. Use $0\le r\le s<n$, zero imaginary numerator on the diagonal. Conjugate entries below the diagonal are filled automatically. The mode indices $0,\ldots,8$ correspond to $(1,v,Y,u,uv,uY,X,Xv,XY)$ in the paper.
- **eta**, pair of strictly positive integers for the rational tolerance as numerator and denominator. Require $\eta<e=(49-20\sqrt6)/2$, tested by $(49-2\eta)^2>2400$ with $0<\eta<1/20$.
- **depth**, nonnegative integer maximum subdivision depth; **iterations**, nonnegative integer number of purification steps.

Acceptance gives the strict spectral bound everywhere and top Chern number $+1$. Rejection need not exclude a model. Deep subdivisions, many iterations or many orbitals can be expensive. The program is a proposed mathematical tool, not an official platform checker. The included three-orbital diagnostic file has tolerance $7/1000$, which is too large. The strict command rejects it. The controls use a clearly separated relaxed call on that file.

## Matrix positivity over the torus

For Hermitian $H$, the spectrum lies strictly inside the union of the two desired intervals precisely when
$$
             \eta I \pm (H^2-H-\eta^2 I)>0 .
$$
Indeed apply the scalar quadratic to each eigenvalue. The two intervals have centers 0 and 1 and radius $\eta$.

Cover each angle by four quadrants with coordinates $0\le t\le1$; rotate $(1-t^2,2t)/(1+t^2)$ by multiples of $\pi/2$. In the degree-two Bernstein basis the denominator and unrotated cosine and sine numerators have coefficients $(1,1,2),(1,1,0),(0,1,2)$. Let $H=F/L$ with $L>0$ including the input denominator. For $\eta=a/b$, clear denominators with $b^2L^2$ to get
$$
           (ab\mp a^2)L^2 I\ \pm\ b^2 F(F-LI).
$$
Realify the matrices by replacing $A+iB$ by the block matrix with rows $(A,-B),(B,A)$. Multiply tensor Bernstein polynomials, including the binomial ratios $\binom2i\binom2k/\binom4{i+k}$ in each variable. A common $12^2$ factor clears them. All coefficient matrices are symmetric by uniqueness in the polynomial basis. Test positive definiteness by leading principal minors; if all coefficients are positive definite, so is every value by convexity. Otherwise reject at a failing corner or subdivide dyadically by de Casteljau, up to the given depth. The successive sums in **split** multiply all child coefficients by the same positive power of two. A strict gap eventually suffices by uniform convergence of coefficients on shrinking patches (expand the fixed polynomial around the patch origin; all nonconstant rescaled terms tend uniformly to zero).

## Rank and topology by polynomial integration

Starting at $F_0=H$ put $F_{j+1}=3F_j^2-2F_j^3$, $a_0=\eta$, $a_{j+1}=4a_j^2$. The scalar map and its symmetry about $1/2$ give $\|F_j-P\|\le a_j$ uniformly for the spectral projection above $1/2$. Because rank is constant on the connected torus, with $r=\langle\operatorname{tr}F_j\rangle$,
$$
                  |r-1|+n a_j<1/2
$$
certifies rank one. The Fourier coefficients are kept as realified complex matrices with integer numerators. A common denominator $4\,\text{den}$ clears both trigonometric factors initially; each step cubes the denominator. Multiplication by $i$ in Fourier conversion uses the realification of $iI$.

For $U$ of Fourier degree at most $d$ in each coordinate, $\|\partial_\nu U\|\le d\sup\|U\|$ by the trigonometric Bernstein inequality applied to scalar entries between unit vectors, taking a real part after a phase choice. Thus $\|\partial_\nu F_j\|\le D=3^j(1+a_j)$ and $\|\partial_\nu P\|\le (1+\eta)/(1-2\eta)<2$ by the spectral gap, as on p. 13 once rank one has been certified.

The functional $\int\operatorname{tr}(A\,dB\wedge dC)$ is cyclic by integration by parts and trace cyclicity. Hence the normalized Chern expressions of $F_j$ and $P$ differ by at most
$$
                       4\pi n a_j(D^2+2D+4).
$$
Indeed telescope in all three slots and cyclically put the difference in the undifferentiated slot, then bound the two products in a wedge separately. The normalized expression for $F_j$ equals $2\pi$ times the rational number
$$
          \sum_{u,v\in\mathbb Z^2}
              -\det(u,v)\operatorname{Im}\operatorname{tr}
                \left(\widehat F_j(-u-v)\widehat F_j(u)\widehat F_j(v)\right).
$$
This follows by extracting the constant term after differentiating the two right factors. The trace integrand before division by $i$ is purely imaginary by Hermiticity. The program uses $333/106<\pi<355/113$ and requires the resulting interval, enlarged by the above error, to be within distance $1/2$ of 1. Integrality of the Chern number gives the claim.

All finite sums here are exact. Since $a_j$ decreases doubly exponentially, the two rank and Chern tests eventually succeed for every correct input at a strict rational tolerance. Even allowing for the fixed rational enclosure of $\pi$, its relative width is less than $10^{-4}$. Rational Hermitian coefficients are dense, and a strict improvement and its Chern class persist under sufficiently small perturbations. Hence if an improving Hamiltonian exists, there is in principle a finite successful certificate. No termination for the opposite answer is asserted.
