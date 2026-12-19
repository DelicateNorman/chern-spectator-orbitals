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
