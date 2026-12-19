# The extra-column inequality

For a two-component complex column $v$ of the nine modes set
$$
 \begin{aligned}
 \mathcal L(v)&=\sum_t\left(
 \frac{s a_t}{1-2se}\|P_t v(t)\|^2
             -\frac{b_t}{2e}\|Q_t v(t)\|^2\right),\\
 G(v)&=\langle A_* v\rangle .
 \end{aligned}
$$
The second finite calculation is
$$
       \mathcal L(v)\le100\|G(v)\|^2
                       -\frac{53}{5}\langle\|v\|^2\rangle .  \tag{4}
$$
It is valid for **every** such column. Thus for any rectangular matrix $V$ of these columns with $\langle A_* V\rangle=0$, their sum costs at least $(53/5)\langle\|V\|_F^2\rangle$ with negative sign.

### Exact check

Use the rephased row $f=(1,u,X)\otimes(1,v_y,iY)$ where $v_y=\cos y$, and $C_t=\operatorname{diag}(f(t),f(t))$. The columns have form $C_t z$ on the grid. Compute the matrix of $\mathcal L$ by inserting $C_t$ in each term. The matrix of $G$ is $\sum_t A_*(t)C_t/16$ by exact quadrature of degree two. The mean-square matrix $J$ is diagonal with entries $1,1/2,1/2,1/2,1/4,1/4,1/2,1/4,1/4$ repeated twice.

All entries of $6000(100G^*G-\mathcal L-53J/5)$ in this basis are real in $\mathbb Z[\sqrt6]$. All 18 leading principal minors are positive. **column.py** checks (3), the signs, and these determinants exactly by comparing rational squares. **interval.py** independently accumulates the unrephased complex matrices and tests pivots by ball arithmetic. Rephasing is only a change of coefficient coordinates.
