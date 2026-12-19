# Cost of deforming the two active levels

Here we recall the finite-dimensional calculation behind the local test in our [earlier paper, pp. 7–10](https://github.com/DelicateNorman/chern-flatness-rate/blob/332fcf4788a93e8ce56610d8ecaf73511e435b97/unit/proof.pdf). Let $p$ be a real three-vector perturbation in the nine modes, and $F=d\cdot p$. On the kernel
$$
                  \mathcal K=\{p:F(t)=0\text{ at all contacts}\}
$$
the quadratic form
$$
       \mathcal Q(p)=\sum_t W_{ij}
                        (|\nabla F(t)|^2-s |p(t)|^2)
$$
is nonnegative and has kernel exactly the five tangent directions from translations and proper target rotations.

Here are reproducible integer instructions. Reflect coordinate one and divide coordinate three by $\sqrt6$ on both $d,p$; the new metric is $B=\operatorname{diag}(1,1,6)$. In tensor order $(1,u,X)\otimes(1,v,Y)$ per component write $A_t$ for three-row evaluation, and $d_0$ for the transformed coefficient column of $d$. Form
$$
 M_t=A_t^T B A_t,\qquad
 L_t=2s d_0^T M_t,\qquad
 N_{t,j}=d_0^T\partial_j M_t .
$$
Compute the derivatives by the product rule, taking the derivative of $A_t$ by half the difference at adjacent contacts. The rows $L_t$ have rank 15. For a rational basis matrix $K$ of their nullspace, form
$$
   K^T\sum_t W_{ij}\left(\sum_{\nu=x,y} N_{t,\nu}^T N_{t,\nu}
                                            -s M_t\right)K .
$$
It has rank seven, with no negative eigenvalues: the polynomial $\det(zI+\text{matrix})$ has nonnegative coefficients. The five independent generators are null by substitution. See **active.py** for the exact loops.
