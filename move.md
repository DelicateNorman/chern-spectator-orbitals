# Testing displaced contacts

At each contact use (7) with the same point for the two levels:
$$
                  z=t+\xi,\qquad \xi=-s\nabla F(t) .
$$
Since the signed reference square $s|d|^2$ has Hessian $2I$ and zero gradient there, Taylor expansion gives
$$
\begin{aligned}
 s(|d+p|^2(z)-|d(t)|^2)
  = 2s F(t)+s |p(t)|^2-|\nabla F(t)|^2+O(\rho^3).
\end{aligned}
$$
Indeed $|\xi|^2+2s\nabla F(t)\cdot\xi=-|\nabla F(t)|^2$. Put $n(z)=|(d+p)(z)|/c$, $n_t=|d(t)|/c=g_t/2$. The first-order constraints give $n(z)-n_t=O(\rho^2)$.

The sum at this point of the left sides of (7) with weights $a_t,b_t$ is
$$
     -2 D_{ij} f(z)+2s w_t(n(z)-n_t).
$$
Here $f(z)=f(t)+O(\rho^3)$. Also
$$
  2s w_t(n(z)-n_t)=
   2s W_{ij}\left(n(z)^2-n_t^2-(n(z)-n_t)^2\right).
$$
Summing over the grid cancels both linear terms by (3). The result on the left is $-2\mathcal Q(p)/c^2+O(\rho^3)$.

The right sides of (7) sum with those weights to
$$
     -2\Big(\sum_t w_t\Big)\Delta-
          \sum_{\text{columns }v\text{ of }V}\mathcal L(v)+o(\rho^2).
$$
Apply (4) and (5), obtaining (8). In particular the same displacement tests the two bands even when their scalar center is free to move.
