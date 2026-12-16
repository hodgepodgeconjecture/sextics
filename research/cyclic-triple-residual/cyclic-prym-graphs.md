# Five graph formulas for all 41 first-layer labels

There is a family through the [protected sextic](../../data/cyclic-triple-residual/instance.rec) on which **one relation suffices** while the two branch graphs and the cusp keep particularly simple equations. This is an alternative to [the arithmetic plane](cyclic-prym-plane.md). It costs one more parameter and avoids translating the cubic. For example, a primitive for the single fraction
$$
               \frac{\ell(9n-Cp)}{p-b}
$$
over the generic family would suffice. At the fixed point that fraction corresponds to $T^3w^3$. The subsequent [fixed-member argument](cyclic-prym-fixed.md) proves that solving it just at that point would also suffice.

This is a mathematical argument for review, prepared with OpenAI Codex assistance. The table and arithmetic ranks have an [exact replay](cyclic_prym_graphs.py). There is no protected primitive or Lean solution here.

## Family and equation

Use the [box frame and notation](cyclic-two-parameter-simplicity.md). Over $K=\mathbb C(\alpha,\beta,\gamma)$ take
$$
 F=F_0+\alpha S+\beta(y^3w^3+x^2yw^3+vT^3x^2+u^4xw)+\gamma u^2v^2w^2 .
$$
The protected point is $(5/7,0,0)$. Set $v=1$, $u=rw^2$, $x=cw^3$, $y=dw^3$, $s=w^6$. This gives
$$
\begin{aligned}
 F&=T^6+\ell sT^3+1+Cs+ms^2+ns^3,\\
 C&=1+\gamma r^2,\qquad n=c^6+d^6,\\
 \ell&=\alpha(r^3+rd+cd)+\beta c^2,\\
 m&=r^6+\alpha(r^3cd+r^2cd+rd^3)+\beta(d^3+c^2d+r^4c).
\end{aligned}
$$
In $K(r,c,d,p)$ put
$$
\begin{aligned}
 b&=m-\ell^2/4,\qquad g=(p-b)(m-p)^2,\qquad f=gD^5,\\
 D&=C^2p^2-4p^3-4C^3 n+18Cnp-27n^2,\\
 27D&=4(C^2-3p)^3-(2C^3-9Cp+27n)^2,\\
 U&=9n-Cp,\qquad V=2(C^2-3p),\qquad W=2(p^2-3Cn),\\
 \Lambda&=g_p/g=1/(p-b)+2/(p-m).
\end{aligned}
$$

For a box label $N$ of degree six in the protected sector, factor
$$
       w^3 N(rw^2,1,T,cw^3,dw^3,w)= h(r,c,d)\,s^i T^j .
$$
Use the following right sides, **including** the common coefficient $h$. Extend the table linearly over $K$.

| $i$ | $j$ | Labels | Right side divided by $h$ |
|---:|---:|---:|---|
| 1 | 0 | 2 | $W\Lambda/6$ |
| 2 | 0 | 18 | $U\Lambda/6$ |
| 3 | 0 | 13 | $V\Lambda/6$ |
| 1 | 3 | 4 | $-\ell U/(12(p-b))$ |
| 2 | 3 | 4 | $-\ell V/(12(p-b))$ |

For any nonzero combination of the 41 labels, let $R$ be the resulting right side. It suffices to solve
$$
 \sum_{i=r,c,d,p}\left(\partial_i H_i-\frac{f_i}{6f}H_i\right)=R
 \qquad (H_i\in K(r,c,d,p)).
$$
The derivatives are over $K$, with the displayed substitutions made, so in particular $C_r=2\gamma r$. Poles are unrestricted. The fixed protected numerator uses row three with $h=r^3c^3$, giving one third of [equation (1)](cyclic-prym.md).

## Derivation

The [finite traces](cyclic-prym-traces.md) apply at the generic point. Indeed at the protected point the required parameter map is dominant with the nonzero Jacobian of the original calculation. To normalize the coefficient of $s$, take $s'=Cs$, $p'=p/C^2$, $\ell'=\ell/C$, $m'=m/C^2$, $n'=n/C^3$. The normalized $D',f'$ are $D/C^6,f/C^{36}$. If $Y^6=f$, take $Y'=Y/C^6$. The normalized moments are $U/C^3,V/C^2$. The factors $C^{-1},C^{-2}$ converting the normalized differentials to $ds/F_T,s\,ds/F_T$ therefore give precisely
$$
              U\,dp/Y,\qquad V\,dp/Y
$$
up to the same nonzero constant in the trace. These equalities are relative to the three base variables. Their inverses have the same normalization as before.

Differentiate as in [the change-of-lift formula](cyclic-prym-traces.md#absolute-exactness-and-the-protected-density), keeping $p$ fixed on the new side. On the old side keep $s$ fixed. Use the $C,m,n$ derivatives of $ds/F_T$ for the first three rows, and the $\ell$ derivatives of $ds/F_T,s\,ds/F_T$ for the last two. This gives the double-pole densities with one common sign, since the variation of the fiber equation supplies $s,s^2,s^3,sT^3$ respectively. The factor $w^3$ in the label formula comes from the volume as in [the plane calculation](cyclic-prym-plane.md). Wedge with $h\,dr\wedge dc\wedge dd$ after differentiating in the independent coefficients.

For $\nabla_i X=X_i-Xf_i/(6f)$ on independent coefficients one has
$$
\begin{aligned}
 \nabla_C U-\nabla_p W &= W\Lambda/6,&
 \nabla_n U-\nabla_p V &= V\Lambda/6,\\
 \nabla_m U &= U\Lambda/6,&
 \nabla_\ell X &=-\ell X/(12(p-b))\qquad(X=U,V).
\end{aligned}
$$
The two $p$ derivatives are exact corrections. For the first identity use $UD_C-WD_p=-6pD$ and $U_C-W_p=-5p$. For the second use $UD_n-VD_p=18D$ and $U_n-V_p=15$. This proves the table, including the relative signs between rows. Upon wedging, the same trace in each direction works for all rows at the central fiber. Thus a primitive of the combined right side gives a generic field relation for the combined labels.

## Why the three velocities suffice

Use the [arithmetic simplicity proof](cyclic-two-parameter-simplicity.md) with the three displayed velocities in order. They preserve the same weight. Here are all the changed linear algebra inputs. For the maps $L_i$ from layer one to two and $N_i$ from layer two to three, the integer matrix
$$
 \sum_{0\le i\le j\le2} (L_i N_j)\otimes K_{ij}
$$
has rank $1066$ modulo both 101 and 109. The $26\times41$ binary blocks $K_{ij}$ are generated in lexicographic order by the replay with seed 42. Either full rank proves a nonzero integer determinant, so the injection works at all sufficiently large primes. Applied to both directions as in the two-parameter argument, this still forces equality of the normalized end projection ranks, hence either both zero or both full.

The stacks of $L_i$ and $N_i^{\mathsf T}$ have rational ranks 98 and 68. Starting with the first stack and alternating, remove all coordinates whose unit vector lies in the row span restricted to the remaining columns. The sizes are
$$
                       119,\ 65,\ 24,\ 4,\ 1,\ 0 .
$$
All these row identities persist outside finitely many primes. This eliminates a middle-only vector of a stable subspace or its annihilator by transporting only coordinate support between the two prime classes. The Fermat reductions, specialization at the protected point and homogeneous reconstruction of the two-parameter proof apply without change. In particular the constants of a relation can be extended finitely by normalization and trace. The finite checks concern the deduction from **one** relation. They do not furnish it.

## Verification

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_graphs.py
~~~

The density counts are checked in [the plane replay](cyclic_prym_plane.py) and depend only on the box weights. The five formulas also apply to the fixed member independently of the simplicity argument.
