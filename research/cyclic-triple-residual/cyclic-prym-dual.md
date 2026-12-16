# Eleven small multipliers and the other 26 Prym labels

Work over $\mathbb C$ on the [fixed member](../../data/cyclic-triple-residual/instance.rec), in record order $(u,v,T,x,y,w)$ with $k=5/7$. By the [fixed-member criterion](cyclic-prym-fixed.md), a single nonzero relation in either of the top Hodge pieces suffices. This gives the following particularly small test.

Let $\Omega_X$ be the holomorphic volume form of the sextic, the simple-pole residue with numerator one. On the chart $T=1$, find a rational three-form $\beta$ with
$$
                         d\beta=vx\,\Omega_X.                         \tag{1}
$$
One may use **any nonzero linear combination** of the following multipliers in place of $vx$ on this chart.
$$
   uw,\ vx,\ vy,\qquad
   w^3,\ y^3,\ xy^2,\ x^2y,\ x^3,\ v^2y,\ v^2x,\ uvw .
$$
Every such test is equivalent to existence of the protected certificate. Below we give a rank-one equation in four rational variables for the first three, and the full table for the 26-dimensional piece. This is a mathematical argument for review. No primitive has been obtained.

## A single differentiation in the original coordinates

In homogeneous coordinates write $L=k(u^3+uyw+vxy)$ and
$$
   F=T^6+LT^3+M,\qquad F_T=6T^2(T^3+L/2).
$$
Take $j=1,2$ and a listed monomial $H$ of degree $j+1$. The degree-six numerator
$$
                      N=H T^{2-j}(T^3+L/2)
$$
belongs to the corresponding box span of [67 labels](cyclic-prym-fixed.md#labels-and-consequences). The 11 numerators are linearly independent by their leading powers of $T$ and distinct spatial monomials. With $U=H/(6T^j)$ we have
$$
              \frac{N}{F^2}=-\partial_T\!\left(\frac U F\right)
                               -\frac{jH}{6T^{j+1}F}.                 \tag{2}
$$
The divergence term contributes an exact projective differential on the complement of the poles. Indeed multiply by the affine six-volume and contract with the Euler field. The primitive of the divergence before contraction is invariant under scaling because $U/F$ has degree $-5$. Cartan's formula gives the assertion, with the usual sign on contraction. The remaining residue is $-jH\Omega_X/(6T^{j+1})$, which on $T=1$ is $-jH\Omega_X/6$. The constants for quadratics and cubics differ, but both are nonzero. This proves the assertion about arbitrary combinations by the fixed-member theorem. The pole along $T=0$ is allowed at the generic point. In (1) one may work on an arbitrary dense open.

## A reciprocal graph equation

Use
$$
 \ell=k(r^3+rd+cd),\quad m=r^6+k(r^3cd+r^2cd+rd^3),\quad
 n=c^6+d^6,\quad b=m-\ell^2/4 .
$$
Write $D=D(1,p,n)$ where for coefficient differentiation we introduce
$$
   D(C,p,n)=C^2p^2-4p^3-4C^3n+18Cnp-27n^2 .
$$
For $h=r,c,d$ corresponding respectively to $H=uw,vx,vy$, set
$$
                            f_-=(p-b)^5(p-m)^4D .
$$
Then (1) for $H$ is equivalent to the following scalar equation over $\mathbb C(r,c,d,p)$.
$$
 \boxed{\displaystyle
      \sum_{i=r,c,d,p}\left(\partial_i H_i-\frac{\partial_i f_-}{6f_-}H_i\right)
             =h\left(1+\frac{\ell^2}{3(p-m)}\right).}                  \tag{3}
$$
These derivatives include the substitutions above. There are no restrictions on rational poles. The exponent on the cusp $D$ is now one.

To see the transfer for all 26 labels $N$, use the [genus-four coordinates](cyclic-prym.md#finding-the-curve)
$$
      v=1,\qquad u=rw^2,\qquad x=cw^3,\qquad y=dw^3,\qquad s=w^6 .
$$
Write $w^3 N=h(r,c,d)s^i T^j$. In this section $j$ is the $T$ exponent of the box monomial. On the auxiliary curve use $F=T^6+\ell sT^3+1+Cs+ms^2+ns^3$. The 26 labels are precisely the four types below. We first differentiate with respect to **independent** coefficients $C,m,n,\ell$ at fixed $p$ and only afterwards set $C=1$ and substitute $r,c,d$.

| $i$ | $j$ | Count | Derivative | Right side for $f_-$ divided by $h$ |
|---:|---:|---:|---|---|
| 1 | 1 | 4 | $C$ | $-\ell D_C/(6D)$ |
| 2 | 1 | 15 | $m$ | $\ell(5/(p-b)+4/(p-m))/6$ |
| 3 | 1 | 4 | $n$ | $-\ell D_n/(6D)$ |
| 1 | 4 | 3 | $\ell$ | $1-5\ell^2/(12(p-b))$ |

The original relative residue is, up to common sign and volume normalization, the stated derivative of $T\,ds/F_T$. This follows by differentiating the simple pole with numerator $T$, with $s$ fixed. The factors $s,s^2,s^3,sT^3$ appear in that order. By the [two opposite-character traces](cyclic-prym-traces.md#the-remaining-prym-line), $T\,ds/F_T$ corresponds in both directions up to nonzero constants to
$$
               \frac{\ell y\,dp}{2(m-p)(p-b)D}
                         =\frac{\ell\,dp}{2Y_-},
 \qquad Y_-=\frac{(m-p)(p-b)D}{y},\quad Y_-^6=f_- ,
$$
where $y^6=(p-b)(p-m)^2D^5$ is the earlier cover coordinate. For the $C$ variation normalize by $s'=Cs,\ p'=p/C^2,\ m'=m/C^2,\ n'=n/C^3,\ \ell'=\ell/C$. With $Y_-'=Y_-/C^4$ both relative differentials acquire exactly the same factor $C$ on passing to the primed coordinates. Thus the same constants work for differentiation in $C$.

Differentiating $\ell/Y_-$ and omitting the common factor $1/Y_-$ gives the table. Changes of horizontal lift contribute relative exact terms, which are absolute exact after wedging with $h\,dr\wedge dc\wedge dd$. Use the [trace and change-of-lift argument](cyclic-prym-traces.md#absolute-exactness-and-the-protected-density) in both directions and project to the appropriate deck character. At the central coefficients the same traces act for every row, so this gives equivalence for arbitrary linear combinations.

For the quadratic multipliers in (2), the combined box label uses $h$ times the last row and $h\ell/2$ times the second row. Each monomial of $h\ell$ occurs as a second-row factor. The $p-b$ poles cancel, giving (3). For example $H=vx$ gives $h=c$ and $N=vxT(T^3+L/2)$.

## Moving the coordinate with the graphs

Alternatively put
$$
             p=m+a\ell^2,\qquad \Delta=D(1,m+a\ell^2,n),\qquad
             g_-=a^4(a+1/4)^5\Delta.
$$
Use $r,c,d,a$ as variables and $g_-$ in the left side of (3). In the same order the four right sides, divided by $h$, are
$$
                 -\frac1{6\Delta}
                    \left(D_C,\ D_p,\ D_n,\ 2a\ell D_p\right) .         \tag{4}
$$
Evaluate these derivatives of $D(C,p,n)$ after differentiation. Indeed $f_-=\ell^{18}g_-$ and $\ell\,dp/Y_-=da/(Y_-/\ell^3)$ as relative differentials. Now take all four parameter derivatives at fixed $a$. For a velocity with $\dot p$ the change from the preceding table is the relative derivative of $\ell\dot p/Y_-$ before the coordinate substitution. This gives (4) even for the $\ell$ row with varying Jacobian. Thus all 26 numerators can be tried with just the cusp in their displayed denominators. This does not limit the poles of a primitive.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_traces.py"
python3 -B "$d/cyclic_prym_dual.py"
~~~

The [replay](cyclic_prym_dual.py) checks the protected coefficients, all labels and multipliers, the combination for (3), normalization and changes of lift. It uses SymPy, NumPy and PyYAML. See the [arithmetic replay](cyclic-prym-fixed.md#exact-replay-and-independent-calculation) for why any one relation would suffice. Prepared with OpenAI Codex assistance.
