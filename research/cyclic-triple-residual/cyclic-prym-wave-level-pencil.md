# Why the elliptic point must move in more than the a direction

**Selection rule for review at the protected coefficients.** In the [elliptic pencil](cyclic-prym-wave-tripling.md) allow **any** $\lambda$ algebraic over $\mathbb C(a)$. No finite collection of these levels gives a nonzero [compact target](cyclic-prym-wave-targets.md) in the full wave equation, even allowing arbitrary order poles at their positions and all seven third-order adjoints. In particular adding further $z$ dependence to the weights of the tripling construction cannot complete it. The obstruction here uses only compactness and tangency. The levels themselves must change.

We solve a larger problem first. Allowing the level motion to act independently of the two-form leaves exactly **two relations**, from the radial vector in the plane and simultaneous rescaling of $z$ and $D$. The first rescales the fibers. The second suggests using a second elliptic coordinate with nontrivial $z$ dependence. This note applies to levels over the $a$-line only. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

[Finite replay](cyclic_prym_wave_level_pencil.py). Prepared with OpenAI Codex assistance.

## Regularity bounds using the whole z-line

Use the [linear lift](cyclic-prym-wave-series.md#the-lift-independent-of-the-level), including its notation $A,B,s,b,C,h,p,q$. The cubic coefficients are those of the [tripling note](cyclic-prym-wave-tripling.md#a-rational-level-with-an-invariant-differential), independent of the use of $B,C$ here. Recall
$$
\begin{gathered}
 k=5/7,\quad D=z^2-4-4ak^2,\quad \gamma=27 z^2,\quad
 r^2=I,\qquad J=d r^3,\qquad \lambda=4-d^2,\\
 \Lambda=2r J_u-3dr^2 I_u,\qquad
 W=\ell r,\quad
 \ell^6=a^4(1+4a)^5D^3\lambda/\gamma .
\end{gathered}
$$
Take $d$ over $K=\overline{\mathbb C(a)}$. Assume $d\lambda\ne0$. The constant elliptic positions, including the remaining special levels, have zero elliptic differential and cannot supply the moment.

Every such curve is smooth over the generic $z$. Indeed the [37 critical levels](cyclic-prym-wave-nodal.md#selecting-the-poles) at $z=8,9$ give disjoint spectra at $a=1$ modulo $1009$, by the replay. Their two monic characteristic polynomials in the level variable therefore have no common root over $K$. A level in $K$ critical identically in $z$ would be a root at both specializations, as the coefficients are regular there. The base point and slope conditions hold for the generic $z$ independently of the level. As a smooth complete intersection the curve is geometrically integral.

Start with a holomorphic two-form on a proper model of the position field, allowing an extra finite cover. As in [reconstruction](cyclic-prym-wave-reconstruct.md#what-compact-weights-would-require), trace down, project to the inverse deck character and apply the normalized lift. Over $K(z)$ use $f_j=(p_j,q_j)$ for $j=z,a$, indexed by the 25 monomials $u^i x^l r^\epsilon$, $\epsilon=0,1$, $n=i+l+\epsilon\le4$. The two restrictions with one base differential set to zero are, up to sign,
$$
  \frac{\lambda}{\ell}(p_a+r q_a/d)\frac{dx\wedge dz}{\Lambda},
       \qquad
  \frac{\lambda}{\ell}(p_z+r q_z/d)\frac{dx\wedge da}{\Lambda}.           \tag{1}
$$
The subtraction of the normalization term has no effect here. In these expressions $\ell$ is a nonzero multiple over $K$ of $\sqrt D/Z$, with $Z^3=z$. One may work over a finite curve cover carrying the parameters and their derivatives, then extend to $K$. The projected coefficients after removing the sheet factor are rational in $z$.

Define
$$
    l_n=\left\lfloor\frac{2n-8}{3}\right\rfloor+1,\qquad
    t_{n,\epsilon}=\left\lfloor\frac{n+\epsilon-7}{2}\right\rfloor+1 .
$$
Use $\mathcal B_j$ for the space in which each indicated coefficient is a linear combination over $K$ of
$$
                 z^i D^{t_{n,\epsilon}},\qquad
      l_n\le i\le 2-\epsilon-2t_{n,\epsilon}+j .                          \tag{2}
$$
We claim
$$
                f_a\in\mathcal B_0,\qquad f_z\in\mathcal B_1 .
$$
The dimensions are 124 and 149.

Here are the details for proper input. Work before subtracting the normalization term, wedging with $da$ or $dz$ to extract the mixed coefficients.

* At any finite $z$ off $zD=0$ both polynomials have regular coefficients. On the affine complete intersection the residue volume generates the dualizing sheaf. A regular top form on a resolution maps into this sheaf by proper trace, agreeing on the smooth locus. One can apply this on the threefold over an open in the $a$-curve, with $\ell$ adjoined étale locally. Indeed the two monic reductions for $r^2,u^6$ give a free algebra over the polynomial ring in $x$ over the base, with basis $r^\epsilon u^i$ for $i\le5$. This gives flatness and the integral model from the generic curve. Thus the regular coefficient of the volume has its normal polynomial over the local base, even if the special curve is singular.
* At the other places use the following scalings after clearing fractional orders. The orders are in the local parameter $t$ of the first column, and the orders of the indicated coordinates specify the factors to remove.

| $t$ | $x,u$ | $r$ | $\Lambda$ | order of $dx\wedge dz/(\ell\Lambda)$ in log coordinates at fixed $a$ |
|---|---:|---:|---:|---:|
| $z$ | $-2/3$ | $-2/3$ | $-2$ | $8/3$ |
| $1/z$ | $0$ | $-1/2$ | $-5/2$ | $13/6$ |
| $D$ | $-1/2$ | $-1$ | $-7/2$ | $7/2$ |

For clarity the tests use the generic points of **all** components in the scaled chart. In scaled coordinates $X,U,R$ at zero the equations become $R=\pm kX$ with
$$
               27(U^6+X^6)+(2\mp d)k^3 X^3=0.
$$
They are reduced with generically separable projection to $X$. At infinity the equations are
$$
          R^2=3(k+2ak^2 X)U,\qquad
             U^6+X^6+1+ak^2 X^2U^2=0 .
$$
They have the same properties by separability of the second equation over $K(X)$ and the unit test for the right side of the first there. At $D=0$ the leading equations have $R^2=\alpha^2+\beta XU$ with $\alpha,\beta\ne0$, and the top degree six part of the other equation is a unit times $U^6+X^6$. Indeed $t m$ tends to $\alpha=4a^2 k^4$, and $\beta=6za k^2(4ak^2+2k)$ there. The twelve intersections at infinity are simple since the six slopes have $XU\ne0$. Every projective curve component meets that hyperplane, so the complete intersection is reduced and the monic reductions give generic separability. In each case the two scaled equations retain the same normal monomials. The nonzero generic Jacobian gives the orders of $\Lambda$ in the table.

In particular a leading sum of the 25 monomials cannot cancel on every component. The generic charts with fractional powers cleared map to the proper model by the valuative criterion and the pulled-back holomorphic form is regular there. For $f_a$ one therefore requires strictly positive order against $dt/t$ in the last column, including the coefficient and monomial. This gives exactly the lower bounds $l_n,t_{n,\epsilon}$ and degree bound $2-\epsilon$ at infinity in (2). For $f_z$ at zero and infinity use the coefficient against $dX\wedge da$ at fixed $t$. This removes the logarithmic order of $dz$, respectively $1,-1$, and now order zero is allowed. The weaker bounds $l_n,3-\epsilon$ suffice. At $t=D$ this test uses $D_z f_z+D_a f_a$ up to a unit. Removing the order one from $dz$ gives a bound at least as good as $t_{n,\epsilon}$. Since $D_z$ is a unit and $f_a$ already satisfies the bound, the same holds for $f_z$. This proves the claim.

## Relaxing the motion

Use the 180-row lift with $f_z$ and $V=(A,B)$ as free inputs. Write $N(f_z,V)$ for the resulting $f_a$. With $E$ inserting six zero rows at the end of the first group of 15, impose
$$
 \begin{aligned}
     N(f_z,V)&=f_a,\\
     (-2B,A)+\lambda (2C,b)&=E g,\qquad g\in\mathcal B_0 .              \tag{3}
 \end{aligned}
$$
The actual tangencies have $g=(\lambda_a p_a,\lambda_a q_a/(3d^2))$, since $\lambda_z=0$. We allow arbitrary $g$ in the displayed space. Use the equations at the eighteen values $z=3,\ldots,20$, with one independent $V$ at each. All data matrices are regular at these values over $K$ by the 180-row determinants in the replay. We address possible poles of $V$ below.

**Claim.** For every finite $\lambda\in K$, the $1008$ by $955$ system (3) on the 124, 124, 149 and $18\cdot31$ slots of $f_a,g,f_z,(V_i)$ has exactly the following two solutions up to linear combination. Use the two vector fields
$$
     v=\mathcal E=u\partial_u+x\partial_x,\qquad
     v=\mathcal Z=z\partial_z+\frac{2(1+ak^2)}{k^2}\partial_a .
$$
In the second case $vD=2D$. For either use
$$
    p=0,\quad q=I v,\quad s=b=C=0,\quad h=cI,\quad
    A=vI-\tfrac{2c}{3}I,\quad B=vJ-cJ,\qquad c=6,2
                                                                         \tag{4}
$$
respectively. Take $g=(-2B,A)$. Substitution verifies the lift. The top degree of $J$ cancels in $B$. The bounds follow directly from (2). For example $\mathcal Z$ preserves orders at $z=0,D=0,\infty$, and $I$ and $J-\gamma(u^6+x^6)$ obey the bounds of the second and first groups in $\mathcal B_0$ respectively. The two vectors are independent even on the coefficient columns without the $V_i$.

### Controlling the pencil at infinity

We prove the claim over the characteristic zero field. The replay supplies lower bounds by reduction at $a=1$ modulo $1009$. Write the pencil as
$$
                         A_*+(\lambda-580)B_* .
$$
At $\lambda=580$ the rank is 953 by the replay and (4). Quotient the unknowns by (4), which are in both kernels. Use the 953 independent columns as a complement and now regard $A_*,B_*$ as maps from this quotient of dimension 953.

The image of $B_*$ in each 56-row group is precisely the last 31 entries $(2C,b)$ subject to
$$
       [u]b=0,\qquad [x]b=-\frac{e}{3\gamma}[u^5]C,\qquad e=[xu]I.          \tag{5}
$$
Here $b$ has degree at most one. Indeed in the [highest degree calculation](cyclic-prym-wave-reconstruct.md#algebraic-matching-and-closedness) the plane part of $p$ in degree six is
$$
       \frac{3s_5+C_5}{6}(u,x)+l(x^5,-u^5),\qquad
                s_5-C_5/3=2(l_u x^5-l_x u^5).
$$
The omitted $u^6$ terms force $l_u=0$, $l_x=[u^5]C/3$. The top part of $pI=2Is-bJ$ with $I_2=k^2 x^2+e xu$ gives (5). Conversely the replay gets rank 22 from the 31 local output slots alone at every sample. Thus $\operatorname{rank} B_*=396$.

The essential upper bound on the finite part of the pencil follows from
$$
        \dim\{w:B_*w=0,\ A_*w\in\operatorname{im}B_*\}\ \ge\ 110.           \tag{6}
$$
Here are explicit sources of the dimensions, before taking the quotient by (4).

1. Use only $g$, with arbitrary first group and second group of degree at most one. This gives 108 dimensions by (2). The constant coefficient in the second group already lies in (5), as does the entire first group with the indicated six zeros. To absorb any remaining linear terms in the second group, adjust $V$ at each sample by (4) for the plane translations $v=\partial_u,\partial_x$, using $c=0$. They leave $f_a,f_z$ zero and have $b=C=0$. In the quotient by (5) their pairs $(-2B,A)$ map to independent linear terms. Explicitly the two tests on a pair $(P,Q)$ with $\deg Q\le1$ are $[u]Q$ and $[x]Q+e[u^5]P/(6\gamma)$. The two pairs give $(0,-e)$ and $(e,2k^2)$, with $e$ nonzero at each sample over $K$.
2. Include the two solutions (4). They are independent of the preceding 108, using the nonzero base component for $\mathcal Z$ and the quadratic part of the second group of $g$ for $\mathcal E$.
3. Two more dimensions come from $v=\partial_z,z\partial_z$. Again use (4), now with $c=2v(z)/z$, so $B$ has degree at most four. Here $f_a=0$, $f_z=(0,I v(z))\in\mathcal B_1$. For $g$ use first group zero and second group
$$
                      \frac{v(D I_2)}D .
$$
This lies in (2), since $D I_2$ has coefficients polynomial of degree at most three in $z$. Its difference from the quadratic part of $A$ is a multiple of $I_2$. Correct that difference locally by the radial vector, whose $A_2=-2I_2$, and correct the remaining linear tests by the translations. Thus $B_*w=0$ and the constant part of the pencil on $w$ lies in the image prescribed by (5). These last two vectors are independent modulo the others by their $f_z$ and zero $f_a$.

Removing the two solutions gives (6).

### The finite test

Use the rows of an invertible 953-row restriction of $A_*$ chosen by the replay. Denote restriction to these rows by brackets and set
$$
       T=[A_*]^{-1}[B_*],\qquad R=B_*-A_*T .
$$
The stacked matrices $RT^j$, starting at $j=0$, have ranks at least
$$
                         55,\ 110,\ 165,\ 220,\ 275,\ 286
$$
for one through six blocks. The replay keeps just independent rows of $R$ for these lower bounds. On the other hand, the space
$$
                      \{x:B_* x\in A_*\ker B_*\}
$$
has dimension at least $953-396+110=667$ by (6) and injectivity of $A_*$. It is killed by every $RT^j$, since there $B_*x=A_*Tx$ and $T^2x=0$. Thus it is the whole common kernel of even the first six blocks. A nonzero kernel vector for a finite $\lambda\ne580$ would be an eigenvector of $T$ with eigenvalue $-1/(\lambda-580)$ killed by $R$. This contradicts $T^2 x=0$. The claim follows, including all values that might be exceptional for a solve with a fixed level. The bound (6) is important here since a pencil can acquire extra finite roots on lifting the coefficients from a finite field.

## Returning to compact input

Even if initially defined over the field in $z$, $V$ cannot have a pole at a sample. Its leading coefficient there would give a solution of (3) with only that one $V_i$ nonzero. This is impossible by the claim. We may therefore apply (3) to the actual compact weight. Its $q_a$ is a multiple over $K$ of $I$ and $p_a=0$. In particular $[u^3]q_a=0$. Since $[u^3]A=\lambda_a[u^3]q_a/(3d^2)$, the [interpolation formula](cyclic-prym-wave-reconstruct.md#full-trace-of-the-constructed-weights) gives zero second moment. This holds for each level after proper trace of the extra data. It survives the sums over conjugates and parity.

For application to the full wave equation, use the [compactness step for arbitrary adjoints](cyclic-prym-wave-ramified.md#why-arbitrary-adjoints-and-poles-give-the-same-obstruction). A nonzero compact target realized on these positions would give a point on the same support with nonzero compact output in the proper quotient. Some holomorphic form on that point would give nonzero second moment. This contradicts the calculation. The result includes the full [tripling level](cyclic-prym-wave-tripling.md) with no restriction to its original 25 forms.

A constructive consequence is to change the level **along the $z$-curve**. For instance take a second point $P_z$ on the same elliptic curve using $U=z$, and use $3P_b+P_z+T$ with the point $P_b$ of the tripling construction and a constant translation $T$. In the elliptic differential this adds $dz/V_z$, which drops out on wedging with the displayed lift in (4) of that construction. The absolute moment is preserved. For a compact lift the extra term now matters. It suggests using the sum point itself as the parameter of the surfaces, where any correction divisible by its differential would preserve the test.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_level_pencil.py
~~~

Use Python 3.10 or later, NumPy, SymPy and python-flint 0.9. The program verifies the two critical spectra, the lift matrices, (5) on each sample, the linear part ranks, the pivot solve and the six stacked ranks. The integer arrays contain only small sums and products before reduction modulo $1009$. The regularity, variable-level argument and use of the compact image are for mathematical review.
