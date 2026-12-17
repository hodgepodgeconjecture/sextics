# A field calculation with two lines at a common root

**Test for review.** Use the [marked root coordinates](cyclic-prym-root-lines.md#normalization-at-the-mark) over $\mathbb C$. Take two distinct weighted lines through a general point $b$ of the spatial cone $M=0$. Write
$$
                 s=C_2/C_1,\qquad D b=d_1-d_2,\qquad
                 \ell=D\log s .
$$
Here $D$ is tangent to the cone, since $dM_b(d_j)=-L(b)$ for both directions. Derivations extend uniquely over the algebraic function field extensions. The scale in the two-frame pencil is $t=a_1/a_2$, so that $s=t^6$.

The direction $D$ has zero divergence for the residue four-form $\nu$ on the cone. This gives a way to seek a [closed wedge](cyclic-prym-wedge.md). However, for this pencil **no single wedge equal to the prescribed form** works with its one-form algebraic over the parameter line and its two-form annihilating the difference direction. The obstruction is a determinant of order 90, valid even with arbitrary algebraic extensions in the two-form slot. It leaves open other two-forms, identities modulo exact forms and algebraic periods of the pencil.

Prepared with OpenAI Codex assistance. The result is on the open of distinct lines. For equal weighted lines the ratio of scales is constant. A component not dominating the frame threefold cannot give the required pullback of its volume. The calculation is in the field, and does not discard poles at degenerating frames.

## Divergence at the root

Use the affine cone of the weighted fourfold $W\colon Z^2+LZ+M=0$ and its residue five-form $\nu_W$ from $d^5 b\wedge dZ$. Near a general marked zero lift the moving point to each of the two line incidences. Evaluation on each is étale there by the volume calculation. On the corresponding spatial plane take the vector $v_j$ giving
$$
       Z_j(b+z v_j)=Z+z+C_j z^3
$$
for the binary cubic $Z_j$. Here $v_j=d_j$ at $Z=0$. The derivative and vanishing quadratic coefficient determine the continuation of this choice locally, since in the basis $b,v_j$ the differential of $Z_j$ takes values $3Z,1$ and its Hessian paired with $v_j$ takes values $2,0$. Lift $v_j$ to the vector field on the cone with $Z$ derivative one.

The form $\nu_W$ on the incidence is a three-form from the line space times the ordinary area form in linear coordinates on the spatial plane. Indeed the determinant of the two basis columns and three line variations divided by $2Z+L$ is independent of the point by the [frame identity](cyclic-prym-frame-product.md#a-normalized-frame). The two vertical columns here are the constant basis vectors. Thus the divergence of the lift is the ordinary two-dimensional divergence in this plane.

Omit $j$ for the derivative in the plane. In the radial direction $b$, the derivative of $v$ is $-2v$ by homogeneity. In direction $v$ write the derivative as $A b+B v$. Differentiate the conditions $dZ_j(v)=1$ and $\operatorname{Hess} Z_j(v,v)=0$ to get
$$
                3ZA+B=0,\qquad 6C_j+4A=0 .
$$
The divergence is the trace $B=9ZC_j/2$. The difference of the lifts annihilates $Z$ identically and has zero divergence along $Z=0$. Writing $\nu_W=dZ\wedge\nu_Z$ there and restricting the tangential calculation gives
$$
                      \mathcal L_D\nu=0 .
$$
Indeed $\nu_0$ is the spatial residue $\nu$ up to sign.

For $\mathcal E$ the Euler field and $\mu=\iota_{\mathcal E}\nu$ we have $[\mathcal E,D]=-3D$ and $\mathcal L_{\mathcal E}\nu=-\nu$. Thus a projective two-form with kernel the projected direction takes the form
$$
           \theta=H\iota_D\mu,\qquad
           \mathcal E H=4H,\qquad d\theta=D(H)\mu .                 \tag{1}
$$
The last identity follows by Cartan's formula. The direction is nonzero projectively by uniqueness of the normalization. These identities may also be used on any finite extension, adjoining a free scaling variable to the projective field.

## The scale differential

With the row of six equations on each line denoted by $F_j(b,d_j,C_j)$, take its differential in $(d_j,C_j)$ to be $A_j$ and that in $b$ to be $B_j$. Use the equations of orders one through six, or the six values at $z=1,\ldots,6$ minus the value at zero. In the latter case the calculation is valid at all primes used here. Then
$$
     d\log s=
       \left(\frac{e_6^{\mathsf t} A_1^{-1}B_1}{C_1}-
             \frac{e_6^{\mathsf t} A_2^{-1}B_2}{C_2}\right)db ,
                  \qquad d\log t=\tfrac16 d\log s .
$$
In particular $\ell\ne0$ by the calculation below.

Use the 45 functions $G$ consisting of the 15 quadratic monomials in each of
$$
                b,\qquad d_1,\qquad d_2 ,
$$
dividing the second set by $C_1$ and the third by $C_2$. For each function $G$ take a second column
$$
             B(G)=\frac{DG}{\ell}
                +G\left(\frac{D C_1}{6 C_1\ell}
                                      -\frac{D\ell}{\ell^2}\right).
                                                                    \tag{2}
$$
The 90 columns $G,B(G)$ are independent even over the algebraic closure of $\mathbb C(s)$ in a common algebraic closure of the total field.

To see the obstruction, the required form on the first line is proportional to $C_1^{1/6}G_0\mu$ for $G_0=P(d_1)/(3C_1)-P(b)$ and $P=vx$, by the [root volume](cyclic-prym-root-lines.md#recovering-the-selected-frame-and-the-volume). Suppose it equals $\rho\,d\log s\wedge\theta$ with $\rho$ algebraic over $\mathbb C(s)$ and $\theta$ closed as in (1). Absorb a constant into $\rho$. Wedging forces $H=C_1^{1/6}G_0/(\ell\rho)$. Closedness forces
$$
                          B(G_0)=\frac{s\rho'}{\rho}G_0 ,
$$
contradicting independence. The same reasoning applies to any nonzero combination of the 45 functions, allowing even algebraic functions of $s$ as coefficients since differentiating those only adds first columns.

## A single formal arc

Work modulo 13 at
$$
 \begin{aligned}
 b&=(12,1,9,9,0),\\
 d_1&=(5,6,8,4,3),& C_1&=11,\\
 d_2&=(7,0,11,6,6),& C_2&=5 .
 \end{aligned}
$$
Use 17 variables in this order, placing each $C_j$ just after $d_j$. Take the twelve evaluations on the two lines in order, followed by $M(b)$, $5C_1-11C_2$, $b_v-1$, $b_u-12$, $b_x-9$. The full determinant is 3 and the first twelve equations on the twelve direction and cubic variables have determinant 10. Hence lift to characteristic zero and vary the parameter $s$ freely near $5/11$, replacing the ratio equation by $11s C_1-11 C_2$. On each fiber vary $b_u,b_x$ by $r,r^3$ respectively with $r$ a formal parameter. Both the arc and the differentiated line equations have integral solutions near the lifted seed by the unit determinants.

The [replay](cyclic_prym_root_pair.py) computes the arc modulo $r^{90}$ and takes the first two derivatives along $D$ **independently of the arc direction**. It inserts a second variable $h$ with coefficients $D$ and $D^2/2$ on the coordinates. Coefficients through order two in $h$ are checked by evaluation and interpolation through degree 12, including the base equation. This gives $(\ell,D\ell)=(8,3)$ at the seed. The coefficient matrix for degrees zero through 89 of the 90 columns, interleaving each $G$ with (2), has determinant 8.

The determinant is consequently nonzero for the formal arc on the geometric generic fiber. In detail the same successive implicit solutions work with $s-5/11$ a free formal parameter over the characteristic-zero lift. The determinant is already a unit before inverting that parameter. This gives a germ on the generic fiber with the required nonvanishing. The ordered pair space is geometrically irreducible over $\mathbb C$ by [the permutation group](cyclic-prym-root-lines.md#passage-to-geometric-monodromy) and is smooth at the lifted general point of the germ by the two determinant tests. Its generic function field therefore embeds in the local fraction field with two free spatial parameters and the varying $s$. Any linear dependence over algebraic functions of $s$ would hold there after adjoining the coefficients in an algebraic extension of the parameter field. Substituting the arc preserves that dependence, as the columns have unit denominators there. This contradicts the coefficient determinant. The specialization uses only algebraic data, so the nonvanishing holds also after extending the constants to $\mathbb C$.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_root_pair.py
~~~

Use the dependencies of the [root calculation](cyclic-prym-root-lines.md#replay). The group, divergence and passage from the arc to the geometric generic fiber are arguments for review.
