# A prescribed extension test on the cubic quotient

**Result for review.** On the [protected sextic](../../data/cyclic-triple-residual/instance.rec), one can test a proposed support using only top forms on a smooth threefold and their restrictions to one explicit subscheme. There is no two-form to guess and no need to compute periods. A **failure** of extension in (2), for just $Q=vx$, would prove existence of the protected certificate. We do not have such a failure. There is a complementary [adjoint interpolation test on $X$](cyclic-prym-adjoint.md) using the polynomial defining the proposed divisor.

## The datum

In the [fixed notation](cyclic-prym-dual.md#a-single-differentiation-in-the-original-coordinates), let $F=T^6+T^3 L+M$ define $X$, and take
$$
 W=\{Z^2+LZ+M=0\}\subset\mathbb P(1,1,1,1,1,3),\qquad
 R=\{Z=0\}\subset W .
$$
The cubic quotient map is $Z=T^3$. The vertex is absent, $W$ and $R$ are smooth by smoothness of $X$, and $R$ is the spatial sextic $M=0$ in $\mathbb P^4$. Adjunction gives $K_W=-2$ and $K_R=1$ in hyperplane units.

Take any morphism $g\colon Y\to W$ from a smooth projective complex threefold with image not contained in $R$. Put $\mathcal L=g^*\mathcal O_W(1)$, $B=\operatorname{div}(g^* Z)$. First use a model with $B$ supported on a simple normal crossings divisor. For $j=1,2$ put
$$
                 D_j=\lfloor j B/3\rfloor,\qquad
                 \mathcal A_j=\omega_Y\otimes\mathcal L^j .
$$
Let $Q$ be a spatial polynomial of degree $j+1$. Regard it as a section of $\omega_R(j)$. **Lift this section locally** near $R$ to a three-form on $W$ twisted by $j$. Pull back to $Y$, then reduce modulo the ideal of $D_j$, keeping its multiplicities. This defines
$$
                    \theta_{j,Q}\in H^0(D_j,\mathcal A_j|_{D_j}).
$$
In fact the difference of lifts is locally $Z\eta+dZ\wedge\xi$ in a trivialization. Its pullback has order at least $m-1\ge\lfloor jm/3\rfloor$ on every component of multiplicity $m\ge1$ in $B$.

For a formula use the spatial projective volume $\Omega_4$ obtained by contracting affine five-volume with the Euler vector field. Write $F_i=M_i+Z L_i$ for the spatial partials. Near $R$ use, up to a fixed sign,
$$
        \theta_{j,Q}=
          \left.g^*\left(Q\frac{\iota_{\partial_i}\Omega_4}{F_i}\right)
            \right|_{D_j}
                  \quad\text{where }F_i\ne0.                          \tag{1}
$$
These are lifts by the hypersurface residue description of adjunction on $R$. The restriction in (1) takes values of a line bundle, including normal coefficients when the subscheme is thickened. It does not pull a three-form back as a differential on a surface.

## The test

Use a smooth projective model $Y'$ of the pullback algebra $T^3=g^*Z$, with all components and maps $q\colon Y'\to Y$ and $f\colon Y'\to X$. The class below is the top Hodge symbol of a double-pole residue. Then
$$
\boxed{\quad
 f^*[Q T^{2-j}(2T^3+L)]_X=0\ \text{in }H^1(Y',\omega_{Y'})
 \quad\Longleftrightarrow\quad
 \theta_{j,Q}\in\operatorname{im}\!\left(
       H^0(Y,\mathcal A_j)\longrightarrow H^0(D_j,\mathcal A_j|_{D_j})
                                  \right).
 \quad}                                                               \tag{2}
$$
In particular one needs a **single** extension over all components, including any exceptional components after resolving the branch.

For $j=1$ take $Q\in\langle uw,vx,vy\rangle$. For $j=2$ take
$$
       Q\in\langle w^3,y^3,xy^2,x^2y,x^3,v^2y,v^2x,uvw\rangle .
$$
These are the [eleven independent tests](cyclic-prym-dual.md). On the same $Y$, either extension succeeds for all eleven or the maps $Q\mapsto[\theta_{j,Q}]$ into the two cokernels are both injective. Indeed a nonzero pullback pairs nontrivially with a $(0,2)$ class on $Y'$, hence the projected Gysin in type $(3,1)$ is nonzero by conjugation. Apply the [single-support theorem](cyclic-prym-single.md) to a contributing component and use duality. Its image supports all the labels, so the prescribed-support criterion applies to the original instance. Conversely take a successful prime divisor in $X$. It cannot lie in $T=0$ by the nontrivial rotation characters. Take $Y$ to resolve its image in $W$ and then resolve $B$. A component of $Y'$ is birational to that prime divisor. Pullback to it is nonzero for every nonzero listed combination, by the same theorem and invariance under further resolution. Thus some $g$ fails extension for $vx$ if and only if there is a protected certificate.

### Proof of (2)

Write $N=Q T^{2-j}(2T^3+L)$. On the open $F_i\ne0$ of $X$ the vector $n_i=(N/F_i)\partial_i$ lifts the degree-six normal section $N$. This uses the projective Euler sequence. Contracting the differences of lifts with the volume of $X$ represents the top symbol in $H^1(\Omega_X^3)$ up to a common nonzero factor, by the normal connecting map or the [double-pole computation](cyclic-prym-fano.md#the-trace-of-one-conjugate-symbol).

Subtract the meromorphic normal lift
$$
                      n_T=\frac{Q}{3T^j}\partial_T,
         \qquad F_T=3T^2(2T^3+L).
$$
The tangent differences contracted with the volume give a rational zero-cochain. Its components at the spatial indices are, up to common sign,
$$
                 \beta_i=\frac{1}{3T^j}\,
                         Q \frac{\iota_{\partial_i}\Omega_4}{F_i} ,
                 \qquad \beta_T=0 .
$$
Indeed take the residue volume using the $i$-th normal lift of one and contract once more. The two contractions at $i,T$ leave the indicated spatial form. This cochain is regular off $T=0$ on the respective opens. Its differences are the regular cocycle above, including at points where $2T^3+L=0$.

After pullback to $Y'$ the class vanishes exactly when there exists a rational top form with the same principal parts as this cochain. To see both directions, on a refining affine cover subtract a regular cochain whose coboundary equals the given cocycle, or subtract the rational form to get such a regular cochain. Work on an equivariant resolution. Averaging for the deck group lets us take the rational form of character $\omega^{-j}$ for $T\mapsto\omega T$. After fixing the common constant, such a form is exactly $q^*\alpha/T^j$ with $\alpha$ a rational section of $\mathcal A_j$. This follows by descent over the generically étale cubic algebra, even in the split case.

For a local rational twisted top form $a$ downstairs, regularity of $q^*a/T^j$ requires order at least $\lfloor jm/3\rfloor$ at a divisor where $Z$ has multiplicity $m$, including $m=0$. Indeed with ramification index $e$ the upstairs order is
$$
           e(\operatorname{ord}a+1)-1-ejm/3 .
$$
Here $e=3/\gcd(3,m)$ and the last product is integral. These bounds also suffice on a resolution. In crossing coordinates $z_i$ write a top form of the required orders using $dz_i/z_i$ at each branch component. Its coefficient after division by $T^j$ contains $\prod_i z_i^{\lfloor jm_i/3\rfloor+1}/T^j$. This has strictly positive integral order at every divisor above the branch. The pullback of the logarithmic wedge has at most a simple pole there since two normal logarithmic factors wedge to zero. Elsewhere ordinary regularity suffices.

Apply this criterion to the difference between $\alpha$ and each lift in (1) and to $\alpha$ itself off the branch. The principal parts match exactly when $\alpha$ is regular and extends the prescribed section. This proves (2).

### Before resolution

If $Y$ is smooth but $B$ is arbitrary, replace the ideal of $D_j$ by the multiplier ideal $\mathcal J(Y,jB/3)$ everywhere in the downstairs extension test. In fact for a log resolution $\pi$ this ideal is
$$
                 \pi_*\mathcal O(K_{\widetilde Y/Y}
                                     -\lfloor j\pi^*B/3\rfloor).
$$
The top form and all local differences pull back with exactly the relative canonical correction in this formula. Global twisted top forms on $\widetilde Y$ with pullback twist descend by regularity in codimension one. This proves the assertion without a cohomology vanishing theorem. In particular a candidate with log canonical threshold greater than $1/3$ fails to give a certificate.

## A formula on marked lines

Here $Y$ carries a family of the [weighted lines](cyclic-prym-frame-product.md#a-normalized-frame), with spatial rank-two subbundle $S$ of the trivial five-bundle. On $P=\mathbb P_Y(S)$ of vector lines let $e\colon P\to W$ be evaluation and let $q_0$ be a section with $g=e q_0$. Put $\mathcal H=\det S^*$. The Jacobian determinant of evaluation is the pullback of a section
$$
         \sigma\in H^0(Y,\omega_Y\otimes\mathcal H)
$$
since $\omega_P\otimes e^*\omega_W^{-1}=\pi_P^*(\omega_Y\otimes\mathcal H)$. Along $B$ the vertical derivative $b_{q_0}$ of the binary cubic at the mark is a section of $\mathcal H\otimes\mathcal L$ since the relative cotangent there is $\mathcal H\otimes\mathcal L^{-2}$. With matching orientations one has
$$
             b_{q_0}\theta_{j,Q}=\sigma\, Q(g)
                                 \quad\text{on }D_j .                 \tag{3}
$$
Indeed near $R$ choose a local generator of the twisted canonical bundle of $W$ written as $dZ\wedge\eta$ in local coordinates, with $\eta$ giving adjunction. Pull back to $P$ and evaluate on a vertical tangent and the three tangents to the marked section. All terms with a horizontal derivative of the marked $Z$ vanish modulo $D_j$. The surviving term gives (3). When $b_{q_0}$ vanishes one must still use (1) or check the full congruence without cancelling a zero divisor.

For example on a normalized frame $Z=9(1+t^3)$ use the trivializations on the affine chart. At each root, $1/Z'(t)=-t/27$. Thus for $Q(h(t))=a_0+a_1t+a_2t^2$ the data in (3) divided by the common form factor are
$$
                   (a_2-a_0t-a_1t^2)/27 .
$$
Modulo a polynomial of degree one the only remaining term is the [middle coefficient](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic). Cubic $Q$ give a polynomial of degree at most two on the roots. These are local identities on the frame open. The existence of a simultaneous **global** lift on a projective model is the issue in (2).

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_dual.py"
python3 -B "$d/cyclic_prym_contact.py"
~~~

The [replay](cyclic_prym_contact.py) checks the cochain contraction, the orders for every residue class of the multiplicity, the marked determinant identity and the interpolation on the normalized roots. The geometric comparison, descent and extension equivalence require mathematical review. Use Python 3.10 or later with SymPy, NumPy and PyYAML. Prepared with OpenAI Codex assistance.
