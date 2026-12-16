# Marked tangencies and the whole pencil of cubic levels

**Result for review on the fixed member.** In the [elliptic product](cyclic-prym-frame-product.md) mark a root of $C=2Z+L(h)$. This is the point where the spatial line touches the branch sextic of the double cover. Even after finite extension, this elliptic mark cannot give the [required pairing](cyclic-prym-area.md#the-test). The same holds at **every constant level $C/Z$**, and for arbitrary elliptic sums of the resulting points, including after isogenies. A successful pole has to leave this group of marks. The argument also excludes all divisors on the original fourfold vertical for the pencil $[T^3:L]$.

The proof treats both the entire pencil and the points of indeterminacy of the product evaluation. It uses the earlier [line dimension calculation](cyclic-line-dimension.md). The geometric arguments require review. Prepared with OpenAI Codex assistance. The [replay](cyclic_prym_tangency.py) checks the identities used below.

## 1. All levels on the original fourfold

Use
$$
 \begin{aligned}
 k&=5/7,\qquad L=kL_0,\qquad L_0=u^3+uyw+vxy,\\
 M&=u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2xyw^2+uvy^3w),\\
 X&\colon T^6+T^3L+M=0 .
 \end{aligned}
$$
For each constant $\alpha$ consider $H_\alpha$ on $X$ given by $T^3=\alpha L_0$, using $L_0=0$ at infinity. Use reduced support at zero. **Every such threefold has zero $H^{2,0}$ on a smooth projective resolution.** In particular their Gysin images in type $(3,1)$ vanish. The following critical-point argument works simultaneously for all levels.

### The critical points in the spatial projective space

Call a point of $\mathbb P^4$ critical if for some scalar $a$ on a choice of representative,
$$
                              dM=a\,dL_0 .                             \tag{1}
$$
Here the differentials are the full homogeneous gradients. We claim there are only finitely many such points. We give the details of specialization since dropping the component $dL_0=0$ from a projective rank test can otherwise introduce extra limits.

Work first over a valuation ring at $5$ with spatial coordinates integral and at least one a unit. The reduction of $M$ is the Fermat sextic. In particular the gradient of $M$ never vanishes at a projective point, also in characteristic zero. In any specialization of (1), $a$ must be integral. Otherwise $dL_0$ reduces to zero, forcing one of the following cases.

* If $y$ is a unit, the reduced point is the $y$ axis. The equations in $w,v,x$ give $au,ax,av$ integral since $y$ is a unit. Thus $a(uw+vx)$ reduces to zero, contradicting the $y$ equation.
* Otherwise the reductions satisfy $u=y=vx=0$. If $x$ is a unit, $axy$ is integral so $avy$ reduces to zero, contradicting the $x$ equation. The case of a unit $v$ is the same with $v,x$ interchanged.
* This leaves the $w$ axis. Then $auy$ is a unit by the $w$ equation. Integrality of $axy,avy$ implies both $x,v$ have valuation at least that of $u$. Hence $uw+vx$ has valuation exactly that of $u$, making $a(uw+vx)$ nonintegral.

The finite reduced multiplier is a unit, since the reduced gradient of $M$ is nonzero. For $y=0$ the only reduced point is the $u$ axis. In the affine chart $y=1$ the five reduced equations read
$$
 u^5=a(3u^2+w),\qquad v^5=ax,\qquad x^5=av,\qquad
 1=a(uw+vx),\qquad w^5=au .                                          \tag{2}
$$
Thus $1=w^6+x^6$ and $u=w^5/a$. If $x=0$ then $v=0$ and $w^6=1$. If $x\ne0$ then $v=\xi x$ for $\xi^6=1$ and $a=x^4/\xi$. When $w\ne0$ we have
$$
                        w^{24}=3w^9 a^4+a^6 .                        \tag{3}
$$
This gives finitely many $a$ in the first case. In the second case it gives finitely many $(x,w)$ since it is a nonidentity on the smooth irreducible Fermat plane curve $1=w^6+x^6$, as is seen at $w=0$. Points with $w=0$ are already finite by the other equations.

This proves finiteness in characteristic zero. Indeed take the projective closure of the critical locus over the valuation base. Any specialization from characteristic zero satisfies the preceding restrictions by the valuative argument, including after ramified extension. Equivalently one can take the closure of the graph of the multiplier in the projective completion of its degree-three line bundle. No point at multiplier infinity lies in the special fiber by the same calculation. Every point of that fiber is reached by specialization from the dense generic locus, by taking a curve to it and normalizing. Upper semicontinuity for the proper closure now bounds the generic dimension by zero. The locus is defined over $\mathbb Q$, so this applies over $\mathbb C$. In particular the points in (1) are algebraic.

There are two useful Hessian consequences. At a point reducing to $y=1$ in (2) the spatial affine Hessian of $M-aL_0$ is invertible. Indeed the Hessian of $M$ vanishes modulo five and the affine Hessian of $L_0$ has determinant one. At a point reducing to the $u$ axis use $u=1$. The reduced Hessian of $L_0$ has rank two in $y,w$, the affine differential of $L_0$ vanishes and $L_0$ is a unit.

### Singularities of the levels

Suppose first that $\alpha$ is finite and nonzero. The two equations are
$$
                 T^3=\alpha L_0,\qquad M+\lambda L_0^2=0,
                 \qquad \lambda=\alpha^2+k\alpha .
$$
Away from $T=0$ the first projection to the spatial space is étale on this cubic cover, so a singularity requires (1) with $a=-2\lambda L_0$. Its affine Hessian in the second equation is the Hessian of $M-aL_0$ plus a rank-at-most-one term. At reductions in (2) this leaves rank at least three in characteristic zero, regardless of the valuation of $\lambda$. At the $u$ axis reduction $\lambda$ is integral since $L_0$ is a unit, so the second Hessian still has rank at least two by reduction.

Over $T=0$ we have $M=L_0=0$. At points with $dL_0\ne0$ eliminate $L_0$ using the first equation. A singularity again requires (1), now because of the restriction of $M$ to $L_0=0$. The homogeneous and affine conditions are equivalent by Euler's identity. The reduction cannot be the $u$ axis. The Hessian on the three spatial tangent variables is the restriction of the invertible Hessian of $M-aL_0$ to a hyperplane, of rank at least two. Substitution of $T^3/\alpha$ for $L_0$ does not change this spatial statement.

At $M=L_0=dL_0=0$ the points satisfy $u=y=0,\ vx=0$ and $v^6+x^6+w^6=0$. There are twelve. For instance take $x=1$ and eliminate $w$ in the second equation by $w\ne0$. Then $z=uw+v$ is a coordinate and the other equation is $T^3=\alpha(u^3+yz)$. For $v=1$ use $z=uw+x$. In particular we again have rank at least two and only isolated singularities.

The level $\alpha=0$ has smooth reduced support $T=M=0$. At $\alpha=\infty$ the two equations are $L_0=0,\ T^6+M=0$. Over $T=0$ the same restriction of the Hessian works where $dL_0\ne0$. At the twelve remaining points eliminate $w$ as above to get $u^3+yz=0$ with the extra coordinate $T$. Over $T\ne0$ eliminate $T$. On $L_0=0$ the singular locus is two lines and the $y$ axis point, and the affine Hessian has rank at least two along it. Indeed the $y=1$ chart has invertible Hessian, the charts $v=1$ and $x=1$ use $u^3+yz$, and at the $w$ axis use the term $uy$ with $w=1$. Thus the singular locus at infinity has dimension at most one.

Here is a direct extension argument at the singularities. The threefolds for $\alpha\ne0$ are normal by the complete intersection criterion and regularity in codimension one. The holomorphic splitting lemma puts each singular equation in four smooth variables in the form $ab+g(z_1,z_2)=0$. The function $g$ is not identically zero, or the singular locus would have dimension two. An adjunction generator of the dualizing sheaf is
$$
                         \frac{da}{a}\wedge dz_1\wedge dz_2 .
$$
On a resolution this has at most logarithmic poles along divisors over $a=0$. On each such divisor the two $z$ coordinates map to the plane curve $g=0$, so the pullback of $dz_1\wedge dz_2$ there is zero. All residues vanish, and hence the generator extends. The canonical sheaf of the resolution therefore pushes forward to the dualizing sheaf, using normality in the reverse direction. Its higher direct images vanish by [Grauert–Riemenschneider vanishing](https://doi.org/10.1007/BF01403182) for the projective resolution. Thus $H^1$ of the canonical sheaf upstairs is dual to $H^2(\mathcal O)$ on the complete intersection of type $(3,6)$ in $\mathbb P^5$, which is zero by the Koszul sequence. The smooth sextic in $\mathbb P^4$ at zero has the same vanishing. Serre duality upstairs and Hodge symmetry give the assertion.

## 2. The frame boundary

Write $B$ for the normalized frame threefold of the [product calculation](cyclic-prym-frame-product.md) and $E$ for $U^3=1+t^3$. In homogeneous coordinates on the binary line write $Z=9(S^3+R^3)$, and $C=2Z+L(h)$ with $h=h_0S+h_1R$. The rational evaluation $e$ to $X$ uses $T^3=Z$. We verify that going through its graph closure introduces no extra projected contributions from a divisor supported over a mark on the open frame locus.

On the Grassmannian of spatial lines let $\mathcal U$ be the tautological rank-two bundle. Use pairs $(\mathcal U_\ell,z)$, with a binary cubic $z$ on the line satisfying
$$
                  z^2+L|_\ell z+M|_\ell=0 .
$$
This parameter space is proper. Indeed homogenize the equation in the projective bundle of the cubic space plus a scalar. At scalar zero one would have $z^2=0$, impossible for a nonzero binary cubic. Over this space use the proper family of curves $T^3=z$ on the lines, with its ordinary evaluation morphism to $X$.

One may take a proper smooth model of $B$ mapping to the space of pairs. On its squarefree cubic locus the frame identification with the fixed binary cubic extends. To see this, ordering the three distinct roots determines the projective frame, and a cube root of a unit fixes its scale. The bundle of such frames is finite étale there, so a generic choice over the normal model extends to that locus. The product evaluation is consequently regular over the squarefree locus times the entire elliptic curve. Over every boundary point the images in the evaluation graph still lie on the appropriate curve $T^3=z$, by closedness of the universal family. The boundary in $B$ has dimension at most two.

The union of these boundary images gives zero projected Gysin in type $(3,1)$. Here are all cases.

* For $z=0$ the image is in the smooth section $T=0$.
* For a triple root the curve is a union of lines on $X$. Their total union has dimension at most two by the [line scheme computation](cyclic-line-dimension.md).
* A cubic with one double and one simple root gives a geometrically integral rational curve on normalization. Indeed after a linear change its equation is $T^3=S^2R$ up to scale. If a family over a boundary surface sweeps a divisor, evaluation from its total space to that divisor is generically finite. The rotation $T\mapsto\omega T$ preserves the family and acts trivially on its holomorphic two-forms. On a smooth proper open family of normalized curves this follows by restricting the absolute cotangent sequence to the general $\mathbb P^1$. Only the base two-form part remains, and it is constant along a fiber. One can use equivariant resolutions and a finite cover of the base to mark the roots. Pullback from a resolution of the image divisor is injective in type $(2,0)$ by trace. Thus its two-forms have no nontrivial $T$ character either.

Images of dimension at most two contribute no $(3,1)$ by localization. These arguments apply to the whole boundary union, including smaller strata in the indicated cases.

## 3. Consequence for elliptic marks

Let $J$ be any smooth projective threefold with $r\colon J\to B$ dominant generically finite and $l\colon J\to E$ satisfying a nontrivial constant linear relation between $C(l)$ and $Z(l)$ on the dense chart. Then
$$
          \int_J\theta\wedge l^*\eta\wedge r^*\bar\Omega=0
                   \qquad(\theta\in H^{2,0}(J)),                      \tag{4}
$$
with $\eta,\Omega$ as in the frame product. In fact $(r,l)_*\theta$ is supported on the marked locus in $B\times E$. Pullback to the resolved evaluation graph vanishes away from its inverse image. Over the squarefree open the marked relation is an equation between $2T^3+L$ and $T^3$, hence its image is in one of the levels in Section 1. That equation extends across the squarefree open by closure. Any extra images over the frame boundary are covered by Section 2. By the compact support weight sequence, a class of type $(3,1)$ supported on this union comes from two-forms on resolutions of its divisors. After projection to the nontrivial $T$ characters every such image vanishes. The compact trace of the [quadratic class](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic) and projection formula give (4).

This includes the marked tangency $C(l)=0$. Moreover, if on any common finite cover a nonzero isogeny of $l$ is a translation of an elliptic sum of endomorphism images of any such marks, (4) still holds. Pullback of $\eta$ changes by a nonzero scalar under the isogeny and is additive in the indicated sum. Pulling the integral to the finite cover multiplies it by the degree. Thus a pole giving the required pairing must use more than these constant-level elliptic coordinates.


## Replay

From the repository root, with SymPy and PyYAML, run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_tangency.py
~~~

This checks the fixed polynomial, the reduced gradient and Hessian formulas, (3), the local equations at the singular lines and the pencil identity. The specialization, rational singularity and boundary arguments are geometric. The [independent line replay](cyclic-line-dimension.md#dimension-and-replay) is needed for the triple-root case.
