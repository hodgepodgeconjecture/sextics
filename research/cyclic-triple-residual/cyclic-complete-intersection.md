# The protected source on a family with five of the six mixed terms

Write $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$ and $F_{\rm diag}=\sum Z_i^6$. Use the [fixed polynomial](../../data/cyclic-triple-residual/instance.rec) $F_*$ and set
$$
 \kappa=5/7,\qquad E=uT^3yw,\qquad F_-=F_*-\kappa E,\qquad A=u^3x^3.
$$
Both $F_-$ and $F_*$ are smooth in characteristic zero by reduction at five. The six partials of the reduction have no common projective zero.

**Theorem.** For every smooth sextic in the 38-dimensional vector space of forms of weight zero below, $A$ has a certificate with pole parameter one. This includes $F_-$, with the other five mixed coefficients unchanged. The theorem also works for each of the 32 first-layer labels in that character. It gives existence over $\mathbb C$ without a degree bound or a Lean witness.

**Distance to the target.** The construction gives smooth complete intersections of degree 36 and genus 73. At a characteristic-zero point above $F_-$ two actual motions have nonzero trace on $A$, and the curve lifts to first order in the missing direction $E$. At this point no formal curve deformation restores $E$ along the line to $F_*$, even with ramification. This is a local statement. The five-term result does not imply a certificate on $F_*$. A [different seed](cyclic-complete-smoothing.md) gives a smooth curve with nonzero sixth coefficient but loses the trace.

## A graph test for monomial velocities

The three characters here are
$$
 h(a)=(a_u-a_w\bmod3,\ a_x-a_y\bmod3,\ a_x+a_y+a_w\bmod2).
$$
Call the three diagonal actions $\gamma,\delta,\tau$, respectively. In particular $\delta$ scales $x,y$ by opposite cube roots. The character is on **numerators**. The volume contributes the determinant character $(0,0,1)$, so the $h(A)=(0,0,1)$ residues are invariant, and the holomorphic four-form is outside their sector. We allow unrestricted powers of $T$.

Here is a simpler sufficient condition for the [arithmetic simplicity proof](cyclic-two-parameter-simplicity.md) when the velocities are individual monomials. Use the labels of the relevant character in the Fermat box $0\le a_i\le4$ of degrees divisible by six. In all applications below the character has no degree-zero or degree-24 label. Work on invariant polynomial families through Fermat, restricting to the smooth open set. Join $a$ to $a+e$ whenever both labels occur and $Z^e$ is an available velocity at Fermat. If this undirected graph is connected, the connection is simple.

Indeed, intersect a stable rational subspace with the local frame at Fermat and spread its fiber as in the [opposite-prime argument](cyclic-two-parameter-simplicity.md#spreading-a-subspace-and-comparing-opposite-primes). Order **all** labels together lexicographically. Take an echelon basis of the fiber with the leading entry the lexicographically largest nonzero coordinate of each row. Preserve these leading entries and the preceding zeros on spreading. Their labels are precisely the possible leading labels in the subspace over each good residue field.

At a prime $p\equiv 1\bmod6$ the evaluated $p$-th iterate for a single monomial sends each label to $a+e$ times a nonzero scalar when that label is in the box, and to zero otherwise. At $p\equiv-1\bmod6$ the shift is $a-e$. These are the [Fermat symbol calculations](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat), which work for either choice of diagonal group. Each shift preserves lexicographic order wherever defined and has no collisions. Thus whenever the leading label survives, its shifted label is still leading. The same leading set is closed along edges in both directions by using the two prime classes. It is empty or full. No comparison of scalar factors across primes is needed.

For all 38 coefficient directions the layer sizes are $32,104,32$. The [replay](cyclic_complete_intersection.py) finds distances from $A$ with counts $1,13,31,78,31,13,1$, covering all 168 labels.

### Tests on bases that contain the exact target

The same proof gives the following independent options for seeking a single generic relation. These are arithmetic statements only.

* Drop $\delta$ and keep $\gamma,\tau$. All 92 invariant coefficients give a connected graph on $80+304+80=464$ labels. This base contains $F_*$.
* Use the [original group](cyclic-two-parameter-simplicity.md) with the deck character on $T$. Write a word in the order $u,v,T,x,y,w$. Among all pairs added to the six individual mixed directions, exactly one pair of other invariant box monomials connects all 186 labels, namely $330000=u^3v^3$ and $400101=u^4xw$. The replay tries all pairs from the remaining 35 monomials. Even deleting $E$ from these eight velocities leaves the graph connected. For example, take the other five mixed terms with independent parameters, add the two new directions, and give $E$ coefficient $s^2/\kappa$ where $s$ is the coefficient of $u^3T^3$. Setting the five parameters to $\kappa$ and the two new ones to zero gives $F_*$.
* The six velocities $000240,013020,103011,103101,303000,400011$ also suffice. Terms of parameter order at least two can again arrange the desired member. For example add $s^2/\kappa$ times the sum of the four missing mixed monomials, with $s$ as above.

These tests concern independent velocities. The single sum of the six mixed terms does not supply six monomial operators.

## Four products and a smooth curve

In the polynomial ring $S$ on the six coordinates put
$$
 B=(f_0,f_1,f_2,f_3,g_0,g_1,g_2,g_3),\qquad
 \Phi(B)=\sum_{i=0}^3 f_i g_i,\qquad C=V(f_0,f_1,f_2,f_3)\subset\mathbb P^5 .
$$
The degrees of $f$ are $2,2,3,3$ and their weights are $000,100,000,001$. Take $g_i$ of complementary degree $6-\deg f_i$ and opposite weight. All 52 coefficients vary independently. The map into the 38 invariant coefficients has differential
$$
 L_B(V)=\sum_i (V_{f_i}g_i+f_i V_{g_i}).
$$
The four equations cut the curve in projective space. The sextic is a combination of them. This differs from intersecting three ambient divisors on the fourfold, where the normal sequence splits.

Here is a way to find points on the five-term fiber. Take binary forms $Q,\ell,P_0,P_1$ in $v,T$ of degrees $2,1,3,3$, and write $U=u^3$, $r=uw$. Set
$$
\begin{aligned}
 f_0&=xy-Q,& f_1&=w^2-u\ell,\\
 f_2&=U+P_0,& g_2&=U+P_1,\\
 f_3&=x^3+\lambda y^3+cvr,&
 g_3&=x^3+\lambda^{-1}y^3-cvr .
\end{aligned}
$$
Modulo the quadrics, $r^2=U\ell$. Matching $F_-$ is achieved by
$$
\begin{aligned}
 c(\lambda^{-1}-\lambda)&=\kappa,\\
 P_0+P_1&=\kappa(vQ+T^3+\ell Q)+\ell^3+c^2v^2\ell,\\
 P_0P_1&=v^6+T^6+\kappa vT^3Q-(\lambda+\lambda^{-1})Q^3 .
\end{aligned}
$$
Thus one can search for a binary sextic discriminant that is a square, then divide the remainder by the two quadrics. The [replay](cyclic_complete_intersection.py) uses the following point modulo 19, giving coefficient lists in increasing powers of $T$.
$$
 Q=(4,17,5),\quad \ell=(14,11),\quad
 P_0=(1,7,11,0),\quad P_1=(9,1,6,3),\quad
 \lambda=9,\quad c=14 .
$$
It includes $g_0,g_1$ explicitly and checks $\Phi(B)=F_-$ coefficient by coefficient against the pinned record.

There are no points of $C$ with $v=T=0$ by the four equations. Over the base line $[v:T]$, first take $u^3=-P_0$ and $w^2=u\ell$. The binary quartic $P_0\ell$ has simple roots, including the one at infinity in the chart $v=1$. These two equations give a smooth cover by successive simple branch divisors, with ramification indices three and two where applicable. Next use $xy=Q$ and $x^3+\lambda y^3=-cvr$. Where $Q\ne0$, the equation for $y^3$ is quadratic with discriminant
$$
 -c^2v^2 P_0\ell-4\lambda Q^3 .
$$
It is squarefree of degree six in the chart and disjoint from the first branch locus. At $Q=0$, $vr$ is nonzero by the recorded coprimality and the leading coefficient of $Q$. Exactly one of $x,y$ vanishes and the two equations are smooth in those variables. This verifies smoothness over the algebraic closure. The complete intersection is connected by its Koszul resolution. Its canonical bundle is $\mathcal O_C(4)$, giving genus 73.

The cubics $g_2,g_3$ have no common zero on $C$. Otherwise $P_0=P_1$ and $y^3=nvr,\ x^3=mvr$ with $n=2c/(\lambda^{-1}-\lambda)$ and $m=-\lambda n-c$. The replay verifies that $P_0-P_1$ has degree three in the chart and is coprime to $Q^3+mnv^2P_0\ell$.

## A nonzero alternating trace and what it proves

The invariant block of $L_B$ has rank 38 modulo 19. In particular the parameter map is dominant over characteristic zero. The later simultaneous lifting calculation will give a point over the precise characteristic-zero $F_-$ where this rank and the following trace hold. Surjectivity makes the fiber smooth there, so kernel vectors are actual vertical tangent directions. Fourteen is their dimension in the presentation, which includes changes of generators.

For two such directions $V,W$ write $s_i=V_{f_i}|_C$, $t_i=W_{f_i}|_C$, up to the common normal-section sign. The map from $\bigoplus_i\mathcal O_C(\deg f_i)$ to $\mathcal O_C(6)$ in the normal sequence is the row $g$. Lift $A$ over $g_2\ne0$ and $g_3\ne0$ in those two slots by $A/g_2,A/g_3$. Taking their difference, wedging with $s,t$ and using the determinant of the sequence gives the [normal pairing](../../docs/03-geometric-support.md#two-forms-on-curve-families) represented up to sign by
$$
 \frac{A(s_0t_1-s_1t_0)}{g_2g_3}\in H^1(C,K_C).
$$
Indeed, the two lifts occupy the last two slots when one also uses a lift of the unit for adjunction. The other two slots give the displayed minor.

The numerator has degree ten. The exact sequence for the base-point-free pair $g_2,g_3$, twisted to have kernel $K_C$, has middle term $\mathcal O_C(7)^2$ and quotient $\mathcal O_C(10)$. The middle term has no $H^1$ by duality. Projective normality of the complete intersection then identifies the trace test with nonvanishing in
$$
 \big(S/(f_0,f_1,f_2,f_3,g_2,g_3)\big)_{10}.
$$
This is the one-dimensional socle of a regular sequence. Its weight is $101$ by the determinant of the Jacobian of the six forms, or by the equivariant Koszul series. For the two specified kernel rows the 165-row matrix of ideal multiples has rank 164 and adjoining the numerator gives rank 165. The pivot minor of the differential lifts the kernel rows. The augmented minor stays nonzero and the original rank cannot increase because the socle character and dimension are fixed.

Dominance, smoothness and openness give the pairing over a very general member of the 38-coefficient family. For completeness, the [curve-family argument](cyclic-two-parameter-simplicity.md#a-sufficient-geometric-input) supplies a surface correspondence with nonzero pullback of this $(3,1)$ input. Project the adjoint image to the invariant part by averaging over $\gamma,\delta,\tau$. It still pairs nontrivially, and its support is contained in a finite union of translates of divisors. Conjugation gives a nonzero supported $(3,1)$ class. The box basis at Fermat and openness identify this space of invariant $(3,1)$ classes with the first layer at a very general member.

The [prescribed-support result](../../docs/01-certificates.md#prescribed-support-and-pole-multiplicity) gives a certificate there for a nonzero combination of these labels. Normalize a nonzero coordinate, descend the finite coefficient equations and open conditions to a finite extension of the function field, and take normalized trace as in the [generic relation argument](cyclic-two-parameter-simplicity.md#from-the-relation-to-the-protected-certificate). The relation space is stable under all coefficient derivatives. Graph connectivity forces it to be full. The same Laurent specialization along a general line to any smooth member now gives a certificate for each first-layer monomial, in particular $A$ at $F_-$. This step is essential because one nonzero evaluation by itself only detects some supported class.

## Restoring the missing term

Give variations of the eight forms a weight **shift** $j$ when each slot's weight is its original weight plus $j$. The output of $L_B$ has weight $j$. Put $\epsilon=h(E)=020$, so $2\epsilon=010$. At the recorded point both these blocks have size $27\times28$ and rank 25.

**Simultaneous lift.** Take invariant presentation variables $B$ and shift-$\epsilon$ variables $V$. Impose
$$
 \Phi(B)=F_-,\qquad L_B(V)=E .
$$
The replay solves the second equation with the free coordinates set to zero. At this solution the differential in the two sets of variables has blocks
$$
 \begin{pmatrix} L_B & 0 \\ L_V & L_B \end{pmatrix}.
$$
The first block row is surjective. In the second row, adjoining $L_V(\ker L_B|_{000})$ to the shift-$\epsilon$ block raises its rank from 25 to 27. Thus all 65 rows are independent modulo 19. Fixing the free variables and using a unit minor gives a smooth lift over $\mathbb Z_{19}$. Equivalently, the associated finite-type open incidence has a nonempty characteristic-zero fiber and hence a point over $\overline{\mathbb Q}$. The same argument retains all the nonvanishing minors and geometric open conditions used here. This proves first-order compatibility in characteristic zero on the exact five-term fiber.

**The second obstruction.** In the $010$ block, adjoining $\Phi(V)$ to $L_B$ raises the rank from 25 to 26 modulo 19. To control this in characteristic zero, include *every* coefficient variation, dropping $\gamma$ and $\tau$ restrictions. In each nonzero $\delta$ weight the total differential has 141 rows, 142 columns and rank 129. Its kernel consists of the 13 independent Koszul directions in the replay. Explicitly, for two distinct slots $i,j$ of $B$ vary their paired slots by $t B_j,-t B_i$ for a monomial $t$ of the necessary degree and weight. The rank sum equals the number of columns in each block. These identities hold integrally and the rank lower bounds persist, proving equality in characteristic zero. In particular the rank-25 bound is exact.

These Koszul directions can be removed to any specified order by transformations preserving $\Phi$. For a given direction let $K$ be the corresponding linear operator on the tuple of forms. It respects the grading and is skew for the polarization of $\Phi$. Acting by $\exp(z^n K)$ preserves $\Phi$ formally and adjusts the coefficient of order $n$ by $KB$, leaving lower orders unchanged. One can also work with finite truncations.

Suppose now that $\Phi(B(z))=F_-+s(z)E$ with $B(0)=B$ and $\operatorname{ord}_z s=d>0$, leading coefficient $b\ne0$. For orders below $d$ both nonzero $\delta$ weights can be killed successively, since all products from lower orders have weight zero. At order $d$ arrange the $\delta$-weight-two coefficient to be $bV$ and kill the weight-one coefficient. Through order $2d-1$ continue killing weight one, since a product of two weight-two terms has order at least $2d$. At order $2d$ the weight-one equation requires $b^2\Phi(V)\in\operatorname{im}L_B$, contradicting the augmented rank. This argument also allows arbitrary changes of the $\delta$-invariant sextic coefficients with zero constant change.

Finally, these presentations suffice locally for embedded curve deformations. A complete-intersection curve has $H^1(\mathcal I_C(k))=0$ for all $k$ by its Koszul resolution. Its four defining equations lift over successive infinitesimal thickenings, still generating the ideal by Nakayama. In degree six the map from complementary coefficients onto the ideal is surjective, again by the resolution, and the representation can be lifted with the chosen constant values of $g_i$ by correcting successively. Thus ramification or leaving the equivariant chart does not save this particular curve. No conclusion about all other points of the incidence follows.

Run from the repository root

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_complete_intersection.py
~~~
