# A surface and one normal direction

**First-order criterion for review.** For the [fixed input](../../data/cyclic-triple-residual/instance.rec) we can replace the search for a divisor by the search for a surface, a line subbundle of its normal bundle and ordinary sheaf cohomology tests. There is no unknown higher jet in this criterion. The vanishing tests are eventually automatic for an ample line subbundle. We prove necessity allowing an auxiliary projective space. We also give a version for the [full wave equation](cyclic-prym-wave.md#the-moving-term) and a positive example for a **different** sextic. We have yet to find passing data at $5/7$. Prepared with OpenAI Codex assistance.

The change from the [positive curve construction](cyclic-prym-positive-curve.md) concerns the obstruction to gluing. On a curve the duals are spaces of sections growing with the order. On a surface they are first cohomology groups.

## The data

Work over $\mathbb C$. Let $M$ be smooth projective and $\gamma\in H^1(M,\Omega_M^3)$. For the protected problem take $M=X\times P$ where $X$ is the fixed fourfold and $P$ any smooth projective variety, possibly a point. Pull $\gamma$ from the normal connecting class of $A=u^3x^3$ contracted into the volume on $X$ as in the [curve criterion](cyclic-prym-curve-test.md#direct-test-on-the-sextic). Write bundles additively for tensor products of lines.

Take a smooth connected projective surface $W\subset M$. The test also works for a connected reduced local complete intersection surface with smooth components. Write $N=N_{W/M}$. Choose an exact sequence of bundles
$$
                 0\longrightarrow B\longrightarrow N
                      \longrightarrow Q\longrightarrow0               \tag{1}
$$
with $B$ a line bundle. Require that the composite $Q^\vee\to N^\vee\to\Omega_M^1|_W$ be a subbundle, automatic for $W$ smooth. Let $U$ of rank three be its annihilator in $T_M|_W$. For smooth $W$ we have $0\to T_W\to U\to B\to0$. In general adjunction gives
$$
                         \det U^\vee=\omega_W-B .
$$

Require the following three conditions.

1. $B$ has positive intersection with some ample class on each component.
2. For every $m\ge2$,
   $$
                   H^1(W,Q\otimes B^{-m})=0 .                         \tag{2}
   $$
3. The image
   $$
        \xi\in H^1(W,\omega_W-B)\quad\text{of }\gamma
          \text{ under restriction and evaluation on }\bigwedge^3 U
          \quad\text{is nonzero}.                                    \tag{3}
   $$

For $B$ ample, (2) amounts to finitely many tests by duality and Serre vanishing for $Q^\vee\otimes\omega_W\otimes B^m$. For instance choose $b>0$ with $bB$ very ample and check regularity separately in each residue class. Once a twist is zero-regular relative to $bB$, it and all subsequent twists by $bB$ have vanishing $H^1$. The dual test in (3) is pairing with $H^1(W,B)$ by Serre duality.

For $M=X$ alone, $Q=\omega_W-B$ and (2) is just
$$
                      H^1(W,kB)=0\qquad(k\ge3).                       \tag{4}
$$
In this case (3) takes the normal connecting cocycle of $A$ in $T_X|_W$, maps to $N$ and then to $Q$. This follows by contraction with the volume, since $Q=T_X|_W/U$. In particular the surface cannot admit an embedded first-order deformation over $F+\epsilon A$. Such a deformation would kill the class in $H^1(W,N)$ by comparison with local lifts. A smooth complete intersection of two hypersurface sections of $X$ will not work.

## Why this suffices

First there is a smooth formal threefold $\mathfrak Y$ along $W$ in $M$ with tangent bundle $U$ there. Indeed, lift local generators of $Q^\vee$ in the conormal bundle to functions cutting out smooth local threefolds. The remaining equation of $W$ in each is Cartier and generates $B^\vee$ modulo its square. Work in the completion along the ideal $I$ of $W$. The ideals of these threefolds agree modulo $I^2$.

Suppose they agree modulo $I^m$. The difference at the next order on overlaps is a section of
$$
                \operatorname{Hom}(Q^\vee,\operatorname{Sym}^m B^\vee).
$$
To see this, match the generators modulo $I^m$ by an invertible change of basis and take the discrepancies in $I^m/I^{m+1}=\operatorname{Sym}^m N^\vee$ modulo the degree-$m$ terms in the ideal of $Q^\vee$. This projection is independent of the matching. Indeed in local complete intersection generators of $I$ starting with the chosen threefold equations, their ideal has precisely those initial terms. The differences are linear in the conormal generator, and composition of the matchings gives the cocycle rule. By (2), local corrections of order $m$ kill the cocycle on an affine cover. This yields agreement modulo $I^{m+1}$, as multiples of the linear equations can be absorbed into the matching. Taking limits proves the assertion, with smoothness understood in local formal coordinates at closed points. This argument also works when the remaining Cartier equation is singular.

Here positivity forces a three-dimensional algebraic closure. Take a very ample $H$ on $M$. Sections of $eH$ on $\mathfrak Y$ have successive restrictions bounded in dimension by
$$
            \sum_{m\ge0} h^0(W,eH-mB) = O(e^3).                       \tag{5}
$$
In fact the successive ideal quotients are $B^{-m}$. Restrict injectively to the sum over the reduced components for the bound on sections on $W$. On each component the ample intersection test gives $m=O(e)$ for a nonzero section. A fixed sufficiently positive multiple of $H$ minus $mB/e$ in this range can be used for comparison. Explicitly choose $c$ with $cH+B$ effective there, giving the bound $h^0((e+cm)H)=O(e^2)$ per term.

The homogeneous ideal of forms vanishing on the formal threefold is prime. Indeed on connected affine formal charts the rings are regular domains. All maximal ideals lie over $W$, and regularity follows from the regular completions at the closed points. Restriction to a nonempty principal formal open is injective by localization and flatness of adic completion, using that the source is a domain. Thus vanishing on such an open propagates across the connected cover. By (5) the resulting integral projective variety $Y_0\subset M$ has dimension at most three. At each closed point of $W$ its completed local ring surjects onto the regular three-dimensional branch, giving the reverse bound.

As in the [algebraic branch argument](cyclic-prym-formal-curve.md#one-algebraic-equation-would-suffice), the branch lifts through normalization. Locally it selects a minimal prime in the completed ring of $Y_0$, contracting to zero by flatness. Rational functions integral over the ring of $Y_0$ pull back to regular functions on the formal charts by normality. These lifts glue by uniqueness. Normalization commutes with completion here by excellence, and the chosen factor is already regular. Hence the lift of $W$ lies in the smooth locus of the normalization and has the specified ambient threefold tangent bundle there. A projective resolution preserving that locus gives a smooth projective threefold $Y\to M$ with nonzero pullback in $H^1(Y,K_Y)$ by (3).

For the protected problem the projection $Y\to X$ therefore detects the specified numerator. By the [curve criterion](cyclic-prym-curve-test.md#direct-test-on-the-sextic) and [single-support argument](cyclic-prym-single.md) this suffices for the certificate.

## Necessity with an auxiliary factor

Given a qualifying support, there is a smooth projective threefold $Y$ mapping to $X$ with nonzero pullback in $H^1(Y,K_Y)$ by the [necessity argument on curves](cyclic-prym-curve-test.md#direct-test-on-the-sextic). Embed $Y$ in $\mathbb P^7$ by a sufficiently ample system followed if needed by general projection avoiding secants and tangents. Use the graph in $M=X\times\mathbb P^7$ and write $Q_0=N_{Y/M}$. For $H$ very ample on $Y$, take a smooth general $W\in|aH|$ for $a$ sufficiently large. Then $B=aH|_W$ is ample, $Q=Q_0|_W$ and $U=T_Y|_W$. Restriction on $H^1(K_Y)$ is injective since $H^1(K_Y-aH)$ is dual to $H^2(aH)=0$.

For (2) use the dual group and the restriction sequence on $Y$ for $Q_0^\vee\otimes K_Y$ twisted by $(m+1)aH$. The $H^1$ at this twist and the $H^2$ at $maH$ both vanish by Serre vanishing uniformly for $m\ge2$. This proves necessity, even with $W$ smooth and $B$ very ample.

## The elliptic version

Use a smooth projective model $D$ of the [weighted line threefold](cyclic-prym-wave-lines.md#the-product-and-the-converse), one of the nonzero compact three-forms $\Omega$ there, and the elliptic curve $E$ of that construction. Replace $X$ by $D\times E$ and use
$$
             \gamma=\Omega\cdot\lambda,\qquad
                     0\ne\lambda\in H^1(E,\mathcal O_E).
$$
For data (1) let $e:W\to E$ be the elliptic projection and let $s$ be evaluation of $\Omega$ on $\bigwedge^3 U$. Now (3) reads
$$
                  s\cdot e^*\lambda\ne0
                         \quad\text{in } H^1(W,\omega_W-B).          \tag{6}
$$
Equivalently some $h\in H^1(W,B)$ gives a nonzero Serre trace of $h\,s\,e^*\lambda$. A passing test yields a proper threefold dominating $D$ and mapping nontrivially to $E$, with nonzero pulled-back class. Conversely given such a threefold apply the same necessity proof. By the [compact trace test](cyclic-prym-curve-test.md#on-the-wave-equation) this again tests the certificate, including the third-order adjoints and moving terms. The test uses a compact cohomology class, so a nonzero evaluation of $s$ at a general point alone is insufficient.

## A surface on which the test succeeds

For comparison take the Fermat fourfold $X_0$, with $A=u^3x^3$. Let $S$ be the product of the two plane sextic curves in the [join calculation](cyclic-prym-curve-test.md#positive-example-on-the-fermat-fourfold). Write $H_1,H_2$ for the plane classes, $(a,b)=aH_1+bH_2$ and
$$
      Y=\mathbb P_S(\mathcal O(-H_1)\oplus\mathcal O(-H_2))
                         \subset M=X_0\times S
$$
using lines and the two given inclusions in the coordinate triples. Write $H$ for the pullback of the hyperplane on $X_0$. The canonical class of $Y$ is $-2H+(4,4)$. Use the surface cut out on $Y$ by
$$
            l_1 a-l_2 b=0,\qquad L=H+(3,3),
$$
where $a,b$ have types $(4,3),(3,4)$ and $(l_1,l_2)$ are the two bundle coordinates of a point on the join. Take the [explicit grid](cyclic-prym-curve-test.md#one-curve-for-100-directions) for $a,b$. Then $W$ is the blowup of $S$ at their 900 transverse intersections. Here $B=L|_W$ is very ample by the product embedding, $Q=N_{Y/M}|_W$.

For clarity, the higher vanishings hold already at this fiber degree one. Write $Q_0=N_{Y/M}$. Inside $\mathbb P^5\times S$ the normal bundle of $Y$ is the quotient of the trivial rank-six bundle by the two tautological lines, twisted by $H$. In each rank-two summand before twisting, the plane gradient maps onto $5H_i$ with kernel $-4H_i$ by determinants. After the twist, the two maps to $6H$ have factors $l_1^5,l_2^5$ and no common zero. Thus
$$
       0\to (H-4H_1)\oplus(H-4H_2)\to Q_0
                          \to -4H+(5,5)\to0 .
$$
For $n\ge2$ the graded lines of $Q_0^\vee\otimes K_Y\otimes L^n$ are
$$
    (n+2)H+(3n-1,3n-1),\qquad
    (n-3)H+(3n+4,3n+4)+4H_i,\quad i=1,2 .
$$
Fiber degree $-1$ gives zero cohomology. For nonnegative fiber degree the direct image has only the addition of nonnegative base twists and there is no higher direct image. Both base entries already exceed 3, the canonical degree in plane units. This proves (2) by restriction as in the necessity proof.

Finally, to check (3) directly, restriction
$$
              H^1(Y,K_Y)\to H^1(W,\omega_W-B)
$$
is injective by $H^2(Y,L)=0$, since each of $(4,3),(3,4)$ has one entry exceeding 3. The class on the left corresponds under relative trace to the nonzero product of canonical forms with cubics $u^3,x^3$, by formula (7) of the join calculation. Indeed all 100 products are independent there and remain so on $W$. This establishes the example for $X_0$ and gives no transport assertion to $X$.

### A whole surface pairing

Write $Z=(a=b=0)$. Pushing $0\to\mathcal O_Y\to L\to B\to0$ to $S$ gives
$$
     0\to\mathcal O_S\to(4,3)\oplus(3,4)
                            \to\mathcal I_Z(7,7)\to0
$$
by the Koszul sequence, with no higher direct images. Thus $H^1(W,B)$ consists of values $h$ of $(7,7)$ at $Z$ modulo global evaluations, since $H^1(S,(7,7))=0$. The dual to restriction above takes $h$ to $H^2(S,\mathcal O_S)$ by the two connecting maps. For a product of cubics $P_3Q_3$ the pairing, up to common sign with the normal connecting convention, is
$$
        \sum_{Z} h\,\frac{\omega_{P_3Q_3}}{da\wedge db}.
$$
Indeed local lifts of the values give the Koszul fractions with denominators $ab$, paired by the ordinary two-variable residue. Here the form on the base is the product of the two plane adjunction forms.

On $u=x=1$ put $I=\{1,2,3,4\}$, $J=\{5,6,7\}$, $p_D(t)=\prod_{i\in D}(t-i)$. Use $a=p_I(v)p_J(y)$ and $b=p_J(v)p_I(y)$. For $A$ the form is $dv\wedge dy/(36T^5w^5)$ up to sign. Take $h=T^5w^5$ over $(v,y)=(1,1)$ and zero elsewhere on $Z$. All 36 points over that pair contribute equally and the result up to sign is
$$
            \frac{1}{p_I'(1)^2 p_J(1)^2}=\frac{1}{518400}.
$$
The [surface replay](cyclic_prym_surface.py) computes dimension 128 for $H^1(B)$ and rank 100 for the trace pairing. In the étale algebra it separates the blocks in $T,w$ and checks annihilation of all global evaluations. The [curve replay](cyclic_prym_curve_test.py) checks simultaneous detection on a curve of this same $W$.

## Verification and next construction

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_curve_test.py"
python3 -B "$d/cyclic_prym_surface.py"
~~~

Use Python 3.10 or later. Expect grid size 900, dimension 128, product pairing rank 100 and trace $1/518400$ up to sign. This checks the example's finite residue calculation. The cohomology and formal arguments are for review.

A possible next construction uses two surfaces that separately deform with $X$ but must retain a special intersection curve to deform as one surface. Seek compatible quotients in (1) and test the class from the double curve against $H^1(B)$. The local subbundle condition is essential there.
