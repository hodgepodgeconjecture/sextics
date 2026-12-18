# A positive normal bundle and a finite continuation test

**Construction for review on the exact sextic.** We change the [formal curve construction](cyclic-prym-formal-curve.md) at one point of the curve. The same trace of $u^3x^3$ remains nonzero. The new rank-two normal bundle in the proposed threefold has degree one and is stable. This time **continuation implies algebraization**. We also give a finite stopping bound by local monodromy.

| On the degree-34 curve | Order |
|---|---:|
| Smooth branch jets constructed through | 126 |
| No freedom left in an individual continuation after | 506 |
| Sufficient contact length $J$ for a certificate | $156397958112070944251011$ |

We use length $J$ for reduction modulo $\mathcal I_C^J$, thus through order $J-1$. The bound in the table comes from equations of degree at most 104811. It is only an upper bound for **this construction**. In contrast with the degree-zero bundle, the higher obstructions need no longer vanish. A proof of continuation, or a successful jet of the sufficient length, is missing. We do not have the [protected certificate](../../data/cyclic-triple-residual/instance.rec).

There is a version with arbitrarily many guaranteed orders, changing the curve and the bound together. The [replay](cyclic_prym_positive_curve.py) checks the algebra of a split quadric, numerical inequalities and the bounds. Prepared with OpenAI Codex assistance.

## Free orders on the curve

Keep the notation $S,R,r,l,B$ from [the two lines](cyclic-prym-formal-curve.md#two-lines-on-a-fixed-surface). Take a general $C\in |nH-R|$ for any $n\ge6$. As there,
$$
 d=H.C=6n-2,\qquad C^2=6n^2-4n-6,\qquad g=3n^2+4n-4 .
$$
Choose the quadric $Q$ in (3) there with nonzero $ux$ coefficient modulo the other six directions. For general $Q$ partition its $2d$ zeros $Z$ on $C$ as
$$
          Z=Z_1+Z_2+p+b,\qquad |Z_i|=d-1,\qquad
                    M=\mathcal O_C(H-Z_1-b).
$$
We use additive notation for divisors and sometimes for twists. We will justify the choices of $M,p,b$ below.

As before, lift $Q$ to a homomorphism $N_{C/X}\to K_C$. On the two coordinates coming from $y,T$ at the zeros, prescribe the first coefficient zero on $Z_1$, the second zero on $Z_2$, and both zero at $p$. At $b$ set both to 1 in a common frame, and avoid simultaneous zeros elsewhere. For each coefficient this uses at most $d+2$ evaluations at a time, within the [interpolation bound](cyclic-prym-formal-curve.md#lifting-the-functional), which works unchanged since $C-3H$ is ample and $d-2\ge16$. The map factors as a surjection
$$
           q:N_{C/X}\to L=K_C(-p)
$$
followed by inclusion, since $Q$ has a simple zero at $p$. Thus the normal trace in $H^1(K_C)$ is still nonzero. The kernel $E$ has determinant $\mathcal O_C(p)$, and projection to the last two coordinates identifies it with the modification of $\mathcal O_C(H)^2$ imposing one condition at each point of $Z-p$, **none at $p$**. In particular there is an exact sequence
$$
             0\longrightarrow M\longrightarrow E
                    \longrightarrow M^{-1}(p)\longrightarrow0 .       \tag{1}
$$
Indeed $E$ consists of sections in $M(b)\oplus M^{-1}(p)$ with one relation at $b$ using both coordinates. Up to a nonzero scalar its class is the boundary from the single point $b$ for $M^2(-p)\hookrightarrow M^2(b-p)$.

We can arrange that (1) does not split and
$$
        H^0(C,(\operatorname{Sym}^m E)(p))=0
                          \qquad(1\le m\le g-2).                       \tag{2}
$$
Nonsplitting implies stability since a line subbundle of degree at least one would have to project isomorphically to $M^{-1}(p)$. As in [the gluing calculation](cyclic-prym-formal-curve.md#a-smooth-hypersurface-in-the-completion), the obstruction in degree $m\ge2$ lies in
$$
      H^1(C,L\otimes\operatorname{Sym}^m E^\vee)
           \simeq H^0(C,(\operatorname{Sym}^m E)(p))^\vee .             \tag{3}
$$
This gives all the claimed free orders.

### Three independent points

It suffices by semicontinuity to prove the line bundle vanishings used below for a **special split** $Q$, with distinct zeros. We then deform $Q$ in its seven-dimensional space keeping the points labeled locally. Interpolation to construct $q$ is used only for general $Q$ after this deformation.

We can specialize to
$$
                     M=\mathcal O_C(a-b)
$$
with $a,b,p$ general independent points of the fixed $C$. To see this put $s_1=r,s_2=r^3$ and take
$$
 \begin{aligned}
 f&=u+B_1x+t w+c_1l,\qquad h=u+B_2x-t w+c_2l,\\
 a_0&=1/r-t^2,\qquad
 B_1 B_2=a_0s_1s_2,\qquad t(B_2-B_1)=-a_0(s_1+s_2).
 \end{aligned}
$$
Then $fh$ belongs to the required system, since modulo $l$ it is
$$
      u^2-w^2/r+(B_1+B_2)ux+a_0(w-s_1x)(w-s_2x).
$$
Choose a curve component dominating $t$ in the equations for the two $B_i$. The sum $B_1+B_2$ is generically nonzero by squaring and using the two equations. Neither projected curve $(t,B_i)$ lies in a line. Indeed an affine linear solution would have to vanish at $t=0$ and at both values with $t^2=1/r$, as follows by eliminating the other variable and clearing $t$. It cannot vanish identically.

For general such parameters the two pencils varying $c_i$ are basepoint free on $C$. A base point must be among the finitely many points on $l=0$, and the projected curves avoid any given line generically. The sections are therefore simple and disjoint for general choices. Mark one point $a$ on $f=0$ and two distinct points $b,p$ on $h=0$. This incidence has dimension three and maps with finite generic fibers to $C^3$. In fact the pencil of hyperplanes through $b,p$ projects modulo $l$ into a projective line, meeting the nonlinear plane curve of the second forms in finitely many points. None of $a,b,p$ lies on $l=0$ for our choices. Thus the second form determines $t,B_2$ up to finite choice, then the first is fixed modulo $l$, and the two coefficients of $l$ are fixed by the points. This proves dominance. Set $Z_1=(f|_C)_0-a$ and assign the remaining zeros as above.

### Vanishing through $g-2$

For distinct general points, and $e>0$, we have
$$
            h^0(ea+kp)=\max(1,e+k+1-g)\qquad(k\ge0).
$$
Indeed general smooth points impose the expected jet conditions successively on the canonical series, by the nonzero Wronskian of any independent linear series in characteristic zero. Apply Riemann–Roch. Imposing order $e$ at the third general point $b$ thus kills all sections when $k\le g-1$. We can interchange $a,b$.

The successive quotients in $(\operatorname{Sym}^m E)(p)$ are
$$
                       M^{m-2i}((i+1)p),\qquad 0\le i\le m .
$$
By the preceding argument all with $m-2i\ne0$ have no sections in the range (2). For $m=2j$ there is a single constant at $i=j$. Its obstruction across the next subbundle layer is $j$ times the image of the class of (1) in $H^1(M^2(jp))$, by expanding the product of local lifts. This is nonzero because
$$
       H^0(M^2(jp+b))=H^0(2a-b+jp)=0.
$$
Indeed $2+j\le g$ and $b$ is general. This calculation also gives nonsplitting, since $H^0(M^2(b-p))=0$. These are finitely many open conditions on the labeled points, proving (2) for the required nonspecial quadric.

## An equation of bounded degree

For any continuation, the degree-$m$ freedom, if nonempty, is a torsor under $H^0(L\otimes\operatorname{Sym}^m E^\vee)$. This vanishes for $m>2(2g-3)$. We use the following slope estimate, also for sections of a proposed branch.

For a line bundle $U$ of degree $u_0$,
$$
      h^0(U\otimes\operatorname{Sym}^m E^\vee)
            \le (m+1)\max(0,1+\lfloor u_0-m/2\rfloor).
$$
Indeed a nonzero section requires $u_0\ge m/2$. Split its generic binary form into linear factors on a finite Galois cover of smooth curves. The pullback of $E^\vee$ is semistable. Otherwise its unique maximal destabilizing line would be invariant and descend by descent on the generic field and saturation, since pullback of a subbundle is a subbundle. The saturated line of the product is the tensor product of the saturated factor lines, since the product is nonzero in every fiber. Adding their degree bounds gives the assertion. Now impose zeros at $1+\lfloor u_0-m/2\rfloor$ distinct points when this number is positive.

For any smooth branch jet in the completion of $X$ along $C$ with normal equation $q$, the successive pieces of its structure sheaf are $\operatorname{Sym}^m E^\vee$ up to the truncation. For $e\ge1$ and $N=ed$, the restriction of homogeneous degree-$e$ polynomials has rank at most
$$
    \sum_{m=0}^{2N}(m+1)(1+N-\lceil m/2\rceil)
                    =\frac{(N+1)(N+2)(4N+3)}6 .                      \tag{4}
$$
For $e=104811$ and $d=34$ this is smaller by $64242291679616$ than
$$
     h^0(X,\mathcal O_X(e))=\binom{e+5}5-\binom{e-1}5
                       =(e^4+15e^2+8)/4 .
$$
For general $d$ one can for example take $e=3d^3$ by direct substitution. Thus one equation nonzero on $X$ vanishes on the jet at any given length. For an infinite continuation a single equation works at all orders by the descending sequence of kernels in fixed degree. In fact as soon as the order passes $2N$, a relation already found automatically persists in any continuation.

## Finite contact forces a smooth branch

Here is a separate local argument to avoid requiring infinitely many continuation tests. Given **any** smooth branch jet along a smooth curve in this sextic, suppose that a degree-$e$ equation nonzero on $X$ vanishes on the jet of length
$$
         \boxed{\quad J=1+B(B-1),\qquad B=6e(6e-1).\quad}               \tag{5}
$$
Then some prime component has a smooth analytic branch along the curve with the prescribed first normal equation. In particular a nonzero trace as in (1) of [the curve construction](cyclic-prym-formal-curve.md) suffices. The bound is deliberately large.

Factor on $X$ using $\operatorname{Pic}(X)=\mathbb Z H$ and lift the factors to polynomials of degrees $e_i$ counted with multiplicity. At the generic point of $C$ the order in the two transverse coordinates of the smooth branch adds under products up to truncation. The function $e\mapsto B(B-1)$ is superadditive for positive integers by expansion. Hence some prime factor has order greater than its own $B_i(B_i-1)$. This order holds along all of $C$ by local freeness of the graded pieces. Replace the equation by this factor and use its own bound.

At a point of $C$ project to $\mathbb P^4$ from a general point. The projection on $X$ is finite and locally biholomorphic at the chosen point. Its fiber there meets the prime divisor only at that point, by avoiding the join of the point and divisor. The image divisor has degree $h\le6e$ by the projection formula. Thus locally its equation in the new coordinates defines exactly our divisor, with multiplicity one by generic reducedness under the local isomorphism. Choose affine coordinates $(w,x)$ with $x\in\mathbb C^3$, centered at the point, so this equation is monic $P(w,x)$ of degree $h$ in $w$, of total degree $h$, and the first normal equation can be solved for $w$. Represent the jet by an analytic graph $w=\phi(x)$ modulo the $J$-th power of the ideal of the projected curve. This is just the implicit graph construction at finite order, taking any analytic lifts of its finitely many coefficients. Then
$$
                P(\phi(x),x)\in I_C^J\subset\mathfrak m_0^J .
$$
The nonzero discriminant $\Delta(x)$ has degree at most $D=h(h-1)$. For $h=1$ or $\Delta(0)\ne0$ the analytic solution is immediate. Otherwise $D\ge2$ and $J>D(D-1)$.

### Loops detecting the branch

We show that the root nearest to $\phi$ at a suitable base point is fixed by local monodromy. Write $x=(s,v)$ with one general vertical coordinate $s$. After scaling, $\Delta$ is monic of degree $\deg\Delta$ in $s$. Take the vertical direction also off the tangent cone of $\Delta=0$ at zero. Consider $v=t v_0$ with general fixed $v_0$ and small positive real $t$. The roots $s_i$ of $\Delta$ near the origin are $O(t)$ by the tangent cone condition. Write $m_i$ for multiplicities, including also the other roots. Then
$$
                  \prod_{i<j}|s_i-s_j|^{2m_i m_j}
                            \ \ge\ c\,t^{D(D-1)}                    \tag{6}
$$
with a positive constant $c$. Indeed before absolute values this is, up to sign, the product of discriminants of the distinct monic irreducible factors to the squares of their multiplicities and of pairwise resultants to twice the products of their multiplicities. It is a nonzero polynomial in $v$ of degree at most $D(D-1)$ by the total degree bounds. This also covers just one distinct root.

In $|s|\le C_0t$ for a sufficiently large constant $C_0$, remove open disks about the nearby roots of radii
$$
                \tfrac14\min(t,\min_{j\ne i}|s_i-s_j|).
$$
On the remainder $|\Delta|\ge c' t^{D(D-1)}$. In fact take the nearest root $s_i$. If all distances from $s$ are at least $t/4$, the bound follows by degree. Otherwise the distance to $s_i$ is at least a quarter of its separation from the closest other root $s_j$. For every $k\ne i$, $|s-s_k|\ge|s_i-s_k|/2$. Use (6), boundedness of all roots and $m_i+m_j\le2m_i m_j$.

At any tie for the closest two roots of $P$ to $\phi$ one has
$$
                       |\Delta(x)|\le C_1|P(\phi(x),x)|.
$$
Indeed order the distances $a_1\le\cdots\le a_h$ with $a_1=a_2$. The squared product of pair distances is bounded by $\prod_{j=2}^h (2a_j)^{2(j-1)}$, hence by a constant times $\prod_j a_j$. Thus (6) and $P(\phi,x)=O(t^J)$ exclude a tie on the remaining slice. Every loop there fixes the closest root.

These loops suffice in a small product cylinder at zero. Take a fixed disk in $s$ enclosing the nearby cluster and a small ball in $v$ so the cluster stays inside and the other roots outside, with a common root-free collar. Off the collision locus of the distinct factors and roots in the base, the complement projects as a bundle of punctured disks. Its fundamental group is generated by fiber loops and lifts of base loops along a constant section in the collar, with paths to the base point. The latter loops contract in the full complement since the section extends over the ball. The bundle open surjects on fundamental groups into that complement by perturbing loops off the omitted complex analytic set. On our chosen fiber all punctures lie inside the shrinking disk, and the disjoint small circles and paths in the remainder generate. This proves the monodromy assertion.

### High contact and gluing

The selected root gives a single-valued holomorphic function $f$ off $\Delta=0$ in the cylinder. It is bounded by monicity, so extends holomorphically. At the center
$$
                  f-\phi\in\mathfrak m_0^{J-D/2}.
$$
To see this, choose the base point of the loops on a general ray $x=t(s_0,v_0)$ outside the cluster disks. On an open set of nearby ray directions for all small $t$, $|\Delta|\ge c''t^D$, using its initial form. The selected root remains closest by the no-tie estimate and continuity. The product of the distances from $\phi$ to all other roots is bounded below by a constant times $|\Delta|^{1/2}$, by the triangle inequality and boundedness. Hence $|f-\phi|=O(t^{J-D/2})$ there, which gives the claimed Taylor order.

Write $P=(w-f)P_1$ analytically. The order of $P_1(f,x)$ at zero is at most $D/2$ by the discriminant product formula. Since $J-D/2>D/2$, the same holds for $P_1(\phi,x)$. In particular its order along the curve is at most $D/2$. The identity at $\phi$ now gives $f-\phi\in I_C^{J-D/2}$ by adding orders in the regular normal coordinates and using local freeness. Two distinct analytic branches with this contact are impossible by the same discriminant bound. The contact order between graph ideals is intrinsic under analytic coordinate changes, so the selected branches agree on overlaps along the curve. They lift the curve to the smooth locus of the normalization, since normalization separates the local analytic branches and the chosen one is smooth. The lift is algebraic by projectivity and GAGA.

Resolving the divisor while preserving this smooth open now gives the [nonzero restriction to the curve](cyclic-prym-formal-curve.md#one-algebraic-equation-would-suffice). Applied to (4) and (5), this proves the finite test in the table. We have not established compatibility at every order in that test.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_formal_curve.py"
python3 -B "$d/cyclic_prym_positive_curve.py"
~~~

Use Python 3.10 or later, SymPy and PyYAML. The second calculation also prints the bounds for $n=10$. The sheaf and analytic arguments are mathematical proofs for review.
