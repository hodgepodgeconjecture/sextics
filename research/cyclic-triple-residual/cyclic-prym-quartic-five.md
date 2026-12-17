# A regular section giving nonzero quartic trace at five

**Construction for review on a special fiber.** Use the [surface of lines](cyclic-prym-frame-surface.md) over $\overline{\mathbb F}_5$ with the elliptic point $(A,B)$ there. The nonzero three-form in that chart admits a global second solution for the [quartic trace](cyclic-prym-quartic-trace.md). We give a section by a determinant of order eight. Its plane trace at the seed is $4$. Including the double cover and the isogeny gives $2$, in the normalization below.

The section is regular on a projective model. The construction uses one component of the reduced surface. It leaves open the lifting problem and the contribution of other components in a global reduction. The unchanged elliptic mark is [known to fail](cyclic-prym-frame-surface.md) in characteristic zero. Prepared with OpenAI Codex assistance.

## Surface and projection

Let $S$ be the normalization of the projective closure in $\mathrm{Gr}(2,6)$ of the smooth surface component through
$$
  A_0=(0,2,1,1,0,2),\qquad B_0=(3,3,0,4,1,0)
$$
in record order $(u,v,T,x,y,w)$. Denote the point by $o$. In the chart $N=[T,y]=1$ of Plücker coordinates take the row basis
$$
       (a_u,a_v,1,a_x,0,a_w),\qquad(b_u,b_v,0,b_x,1,b_w).
$$
Write $z$ for these eight free entries, the $a$ row first. Retain the six equations of positions $0,1,3,4,5,6$ of the [divided system](cyclic-prym-frame-surface.md#the-volume-with-its-scale) after reduction. Equivalently these are the four Hermitian pairings and $E_3=E_4=0$. Position two recovers $p=-E_2/2$. Each of the six equations has degree at most six. Write $\mathcal A$ for the Plücker bundle on $S$.

With the scale of that chart the three-form is $\beta\wedge\eta$, with
$$
       \beta=162\,b_v b_x D_b,\qquad
       \eta=dA/B^2,\qquad 9(A^3+B^3)=1.
$$
In particular $\beta(o)=4\,db_w\wedge dp$. This is a regular canonical form on the smooth locus of $S$. Indeed the [line trace](cyclic-prym-line-trace.md) of the numerator $2T^4vx$ gives this form up to a nonzero constant. On the entire smooth locus the universal line bundle of projective lines maps to the smooth fourfold. Pull back the same normal-sequence class there and trace the top differentials along the projective lines. This extends the formula across changes of chart. On the normal surface the form is therefore a section of the dualizing sheaf, which is reflexive.

Choose two Plücker linear forms $\ell,m$ vanishing at $o$ such that $N,\ell,m$ have no common zero on $S$ and
$$
          d(\ell/N)|_o=db_w,\qquad d(m/N)|_o=dp .
$$
The morphism $\pi_0=[N : \ell : m]$ to $\mathbb P^2$ is finite since $\mathcal A$ is ample. It is étale at $o$, hence generically separable.

Here is a bounded choice of coefficients. The [compact marked calculation](cyclic-prym-contact-pair.md#the-marked-surface-with-its-multiplicities) gives $d=\deg S\le 12\cdot2052=24624$, since the entire projected cycle has this degree with positive multiplicities. Take the fourteen coordinate minors other than $N$, in lexicographic order, and subtract their seed values times $N$. Denote the results by $P_j$, starting at zero. Put $L(t)=\sum_{j=0}^{13}t^jP_j$.

1. Choose $t$ so that $L(t)$ cuts every curve component of $N=0$ properly and has a nonzero differential at $o$ in this chart. At most $13(d+1)$ values are excluded. On each component some $P_j$ is nonzero, and the fourteen differentials span at $o$.
2. Choose a second parameter so that its form misses all points of this cut and its differential is independent of the first. The same bound applies since the proper cut has at most $d$ points.
3. Normalize the two differentials by an invertible two by two matrix to give $\ell,m$.

Both choices can be made in $\mathbb F_{5^8}$ since $320125<390625$. This is a bound by counting, without enumerating that field. One can also work with two independent indeterminates. In the chart, $b_w$ and $2(b_v-3-b_w)$ have the required differentials. Specifying the differentials alone would not ensure the base condition.

## Isolating one point of a possibly nonreduced fiber

Append $\ell,m$ in the chart to the six equations, giving $f_1,\ldots,f_8$ in the indicated order. Form a matrix $D(z)$ of divided differences, replacing the coordinates by their seed values $z^0$ from left to right. Thus
$$
            D(z)(z-z^0)= f(z)-f(z^0),\qquad D(z^0)=J_f(z^0).
$$
Each entry in a row has degree at most the degree of that equation minus one. The replay checks that $\det J_f(z^0)=1$ with the stated jets. This determinant is unchanged by adding to the last rows combinations of the six normal covectors. The last two polynomials have degree at most two in the chart. Hence
$$
               \deg\det D(z)\le 6\cdot5+2=32.
$$
Homogenize to degree 32 in the Plücker coordinates using $N$, since each free entry is a signed minor divided by $N$. Call the result $Q$.

Thus $Q/N^{32}$ is one at $o$. At **every other point** above $[1:0:0]$ it lies in the ideal $(\ell/N,m/N)$ in the local ring. Indeed $N$ is a unit there. Some $z_i-z_i^0$ is a unit, since the seed is smooth and has only one preimage. Multiply the divided difference equation by the adjugate matrix and restrict to the surface. This proves the ideal inclusion, also after normalization.

## A plane trace

Use the power $k=31$ and coordinates $U,V$ on the target plane. Put
$$
       \pi=[N^k : \ell^k : m^k],\qquad
       g=NQ(\ell m)^{k-1}\in H^0(S,3k\mathcal A)
                               =H^0(S,\pi^*\mathcal O(3)).
$$
We claim
$$
                   \operatorname{Tr}_\pi(\beta\,g)=4
           \quad\text{in } H^0(\mathbb P^2,\omega_{\mathbb P^2}(3)),    \tag{1}
$$
using $dU\wedge dV$ in the affine trivialization.

First take the trace along $\pi_0$ of $\beta Q/N^{32}$ over its first chart, with coordinates $u=\ell/N,\ v=m/N$. This is $F(u,v)\,du\wedge dv$ for a polynomial $F$. For clarity, for a finite morphism of these surfaces the dualizing sheaf pushes forward to the homomorphisms from the pushed forward structure sheaf into the target dualizing sheaf. This is finite duality, or the dualizing module formula for a finite algebra over a regular local ring of the same dimension. Normal surfaces are Cohen–Macaulay. Evaluation at one is regular and agrees with trace of top forms on the finite étale locus. In the completion at the origin the finite algebra decomposes by points of the fiber. All terms except the seed vanish modulo $(u,v)$ by the ideal inclusion and linearity of the trace. The seed is étale, giving $F(0,0)=4$.

The remaining factor in the first chart is $(uv)^{k-1}$, and taking the trace through $U=u^k,V=v^k$ uses
$$
       (uv)^{k-1}du\wedge dv=k^{-2}dU\wedge dV .
$$
Averaging $F$ over the two independent groups of $k$-th roots keeps just the monomials whose two exponents are divisible by $k$. The value at the origin is unchanged. Globally the result is regular in $\omega_{\mathbb P^2}(3)$ by the same finite duality, so is constant. This proves (1).

## Passing to the quartic and testing a lift

Use $E$ with the displayed invariant differential, choosing an origin and identifying it with the Weierstrass curve over the algebraic closure. Use the [degree-nine map](cyclic-prym-quartic-trace.md#every-witness-admits-this-one-quartic) $\mu\colon E\times\mathbb P^2\to D$ and the composite
$$
      Y_0\longrightarrow E\times S
          \xrightarrow{\,1\times\pi\,} E\times\mathbb P^2
          \xrightarrow{\ \mu\ } D .
$$
The first map is normalization in $\rho^2=p/(3AB)$ from the [special chart](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic), taking all components. All maps are finite and generically separable. Use $g$ in the pullback of the relative anticanonical line of $D/E$, which over the plane is $\mathcal O(3)$. Its inclusion as a four-entry syzygy is $c=g\,s$ in the notation of the quartic test.

Normalize the generator of $\omega_D\otimes\bigwedge^2T_{D/E}=q^*\omega_E$ so its pullback by $\mu$ is $\eta$ on the first factor, using relative contraction on the plane. This is possible since $[-3]$ is étale. The scalar of the trace of $(\beta\wedge\eta)c$ in this generator is
$$
                             2\cdot 9\cdot4=2\bmod 5 .               \tag{2}
$$
Indeed the quadratic algebra traces a pulled back section by multiplication by two. The plane trace gives (1), and the étale map traces the pulled back generator by multiplication by nine. This convention specifies the scalar independently of scaling the change of elliptic coordinates.

**A test for a proposed mixed-characteristic construction.** Work over a discrete valuation ring, with a smooth target $D$ of the indicated type over the ring and a finite cover of it with a morphism to the frame on the generic fiber, allowing a rational map to the frame after resolution. On the generic fiber require a dominant generically finite frame map and a regular four-entry syzygy on the normalization of each component. At the generic point of the special target suppose the cover is finite étale, the product of the pulled back frame form and the syzygy is integral, and the reductions on some sheets give the full diagram above with the displayed normalization. If the sum from the remaining sheets does not cancel (2), the protected certificate follows. Indeed finite étale trace commutes with reduction there. Thus the scalar of the characteristic-zero test is nonzero. As usual one can work in a finitely generated field of definition in characteristic zero and embed it in $\mathbb C$.

The generic requirements remain substantial. For example, on a threefold with three projection sections having a transverse common zero, blowing up that point subtracts $k$ times the exceptional divisor from the plane class for their $k$-th powers. In a lift using the same expression $NQ(\ell m)^{30}$ in the relative line, regularity there requires order at least $93$. If $N,\ell,m$ are parameters then $Q$ must have order at least $32$. The interpolation at $o$ supplies no such condition at new base points. A different elliptic mark and use of all four entries are available in the characteristic-zero test.

## Verification

With Python 3.10 or later, SymPy and PyYAML run

~~~sh
d=research/cyclic-triple-residual
for t in trace_bundle frame_surface quartic_five; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The last replay checks the quartic derivative, the six equations and all fourteen divided-difference rows for the possible hyperplanes, the Jacobian, the degree bound and the two normalizations of the trace at the seed. It also checks the power-map calculation by multiplication matrices. The avoidance count, use of compact forms and passage through finite maps require geometric review. No lift of the syzygy or other sheets is asserted.
