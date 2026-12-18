# A closed two-form for the full cone equations

**Local analytic theorem for review.** In the [four-coordinate chart](cyclic-prym-cone-mixed.md#passing-to-ordinary-displacements) the six unsolved equations are equivalent, including scheme structure, to the vanishing of one closed holomorphic two-form as a tensor. This works for the **full** equations after eliminating the high powers of $T$. It gives a way to study their geometry even though the first two [explicit branches](cyclic-prym-cone-mixed.md#what-happens-for-these-two-solutions) have isolated solutions. A surface of solutions with nonzero trace is still needed. Prepared with OpenAI Codex assistance.

## A residue series

Here is the general identity. Let $z$ be four spatial variables. Vary two linear forms $V,B$ and four cubics $h_1,\ldots,h_4$ in $z$ holomorphically on a parameter manifold. Assume the cubics have no common projective zero. Fix a homogeneous sextic $P(z,V,B)$, and put
$$
         R=P(z,V,B)-\sum_i h_i^2,\qquad \Xi=dV\wedge dB .
$$
Differentiation $d$ concerns just the parameters. Work near a point where $R=0$ as a polynomial. Write
$$
 \delta(h)=\frac1{h_1 h_2 h_3 h_4},\qquad
 \Delta=\sum_i\partial_{h_i}^2,
$$
where the partials act on the four placeholders before substitution. Use $\operatorname{res}$ for integration against $dz_1\wedge\cdots\wedge dz_4/(2\pi i)^4$ over a local complete intersection residue cycle. Then
$$
 \boxed{\displaystyle
 \Omega=\sum_{m\ge1}
   \frac{(-1)^{m-1}}{4^{m-1}m!(m-1)!}
            \operatorname{res}\left(R^m\,\Xi\,\Delta^{m-1}\delta(h)\right)
                   \quad\text{satisfies}\quad d\Omega=0 .}            \tag{1}
$$
The first term is the usual socle pairing against the quadrics $\Xi$. All terms have the correct homogeneity, with numerator degree $6m+2$, denominator degree $6m+6$ and spatial volume degree four.

To prove this, compute with fractions modulo those missing a denominator. Such terms integrate to zero, also for higher powers, by the residue property. All placeholder partials preserve the subspace of discarded fractions. We have $h_i\delta=0$ modulo this subspace and hence
$$
        h_i\Delta^m\delta=-2m\,\partial_{h_i}\Delta^{m-1}\delta.
$$
Also $d\Xi=0$ and
$$
                       dR\wedge\Xi=-2\sum_i h_i\,dh_i\wedge\Xi.
$$
The derivative of the first power of $R$ contributes zero against $\delta$. For each $m\ge1$ the derivative of the denominators in term $m$ cancels the derivative of $R^{m+1}$ in term $m+1$, since the coefficients satisfy $c_m+4m(m+1)c_{m+1}=0$.

For convergence take a fixed compact residue cycle about the central complete intersection. After shrinking the parameter neighborhood the absolute values of all $h_i$ on it are bounded below by some $\eta>0$. One can use this same cycle throughout. Indeed choose small regular radii in the target, use the preimage torus cycle and deform it slightly as the cubics vary by compactness and transversality. It stays homologous in the complement of the moving denominators. For $j=m-1$ expand the power of the Laplacian. The sum of multinomial coefficients is $4^j$ and each product of factorials $(2a_i)!$ for $\sum a_i=j$ is bounded by $(2j)!$. Thus after the coefficient in (1) the bound apart from $\Xi$ and the integration factor is
$$
              \frac{(2j)!}{(j+1)!\,j!}\,\eta^{-4-2j}|R|^{j+1}.
$$
Shrink until $4|R|/\eta^2$ is uniformly less than one. The series converges normally, so the holomorphic differentiation and cancellation are valid.

## Application to the actual sextic

Use $z=(v,x,y,T)$ and the two displaced forms $V_t,B_t$ of the [mixed construction](cyclic-prym-cone-mixed.md). The four cubics are the corrected $S'$, the corrected $D_t$, and the two fixed linear combinations $(f'+g')/2,(f'-g')/(2i)$ of the corrected last two factors. Take $P$ to be the starred displaced sextic. Hold $k,\lambda,H,G$ fixed when differentiating. Use the four parameters $r,s$ after solving all but the last six equations.

The remaining residual $R$ has the form
$$
                   R=\lambda^2 T^2\sum_{\nu=1}^6 b_\nu p_\nu(v,x,y).
$$
The $p_\nu$ are the six quartic monomials in the nonpivot rows, and $b$ is the divided residual (5) of the mixed note. In particular (1) is defined throughout a neighborhood of $\lambda=0$, even where $b\ne0$. The two-form $\Omega/\lambda^2$ extends holomorphically and is closed in the four parameters. Its six entries equal a holomorphic matrix times $b$, by factoring out one copy of $R$ from every term.

At $\lambda=0$ the matrix comes entirely from the first term. In the cubic quotient
$$
 A=\big(\mathbb C[v,x,y]/(D,f,g)\big)[T]/(T^3+L/2)
$$
the $T^2p_\nu$ are a basis of $T^2(R_0)_4$ by the pivot choice. They pair perfectly into $A_8$ with $(R_0)_2$. The latter has basis the six coefficients of $\Xi$ by the wedge rank. Thus the matrix is invertible at the seed and remains invertible nearby. At the central parameter the residue in $T$ of $T^2/(T^3+L/2)$ has factor one when taken over all three roots, so the form specializes to (3) of the mixed note up to a fixed nonzero scalar from the choice of cubics and orientation.

This proves the assertion about ideals. The formula gives differential identities without expanding the implicit algebraic functions to high order. For example the derivative at a zero, viewed as an element of $T^*\otimes\bigwedge^2 T^*$ for the local fourfold tangent space, has zero alternation. The zero condition requires all six entries. Restricting the form to a candidate surface would test just one linear combination.
