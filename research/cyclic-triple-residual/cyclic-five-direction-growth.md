# Five directions generate both middle layers on the fixed sextic

The [December 11 discussion calculation](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20323376) reports ranks 119 and 104 for multiplication by five specified monomials in the protected and conjugate characters at the fixed sextic modulo 109. The [replay](cyclic_five_direction_growth.py) reproduces both numbers. The discussion also reports zero pairings for the 2,146 complete-intersection types it scanned and no type among 42,000 uniform Pfaffian or Hilbert–Burch templates meeting both dominance over the 49-dimensional family and fiber dimension at least two. Those scans concern the stated templates and base family.

There is a **five-dimensional affine family through Fermat and the protected sextic** with full middle generation on **both** sides and strict normalized two-step growth. These are characteristic-zero results at each of those two fibers. Five is the minimum number of directions for simultaneous generation since four images of a 26-dimensional space span at most 104 dimensions.

In coordinate order $X_0,X_1,X_2,Y_0,Y_1,Y_2$, encode a monomial by its six exponents. The family is $F_{\rm Fermat}+\sum_{i=0}^4 u_iT_i$. Each row gives one polynomial.

| Direction | Signed monomials |
| --- | --- |
| $T_0$ | +310110 +303000 +200112 +110031 +103011 +013110 |
| $T_1$ | +200202 +400101 −130011 −020103 +020040 +000033 |
| $T_2$ | −040110 +013020 −110031 −013110 −110301 −000033 |
| $T_3$ | −000213 +000330 +103011 +103101 −200022 −110211 |
| $T_4$ | +200202 −033000 −220002 +006000 −330000 +013200 |

All five are invariant and independent in the degree-six Jacobian quotient at each fiber. The fixed sextic has $u_0=5/7$ and $u_1=\cdots=u_4=0$. In the Jacobian ring let $A,B,C$ be the protected layers in degrees 6, 12, 18. Their dimensions are 41, 119, 26. The dual numerator character is the socle character minus that of the source. Its first two layers have dimensions 26 and 119. The five maps into the middle span it in each character at both fibers, independently at 101 and 109. For the fixed non-Fermat ring the replay reduces actual gradient multiples. The free monomial counts match the regular-sequence character Hilbert dimensions in characteristic zero, so the displayed modular bases lift and full-rank minors apply over $\mathbb Q$.

Write $M_{ij}:A\to C$ for multiplication by $T_iT_j$. With row-vector conventions the replay forms the square integer-coefficient combination $\sum_{i\le j} M_{ij}\otimes K_{ij}$, where the auxiliary matrices are $26\times41$ with entries in $\{0,1,2\}$. It checks commutativity of the two compositions for every pair and certifies rank 1,066 at both primes at each fiber. Thus for any subspace $S\subset A$, even after algebraic extension, $26\dim S\le41\dim\sum M_{ij}S$. Indeed the invertible block map restricts injectively on the direct sum of 26 copies of $S$. The inequality is strict for $0<\dim S<41$ by coprimality. Transposition gives the corresponding strict reverse inequality for the dual maps.

In particular the graded commuting endomorphisms of this three-layer tuple on the protected sector are scalar. Over an algebraic closure, subtract an eigenvalue of the first endomorphism. The two-step maps send its kernel into the kernel at the terminal end, and its image into the terminal image. If both initial spaces had positive dimension the two strict inequalities would add to a contradiction. Thus the first endomorphism was scalar. Surjectivity onto the terminal layer from all composites, and onto the middle from the first layer, forces the same scalar throughout.

These checks concern ordinary multiplication in the Jacobian rings. The [earlier Fermat comparison](fermat-three-layer-growth.md) explains the additional hypotheses for using opposite-prime curvature in the actual relation space. A family of curves with nonzero protected trace on the fixed target remains missing. One can now ask for a family dominating this explicit five-dimensional base.

Replay from the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_five_direction_growth.py
~~~
