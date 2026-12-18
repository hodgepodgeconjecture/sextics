# A polynomial moment test for a compact class

**Theorem for review.** Let $\omega$ be a rational top form on a complex variety of dimension $d$, representing a class from a smooth projective model on some dense smooth open. Let $s$ be **any** nonconstant rational function. Use ordinary de Rham cohomology of the function field. If there is a nonzero linear recurrence with constant coefficients for the classes
$$
                       M_j=[s^j\omega],\qquad j=0,1,2,\ldots,           \tag{1}
$$
even just on a tail, then $M_0=0$. In particular it suffices to kill all **positive** powers. A finite propagation test uses a differential equation in one variable. We also give a direct test by the ranks of local monodromies.

The compact hypothesis is essential. On the punctured line with $\omega=ds/s$ all positive powers are exact, but $\omega$ is not. The proof below separates the boundary part of the Gauss–Manin system, allowing mixed cohomology on the general fiber. It does not require the poles of primitives for the powers to be given in advance.

For the [protected wave equation](cyclic-prym-wave.md#the-moving-term) this gives an **equivalent** test using powers and no moving denominators in the individual relative curve reductions. The [one-polynomial construction](cyclic-prym-wave-one-polynomial.md) gives necessity. In a product of elliptic curves two matching recurrences give a positive example with a nonzero compact starting class. For the protected input we show how to kill any fixed finite block, and why a propagation argument for the *same* correction is needed. No such propagation or [protected certificate](../../data/cyclic-triple-residual/instance.rec) is proved here. [Finite replay](cyclic_prym_wave_powers.py). Prepared with OpenAI Codex assistance.

## A construction with two equal ratios

On two copies of $y^2=1-u^3$ write $(u,y),(x,v)$ for the coordinates. Put
$$
       H=\frac{1-u^3}{1-x^3},\qquad
       \omega=\frac{u^{-3}du}{y}\wedge\frac{x\,dx}{v}.
$$
Work on the product of affine curves with the zeros of the displayed factors removed. For $i,r$ integral use $A_i(r)=u^i(1-u^3)^r du/y$, with the same convention on the second curve. Differentiate $u^{i+1}(1-u^3)^r y$ to get
$$
       \left(r+\tfrac12+\tfrac{i+1}{3}\right)[A_i(r+1)]
                       =(r+\tfrac12)[A_i(r)] .
$$
The multiplier from $r$ to $r+1$ for $i=-3$ equals that from $-r-1$ to $-r$ for $i=1$. It is $(r+1/2)/(r-1/6)$. Therefore
$$
         [H^r\omega]=[\omega],\qquad [(1-H)^j\omega]=0\quad (j\ge1)
$$
on this open. Indeed the products use opposite steps. Differentiating $u^{-2}y$ shows $[A_{-3}(0)]=[A_0(0)]/4$. Thus the starting class is compact and **nonzero on the product open**, by Künneth and injectivity in degree one on shrinking a smooth projective curve. The second-kind form $x\,dx/v$ has a double pole at infinity and is nonexact since a primitive would have a single simple pole there. The theorem proves field exactness. This example uses an exponent shift to arrange the ratios before propagating.

## The geometric argument

We use the following standard mixed Hodge results. On a punctured algebraic curve the smooth part of a geometric cohomology system is an admissible variation of mixed Hodge structure, with graded polarizations and regular singular algebraic connection. We shrink the curve when necessary. We use compatibility of cohomology and direct images with the mixed Hodge structures, the fixed part theorem also after finite covers, and limiting mixed Hodge structures after making the local monodromy unipotent. For background see [the overview of mixed Hodge modules](https://arxiv.org/abs/1405.3096), especially Sections 22–23, [admissibility and relative monodromy](https://arxiv.org/abs/1605.00435), Section 3, and [the curve and fixed part results](https://arxiv.org/abs/1403.6443), Sections 6–7. We spell out the sub-local-system issue since a cyclic vector need not generate a Hodge subvariation.

### Reduction to a curve

Take a smooth affine open $U$ where $s$ and $\omega$ are regular and the compact hypothesis holds. A recurrence on a tail means that
$$
                 [p(s)q(s)\omega]=0
                    \quad\text{for all }q\in\mathbb C[s]              \tag{2}
$$
in the field for some nonzero polynomial $p$, incorporating an initial power if necessary. These vanishings hold on a **common** dense affine open. Indeed take a finite basis of the span of the classes in $H^d(U)$ and shrink to kill just that basis by the field primitives. Use this smaller $U$ from now on.

Shrink the target line to $S=\mathbb A^1\setminus\{a_1,\ldots,a_m\}$ over which $s$ is smooth and the higher direct images are local systems. Let $V=R^{d-1}s_*\mathbb Q$ there. It has weights at least $d-1$. We have
$$
                       H^d(U_S)=H^1(S,V)                              \tag{3}
$$
compatibly with mixed Hodge structures, by Leray. There is only one term since the smooth affine fibers have dimension $d-1$ and the base is an affine curve. We use complexifications for differential forms. The class of $\omega$ corresponds to $m_0\,ds$ where $m_0=[\omega/ds]$ in the generic fiber system, writing $ds$ first.

Let $R$ be the complex local subsystem generated over the differential field by $m_0$, namely its span with all covariant derivatives. Equivalently generate it using $b=p\,m_0$. If it is zero we are done. Shrink $S$ further so the first $\operatorname{rank}R$ consecutive derivatives of $b$, starting at order zero, give a frame. Finite punctures added for this purpose are allowed.

### Polynomial multiples see the classes with zero local restrictions

For a complex local subsystem $L\subset V_\mathbb C$ put
$$
 P(L)=\ker\left(H^1(S,L)\longrightarrow
                         \bigoplus_i H^1(\Delta_i^*,L)\right)
$$
using small punctured discs at the **finite** punctures only. There is no condition at infinity.

We claim that the image of $P(R)$ in $H^1(S,V_\mathbb C)$ is zero under (2). Use an algebraic one-form representative for a class in $P(R)$ in the derivative frame. This is possible by regular singular comparison on the affine curve. At each finite puncture there is a meromorphic connection primitive. In detail the local cohomology class is zero so a single-valued analytic primitive exists, and regular singularity gives moderate growth. One can integrate in a flat frame on sectors, with both changes of frame of at most polynomial growth. This gives at most a pole for the single-valued solution. Subtract the derivative of a rational section matching each primitive through sufficiently high order at the puncture. Partial fractions and polynomial interpolation do this simultaneously without new finite poles, also accounting for poles of the frame connection. The new one-form has polynomial coefficients in the derivative frame. Integrating by parts in cohomology thus expresses the class by a polynomial multiple of $b\,ds$. This proves the claim.

### The largest subsystem missed by this test

Take a base point on $S$ and standard generating loops about the finite punctures with monodromies $T_i$. Use the same letters for local systems and their fibers. Since the generators are free,
$$
 P(L)=\left(\bigoplus_i(T_i-1)L\right)\big/
                     \{((T_i-1)v)_i:v\in L\}.                         \tag{4}
$$
Call $L$ acyclic here if $P(L)=0$. In particular the direct test
$$
              \sum_i\operatorname{rank}(T_i-1)|_R
                       =\dim R-\dim R^{\pi_1(S)}                       \tag{5}
$$
suffices for the claim without any moment calculation.

If the image of $P(R)$ is zero, set
$$
              \widetilde R=\{v\in V_\mathbb C:
                         (T_i-1)v\in(T_i-1)R\ \text{for all }i\}.
$$
This contains $R$ and is stable since each generator changes its elements by elements of $R$. Also $(T_i-1)\widetilde R=(T_i-1)R$. By the zero image and (4), every tuple of these images is realized by one $v\in V_\mathbb C$, necessarily in $\widetilde R$. Thus $\widetilde R$ is acyclic.

Sums of acyclic subsystems are acyclic, by adding realizations of tuples in (4). Hence there is a largest one $A$, containing $R$ in our situation. It is defined over $\mathbb Q$ by uniqueness, since the monodromy matrices are rational and the property is invariant under all automorphisms of $\mathbb C$ over $\mathbb Q$.

### Why the largest subsystem is Hodge

We show that $A$ is an admissible subvariation. Assume $0<r=\dim A<\dim V$ and use the line $\ell=\bigwedge^r A$ in $\bigwedge^r V_\mathbb C$. The monodromy on $\ell$ is finite by quasi-unipotence at the punctures, since their loops generate the group. Pass to a finite normal cover trivializing this character. In $\bigwedge^r V$ on the cover the space $C$ of invariants is the fiber of a constant mixed Hodge structure by the fixed part theorem. It contains $\ell$, and the action on $C$ of the finite quotient of the original group preserves this structure. Indeed its action is by deck transformations on horizontal sections.

At the base point apply any operator $h$ of the form $u^p v^q$ on the Deligne summands $I^{p,q}$, with $u,v\in\mathbb C^\times$. This bigrading is functorial and compatible with tensor products and exterior powers. Thus the line of $hA$ lies in $C$ and has the same monodromy character as $\ell$. In particular $hA$ is still a local subsystem. Its dimension of global invariants is unchanged since the fixed part of $V$ itself is a sub-mixed Hodge structure.

For each finite puncture its dimension of local invariants is also unchanged. To see this, transport to a tangential fiber at the puncture, choosing a lift to the finite cover and a further local power cover for unipotence. Use the **limit** bigrading at this point. On $C$ the resulting operation is exactly the one already used, by functoriality of the limit for the inclusion of the constant fixed part. Thus it carries the transported $\ell$ to the line of the transported $hA$. A decomposable line determines its subspace. On the limiting fiber $\ker(T_i-1)$ is preserved by this operation. Indeed the semisimple part acts by a finite order Hodge automorphism and the logarithm of the unipotent part has type $(-1,-1)$, so its kernel in the semisimple invariant part is preserved. Here one may use nearby cycles with their semisimple action, or the deck action after local base change and the logarithm divided by the cover degree. It follows that $\dim(hA\cap\ker(T_i-1))=\dim(A\cap\ker(T_i-1))$.

By (5), $hA$ is acyclic, hence equals $A$ by maximality. Stability under all these operators makes $A$ a sub-mixed Hodge structure at the base point. To see admissibility without a claim about arbitrary flat subspaces, the rational determinant line on the finite cover is now a constant sub-mixed Hodge structure of $C$. Wedge with this line, viewed as a morphism $V\otimes\ell\to\bigwedge^{r+1} V$ of admissible variations. Its kernel is $A\otimes\ell$. This gives the asserted subvariation, with descent by the finite action. The cases $A=0,V_\mathbb C$ are immediate.

### Finishing the proof

The weights on $A$ are at least $d-1$. The part of weight $d$ in $H^1(S,A)$ comes from $H^1(S,W_{d-1}A)$ by the weight bound for the quotient and strictness. For a pure variation of weight $d-1$ this lowest part has zero local restriction at every puncture by the intersection cohomology description on the complete curve. Equivalently the local coinvariants with their Tate twist have weights at least $d+1$, as seen from the monodromy filtration on the unipotent part. This also follows from the curve exact sequence in [Section 6.4](https://arxiv.org/abs/1403.6443) after a finite cover. Thus $W_d H^1(S,A)$ is contained in $P(A)$ and is zero.

The class in (3) is in the image from $H^1(S,A)$ since the representative is in $R$. It has weight at most $d$ by the compact hypothesis. Strictness for this image makes it zero. This proves the theorem and also proves the direct rank criterion (5).

## Propagation and a finite test

Here is a way to certify (2) without a prior order bound for rational primitives. Take $b=p\,m_0$ as above. Find any nonzero operator
$$
           \sum_{i,k}c_{ik}s^k\nabla_s^i
$$
annihilating $b$ in generic relative cohomology. Such an operator exists by finite dimension and clearing denominators. We may use a smaller open to check the identity. For $N_j=[s^jp(s)\omega]$ integration by parts gives
$$
  \sum_\ell C_\ell(j)N_{j+\ell}=0,\qquad
  C_\ell(j)=\sum_{k-i=\ell}(-1)^i c_{ik}(j+k)_{\underline i},            \tag{6}
$$
where the underline denotes falling factorial. Use $j\ge0$ with all indices nonnegative. For a given shift the indicated nonzero terms have distinct degrees, so the extreme polynomials are nonzero.

Write $l,h$ for the lowest and highest shifts. Choose $j_0\ge\max(0,-l)$ strictly above all nonnegative integer roots of $C_h$. It suffices to kill $N_0,\ldots,N_{j_0+h-1}$ in the field, with an empty list allowed. Then (6) propagates the identities. This test can use any representation of the relative system, including a larger system with a convenient operator. Its length depends on the chosen representative and operator.

## Back to the protected wave curve

Use [notation (1)–(4)](cyclic-prym-wave-one-polynomial.md#the-equation) with base $K=\mathbb C(x,z,a)$, $Q$ monic of degree twelve, $W^6=T^6Q$, $\Omega=dx\wedge dz\wedge da$ and
$$
                   \mathcal E t=Qt'+5Q't/6 .
$$
Take $F=1+Qg$ for a monic polynomial $g\in K[u]$, with $F$ squarefree of degree $n$. We have the following equivalent test for the protected certificate. For **some** $F$ and some $t\in K[u]$ of degree at most $n-2$, require
$$
  \boxed{\displaystyle
    \left[F^j (B-\mathcal E t)\frac{du\wedge\Omega}{W}\right]=0
                        \quad\text{for all }j\ge1 .}                  \tag{7}
$$
Here is a restriction allowed in the test. For each $j$ one may insist on a primitive with polynomial coefficients in $u$ after extracting $1/W$, with arbitrary rational coefficients on the base. Thus there need be **no moving poles** in verifying these moments. The same is sufficient with any nonconstant $F$ and any $t$ without degree bounds or the coprimality conditions, and one may use a nonzero constant recurrence instead of (7).

Indeed if a certificate exists, use the polynomial identity (4) of the one-polynomial test. In its notation
$$
          -F^{j-1}dF\wedge\sigma
$$
is a primitive for (7). The distribution of derivatives in (3) is important here. Multiplying the logarithmic primitive by $F^j$ gives no cross term because $dF$ is already present. For sufficiency the correction $(\mathcal E t)\,du\wedge\Omega/W$ is exact, and the starting scalar is from a compact class on an open. For this last hypothesis use the [proper surface transfer and the nine-term combination](cyclic-prym-wave-targets.md#differentiating-on-the-proper-surfaces). On the proper curve family over a smaller affine base only degree three with coefficients in relative degree one contributes in this character. The transferred combination has zero elliptic trace there and differs from $-B/25$ times the regular relative form, with base volume, by a connection derivative. This comparison takes place before allowing moving poles. Consequently the compact class restricts to the required class on a dense open, up to nonzero scale. Apply the theorem with $s=F$ and then the [field equivalence](cyclic-prym-wave.md#normalization).

For a proposed $F,t$, even a recurrence (6) verified only over the field can be used if the initial checks give (7) in the field. There is no requirement to fix a common open for those calculations. The common-open step in the proof applies afterward.

## Every finite block can be made to vanish

Fix $F$ of degree $n$ as in (7). If the degree of the correction is allowed to grow, **every prescribed finite block** $1\le j\le r$ can be killed already by differentiation in $u$ alone. Here is the linear construction and a bound. Put $H=K[u]/\mathcal E(K[u])$ as a vector space. It has basis the degrees zero through ten by the degree increase of eleven. In $H$,
$$
                 [F^j(B-\mathcal E t)]=[B F^j]+j[Q F' F^{j-1} t].
$$
Write $R_j=Q F'F^{j-1}$. The map $t\mapsto([R_jt])_{j=1}^r$ surjects onto $H^r$. In fact it suffices to use degrees through
$$
          2m+11(r-1)+10,\qquad m=(n+11)r(r+1)/2 .
$$

To prove this let $\ell_j$ be functionals on $H$ annihilating the image in sum. Test also with $\mathcal E t$ and use $\mathcal E(Rt)=R\mathcal E t+QR't$. Thus the same vanishing holds replacing $R_j$ by $(Q\partial_u)^i R_j$ for $0\le i<r$, losing at most eleven degrees per step. The square matrix of these polynomials has nonzero determinant of degree $m$. The leading coefficient, up to nonzero factors, is a Vandermonde on the distinct degrees $nj+11$, since each differentiation uses the next multiplier higher by eleven. Multiply by its adjugate, using the rows of the identities with corresponding polynomial multipliers of degree at most $m$. Hence each $\ell_j$ kills the determinant times arbitrary polynomials of degree at most $m+10$. These multiples span $H$ by the [local interpolation for (5)](cyclic-prym-wave-one-polynomial.md#a-bounded-numerator-for-any-successful-set-of-poles). So all functionals vanish.

In the following examples take $g=u^{n-12}+x-1$. Just $11r$ coefficients of $t$ suffice. We use the map in increasing $j$, inside each block increasing degree, with inputs in increasing degree. The last column is the constant entry of the reduced **next** moment for the unique correction of degree less than $11r$. All entries are at $(2,3,1)$ modulo $1009$.

| $n$ | $r$ | $\deg t$ | determinant | next constant |
|---:|---:|---:|---:|---:|
| 18 | 1 | 10 | 982 | 158 |
| 18 | 3 | 32 | 574 | 273 |
| 18 | 6 | 65 | 430 | 356 |
| 18 | 10 | 109 | 611 | 83 |
| 23 | 2 | 21 | 551 | 519 |
| 34 | 3 | 32 | 889 | 371 |
| 45 | 4 | 43 | 8 | 777 |

The replay solves with the integrated columns and checks each original power independently of that integration by parts. The ranks lift to characteristic zero. The next nonzero entries concern only this polynomial quotient, leaving the other three derivatives available. The last three rows even meet the bound $n-2$ in (7) by changing $F$ along with the block. Thus finite agreement alone is weak evidence. A useful construction would propagate the powers for one fixed choice, for example by matching two recurrences as on the product of curves.

## Replay

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_powers.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. The program verifies the two ratio identities and the table. The mixed Hodge argument, the equivalence of the field test and the general interpolation bound are mathematical proofs for review.
