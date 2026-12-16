# Elliptic curves with extra symmetry at Fermat

**Result for review.** Consider a smooth open of the Hilbert scheme of the Fermat fourfold $X_0$ as in the [deformation test](cyclic-prym-obstruction.md), allowing arbitrary boundary on a smooth projective compactification. Suppose the general curve is smooth, integral and elliptic and evaluation dominates $X_0$. Let $H$ be the group of automorphisms of $X_0$ which preserve **each** general curve setwise. To kill the volume directions $W^{3,1}$ and detect at least one protected direction in $V^{3,1}$, there are only two possibilities.

1. Every element of $H$ fixes the volume form.
2. $H$ consists of the identity and a single reflection of order two. The curve is an elliptic quartic. There is an eight-dimensional normal image test on the quotient conic below.

This argument uses only smoothness near general curves. Under the full compactification hypotheses the [period kernel theorem](cyclic-prym-period-kernel.md#no-symmetry-preserving-each-general-curve) also excludes any nontrivial $H$.

In particular **two commuting reflections cannot work**. The obstruction is visible on a general smooth curve. It does not require a compactification of the Hilbert open. The calculation here leaves the remaining cases open without the compactification hypotheses. Prepared with OpenAI Codex assistance.

## The symmetry group

Write $F_0=\sum z_i^6$ in the coordinates $z=(u,v,T,x,y,w)$. Every automorphism preserves the hyperplane class by Lefschetz and is induced by a linear transformation. The Hessian determinant is a nonzero multiple of $\prod z_i^4$. Its preservation up to scalar forces a monomial matrix. After a common rescaling the entries in its permutation pattern are sixth roots of unity. In particular the group is finite. We use pullback actions, with volume character the determinant of a lift preserving $F_0$.

The normal bundle $N$ of a general elliptic curve $C$ in this family has trivial determinant by adjunction. By dominance in characteristic zero, three moving sections are independent at some point of a general $C$. Their determinant is nowhere zero, so $N=\mathcal O_C^3$. In particular the Hilbert open has dimension three and evaluation is étale **all along** general curves. The wedge condition holds. Two useful consequences are as follows.

* A general $C$ misses any given closed subset of codimension at least two in $X_0$. Its inverse image in the étale open has dimension at most two. In particular any prescribed finite list of distinct hyperplanes cuts $C$ in nonempty, pairwise disjoint divisors. Indeed the intersection of any two hyperplanes meets $X_0$ in dimension two, since a smooth sextic cannot contain a projective three-space. The latter follows also by taking a common zero there of the two normal derivatives.
* The elements of $H$ act trivially on $N$ under its moving trivialization. They act faithfully on the general curve by dominance. Thus the character on the holomorphic differential of $C$ is the volume character, by equivariant adjunction. The cylinder kills all nontrivial residue characters for $H$ by functoriality of integration.

If an element has nontrivial volume character, its action on $C$ has fixed points. Indeed on an elliptic curve a nontranslation acts, after a translation of origin, by a root of unity of order $2,3,4$ or $6$. At such a fixed point the action on $T X_0$ has three eigenvalues one and the nontrivial eigenvalue on the tangent line of $C$. It follows that the element is a projective reflection. To see this, a fixed component has dimension three and each projective fixed component of the ambient action is a linear eigenspace. The absence of three-spaces in $X_0$ forces an eigenspace of vector dimension at least five.

The monomial reflections are single coordinate scalings and swaps of two coordinates with reciprocal scalings. A swap has order two. The isolated ambient fixed point opposite the fixed hyperplane lies off $X_0$ in both cases. With the lift fixing the hyperplane pointwise as vectors, the order of the volume character is the order of the reflection. The transverse intersections of $C$ with that hyperplane are precisely its fixed points. There are $4,3,1$ for orders $2,3,6$, respectively, by the degree of $1-\alpha$ on the elliptic curve for the indicated primitive root $\alpha$. These are therefore the only possible degrees of $C$. Degree one is impossible.

## A reflection of order three

Such a curve is a plane cubic. Use $a=z_i$ for the scaled variable. Two independent fixed linear forms on its span and $a$ give plane coordinates. The projection from the $a$ vertex has degree three and is the quotient by the reflection, with $a^3=q$ a binary cubic. Indeed the plane of $C$ is invariant, contains the moving eigenline and avoids the vertex on $C$. The invariant section $a^3$ descends along the quotient because the hyperplane bundle is pulled back from the quotient line.

The normal map here and below is
$$
       H^0(N_{C/\mathbb P^5})\longrightarrow H^0(\mathcal O_C(6)).
$$
In the numerator character of $a^2$ its image consists of $a^2 q$ times binary linear forms. In fact the three fixed linear equations of the plane give no variation in this character. For the remaining equation use
$$
        F_0=(a^3-q)(a^3+q)+q^2+\sum_{j\ne i}z_j^6
$$
with $q$ extended using fixed coordinates. On $C$ its multiplier is $2q$, and the cubic variations in this character are $a^2$ times binary linears.

If $a\ne T$ the [replay](cyclic_prym_elliptic_symmetry.py) finds a volume-sector monomial $a^2 R$ with $R$ a product of four other coordinate factors. The quartic $R$ does not vanish at any zero of $a$, by the disjointness above. It cannot be divisible by $q$ on the line. Thus the volume test fails. For $a=T$ neither protected numerator weight has exponent two in this variable, so the protected trace is zero.

## Two reflections of order two

A remaining nontrivial volume character has image of order two, and every element of the other coset is a reflection. If there is more than one such element, take two distinct reflections $r,s$. Their product on $C$ is a nontrivial translation preserving the degree-four hyperplane bundle, so its order divides four. It cannot have order four. Indeed $C$ spans a projective three-space by Riemann–Roch and the genus formula for smooth plane curves. The complete four-dimensional space of hyperplane sections under a translation of order four has four distinct eigenvalues, up to an overall scalar. To see this, normalize the lift on the line bundle to order four. The linearized bundle descends to degree one on the étale quotient. The four character lines in the pushforward of the structure sheaf of the cover have degree zero, so each character has one section by Riemann–Roch.

On the other hand the product of the two normalized reflections fixes a subspace of vector dimension at least four in ambient dimension six. Its restriction to the four-dimensional span of the curve therefore has a repeated eigenvalue. This contradiction proves the claim. Thus $r,s$ commute. Their normalized lifts commute too, by their common fixed vectors. After individual rephasings of coordinates by sixth roots, preserving all the monomial tests up to scalar, the possibilities are two signs, a sign and a disjoint swap, two disjoint swaps, or two swaps on the same pair with opposite signs.

Use coordinates $a,b$ on the two moving axes, negated by $r,s$ respectively. The span of $C$ contains both axes and has two remaining fixed coordinates. Projection to their ratio has degree at most four and is invariant under the faithful order-four group. Hence its degree is four and it has no base point. It realizes the quotient $C\to\mathbb P^1$. The squares $a^2,b^2$ descend to binary quadratics $p,q$ as before. The equations $a^2-p,b^2-q$ cut out $C$ on its span, since they define a finite flat cover of degree four of the line and contain $C$ with this same degree.

Write $F_0$ in $a^2,b^2$ and fixed coordinates, and put
$$
              P=\partial_{a^2}F_0,\qquad Q=\partial_{b^2}F_0 .
$$
In the character odd for both reflections the normal image is
$$
                           ab\langle P|_C,Q|_C\rangle .               \tag{1}
$$
Indeed extend $p,q$ using fixed linear coordinates. Subtract $F_0$ evaluated at $p,q$ and divide the difference using the two equations of the curve. The two coefficients on $C$ are precisely the displayed derivatives. The remainder is in the two fixed linear equations of the span. These give no normal variations in this character, and each quadratic variation in it is a multiple of $ab$.

The quartics $P,Q$ have no common zero on a general $C$. Here are details for this use of avoidance. For disjoint blocks the two derivatives are nonzero forms in disjoint sets of at most two variables each. They split into linear factors with no common factor. For the two swaps on the same pair take the two original coordinates to be $a+b,a-b$. The derivatives, up to scalar, are
$$
       a^4+10a^2 b^2+5b^4,\qquad b^4+10a^2 b^2+5a^4.
$$
They have no common linear factor, as subtraction would require $a^4=b^4$. Now use the hyperplane disjointness. In particular any two elements of the two-dimensional space in (1) **after division by $ab$** which have a common zero on $C$ are proportional.

### Testing the factors

The residue component invariant under both reflections uses the numerator projection odd under both. For a box monomial, divide that projection by $ab$. Up to nonzero constants the surviving quartics factor as follows.

* For a sign keep odd exponent only, and subtract one.
* For a single swap on two slots $x,y$ with exponents $i,j$, discard $i=j$. Put $e=|i-j|$ and keep
$$
                       (xy)^{\min(i,j)}(x^e-y^e)/(x-y) .
$$
* For the two opposite swaps on the same pair require $i+j$ even and $i\ne j$. Use the same formula with denominator $x^2-y^2$.
* Multiply by the original powers on untouched slots.

Distinct multisets of these linear factors give nonproportional quartics on a general $C$, by disjointness. Thus two distinct multisets with a common factor among the 41 volume monomials disprove the vanishing required by the normal test. Here are the counts from the replay, with coordinate phases removed.

| Type | Choices | Shared factor contradiction from the 41 | No protected component | Other |
|---|---:|---:|---:|---:|
| Two signs | 15 | 15 | 0 | 0 |
| Sign and swap | 60 | 59 | 0 | 1 |
| Disjoint swaps | 45 | 45 | 0 | 0 |
| Opposite swaps | 15 | 14 | 1 | 0 |

The invisible pair is the opposite swaps of $u,w$. Indeed the exponents have difference divisible by three, and an even difference in the box must be zero. For the last case take the $T$ sign and the $u,w$ swap. The divided projection of $u^3T^3$ is proportional to $T^2(u^2+uw+w^2)$. The space in (1) after division also contains $T^4$ from the $T^2$ derivative. These different quartics have the common factor $T$, giving the same contradiction. This completes the two-reflection argument.

## The remaining single reflection

For just one order-two reflection write $a$ for its moving coordinate and $z'$ for the five fixed ones. The four-dimensional span of the elliptic quartic has three independent fixed linear coordinates and $a$. Projection to the three fixed coordinates has no base point since the isolated vertex is off $X_0$. Thus the image is a conic, with the map of degree two. Indeed the image spans the plane, and the degree of the map is even and divides four. Write $l=(l_1,\ldots,l_5)$ for the five binary quadratics parametrizing it and $p$ for the binary quartic descending from $a^2$. Write $F_0=f(a^2,z')$.

For any volume numerator $A'$ take its odd part and divide by $a$, then substitute $a^2=p$, $z'=l$. This gives a binary decic. The test requires it to lie in the following **eight-dimensional** subspace of the eleven-dimensional decics,
$$
     \left\langle \partial_{z'_j} f(p,l)\mid 1\le j\le5\right\rangle
                        + f_{a^2}(p,l)\ H^0(\mathcal O_{\mathbb P^1}(2)).
                                                                        \tag{2}
$$
To see this, the span has two fixed linear equations. On it the curve is cut by the conic equation and $a^2-p$ with $p$ represented by a quadratic on the conic plane. Hence the odd normal variations in projective space have dimension $2+2\cdot3=8$. The ambient linear vector fields varying $z'_j$ by multiples of $a$ and $a$ by fixed linear forms on the span give eight such sections. They are independent. A relation would give a projective infinitesimal automorphism tangent to the embedded elliptic curve. Its action on the curve is zero since the polarized elliptic curve has finite automorphism group, and a matrix vanishing projectively along the curve is scalar on its span, since the curve is irreducible and spans it. This forces all eight coefficients to vanish. Their normal images are independent too since $H^0(N)$ is invariant. Differentiating $F_0$ gives (2).

In particular for a coordinate sign the space is $\langle l_j^5\rangle+p^2 H^0(\mathcal O(2))$. Modulo $p^2$ the restrictions of all the tested decics and the five fifth powers together must have rank at most five. The test on the general curve does not itself supply the Hilbert component or establish smoothness in codimension one.

## Verification

From the repository root with Python, NumPy, SymPy and PyYAML run
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_symmetry.py
~~~
The finite checks cover the monomial counts and common factors. The geometry is a proof for review. No successful elliptic family or certificate is claimed.
