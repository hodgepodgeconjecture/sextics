# One dyadic residue for a common numerator on the five-component section

Consider the protected source $A=X_0^3Y_0^3$ and fully invariant degree-eight denominators admitting a field on support `12345`. On the [finite section](octic-five-component-section.md) $q_1=q_3=0$, **the entire residue class $[0:0:1]$ has empty common-numerator fiber**. This holds over every finite extension of $\mathbb Q_2$, with arbitrary numerator poles. The [two-point bound](octic-two-residue-points.md) therefore leaves only $P=[1:0:0]$ for a certificate on this section. The restricted denominator equations alone may still have points above the excluded residue.

At $P$, normalize the center to $(1,b,c)$ and put $m=\min(v(b),v(c))$, $h=\min_j v(z_j)$, with $v(2)=1$. Every candidate satisfies
$$
0<m<h<1/2.
$$
In the [original normal numbering](octic-two-residue-points.md) its first normal vector is a nonzero multiple of $e_{11}+e_{30}$. In particular the scalar $t=z_0$ has valuation strictly above $h$. The inequalities require absolute ramification index at least five in any field containing the normalized denominator coordinates.

There must also be a pole in the 129 reduced Koszul coefficients of the ordinary numerator in this normalization. When $v(c)=m$, its leading projective direction is **unique**, supported with equal coefficients at indices $97,110,115,124$ (zero-based, in the order returned by `independent_columns()`). When $v(c)>m$, the first test leaves a three-dimensional vector space of possible pole coefficients. Neither case gives a characteristic-zero denominator. Isolated candidates off this finite section and other supports remain open.

## How the denominator and numerator are tested together

Use the established dyadic coordinates, deleting the columns for $l_1$ and $z_1$, which vanish on the chosen support and section. Write the first three coordinates as $(a,b,c)=(l_0,l_2,l_3)$. The 31 other coordinates are normals. Choose a primitive representative at either endpoint and set its unit center coordinate to one. The 63 specialized quadrics and the shared-numerator cubic are homogeneous after reinserting $q_2-q_5$. Their 2,142 variable times quadric products and the cubic give 2,143 cubic rows.

For the original shared-numerator identity reduce modulo $7F$ using its unit leading coefficient in $X_2$ and remove the 33 universal Euler directions. This gives a matrix equation $L(x)k+Q(x)s=0$, linear in the 129 reduced coefficients $k$ and the homogenizing scalar $s$. Every actual numerator gives $s=1$ before projective normalization. After any invertible local change of numerator coordinates one can normalize $(k,s)$ to be integral with a nonzero residue. A rank-130 leading matrix rules this out even for poles. A kernel with $s=0$ forces a pole in the original reduced coefficients when those coordinates are unchanged.

To test a normal scale $r$, give a degree-$d$ normal monomial with coefficient of dyadic order $j$ weight $j+dr$. The [row reduction](octic_five_component_initials.py) adds integral powers of two times earlier rows and keeps their least-weight coefficients. It cancels on the full coefficient array before setting the center or normal residues. All terms used are strictly below the precision bound. Thus every leading equation is necessary even when the center and the numerator vary in the local field. At a critical scale $r=A/B$, one may adjoin a $B$th root of two and use its $A$th power for scaling. Over open intervals the term order and ties are constant, so the same row additions and initial forms apply throughout. For degrees at most three, the interior breakpoints up to scale one are $1/3,1/2,2/3$. For the unmodified ordinary numerator rows the normal degree is at most two. On either side of $1/2$, up to one, each such leading row has a single normal degree.

## Eliminating the second endpoint

Write $Q_0=[0:0:1]$. Below and at the square-root scale, start with the two previously proved endpoint cones, allowing arbitrary moving centers. The following directions use the original normal numbering.

| Normal order at $Q_0$ | Exact test |
| --- | --- |
| $0<h<1/2$ | On the old plane $x e_0+y e_{27}$ the denominator equations force $x^2=0$. Scale the nonzero leading direction to $e_{27}$. The original numerator rows have rank 130. |
| $h=1/2$ | The same plane gives $x^2=0$. As polynomials in the remaining coefficient $y$, the ordinary rows and their $y$-multiples span $y$ times every numerator coordinate. Thus $y=0$, contradicting the definition of $h$. |
| $1/2<h<1$ | Start with all 31 normal residues free. After eliminating affine linear equations, the denominator ideal contains the squares of every direction outside $\langle e_{23},e_{27}\rangle$. On each of the two affine charts of this projective line, the ordinary polynomial rows span all 130 constant coordinate vectors. This excludes every slope over the algebraic closure. |
| $h\ge1$ or all normals zero | Scale every normal by two and allow every resulting residue, including zero. The denominator equations at $Q_0$ generate the unit ideal. |

## The surviving endpoint

At $P$, below $1/2$, the old cone is $x e_0+y(e_{11}+e_{30})$. The cubic rows force $x^2=0$. At scale $1/2$ the cone has the additional shift $e_{23}$. Now $x^2=y^2=0$, so the only remaining half-scale vector is $e_{23}$. To test it, choose a binary basis of the seven-dimensional kernel of $L(P)$, complete it by standard unit columns, and multiply the complementary columns by $\sqrt2$. This change is invertible over the local field. The resulting ordinary initial rows at the shifted point span all 130 coordinates. It follows that $h<1/2$.

If both center displacements had valuation at least $h$, one could scale them by the same element as the normals. Allow both center residues to vary. On the small-order normal line the resulting denominator ideal contains $y^3$, although $y$ must be nonzero. This proves $m<h$.

At the surviving normal vector the original ordinary matrix has a five-dimensional kernel, entirely in $s=0$. To impose the earlier center motion of order $m$, return to the unweighted integral ordinary rows and cancel their entire constant matrix $[L(P),Q(P)]$ modulo two. Its constant coefficients then have valuation at least one. After division by a scale of valuation $m$, the terms from normals, quadratic center displacements and the even constant coefficients all disappear. The remaining equations on the five-dimensional pole space are a linear matrix pencil in the leading displacements of $b,c$. The term containing the derivative of $Q$ disappears because the leading $s$ is zero. On $c\ne0$ the pencil kills the stated constant vector. After splitting it off, polynomial row membership on the whole $b/c$ chart gives rank four everywhere. On $c=0$, $b\ne0$, the kernel has dimension three.

## Replay and next test

From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_five_component_section.py" --output five-component-section.json
python "$d/octic_five_component_endpoints.py" five-component-section.json
```

The [verifier](octic_five_component_endpoints.py) checks the weighted rank and ideal memberships over the algebraic closure of the residue field. A direct affine elimination over the binary field separately reached degree five without producing an eliminant or an emptiness certificate.

The next target is the unique pole direction $p$ on $v(c)=m$. The replay also checks that $L(1,b,c,0)p=0$ identically on the binary center plane. For $n=e_{11}+e_{30}$ it solves $L(P)u=L(n)p$ over the binary field. Thus on the restricted binary graph $(1,b,c,yn)$ the pure pole $p+yu$ cancels the first normal term, with remaining terms divisible by $by$, $cy$ or $y^2$. This gives a starting vector for the mixed equations at order $m+h$. Keep the intervening numerator and normal corrections free, including displacements in other normal directions. A calculation that freezes those corrections cannot exclude this branch. The $v(c)>m$ branch still requires its three-dimensional pole space. A candidate on either branch must satisfy both original ordinary identities exactly.
