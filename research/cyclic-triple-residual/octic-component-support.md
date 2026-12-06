# Component support of invariant octic denominators over the complex numbers

For the [protected target](../../data/cyclic-triple-residual/instance.rec), write a fully diagonal-invariant octic denominator class as
$$
 D=t D_*+V(F)\pmod F,\qquad V=\sum_{i=0}^5 V_i\partial_{Z_i}.
$$
The $V_i$ are arbitrary weight-compatible cubics. The first ordinary identity gives this parametrization, including the distinguished lift and all numerator syzygies. The Euler relation permits changing $V$ by a common quadratic times $E=\sum_i Z_i\partial_{Z_i}$. [First-identity derivation](first-octic-direction.md)

**Every such certificate over $\mathbb C$ requires at least four active components of $V$, in every representative.** It also requires
$$
 Z_jV_i-Z_iV_j\ne 0
 \quad (Z_i\in\{X_0,X_1,X_2\},\quad Z_j\in\{Y_0,Y_1,Y_2\}).
$$
In particular a support must contain the entire $X$ triple or the entire $Y$ triple. Of the 15 four-component supports, nine omit a coordinate on each side and hence fail this test. An independent calculation below also excludes $X_0,X_1,X_2,Y_2$. The [local length calculation](octic-local-length.md) also excludes $X_0,X_1,X_2,Y_0$. The [larger graded tests](octic-graded-support.md) exclude $0124$, $2345$ and $0345$ as well. Only $1345$ remains among the 15 four-component supports. The scalar $t$ and the common numerator are unrestricted throughout these tests. The conclusion concerns the denominator correction field $V$; the certificate numerator has its own components and freedom.

## A common quadratic in the dyadic reduction

Use the [integral model and its geometric special fiber](octic-dyadic-fibers.md). Write $T$ for the matrix from its final coordinates to the original Euler-reduced coordinates $(t,V)$. Normalize a projective solution in the final coordinates over a valuation ring above two. Its residue is supported on the first four coordinates. The corresponding four columns of $T$ remain independent modulo two, so its image gives a nonzero projective reduction in the original coordinates as well.

These four columns in the original gauge are precisely the fields
$$
 Q E_X,\qquad E_X=\sum_{i=0}^2 X_i\partial_{X_i},
 \qquad Q\in\{Y_1^2,Y_0Y_1,Y_0^2,X_1^2\},
$$
with $t=0$. The verifier checks the change of basis against the actual cubic monomial labels and replays the geometric special-fiber calculation. At a projective residue the resulting linear combination $Q$ is nonzero, even after extending the residue field.

For a cross pair $(i,j)$ the polynomial $Z_jV_i-Z_iV_j$ is unchanged by adding any multiple of $E$. At every such residue it equals $Z_iZ_j Q$, which is nonzero in the polynomial ring. The condition that all its coefficients vanish is a closed projective condition defined over the rationals. If it held at a complex point of the necessary equations, it would hold at an algebraic point, and projectivity would give a point of the closed condition after specialization at two. This contradicts the calculation for that pair. The argument applies to all ramification indices.

## The two unmixed triples

The cross-pair test leaves only supports $012$ and $345$ among the triples, in the order $X_0,X_1,X_2,Y_0,Y_1,Y_2$. For each use all its cubics before fixing an Euler gauge and include $t$. No Euler multiple can have support confined to either triple. Starting from $N(F)=AD$, retain the full numerator freedom and impose $D\operatorname{div}N-N(D)=FC$. Eliminate the coefficients of $C$ and the products of the remaining numerator coefficients with the denominator parameters as independent nuisance variables. Every genuine shared numerator satisfies the resulting necessary homogeneous quadrics.

The verifier forms integer equations, divides out row contents and selects rows independent modulo 103. This suffices for rational independence. It saturates these selected rows at 101 with tracked precision, then computes the graded pieces of the quotient by their reductions. The vanishing of a whole piece means that multiples of integral equations have full rank in that degree at 101. Their rank is full in characteristic zero as well. Both projective loci are empty. The same computation excludes the four-component support $0125$. The [graded-piece computation](octic-cover-slices.md) is shared with the cover-image tests.

| Active components | Homogeneous parameters | Quotient dimensions in degrees 3, 4, 5 at 101 |
| --- | ---: | --- |
| $X_0,X_1,X_2$ | 18 | 31, 2, 0 |
| $Y_0,Y_1,Y_2$ | 23 | 713, 26, 0 |
| $X_0,X_1,X_2,Y_2$ | 24 | 872, 34, 0 |

These support tests specify $V$ itself up to Euler multiples. The [larger cover-image tests](octic-cover-slices.md) allow an additional independent kernel adjustment.

## An isolated residue and ramification on the next support

Consider $0123=(X_0,X_1,X_2,Y_0)$. Its 26 parameters give 68 independent necessary quadrics. Choose four integral parameter vectors mapping modulo two to the four global special directions, complete their basis with twice the complementary coordinate vectors, and call the resulting matrix $W$. The change is invertible over the rationals. Saturate the row span of the quadrics in these coordinates at two. Over the algebraic closure of the residue field the quadratic special fiber is contained in a projective line. The verifier checks that its two basis vectors map injectively to the global directions $Y_0^2 E_X$ and $X_1^2 E_X$, in that order.

A [quartic witness](octic-0123-divided-quartic.json) selects 8,635 of the 23,868 products of a quadratic equation with a degree-two monomial in these 26 variables. The verifier reconstructs the sum coefficient by coefficient. Every coefficient is even, and after dividing by two its restriction to the binary line is $a^4$ in parameters $[a:b]$. The resulting quartic is a valid equation in characteristic zero. Its integral reduction forces $a=0$. Thus the only possible residue is $Q=X_1^2$; in the $W$ coordinates it is $p=e_3$ (indices start at zero). Projectivity and upper semicontinuity of fiber dimension show that the necessary denominator locus on this support is finite over the complex numbers, possibly empty.

Normalize coordinate 3 to one. Let $f$ be the quadrics in the new model, $J=f'(p)$ in the other 25 coordinates, and $L$ a matrix of left-kernel rows modulo two. Suppose first that a putative lift $x$ has $x-p$ divisible by two in the valuation ring. Write $x=p+2v$. Modulo two the first digit obeys $Jv=-f(p)/2$. Choose the particular solution $v_0$ and free columns $K$ by unit pivots over the field of two elements. The rank is 17, leaving eight free coordinates. Over a ramified valuation ring the same unit minor implies $v=v_0+Kz+2w$ with $z,w$ integral: choose $z$ to match the free coordinates and solve for the pivot coordinates modulo the ideal $(2)$. Substituting into $f$ and projecting by $L$ removes $w$ to the next order. The resulting 25 independent homogeneous quadrics on the affine chart $(1,z)$ have empty geometric zero set. This excludes all such $x$, including every unramified lift.

At absolute ramification index two, normalize the uniformizer $\pi$ so that $2/\pi^2$ has residue one. Adjoin the divided quartic to $f$ and write $J,H_2,H_3$ for the linear, quadratic and cubic terms of its Taylor expansion at $p$, with the anchor fixed. Put $c=f(p)/2$. A nonzero first correction must belong to $\ker\bar J$. The next equation, projected off $J$, is $L(c+H_2(u))=0$ modulo the uniformizer. The only possible nonzero leading vectors are $u=sd$ with $s\ne0$ and $d=e_2$ or $e_4+e_{14}$ in the $W$ coordinates. A zero first correction would have $x-p$ divisible by two and was excluded above.

For each direction choose integral representatives $v_0,v_2$ solving $Jv_0=c$ and $Jv_2=H_2(d)$ modulo two. The second digit has the form $v_0+s^2v_2+Kz$ in residue, where $K$ now spans the kernel for the augmented system. Let $B_d$ be the polarization of $H_2$ against $d$. At order $\pi^3$, project off $J$ and divide by the nonzero scalar $s$. Corrections to the unit $2/\pi^2$ multiply $c$ and disappear because $Lc=0$ in residue. After projecting away the free columns $LB_dK$, the two terms
$$
 L(Jd/2+B_d v_0),\qquad L(B_d v_2+H_3(d))
$$
act on $(1,s^2)$. Their reduced row space is generated by $(1,0)$ for each direction. This contradiction excludes every lift at index two, including arbitrary finite residue extensions. The [local length calculation](octic-local-length.md) extends this exclusion to every ramification index.

## Replay

Use Python 3 with NumPy and SymPy, a C++17 compiler named `c++`, and assertions enabled. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_component_support.py
```

The optional `--support` argument tests one support directly. For example, `--support 0123 --through 3` builds the first-identity slice and computes its 1,508-dimensional cubic quotient at 101. Use `--dyadic-point` for just the isolated residue and its lifting tests. A positive quotient dimension at a given degree is an intermediate result.
