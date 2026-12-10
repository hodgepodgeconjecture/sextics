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
In particular a support must contain the entire $X$ triple or the entire $Y$ triple. Of the 15 four-component supports, nine omit a coordinate on each side and hence fail this test. The scalar $t$ and the common numerator are unrestricted throughout these tests. The conclusion concerns the denominator correction field $V$; the certificate numerator has its own components and freedom.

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

The verifier forms integer equations, divides out row contents and selects rows independent modulo 103. This suffices for rational independence. It saturates these selected rows at 101 with tracked precision, then computes the graded pieces of the quotient by their reductions. The vanishing of a whole piece means that multiples of integral equations have full rank in that degree at 101. Their rank is full in characteristic zero as well. Both projective loci are empty. The [graded-piece computation](octic-cover-slices.md) is shared with the cover-image tests.

| Active components | Homogeneous parameters | Quotient dimensions in degrees 3, 4, 5 at 101 |
| --- | ---: | --- |
| $X_0,X_1,X_2$ | 18 | 31, 2, 0 |
| $Y_0,Y_1,Y_2$ | 23 | 713, 26, 0 |

These support tests specify $V$ itself up to Euler multiples. The [larger cover-image tests](octic-cover-slices.md) allow an additional independent kernel adjustment.

## Replay

Use Python 3 with NumPy and SymPy, a C++17 compiler named `c++`, and assertions enabled. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_component_support.py
```

The optional `--support` argument tests one support directly. For example, `--support 0125 --through 3` builds the full first-identity slice and computes its cubic quotient. A positive quotient dimension at a given degree is an intermediate result.
