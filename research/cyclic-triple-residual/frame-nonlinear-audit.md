# Nonlinear and rational current audits with the full diagonal character

Research continuation, 2026-11-30, by OpenAI Codex for
`hodgepodgeconjecture`. The exact target is unchanged. This extends
[the polynomial source reduction](frame-polynomial-reduction.md);
it does not solve the remaining equation or supply a Lean certificate.

The remaining equation is div_Omega(U)=R, with U=Pi*l and
Pi=P I-L J. With arbitrary rational l this loses no tangent currents,
since Pi U=P U for tangent U. Restricting l to polynomial or selected
rational expressions is an additional search condition.

## Using all eighteen diagonal symmetries

Normalize the projective diagonal action by fixing X1. Since the sextic
contains all six pure sixth powers, each remaining eigenvalue is a sixth
root of unity. Testing all 6^5 choices against the exact monomial support
gives eighteen symmetries, agreeing with the target record. This group G
is C6 x C3; it is different from the fixed-cubic framing group Gamma,
which is C3 x S3.

If the original diagonal multipliers are lambda_i, compensate by the
scalar line-coordinate change lambda_X2^(-1). The fixed cubic Z0 is then
unchanged. The five framed row multipliers are

\[
\mu_i=\lambda_i/\lambda_{X2},\quad
\delta=\prod_{i\in\{X1,Y1,X0,Y0,Y2\}}\mu_i,\quad
\chi=\lambda_{X0}^3\lambda_{Y0}^3.
\]

Q has character one, and the source coefficient vector has character chi.
The five ordinary-gradient columns of K have characters mu_i^(-1),
while the cubic-gradient column is invariant. The adjugate construction
therefore gives the exact characters

\[
P:\delta^{-1},\quad
L_i:\delta^{-1}\mu_i,\quad
\Pi_{ij}:\delta^{-1}\mu_i\mu_j^{-1},\quad
R:\delta^{-1}\chi.
\]

For U=Pi*l, a monomial in l_j can contribute precisely when its character
is mu_j chi. Thus this filter comes from the actual source and operator,
not a guessed symmetry of a candidate primitive. The program checks Q,
the source, and every gradient column directly against all eighteen
characters.

The filter applies on the selected component. The earlier Kummer-degree
argument implies that the framed cover has either one geometric component,
or three permuted by the framing group as the standard S3-set. Each
diagonal action above commutes with every framing action: it multiplies
rows, whereas framing changes the two columns. It therefore induces a
permutation of components centralizing S3. The centralizer of the standard
transitive S3 action on three points is trivial. Hence these diagonal
actions preserve the selected component, including in the disconnected
case. This also explains why it is not sufficient merely to assert that
the defining equations are symmetric without checking components.

## Complete polynomial coefficient search through degree six

The central order-three grading from the previous checkpoint permits only
coefficient degrees 1 modulo 3. Through degree six, these are degrees one
and four. The full diagonal filter leaves:

| Coefficient degree | Before the full filter | After the full filter |
|---|---:|---:|
| One | 100 | 16 |
| Four | 7,150 | 1,260 |
| Total | 7,250 | 1,276 |

All 1,276 columns were constructed, with all ten ambient entries and all
three tangent components available. At the verified prime-13 seed, the
incidence jet through total degree 18 has 1,330 coefficients in the three
free parameters. Its divergence matrix and augmented matrix have ranks
1,276 and 1,277. An explicit 1,277-by-1,277 augmented minor has determinant
4 modulo 13.

This proves a characteristic-zero exclusion, not only modular
inconsistency. The minor remains nonzero on the smooth characteristic-zero
Hensel lift, while the coefficient matrix has only 1,276 columns.
Consequently no constant coefficients, including ones with bad
13-adic denominators, can solve the system. Finite character projection
preserves coefficient degree and the component, so this excludes

\[
\boxed{\operatorname{div}_\Omega(\Pi l)=R
       \quad\text{with every }l_j\text{ polynomial of total degree }\le6.}
\]

This does not exclude all polynomial tangent fields of a given degree.
In particular, a polynomial U can require a rational l=U/P in this
presentation. Nor does the result exclude degree-seven or higher
coefficients, rational coefficients, or another correspondence.

The completed run took about 25 seconds locally. The finite matrix is
reproducible from the script; the report retains its byte hash and the
nonzero-minor row indices, rather than a multi-megabyte duplicate matrix.

## A separate rational family motivated by the normal projector

Pi/P is a rational tangent projection, so P is a natural denominator to
test. For l_j=n/P^d, the numerator must have character
mu_j chi delta^(-d). We tested the following spaces simultaneously:

| Denominator | Numerator space before character filtering | Retained coefficients |
|---|---|---:|
| 1 | All linear polynomials | 16 |
| P | All homogeneous quadratics | 96 |
| P^2 | All constants and homogeneous cubics | 392 |
| P^3 | All linear polynomials | 28 |
| P | Source-gradient quintics described below | 24 |
| Total | Sum of these specified spaces | 556 |

The last family uses the six binary-quintic coefficients of each of
21 X0^2 Y0^3 and 21 X0^3 Y0^2. Character matching places the first six
in either coefficient of the Y2 row and the second six in either
coefficient of the X1 row. These are derivatives of the actual source,
not arbitrary degree-five monomials.

Put d_j=div_Omega(Pi e_j) and D_j P=(Pi e_j)(P). Clearing the maximum
denominator gives the column formula

\[
P^4\operatorname{div}_\Omega\!\left(\Pi e_j\,{n\over P^d}\right)
 =P^{4-d}\left(nd_j+\sum_i\partial_i n\,\Pi_{ij}\right)
   -dP^{3-d}nD_jP.
\]

The source column is R P^4. Since P=7 at the seed modulo 13, this
clearing is valid on the checked chart. The total-degree-14 jet has
680 coefficients. The coefficient and augmented ranks are 556 and 557;
the saved augmented minor has determinant 12 modulo 13. This gives
the same characteristic-zero exclusion for this 556-dimensional span.

It does not exclude all numerators with denominators dividing P^3.
The stated numerator spaces are essential to the conclusion. The run
took about nine seconds and used no paid compute.

## Verification and reproduction

The reusable [jet interface](frame_current_jets.py) checks all incidence
equations, J L=P I, tangent projection, intrinsic divergences in the
three free coordinates, and the actual source-minus-current identity.
The new polynomial calculation reproduces the earlier 110-column
degree-seven matrix prefix exactly. Derivative checks run through degree
17 in the polynomial experiment and degree 13 in the rational experiment.
For representative columns of every rational family, the cleared formula
was also checked against direct intrinsic differentiation of n/P^d.

Independent reloading of the saved matrices confirmed their hashes and
the two nonzero augmented minors using FLINT. The nonzero determinants
4 and 12 are recorded in the reports. These are exact finite-field
calculations paired with the rank-lifting argument above, not numerical
least-squares fits or a single Cartier-obstruction inference.

With SymPy, PyYAML, NumPy, and python-flint 0.9.0, from the repository root:

```sh
python3 research/cyclic-triple-residual/frame_diagonal_quartic_search.py --degree 18 --matrix-output /tmp/frame-quartic-matrix.npz
python3 research/cyclic-triple-residual/frame_rational_current_search.py --degree 14 --matrix-output /tmp/frame-rational-matrix.npz
```

Reports: [polynomial audit](frame-diagonal-quartic.json) and
[rational audit](frame-rational-current.json). The optional compressed
matrices are reproducible intermediate data, not solution witnesses.

## Decision after these tests

The full-current equation has now survived more than the earlier scalar
restriction. Nevertheless none of these finite families exhausts rational
currents, and their exclusions are not evidence that the target is false.
We should not expand degrees indefinitely without a construction principle
or a theorem controlling the required poles.

The next investigation is geometric: check alternative finite covers and
their representation-theoretic action on this particular source, or find
a principled de Rham reduction of R Omega. Merely finding another Fano
quotient is insufficient; its invariant subspace must meet the target
character. Likewise an order-six automorphism does not by itself meet the
specific eigenvalue and exchange hypotheses of the cyclic-six theorem.

Upstream main was rechecked in this session and remains
`d22d25556ed2de562945e3fb78d1b1cec489f367`, the upstream research base.
No new upstream theorem or accepted target proof was obtained from that
check. The nine universal Lean lemmas remain historical checked ingredients;
no new target theorem or protected target verification is asserted here.

The work uses the fixed source, incidence construction, and earlier
mathematics credited in [README.md](README.md#fixed-inputs-and-prior-work).
The character filter, component-stability specialization, current-family
audits, and scripts were prepared by OpenAI Codex. All additions are
research records on the contributor's branch; existing files are unchanged.
