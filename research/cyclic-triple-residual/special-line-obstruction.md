# A nonzero normal pairing on obstructed lines

Research checkpoint, 2026-11-30. This calculation tests a new, target-sensitive
curve construction. It finds a nonzero infinitesimal pairing, but proves
that the relevant lines lie on no surface component of the line scheme.
It therefore supplies no supporting correspondence or target certificate.

## The candidate and its normal bundle

Keep the protected sextic and numerator unchanged, and write k=5/7.
Choose constants

\[
c^6=-1,\qquad e^6=-9/7.
\]

The line

\[
L:[S:T]\longmapsto[S:cT:-S:T:0:eS]
\]

lies on X: the T6 terms cancel, and the coefficient of S6 is
`2+e^6-k=0`. This is a selected line, not an entire ambient section.
The cubic deck transformation permutes such lines, so its fiberwise
invariance does not immediately kill their possible correspondence.

The four components of the normal map
`O_L(1)^4 -> O_L(6)`, in the normal coordinates X1,X2,Y1,Y2, are

\[
6c^5T^5,\quad -\frac{27}{7}S^5,\quad
k e^2S^4T-k eS^5,\quad 6e^5S^5.
\]

An invertible constant change of the four coordinates turns this row
into `(T5,S5,S4*T,0)`. Its kernel has the homogeneous generators

\[
k_1=(0,0,0,1),\qquad
k_0=(0,-T,S,0),\qquad
k_{-3}=(S^4,0,-T^4,0).
\]

The cross product of the first three components of the last two columns
is `(T5,S5,S4*T)`, with no common projective zero. Consequently

\[
N_{L/X}\simeq\mathcal O(1)\oplus\mathcal O\oplus\mathcal O(-3),
\qquad h^0(N)=3,\quad h^1(N)=2.
\]

Thus the line has three tangent directions, although the expected
dimension is one.

## The protected source really has a nonzero pairing

The restricted source is `A|L=S3*T3`. The image of the normal map on
global sections is spanned by

\[
S^6,\quad S^5T,\quad S^4T^2,\quad ST^5,\quad T^6.
\]

Therefore its connecting class is nonzero. More explicitly, the local
lifts through the normalized row on the T and S charts differ by

\[
\left(\frac{S^3}{T^2},-\frac{T^3}{S^2},0,0\right)
=\frac{T^2}{S^2}k_0+\frac1{ST^2}k_{-3}.
\]

The first summand has zero class in H1(O). The second is a nonzero
class of H1(O(-3)). Wedging with the global sections `T*k1` and `k0`
gives, up to a nonzero constant and sign, the cocycle `1/(S*T)` of
H1(O(-2)); its Serre trace is nonzero.

This is exactly the target-sensitive normal pairing described in
[Chapter 3, two-forms on curve families](../../docs/03-geometric-support.md#two-forms-on-curve-families).
It is a statement about sections of the normal bundle. Applying the
support criterion additionally requires those sections to arise in an
actual two-dimensional family. The next calculation checks that issue.

## A complete local chart, not a restricted line ansatz

The projection of L to the X0,Y0 plane is an isomorphism. A full
Grassmannian chart of nearby lines can therefore be written

\[
\begin{aligned}
X_0&=S,&Y_0&=T,\\
X_1&=pS+(c+q)T,& X_2&=(-1+r)S+sT,\\
Y_1&=uS+vT,&Y_2&=(e+m)S+nT.
\end{aligned}
\]

There are eight variables and the seven coefficients of F|L are the
complete line-incidence equations. No nearby line is omitted by this
chart. We take the transverse slice m=0, retaining seven variables and
all seven equations.

The coefficients of `S6,S5*T,S4*T2,S*T5,T6` have an invertible Jacobian
in `(p,q,r,s,v)`. Solve these five equations formally, leaving u,n free.
The coefficients of `S3*T3,S2*T4` give two remaining formal equations
g3,g4 in u,n. The computation retains all terms through total degree five.

Two good reductions cover the two irreducible types of c:

| Prime | c | e | Minimal relation for c | Five-by-five minor |
| ---: | ---: | ---: | --- | ---: |
| 29 | 12 | 4 | c2+1=0 | 13 |
| 277 | 35 | 16 | c4-c2+1=0 | 17 |

Both satisfy the exact line's defining equations modulo the prime. In
both reductions the successive local Hilbert function values are

\[
1,2,2,1,1,0,
\]

and the quotient lengths through degree d=0,...,5 are

\[
1,3,5,6,7,7.
\]

The result is stronger than failure to find a formal motion. Each packet
contains six explicit polynomial combinations of g3,g4 which give all
six monomials of degree five modulo `(u,n)^6`. Thus, in the exact complete
local quotient B,

\[
\mathfrak m_B^5=\mathfrak m_B^6.
\]

Nakayama's lemma gives `m_B^5=0`. The transverse slice is isolated and
has length seven in each displayed finite-field reduction. A second
script replays the five solved equations by full polynomial substitution
in the protected F, then verifies all six nilpotence identities without
using the discovery script's jet multiplication or matrix solver.

## Why this rules out a surface in characteristic zero

This conclusion uses algebraic geometry, not the invalid inference that
modular inconsistency alone proves rational inconsistency.

For each irreducible factor f(c) of c6+1, use the integral base

\[
R=\mathbb Z[1/(2\cdot3\cdot5\cdot7),c,e]/(f(c),7e^6+9).
\]

Its generic algebra is a field: after adjoining c, the reciprocal
polynomial `9*t^6+7` is Eisenstein at a prime above 7. The cyclotomic
fields involved are unramified there. The two displayed finite-field
points are primes of R. The exact line is a section of the sliced
incidence scheme over R.

An isolated point in a finite-type fiber is a quasi-finite point, and
the quasi-finite locus is open. Apply this to the sliced incidence
scheme over R at the displayed prime. The open neighborhood also
contains the generic point of the line section, proving that the
characteristic-zero transverse slice is zero-dimensional. The relevant
standard results are [Stacks, Tag 01TH](https://stacks.math.columbia.edu/tag/01TH)
and [Tag 01TI](https://stacks.math.columbia.edu/tag/01TI).

Since m is a single function, the full line scheme has local dimension
at most one. It has dimension at least one because it contains the
explicit family

\[
[S:cT:dS:T:0:bS],\qquad 1+d^6+b^6+k d^3=0,
\]

whose gradient in b is nonzero at d=-1,b=e. Its local dimension is
therefore exactly one. Extending the coefficient field to C preserves
this dimension. Conjugating the constants and using the original cubic
deck symmetry gives the same conclusion for all 108 lines with
`c6=-1, d3=-1, e6=-9/7` in this presentation.

The number seven above is the length of the two *special-fiber* slices;
we have not asserted that the characteristic-zero slice has that same
length. Only isolation and local dimension are transferred by openness.

## Consequence for the research

There is no surface component of the line scheme through these lines.
The displayed nonzero normal pairing is therefore not supplied with
two independent actual curve-family directions. It cannot be used as
a support proof. This is a precise instance of the caution in
[Chapter 3's normal-pairing tests](../../docs/03-geometric-support.md#vanishing-tests-for-the-normal-pairing).

This excludes this candidate and its indicated conjugates, not all
lines, higher-degree curves, correspondences, or rational currents on X.
The exact partial-current remainder in
[the preceding reduction](discriminant-free-current.md) remains
unintegrated. A successful curve construction needs an actual surface
with nonzero pairing; a larger tangent space is insufficient.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/special_line_obstruction.py --output /tmp/special-29.json
python research/cyclic-triple-residual/special_line_obstruction.py --prime 277 --c 35 --e 16 --output /tmp/special-277.json
python research/cyclic-triple-residual/special_line_replay.py /tmp/special-29.json /tmp/special-277.json
```

Dependencies are SymPy, PyYAML, and python-flint. The saved results and
independent replay report accompany this note. No EC2 computation was
used. The protected inputs and existing repository files are unchanged.

The normal-pairing interpretation uses the project's exposition of
Kuznetsov--Markushevich's formula, credited in Chapter 3. The dimension
argument uses Nakayama's lemma, the principal ideal dimension bound,
and the quasi-finite-locus results of the Stacks Project. The explicit
lines, calculations, and replay were developed with OpenAI Codex
assistance for `hodgepodgeconjecture`. These are exact algebraic checks
and a mathematical argument, not a Lean proof of HasCertificate.
