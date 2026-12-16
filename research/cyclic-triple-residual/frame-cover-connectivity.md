# The full cubic frame cover is geometrically connected

Research checkpoint, 2026-11-30. This closes the component-stability
qualification in the framed current searches. It does not prove
rational exactness or solve the protected target.

## The remaining degree-three question

Let M be the geometrically integral weighted-line incidence threefold
proved in [the incidence-field audit](incidence-irreducibility.md), and
let E be its function field over Q(i). Use the normalized line chart

\[
Y_0=\xi+at,\quad X_0=K+bt,\quad X_1=1,\quad
Y_1=t,\quad Y_2=L+ct,\quad Z=z+dt+et^2+ft^3.
\]

The fixed-cubic frame construction is a degree-18 torsor over the open
where Z has distinct roots. Its group over algebraic constants is
`Gamma = mu3 x S3`. The determinant character gives its degree-six
quotient, already proved geometrically connected by the simple
discriminant divisor. Previously the remaining degree-three step was
not known connected.

The new ingredient is geometric irreducibility of the generic cubic
Z(t) over the incidence field. A finite-field irreducibility test alone
would not establish this over C: a constant cubic extension could give
the same test. Both the specialization and a rational smooth point of
the root incidence are needed below.

## Arithmetic irreducibility from a good local point

Modulo 13, the new exact incidence point in order
`(xi,a,b,c,d,e,f,K,X1,L,z)` is

\[
(6,1,9,1,4,9,5,3,1,11,3).
\]

The dependent seven-by-seven coefficient Jacobian has determinant two.
The cubic is

\[
Z(t)=3+4t+9t^2+5t^3.
\]

Its values at t=0,...,12 are
`3,8,9,10,2,2,1,3,12,6,2,4,3`. Thus it has no root in F13 and is
irreducible there. An independent polynomial factorization confirms
this. Its leading coefficient is five and its discriminant is nine,
both units.

Work over the localization of Z[i,1/7] at i=5 modulo 13 and at this
incidence point. The unit Jacobian makes this a regular, hence normal,
local ring. The generic component is the previously proved incidence
field: the local point is etale over the three endpoint parameters,
so it lifts to the unique dominant characteristic-zero component.

Divide Z by its unit leading coefficient. If this monic cubic factored
over E, the monic factor coefficients would be integral over the normal
local ring and therefore belong to it. Reduction would preserve their
positive degrees and factor the displayed irreducible cubic. This is
impossible. Hence Z is irreducible over E, with no assumption that a
putative factor has coefficients initially integral at 13.

## A smooth rational point removes the constant-field ambiguity

Consider the root incidence `Z(t)=0` over M. At the accepted Q(i)-line
seed,

\[
(\xi,a,b,c,d,e,f,K,X_1,L,z)=(i,0,0,i,0,0,0,0,1,0,0),
\]

take t=0. The additional equation is z=0. The eight-by-eight Jacobian
in `(xi,a,b,c,d,e,f,z)` has determinant

\[
-46305000i\ne0.
\]

This is an actual smooth Q(i)-rational point of the root incidence.
It lies on the closure of the finite cubic-root cover, despite f=0 at
the seed. Indeed, with z=0 and L,t fixed, the exact implicit derivative
is `df/dK=-1`. Thus f is not identically zero on its smooth local
component. On f nonzero the root projection is finite; that component
has dimension three and must dominate the incidence threefold.

The arithmetic irreducibility above identifies it with the closure of
the generic cubic-root cover. An integral variety over a characteristic-
zero field with a smooth rational point is geometrically irreducible:
Galois acts transitively on its geometric components, while a smooth
rational point lies on exactly one and fixes that component. Therefore
the cubic-root cover is geometrically integral, and Z remains
irreducible over C(M).

The previously checked simple discriminant divisor makes disc(Z) a
nonsquare in C(M). The generic cubic consequently has geometric Galois
group S3.

## Full frame monodromy

Let H be the stabilizer of one geometric component of the frame torsor,
viewed as a subgroup of Gamma. The connected degree-six determinant
quotient makes `det:H -> mu6` surjective. Thus H has order six or
eighteen. If its order were six, determinant would identify H with the
cyclic group mu6. Its root-permutation image would be abelian, contrary
to the geometric S3 monodromy just proved. Hence H=Gamma.

The full degree-18 frame cover is therefore geometrically connected
and irreducible on the relevant open. In particular every element of
Gamma preserves the selected incidence function field. The protected
diagonal symmetries preserve it as well: they preserve the original
geometrically integral incidence component and lift to its now-connected
frame cover.

## Consequence for averaging current coefficients

The [Hessian projection](frame-covariant-current.md) has the required
covariance, and its source has a specified character. Averaging any
polynomial coefficient field l for `U=Pi_h*l` over Gamma and the
commuting diagonal symmetries preserves a solved current equation,
preserves polynomial degree, and puts l into the searched character
space. This is now valid on the actual selected component; it is not
an assumption of stability under a group that might permute components.

The central mu3 action forces polynomial degrees congruent to one
modulo three. Consequently every polynomial l of degree at most nine
would yield a solution in the degrees 1,4,7 character space. The
[completed degree-seven rank test](frame-degree7-obstruction.md)
therefore excludes **every polynomial coefficient field of degree at
most nine in this projection presentation**, including non-equivariant
starting fields. It does not exclude every polynomial tangent vector
field of some intrinsic degree, nor rational coefficient fields.

For `U=Pi_h*l/D` with one of the three tested Plucker denominators,
D is a semi-invariant. The same averaging puts any numerator l of
degree at most three into the 375-dimensional determinant-twisted cubic
space. The already certified rank tests exclude those whole bounded
numerator families as well.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/frame_cover_connectivity.py --output /path/to/report.json
```

The [report](frame-cover-connectivity.json) records the deterministic
finite-field search, all incidence equations, the unit Jacobian,
irreducible cubic and discriminant, exact Q(i) smooth-point determinant,
and exact leading-coefficient derivative. All checks pass in less than
one second locally. The search inspected one batch of 8192 ordinary
line charts and found the displayed witness at position 4103; no claim
about the total number of solutions is made.

This uses the previous geometric-incidence and Kummer-degree proofs,
the accepted weighted-line seed of `rbajaj5`, and the cubic-frame and
elliptic interpretation credited to `benediamond`. The new irreducible
cubic witness, root-incidence audit, and component-stability argument
were developed with OpenAI Codex for `hodgepodgeconjecture`. No new Lean
theorem or protected target verification is claimed.
