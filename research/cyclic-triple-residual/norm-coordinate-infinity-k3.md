# A new K3 boundary at infinity, excluded by the target symmetry

Research checkpoint, 2026-12-01. The remaining attachment in
[the infinity chart](norm-coordinate-infinity-fermat.md) contains a
new family of elliptic K3 surfaces. It is not another pg=0 family.
Nevertheless its entire protected-character H2,0 block is zero:
an order-three stabilizer fixes each surface pointwise and acts
nontrivially on the protected source. This is a useful application of
the character version of [the weight-four criterion](norm-weight-four-residue-gate.md).

The surrounding threefold at the new parameter ends and singular
elliptic fibers has not been resolved here. The global boundary
classification and HasCertificate target remain open.

## Exact normal chart and its conic

Use X=S,y=T and, with r6=-1,

\[
\begin{aligned}
x&=p\epsilon^7HS+(r+\epsilon^6Q)T,\\
a&=p\epsilon^4BS+p\epsilon^6AT,\\
b&=p\epsilon^2S-\epsilon T,\\
u&=WS^2+p^3\epsilon^8MST+p\epsilon^4NT^2.
\end{aligned}
\]

The exact overlap with the preceding chart is
L=p*epsilon2, t=1/(p2*epsilon3), with its A and M replaced by
A/(p2*epsilon3) and M/(p2*epsilon3); B,H,Q,N are unchanged.
There is no square-root parameter in this chart. The calculation is
localized at p != 0: one divided equation contains a higher-order
term with denominator p, so it must not be extended to p=0 by assertion.

The root equation solves for W and gives W3=1 at epsilon=0. Divide
the other six coefficients by epsilon^(8,4,6,8,7,6) times
p^(3,1,1,1,1,0). Their initial solution is

\[
B=\frac{3W^2N}{kr},\quad A=-\frac{3W^2N}{kr^2},\quad
M=N/r,\quad H=r^{-5},\quad Q=-\frac1{6r^5},
\]

with rational conic

\[
WpN^2+\frac{W^2N}{r^2}-5p=0,
\qquad p=-\frac{W^2N}{r^2(WN^2-5)}.
\]

The normal determinant in (A,B,H,Q,M,N) and its curve differential are

\[
J=-\frac{8100}{49}W^3r^{10}(2Npr^2+W),\qquad
\frac{dp}{J}=\frac{49}{8100W^2r^{12}}\frac{dN}{WN^2-5}.
\]

At a zero of J with p finite and nonzero, use N as the curve parameter
and solve for p: the coefficient WN2-5 is then nonzero. The displayed
dp/J formula removes the projection ramification.

The ambient volume is -epsilon37*p7, giving canonical coefficient
-1/(3W2*epsilon2) before J. The weighted exchange blowup
S=epsilon2*R,z=epsilon2*Z has discrepancy -2. Its exceptional cubic is

\[
Z^3-3WR^2Z+kR^3
 +3pN(W^2R-Z)-\frac{3pW^2N}{r}=0.
\]

## The elliptic pencil and its K3 base change

Set R'=rR,Z'=rWZ and lambda=3r2*W2*pN. Using W3=1, the actual
cubic becomes

\[
Z'^3-3R'^2Z'+kR'^3+\lambda(R'-Z'-1)=0.
\tag{1}
\]

On the conic, after the constant change tau=sqrt(W)*N,

\[
\lambda=\frac{3\tau^2}{5-\tau^2}.
\tag{2}
\]

Thus this is an actual quadratic base change of a cubic pencil, not
an inferred quadratic twist. Each cubic has the constant complex
point [R':Z':q]=[1:alpha:0], where alpha3-3alpha+5/7=0. Choosing that
point as origin identifies the generic curve with its Jacobian.

Projection from that point and the binary-quartic invariants give

\[
I=\frac{1296}{7}\lambda^2,\qquad
J=-\frac{34992}{49}\lambda^2(4\lambda+57),
\]

\[
4I^3-J^2=
\frac{2584929024}{2401}\lambda^4
 (16\lambda^2-216\lambda-1539).
\]

The quadratic factor has discriminant 145152 and is coprime to I.
The pencil has a type IV fiber at zero, two I1 fibers at its roots,
and an I0* fiber at infinity. Indeed the finite zero valuations are
(2,2,4), while the minimal infinity valuations are (2,3,6).
Its Euler number is 4+2+6=12.

The degree-two map (2) ramifies at lambda=0 and lambda=-3, and -3
is a smooth value. At zero the doubled valuations are (4,4,8), already
minimal, giving IV*. The two poles tau=+-sqrt(5) are unramified,
each giving I0*. The two I1 fibers have four distinct preimages.
The minimal surface therefore has

\[
IV^*+2I_0^*+4I_1,\qquad e=8+12+4=24,\quad\chi=2,\quad p_g=1.
\]

An elliptic surface with section over P1 with chi=2 has trivial
canonical bundle and h1(O)=0; its smooth minimal model is a K3
surface. This proves the abstract surface statement. It does not
prove that the surrounding threefold is already smooth at those fibers.

## Why the protected character is absent

Let zeta be a primitive sixth root of unity. The diagonal element

\[
\gamma=(2,4,2,4,4,0)
\]

in the original variable order (X,x,w,y,a,b) preserves every monomial
of the exact sextic. The protected A*Omega character has exponent

\[
3g_X+3g_y+\sum g_i=34\equiv4\pmod6.
\]

In the chart above gamma sends epsilon to zeta2*epsilon and fixes
p,W,r,A,B,H,Q,M,N. After using y=T as the affine fiber coordinate,
both S/T and z/T have exponent 4. Dividing them by epsilon2 therefore
makes R,Z invariant. Hence gamma fixes the entire exceptional surface
pointwise, for every r and W, and acts trivially on its cohomology.
The same is true on a smooth projective model of its function field.

The protected character evaluates to zeta4 on gamma, which is not one.
It follows that none of these K3 surfaces has any H2,0 in that character.
This argument needs no residue-rank computation on the new surfaces
and does not assume that a general positive-pg boundary is irrelevant.
Their absence is specific to the protected symmetry.

The earlier 72 forms are regular at the generic points of these new
surfaces. For comparison, the honest degree-fourteen numerator
p_(X,b)^3*p_(X,y)^11 has order epsilon3 and a nonzero generic residue
proportional to dN/(WN2-5) times the elliptic differential. It belongs
to a different character. Compact extension of that residue is not
needed for the pointwise-stabilizer exclusion.

## Reproduction, remaining work, and credit

Run `python research/cyclic-triple-residual/norm_coordinate_infinity_k3.py`
after the preceding infinity/Fermat source. The
[report](norm-coordinate-infinity-k3.json) and
[independent replay](norm-coordinate-infinity-k3-replay.json) record
the original-polynomial checks, exact overlap, conic, cubic scaling,
invariants, base-change branches, all stabilizer weights, and generic
form orders. No floating-point or modular-rank inference is used.

The conic points N=0, WN2=5, N=infinity and the ambient singular-fiber
attachments still need appropriate threefold charts. The generic
Fermat D4 result does not substitute for their special-point checks.
The independent old boundary gaps and global completeness remain.
The target-relevant displayed residue dimension is still 23. A final
successful application of the full-rank test would exclude this
norm-line route; it would not itself solve the fixed target.

The invariant calculation uses T. Fisher, *The invariants of a genus
one curve* ([paper](https://arxiv.org/abs/math/0610318)), through the
unchanged earlier binary-quartic helper. Minimal fibers, quadratic base
change, Euler numbers, and the canonical bundle formula use M. Schutt
and T. Shioda, *Elliptic surfaces*
([paper](https://arxiv.org/abs/0907.0298)), as in the preceding elliptic
surface calculations. The exact chart and pointwise-stabilizer argument
were developed with OpenAI Codex assistance for `hodgepodgeconjecture`.
They are written mathematical deductions with exact symbolic checks,
not Lean kernel proofs. No certificate, PR, or discussion post is claimed.
