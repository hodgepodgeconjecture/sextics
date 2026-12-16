# Completing the bad V=0 branch by a rational A2 family

Research checkpoint, 2026-12-01. The coordinate-line branch Hc=-2 at
V=0 is now controlled, including its old-boundary crossing, projection
ramification, and all three ends of its new rational parameter curve.
The new exchange exceptional surfaces are ruled and have pg=0. All
72 tested forms are regular on them. This adds no residue dimension
to the existing 23-dimensional target-character block.

The fixed HasCertificate target remains unsolved. In particular, this
is not a classification of every singular norm line. Coordinate-line
l=infinity and independent old boundary gaps still remain.

## The main chart and the choice of branch

Write k=5/7, r6=-1, and use these exact line/norm coefficients:

\[
\begin{aligned}
X&=lS+l^2v^3tT,\\
x&=l^{11}v^3t^5HS+(r+l^{12}v^3t^6Q)T,\\
y&=T,\qquad b=S,\\
a&=l^5v^3t^2BS+l^6v^3t^3AT,\\
u&=vS^2+l^7vtMST+l^8vt^2NT^2.
\end{aligned}
\]

Relative to the original coordinate-line chart,

\[
h_{old}=v^3t,\quad V_{old}=v,\qquad
(A,B,H,Q,M,N)_{old}
=(A/v^6,B/v^3,H/v^{12},Q/v^{15},M/v^2,N/v^5).
\]

The root equation solves for l with unit derivative -6l5 at v=0,
where l6=-1. Divide coefficient j by l^(6+j) v3 t^j. The initial
equations from the complete original polynomial are

\[
\begin{aligned}
3M-6-ktB&=0,\\
-3M^2+3N-krB-ktA&=0,\\
M^3-6MN-krA&=0,\\
3N(M^2-N)&=0,\\
3MN^2-6r^5H&=0,\\
N^3-6r^5Q&=0.
\end{aligned}
\]

The bad branch is N=M2; the other factor N=0 belongs to the good
branch already treated. Here

\[
A=-\frac{5M^3}{kr},\quad
B=\frac{5tM^3}{kr^2},\quad
H=\frac{M^5}{2r^5},\quad Q=\frac{M^6}{6r^5},
\]

and the remaining equation is

\[
5t^2M^3-3r^2M+6r^2=0.
\]

At t=0, M=2 and N=4. In these coordinates the old boundary has
Hc=l6*N+3-l12, which tends to -2. Thus this is the specified second
branch, rather than another copy of the previously completed Hc=+2
calculation.

## Rational normalization, including ramification

Put

\[
\xi=tM/r,\qquad
M=\frac6{3-5\xi^2},\qquad
t=\frac{r\xi(3-5\xi^2)}6.
\]

The normal determinant in (A,B,H,Q,M,N) is

\[
J=\frac{8100}{49}M^2r^{10}(r^2-5M^2t^2).
\]

Its two zeros at 5xi2=1 only record ramification of projection to t.
Use M as the free parameter and eliminate t there. The alternative
determinant is -27000*t*M5*r10/49; at those points it is
-2187000*r11*xi/49, nonzero. Also dM/dxi=15xi there. Uniformly,

\[
\frac{dt}{J}=\frac{49(3-5\xi^2)^2}{583200r^{11}}\,d\xi.
\]

Thus all finite xi except 3-5xi2=0 are covered, including xi=0,
the crossing with the old coordinate-line surface.

## The two finite ends

Absorb the powers (t3,t2,t5,t6,t,t2) into (A,B,H,Q,M,N).
The resulting chart is

\[
\begin{aligned}
X&=lS+l^2v^3tT,\\
x&=l^{11}v^3HS+(r+l^{12}v^3Q)T,\\
a&=l^5v^3BS+l^6v^3AT,\\
u&=vS^2+l^7vMST+l^8vNT^2.
\end{aligned}
\]

On the bad branch N=M2, the normal solution is the preceding one
with B=5M3/(kr2), and the curve equation is

\[
5M^3-3r^2M+6r^2t=0.
\]

Here M=r*xi. At the two ends t=0 and 5M2=3r2, so M is a unit.
The determinant is 8100*M2*r10*(r2-5M2)/49, taking the nonzero value
-9720*r14/49. The old coordinate poles therefore introduce no new
normal-surface component at these two ends.

## Infinity

From the absorbed chart set

\[
v_{old}=s^2v,\quad t_{old}=s^{-3},\qquad
(A,B,H,Q,M,N)_{old}
=(A/s^3,B/s^3,H/s^5,Q/s^6,M/s,N/s^2).
\]

The exact coefficients become

\[
\begin{aligned}
X&=lS+l^2s^3v^3T,\\
x&=l^{11}sv^3HS+(r+l^{12}v^3Q)T,\\
a&=l^5s^3v^3BS+l^6s^3v^3AT,\\
u&=s^2vS^2+l^7svMST+l^8vNT^2.
\end{aligned}
\]

Divide the six incidence coefficients by l^(6+j) v3 times
(s3,s3,s3,s2,s,1). The remaining curve and determinant are

\[
5M^3-3r^2s^2M+6r^2=0,\qquad
J=\frac{8100}{49}M^2r^{10}(r^2s^2-5M^2).
\]

At s=0, 5M3=-6r2, so J is a unit. There are three points in this
presentation. The group mu3 acts by

\[
(s,v,M,N,H)\mapsto
(\zeta s,\zeta v,\zeta M,\zeta^2N,\zeta^2H),
\]

fixing l,A,B,Q,r. Every original line/norm coefficient is invariant.
The action is free near the three points since M is a unit, and their
quotient has the single parameter end xi=M/(rs)=infinity. Regularity
therefore descends; there is no quotient singularity at that end.

## Exchange resolution

In the main chart first blow up (t,S,z) ordinarily. All terms of the
exchange equation have degree at least three in those variables, so
the discrepancy is -1. In its t-chart put S=tR,z=tZ. At v=0 its
tangent cubic is Z3+k*l3*R3. Outside [t:R:Z]=[1:0:0] one of its R
or Z derivatives is nonzero. Its sole remaining singular direction
is covered by the t-chart.

There, the quadratic term in (v,R,Z) is exactly

\[
-3l^8NvZ,
\]

and the restriction to v=Z=0 is exactly k*l3*R3. N=M2 is a unit
on this main parameter chart. This is a simultaneous A2 family, and
one ordinary blowup of (v,R,Z) resolves it. Its multiplicity is two,
so the discrepancy is zero.

For completeness, the exceptional equations in the three charts are:

| Chart | Exceptional equation | Smoothness check |
| --- | --- | --- |
| R=v*p, Z=v*q | -3*l8*N*q | q derivative is a unit |
| v=Z*p, R=Z*q | -3*l8*N*p | p derivative is a unit |
| v=R*p, Z=R*q | -3*l8*N*p*q | At p=q=0 the R derivative is k*l3; otherwise a p or q derivative is a unit |

In the two finite-end charts and the infinity chart, no preliminary
t-blowup is needed. The original exchange equation already has this
same quadratic tangent and cubic R-axis restriction, with N a unit.
The identical three-chart A2 check applies to the full equations.

The two new exceptional components are P1 families over the rational
xi-curve. The factors v and Z are separately defined, so no additional
cover is required to separate them. Their smooth projective models
are ruled and have pg=0. The elliptic surface at the preliminary
t-blowup is the old coordinate-line surface, already counted in the
18-dimensional target block; it is not an additional surface.

## Forms and exact checks

The main ambient volume is l51*v17*t19. Its canonical coefficient,
before the root and normal unit Jacobians, is 1/(l6*v*t2). The finite
chart gives 1/(l6*v); the infinity chart gives -3/(l6*v), with its
s12 volume factor cancelled by the six s-divisors. There is no hidden
s-pole at infinity.

| Family | Main-chart bounds before exchange, (v,t) | After both exchange blowups |
| --- | --- | --- |
| First old pg=2 family | (10,9) | (10,8) |
| Second old pg=2 family | (4,4) | (4,3) |
| Old K3 family | (8,1) | (8,0) |
| Minimum among eighteen new forms | (2,0) | (2,-1) |

At each of the other ends the corresponding v-bounds are 10,4,8,
and at least 2. The crepant A2 blowup preserves regularity. At the
old crossing, only the intended coordinate-line t-pole remains.
The normal ramification points cause no pole because dt/J was
checked in the actual curve parameter.

Run `python research/cyclic-triple-residual/norm_coordinate_bad_v_end.py`.
The [exact report](norm-coordinate-bad-v-end.json) and
[independent replay](norm-coordinate-bad-v-end-replay.json) bind the
source and dependency hashes and unchanged target. Checks include
every original-polynomial division, all overlap maps, the alternative
normal determinant, every chart of the A2 resolution, free quotient
descent, and all 72 form bounds. This is exact SymPy verification and
written geometry, not a Lean kernel proof.

An initial probe used h_old=V6*t and introduced unnecessary further
rescalings before reaching the simpler chart above. Its large exponents
are not needed for this completion. Another early expected determinant
had a factor-of-two arithmetic error; the exact assertion caught it,
and the corrected finite-end value is -9720*r14/49 as displayed.

Together with [the good endpoint](norm-coordinate-good-v-completion.md),
this completes both coordinate-line V=0 branches. The
[weight-four criterion](norm-weight-four-residue-gate.md) now excludes
both new families from the missing target-character residue list.
It does not exclude possible contributions at the other unresolved
loci. No PR, discussion post, Lean certificate, or target-verifier run
is claimed.

The calculation uses adjunction, Poincare residues, the explicit
ordinary resolution of an A2 surface singularity, and finite free
quotient descent. It builds on the earlier unchanged project work
and was developed with OpenAI Codex assistance for
`hodgepodgeconjecture`.
