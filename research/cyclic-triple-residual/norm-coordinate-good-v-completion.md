# Completing the good V=0 rational component

Research checkpoint, 2026-12-01. The fixed `cyclic-triple-residual`
target is unchanged and unsolved. This calculation closes all three
ends left by [the preceding chart](norm-coordinate-finite-and-good-end.md):
the two roots of xi^2+xi+1 and xi=infinity. It creates no new exceptional
surface and no additional residue block. It does not close the bad
Hc=-2 branch or the other independent boundary gaps.

Put k=5/7 and r^6=-1. A single template supplies both needed charts:

\[
\begin{aligned}
X&=lS+l^2v^3tT,\\
x&=l^{11}v^9HS+(r+l^{12}v^{12}Q)T,\\
y&=T,\qquad b=S,\\
a&=l^5v^3BS+l^6v^3AT,\\
u&=svS^2+l^7vMST+l^8v^4NT^2.
\end{aligned}
\]

Set s=1 and leave t free for the two finite ends; set t=1 and leave
s free at infinity. The S6 incidence equation solves for l, with
derivative -6l5 at v=0, where l6=-1. Divide the other six coefficients
by l^(6+j) v^d_j, with d=(3,3,3,6,9,12). Substitution into the complete
original polynomial gives the following initial equations:

\[
\begin{aligned}
3s^2M-6t-kB&=0,\\
-3sM^2-kA-krB&=0,\\
M^3-krA&=0,\\
3M^2N-3krtA&=0,\\
3MN^2-3krt^2A-6r^5H&=0,\\
N^3-krt^3A-6r^5Q&=0.
\end{aligned}
\]

Their solution is

\[
A=\frac{M^3}{kr},\quad
B=-\frac{M^2(3s+M/r)}{kr},\quad
N=tM,\quad H=Q=0,
\]

subject to

\[
(M+rs)^3=r^3s^3+6r^2t.
\]

The determinant in the six normal variables (A,B,H,Q,M,N) is

\[
J=-\frac{8100}{49}r^{10}M^2(M+rs)^2.
\]

These equations are computed from the full incidence, not by retaining
selected terms of an asymptotic equation. The script also checks the
overlap with every line and norm coefficient of the preceding chart.

## The two finite ends

Set s=1. In terms of the old chart, the new variables absorb the
powers t3,t2,t5,t6,t,t2 in A,B,H,Q,M,N, respectively, and v=V.
The old rational parameter becomes

\[
M=r(\xi-1),\qquad t=\frac{r(\xi^3-1)}6.
\]

At t=0, the two points of interest satisfy
M2+3rM+3r2=0. Its discriminant is -3r2. Neither M nor M+r vanishes
there, so J is a unit. Thus the apparent poles of the old M,A,B,N
coordinates do not require a further normal-surface blowup.

The third point t=0,M=0 is xi=1; it was already treated by the preceding
two-step exchange resolution. The present unit-Jacobian claim does
not include that different crossing.

## Infinity and its free quotient presentation

Set t=1. The exact overlap with the preceding chart is

\[
V_{old}=sv,\quad t_{old}=s^{-3},\quad
(A,B,H,Q,M,N)_{old}
=(s^6A,s^3B,s^6H,s^6Q,s^2M,s^2N).
\]

At s=0 the curve equation is M3=6r2. There are three points, all with
unit J and with M a unit. They form a free orbit under

\[
(s,v,M,N)\longmapsto
(\zeta s,\zeta^{-1}v,\zeta M,\zeta N),\qquad \zeta^3=1,
\]

with l,A,B,H,Q,r fixed. Every original line/norm coefficient is
invariant. The quotient parameter is xi=(M+rs)/(rs), which has a
simple pole at each of these three points. Consequently their quotient
is the single smooth end xi=infinity. Freeness persists in a neighborhood
where M is nonzero, so regular differential forms descend there.

The affine cubic parameter curve on this cover has a genus-one
completion. Counting it as a new genus-one base would be incorrect:
it is a threefold presentation of the same rational boundary curve.
In particular, there is no newly discovered positive-pg surface here.

## Exchange resolution and all 72 forms

The ambient volume determinants in these two charts are respectively
l51 v35 and -3 l51 v35. After the six coefficient divisions, the
canonical coefficients are 1/(v l6) and -3/(v l6), before dividing
by the two unit Jacobians.

The ordinary blowup of (v,S,z) has discrepancy -1. At v=0, writing
U=lS/v and Z=z/v, its projective tangent cubic is

\[
Z^3+kU^3+3MUZq-M^3q^3=0.
\]

M is a unit at all the ends under consideration. Scaling U and Z
by M gives the fixed smooth cubic Z3+kU3+3UZq-q3. In q=1, its only
possible critical values are -1 and (1-k)/k, both nonzero. At q=0,
the q derivative and the other derivatives likewise cannot vanish
simultaneously at a projective point. This checks every projective
blowup direction, not only the v-chart.

The generic lower bounds are valid uniformly at these endpoints:

| Numerator family | Before exchange blowup | After blowup |
| --- | ---: | ---: |
| First old pg=2 family | 13 | 12 |
| Second old pg=2 family | 7 | 6 |
| Old K3 family | 8 | 7 |
| Minimum among all eighteen new forms | 2 | 1 |

These are v-orders. Coefficients are polynomial in the remaining
coordinates, and all denominators suppressed above are units. Hence
there are no hidden s- or t-poles in these neighborhoods. The positive
orders also show that the new charts add no residue.

Together with the earlier finite-xi calculation and its separate
xi=0 and xi=1 treatments, this finishes the good V=0 component.

## Reproduction and limits

Run `python research/cyclic-triple-residual/norm_coordinate_good_v_completion.py`.
The [report](norm-coordinate-good-v-completion.json) and
[independent replay](norm-coordinate-good-v-completion-replay.json)
record the exact checks and hashes. The independent process reproduced
the report byte for byte in 1.335 seconds, with all assertions passing.
The protected target SHA256 is
79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d.

The bad coordinate-line V=0 branch, l=infinity, the other old endpoint
gaps, and completeness of the global list of divisors remain unresolved.
The companion [weight-four argument](norm-weight-four-residue-gate.md)
explains which of those checks are needed for the cohomological gate.
Neither calculation proves the target certificate. No Lean or target
verifier check is claimed. Existing files were preserved.

These calculations use adjunction, the Poincare residue, ordinary cone
resolution, and finite free quotient descent, building on the cited
earlier project computations. They were developed with OpenAI Codex
assistance for `hodgepodgeconjecture`.
