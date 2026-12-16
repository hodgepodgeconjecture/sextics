# Closing the remaining genus-four rational tails

Research checkpoint, 2026-12-01. This continues
[the genus-four projective completion](norm-genus4-projective-ends.md).
The remaining rational component at epsilon=infinity and the one last
component introduced there are now controlled at every point. All 54
existing forms are regular on these local exchange resolutions.

The last chart meets a coordinate-line boundary. Its remote points,
the separate old affine-line infinity, and the other previously listed
boundaries remain outside this result. There is still no global pole
theorem, target Gysin calculation, or Lean certificate.

## The first crossing

Use the existing notation (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7,
r6=-1, y=T,b=S. Set epsilon_old=1/q, p_old=q*A, and M_old=M/q.
The line and norm quadratic become

\[
\begin{aligned}
X&=qA^4DS+q^3A^{11}D^2GT,\\
x&=q^{10}A^{35}D^5HS+(r+q^{12}A^{42}D^6Q)T,\\
a&=qA^2S+q^3A^9DT,\\
u&=(V+q^{14}A^{45}D^6U)S^2+q^3A^{10}DMST+q^4A^{14}D^2NT^2,
\end{aligned}
\]

where V3=1+q6*A12+q6*A24*D6. The seven exact divisors in
(q,A,D) exponents are

```
(14,45,6), (3,10,1), (4,14,2), (6,21,3),
(8,28,4), (10,35,5), (12,42,6).
```

On q=0 the normal solution is

\[
D=-\frac{2V^3}{kr},\quad G=-\frac13,\quad
H=\frac{8V^3}{81r^5},\quad Q=-\frac{5V^3}{81r^5},\quad
M=-\frac{2V}{3r},\quad N=-\frac{2V}3,\quad U=\frac{8kV}{243r^5}.
\]

The normal determinant is 19440*V9*r11/7, independent of A.
The ambient determinant is A171*D23*q50, giving canonical coefficient
1/(A24*D4*q7) before the inverse unit normal determinant. Thus every
finite A on the new q=0 component is controlled.

At q=A=0, the exchange tangent is z3-3V*S2*z+kr*q*A2*S.
A weight-(2,1,2,2) blowup on (q,A,S,z) has discrepancy zero.
Its A chart is an exact A2 family, and its q chart has an ordinary
cone over the smooth projective cubic

\[
Z^3-3Vc^2Z+krd^2c=0.
\]

The cone blowup has discrepancy -1. At q=0 and A nonzero the
exchange is already a parametric A2, with transverse Hessian
determinant -(kr*A2)2. No elliptic exceptional fiber is inferred
there merely from the weighted chart at the crossing.

## The last component's infinity

Put q_old=e*p4 and A_old=1/p. Retaining the old scaled u1 would
introduce a spurious pole from the pure X0^6 term. Eliminate the
first two norm equations exactly instead: u0=V with V3=C0, and
u1=C1/(3V2), where Cj are the coefficients of C on the following line:

\[
\begin{aligned}
X&=eDS+e^3pD^2GT,\\
x&=e^{10}p^5D^5HS+(r+e^{12}p^6D^6Q)T,\\
a&=ep^2S+e^3p^3DT,\\
u_2&=e^4p^2D^2N.
\end{aligned}
\]

The elimination determinant is the unit 9V4. The remaining five
divisors in (e,p,D) are (4,2,2),(6,3,3),(8,4,4),(10,5,5),(12,6,6).
At e=p=0 the same D,G,H,Q,N values apply. Their normal Jacobian is
2160*V5*r11/7. The reduced ambient determinant is -D16*e33*p18;
the canonical coefficient is

\[
-\frac1{9D^4V^4e^7p^2}.
\]

This is a smooth parameter chart, with no further exceptional
parameter component. Its p=0 curve lies over
X=e*D*S, x=r*T, a=0, y=T, b=S. Only the neighborhood of e=0 is
resolved here; this does not classify the entire coordinate-line locus.

The same weight-(2,1,2,2) exchange blowup works at this endpoint.
After clearing the unit V2, its p chart has an exact A2 critical
section. In the e chart the degree-three tangent cubic varies with
the remaining parameter. At the origin it is the displayed smooth
cubic, so it remains smooth in a neighborhood; its ordinary cone
blowup has discrepancy -1. Degree-three parameter-dependent terms
are retained in the script, not discarded as higher-order errors.

## All form bounds and scope

Before the exchange modifications, the two old families and new K3
family have coefficient bounds

| Chart | Variables | First old family | Second old family | K3 family |
|---|---|---:|---:|---:|
| First crossing | q,A | (6,17) | (3,10) | (3,13) |
| Last endpoint | e,p | (6,9) | (3,4) | (3,1) |

The first weighted discrepancy is zero. The remaining cone discrepancy
is absorbed by the second-coordinate order, which is at least one in
every case. The A2 resolutions are crepant. The previously written
positive character-lattice argument extends the invariant holomorphic
forms through the finite abelian quotient charts. Thus none of these
charts adds a pole or residue to any of the 54 forms.

The [script](norm_genus4_tail_closure.py), [report](norm-genus4-tail-closure.json),
and [independent replay](norm-genus4-tail-closure-replay.json) bind the
protected target and unchanged dependencies. They check the full
original-polynomial divisions, Jacobians, canonical factors, exchange
models, and all form orders. The work was developed with AI assistance,
using Poincare residues, weighted adjunction, the parametric holomorphic
Morse lemma, and crepant A2 resolutions as in the preceding notes.
These are exact CAS checks, not Lean kernel proofs.

The old genus-four curve and the whole rational chain attached to its
last infinity point are now controlled. The next geometric issue here
is the coordinate-line locus reached by the last chart, rather than
another unexamined end of that rational chain. Other existing boundary
gaps and the global residue/target argument remain. All previously
tracked files and (F,q,A) are unchanged; no PR, comment, paid compute,
or target-verifier run is part of this checkpoint.
