# Coordinate-line infinity and the adjacent Fermat-curve locus

Research checkpoint, 2026-12-01. This note controls the finite part of
a new rational parameter component at l=infinity and identifies the
generic adjacent Fermat-curve locus. Both give surfaces with pg=0.
The remaining attachment is analyzed further in
[the new K3 calculation](norm-coordinate-infinity-k3.md). No global
boundary completeness or target certificate is claimed.

## The finite parameter chart at infinity

Change the line basis to X=S,y=T. With L=1/l and h_old=L3*t, use

\[
\begin{aligned}
x&=L^{11}t^5HS+(r+L^{12}t^6Q)T,\\
a&=L^5t^2BS+L^9t^3AT,\\
b&=LS-L^2tT,\\
u&=WS^2+L^7tMST+L^5t^2NT^2.
\end{aligned}
\]

The root equation solves for W, with derivative 3W2. At L=0, W3=1.
The remaining six coefficients divide by L^(7,5,9,10,11,12) t^j,
and their initial solution is

\[
N^2W=5,\quad
B=\frac{3NW^2}{kr},\quad
A=\frac{20-3NW^2t/r}{kr},\quad
M=\frac{Nt}{r}-\frac2{W^2},\quad
H=r^{-5},\quad Q=-\frac1{6r^5}.
\]

The determinant in (A,B,H,Q,M,N) is
-16200*N*W3*r12/49, a unit for every finite t. Thus each fixed choice
of r,W,N gives a rational parameter component. Both signs of N are
included. The code checks the exact overlap of all line and norm
coefficients with the original coordinate-line chart, including its
change of line basis; this is not just a leading-term match.

The ambient volume is L51*t19. The canonical coefficient before the
normal Jacobian is 1/(3*L3*W2*t2). First blow up (t,S,z) ordinarily.
Then use weights (2,5,5) in (L,R,Z), where S=tR,z=tZ. On the L-chart
cover L=epsilon2,R=epsilon5*Rhat,Z=epsilon5*Zhat, the exceptional cubic is

\[
\widehat Z^3-3W\widehat R^2\widehat Z+k\widehat R^3
  +3N(W^2\widehat R-\widehat Z)q^2=0.
\]

It is independent of t and smooth. Indeed, its q derivative forces
Zhat=W2*Rhat when q is nonzero; substituting gives (k-2)*Rhat3,
and at Rhat=Zhat=0 the Zhat derivative is -3N. At q=0 the binary
cubic has discriminant 27*(4-k2), nonzero for k=5/7.

The exceptional surface on the cover is a constant elliptic curve
times the rational t-line. Its projective model has pg=0. The actual
weighted exceptional surface is a finite quotient, so pullback of
holomorphic two-forms shows that its smooth projective model also
has pg=0. Resolving the remaining cyclic quotient curves adds ruled
surfaces. These facts are sufficient for the weight-four criterion.

On the displayed cover, the old-family (epsilon,t) bounds after both
blowups are (60,8),(44,3),(14,0), and the new eighteen have at least
(4,-1). These are cover bounds. We do not claim a full toric pole
audit in every quotient chart; the pg=0 conclusion makes that extra
audit unnecessary for the stated cohomological gate.

## The generic adjacent Fermat locus

A limiting direction leads to

\[
X=S,\quad (x,y,b)=(\rho,1,\eta)T,\quad a=0,
\quad u=\omega S^2,
\]

where rho6+1+eta6=0 and omega3=1. The plane Fermat curve has genus
ten, but that alone says nothing about the geometric genus of an
exceptional surface over it.

On the open set rho*eta != 0 use the line chart

\[
x=cS+dT,\quad a=e_aS+fT,\quad b=gS+\eta T,
\quad u=U S^2+U_1ST+U_2T^2.
\]

The norm Jacobian in (c,d,e_a,f,U,U1,U2) at this locus is

\[
\frac{24300}{49}\eta^4\omega^6\rho^{10},
\]

so the norm surface is smooth and (g,eta) are local parameters.
The following is its actual implicit two-jet, verified against all
seven original coefficient equations:

\[
\begin{aligned}
c&=-\eta^5\rho^{-5}g+O(g^3),&d&=\rho+O(g^3),\\
e_a&=-\frac{15}{k\rho^5}g^2+O(g^3),&
f&=\frac{15\eta^2}{k\rho^6}g^2+O(g^3),\\
U&=\omega+O(g^3),&U_1&=O(g^3),\\
U_2&=-\frac5{\omega^2\rho^4}g^2+O(g^3).
\end{aligned}
\]

In the transverse variables (g,S,z), with weights (3,2,2), the
exchange equation has leading part

\[
z^3-3\omega S^2z+kS^3+\frac{15\eta^2}{\rho^5}g^2.
\]

The g2 coefficient is nonzero and the binary cubic has three distinct
factors. This is a D4 rational double point. The nondegenerate square
can be split off analytically, leaving an ordinary triple point in
two variables, so the higher terms do not change this classification.
The D4 resolution is crepant and has four rational exceptional curves.
In the family they give ruled surfaces, with pg=0 even over a base of
positive genus. A possible finite cover that separates components
does not change this conclusion.

The generic calculation excludes eta=0, rho=0, and the points outside
the y=1 chart. It does not resolve any of those attachments. In
particular, the new t=infinity attachment cannot be dismissed merely
because this adjacent generic locus is rationally singular.

## Verification and credit

Run `python research/cyclic-triple-residual/norm_coordinate_infinity_fermat.py`.
The [report](norm-coordinate-infinity-fermat.json) and
[independent replay](norm-coordinate-infinity-fermat-replay.json)
record exact agreement, target/source hashes, normal and exchange
checks, and the limitations above. The independent run took 1.391
seconds. Existing files and the fixed target were unchanged.

For the standard D4 classification and resolution, see Miles Reid,
*The Du Val singularities An, Dn, E6, E7, E8*, section 1.3 and
Theorem 2.1 ([author PDF](https://mreid.warwick.ac.uk/surf/more/DuVal.pdf)).
The weighted-chart and implicit-jet calculations are new computations
in this branch, developed with OpenAI Codex assistance for
`hodgepodgeconjecture`. They are not Lean proofs.
