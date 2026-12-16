# The coordinate-line boundary and its elliptic Jacobian

Research checkpoint, 2026-12-01. The last chart in
[the closed genus-four tail](norm-genus4-tail-closure.md) meets a new
coordinate-line boundary. Its normalization has genus 34. The minimal
Jacobian of its exchange elliptic family has 378 nodal fibers and 15
fibers of type I0*, hence chi=39 and pg=72 for each of the six r values.
Across those six components, the protected target character occupies
an 18-dimensional subspace. These are boundary/Jacobian statements;
they do not establish new global H20 on the resolved threefold.

## Exact incidence and normalized curve

Use (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), w=X2, k=5/7, and r6=-1.
The fixed polynomial is w6+beta*w3+C with the same beta and C as in
the preceding notes. Near the line X=l*S,x=r*T,a=0,y=T,b=S, put

\[
\begin{aligned}
X&=lS+l^2hT,\\
x&=l^{11}h^5HS+(r+l^{12}h^6Q)T,\\
a&=l^5h^2BS+l^6h^3AT,\\
u&=VS^2+l^7hMST+l^8h^2NT^2.
\end{aligned}
\]

A and B here are independent normal coefficients, not the protected
source A. Eliminate the S6 equation by V3=C0. Each of the remaining
six coefficients of u3-C is exactly divisible by l^(6+j)*h^j,
j=1,...,6. On h=0, V3=1+l6. Introduce

\[
\theta=\frac{l^6}{1+l^6},\qquad n=V^2N.
\]

Five normal equations solve M,A,B,H,Q, with

\[
M=\frac2{V^2},\quad
krB=3n+12\theta-15,\quad
krA=8\theta^2-36\theta+25+(12\theta-9)n.
\]

The sixth equation is three times

\[
Q(\theta,n)=\theta n^2+(4\theta^2-12\theta+6)n
             -8\theta^2+24\theta-15=0.
\]

Its discriminant is 4*(1-theta)*(4*(1-theta)^3+5). Set

\[
H_c=l^6(1+l^6)n+3-l^{12}.
\]

The normalized curve C is

\[
V^3=1+l^6,\qquad H_c^2=5l^{18}+15l^{12}+15l^6+9=4+5V^9.
\]

The degree-18 polynomial is squarefree and coprime to l*(1+l6).
The cubic cover V3=1+l6 has genus four. Its double cover above has
54 simple branch points, so Riemann--Hurwitz gives genus 34.

The normal Jacobian in (A,B,H,Q,M,N) is

\[
-\frac{16200}{49}V^4r^{12}
 (n\theta+2\theta^2-6\theta+3)
=-\frac{16200r^{12}H_c}{49V^2}.
\]

It is a unit generically. At a finite simple Hc=0 branch point, use n
in place of l as a base coordinate. The simple quadratic discriminant
gives the corresponding smooth normalization chart. The ambient
determinant is -h19*l51, and the norm canonical coefficient before
division by that normal Jacobian is -1/(3V2*l6*h2).

The l=0,Hc=+3 branches meet the earlier K3 t=-3 charts; the Hc=-3
branches meet the newly closed rational tail. The other projective
endpoints require ambient charts beyond this generic normalization.

There is an abstract reciprocal isomorphism with the older genus-34
curve: l=1/s, V=l2*v_old, Hc=l9*H_old. This is not an identification
of their embeddings or of the surrounding singular threefolds.

## The actual exchange cubic and its invariants

Blow up (h,S,z) ordinarily in the exchange equation
z3-3uz+beta=0. The discrepancy is -1. On the exceptional surface,
after the coordinate scalings S=lY,z=lW, the cubic is

\[
W^3-3V(Y^2+2\theta YT+n\theta T^2)W
 +l^3\{k(Y+T)^3+\widehat B YT^2+\widehat A T^3\}=0,
\]

where Bhat=krB and Ahat=krA are the displayed polynomials in theta,n.
The term k*(Y+T)^3, including its X0^3 contribution, is retained.

Over an auxiliary square-root extension, divide W by sqrt(V) and
write lambda=l3/V^(3/2), so lambda2=theta. Project the resulting
cubic from the point [Y:Z:T]=[1:alpha:0], where
alpha3-3alpha+k*lambda=0. Substituting Z=alpha*Y+U gives a quadratic
in Y. Its discriminant is a binary quartic. With coefficients
(a,b,c,d,e), compute

\[
I=12ae-3bd+c^2,\qquad
J=72ace+9bcd-27ad^2-27b^2e-2c^3.
\]

Both are independent of alpha and lambda after reduction. In particular,

\[
I=\frac{1296\theta}{7}
 (2n^2\theta+7n^2+26n\theta^2-29n\theta-15n
  +47\theta^3-128\theta^2+90\theta).
\]

The exact J and discriminant are in the report. Repeating the projection
on the actual cubic gives I_actual=V4*I and J_actual=V6*J. Therefore
its Jacobian is the untwisted base change of the Jacobian over

\[
D:\quad \bar h^2=(1-\theta)\{4(1-\theta)^3+5\},\qquad
\bar h=H_c/V^6.
\]

D has genus one. A Weierstrass model, up to a constant isomorphism,
is y2=x3-27I*x-27J. The invariant differential satisfies
omega_D=V*omega_actual. Checking the actual invariant scaling is
essential here: a quadratic twist would change the fiber computation.

## All Jacobian fibers

The norm of the numerator of 4I3-J2 from D to the theta-line is a
nonzero constant times theta4*(theta-1)6*P21(theta). The report gives
P21 explicitly. Exact gcds show it is squarefree, avoids every boundary
and ramification value, and has no common root with the norm of I.
It consequently gives exactly 21 fibers of type I1 on D.

The other valuations, before minimizing, are:

| Point of D | ord I | ord J | ord(4I3-J2) | Minimal fiber |
| --- | ---: | ---: | ---: | --- |
| theta=0, n tending to 5/2 | 1 | 1 | 2 | II |
| theta=0, theta*n tending to -6 | -1 | -1 | -3 | III* |
| theta=1, local theta=1-t2 | 2 | 3 | 6 | I0* |
| theta=infinity, n tending to 2 | -4 | -6 | -12 | smooth |
| theta=infinity, n/theta tending to -4 | -4 | -7 | -14 | II* |

All leading coefficients are nonzero and recorded exactly. The map
C to D has degree 18. Its ramification indices at these five points
are respectively (6,6,3,3,3), with (3,3,6,6,6) preimages. It is
unramified elsewhere. After base change and minimalization, the only
singular fibers over C are 378 I1 and 15 I0*. Thus

\[
e=378+15\cdot6=468,\qquad \chi=39,\qquad p_g=39+34-1=72.
\]

These invariants refer to the minimal Jacobian surface, not to a
resolution of its ambient exchange threefold. In particular, smooth
cubics visible on auxiliary weighted covers at an endpoint must be
descended before naming the actual fiber. The minus branch at l=0
has type I0*, consistent with its quadratic cover and quotient.

## Cubic characters and the target block

Let B be Hc2=5l18+15l12+15l6+9, of genus eight. C to B is the
cyclic cubic V3=1+l6. B to D has degree six. The Jacobian over B has
126 I1, three I0*, and six II*, so chi=17 and pg=24.

Write P0plus,P0minus for the two l=0 points, Iinf for the sum of the
two points at infinity, and Zgood,Zbad for the two sets of six points
over l6=-1. The latter map to the smooth and II* fibers on D. The
rational differential eta=dl/Hc has divisor 7Iinf. The minimized
Hodge line on B has divisor

\[
L_B=2P_{0,-}-P_{0,+}+2Z_{bad}+Z_{good}-I_{inf}.
\]

Under the cubic base change, L_C=pi*L_B-2Rbad, while
K_C=pi*K_B+2Rbad+2Rgood. The three character line bundles for
K_C+L_C have degrees (31,33,29) on B. Each exceeds 2g(B)-2, so
Riemann--Roch gives dimensions (24,26,22). Their sum is 72.

For the V-character omega2, write a two-form as

\[
\frac{V^2P(l,H_c)}{(1+l^6)^2}\frac{dl}{H_c}\wedge\omega_D.
\]

P lies in L(14Iinf+2P0minus-P0plus). An explicit basis is
l^k for k=1,...,14 and (Hc-3)l^k for k=-2,...,5. These 22 functions
satisfy the endpoint divisor bounds and are independent, so the
Riemann--Roch count proves completeness. Under l to zeta6*l, the
dimensions of the six characters are (4,3,4,4,3,4), including the
weight one from dl.

The projective diagonal symmetry group has 18 elements. In the gauge
g_Y2=0, they are

\[
(g_0,2g_0-3g_2,g_2,3g_2-g_0,-g_0-3g_2,0),
\quad g_0+g_2\equiv0\pmod2.
\]

The protected residue A*Omega has character zeta6^(g0+g2), equivalent
to zeta6^(4g0)*omega^(2g2). On the boundary, l has weight g0,
V has weight omega^g2, Hc and omega_D are fixed, and r changes by
(-1)^g0. Across the six r roots, the entire target block has basis

\[
\begin{array}{ll}
r^{0},r^{2},r^{4}:&l^3,\ l^9,\ (H_c-3)l^3,\\
r^{1},r^{3},r^{5}:&H_c-3,\ l^6,\ l^{12}.
\end{array}
\]

It has dimension 18. The next note constructs actual global numerator
sections with these local residues and audits their other known poles.

Passing from the Jacobian to the actual genus-one surface does not
require a rational section. Their coherent Euler characteristics and
first Betti numbers agree; over C this gives equal geometric genera.
See Cossec--Dolgachev--Liedtke,
[Enriques Surfaces I](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/EnriquesOne.pdf),
Proposition 4.3.14 and Corollary 4.3.18. To retain the characters, use
the generic plane cubic's degree-three hyperplane line bundle H.
The map P to O(3P) tensor H^-1 is defined over the function field
and is geometrically multiplication by three followed by translation.
It gives a dominant degree-nine rational map to the Jacobian surface.
The hyperplane class is preserved by the displayed group action, so
the map is equivariant. After resolving its indeterminacies, pullback
injects holomorphic two-forms and multiplies the fiber differential
by three. Equal dimensions make this an equivariant isomorphism.
Thus the character count applies to a smooth projective model of
the actual exceptional surface as well. This argument concerns that
surface, not its embedding or the ambient threefold resolution.

## Reproduction, credit, and limits

Run python research/cyclic-triple-residual/norm_coordinate_line_boundary.py.
The [source](norm_coordinate_line_boundary.py),
[report](norm-coordinate-line-boundary.json), and
[independent replay](norm-coordinate-line-boundary-replay.json) contain
the exact checks, version information, protected-target hash, and
dependency hashes. No floating-point or modular-only inference is used.

The Jacobian construction and differential normalization use Tom Fisher,
[The invariants of a genus one curve](https://arxiv.org/pdf/math/0610318),
especially the invariant differential and binary-quartic formulas.
Fiber classification, minimalization, base change, and the canonical
bundle formula use Kodaira's and Tate's theory, as reviewed by Matthias
Schuett and Tetsuji Shioda in
[Elliptic surfaces](https://arxiv.org/pdf/0907.0298), Sections 4--6.
The character count uses Kummer covers and Riemann--Roch. Calculations
and exposition were developed with OpenAI Codex assistance for
hodgepodgeconjecture, building on the preceding research notes.

The remote ambient points over V=0 and l=infinity, the nodal and
additive elliptic fibers in the surrounding threefold, other old
boundary gaps, global residue exactness, and the actual target Gysin
map are not established here. There is no Lean target certificate.
