# Completing the generic cancellation-family pole audit

Research checkpoint, 2026-12-01. This continues the
[first polarization repair](norm-boundary-residue-poles.md). The final
36 global degree-fourteen numerators now pass the generic pole audit
over all six displayed pair-cancellation families. Their original
rank-36 residues at the pg=2 infinity surfaces are unchanged.

This completes that generic-family audit, not the global pole audit.
Special endpoints, other infinitely near components, and possible
singularities outside the displayed families remain. There is no
global extension theorem, target Gysin result, or HasCertificate proof.

## 1. Notation and the remaining three normalizations

As before, (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7,

\[
C=X^6+x^6+y^6+a^6+b^6+k(X^3xya+X^2yab^2+Xxa^3b),
\qquad \beta=k(X^3+Xab+xya).
\]

Each cancellation family has r6=-1, v3=s6+1, X=0, and u=vS2.
The following charts solve the three still unaudited generic singular
parameter families. The fourth remaining family, cancelling Y0,Y1,
has rank-seven incidence and a smooth exchange fiber, as checked below.

### Cancelling Y1,Y2: three ordinary branches

Set y=S,b=T and write

\[
\begin{aligned}
X&=\epsilon^2ES+\epsilon T,&x&=sS+\epsilon KT,\\
a&=\epsilon HS+(r+\epsilon^2Q)T,&
u&=(v+\epsilon^6U)S^2+\epsilon MST+\epsilon^2NT^2.
\end{aligned}
\]

The seven coefficient orders of u3-C are (6,1,2,3,2,1,2). The initial
system gives

\[
H=-\frac{ks}{6r^2},\quad E=\frac{ks}{12r^3},\quad
M=\frac{2s^5K}{v^2},\quad
N=\frac{s^4(s^6+5)K^2}{v^5},
\]

\[
K^3=-\frac{11k^3v^6}{4320r^3(s^6-1)},\quad
Q=-\frac{kK}{6r^2},\quad U=\frac{H^6}{3v^2}.
\]

Away from s*v*(s6-1)=0 and infinity this cubic has three distinct
nonzero roots. Its homogenization is the ordinary cubic tangent cone
in the two remaining normal coordinates. The three unit-Jacobian
charts therefore exhaust the generic branches. The initial Jacobian
in the script's variable order is

\[
\frac{291600}{7}K^2r^{13}s^4(s^6-1).
\]

The ambient volume has order 15 and the incidence orders sum to 17,
so the canonical form has order -2. At the cuspidal point of the
central exchange cubic, the total exchange has epsilon derivative
kr, hence is smooth. No extra canonical pole appears there.

### Cancelling X1,Y1: one cusp branch

Set a=T,b=S and write

\[
\begin{aligned}
X&=\epsilon^6GS+\epsilon^3ET,\\
x&=\epsilon^3HS+(r+\epsilon^{11}Q)T,\qquad
y=sS+\epsilon^2T,\\
u&=(v+\epsilon^{18}U)S^2+\epsilon^2MST+\epsilon^4NT^2.
\end{aligned}
\]

The incidence orders are (18,2,4,6,6,3,11). Here

\[
M=\frac{2s^5}{v^2},\quad N=\frac{s^4(s^6+5)}{v^5},\quad
E^2=\frac{20s^2(s^6-1)}{kv^6},
\]

\[
H=-\frac{kE}{6r^4},\quad G=-\frac{kE^2}{4r^5},\quad
Q=-\frac{kE^3}{6r^4},\quad U=\frac{H^6}{3v^2}.
\]

The nonzero Jacobian is 48600*E*r11*s*v6/49. The two E signs are
identified by changing the signs of epsilon,E,H,Q, which fixes the
original coordinates. This is one cusp branch, with normal coordinate
orders two and three. Its weighted initial plane equation has those
coprime exponents, and the unit-Jacobian parametrization exhausts it.

The ambient volume is 2*epsilon48 and the incidence sum is 50, again
giving canonical order -2. The central exchange cubic is smooth.

### Cancelling X1,Y0: six branches and a genus-one auxiliary curve

Set y=T,b=S and use

\[
\begin{aligned}
X&=\epsilon ES+\epsilon^2GT,\\
x&=\epsilon^5HS+(r+\epsilon^6Q)T,\qquad a=sS+\epsilon T,\\
u&=(v+\epsilon^6U)S^2+\epsilon MST+\epsilon^2NT^2.
\end{aligned}
\]

The incidence orders are (6,1,2,3,4,5,6). Put theta=s6/v3 and introduce
dimensionless eta,nu by

\[
M=\frac{v\eta}{s},\quad N=\frac{v\nu}{s^2},\quad
E=\frac{3v^3(\eta-2\theta)}{kr s^4},\quad
G=\frac{3v^3(\eta^2-3\eta+\nu+\theta)}{kr s^5}.
\]

Five equations then solve U,M,N,H,Q, and the other two become

\[
f=\eta^3-9\eta^2+18\eta-11\theta+(6\eta-9)\nu=0,
\]

\[
g=\nu^2+(\eta^2-3)\nu-3\eta^2+8\eta-6\theta=0.
\]

The full divided normal Jacobian is
324*k2*r12*s2*v6 times det d(f,g)/d(eta,nu). Eliminating nu gives

\[
\begin{aligned}
R={}&121\theta^2+(44\eta^3-117\eta^2+54\eta-189)\theta\\
&-5\eta^6+45\eta^5-162\eta^4+261\eta^3-216\eta^2+162\eta.
\end{aligned}
\]

Its discriminant is

\[
2657205(\theta-1)(88\theta-81)^2 P_7(\theta),
\]

where P7 is the explicit squarefree degree-seven polynomial in the
report. It is coprime to theta*(theta-1)*(88*theta-81). Thus there are
six simple generic solutions and six actual smooth normalization
branches. There is no omitted branch in the other weighted chart:
on the slice where the first-order aT coefficient vanishes, the
initial ideal reduces, after rescaling, to

\[
(m(m^2+6n),\ n(n+m^2)).
\]

This has length six. The six branches each meet aT=0 with multiplicity
one, exhausting that intersection length. This is stronger than merely
finding six roots in one chosen affine chart.

Eliminating theta instead gives the irreducible curve

\[
11\nu^2+(11\eta^2-36\eta+21)\nu-6\eta^3+21\eta^2-20\eta=0.
\]

Its quadratic discriminant is the squarefree quartic

\[
121\eta^4-528\eta^3+834\eta^2-632\eta+441.
\]

Its smooth projective model E has genus one. The map E -> P1_theta
has degree six. The apparent discriminant collision at theta=81/88
is not ramification of this map: at eta=3/2 the two nu values are
distinct, and det d(f,g)=3(2nu-3/4)2 is nonzero.

The true finite ramification consists of one simple point over theta=1
and one over each of the seven P7 roots. At eta=infinity the two
branches have nu approximately -eta2 and 6eta/11. Theta has pole
order three on each. The total ramification 8+2*(3-1)=12 agrees
with Riemann--Hurwitz for a degree-six map from a genus-one curve.

## 2. The actual normalized boundary is connected and has genus 82

Let C0 be v3=s6+1. It has genus four. Its theta map is the abelian
Galois degree-eighteen cover

\[
s^6=\frac{\theta}{1-\theta},\qquad
v^3=\frac1{1-\theta},
\]

with inertia orders 6,6,3 at theta=0,1,infinity. Let Gamma be the
normalization of E times_P1 C0.

The two function fields have trivial intersection over C(theta).
Indeed any common subfield is Galois, since C0's Galois group is
abelian. It can branch only at 0,1,infinity. E has unramified points
over both 0 and 1, so that common Galois subcover is unramified there.
It would therefore branch at most over infinity. No nontrivial finite
cover of P1 in characteristic zero can have just one branch value.
The fields are consequently linearly disjoint and Gamma is connected.

Over C0, the ramification over theta=1 and infinity is absorbed by
the inertia orders six and three. The seven remaining simple branch
values each have eighteen preimages in C0. Thus

\[
2g(\Gamma)-2=6(2\cdot4-2)+7\cdot18=162,
\qquad g(\Gamma)=82.
\]

The norm-deck quotient Gamma/(v -> omega*v) has genus 28: its
degree-six cover of E has ramification 30 over theta=0 and 24 over
theta=1. The remaining cubic cover is connected and unramified.
Its holomorphic one-form dimensions in characters (1,omega,omega2)
are therefore (28,27,27). These are forms on a boundary curve;
they are not automatically global forms on the norm surface or
classes serving the protected target.

The 126 finite ramification points per r are also controlled locally.
C0 is unramified over the P7 roots, so the fiber product with the
smooth curve E is smooth there. In the divided incidence one uses
a normalization coordinate in place of s; the Jacobian has full
rank when s is allowed among the dependent variables. Hence the
weighted strict transform is smooth there, not only away from
the ramification points. The central exchange fiber is smooth too.

The remaining endpoint counts for this family, per r, are 18 over
s=0, 36 over v=0, and 18 over s=infinity. These are normalization
preimages, not a claim that they have distinct images in the old
incidence scheme. Their surrounding surfaces are not resolved here.

## 3. Exactly two more numerators need repair

For the X1,Y0 family the ambient volume order is 23 and the seven
incidence orders sum to 27, so the canonical form has order -4.
The central exchange is the smooth elliptic curve

\[
z^3-3vS^2z+krsST^2=0.
\]

Smoothness follows immediately from the three partial derivatives
when v*r*s is nonzero. This also settles the generic exchange over
the rank-seven Y0,Y1 cancellation family.

For the first repaired global sections, the generic three-form order
over X1,Y0 is at least -1+5i+2j. Exactly the i=j=0 section in each
family has a logarithmic pole. Its leading coefficient is not the
zero rational function on E, as the exact reduction verifies.

Replace just those two sections by

\[
-H_{ay}c_0^2d^6p_0^4,\qquad -H_{Xy}c_0d^6p_0^5.
\]

Keep all other 34 sections from the first polarization repair. These
are still global sections of L14. At the original infinity surfaces,
p0=1 and d=r+epsilon30*Q. The equation r6=-1 makes -d6=1 to leading
order. Each difference from the previous section has numerator order
46, well above the logarithmic numerator order 16. Thus all 36
residues and their full-rank matrix are unchanged.

| Newly audited family | Canonical order | Before second repair | After second repair |
| --- | ---: | --- | --- |
| Y1,Y2, all three branches | -2 | (1,1) | (1,1) |
| X1,Y1, cusp branch | -2 | (10,15) | (8,13) |
| X1,Y0, all six branches | -4 | (-1,-1) | (1,1) |

The pairs are minimum orders across the two sets of eighteen forms.
The final script also rechecks every earlier generic chart; all
bounds remain nonnegative. At the previously resolved zero endpoints,
the extra factor is -(d/p0)6=-(r+epsilon6*(Q-P))6, a unit, so regularity
there is unchanged. The uniform positive X1,Y0 numerator bounds
remain valid at its 126 finite ramification points after changing
the base coordinate as described above.

## 4. Crossing charts at the eighteen zero endpoints

There is also a checked local chart on a birational modification at
each of the eighteen s=0 preimages per r. This does not resolve the
whole fiber above the old endpoint. Put epsilon=s9*tau and use

\[
\begin{aligned}
X&=s^5\tau ES+s^{13}\tau^2GT,\\
x&=s^{40}\tau^5HS+(r+s^{48}\tau^6Q)T,\\
a&=sS+s^9\tau T,\qquad y=T,\quad b=S,\\
u&=(V+s^{48}\tau^6U)S^2+s^8\tau MST+s^{16}\tau^2NT^2,
\end{aligned}
\]

with the etale auxiliary root

\[
V^3=1+s^6+s^{30}\tau^6E^6.
\]

The monomial divisors of the seven incidence coefficients are

\[
(s^{48}\tau^6,s^8\tau,s^{16}\tau^2,s^{24}\tau^3,
 s^{32}\tau^4,s^{40}\tau^5,s^{48}\tau^6).
\]

At s=tau=0 the initial system reduces to f=g=0 at theta=0,
with M=V*eta, N=V*nu, and the corresponding rescaled E,G,H,Q,U.
There are six simple solutions for each V3=1, giving eighteen
crossing charts. Their normal Jacobian is
324*k2*r12*V6 det d(f,g)/d(eta,nu), nonzero at every one of them.
The root's dependence on E causes no volume error: its differential
only adds a combination of ds,dtau,dE to the u0 row.

The ambient volume is s187*tau23 and the incidence divisor product
is s216*tau27. Thus the canonical factor is s^-29*tau^-4. The
exchange is uniformly A2 at the crossing, with transverse quadratic
kr*s*S and kernel cubic z3. The final sections nevertheless have
minimum three-form orders (14,1) and (9,1) in (s,tau), respectively,
so all 36 are regular there. The second basis repair is important:
the two preceding corner sections would still have negative orders.

Two tempting smaller rescalings fail. With epsilon=s4*tau, the
\(X^2yab^2\) term in C enters too early; with epsilon=s6*tau, the
\(X^3xya\) term does. Here X denotes X0. The s9
rescaling and the absorbed X0^6 term give the exact divisibility
checked in the script.

These charts cover the proper boundary's crossings and the adjacent
exceptional curves generically. The latter curves at other tau values,
tau=infinity, and other components above the original endpoint remain
to be examined. Do not mark the whole endpoint resolution complete.

## 5. The exact remaining gap

The generic pole problem on the displayed cancellation families is
settled for this final basis. Their special endpoint and intersection
charts are not all settled. In particular the pg=2 infinity surface's
special E values may extract further components, and no theorem yet
classifies every singular norm line as one of these displayed families.

The rank-36 local residue block therefore still cannot be promoted to
a global nonextension or support theorem. The next work is to control
those remaining components and then compute the complete residue or
duality map. Even a surviving global form requires a separate Gysin
calculation against the fixed source A=X0^3*Y0^3.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_remaining_cancellations.py
python research/cyclic-triple-residual/norm_xy_zero_charts.py
```

The [saved report](norm-remaining-cancellations.json) binds the original
instance and records every initial equation, coefficient solution,
Jacobian, resultant, discriminant, branch count, and form-order bound.
The source imports only the polarization/order utilities from the
unchanged preceding script. The optional --output creates a new file.
The [zero-crossing report](norm-xy-zero-charts.json) independently
checks the two-variable monomial divisibility, the eighteen smooth
crossings, the A2 exchange, and the form orders.

The arguments use adjunction and Poincare residues, normalization,
complete-intersection multiplicity, Kummer covers, Riemann--Hurwitz,
and Riemann--Roch for an unramified cyclic cover. For linear
disjointness, see Sharifi's [Abstract Algebra, Section 10.4](https://www.math.ucla.edu/~sharifi/notes/algebra-ch10.html).
Prior project and mathematical work is credited in the preceding
boundary notes. The new charts, second numerator repair, and genus-82
normalization were developed with OpenAI Codex assistance for
`hodgepodgeconjecture`. These are exact symbolic checks and written
geometry, not a new Lean proof or protected target-verifier result.
