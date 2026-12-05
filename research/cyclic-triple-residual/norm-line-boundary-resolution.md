# Norm-line boundaries: finite compactification and exceptional elliptic surfaces

Research checkpoint, 2026-12-01. The protected target remains
`cyclic-triple-residual`, with the original F, q=1, and A=X0^3*Y0^3.
There is no target certificate. This note advances the unresolved
resolved-divisor question in [the norm-line audit](norm-line-cylinder-gate.md).
It does not replace that question by a claim of global vanishing.

The new results are:

- The norm-line parameter scheme is projective and finite over its
  Grassmannian image. This is automatic, not a missing hypothesis.
- On any smooth projective resolution of a surface component, the
  inverse Plucker bundle has vanishing H0 and H1. Passing to a resolution
  does not invalidate this vanishing: big and nef suffices.
- The incidence rank drops at all 108 Fermat lines in X0=0. Explicit
  boundary charts show why rational singularities of the exchange
  model cannot simply be assumed after resolving the parameter surface.
- The displayed elliptic exceptional surfaces nevertheless have
  H2,0=0. One family consists of rational elliptic surfaces; another
  consists of products of a fixed elliptic curve with a rational curve.
  A smooth elliptic exceptional *curve* is not evidence of a useful
  holomorphic two-form on its total *surface*.

The computations cover the generic boundary components specified below.
They do not resolve every intersection or every singularity of the
global norm-line scheme, nor identify its connected components.

## 1. The finite compactification and the precise vanishing

Let G=Gr(2,5), let U be its rank-two tautological subbundle, and put
L=det(U*) on G. The scheme of norm lines is

\[
\mathcal S=\{(\ell,u):u\in\operatorname{Sym}^2 U_\ell^*,
                 \quad u^3=C|_\ell\}
       \subset\operatorname{Tot}(\operatorname{Sym}^2U^*).
\]

Compactify the vector bundle to
P(O + Sym2(U*)). In homogeneous fiber coordinates [t:u], its equations
are u^3=t^3 C|ell. At t=0, u^3=0 as a binary sextic implies u=0, which
is impossible in that projective fiber. There are no points at infinity.
Consequently S is proper over G and also affine over G, hence finite.
This argument applies to the full scheme, without smoothness assumptions.

For completeness, the seven coefficients of
(u0 S2+u1 ST+u2 T2)^3 generate an Artinian ideal with Hilbert function

\[
(1,3,6,3,1).
\]

All monomials of degree five vanish; u0^2 u2^2 survives. Thus the zero
fiber has length 14. A nonzero cube fiber has three reduced points over
C. The length change is a warning against assuming flatness over the
image. The script verifies the Artinian calculation exactly.

For a reduced irreducible surface component and a smooth projective
resolution sigma:S_tilde -> S, the pulled-back Plucker bundle remains
big and nef: it is the pullback of an ample bundle under a generically
finite morphism. Kawamata--Viehweg vanishing and Serre duality give

\[
H^1(\widetilde S,L^{-1})
 =H^1(\widetilde S,K_{\widetilde S}\otimes L)^*=0.
\]

Also H0(L^-1)=0. Therefore the earlier conditional calculation did not
need to insist that a *smooth* parameter surface remain finite over G.

For the naive exchange cubic

\[
\mathcal Z:\quad z^3-3u(S,T)z+\beta(S,T)=0
       \quad\subset\mathbf P_{\widetilde S}(U+O),
\]

the relative cubic sequence still gives pi_*O_Z=O_S and
R1 pi_*O_Z=det U=L^-1, and consequently H2(O_Z)=H2(O_S).
The issue is the passage from this possibly singular model to a smooth
model. The following calculation exhibits a real correction there.

## 2. All three Fermat-line pairings

Use (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7, and

\[
\beta=k(X^3+Xab+xya),\qquad
C=X^6+x^6+y^6+a^6+b^6
 +k(X^3xya+X^2yab^2+Xxa^3b).
\]

For r^6=s^6=-1, the following are norm lines with u=0:

| Pairing | (X,x,y,a,b) on the line | Incidence rank | Tangent dimension |
| --- | --- | ---: | ---: |
| (x,y),(a,b) | (0,rS,S,sT,T) | 5 | 4 |
| (x,a),(y,b) | (0,rS,sT,S,T) | 5 | 4 |
| (x,b),(y,a) | (0,rT,sS,S,T) | 6 | 3 |

Each row supplies 36 distinct lines. In every case beta=k*r*s*S2*T,
so the exchange fiber is a cuspidal plane cubic. The u-derivative of
u^3 is zero at these points. The nonzero minors in the report are
monomials in the nonzero r,s; the ranks hold over C for every indicated
line, rather than being inferred from finite-field ranks.

Rank deficiency alone would not establish that every local component
has dimension two. The rank-six case is a hypersurface germ after
eliminating six variables, with a nonzero cubic initial equation,
so it is a singular surface germ. For the rank-five cases, the explicit
charts below establish actual surface branches; the table itself is
only a statement about the complete incidence Jacobian.

## 3. The rank-six pairing: a nonrational transverse singularity

The parameter alpha in this section is a direction parameter, not the
protected numerator A. Introduce the chart

\[
\begin{aligned}
 X&=\epsilon^3(ES+GT),\\
 x&=rT+\epsilon^9 PS+\epsilon^{12}QT,\\
 y&=sS+\epsilon^3(HS+KT),\quad a=S,\quad b=T,\\
 u&=\epsilon(\alpha S^2+ST)+\epsilon^4NT^2.
\end{aligned}
\]

The seven incidence equations have respective epsilon orders
(3,3,3,3,6,9,12), in descending S-degree. After division, their initial
equations are

\[
\begin{aligned}
 &\alpha^3-6s^5H=0, &&3\alpha^2-6s^5K=0,\\
 &3\alpha-krE=0, &&1-krG=0,\\
 &3N-ksG^2=0,\\
 &3N^2-6r^5P-kG^2K=0, &&N^3-6r^5Q=0.
\end{aligned}
\]

Their Jacobian in (H,K,E,G,N,P,Q) has determinant
3888*k2*r12*s10, which is nonzero. They therefore define a smooth
formal chart to all orders, with free parameters epsilon,alpha. In
particular,

\[
G_0=\frac1{kr},\quad E_0=\frac{3\alpha}{kr},\quad
H_0=\frac{\alpha^3}{6s^5},\quad K_0=\frac{\alpha^2}{2s^5},\quad
N_0=\frac{s}{3kr^2}.
\]

This is not merely a formal branch with an inadequate evaluation image.
At S=1,T=t, the leading pointed-evaluation minor in the X,y coordinates
and epsilon,alpha directions is

\[
\frac{3\epsilon^5\alpha(\alpha+t)^2}{kr s^5}.
\]

Together with the t direction, it proves evaluation rank three at the
generic point. The resulting norm-line component supplies a genuine
divisor. No claim identifies it with the earlier F11 component.

At the cusp, set S=epsilon3 R, T=1, z=epsilon2 Z. Dividing the exchange
equation by epsilon6 gives the exceptional elliptic curve

\[
 Z^3-3(R+c)Z+kr sR^2+\ell R=0,
 \quad c=\frac{s}{3kr^2},\quad
 \ell=\frac1r+\frac{kr\alpha^2}{2s^5}.
\]

Completing the square gives

\[
 Y^2=-4kr s Z^3+9Z^2+(12kr s c-6\ell)Z+\ell^2,
 \qquad Y=2kr sR+\ell-3Z.
\]

Its discriminant is nonzero for generic alpha. The weighted exceptional
curve in P(1,2,3) is smooth, including its point at infinity: on
epsilon=0, Z3+kr*s*R2=0 requires both R and Z nonzero, away from the
two orbifold points. The transverse weighted blowup has discrepancy
1+2+3-1-6=-1 and a smooth elliptic exceptional curve. It is a simple
elliptic, hence nonrational, transverse surface singularity. Thus this
naive exchange model over a smooth modification of the parameter
surface does not have rational singularities along this generic boundary.

The relative differential displays the correction explicitly:

\[
 \frac{dS}{3z^2-3u}
   =\epsilon^{-1}\frac{dR}{3Z^2-3(R+c)+O(\epsilon)}.
\]

The regular generator on the minimal elliptic model is epsilon times
the old generator. Locally the Hodge bundle changes from L to L(-E),
where E is this parameter-boundary curve. One cannot apply the previous
vanishing to L while silently dropping this correction.

## 4. Those exceptional elliptic surfaces have no H2,0

For every r,s, the short Weierstrass coefficients obtained from the
preceding cubic have degrees exactly two and four in alpha. Their
leading coefficients are respectively

\[
12k^2r^2/s^4,\qquad 4k^4r^4/s^8.
\]

The discriminant has degree eight. At a finite point a4 has order at
most two, so the model is minimal. At infinity the orders of
(a4,a6,discriminant) are (2,2,4), also minimal. The fundamental Hodge
line is O_P1(1). Thus all 36 completed exceptional surfaces are rational
elliptic surfaces and have H2,0=0.

For r=s=i, an entirely explicit equation is y2=x3+a4*x+a6 with

\[
a_4=-\frac{300}{49}\alpha^2-27+\frac{200i}{7},
\]

\[
a_6=\frac{2500}{2401}\alpha^4
 +\left(\frac{900}{49}-\frac{2000i}{343}\right)\alpha^2
 +\frac{2246}{49}-\frac{600i}{7}.
\]

The exact degree-eight discriminant is squarefree over Q(i), and a4,a6
have no common root. This member has eight I1 fibers and one IV fiber
at infinity; its j-invariant is nonconstant. The rationality conclusion
for the other 35 members does not require their finite discriminants
to remain squarefree.

## 5. The two rank-five pairings

For (x,y),(a,b), take the nonzero kernel direction X0=T and write

\[
\begin{aligned}
X&=\epsilon T+\epsilon^2ES,\\
x&=(r+\epsilon^3P)S+\epsilon^3QT,\quad y=S,\\
a&=(s+\epsilon^3K)T+\epsilon HS,\quad b=T,\\
u&=\epsilon(v_0S^2+v_1ST+v_2T^2).
\end{aligned}
\]

The seven initial equations solve five variables. The remaining two are

\[
3v_0(v_0v_2+v_1^2)=0,\qquad
v_1^3+6v_0v_1v_2+c_1=0,
\quad c_1=\frac{11k^3r^3}{216s^3}\ne0.
\]

Their projective boundary consists of three rational lines and three
rational conics. Generic smoothness minors are 9*v1^4 and
45*v0^2*v1^2. At the cusp S=z=0, the exchange equation has epsilon
derivative k*s, so the total exchange space is smooth there. The points
where the chosen kernel coordinate vanishes are outside this chart.

For (x,a),(y,b), the quadratic term \(X^2yab^2\) in C forces different
weights: the u coefficients have weight two and the kernel coefficient
of X0 has weight three. Omitting that quadratic term would produce an
incorrect ordinary tangent-cone model. On one generic boundary component,

\[
\begin{aligned}
X&=\epsilon^3ES+\epsilon^6GT,\\
x&=(r+\epsilon^6P)S+\epsilon^3QT,\\
y&=(s+\epsilon^{15}K)T+\epsilon^{12}HS,\quad a=S,\quad b=T,\\
u&=\epsilon^2(\alpha S^2+ST)+\epsilon^5NT^2.
\end{aligned}
\]

The divided initial system has a nonzero Jacobian, with E2=1/(k*s),
Q=-k*E/(6r4), and G=3*alpha/(k*r)-k*E2/(4r5). The same exchange
rescaling gives

\[
Z^3+kr sR^2+ksQR=0.
\]

It is independent of alpha. Its square completion is the fixed smooth
j=0 elliptic curve

\[
Y^2=-4kr sZ^3+(ksQ)^2.
\]

The completed exceptional surface is birational to this curve times
P1, and again has H2,0=0. The weighted constant-coordinate choices do
not introduce a varying cover of the alpha line.

On the other generic component, with the leading u2 nonzero, the
verified transverse initial equation is

\[
kr sR^2+Z^3-3V^2Z=0.
\]

The three binary cubic factors are distinct, so this is the D4 rational
double-point model. Its resolution introduces rational curves. These
generic statements do not analyze the intersections of the boundary
components or every infinitely near point.

## 6. What has and has not been settled

The positivity issue in the old conditional argument is settled. The
rational-singularity issue was real, and is now visible as a concrete
change in the Hodge bundle. The displayed exceptional surfaces have
no holomorphic two-forms despite having elliptic fibers.

This is not a proof that the full resolved norm-line divisor has no
H2,0 in the protected character. In particular, H2,0 of an exceptional
surface is not interchangeable with H2,0 of the resolved threefold.
The actual higher-direct-image sheaves, their extensions at the omitted
points, and their global cohomology still require computation. Other
norm-line singularities and component identifications remain unaudited.

For the two elliptic surface models computed here, R1 of their own
maps to P1 is respectively O(-1) and O, both with H1=0. This is a useful
local guide; it is not a license to replace the full resolution's R1
sheaf by either of these bundles across unexamined boundary points.

The next useful step is to normalize and resolve the omitted intersections
and determine the corrected Hodge line and any remaining higher direct
images. Blindly increasing current degrees or assuming that an elliptic
exceptional curve supplies a target class does not answer that question.

## Reproduction and attribution

Run the two scripts without --output to reproduce their JSON on stdout:

```sh
python research/cyclic-triple-residual/norm_line_boundary_audit.py
python research/cyclic-triple-residual/norm_line_rank5_boundary.py
```

They read the protected instance, retain the exact coefficient 5/7,
and use SymPy and PyYAML. All checks are exact over Q(r,s), with
r6=s6=-1, or over Q(i). Reports are
[the finite/rank-six audit](norm-line-boundary-audit.json) and
[the rank-five audit](norm-line-rank5-boundary.json).
The optional --output argument creates a new path exclusively.

The preceding norm-line and exchange constructions are credited in
[the original note](norm-line-cylinder-gate.md) and
[the norm-conic construction](norm-conic-route.md). The positivity
argument uses the theorems of Kawamata and Viehweg and Serre duality;
see Fujino's [Theorem 3.3](https://www.math.kyoto-u.ac.jp/~fujino/cano-vani-bessatsu.pdf).
The elliptic-surface calculation uses Kodaira's fiber classification
and Miranda's [Weierstrass theory, Proposition 2.3 and Corollary 2.4](https://www.math.colostate.edu/~miranda/preprints/weierstrassfibrations.pdf).
For simple elliptic singularities, see Looijenga's
[Rational surfaces and singularities](https://webspace.science.uu.nl/~looij101/delpezzo.pdf).
The new weighted charts, exact checks, and exposition were developed
with OpenAI Codex assistance for `hodgepodgeconjecture`.
No Lean theorem or protected target verification is claimed by this note.
