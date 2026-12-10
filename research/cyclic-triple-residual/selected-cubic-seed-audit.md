# A selected cubic detects the target infinitesimally but is obstructed

Research checkpoint, 2026-12-02. This executes the first positive-candidate
test in the [roadmap](ROADMAP_2026-12-02.md). A selected cubic component
has a nonzero normal obstruction for A and a nonzero dualizing
cohomology pairing. However, the tangent direction used by that pairing
is obstructed already at second order. This seed does **not** currently
give a surface of cycles, a nonzero cylinder, divisor support, or a Lean
certificate. The obstruction is as essential to the result as the
nonzero pairing.

## 1. A selected component, with the protected polynomial fixed

Use (X,x,w,y,a,b)=(X0,X1,X2,Y0,Y1,Y2), k=5/7 and r^6=-1. On the plane

\[
X=S,\quad w=Z,\quad y=T,\quad x=rT,\quad a=b=0
\]

the exact F restricts to f=Z^6+k*S^3*Z^3+S^6. Factor f=g*h into coprime
binary cubics. Select three roots that mix the two cube-root orbits,
rather than using the factorization into Z^3-lambda*S^3 and
Z^3-mu*S^3. The curve C in this plane defined by g=0 consists of three
concurrent lines. It is a singular local complete intersection of
arithmetic genus one. We do not call it a smooth genus-one curve.

The normal sequence in the fixed sextic is

\[
0\longrightarrow N_{C/X}\longrightarrow
\mathcal O_C(1)^3\oplus\mathcal O_C(3)
\xrightarrow{(6r^5T^5,\;krT^2(S^3+Z^3),\;0,\;h)}
\mathcal O_C(6)\longrightarrow0.
\]

The map is surjective: at T=0, h is nonzero on g=0; where h=0 the
point is the common vertex and T is nonzero. Thus the kernel is a
rank-three bundle, with determinant omega_C=O_C. The obstruction
class delta(A) is the boundary of A|C=S^3*T^3 in H1(N_C/X).

## 2. The complete first-order calculation

Let f1=S^3+Z^3. For the selected mixed partition there is a unique
relation, up to scale,

\[
f_1\ell=gq_h+hq_g,
\]

with ell,qg,qh linear in S,Z. Normalize the S coefficient of ell to one.
There are four tangent directions:

- The distinguished direction moves a by ell and the factors by
  delta_g=kr*T^2*qg, delta_h=kr*T^2*qh.
- Three directions move b by any linear form B in S,Z,T.

All infinitesimal plane and cubic deformations are included here.
There are nine plane coefficients, nine coefficients of g after fixing
its Z^3 coefficient, and ten coefficients of h. Matching sextic
coefficients gives a full 28-by-28 matrix. Its rank is 24. Appending
A raises the rank to 25. In terms of the normal sequence this is an
18-by-18 map after quotienting the ten multiples of g, with kernel
and cokernel both of dimension four.

One can see the dimensions without guessing from a modular rank.
The binary complete intersection R=K[S,Z]/(g,h) has Hilbert function
(1,2,3,2,1). In degree six of R[T], the x motions supply independent
binary-degree-zero and degree-one terms. The a motions supply one
binary-degree-three term f1*T^3 and one binary-degree-four condition,
leaving ell. All b motions have zero first-order image. This gives
exactly the four tangent directions above.

The target has binary degree three. Its class S^3 is independent of
g,h,f1 in that degree for the chosen mixed partition, so delta(A)
is nonzero. This is a genuine connecting class; a nonzero motion of
the image alone would not prove it.

## 3. The dualizing determinant pairing

For u,v in H0(N_C/X), define

\[
q_A(u,v)=\operatorname{Tr}_{C}
        (\delta(A)\wedge u\wedge v)\in K,
\]

using det N_C/X=omega_C and Serre trace. This definition makes sense
for this singular lci curve. No smooth parameter surface or comparison
with a global cylinder is assumed.

On the two-open cover T nonzero and h nonzero, lift A through the
normal map using its x coordinate or its g coordinate. For the
distinguished a motion and a b motion B, their difference gives the
following determinant cocycle, up to one common orientation sign:

\[
\frac{S^3T^3\,\ell B}{6r^5T^5h}
=\frac{S^3\ell B}{6r^5T^2h}.
\]

On the branch Z=theta*S in the T=1 chart, a dualizing generator is

\[
\frac{dS}{S^2g_Z(1,\theta)}.
\]

The trace is the sum of branch residues at the vertex. For B=S or Z
there is no simple pole, giving zero. For B=T it is

\[
q_A(a,b_T)=\frac1{6r^5}\sum_{g(1,\theta)=0}
\frac{\ell(1,\theta)}{h(1,\theta)g_Z(1,\theta)}.
\]

Lagrange interpolation computes the same sum as the coefficient of Z^2
in the remainder of ell(1,Z)/h(1,Z) modulo g(1,Z). The accompanying
script checks the root-sum and modular-inverse calculations separately.
This is a dualizing cohomology calculation at a singular seed. A
comparison with the protected class's cylinder pairing on an actual
family, and its global nonvanishing, would still require proof.

## 4. Exact arithmetic and a characteristic-zero interpretation

Use the prime 73, where k=32, r=3 and the six simple roots of f(1,Z)
are 7,10,21,22,30,56. Select 7,21,56. The calculation gives

\[
\begin{aligned}
g&=17S^3+36S^2Z-11SZ^2+Z^3,\\
h&=-30S^3+12S^2Z+11SZ^2+Z^3,\\
\ell&=S+9Z,\quad q_g=56S+18Z,\quad q_h=13S+64Z
\end{aligned}
\quad\pmod {73}.
\]

The three branch terms are 19,68,4. Their sum is 18, also the Z^2
coefficient in 18Z^2-19Z+21. After multiplying by (6r^5)^-1 the pairing
is 64, which is nonzero. The recorded normal-obstruction coordinate
of A is 72, also nonzero.

This can certify nonvanishing over a characteristic-zero number field,
not just supply suggestive modular data. Work over Z localized at 73.
The discriminants of t^6+1 and t^6+(5/7)t^3+1 are units there; the
latter is -3645153819/117649. Their selected simple roots lift by
Hensel's lemma to algebraic roots in Q73. Let K be the number field
they generate. Choose the roots with the displayed reductions and
form g,h over K. The five-by-six relation matrix has a unit five-row
minor (45 modulo 73), and ell's S coefficient is a unit. Thus the
normalized ell,qg,qh are defined over K and integral at the chosen
place. All denominators in the trace are units there. Nonzero
reductions of the trace, target obstruction, and minors imply the
corresponding exact quantities over K are nonzero.

The characteristic-zero rank upper bound comes from the four explicit
tangent directions, not from reduction modulo a prime. The nonzero
24-row minor gives the lower bound; appending A gives rank 25. Any
embedding K into C then supplies the asserted complex algebraic seed.
This argument does not provide a Lean formalization or an integrating
family.

## 5. Why the nonzero tangent pairing is not positive cylinder evidence yet

For a tangent vector with distinguished amplitude alpha and b motion B,
the second-order residual of F|plane-g*h is

\[
k\alpha\,S Z^3\ell B
 -(kr)^2\alpha^2T^4q_gq_h.
\]

The first term has binary degree at least five, hence is zero modulo
(g,h). The second term has binary degree two, where the complete
intersection has no relations. It cannot be removed by a second-order
plane or factor correction. For the selected seed,

\[
(kr)^2q_gq_h=-36S^2+31SZ+4Z^2\pmod {73},
\]

with discriminant 4. Its cokernel vector is nonzero. The program also
extracts the epsilon-squared coefficient directly from the full
protected F for the distinguished direction and each b cross direction,
and checks that the same cokernel obstruction remains.

Consequently a first-order vector extends to order two only if its
distinguished amplitude alpha is zero. In particular the two directions
used by the nonzero pairing cannot both be tangent directions of a
smooth two-parameter family through this seed. Calling the pairing a
nonzero cylinder would ignore precisely this obstruction.

This does **not** rule out branches whose a motion begins at higher
order, nor selected components at other seeds. A possible next test is
a weighted Kuranishi elimination with weight three on the distinguished
a parameter and weight one on b parameters. It must eliminate all
complementary variables before treating a coefficient as a Kuranishi
obstruction; raw terms of the original sextic are insufficient. Such an
elimination has not been run here, and no arbitrary pole/degree search
is justified by this checkpoint.

## 6. Reproduction and credit

```sh
python research/cyclic-triple-residual/selected_cubic_seed_audit.py
```

The [saved report](selected-cubic-seed-audit.json) contains the full tangent
coordinate vector, ranks, obstruction projection, root terms and exact
arithmetic data. The script binds its calculation to the unchanged
protected instance hash. It uses exact finite-field arithmetic and the
characteristic-zero unit argument above; no floating-point roots enter.

The mathematical framework is classical embedded deformation theory,
adjunction, Serre duality and the residue trace for dualizing
sheaves, due to the work of Kodaira-Spencer, Serre and Grothendieck.
The local-complete-intersection adjunction formula is recorded in the
[Stacks Project, Tag 0E9Z](https://stacks.math.columbia.edu/tag/0E9Z).
The target-specific seed and reproducible calculation were prepared with
OpenAI Codex assistance for `hodgepodgeconjecture`. This is a research
checkpoint, not an accepted target solution or an originality claim
about those general methods.
