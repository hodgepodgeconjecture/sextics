# A full local residue block for the exceptional two-forms

Research checkpoint, 2026-12-01. The preceding
[endpoint calculation](norm-boundary-endpoint-surfaces.md) exhibited
exceptional elliptic surfaces with two holomorphic two-forms. This
note constructs degree-fourteen canonical numerators prescribing all
36 local residues at the eighteen displayed surfaces.

The other poles of these rational three-forms have not been audited.
Consequently this is not yet a global nonextension argument, a support
theorem, or a solution of the protected target.

## The canonical weight and the boundary pole

Let L=det U* on Gr(2,5). On the expected-dimensional local-complete-
intersection locus of the norm-line scheme, adjunction gives

\[
K_{\mathcal S}
=K_{\mathrm{Gr}}\otimes\det(\operatorname{Sym}^2U^*)^{-1}
 \otimes\det(\operatorname{Sym}^6U^*)=L^{13}.
\]

The relative exchange cubic contributes one additional L, so its
canonical line is the pullback of L14 there. Poincare residues supply
the associated rational three-forms on a selected component.

In the infinity chart, the change from its nine ambient norm-line
coordinates has determinant 2*epsilon124, while the seven norm
equations have total epsilon order 138. The norm-surface residue
therefore has order -14. The relative elliptic differential has order
-3, giving order -17 for the rational canonical three-form. A numerator
of valuation 16 produces a logarithmic residue at this exceptional
surface.

With c(E)=3E3+2rE2+6r2E+6r3, the initial normal Jacobian is

\[
J=-\frac{1944k^2BEV^6r^{10}c(E)}{2E+r}.
\]

On the elliptic curve, dR/(3Z2)=-dZ/Y. If x,y are the global minimal
Weierstrass coordinates and h(E)=E(E+r)(2E+r), then

\[
dE\wedge\frac{dZ}{Y}
 =\frac{h(E)}{B}\,dE\wedge\frac{dx}{y}.
\]

Thus a numerator whose initial term is epsilon16 has residue density,
up to the common orientation convention,

\[
-\frac{2h(E)}{JB}
=-\frac{1}{324k^3r^{10}V^6E(E+r)}.
\]

The norm coefficient u2 has leading term epsilon10*N, with
N=k*E(E+r)/(3*V2). It supplies exactly the factors needed to remove
the two apparent E-poles in this density.

## Actual global degree-fourteen numerators

Use the following Plucker sections of L:

\[
p_0=p_{Y_0,Y_2},\quad e=p_{X_0,Y_2},\quad
c_0=p_{Y_1,Y_2},\quad d=p_{Y_0,X_1}.
\]

Contract the tautological two-vector with the fixed Y2 and Y0
coordinate functionals. This gives two sections of U tensor L; the
quadratic norm section u evaluated on them gives sections U0,U2 of
L2. On the chart Y0=S,Y2=T,p0=1, these are precisely the S2 and T2
coefficients of u. Thus U2 is a global section of L2, not an arbitrary
local function being treated as a global numerator.

Two numerators of total L-degree fourteen are

\[
U_2c_0^3p_0^9,\qquad U_2 e c_0p_0^{10}.
\]

Their leading terms are epsilon16*N and epsilon16*N*E. Since V3=1
on the exceptional component, their residues are the nonzero common
factor

\[
-\frac{1}{972k^2r^{10}V^2}
\]

times dE wedge dx/y and E*dE wedge dx/y, respectively.

To prescribe them independently at the six r6=-1 and three V3=1
centers, take i=0,...,5 and j=0,1,2 and use

\[
U_2c_0^3d^iU_0^jp_0^{9-i-2j},\qquad
U_2 e c_0d^iU_0^jp_0^{10-i-2j}.
\]

Every exponent of p0 is nonnegative. These are 36 actual sections of
L14. Their residue coefficients are the common nonzero row factor
times r^i V^j. The residue matrix is two Vandermonde tensor-product
blocks and has rank 36 over C. This proves the characteristic-zero
rank without a modular-specialization assumption.

An exact replay modulo 13, containing all six sixth roots of -1 and
all three cube roots of one, gives determinant one for each 18-by-18
block and for their 36-by-36 direct sum.

## The remaining global condition

These rational canonical forms control the local residues at this
specific collection of exceptional surfaces. They may have additional
poles or residues at other components of the resolution, including
components not yet constructed. Prescribing one residue block does
not show that the corresponding holomorphic two-forms cannot extend
globally: the other components can enter the same residue sequence.

The next test is to audit those other poles and the full residue or
boundary map. If they can be controlled, the explicit full-rank block
can be used in a global duality argument. Without that audit, no
global vanishing, nonextension, nonzero target Gysin image, or
HasCertificate statement follows.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_boundary_residue_block.py
```

The [saved report](norm-boundary-residue-block.json) records the volume
Jacobian, pole orders, residue conversion, all section exponents, and
the finite-field determinants. The construction uses adjunction,
Poincare residues, tautological bundle contractions, and Vandermonde
interpolation. It builds on the endpoint calculation and the prior
work credited there. The new residue block was developed with OpenAI
Codex assistance for `hodgepodgeconjecture`. No new Lean proof or
protected target verification was performed.
