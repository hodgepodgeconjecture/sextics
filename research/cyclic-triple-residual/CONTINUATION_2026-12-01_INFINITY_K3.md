# Continuation: a new K3 at coordinate infinity has no target character

Read the [finite infinity/Fermat note](norm-coordinate-infinity-fermat.md)
and [new K3 note](norm-coordinate-infinity-k3.md), after
[the completed V=0 branches](CONTINUATION_2026-12-01_BAD_END.md).
The protected HasCertificate target remains unsolved.

Both V=0 branches are fully completed. At l=infinity, an exact
X=S,y=T chart has L=1/l, h_old=L3*t, W3=1, N2*W=5. It is smooth
for every finite t and gives a constant smooth cubic on a weighted
cover, so its new exceptional surface and quotient-resolution surfaces
have pg=0. Cover pole bounds are checked; a full quotient pole audit
is not needed for the weight-four criterion.

The t=infinity attachment requires another scale; do not just use
L=s*v,t=s^-2 and assert a unit normal Jacobian. Its fourth divided
equation has a term proportional to v3*A/s, so that tempting chart
is not regular at s=v=0. The actual next balance is s~v3.

The primitive chart is
X=S, y=T,
x=p*epsilon7*H*S+(r+epsilon6*Q)*T,
a=p*epsilon4*B*S+p*epsilon6*A*T,
b=p*epsilon2*S-epsilon*T,
u=W*S2+p3*epsilon8*M*S*T+p*epsilon4*N*T2.
It overlaps the preceding chart by L=p*epsilon2,t=1/(p2*epsilon3).
Localize at p!=0; one full divided equation still has a p denominator.

The normal curve is the rational conic
W*p*N2+W2*N/r2-5p=0, with W3=1.
After S=epsilon2*R,z=epsilon2*Z, its exceptional surface is the actual
cubic pencil Z3-3R2Z+(5/7)R3+lambda*(R-Z-1)=0 pulled back by
lambda=3*tau2/(5-tau2), tau=sqrt(W)*N. Exact I,J and Delta give
IV*+2I0*+4I1, Euler24, chi2, pg1: an elliptic K3 with a constant
complex section. This is a new positive-pg family, not pg=0.

Nevertheless gamma=(2,4,2,4,4,0) preserves F, fixes each entire new
K3 pointwise, and gives protected A*Omega weight4 mod6. It follows
that the whole new family's target-character H2,0 is zero. This
exclusion is stronger and cheaper than adding a residue block for it.
The earlier 72 forms have no generic residue there. The global
degree14 numerator p_Xb3*p_Xy11 gives a generic residue in another
character, illustrating why all-character counts would overstate the
relevant obstruction.

A separate generic locus X=S,(x,y,b)=(rho,1,eta)*T,a=0,u=omega*S2,
rho6+1+eta6=0,omega3=1 is norm-smooth for rho*eta!=0. Its exact
implicit two-jet gives a transverse D4 exchange singularity, hence
ruled exceptional surfaces and pg0. The positive genus of the Fermat
base does not change that. Its eta=0,rho=0,y=0 special points are
NOT covered by the generic calculation.

Next geometric work: the new conic's N=0, WN2=5, N=infinity ends;
ambient singular-fiber resolution around the K3; special Fermat
attachments; and the independent old endpoint/global classification
gaps. The abstract K3 compactification does not resolve its ambient
threefold. Do not erase these limitations.

The target-relevant known residue dimension remains23. The written
weight-four/duality criterion is conditional on the complete polar
and resolution boundary. If it applies, this test excludes the norm-
line route, not solves HasCertificate. No target-verifier or Lean run,
PR, discussion post, or paid compute was used. Preserve tracked files
and checkpoint new work on the authorized fork branch.
