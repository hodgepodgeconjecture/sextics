# Continuation: finite coordinate-line points and the good V=0 crossing

Read [the latest note](norm-coordinate-finite-and-good-end.md), following
[the target-character checkpoint](CONTINUATION_2026-12-01_TARGET_CHARACTER.md).
The protected HasCertificate target remains unsolved.

The previous checkpoint a1173c15556742d3d943616ee6c5175f8874f8d6 gives
the local target residue dimensions 2+3+18=23 and full rank. The latest
work does not enlarge that block; it removes ambient gaps.

All 378 nodal fibers per coordinate-line component are now checked
exactly. In Q[theta]/P21, the critical-point subresultants give one
node, with unit Hessian and unit derivative along the base. The
ordinary exchange blowup is smooth there. Its 54 finite Hc=0
normalization-branch points are controlled too. The old notes' pending
finite-singular-fiber audit is therefore superseded by this result.

At V=0,Hc=+2, rescale h_old=V3*t and solve the root equation for l,
not V. The exact normal equations give a rational curve
t=r*(xi3-1)/6,M=6/(xi2+xi+1), with N=M,H=Q=0 and explicit A,B.
The normal determinant vanishes at xi=0 only because t ramifies;
using M as the free coordinate supplies a unit alternate Jacobian.

The first ordinary exchange blowup has cubic
Z3+k(lR)3+3tM(lR)Z-(tM)3. Since tM=r*(xi-1), its generic surface
is birational to P1 times z3+k*u3+3uz-1=0, hence pg=0. At xi=1,
a second ordinary cone blowup resolves the crossing with the old
coordinate-line surface. The old 54 form bounds become
(12,8),(6,3),(7,0); the new 18 have (1,-1), with their sole pole
on the intended coordinate-line divisor. No new residue block appears.

Immediate remaining points on this NEW rational component: the two
roots of xi2+xi+1 and xi=infinity. They have not been resolved. The
original V=0,Hc=-2 branch and l=infinity remain as well. Do not
repeat the finite-node work or claim the entire good endpoint fiber
is complete before its new rational component's ends are checked.

Useful next substitutions: at xi2+xi+1=0, t tends to zero while M
has a simple pole and tM remains a nonzero unit. At xi=infinity,
t has pole order three and M has zero order two. These suggest
different monomial charts; keep every original C and beta term.
All previous independent old boundary gaps and the global
residue/duality, target Gysin, and Lean stages remain.

Two new sources/reports and independent replays record the exact
calculations. Existing files and (F,q,A) were unchanged. Keep saving
checkpoints on the research branch; do not post or submit a PR
without the user's review.
