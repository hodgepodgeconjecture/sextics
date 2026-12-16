# Continuation: upstream rebased, coordinate-infinity K3 attachments closed

Read [the upstream review](upstream-four-plus-two-review.md) and
[the new attachment proof](norm-coordinate-k3-attachments.md).
The fixed HasCertificate target is still unsolved.

The branch has been rebased on upstream 6cb048d, preserving every
existing research file. The original history is saved on
codex/backup-cyclic-before-upstream-6cb048d. The new accepted
four-plus-two-residual proof contributes a useful shared Cech--de Rham
and Kunneth library, but its four-plus-two suspension and 48-dimensional
two-level simplicity theorem do not directly apply to this sextic.

The entire displayed coordinate-infinity K3 conic now has local
attachment models:

- The four I1 fibers are smooth points of the total surface, hence
  of its ambient threefold. The cubic restricted to R-Z-1=0 has
  resultant 41553/343 with its derivative; lambda'(N) is a unit there.
- N=0,p=0: retain the exact Fermat root d and rescale A,B,N by p.
  The normal Jacobian is a unit. The full transverse exchange is D4,
  with weighted leading binary cubic +15p^2/d^5. Resolving adds ruled
  surfaces. This includes the eta=0 end of the adjacent Fermat locus.
- WN^2=5,p=infinity: p_old=v^-2,e_old=ve,A_old=A/v,M_old=M/v.
  Do not omit the rescaling of A,M. The cover is norm-smooth and its
  central cubic smooth. The involution fixes four points with ambient
  quotient type 1/2(1,1,1), resolved by rational surfaces.
- N=infinity,p=0: the balance p_old=p e^3 gives a constant elliptic
  tail at lambda=-3 over a rational p-line. Its finite p chart has
  unit normal Jacobian. Its p=infinity bridge has p_old=p^3,e_old=ep;
  the order-three quotient is transverse A2 along that elliptic curve,
  adding two ruled surfaces. Both overlaps are exact.

The K3 remains pointwise fixed by gamma=(2,4,2,4,4,0), which acts on
the protected residue with weight four modulo six. All newly added
surfaces are rational or ruled. Thus this entire local completion
adds no target H2,0. The known target residue block remains 23, and
the weight-four criterion permits arbitrary poles on these new
target-free components. The script and fresh-process replay check
original-polynomial identities, not Lean theorems.

Remaining work is independent of this completed conic: old affine-line
infinity; older rational-elliptic tails at q=infinity and their extra
G=0 attachment; other special Fermat endpoints (rho=0,y=0); and a
global classification including every polar divisor. Reconcile the
older continuation files against these completions before attempting
to claim that the 23-dimensional block is exhaustive.

A positive result still needs a nonzero supported target class from
some correspondence. A successful completion of the present norm-line
test would exclude that particular route, not prove HasCertificate.
Do not describe the remaining work as just packaging or Lean syntax.

Continue adding checkpoints on the contributor branch. No public
discussion posts, human replies, or PRs without user review. No paid
compute is needed for the current exact local calculations.
