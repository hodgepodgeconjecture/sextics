# Continuation: the displayed genus-four curve is now fully controlled

Read [the new note](norm-genus4-projective-ends.md), after
[the K3-end continuation](CONTINUATION_2026-12-01_K3_ENDS.md).
The exact HasCertificate target remains unsolved. Local residue rank
is still 54; global pole/duality/Gysin and Lean steps are unfinished.

## New exact results

The four lambda=0 projective points close in a smooth rescaling of
the old zero chart:

```
E=tau*E_old, G=tau2*G_old, H=tau5*H_old,
Q=tau6*Q_old, U=tau6*U_old, M=tau*M_old, N=tau2*N_old.
```

Their centers are indexed by the four simple roots of
c4+c3-2c2+2c-1, where c=delta/eta. The normal Jacobian numerator
reduces to a nonzero constant times
17c3+25c2-99c-152, coprime to the quartic; its denominator is also
coprime. Canonical s^-29, exact A2 exchange, form orders 14,9,15.
No new parameter component appears.

The fifth lambda=infinity point uses h=E_old, L=s_old/h,
D=tau_old*h3, with G,M,U divided by h and H,Q,N unchanged.
Center D=-2V3/(kr), G=-1/3, N=-2V/3, H=8V3/(81r5),
Q=-5V3/(81r5), M=kr/(3V2), U=8kV/(243r5).
The nonzero-D branch is selected by lambda*eta3 -> -2/3.
Normal Jacobian 97200V9r11/35, independent of finite L on h=0.
Canonical coefficient 1/(D4*h18*L29); form bounds (10,14),
(6,9),(9,15). Exchange cubic z3-3VS2z+krhLS resolves through
a crepant ordinary blowup and two exact A2 charts.

This adds a rational component h=0, whose L=infinity also closes:
epsilon=h_old*L_old3, p=1/L_old. All divided equations are
polynomial in epsilon,p, with the same unit normal Jacobian at p=0.
Only M changes, to (kr+k*epsilon*D)/(3V2). Canonical coefficient
-1/(D4*epsilon18*p24); form bounds (10,17),(6,10),(9,13).
The exchange weights (2,1,2,2) have discrepancy zero. The p chart
is A2; the epsilon chart has a smooth projective cubic cone,
Z3-3V*c2*Z+kr*d2*c, whose blowup discrepancy is -1. All 54
forms remain regular, including finite quotient charts.

Every point of the OLD genus-four curve and the FIRST added rational
component is now controlled. The SECOND component p=0 is controlled
for every finite epsilon; epsilon=infinity is the new open end.
The separate old affine-line infinity is still open.

## Next steps and saved evidence

- Continue the second new rational component at epsilon=infinity.
  Only M grows linearly there; D,G,H,Q,U,N are constant on p=0.
  Its line and norm coefficients are saved in the report. A potential
  next balance is epsilon=1/q, p=q*A, with M rescaled by q; this
  balance is an exploratory suggestion, not a verified chart.
- Resolve the separate old affine-line infinity and older elliptic
  tails' q=infinity ends; identify the extra G=0 attachment.
- Audit remote coordinate-line loci and other listed/undisplayed
  norm singularities, then the global residue/duality and target
  Gysin maps. Only a full exact target proof warrants a solve PR.

Script `norm_genus4_projective_ends.py`, report
`norm-genus4-projective-ends.json`, and replay
`norm-genus4-projective-replay.json` save exact inputs and hashes.
The note records the corrected exploratory orientation assertion.
Earlier files and (F,q,A) are unchanged; no PR/comments, paid compute,
or target-verifier run. Upstream status is as recorded in the preceding
K3-end continuation: only website-overview changes since the last
mathematical upstream audit.
