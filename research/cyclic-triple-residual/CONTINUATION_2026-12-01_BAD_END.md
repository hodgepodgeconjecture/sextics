# Continuation: both coordinate-line V=0 branches are complete

Read [the bad endpoint calculation](norm-coordinate-bad-v-end.md)
after [the weight-four continuation](CONTINUATION_2026-12-01_WEIGHT_FOUR.md).
The exact HasCertificate target remains unsolved.

The Hc=-2 branch now has a complete rational parameter curve:
M=6/(3-5xi2), t=r*xi*(3-5xi2)/6. The main normal chart has N=M2,
A=-5M3/(kr), B=5tM3/(kr2), H=M5/(2r5), Q=M6/(6r5). Projection
ramification at 5xi2=1 is repaired by eliminating t instead of M.
Absorbing t powers closes the two ends 3-5xi2=0. A free mu3 chart
with v_old=s2*v,t_old=s^-3 closes xi=infinity.

The exchange geometry is a simultaneous A2 family over this rational
curve. At the old coordinate-line crossing first blow up (t,S,z),
with discrepancy -1. The remaining (v,R,Z) singularities are A2,
with quadratic tangent -3*l8*N*v*Z and pure R-cubic k*l3*R3.
An ordinary crepant blowup resolves them in all three charts.
The two new exceptional surfaces are ruled, pg=0. At the other
ends the same A2 blowup applies directly.

All 72 forms are regular on the new components. The main bounds
after both blowups are (10,8),(4,3),(8,0) for the old three families,
and at least (2,-1) for the new eighteen, with the minus-one order
only on the intended old coordinate-line divisor. All remaining
end charts have positive v-orders. The target residue dimension
stays 23; no new block has been found.

Both V=0 branches and their new rational components are now finished.
Do not repeat these checks or retain them as open items merely because
the older notes list them. The main remaining coordinate-line end is
l=infinity. Independent old boundary gaps and completeness of the
entire polar/resolution divisor are still open.

The weight-four criterion remains conditional on that completeness.
Additional pg=0 components do not require exhaustive pole audits for
this criterion; additional positive target H2,0 blocks do. If the final
full-rank criterion applies, it excludes the norm-line route rather
than constructing a certificate. Target Gysin and Lean are not solved.

Keep existing files unchanged and checkpoint new work on the authorized
research branch. No PR or discussion post without user review.
