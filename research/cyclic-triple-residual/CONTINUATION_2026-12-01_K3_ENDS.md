# Continuation: all displayed K3 parameter points now controlled

Read [the full new note](norm-k3-special-boundary.md), following
[the rank-54 checkpoint](CONTINUATION_2026-12-01_K3.md).
The exact HasCertificate target is still unsolved. The local rank
remains 54; this checkpoint closes boundary points, not the global
residue/duality or target Gysin problem.

## Checked results

The missing K3 parameter points t=-3,-2/3,infinity are now controlled
for all 54 forms. Four exact charts, including the completion of the
new rational tail, have unit normal Jacobians:

```
t=-3:          -24300*V4*r11/7
t=-2/3:         24300*V4*r10/7
t=infinity:     24300*V4*r15/7
new tail end:   24300*V4*r10/7
```

At t=-3 use h=d_old, l=l_old, E=e_old/h2, keeping t_old a normal
variable. Do not prematurely impose t_old=-3+h*J: full equations
also give l6 contributions. The normal surface is smooth here.
Canonical coefficient -E/(3V2*h2*l6); a weight-(1,2,2) exchange
blowup followed by an ordinary cubic-cone blowup has discrepancies
-2,-1. Last smooth cubic Z3-3V*c2*Z+45/14.

At t=-2/3 use h=1/d_old, l=l_old*d_old, E=e_old/d_old. Canonical
coefficient E/(3V2*h3*l6). The same two exchange blowups give smooth
cubic Z3-3V*c2*Z+5/7. The old K3 component is l=0; the new rational
component h=0 has unit normal Jacobian for every finite l.

Its infinity is smooth after p=1/l_old, epsilon=h_old*l_old2.
The canonical coefficient is E/(3V2*epsilon3), no p pole. An ordinary
cubic-cone blowup has discrepancy -1 and smooth exceptional cubic.
This closes the entire new rational component without another tail.

At t_old=infinity use h=1/t_old, E=e_old*t_old, and normal variable
t=d_old. The selected center has E=-7r,t=r,M=r/(3V2),N=0.
One weight-(1,2,2) blowup gives smooth cubic Z3-3V*c2*Z+k*r3.

After all discrepancies, the two old families and new family have:

```
t=-3, (l,h):       (18,8), (8,3), (-1,0)
t=-2/3, (l,h):     (18,14), (8,7), (-1,0)
t=infinity, l:     18, 8, -1
new tail infinity: 14, 7, 0
```

The only pole is the new forms' intended simple K3 pole. The note
extends the invariant-monomial quotient argument to this single
logarithmic divisor; no other polar ray is introduced.

The NEW 18 forms also pass all TWELVE previously controlled special
chart types: R0 infinity; four old toric bridges; the first finite
pole; both cubic-cover elliptic-tail charts; R3 zero; the ninth-root
crossing; X1,Y0 zero/finite genus-four charts; genus-34 zero points.
The ninth-root crossing has final orders (2,-1), the same intended
K3 pole. Every prior endpoint exclusion persists.

## Files and next work

`norm_k3_parameter_ends.py` and `norm_k3_special_poles.py` replay the
checks. Their JSON reports and `norm-k3-special-replay.json` bind the
protected target, dependencies, source hashes, and independent runs.
Old tracked files are unchanged. No PR/comments or paid compute.

Upstream was rechecked at 4dfd1653330c27d36a15239a4f9139790530a116.
Since the previously inspected 087bf472ac9aa8cd20792f8b646c1de1962266de,
the only changes are the website's general project overview in
assets/app.js and index.html. There is no new mathematical machinery
or change to this target in that comparison. The research branch was
not merged with those unrelated website changes.

Still open: rational-elliptic tails at q=infinity; the extra G=0
attachment; four old genus-four lambda=0 infinity points; the fifth
lambda=infinity point; old affine-line infinity; remote coordinate-line
loci met by the t=-3 and new-tail-end charts; other listed special
loci; possible undisplayed norm singularities. These charts do not
classify remote points of a coordinate-line branch merely because
they control its intersection with an exceptional component.

After those local/global issues, the complete residue/duality map and
the separate target Gysin calculation remain, followed by Lean. The
18 K3 surfaces still contract under any lift to the fixed sextic point;
their pg=1 and the local rank54 are not a target-certificate conclusion.
