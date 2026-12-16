# Taylor elimination at the repeated root

Research checkpoint, 2026-11-28, prepared by OpenAI Codex for the contributor.
No global trace, rational primitive, or target Lean certificate is claimed.

In the root-at-one chart from `double-root-trace.md`, write the parameter as
\(T=1+t\). Then
\[
X_0=1+b+bt,\quad Y_0=\xi+a+at,\quad Y_1=h(1+t),\quad
Y_2=2+c+ct,\quad X_1=1,\quad Z=vt^2+rt^3.
\]
Here \(v=P+R\), \(r=R\). Use the exact decomposition
\(H=Z^2+(5/7)BZ+C\) of the fixed target. Define
\(q_j=[t^j]7H\), \(D=5B(0)\), \(E=5B'(0)\), and
\(c_j=q_j|_{v=r=0}\). The coefficient equations give
\[
q_2=c_2+Dv,\qquad q_3=c_3+Dr+Ev.
\]
On \(D\ne0\), they uniquely solve to
\[
v=-c_2/D,\qquad r=(-Dc_3+Ec_2)/D^2.
\]
The equations \(q_0,q_1\) already contain neither eliminated variable.
Substitute these expressions into \(q_4,q_5,q_6\), clearing denominators
\(D^2,D^3,D^4\), respectively. This gives five equations in
\((\xi,a,b,c,h)\) of degrees \(6,6,12,15,18\). Modulo 1009 their
term counts are 45, 43, 1000, 2925 and 6699. Export adds the equation
\(\mathrm{inv}D-1\), so denominator clearing does not introduce the
excluded \(D=0\) component into this computation.

`root_taylor_elimination.py` checks the full seven rational coefficient
identities against the existing incidence builder after translating the
parameter. It also checks the triangular identities and the original
nonsingular point modulo 13. The eliminated values there are
\(v=11,r=10\). These are exact checks of an equivalent open-chart
presentation, not a global existence argument.

The flag `--excluded-output` separately exports the original seven
translated equations together with \(D=0\) and
\(\mathrm{inv}hv-1\). This is the omitted locus among ordinary double
roots in the anchored chart. A failed search or timeout on that system
would not justify discarding it. The main system also leaves the tests
for \(h\), ordinary roots, endpoint denominators and Jacobian units for
later; a computed quotient must not be assumed to be the required trace
algebra without those checks.

## Boundary diagnostic

At prime 1009, the previously computed new-chart boundary \(h=0\) had
228 standard monomials according to the solver's basis. Adding
\(\mathrm{inv}(P+R)-1\) to its original equations gives solver output
`[1]` in about 0.12 seconds. Thus the solver reports that this boundary
has no ordinary double roots in that specialization. No independent
ideal-membership certificate or characteristic-zero lift of this output
has been extracted. In particular, this does not replace the rigorous
root-at-zero exclusion in `zero-root-exclusion.md`.

## Reproduction

From the repository root:

```sh
python3 research/cyclic-triple-residual/root_taylor_elimination.py --output /tmp/taylor.ms --excluded-output /tmp/taylor-excluded.ms
python3 research/cyclic-triple-residual/bounded_f4.py --msolve /path/to/msolve --input /tmp/taylor.ms --output /tmp/taylor-run --seconds 60 --threads 4 --memory-gib 4
python3 research/cyclic-triple-residual/bounded_f4.py --msolve /path/to/msolve --input /tmp/taylor-excluded.ms --output /tmp/taylor-excluded-run --seconds 60 --threads 2 --memory-gib 3
```

The boundary diagnostic can be reproduced by exporting
`double_root_boundary.py --stratum normalized-boundary --prime 1009`,
prepending `inv` to the variables and appending `inv*P+inv*R-1` to its
polynomials, then running ordinary F4. Native saturation is not used.
The main run timed out after 60 seconds, using 870,488 KiB peak RSS;
its matrices had reached degree 18. The excluded-chart run completed in
46.35 seconds and returned `[1]`, using 392,196 KiB peak RSS. This is an
uncertified modular solver result, not a characteristic-zero exclusion.
The compact report `root-taylor-computations.json` records these runs. Algebraic elimination here trades variables for degree; smaller
variable count alone does not establish better solver performance.

The underlying incidence and source constructions are credited in
`algebraic-curve-model.md`. This calculation uses standard Taylor expansion
and elimination of linear equations, exact symbolic checks in SymPy, and
msolve by J. Berthomieu, C. Eder and M. Safey El Din. Protected files remain
unchanged; this checkpoint is not a solution submission.
