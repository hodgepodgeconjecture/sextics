# Resume the cyclic triple residual research

**Status:** open. The goal is a certificate for the [fixed instance](../../data/cyclic-triple-residual/instance.rec), with source $A=X_0^3Y_0^3$ and $q=1$. A solution must meet the [formal contract](../../formal/README.md). The active search is for one moving supported relation in the protected character. The fixed degree-eight search is parked. No proof in this checkpoint is a Lean solution of the protected instance.

## Starting a fresh chat

Paste this:

> Continue the cyclic-triple-residual research in the GitHub fork hodgepodgeconjecture/sextics on branch codex/cyclic-residual-currents. Read research/cyclic-triple-residual/HANDOFF.md from the latest branch head. Run the indicated next calculation, check it against the fixed target, and update the handoff with the verified result.

The live reference is the head of that branch. From a fresh checkout of the fork:

```sh
git fetch origin codex/cyclic-residual-currents
git switch --track origin/codex/cyclic-residual-currents
git rev-parse HEAD
```

For an existing checkout on the research branch, fetch and inspect `git status -sb` and `git log --left-right HEAD...origin/codex/cyclic-residual-currents` before synchronizing. A divergent checkout may contain other work. The protected instance record used here has SHA-256 `79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d`.

## Active checkpoint and next calculation

**Switch to constructing a moving relation.** The [two-parameter simplicity proof](cyclic-two-parameter-simplicity.md) reduces the fixed certificate to one nonzero generic relation anywhere in a frame of size 186. An actual family of curves dominating the specified plane, with a nonzero alternating trace on any one of the 41 first-layer labels, suffices. The proof works for other invariant polynomial families through Fermat and the fixed target if their Fermat velocities pass the same arithmetic tests. In particular a nonlinear family can have velocities different from the straight direction to the target.

**The [Veronese construction](cyclic-veronese.md) gives a positive example.** Two actual vertical motions of smooth genus-ten curves at Fermat give independent evaluations of two labels. The geometry persists on a six-parameter family containing two of the six mixed terms. It proves existence of certificates there for $T^3xy^2$ and $u^3xy^2$. The extra symmetry separates the protected source. The direct velocity $S$ fails to lift at this general seed. A different triple of velocities passes simplicity and first-order lifting, but its second direction fails a second-order test even allowing arbitrary invariant corrections.

**Next calculation.** Use the 91-row incidence matrix in the Veronese replay. Allow arbitrary invariant linear combinations in its unobstructed weights. For two velocities form all three polarized second-order errors modulo the differential, allowing independent first-order kernel corrections and invariant second-order ambient terms. The kernel weights are zero and permutations of $(0,1,5)$. No sum of two of them reaches any cokernel weight, so the free first-order corrections enter linearly. Start with weights $(2,2,2)$ and $(4,4,4)$, which also receive no kernel times admissible velocity. Require a solution over the general curve parameters with the ambient coefficients independent of those parameters. Test the surviving velocities for simplicity. A useful outcome is either compatible directions with a path to actual incidence dominance through the fixed target or an obstruction to that combination for this construction. Do not select a seed on tangent counts alone.

**Other routes.** The [line proof](cyclic-line-dimension.md) gives dimension exactly one for every component on the fixed sextic. The [conic calculation](cyclic-conic-slices.md) excludes a two-dimensional germ at all 5,292 matches in a specified sample of smooth conic reductions on paired planes at five. This is not a global exclusion for conics. The [common-denominator consequence](cyclic-two-parameter-simplicity.md#consequence-for-the-previous-octic-search) forces every degree-eight denominator moving over the new plane into the Jacobian ideal, even for mixed characters. The earlier zero-scalar theorem precludes any such limit on the proper invariant five-component chart. Isolated solutions there remain possible.

Run the new checks from the repository root with the dependencies below.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_veronese.py"
python "$d/cyclic_two_parameter_simplicity.py"
python "$d/octic_source_lift.py"
python "$d/cyclic_line_dimension.py"
python "$d/cyclic_conic_slices.py"
~~~

## Parked searches

The [common-numerator boundary replay](octic-1345-boundary-numerator.md) cuts its entire projective three-space of possible residues to $c_3=0$ and forces a pole in the reduced numerator coefficients. An explicit nonzero pole direction survives the test at **every** point of the remaining plane. Both scalar charts and every ramification index are covered.

The [larger-support calculation and replay](octic-transverse-construction.md) rules out matching each triple to a common tangential quadratic with only one exceptional coordinate, even with all transverse terms free. Twenty full-system fits yielded no candidate. The [two-exception follow-up](octic-five-component-section.md) excludes the proposed $X_2,Y_0$ construction on `12345` for every $t$. A separate calculation on the global 62 quadrics gives a finite projection of the full invariant octic locus of necessary equations, with every fiber of length at most 8,184. The `01345` chart already spans the full invariant family modulo Euler. The proper five-component chart `12345` is a useful smaller search space.

**The [finite five-component proof](octic-five-component-finite.md) excludes the entire section $q_1=q_3=0$.** A quartic fixes the second normal displacement to $\sqrt{2}\,e_{23}$ to leading order. After translation a second quartic has a unique least term. All 63 required quadrics extend from the full proper support $q_1=0$. Its joint projective locus with the common-numerator rank condition is finite, possibly empty. All candidates are isolated and have $q_3\ne0$. A separate full-support test excludes $\mathbb Q_2$ and every finite unramified extension. The earlier endpoint and mixed-order results are incorporated in the proof.

**The [full-support residue proof](octic-five-component-residues.md) leaves one line and one point at two.** In the four primitive center coordinates the only possible residues are $[a:0:c:0]$ and $[1:1:0:0]$, for any ramification and residue degree. At $ac(a+c)\ne0$ on the line the first normal is $e_{10}+e_{29}$ and the leading reduced numerator pole is uniquely specified in the proof. Separately, the original ordinary equations give a new shared cubic and an explicit 64th quadric for $t\ne0$. There are 66 independent quadrics at $t=0$.

**The [unit-center lifting calculation](octic-five-component-unit-center.md) excludes an entire neighborhood of $[1:1:0:0]$.** Normalize $a=1$ and $v(2)=1$. No candidate has all of $b-1,c,d$ divisible by two, even with arbitrarily ramified normals. The entire residue excludes ramification indices one and two. If all center corrections have valuation at least one half, a candidate needs $v(c),v(d)>1/2$ and $1/2<v(t)<3/4$. Both scalar charts were admitted in the equations.

**A second route comes from the new upstream quadric-contact proof.** Its fixed sextic differs from this target. The [three-layer calculation](fermat-three-layer-growth.md) identifies a 14-parameter invariant family through both Fermat and our fixed sextic. It verifies strict normalized growth for the opposite-prime matrices on the protected character's layers of sizes 41, 119, 26. The new two-parameter proof above handles the relation space. A supported class on a base satisfying the arithmetic tests and containing the fixed target remains missing.

**The [curve construction](cyclic-elliptic-quartics.md) produces three pencils of elliptic quartics on the fixed sextic.** The deck transformation permutes their members. All 81 smooth curves in a complete test fiber have reduced local dimension one, and the bound holds generically on their line components. At an exceptional union of four lines, a flat fourth-order deformation over the Gaussian rationals leaves the coordinate hyperplane. The protected numerator has nonzero order-three restriction on this deformation. A subsequent full local-incidence calculation gives dimension one at this singular seed as well. The entire fiber at every $β^6=-1$ is closed to a two-parameter family through these curves. The [Pfaffian orbit proof](cyclic-pfaffian-orbits.md) excludes splitting a smooth projectively normal quartic-Pfaffian curve in the proposed row grading and excludes a deck-permuted irreducible auxiliary quadric in an invariant row-graded Pfaffian representation.

**The [complete pencil elimination](cyclic-pencil-elimination.md) closes every finite complex parameter.** At infinity, precisely nine reducible quartics in the $Y_1$ pencil have local dimension two. An exact two-parameter family through them has zero protected trace. Every other member has local dimension at most one. The four-line seed from the previous checkpoint stays parked.

**The [zero-scalar exclusion and surviving graph](octic-five-component-zero-scalar.md) remove the entire Jacobian branch on proper support `12345`.** Every certificate there has $t\ne0$. With $t=1$, two exact quadratic formulas recover $q_7,q_{21}$ and three further formulas recover $q_8,q_{19},q_{20}$. This leaves 29 free denominator coordinates, with $q_3\ne0$. The original shared-numerator matrix is retained. No algebraic candidate has been recovered.

**The [five-component projection](octic-five-component-fiber.md) gives three exact monic equations on the scalar-one chart.** Fix 14 explicit linear coordinates. The next two coordinates and $q_3$ satisfy successive equations of degrees 641, 260 and 126. A separate projective projection of the same 64 quadrics has nine base parameters and fibers of length at most 3,303. The [five-direction calculation](cyclic-five-direction-growth.md) gives an explicit family through Fermat and the target with both middle ranks 119 and strict two-step growth at each fiber. It independently reproduces the newest discussion comment's 119/104 ranks for its original five monomials.

**If reopening the isolated octic search**, on the scalar-one chart, combine the 126 spanning monomials and the residual matrix with the original ordinary equations. Reduce those rows in the hidden variables, retain a single shared numerator and impose $q_3\ne0$. Look for an exact inconsistency or recover a denominator and its numerator. The minors already give finite choices over a specified base point; a univariate eliminant over the rationals is still missing. The quartic pencils and the four-line seed stay parked.

Run the following from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_pencil_elimination.py"
python "$d/cyclic_pencil_endpoints.py"
python "$d/cyclic_elliptic_quartics.py"
python "$d/cyclic_four_line_jet.py"
python "$d/cyclic_four_line_dimension.py"
python "$d/cyclic_pfaffian_orbits.py"
python "$d/fermat_three_layer_growth.py"
python "$d/cyclic_five_direction_growth.py"
python "$d/octic_five_component_unit_center.py"
python "$d/octic_five_component_residues.py"
python "$d/octic_five_component_scalar.py" --output five-component-additional.json
python "$d/octic_five_component_section.py" --output five-component-section.json
python "$d/octic_five_component_endpoints.py" five-component-section.json
python "$d/octic_five_component_mixed.py" five-component-section.json
python "$d/octic_five_component_finite.py" five-component-section.json --output five-component-affine.json
python "$d/octic_five_component_zero_scalar.py"
python "$d/octic_five_component_graph.py" five-component-affine.json five-component-additional.json --output five-component-graph.json
python "$d/octic_five_component_fiber.py" five-component-affine.json five-component-additional.json --output five-component-elimination.json --slices
```

## Earlier support checkpoints

The [component-support calculation](octic-component-support.md) concerns fully diagonal-invariant octic denominators over the complex numbers. Write $D=tD_*+V(F)$ modulo $F$. Every cubic field representing a certificate needs at least four nonzero components, and at least one entire triple $X_0,X_1,X_2$ or $Y_0,Y_1,Y_2$. In the original Euler gauge, its dyadic residue is $Q E_X$ with $Q$ a nonzero invariant quadratic. The scalar $t$ and the ordinary numerator are free in the proof. The preceding five-adic checkpoint is [15650feb](https://github.com/hodgepodgeconjecture/sextics/commit/15650febe344506ede0fbf39b8be49c19266374e).

From the repository root, with Python 3, NumPy, SciPy, SymPy, PyYAML and a C++17 compiler, replay the support theorem:

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_component_support.py"
```

The terminal quotient dimensions are zero for both unmixed triples and for $X_0,X_1,X_2,Y_2$ (872, 34, 0 in degrees 3, 4, 5). Indices $0,1,2,3,4,5$ mean $X_0,X_1,X_2,Y_0,Y_1,Y_2$. The [local length proof](octic-local-length.md) excludes the entire support `0123` over the complex numbers. Its unique possible dyadic residue is $p=e_3$. At displacement orders six and seven the chart modulo sixteen has the same additive layers $(59,5,2,0)$ and length 66. The local ring is killed by eight. This covers all ramification indices.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_local_length.py
```

The [graded quotient proof](octic-graded-support.md) excludes supports `0124`, `2345`, and `0345` over the complex numbers. Their degree-five pieces vanish at 101. **Only `1345` remains among the 15 fully invariant four-component supports.** Its components are $X_1,Y_0,Y_1,Y_2$. Five- and six-component searches remain open.

**Earlier constraints on `1345`.** Any certificate on this support needs at least three transverse components, and must satisfy the [shared-numerator equation](octic-1345-shared-numerator.md). The earlier 63 quadrics alone leave at least 41,447 dimensions in degree five, even in characteristic zero. At $t=0$ use the 66 specialized quadrics. At $t\ne0$ use the strengthened 64-quadric chart. A further 1,290-term quartic holds on both charts. It is independent of all quadratic multiples of the 64 quadrics on the nonzero chart in homogeneous degree four. The exporters below give primitive integer equations and parameter labels.

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_shared_cubic.py" --output shared-equations.json
python -u "$d/octic_shared_quartic.py" --output shared-quartic.json
```

The case with $Y_1$ tangent is excluded (dimensions 1,548, 924, 4, 0). Thus at least one of $x_{17},x_{21},x_{23},x_{24}$ is nonzero. Use these affine charts to search for actual denominators, with the shared-numerator constraints above. If continuing component elimination, the open three-transverse choices are `145` and `345` (both cubic quotient dimensions 1,818) and `134` (2,668). For example, run `octic_support_grevlex.py 1345 --allow-transverse 145 --through 6`. A field transverse on all four coordinates is also possible.

**Difference projection on `1345`.** Use the [finite difference projection and dyadic chart replay](octic-1345-difference-projection.md). For $d=L_0-L_1$ and $e=L_0-L_2$, each projective direction $[d:e]$ leaves a finite denominator fiber of length at most 1,088. The three tangential quadratics must be pairwise distinct. The family $d=aY_0^2$, $e=bX_1^2$ is empty. Eight full shared-numerator fits returned no candidate. On the nonzero-$t$ chart every dyadic lift has first normal order $0<h\le1/2$. Both anchor coefficients and $e$ vanish at order $1+h$. A divided quartic rules out the entire former $h>1/2$ branch, for all ramification indices. Its replay checks all 46,376 coefficients.

**All-index result on `1345`.** On support 1345 every dyadic candidate has **$h=1/2$ and even absolute ramification index $E\ge8$** at every place above two, for all residue degrees and both $t$ charts. The [index-six proof](octic-1345-index-six.md) forced the nonzero-$t$ interior $0<h<1/2$ to the half-weight residue $[e_{22}]$. The [joint quartic and local proof](octic-1345-joint-quartic.md) excludes every integral lift of that residue. All 29,729 leading quartics vanish there. After setting $w_{22}=1$, the Jacobian leaves 13 tangent variables. Thirty homogeneous quadrics exclude displacements below valuation $1/4$. At scale $2^{1/4}$ the next equations imply $1=0$. The local calculation also works with the 64 quadrics alone. A separate replay closes the two index-seven orders in six charts.

On the half-weight boundary, the original shared-numerator test above supersedes the earlier proposed search on $c_3=1$. If this support is revisited, the first open case has $c_3=0$ and a numerator with a pole.

## What is established

- For any degree-eight denominator that transforms by one character under all three diagonal symmetries, the correction field needs at least four nonzero components. All 100 triples in the five nontrivial characters fixed by the cyclic rotation have empty complex denominator locus. [Character-by-character proof and replay](octic-character-triples.md)

- If $X_2\mapsto\zeta_3X_2$ scales a denominator by $\zeta_3^r$ for $r=1,2$, a certificate would descend to an invariant denominator under this rotation in degree $d-r$. Thus both nontrivial cyclic classes are excluded in degree eight, including mixtures of the other symmetry characters within each class. [Cyclic descent proof](octic-cyclic-descent.md)

- For fully diagonal-invariant octics on any component support, $Z_i$ must fail to divide $V_i$ for at least two indices. All six single-exception families have zero degree-six quotient at 101. The dyadic residue preserves every coordinate hyperplane, so at least two of its tangencies have to disappear in a characteristic-zero lift. [Coordinate tangency proof and replay](octic-coordinate-tangency.md)

- Every homogeneous certificate denominator over the complex numbers has degree at least eight, including denominators mixing symmetry characters. [Unrestricted lower bound](unrestricted-septic-and-octic-section.md)
- In the invariant octic search, the first identity admits a known lift $D_*,N_*$ and cubic Jacobian adjustments. A fixed rational denominator can be tested by solving a linear system for a common numerator in the two ordinary identities. [Parametrization and fixed-denominator test](first-octic-direction.md)
- The five-adic results eliminate all support sizes at most three in the 36-coordinate residue model, all six single-component reductions and every product of an invariant quadratic with a diagonal sextic. These are restrictions over $\mathbb Q_5$. [Sparse census](octic-three-coordinate-residues.md) · [Single components](octic-single-component-residues.md) · [Diagonal products](octic-diagonal-product-residues.md)
- The cover-coefficient approach allows an independent 14-dimensional kernel adjustment. Five full two-component cover images are excluded over the complex numbers. [Cover-image calculation](octic-cover-slices.md)
- For earlier constructive work and other approaches, see the [partial current](formal-partial-current.md), the [historical research log](README.md), the [branch and discussion audit](discussion-coverage.md), and the [instance discussion](https://github.com/hodge-computer/sextics/discussions/155).

## Keeping the handoff current

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
