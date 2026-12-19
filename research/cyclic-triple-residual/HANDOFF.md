# Resume the cyclic triple residual research

**Status:** open. The goal is a certificate for the [fixed instance](../../data/cyclic-triple-residual/instance.rec), with source $A=X_0^3Y_0^3$ and $q=1$. A solution must meet the [formal contract](../../formal/README.md). The active search is for one supported relation in either of two characters, now directly on this fixed fourfold. The fixed degree-eight search is parked. No proof in this checkpoint is a Lean solution of the protected instance.

The [single-support argument](cyclic-prym-single.md) shows that any contributing prime divisor supports all 67 directions. The [residue test](cyclic-prym-cm.md#one-fixed-numerator-suffices) needs only one fixed dual class. The [one-parameter reduction](cyclic-prym-line.md) remains useful for a construction varying in the common mixed coefficient. No qualifying primitive or support pairing has been found. Earlier exclusions concern the specified families and hypotheses.

## Starting a fresh chat

Copy this prompt into a new or persistent session.

> Continue the cyclic-triple-residual research in the GitHub fork hodgepodgeconjecture/sextics on branch codex/cyclic-residual-currents. Read research/cyclic-triple-residual/HANDOFF.md at the latest branch head through the active checkpoint and its verification section. Follow the working instructions there. Start with the first unresolved calculation. Keep working through tractable cases, verify each result, and checkpoint the evidence and the next step on this branch. Keep the protected instance fixed.

The [live handoff](https://github.com/hodgepodgeconjecture/sextics/blob/codex/cyclic-residual-currents/research/cyclic-triple-residual/HANDOFF.md) follows the research branch. Old commit links are snapshots. If a viewer truncates this file, read the first 100 lines and open the linked notes individually. Sections under “Earlier checkpoints” are history. The active section takes priority over older next steps.

### Working across sessions

1. On each restart, check the branch head, working tree, [contributor instructions](../../AGENTS.md) and protected checksum. Inspect unfinished work and any running calculation before starting another copy. Use the repository to recover context even when earlier chat messages are unavailable.
2. Work in batches with a specific question and a way to check the answer. Track the hypotheses, exact case labels, field and acceptance test. After closing a case, advance to the next one without waiting for a routine decision. If a route stalls, record the obstruction and try another test that could change the conclusion.
3. At a meaningful result or before an interruption, update the active section. Save the proof note and replay together. For a partial run give the last verified case, remaining range, input files, exact restart command and expected output. Check that committed files suffice from a clean checkout. Preserve other work on the branch and verify the remote commit after saving.
4. Separate exact finite checks, geometric arguments awaiting review and conjectures. Report what changed, what remains open and the verified commit. Use concise milestone updates. The goal remains a certificate, so reassess whether each new exclusion helps find a moving relation.

From an empty workspace use the research branch directly. With a GitHub reader, specify the branch as the file reference. The default branch may have different content.

~~~sh
git clone --single-branch --branch codex/cyclic-residual-currents https://github.com/hodgepodgeconjecture/sextics.git
cd sextics
git rev-parse HEAD
git status -sb
sha256sum data/cyclic-triple-residual/instance.rec
~~~

For an existing checkout on the research branch, fetch and inspect `git status -sb` and `git log --left-right HEAD...origin/codex/cyclic-residual-currents` before synchronizing. A divergent checkout may contain other work. The protected record has SHA-256 `79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d`.

### Research priorities across restarts

The priority is a **construction**. Start from the accepted [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`. Study the moving geometric relation, propagation by coefficient differentiation, universal exactness and specialization. A structural existence proof can suffice even when expanding the denominator is impractical.

Work on the full [wave equation (8)](cyclic-prym-wave.md#the-moving-term), including the third-order adjoints and genuinely moving poles beyond the two-point cancellation. Seek an enlarged family with a relation that propagates and specializes to the fixed instance. Look for a geometric interpretation, correspondence, symmetry, differential system or existence theorem that could supply the relation. Alternate theory with small exact experiments. Reassess whether each step increases the ability to construct a certificate. Use exclusions when they give substantial structure, narrow the unrestricted problem or directly inform a construction. Avoid proceeding through higher degrees by default. Preserve the existing privacy, authorization, verification and resource limits across restarts.

## Active checkpoint and next calculation

**[One missing direction among surface periods](cyclic-prym-surface-period.md).** For review, the [surface correspondence condition](cyclic-prym-surface-trace.md#the-test) is equivalent to the two determinants in (2) for a pair of moving polynomials. Differentiate a single holomorphic two-form on their smooth section in one direction. Seek corank one, with the last column from $u^3x^3$ restoring full rank. The missing rational line gives a divisor. A Lefschetz pencil inside the motion proves necessity for this route. We give complete nonzero traces on three comparison families with four mixed terms each, and support of all 416 sign classes in the family with opposite sixth roots. At the protected member the earlier [plane family](cyclic-prym-contact-matrix.md#a-lift-over-the-protected-plane-family) cannot give any of its three traces, even after arbitrary finite base change. Other cuts are open. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Use the new positive models to design moving cuts that keep an algebraic part visible to (3) as the omitted terms return. In the first row use $U=u^3,W=w^3,p=uw$ with $UW=p^3$. At zero coefficient of $U(T^3+vxy)$ the two squares $(U\pm W)^2$ lead to degree-one del Pezzo surfaces after a plane cut. Look for a replacement through [the quartic pairs](cyclic-quartic-pairs.md), including a moving cut or a correspondence. Check the full trace after any auxiliary cover. Also try direct constructions of the missing line in (2), retaining the [full wave test](cyclic-prym-wave-moment.md).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_surface_period.py
~~~

Use Python 3.10 or later with SymPy and PyYAML. Expect surface rank 16, fourfold ranks 48, 320, 48, and determinant residues 9 and 787 modulo 1009 from the two rational Taylor calculations. The global trace, rank criterion, monodromy, propagation and specialization require mathematical review.

## Earlier checkpoint on the matrix for a complete contact sum

**[A two by two matrix for the full contact sum](cyclic-prym-contact-matrix.md).** For review, the surface correspondence route is equivalent to (1). On the inverse image of a moving spatial complete intersection, find a matrix of homogeneous forms of equal degree with determinant zero. The linear term of the column line at $T=0$ measures the whole residue sum in a one-dimensional quotient. There is an exact Fermat solution. On the protected member degree ten works **modulo $T^7$** with the three prospective quadratic evaluations independent. Releasing earlier choices removes nine order-six obstructions by nine quadrics. Scaling on a cover makes all three candidate outputs holomorphic. The rank-one identity on the complete surface is missing. The example of 30 and six contacts at the end shows a separate actual cancellation. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Seek an actual matrix via (2), the three equations on the spatial double cover. Try to realize the linear contact by a divisor class on a moving surface. The class must survive variation of the two parameters. Test this requirement via restriction of its first Chern class to the contact curve and differentiation of the surface periods. Allow the two spatial cuts to move beyond the illustrative plane family. Use the three probe evaluations to guide a construction, and retain the [full wave test](cyclic-prym-wave-moment.md). Avoid treating a lift to any fixed smaller order as a solution.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_contact_matrix.py
~~~

Use Python 3.10 or later with SymPy, PyYAML and python-flint 0.9. Expect the protected evaluations $1,s,t$, the Fermat identities, ranks $6,12,20,21$ and Hilbert function $1,9,36,84,126,126,84,36,9,1,0$. The algebraic lift over the function field, equivalence and trace arguments are mathematical results for review.

## Earlier checkpoint on horizontal lifts through prescribed finite orders

**[Horizontal jets for all 67 contacts](cyclic-prym-horizontal-jets.md).** For review, on the protected member the ratio $r=T/T'$ gives an explicit contact formula (8) including every partner, one double pole and three simple poles. For any $N\ge2$ we construct a section of degree $(N+2)(5N+12)$ with 67 independent vectors of holomorphic two-forms on the four smooth central surfaces. They extend as absolute closed two-forms through order $N$. Formula (10) transports the prescribed coefficients through ramification. Pairing with their local conjugates gives a positive definite sum after including all sheets. The chosen smooth completion has **zero** global trace. No test class from a single global two-form has been found. The protected certificate remains open.

### Next calculation

Seek one global two-form with nonzero pairing in (8). A concrete idea is to replace (9) by transport to a fixed surface via an algebraic correspondence. Check that the full trace back does not annihilate the chosen class. Preserving the entire plane projection in (9) risks cancellation when the two covers of the plane are independent, so allow the plane to move. An alternative is a singular completion with nonzero fixed part in the [period test](cyclic-prym-polar-period.md). Retain the [full wave test](cyclic-prym-wave-moment.md). Increasing the local order alone is insufficient.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_horizontal_jets.py
~~~

Use Python 3.10 or later with SymPy, PyYAML and python-flint 0.9. Expect rational Hermite congruences, series of order six modulo 1009, ranks 56 and 67 on 216 rows. The all-order bounds with varying degree, Hodge and contact arguments require mathematical review.

## Earlier checkpoint on polar periods

**[A constant period on a polar pencil](cyclic-prym-polar-period.md).** For review, on a proposed prime $F=D=0$ use the full surface $F=D=F_{a-sb}=0$ for two general constant directions $a,b$. The residue with numerator $u^3x^3D_{a-sb}$ contributes precisely when its minimal Picard–Fuchs equation has the constant solution one. In a sufficiently ample pencil on a resolution a single auxiliary residue generates the varying part by differentiation. Appending the 67 protected columns gives rank gain zero or 67. On the ratio pencil $[T:T']$ with complementary root use (6)–(8), taking the leading coefficient of an affine period for a double pole. All tests include the complete trace. The Fermat join gives a nonzero answer on all 100 products of cubics. The protected certificate is open.

### Next calculation

Try to realize a nonzero constant period by a spatial motion over the ratio pencil. At $r=T/T'=0$ use $M=r^3e^6$, $L=-(1+r^3)e^3$. One constructive target is a family of surfaces over $r$ with a horizontal holomorphic two-form specializing to the $j=1$ coefficient (6) divided by $dr$, nonzero there. This would give the pairing by positivity. Look also for algebraic mechanisms on the polar pencil using the one auxiliary column. A nonzero two-form on a moving surface alone does not suffice. Keep the [wave tests](cyclic-prym-wave-moment.md) in play.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_polar_period.py
~~~

Use Python 3.10 or later with SymPy and PyYAML. Expect 36 plus 67 independent columns, the two complementary roots and a degree-five trace retaining 30 labels on the Fermat join. The geometric and period arguments require mathematical review.

## Earlier checkpoint on three fibers

**[Three fibers and one coefficient](cyclic-prym-three-fibers.md).** For review, the protected test is equivalent to a mismatch of two canonical extensions on a threefold over $h^6-t^6=4s^6$. Use $M=e^6s^6$, $L=e^3h^3$. Both extensions exist by Kollár injectivity. Formula (6) identifies the two components of the obstruction with the two full cubic covers. After pushforward against a two-form with the indicated torsion twist, read just $s h^5t^2$ or $s^5h^2t^2$. Formula (9) identifies the dual with restrictions to a general surface fiber. The two coefficient functionals are nonzero on the model spaces. The prescribed protected output is still open.

### Next calculation

Use $j=1$, $Q=vx$ or $uw$, $Q'=0$ in (3). Construct a threefold over this curve or its étale cover with a fixed part over the pencil, starting from the spatial determinant motion at $s=0$. Another useful base after taking both roots is $[a:b]=[T:T']$, giving $M=a^3b^3 e^6$, $L=-(a^3+b^3)e^3$. Investigate lifting a contribution in this family and transporting one moving relation to the [full wave equation](cyclic-prym-wave.md#the-moving-term). Keep the complete pushforward in (7).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_three_fibers.py
~~~

Use Python 3.10 or later with SymPy and PyYAML. Expect 22 independent inputs and ranks 38, 39 and 48, 49 for both signs. The geometric comparison, extensions and Serre duality arguments require mathematical review.

## Earlier checkpoint on complementary pairs

**[A quadratic return and one spatial trace](cyclic-prym-complementary-pair.md).** For review, pair $T$ with each root $T'$ of $T'^3=-L-T^3$. Returning both points for all three partners acts by three on every contact probe. This works through ramification. The surface route is equivalent to finding a curve on the fixed Fano fourfold $b^3=M$ with a section $t$ of $t^3-3bt+L=0$ and one nonzero residue sum (5). The threefold criterion (2) is equivalent to existence of a certificate.

All five probes singled out below have independent complete returns for the comparison member. For moving sums $a$ and products $q$ with a determinant or two products, (7) reduces the full matrix test to one spatial coefficient. An actual Fermat family with a different probe checks this against the eight-slot determinant including its normalization. The protected certificate remains open.

### Next calculation

Use (5) and (7) to construct a varying pair with nonzero trace retaining $kT^3uwy$. Try a surface of curves on $b^3=M$ on which to split the cubic, using the spatial determinant or another correspondence. Seek a deformation of the positive comparison example allowing the curves themselves to vary away from $T=c v$. Alternatively transfer the weighted section to [wave equation (8)](cyclic-prym-wave.md#the-moving-term) with moving poles, keeping the full adjoints.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_complementary_pair.py
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_family.py
~~~

Use Python 3.10 or later, SymPy, NumPy and python-flint 0.9. Expect full determinant values 805, 565, 132 and the comparison checks below. The geometric arguments require mathematical review.

## Earlier checkpoint on the 38-coefficient family

**[A surface on a 38-coefficient family](cyclic-prym-spatial-family.md).** For review, deleting just $kT^3uwy$ gives actual surface motions detecting all 32 invariant top classes for the extra spatial symmetry. These include $u^3x^3$. Differentiation and specialization give divisor support of all 168 invariant primitive directions throughout the smooth comparison family. Formula (2) also tests varying hyperplanes.

In the direction of the missing term, multiplication on the 32 classes has rank 27. On the other five the natural continuations have an explicit derivative (5) and five independent middle symbols at the next step. The protected member is outside the comparison family. Its certificate remains open.

### Next calculation

Work on the five probes in (4)–(5), especially $Tuw$, or realize a different moving divisor beyond $T=c v$. Track the full trace using both pencils below. Try to absorb the transverse derivative using a correspondence with moving poles as in the [full wave equation](cyclic-prym-wave.md#the-moving-term). A promising alternative is to split the cubic cover on the determinant curves via a second spatial equation.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_family.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. Expect diagonal block determinant 2 at 13 and ranks 255 increasing by 27 and five at both primes. The propagation and specialization arguments need mathematical review.

## Earlier checkpoint on the spatial pencil

**[Pencil of spatial sections](cyclic-prym-spatial-pencil.md).** For review, the two invariant holomorphic three-forms generate all 96 invariant directions on $T=c v$ under differentiation. The Gysin projection of a threefold factors through the fixed part of the surface sections. A contributing map needs a quotient $V(1)$ there. A positive test uses the $x$-volume on the branch, the spatial velocity and one restricted class, with a scheme version at singular fibers.

In particular any curve family in this pencil has zero protected trace, including integrations of the two speeds that preserve the spectral support. The infinitesimal result below still holds. The protected certificate remains open.

### Next calculation

Construct a family with both $T/v$ and [$u/w$](cyclic-prym-transverse.md#a-condition-on-a-supporting-threefold) nonconstant on the contributing curve. Look for a moving pencil on which one can use the spatial determinant correspondence, or an enlargement with a propagating relation. Test the sum over the entire fiber in the fixed part. Compare the [commuting pencils](cyclic-prym-commuting-pencils.md), [wave equation](cyclic-prym-wave.md#the-moving-term) and [enlarged family](cyclic-prym-cubic-locus.md).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_pencil.py
~~~

Use Python 3.10 or later, NumPy, SciPy and python-flint 0.9. Expect both reductions to agree, with determinants 939, 1023 and 10822. The cohomological arguments require mathematical review.

## Earlier checkpoint on two speeds

**[Two normal speeds](cyclic-prym-spatial-branches.md).** For review, a quartic chosen by a 19-row linear system and two branches with speeds $v,\omega v$ give a third-order lift of all thirteen protected infinitesimal trace directions along the spatial determinant curve. The common cube absorbs the old obstruction. The difference $1-\omega$ survives the full alternating trace. The spatial square can be solved algebraically to all orders.

There is a separate commutator condition. At order four its coefficient for this jet cannot be removed even by general matrix corrections. Thus we still need actual motions on the fourfold. Neither the surface nor the protected certificate has been obtained.

### Next calculation

Try to make the relative normal action commute with the spatial family. Allow earlier changes to the jet, additional summands and a moving spectral equation. Test the two off-diagonal equations together with the ordinary trace. Compare [equation (8)](cyclic-prym-wave.md#the-moving-term) and the [enlarged family](cyclic-prym-cubic-locus.md).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_branches.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. The second program uses the first and gives the minor 7 with quartic coefficients $12,10,1,2$. The lifting and trace arguments require mathematical review.

## Earlier checkpoint on the spatial determinant curve

**[Spatial determinant curve](cyclic-prym-spatial-determinant.md).** For review, on $T=0$ an actual determinant curve supplies the invariant 32-dimensional part of degree three for the two spatial symmetries. The supported projector specializes across the smooth 17-coefficient family. Pairing with $T=t v$ gives the full **infinitesimal** alternating trace $vT(2T^3+L)P$ up to a nonzero factor. It detects all thirteen spatial sextic probes of weight $(3,0)$ as the curve varies, including $u^3x^3$.

This time the mixed matrix expression reaches the protected sector. The normal motion is only through order two. For this determinant presentation the term $v^3uwy$ obstructs continuation on $T=t v$ in order three. Along the whole curve the only common first-order displacements of the two symmetry-breaking weights are in the Jacobian ideal. No actual surface or protected certificate follows yet.

### Next calculation

Use the spatial correspondence to construct a second motion with more freedom than a scalar translate of the hyperplane. Test changes of the normal endomorphism and motions on a covering divisor, or transfer the relation directly to the [wave equation](cyclic-prym-wave.md#the-moving-term). Keep the full alternating trace as the detector. Compare the [enlarged family](cyclic-prym-cubic-locus.md) and the deformation method below.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_spatial_determinant.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. Expect the four stacked ranks $16,13,11,11$ and the independent degree-20 ranks $613,614$. The geometric proof requires review.

## Earlier checkpoint on full matrix lifts

**[Full quaternion matrix](cyclic-prym-quaternion-lifts.md).** At the specified point of the protected member the invariant, rotation-fixed matrix problem has seven tangent parameters after changes of bases. For review, the Atiyah class obstruction pairing bounds the remaining local equations by two. The four original motions lie on an actual component of dimension at least five. Every additional direction increases the complete trace rank from five to at least six at ordinary points. This is still in $W$.

The full matrix allows an extra ambient velocity outside the cubic pullbacks. In sector $P_1$ the codimension of liftable velocities is four instead of five. The gain is first-order. The [enlarged family construction](cyclic-prym-quaternion.md#preserving-a-contributing-plane-on-an-enlarged-family) and the [normal bundle criterion](cyclic-prym-bundle-lifts.md) still need a contributing surface in the correct family. The protected pair $V$ and the certificate remain open.

### Next calculation

Use right multiplication and the trace pairing to integrate motions beyond the norm formula. Try to identify the additional parameters geometrically, to obtain a common transverse ambient displacement on a contributing surface, or to force it by an obstruction-space bound. In particular test motions for which the residual obstruction classes pair trivially with the right multiplications. Compare the [wave equation](cyclic-prym-wave.md#the-moving-term).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_quaternion.py
python3 -B research/cyclic-triple-residual/cyclic_prym_quaternion_lifts.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. The second replay uses the first module. Expect the six rows of the even term table and final ranks $7,5,3$ modulo five. The deformation, dimension and trace comparisons require independent review.

## Earlier checkpoint on the quaternion norm

**[Quaternion norm](cyclic-prym-quaternion.md).** For review, four actual motions at the protected member have five independent full traces in the rotation-fixed summand $W$. The sixth pair keeps the rank-three quadric fixed and contributes zero. Any other tangent plane works in this slice. For such a plane there is an enlarged family of dimension at least 59 carrying both infinitesimal motions and the nonzero matrix test. It leaves the cubic pullbacks and admits the propagation argument. Actual surfaces with the member fixed on that enlarged family are still missing.

### Next calculation

Keep the nonzero pair and allow the **full graded matrix equations** to lift away from the rotation-fixed construction. In the endomorphism complex, try first reducing modulo $Y,f,g,h,i$ using the five Koszul directions. This leaves the commutator and anticommutator with the four by four quaternion matrix. Check regularity, the lift of compatible motions and the actual trace. Compare [finite normal lifts](cyclic-prym-bundle-lifts.md) and [the full wave problem](cyclic-prym-wave.md#the-moving-term). The protected pair $V$ and the certificate remain open.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_quaternion.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. Expect Jacobian ranks $49,22,10$, slice determinant one and trace minor three modulo five. The geometric proof and the transfer need independent review.

## Earlier checkpoint on normal bundle lifts

**[Finite normal lifts](cyclic-prym-bundle-lifts.md).** For review, the surface route is equivalent to finding an ACM bundle on the spatial sextic with a finite lift and nonzero Serre pairing (1). Only the first normal derivative enters the pairing. Simple bundles require lifts just through order six. For a simple bundle other than a line bundle a chosen fifth lift determines the last coefficient of the sextic uniquely.

The Clifford example lifts through order three at the protected coefficients. At this jet there is a rank-four $vx$ form on the first-order motions, which vanishes on imposing even the scalar part of order two. The open problem is to keep a **nonzero complete trace on the fixed member**.

### Next calculation

Try a coupled quadratic form in two variables with a third square times its discriminant, allowing the Gram matrix of the binary form to vary independently. Seek a motion in a family large enough for [propagation](cyclic-prym-cubic-locus.md), or a normal lift with two contributing motions along the prescribed last coefficient. Compare the [commuting pencils](cyclic-prym-commuting-pencils.md) and the [full wave equation](cyclic-prym-wave.md#the-moving-term).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_bundle_lifts.py
~~~

Use Python 3.10 or later and python-flint 0.9. Expect norm coefficient $-2800/390513$, 14 terms at order four, projected dimensions $145,95,90$ and $vx$ ranks $8,4,0$ over the rationals. The geometric equivalence and comparison with the physical trace need independent review.

## Earlier checkpoint on commuting pencils

**[Commuting pencils](cyclic-prym-commuting-pencils.md).** For review, any successful surface correspondence can be sought as four commuting linear matrix pencils on the sextic, with the nonzero ordinary trace (2) over $T=0$. Conversely this suffices. The test permits arbitrary size and ramification. For distinct boundary points the off-diagonal terms can change the higher equations while keeping the first trace. After solving through order five, each connected block has one last scalar to kill.

The constructed size-five block passes through the fixed fourfold. The sum is nonzero on the two-parameter contact space, where the last scalar varies. For the motions inside the fixed member all five terms are nonzero but cancel. A Fermat example has nonzero complete trace for two motions on one fixed comparison member. The general fixed-member construction is open.

### Next calculation

Seek a component with two contributing motions in the **zero fiber** of the last scalar. Use the explicit off-diagonal equations (3) and the boundary sum (4). Try allowing movement of the presentation beyond plane curves, or extending bundles from the hyperplane with a normal deformation. Compare the [unframed surface test](cyclic-prym-surface-trace.md), [closed weights](cyclic-prym-normal-weights.md) and [full wave equation](cyclic-prym-wave.md#the-moving-term).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_commuting_pencils.py
~~~

Use Python 3.10 or later and python-flint 0.9. Expect Jacobian determinant 28, scalar differential $(30,33)$, gradient rank 66, interpolation determinant 5, contact sum 15 and fixed-member sum 0 modulo 37. The geometric arguments and transfer need independent review.

## Earlier checkpoint on the discriminant sum

**[A rational trace on the discriminant](cyclic-prym-surface-trace.md).** For review, a surface parametrizing a successful family of curves in $X$ is equivalent to a point on a sextic twist over a curve of weighted lines, with nonzero ordinary trace (1). The parameters of the surface are allowed to be algebraic over the field of lines. All extra covers of the generic curve can be removed. Equivalently one can seek an algebraic period for a specified relative one-form. This suffices for the protected certificate. The converse from general divisor support is open.

On the fixed member the discriminant terms in (3) give 26 independent coefficients on one germ. The sum over all branches can still vanish. A separate exact example has nonzero trace and shows how additional moving poles enter after duplication.

### Next calculation

Construct a point with nonzero **total** trace. Use the three sums (3) and (4) to try to retain a contribution at a distinguished moving branch. In particular look for a family on which the section specializes at a controlled set of points, with the other points related by symmetry or a trace identity. Keep the [closed weight construction](cyclic-prym-normal-weights.md) and [full wave problem](cyclic-prym-wave.md#the-moving-term) available for use beyond surface sources.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_surface_trace.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Expect evaluation determinant 8, Jacobian determinant 16, rank 26 in order six with minor 9, and the four entries $(-3,6,3,-6)/5$ on the separate example. The geometric, period and lifting arguments need independent review.

## Earlier checkpoint on four critical values

**[Four critical values](cyclic-prym-critical-marks.md) and [closed weights in normal coordinates](cyclic-prym-normal-weights.md).** For review, the conjugate cubics on a weighted line give four genuinely moving elliptic points. The new equations are a symmetric matrix contraction and a double divergence in three algebraic coordinates. Allowing a change of just the fourth mark over finite extensions and finite sums gives an equivalent test for the full certificate. With the four specified marks the sum of forms can match all 26 compact inputs exactly, including after the ordering trace. Two diagonal corrections give closedness through Taylor degree four at a specified branch. The scalar restriction fails, and global closedness remains open.

A compact example has a nonzero trace using the fourth mark, where the first three cannot work. It uses an inverse character on a surface and a moving elliptic sum. This example is separate from the protected member.

### Next calculation

Seek this surface contribution on the protected frame or an enlargement. Use the diagonal identity (5) of the normal coordinate note to construct a globally closed correction. In particular try a fourth mark that separates after passing to a surface and a curve, or use the full symmetric matrix. Aim for an identity of functions that propagates, since a finite Taylor block alone does not give a certificate. Keep the [full wave problem](cyclic-prym-wave.md#the-moving-term) and [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_critical_marks.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Expect determinants 8 and 9, critical values 2, 5, 16, 13, Hessian determinant 4 and ranks 26, 26, 35 with correction determinant 7. The geometric, cohomological and lifting arguments need independent review.

## Earlier checkpoint on paths and pairings

**[Paths between the labels in a paired elliptic trace](cyclic-prym-mark-paths.md).** For review, with locally quasi-finite evaluations, distinct curves and the full sum over independent point and line rotations, the paired matrix is positive semidefinite on an arbitrary incidence graph. Dimension forces a path in each nonzero mixed pairing. This still applies after cutting by sums of marks if one uses the entire general fiber. For a fourfold the only remaining zero-norm test beyond identities comes from a nondominant evaluation. This explains why the [nonzero return of moving differences](cyclic-prym-elliptic-steps.md) does not settle support.

### Next calculation

Seek a **correlated** moving relation. Try the two weighted lines on the same spatial line with cubics $Z$ and $-Z-L$ and use the transition of their two frames, including singular or split choices of a mark. Look for a nonzero pairing on one distinguished component. Keep the [traced differential operators](cyclic-prym-elliptic-hessian.md), the [full wave problem](cyclic-prym-wave.md#the-moving-term) and the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_mark_paths.py
~~~

Use Python 3.10 or later. The last two phase counts are 534 and 16000 with 12 and 0 surviving patterns. The script checks finite examples. The general dimension, cohomology and positivity arguments require independent review.

## Earlier checkpoint on successive moves

**[Successive moves and nonzero returns of differences](cyclic-prym-elliptic-steps.md).** For review, move four times and choose a fifth line through the endpoint. The translated evaluation minus the original one gives four mutually orthogonal contributions with strictly positive degree coefficients after the paired compact return on all of $V$. This uses the full sum over re-framings. Pairing a single difference with the original gives zero. With three steps the correction (5) has zero self-pairing, and proving it nonzero in cohomology would suffice. This is still open.

### Next calculation

Study the partial transpose for successive lines with correlated marks. Determine when the frame phases and the equalities at the common points reduce it to a sum of norms. Look for an incidence breaking this reduction or a nontrivial equality case. Retain the [traced differential operators](cyclic-prym-elliptic-hessian.md), the [full wave problem](cyclic-prym-wave.md#the-moving-term) and the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_steps.py
~~~

Use Python 3.10 or later with python-flint 0.9. Expect direction minors 1, 2, 1, 1, 12 and mark minors 12, 11, 12, 6, 7 modulo 13. The geometric and compact arguments need independent review.

## Earlier checkpoint on the elliptic Hessian

**[Ten elliptic traces generate every rational divergence](cyclic-prym-elliptic-hessian.md).** For review, the full trace of second derivatives along elliptic curves through a variable point recovers the entire Hessian of one connection. Curvature gives back the differential. By adjunction the ten images give exactly the rational divergences. Equation (6) is equivalent to the [full wave test](cyclic-prym-wave.md#the-moving-term). For one traced representative of $vx$ all linear spatial multiples are simultaneously exact. The next three powers give three different kinds of elliptic contributions. The starting primitive remains open.

### Next calculation

Use **successive** elliptic moves with a new choice of line at the moving point. Test dominance of four moves, compute how the compact test returns under an independent translation at the fourth step, and look for a nonzero correction from a prefix of the chain. Also try to match the [moment ratios](cyclic-prym-wave-powers.md) in the full trace using powers on different lines or different marks. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_hessian.py
~~~

Use Python 3.10 or later, NumPy and python-flint 0.9. Expect ten-row determinants 147 and 573 and individual determinants 808, 616, 560 and 183, 88, 989 modulo 1009. The geometric, field and family arguments need independent review.

## Earlier checkpoint on two opposite motions

**[Two opposite motions on a family of dimension 72](cyclic-prym-seventy-pair.md).** For review, a 72-dimensional irreducible family in the 92-dimensional invariant space contains the 49-dimensional rotation-fixed system in its closure. It escapes the cubic pullbacks. There are two opposite infinitesimal motions with nonzero invariant trace that lift through the mixed term. Both pure quadratic terms fail at the general presentation on this branch. The displacement of the fourfold itself is algebraic. The [preceding construction](cyclic-prym-seventy.md) supplies actual motions for all 70 rotation-fixed directions.

### Next calculation

Seek actual relations. Take the cubic covering $T^3=Z-k(u^3+uyw+vxy)/2$ on the double cover used in the 70-direction construction. Look for a family where the inverse images split over a normalization and a nonconstant weight distinguishes them after full trace. Compare with the [moving poles](cyclic-prym-wave-first-order.md) where the missing step is a compact contribution. Keep the [original wave problem](cyclic-prym-wave.md#the-moving-term) and the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_seventy_pair.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Expect ranks 92, 59, 60, 87, 60, 59, trace ranks 321 and 322, quadric rank 11, joint rank 138 and two ranks 62. The dimension, lifting and trace arguments need independent review.

## Earlier checkpoint on seventy directions

**[Seventy directions from eight cubics](cyclic-prym-seventy.md).** For review, at the fixed member we smooth a singular presentation by breaking the order-six symmetry of the cubics. The sextic stays fixed. At each of two points of the resulting family the alternating traces of actual motions span 35 dimensions. Together they give the full 70-dimensional rotation-fixed $(1,3)$ part, including all 13 directions in $W$ after averaging. The construction also works for a general rotation-fixed sextic. The protected directions still require breaking the rotation of $T$.

### Next calculation

Test a common displacement $T H_5$ along a smaller surface of the new presentations. For $T^2 H_4$, lifting both points forces an infinitesimal coordinate change. Seek a single actual surface with useful trace off the [cubic locus](cyclic-prym-cubic-locus.md). Keep the [constructive priority](#research-priorities-across-restarts), the [original wave problem](cyclic-prym-wave.md#the-moving-term) and the [first-order system with moving poles](cyclic-prym-wave-first-order.md) below. A compact contribution after the physical return is still needed in that approach.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_seventy.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Expect differential ranks 49, 37, 39, 45, 38, 37 and final ranks 201, 235, 471, 40, 75. The lifting and trace arguments need independent review.

## Earlier checkpoint on the first-order system

**[A first-order system with moving poles](cyclic-prym-wave-first-order.md).** For review, in the new genus-ten family an invertible commutator reduces the full proper correction to two first-order operators on ten functions each. Equations (4),(5) retain arbitrary moving poles. Logarithmic weights give **twelve independent classes modulo all proper corrections**. They descend through all eleven companions, and four survive in each nontrivial rotation character. This calculation concerns the new proper curve quotient. It uses iterated residues and lines on sextic surfaces. Those same residues vanish on the compact target, so the examples by themselves cannot give the protected certificate.

### Next calculation

Seek weights with a compact contribution, keeping the new commutator and [return over all companions](cyclic-prym-wave-elliptic-pairs.md#a-single-weighted-moment-after-the-return). Compare two graphs with matching specializations at the line flags. Use absolute logarithmic differentials to track the other moving corrections when the graphs are compared. Pure products of logarithmic derivatives have a weight issue in a comparison with a compact class. Look for two-forms on proper models in a construction where the weight varies across the three roots. Keep the [constructive strategy](#research-priorities-across-restarts) and [original wave problem](cyclic-prym-wave.md#the-moving-term).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_first_order.py
~~~

Use Python 3.10 or later with python-flint 0.9. Expect a ten-vector beginning with 94 and ending in 39, determinants 67, 8, 9, 31 and six smooth tests with 36 quadratics. The operator and geometric proofs need independent review.

## Earlier checkpoint on two elliptic points

**[Two points on one elliptic curve](cyclic-prym-wave-elliptic-pairs.md).** For review, the full problem has a test on a family of genus-ten curves. Move the second point on a plane cubic, solve a 55 by 55 system and differentiate once. The new representative (7) has a holomorphic last factor. Its ordinary field trace over all eleven companion points gives twelve times the starting residue class. A single further weighted moment of the specified forms detects all 67 inputs, with determinant 17 modulo 101. This proves nonvanishing of the traced **representatives**. The multiplier is proved before the last weighting. There is no nonvanishing claim for their field classes and no supporting divisor yet.

### Next calculation

Construct a moving relation for (11) of the new note. Test the third point on the same elliptic curve and a third-kind differential on the genus-ten fiber. Account for the movement of all the points before taking (9). In particular seek weights varying across the three cubic roots. Continue the [constructive strategy](#research-priorities-across-restarts), retaining the [full wave test](cyclic-prym-wave.md#the-moving-term), [summed trace](cyclic-prym-wave-summed.md) and [first normal order](cyclic-prym-wave-mellin.md#the-test).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_elliptic_pairs.py
~~~

Use Python 3.10 or later with python-flint 0.9. Expect 24 simple branch points, two sequences of ranks ending in 67, protected values 54, 69, 3 and rank and determinant 67, 17. The general mathematical arguments need independent review.

## Earlier checkpoint on one Mellin moment

**[One moment and a congruence](cyclic-prym-wave-mellin.md).** For review, a single moment identity propagates all positive powers by shifts in six auxiliary variables. There is an explicit parametrization of its entire kernel. A first-order congruence on the original sextic completes an equivalent test for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). The slope $S$ can always be chosen in the pure sixth powers along four directions. The conversion to and from a rational field primitive is direct. A product of 432 translates on the protected member gives all the moment identities and the order-zero part of the congruence. The first-order error is nonzero and the protected problem remains open.

### Next calculation

Use the free coefficients in (7),(8) of the new test to correct the first-order error of (11). In particular try the three directions preserving the two extreme coefficients up to scale in the Laurent variable of weight one, and compare them with the relative calculation on the resulting cubic. Keep the [constructive strategy](#research-priorities-across-restarts), full physical projection, [summed trace](cyclic-prym-wave-summed.md) and [18-position calculation](cyclic-prym-wave-one-trace.md). Formal propagation on its own omits the critical first-order test.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_mellin.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect counts 67 and 432, nine propagated sums, the mixed coefficients $9,0,8,5,8,9$, four pairs of ranks ending in $1155,210$, and five inverse checks ending in $462,341,793,366$. The general algebraic arguments need independent review.

## Earlier checkpoint on the summed trace

**[Polynomial moments after the full trace](cyclic-prym-wave-summed.md).** For review, cancellation is allowed between all poles of a rational generating function. Only its initial class has to come from compact cohomology. **Algebraicity** of the series of classes suffices, even if they are nonzero in every other degree. The proof uses a tuple in a single Gauss–Manin system and then a differential of the third kind. There are tests directly on the wave cover and in the original six variables. A pair of conjugate sheets works in the elliptic example while each separate sheet retains a holomorphic obstruction. A scaling gives the required formal identities on the protected sextic but fails at parameter infinity, carrying the entire original class there. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Seek a rational generating function with a genuine cancellation between its poles. Try a homogeneous Mellin calculation with all six mixed monomials. Use the Cartan identity (10) to organize the equations and keep the coefficient at infinity, including its first normal derivative. Another possibility is a rational motion whose excess terms have algebraic generating series in cohomology. Retain the [constructive strategy](#research-priorities-across-restarts), full physical projection and the [18-position calculation](cyclic-prym-wave-one-trace.md).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_summed.py
~~~

Use Python 3.10 or later with SymPy. Expect checks of two conjugate poles, 17 moments, 17 residues, three parameter values and scaling coefficients $0,9,8,5,8,9$ with both endpoints. The mixed Hodge and residue arguments need independent review.

## Earlier checkpoint on polynomial moments

**[A polynomial moment test](cyclic-prym-wave-powers.md).** For review, a constant-coefficient recurrence for the powers of any nonconstant rational function times a compact top class forces the starting class to vanish in the field. There is a finite propagation test and a monodromy rank criterion. On the [wave curve](cyclic-prym-wave-one-polynomial.md) it suffices to kill all positive powers of $F$ times **one** corrected target. Each calculation can use just polynomial numerators on the curve. Matching two ratios does this on a product of elliptic curves. On the protected member any finite block can be killed by changing the correction, so a propagation argument is essential. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Seek a matching pair of recurrences or a shift identity for one fixed representative on the protected member. Allow functions other than the polynomial $F$ for sufficiency. Try a shape variable and the twist, or two functions on an enlarged family. Keep the [constructive strategy](#research-priorities-across-restarts) and the [18-position calculation](cyclic-prym-wave-one-trace.md).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_powers.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect two matching ratios and the seven rows of the table, with determinant 611 and next constant 83 for the block of length ten. The mixed Hodge proof needs independent review.

## Earlier checkpoint on a single polynomial

**[One polynomial for the full wave equation](cyclic-prym-wave-one-polynomial.md).** Test (4) uses $F=1+Qg$ for the monic discriminant $Q$. For review it is equivalent to field exactness, with the full adjoints included. A single $g=u^6+x-1$ gives a linear evolution solving the exact divergence and the physical moments $0,0,1/9$ over a completion in **any one** of $x,z,a$. The 18 positions span all 30 proper correction entries including the elliptic direction.

**[Rational closed weights](cyclic-prym-wave-one-trace.md).** On those positions the projected class can survive the full trace modulo all adjoints while the projected moments are exact and the scalar error is rational and vanishes to arbitrary prescribed order on several $z$ planes. The logarithmic seed leaves the class noncompact at every order. A rational or algebraic solution of the exact equation is missing. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Change the class. Work with the new linear evolution or the unrestricted polynomial identity. Seek a rational state by moving the coefficients of $g$, using a geometric family or exploiting relations among the direction matrices. The open determinant permits motion. More exact corrections of the same logarithmic seed alone cannot succeed. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_one_polynomial.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect determinants 56, 962, 314 and 139, 383, 982, all 30 primitive entries and the separated logarithmic pole. The script checks the divergence before cancellation and the 18-position moments by direct trace. The field reduction, evolution and approximation proofs are for review.

## Earlier checkpoint on rational traces

**[Rational traces on the wave curve](cyclic-prym-wave-rational-traces.md).** Over $\overline{\mathbb C(x,a)}(z)$ the primitive part of the Jacobian up to isogeny on rational points is generated over the sixth-root field by the boundary elliptic point. For review, the result removes every common closed weight on a trace by a logarithmic derivative and the full adjoints. All five absolute tests vanish on unweighted traces. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Keep the varying part of the weights over the $z$-line. Seek a compact contribution to the full physical trace by pairing different sheets with holomorphic forms on a moving cover. Exploit the elliptic boundary product and look for a propagating relation in a larger family. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_rational_traces.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect the pair and infinity identities, ranks 20 and 5 twice, then rank 96 including 87 exact columns. The geometric argument needs independent review.

## Earlier checkpoint on the physical boundary product

**[The physical boundary product](cyclic-prym-wave-base-factor.md).** The boundary volume factors as an elliptic differential times a holomorphic differential on $L^6=a^4(1+4a)^5(1+ak^2)^2$. Twelve positions give the full physical $1/9$ trace and both residue patterns with holomorphic mixed coefficients. The chosen elliptic parameter gives 218 compact surface forms, but this space has no horizontal combination. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Preserve this boundary product and vary the interior motion. Seek a geometric way to make the surface form horizontal or to obtain a compact two-form directly. An elliptic summand vanishing at infinity can change the motion without changing the limiting product. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_base_factor.py
~~~

Use Python 3.10 or later with SymPy, python-flint 0.9, NumPy, PyYAML and Singular 4.4. Expect the factor and interpolation identities, 16 facets, 79 smooth face systems, 218 forms and first derivative rank 436. The geometric arguments are for review.

## Earlier checkpoint on reciprocal triples

**[Moving reciprocal triples](cyclic-prym-wave-reciprocal-triples.md).** Collinearity in $(u,1/W)$ transfers a compact input with multiplier 168. Equal $W$ forces vanishing for the 43 triples by restriction to small boundary surfaces and four critical points. A moving reciprocal line supplies exactly the missing velocity. The formal lift with zero tangential restriction realizes all five tests and six residues at the critical points, and field correction works for the same general motion. No global holomorphic extension has been proved. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Use the second velocity for a global construction. Seek a lift of the mixed terms over the complete boundary, or a special moving reciprocal line carrying a compact class. The formal solutions show how to avoid using an impossible tangential restriction. Retain the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_reciprocal_triples.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect ranks five and four at all four critical points. The geometric and formal arguments are for review.

## Earlier checkpoint on simultaneous interpolation

**[Simultaneous interpolation at infinity](cyclic-prym-wave-triple-boundary.md).** Common closed meromorphic weights on the 43 triples now realize all six prescribed residues and the five absolute tests together after the physical trace, regular over general points of $x=\infty$. Formal solutions are regular along a complete genus-13 curve for general $q$ in a rescaled normal coordinate. Exact corrections can retain a nonzero class of noncompact origin. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

At critical values of $F=0$ over $q$, try using a nonzero restriction of the two-form to $s=0$ and the normal derivative of the elliptic map. Study extension over these fibers and then whether the local solution can come from a compact model. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triple_boundary.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect exact slope and logarithmic sums, ranks 15, 4 and 12, and the pole check at 66 and 67. The formal and geometric arguments are for review.

## Earlier checkpoint on the triple ranks

**[One relation on triples](cyclic-prym-wave-triple-rank.md).** The equal-$W$ triples span 24 tensor and 26 primitive directions. The differential $\eta\wedge d\log R$ explains the whole defect. The wave symbol completes the primitive map and the deformation $W_i=W_*+\kappa u_i^2$ recovers all 27 tensor directions. We can now use triples with a common interpolation coefficient for the non-exact input and every adjoint correction. Exact weights can set all five absolute tests simultaneously. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Seek a compact contribution on a special threefold of triples. Use the common elliptic plane line as a map to a surface. The contact expression for the moment singles out the component of the two-form along its curve fibers. Alternatively vary the interpolation coefficient and study the special fibers with new two-forms. A meromorphic match of the five tests alone cannot settle the remaining scalar. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triple_rank.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect ranks 24 and 26, annihilator rank three, wave pairing 364 and first derivative rank three. The geometric and connection arguments are for review.

## Earlier checkpoint on the three-point correspondence

**[Collinear triples](cyclic-prym-wave-triples.md).** The general correspondence preserves the physical trace with multiplier 96. For the 43 equal-$W$ choices there are closed algebraic weights with moments $0,0,1/9$ and nonzero class after the full trace and all adjoints. The distinction is essential. A logarithmic seed with a pole gives the nonzero class. Exact meromorphic corrections set the moments. The pole of the seed proves this class lies outside the compact image, so the [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### Next calculation

Use the [wedge map](cyclic-prym-wave-wedge.md) on the 43 triples to determine how much of the full system can be prescribed. At $(x,z,a)=(2,3,1)$ modulo 1009 the exploratory rank is 26 of 27, with the wave symbol completing it. Recheck with the shape scalings and use this for all five absolute tests. For compact input vary the interpolation condition on $W$ or seek a relation on the threefold of triples. Keep the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_triples.py
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect factor degree 43, contact 143, sixth power 66, pole test 530 and rank eight. The correspondence and Hodge arguments are for review.

## Earlier checkpoint on elliptic addition

**[Adding elliptic points](cyclic-prym-wave-addition.md).** The point now moves in $x,z,a$. The displayed form gives $1/9$ after the entire physical trace and is regular on smooth proper models of the general surfaces at fixed elliptic point. For **any** prescription $\Phi$ of an elliptic point over a finite base cover, a smooth fiber of the proper fourfold map $p-\Phi$ contributes zero for every compact input. A successful translation must be exceptional. The surface calculation alone therefore leaves the [protected problem](../../data/cyclic-triple-residual/instance.rec) open.

### Next construction

Arrange a split special fiber. Look for a moving family on the wave cover in which a proper surface supplies a two-form and the components give different weighted sums of $u^2$. Test that trace first, with parity and all the scale choices retained. Another route is to arrange a singular fiber with new degree two classes and test the Gysin image there. Continue the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_addition.py
~~~

Use Python 3.10 or later with SymPy, python-flint 0.9 and Singular 4.4 on `PATH`. Expect moment $1/9$, the fixed $z$ checks and 19 facets with 120 smooth systems at fixed $x$. The $a$ slice also uses the tripling replay below. The geometric arguments are for review.

## Earlier checkpoint on levels over the a-line

**[A pencil for arbitrary levels over the a-line](cyclic-prym-wave-level-pencil.md).** The full compact problem for any number of levels $\lambda$ algebraic over $\mathbb C(a)$ reduces to two scaling relations, both with zero moment. This uses all $z$ dependence permitted by compactness. The argument includes the adjoints and arbitrary pole orders there. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Move the elliptic point in both directions. In the [tripling construction](cyclic-prym-wave-tripling.md) add a second point with $U=z$ and a constant translation. The extra term $dz/V_z$ in the elliptic differential preserves the trace with the displayed two-form. Use the sum point as the new surface parameter for the invariant cycle criterion. Check compactness by restricting first at fixed $a$, then at fixed $z$ using the fact that the cubic changes by a multiple of a square. Continue the [constructive strategy](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_level_pencil.py
~~~

Use Python 3.10 or later with python-flint 0.9, SymPy and NumPy. Expect dimensions $124,149$, ranks $953,396$ and stacked ranks ending at 286. The field and geometric arguments are for review.

## Earlier checkpoint on compact surface forms

**[Tripling and compact surface forms](cyclic-prym-wave-tripling.md).** A single rational level gives the exact physical moment $1/9$ with twelve moving positions. Formula (4) is holomorphic on the compact surfaces at fixed general $a$. There are 25 independent choices in (5), also regular on proper models of the two limiting equations at the twist divisors. The lift to a compact threefold would follow from horizontality (7). For this level, (8) precludes that lift within the 25 directions with coefficients algebraic in $a$ alone. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Find a surface form on the fixed part with nonzero physical moment. Start by allowing all $z$ dependence permitted by compactness. Use the algebraic tangencies to write the equation for the surface coefficients. For general $\lambda(a)$ its dependence on $\lambda_a$ is affine if one prescribes $f_a$. Use this to look for a relation between the two motions or to design a different fibration with a constant part. The [elliptic cover](cyclic-prym-wave-ramified.md) and the [strategic guidance](#research-priorities-across-restarts) remain useful.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_tripling.py
~~~

Use Python 3.10 or later with python-flint 0.9, SymPy, NumPy, PyYAML and Singular 4.4 on `PATH`. Expect the two determinants $958,741$ modulo $1009$ and face system counts $86,52,74$. The geometric arguments are for review.

## Earlier checkpoint on ramified levels

**[Ramified motion at the two twist divisors](cyclic-prym-wave-ramified.md).** Use the elliptic curve $y^3-y=4b^3$ to cancel both fractional exponents. The 31-level construction works through both divisors. Two more levels from elliptic translations give rational weights with exact physical trace $1/9$ and closedness to any prescribed order there, with the weights and levels allowed to vary with the order. The 37 critical levels from the preceding calculation cannot work over the field, by the boundary condition (3) with node regularity and the compact image argument. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Use the isomorphism of the elliptic base change with the curve in the moment test. Study the moving levels from the group law and the periods of the complete curves. Try to obtain a global two-form giving (10), or a rational solution of (2) and (8). Check what variation in $z$ this requires. The exact matching of (8) near the divisors uses only the invariant differential and the 31 independent directions of motion. A new construction must address closedness over the field. Preserve the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_ramified.py
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy and SymPy. Expect joint determinants $521,156$ and nodal determinant $256$ modulo $1009$. The geometric proof is for review.

## Earlier checkpoint on all critical levels

**[Moving poles at all 37 critical levels](cyclic-prym-wave-nodal.md).** Use the fixed rational plane denominator of degree 444. Regular weights on the complete normalized curves give the exact physical moment $1/9$ after full trace with closedness through order 886 at the center. Alternatively match all projected outputs exactly with closedness through order 29. Allowing logarithmic poles on the two branches of the nodes gives an actual solution for each of the 26 targets over a spatial completion with this same rational denominator. Over the field the remaining test (13) is a top de Rham class of a flat connection of rank at most 47,973. The [protected problem](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Find the part of the connection reached by the targets. Compare it with the relative periods of the [resolved plane](cyclic-prym-wave-slopes.md) with the nodal curves removed. The extra logarithmic terms give 37 inputs with rank 31 after the physical sum. Use the trace equation and the 900 remaining equations together. Seek an actual rational construction with the same denominator, or a geometric replacement for this connection. The [surface and ribbon](cyclic-prym-ribbon.md) give a separate approach. Follow the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_nodal.py
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy and SymPy. Expect regular ranks $28,868,888$, determinant $483$ and filtered ranks $918,925$. The proof and connection construction are for mathematical review.

## Earlier checkpoint on the surface and its first thickening

**[The surface and its first thickening](cyclic-prym-ribbon.md).** If the surface moves with the sextic, the pairing on the surface is zero. One can still get a nonzero pairing by obstructing its **normal line**. Formula (2) gives the exact test on the ribbon, with a quotient independent of the chosen motion. On the split join a surface can stay fixed, with the one missing product recovered on the first thickening. On the [protected member](../../data/cyclic-triple-residual/instance.rec) a pencil on a smooth surface gives a nonzero obstruction to the prescribed variation even modulo every motion of the surface. The local threefold fails to extend to order two. The protected problem is open.

### First constructive step

Try an auxiliary surface as for (3) of the new note, keeping the test with $A$ vanishing on the proposed surface. In the split example the factor $l_1^2l_2^2$ comes from the two endpoint curves. Look for the corresponding structure over the two plane triples on the protected polynomial, using its even binary equation. A smooth complete intersection pencil inside the fourfold alone cannot give the construction through all orders. Keep the [nonzero rational moment after full trace](cyclic-prym-wave-reconstruct.md) as the benchmark for constructing **closed** weights on the [wave side](cyclic-prym-wave.md#the-moving-term). Follow the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_ribbon.py
~~~

Use Python 3.10 or later with SymPy. Expect split dimensions $100,1,0$ and protected ranks $5,6$. The formal, cohomological and geometric arguments are for review.

## Earlier checkpoint on lifting from the residual surface

**[Three lifting tests on a residual surface](cyclic-prym-link.md).** Start from $Z$ in a complete intersection $Z\cup W$ on the actual fourfold. A section of a twist of $2K_Z$ gives three first-order tests. Two obstructions must vanish and the third must survive multiplication by $u^3x^3$. Then the construction produces an algebraic divisor singular along $W$ with nonzero support pairing. The related calculation with curves works on a split model retaining $u^3T^3$. At the protected coefficients the 67 interpolation tests can be independent before the lift. That lift fails in the displayed example. The [protected problem](../../data/cyclic-triple-residual/instance.rec) is open.

### First constructive step

Seek a surface with $H^1$ in positive twists. Try a union meeting along a curve with nonextendible sections, or use residual intersections to engineer the cohomology. For equal degrees use the alternating map after (2) of the new note to select the two equations. In parallel with this geometric approach keep the [nonzero complete rational moment](cyclic-prym-wave-reconstruct.md) as a benchmark for the [wave construction](cyclic-prym-wave.md#the-moving-term). The goal there is closed weights giving the compact output. Follow the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_link.py
~~~

Use Python 3.10 or later with python-flint. Expect the split and protected checks and ranks $6,41,108$ at both primes. The lifting and duality arguments are for review.

## Earlier checkpoint on two conjugate levels

**[Recovering the weights of two moving levels](cyclic-prym-wave-reconstruct.md).** On the protected coefficients an explicit conjugate pair allows algebraic matching and an **exact second moment** of $1/9$ in the usual units, with all 24 moving positions, sixth-root sheets and parity included. The forms are regular on the complete curves over a spatial open. Closedness is missing. At the chosen center eight independent targets allow matching through order two and closedness through order one. The next order rules out every nonzero target for this pair. Under the hypotheses in the note even compact weights on finite covers would have to pass the test. The [protected instance](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Choose levels by geometry. Seek a built-in transport of the elliptic mark or a singular level with a simpler normalization. In the smooth case try to prescribe the levels so the 26 targets satisfy the consistency conditions identically. When the order-two matrix has full column rank, the order-three solve in the field automatically reconstructs algebraic weights. Alternatively change the geometry of the support using the [surface criterion](cyclic-prym-surface.md). Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_reconstruct.py"
~~~

Use Python 3.10 or later with python-flint, SymPy, NumPy and PyYAML. Expect the ranks $31,143,318,530$ before adjoining the targets, then $31,143,336,556$ with them, and the two independent leading coefficients. The geometry and the reconstruction argument are for review.

## Earlier checkpoint on a surface criterion

**[A surface and one normal direction](cyclic-prym-surface.md).** The certificate has a first-order test with cohomology vanishings, allowing an auxiliary factor for necessity. In the fourfold itself seek a locally complete intersection surface with line subbundle $B$ of its normal bundle satisfying positivity, the subbundle condition in that note and $H^1(kB)=0$ for $k\ge3$. The trace must survive in the dual of $H^1(B)$. The auxiliary version works on a blowup at 900 points in the Fermat example, where $H^1(B)$ has dimension 128, the pairing has rank 100 and one trace for $u^3x^3$ is $1/518400$ up to sign. The [protected instance](../../data/cyclic-triple-residual/instance.rec) is open.

### First constructive step

Try surfaces meeting along a special curve on the fixed fourfold. Determine the first-order compatibility on their common curve and how the total trace arises from both components. Seek a geometry permitting the vanishing test, or apply (6) in the note to the [elliptic problem](cyclic-prym-wave-moment.md). Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_curve_test.py"
python3 -B "$d/cyclic_prym_surface.py"
~~~

Use Python 3.10 or later. Expect the grid, dimensions and trace above. The geometry and formal arguments are for review.

## Earlier checkpoint on the positive curve

**[Positive normal bundle with a finite continuation test](cyclic-prym-positive-curve.md).** Changing the quotient at one point keeps the nonzero Serre trace of $u^3x^3$ on the degree-34 curve. Now continuation forces an algebraic image. On this same curve we get **every order through 126**. There is no free choice in an individual continuation past order 506. This does not prove that the obstructions vanish. The degree bound is 104811 and the explicit sufficient contact length is about $1.56$ times $10^{23}$. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.

### First constructive step

Look for a structural continuation across the higher obstructions in (3), or directly for an algebraic branch with the specified first derivative. One route is to control the interaction of the first corrections with the higher ones using the extension (1) of that note. A different idea is to use the pencil $y,T$ normal to the Fermat surface and to let the curve break into components in a degeneration. The [elliptic trace and wave problem](cyclic-prym-wave-moment.md) is still a priority. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_formal_curve.py"
python3 -B "$d/cyclic_prym_positive_curve.py"
~~~

Use Python 3.10 or later with PyYAML and SymPy. For $n=6$ expect genus 128, degree bound 104811 and sufficient length 156397958112070944251011. The sheaf and analytic arguments are for review.

## Earlier checkpoint on a formal hypersurface along a curve

**[A nonzero trace on a curve and all formal orders](cyclic-prym-formal-curve.md).** At $k=5/7$ there is a smooth degree-34 genus-128 curve and a formal hypersurface along it whose determinant pairing detects the **original** numerator $u^3x^3$. The construction uses two lines in the fixed Fermat surface $T=y=0$. Their ambient obstructions cancel on seven quadrics while their source traces add on $ux$. An elementary modification on the curve kills the higher gluing obstructions. The trace here is the Serre trace along the curve. It still requires an algebraic image to give a support and a nonzero physical trace in the [wave equation](cyclic-prym-wave-moment.md). The protected certificate is open.

### First constructive step

Seek one algebraic equation for the branch, allowing other branches. In particular try extending the crossings in the slice $T=y=0$ over a double surface. Or arrange a positive normal bundle along the curve and control the new obstructions, so that dimension growth on the formal image forces the equation. A third route uses a surface family of curves in the field of [marked roots](cyclic-prym-root-lines.md) carrying a point on the elliptic curve $U^3=C+h^2$ with nonzero trace of the frame form to the elliptic parameter. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_formal_curve.py
~~~

Use Python 3.10 or later with PyYAML and SymPy. Expect ranks 7, 3, 4 and the trace on the line pair multiplied by 36 equal to $2r^2-1$. The formal gluing and implication of algebraization are mathematical arguments for review.

## Earlier checkpoint on conics at two roots

**[Two elliptic tails at different fixed points](cyclic-prym-conic-roots.md).** On a second smoothing the whole leading conic calculation is determined by one explicit rational two-form on a pair of lines. The sum over all 119 choices for the second line gives a two-form on a single marked line field. The three derivatives stay independent after this trace. This is an intermediate calculation. Closed weights giving a **supported physical trace on the sextic** are still needed. The protected certificate is open.

### First constructive step

Seek a correction to (8) of that note. For scalar correction (9) ask for a homogeneous rational first integral of the mean-subtracted direction field, with a check for holomorphicity and a compact period. One can change the field direction as well. A different way to construct a two-form is to find an elliptic quotient on the generic curve of a surface fibration of a frame space, then compute the fiber trace of the frame top form. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_roots.py
~~~

Use Python 3.10 or later, NumPy, PyYAML, SymPy and python-flint 0.9.0. Expect direction minor 2, endpoints $9,11$ and trace minor 9 at 13. The geometric and differential arguments are for review.

## Earlier checkpoint on specialization to line pairs

**[Specialization to two distinct framed lines](cyclic-prym-conic-collision.md).** Two rotated collisions recover both compact period coefficients. Either an ordinary conic cylinder contributes, or the compact endpoint is exactly twice the point evaluation and the only needed collision terms in (1) are pairs of lines through the same point with the same elliptic mark. The two frame periods on each pair agree in compact cohomology. We give a smoothable example with a nonzero sum of relative forms. The **constant period** needed for support is still open.

### First constructive step

Use (7) on the explicit threefold of pairs, allowing two-forms intrinsic to it. Seek a constant period after the cubic base change, or construct a new moving mark for the [two-mark test (8)](cyclic-prym-conic-marks.md#a-top-form-with-two-one-form-slots). A degree-four return and a pointwise nonzero two-form do not yet supply the protected contribution from degree two. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_collision.py
~~~

Use Python 3.10 or later with python-flint. Expect minors $6,8$, volumes $1,7$ and sum $(5,7,2)$ at 11. The geometric and cohomological arguments are for review.

## Earlier checkpoint on two moving conic marks

**[Two moving conic marks](cyclic-prym-conic-marks.md).** The new correspondence (6) has a strictly positive return on the protected pair after tracing both moving sheets back to the physical sextic, including compactification. This is a degree-four input. The **supported contribution from degree two is still needed**. There are three independent residue rows at an étale witness. Both marked evaluations dominate the fixed fourfold. We obtain an equivalent test (8) using a holomorphic two-form and two one-forms on a cover. In the field version the forms may be closed with arbitrary poles and one needs a sum identity in cohomology. The protected certificate remains open.

### First constructive step

Take the two one-forms already supplied. Seek a nonzero invariant period in (9) on the surface of conics with both branch values prescribed. Try the diagonal of the two marks, where the double cover of a line can break into two lines with a common point. Track both signs and the full physical trace. Alternatively try a new moving mark in (8) or an algebraic relation for the [logarithmic cofactor](cyclic-prym-two-logs.md). Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_conic_marks.py
~~~

Use Python 3.10 or later with python-flint. Expect minors $5,10$ and the matrix with rows $(4,7),(8,7),(2,5)$ at 11. The geometric, cohomological and arithmetic arguments are for review.

## Earlier checkpoint on two logarithms

**[Two logarithms or one cofactor](cyclic-prym-two-logs.md).** The elliptic formula now has the full nonlinear graph correction. On the original graph two rational divergence-free fields and two scalar equalities give an equivalent certificate test (3). With exact input forms, (5) cancels one equality automatically. A second equivalent equation (8) uses one logarithm with a freely chosen moving graph and a field tangent to $M/L^2$. Its correction (9) preserves prescribed closed residues and removes the graph pole from the output. All rational poles of the unknown fields are allowed. The nonzero example has a different density. The protected certificate is open.

### First constructive step

The constructive priority is a **nonzero contribution after the full physical trace**. Use (8) to design a moving logarithm and a cofactor, keeping the tangent field available. Try lifting a closed residue on a contributing component through (9), or generating a universal relation that can propagate and specialize. The two fixed hyperplane logarithms of (3) would need further poles in the fields. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_two_logs.py"
~~~

Use Python 3.10 or later with SymPy. Expect the line and connection identities, determinant $2115/784$, two moving quartics, rank eight and the cofactor example. The field and Hodge arguments are for review.

### Review of the earlier square section

The [two-direction test](cyclic-prym-wave-square-weights.md) supplied by `hodgepodgeconjecture` is confirmed for the shared weight in [the earlier square calculation](#earlier-checkpoint-on-a-square-plus-a-constant). Tangency to $E$ and either cubic leaves exactly two dimensions in each case. The two planes have zero intersection. The local constant-moment identities stand, but no common holomorphic weight gives it on this center cover. Separate weights remain open. The earlier next steps there are historical. Keep the current constructive priority above.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_wave_square_weights.py
~~~

Expect two rational ranks 72 and joint rank 74 with minor $3617$ modulo $10007$. Use SymPy and python-flint.

## Earlier checkpoint on elliptic inversion

**[An elliptic kernel and local inversion](cyclic-prym-radon.md).** On the actual graph, two explicit maps to a fixed elliptic curve recover the two sextic residue coefficients. On a line the same form separates completely as (4). At either ordinary tangency the whole local vanishing period of the physical surface form can be reconstructed by (5)–(8). There is an explicit rational critical section on the coefficient line. The amplitude uses a spatial period and its algebraicity is unknown. No protected certificate yet.

### First constructive step

Use (3) over the physical graph with the full compact adjoints and moving poles. Investigate a family of line transforms (4) whose moving boundary can supply a relation on the nonlinear graph. The discrepancy between a tangent line and the moving graph matters. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_radon.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. Expect the elliptic pullbacks, critical section, kernel and four amplitude rows. The geometric and analytic arguments are for review.

## Earlier checkpoint on the point and line transform

**[Point and line transform and matching singular values](cyclic-prym-flag.md).** The exact finite-order fits below have a global limit. The holomorphic weights with $dt_i$ on their own marking have zero protected geometric projection by the earlier transverse result. The new test (3) also rules out an algebraic scalar match for the polynomial branches, even allowing the quadratic adjoint and exact correcting pairs. The full adjoints and other weights are still available. The protected certificate is open.

### First constructive step

Use (10) to match the moving branches to critical values of $p,q$ of the actual spatial family. Study how the translation formula (6) can be adapted to distinct weight and position parameters. Seek a geometric transform or relation using all adjoints. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_flag.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. Expect the transform identities and the two disjoint critical schemes of lengths 125 and 108 at each prime. The geometric argument is for review.

## Earlier checkpoint on finite-order matching

**[An elliptic addition law for moving endpoints](cyclic-prym-elliptic-endpoint.md).** A fixed elliptic curve couples two holomorphic pairs. A third, exact pair makes the unwanted coefficient vanish identically for any generating function in (6). One algebraic solution of (7) would suffice. Formula (8) gives a local linear equation with an inverse. For every finite order there is an algebraic construction matching the protected scalar through that order. This gives no single algebraic solution for all orders. The physical trace and certificate remain open.

The point and line test above supersedes the proposal to seek algebraicity for this choice of branches.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_elliptic_endpoint.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. Expect scalar `-16352/12303` in the inverse pair example, then 35 coefficients with constants 435 and 748 on the protected branches at the two primes. The period interpretation, local inverse and general finite-order construction are for review.

## Earlier checkpoint on the first two flat derivatives

**[A constant map through two derivatives](cyclic-prym-surface-flat.md).** A translated twist of the surface of moving weights admits a split match to both protected filtrations through quadratic order on the original line. The maps are constant in complex flat coordinates. The third span has dimension 244, exceeding the limit 224 for this specific family. Equations (6)–(9) give a rank-three connection and the transport of residues at any order. The protected certificate is open.

### First constructive step

Return to the full wave equation. Try to obtain a persistent geometric relation from its cubic and the moving weights. Use the rank-three transport or a convolution interpretation to choose motions intrinsically tied to the protected coefficients. Look for a trace that survives projection to the physical field. A finite match alone is insufficient. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_surface_flat.py"
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint. Expect surface ranks `(61, 122, 41, 20, 142, 20)` and third span 244, protected ranks `(41, 26, 15, 56, 15)` at both primes. The geometric interpretation and jet construction are for review.

## Earlier checkpoint on the two Higgs arrows

**[Fitting both Higgs arrows to the surface of moving weights](cyclic-prym-surface-higgs.md).** At the protected coefficient both signs embed with their mutual pairing on the associated graded spaces in the original line direction. One sign fits three directions with ranks $41,119,26$. Equations (3)–(4) compute the two arrows using just the velocities of the branch crossings. The opposite sign requires special second images for more than one direction. This construction does not give a flat map. The protected certificate is open.

### First constructive step

Work on the original line first. Study the higher jets of a flat map preserving the filtrations. Allow the branch sections to have adjustable higher derivatives, or look for an intrinsic geometric choice from the wave cubic. Seek a relation that survives the physical trace and propagates. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_surface_higgs.py"
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint. Expect the ranks $119,78,41,267,156$, lift rank 294, 384 conditions, 292 free entries, the three injection ranks and joint rank 265 at each prime. The geometric formulas and characteristic-zero argument are for review.

## Earlier checkpoint on the four lifts

**[Four lifts of a line give the moving weights](cyclic-prym-four-lifts.md).** Equations (1)–(5) turn a weight into four points of a genus-seven curve and give the reverse trace with multiplier eight. The choices use a degree-nine elliptic equation and radicals, or four linear interpolation equations starting in the other direction. A family of these curves gives the compact weights (7)–(8) with no auxiliary double cover in the parameter. The first 67 outputs can be independent on one moving point before tracing to the spatial field. This internal transfer has not established a nonzero protected trace. The protected problem is open.

### First constructive step

Use the surface $h^6=G_\xi(u)/u$ in (7). Seek a correspondence to the protected fourfold with nonzero pairing, allowing special choices of $G_\xi$. Compare the cubic on the wave family at the end of the note. Try matching the line interpolation to the actual spatial variables so a lift remains distinguished after trace. In particular, track any twist of the leading coefficient and check whether the relevant part of surface cohomology is large enough. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_four_lifts.py"
python3 -B "$d/cyclic_prym_compact_periods.py"
~~~

Use Python 3.10 or later with SymPy. Expect 16 inversions and the signed trace `[-28/15, 1/15]`, the Taylor and residue checks, and the earlier period and collision tests. The arguments using compact models and residues are for review.

## Earlier checkpoint on interpolation on moving arcs

**[Finding a support by interpolation on moving arcs](cyclic-prym-contact-jets.md).** For the fixed member a single rank inequality (2) on truncated arcs is equivalent to the certificate when the data are allowed to vary. The longer evaluations find the denominator, and a Jacobian order specifies the shorter evaluations testing the normal derivative. Repeated factors are allowed. Two weighted arc families on a comparison sextic retaining five mixed terms detect three independent supported classes for all powers of a hyperplane. The comparison changes the binary part and other terms. The protected certificate is open.

### First constructive step

Seek an actual configuration of simultaneous jet conditions. Try the two-ideal construction (4), or vary the centers together on the enlarged invariant family where a single contributing relation would propagate. The [separated parameter in the moving weight](cyclic-prym-transverse.md#moving-the-parameter-independently) is still available for a split correspondence. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_contact_jets.py"
python3 -B "$d/cyclic_prym_adjoint.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The three rank increases are from 5 to 8, 20 to 23 and 125 to 128 at each of two primes. The geometric arguments are for review.

## Earlier checkpoint on the independent weight parameter

**[Separating the marked position and the weight parameter](cyclic-prym-transverse.md).** A rank-208 calculation forces all 67 protected directions to be detected on a general $u/w$ surface fiber of a supporting threefold. A weight containing the differential of this ratio has zero projected Gysin image. The independent parameter in (4) gives arbitrarily many holomorphic weights on one point, independent on this fiber and modulo all compact adjoints before tracing. The protected certificate remains open.

### First constructive step

Seek a split relation using independent parameters as in (4) or a correspondence giving a nonzero trace on the fourfold. Use the fixed part of the surface family to test whether the required Hodge structure can occur. A relation on an enlarged family that propagates and specializes remains a priority. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
scratch=$(mktemp -d)
g++ -O3 -std=c++17 -Wall -Wextra "$d/cyclic_prym_transverse.cpp" -o "$scratch/replay"
"$scratch/replay"
python3 -B "$d/cyclic_prym_compact_periods.py"
~~~

Expect Taylor ranks $4,123,206,207,208$ at both primes and agreement of all entries in reverse order. The Python replay requires Python 3.10 or later with SymPy. The geometric arguments are for review.

## Earlier checkpoint on holomorphic weights

**[Holomorphic weights from varying periods](cyclic-prym-compact-periods.md).** Three independent holomorphic one-forms from a definite sixth-root character have a genuinely varying holomorphic subspace. They give holomorphic two-forms for moving poles. With a complementary marking a class survives **all the compact adjoints before the final trace**. The weight can lie in the point field itself. On the fourfold the sum over the whole principal divisor cancels. The protected certificate remains open.

The [moving potential](cyclic-prym-potential.md) also gives a two-coefficient formula at arbitrary positions. Its boundary identity (5) realizes a quadratic adjoint on path integrals without needing an algebraic primitive. A generating function couples positions.

### First constructive step

Seek a divisor on the period cover with nonzero weighted pushforward. In the chart $uw=1$ project to $(a,L,M)$ and study divisor classes of the remaining curve over the period extension. Look for a split relation or a correspondence that separates one component and survives the point trace. Vary the setup if this loses the protected character. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_triangle.py"
python3 -B "$d/cyclic_prym_potential.py"
python3 -B "$d/cyclic_prym_compact_periods.py"
~~~

Use Python 3.10 or later with SymPy. The new replays give jet rank 36, all 512 ranks equal to 25, variation ranks 6 and 7 and slice determinant 498 modulo 1009. The geometry and cohomology arguments are for review.

## Earlier checkpoint on the triangle

**[A triangle with eight moving coefficients](cyclic-prym-triangle.md).** Freeing and eliminating one extra coefficient gives two quadratic and four cubic operators in three variables. The unrestricted equation (7) includes every adjoint and moving point. Equivalently match eight polynomial coefficients by closed weights in (9). Eight specified moving points absorb the entire compact correction. Three pairs realize the pure cubic adjoint by interpolation. The protected density remains unmatched.

### First constructive step

Use the normalization and planes of (10), now allowing the position and the sheet value to move independently. Seek closed weights with a non-exact contribution that cancels the unwanted coefficients of (6). Try a family in which a surviving polynomial relation propagates, retaining the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_triangle.py"
~~~

Use Python 3.10 or later with SymPy. Expect symbol dimensions $3,4,0$, ranks $16,64,92,92$ and wedge ranks $16,24$ with moving determinant $213$ modulo 1009. The cohomology and equivalence arguments are for review.

## Earlier checkpoint on spatial derivatives

**[Raising and lowering the pole order](cyclic-prym-ladder.md).** A single Euler–Poisson–Darboux operator modulo divergences on the spatial fibers works in both signs. The raising identity recovers the source after arbitrary differentiation. At pole order four the spatial numerators span all 67 directions of type $(1,3)$. A single surviving relation in (8) suffices. Examples with a nonzero first derivative work on a split family. The protected certificate remains open.

### First constructive step

Seek a spatial polynomial passing both tests of (8). One can combine rational terms killed by powers of any of the three derivatives. Try to construct the fields over a varying family and retain one nonzero Jacobian class on specialization. Also pursue the [moving-sheet volume condition](cyclic-prym-darboux.md#a-scalar-construction-rule) and keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_darboux.py"
python3 -B "$d/cyclic_prym_ladder.py"
~~~

Use Python 3.10 or later with SymPy. Expect spatial ranks $37,25,119,118,26,41$ in the second replay. The propagation and cohomological arguments are for review.

## Earlier checkpoint on the two moving sheets

**[Two moving sheets and a linear equation](cyclic-prym-darboux.md).** A three by three pencil acts on the moving point and its differential. The Euler–Poisson–Darboux equation (2) makes two weights closed, giving just the desired direction. A construction with 27 moving positions and non-exact weights has a nonzero traced output. Its density is different from the protected one. The certificate remains open.

### First constructive step

Solve the scalar volume condition (3). Try to split a family of positions over the spatial sheets, or exploit the freedom in (9) beyond the two-weight ansatz (10). Derive the transform of a general potential and study how its singularities can recover the spatial density. Seek one relation for a surviving label, using the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_logarithm.py"
python3 -B "$d/cyclic_prym_darboux.py"
~~~

Use Python 3.10 or later with SymPy. Expect the trace $(1-8C)/(24BN^2)$ and values $486875/15876,-9/20$ at the first comparison point. The cohomological arguments and the proof of non-exactness are for review.

## Earlier checkpoint on the single-sheet logarithm

**[A logarithm at one sheet](cyclic-prym-logarithm.md).** Linear Taylor filtering and a regular correction reduce the moving output to six Laurent coefficients. They give the three compact dimensions and three boundary residues. Six fixed sections absorb the entire punctured connection. One additional point with a closed weight and its trace suffices for equivalence. The protected certificate remains open.

### First constructive step

Solve (3) of the logarithm note. The first two matrices together are invertible, leaving two scalar closedness equations after elimination. Look for a trace contribution that gives the source modulo exact-weight terms. Use the explicit coefficients to build and differentiate a relation over a family, and compare the [full wave calculation](cyclic-prym-wave-balance.md). Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_scalar.py"
python3 -B "$d/cyclic_prym_logarithm.py"
~~~

Use Python 3.10 or later with SymPy and PyYAML. Expect shape Jacobian $760/7$, normalized target $(0,91,826,288,590,978)$ and determinants $1003,911$ at 1009 in the second replay. The equivalence and cohomological proofs are arguments for review.

## Earlier checkpoint on the scalar pencil

**[A scalar equation on a sextic pencil](cyclic-prym-scalar.md).** Solve (2) modulo tangent divergences, with reconstruction (6) giving an actual strict field. At the protected coefficients the moving solution (8) has nonzero relative class but zero source. On a smooth split member the label $T^3uvw$ gives a nonzero source where the scalar term is essential. The protected certificate remains open.

### First constructive step

Use the moving kernel (7) with weights on a pole surface depending on its algebraic coordinate, allowing a motion $s$ other than the displayed example. Compute the regular source when lifting such a weight. A contribution must survive the tangent divergences. Compare with the [full adjoint correction](cyclic-prym-wave-balance.md). For (3) any one nonzero label in the indicated character would suffice. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_strict.py"
python3 -B "$d/cyclic_prym_scalar.py"
~~~

Use Python 3.10 or later with SymPy and PyYAML. The second replay checks the pencil and determinant 18, reconstruction with a free density, the moving identity, two rational evaluations of the full field and the split example. The equivalence and nonvanishing arguments are for review.

## Earlier checkpoint on strict normalization

**[Strict certificates](cyclic-prym-strict.md).** A projection lemma makes $qU(F)=A,\ \operatorname{div}U=0$ equivalent to the general formal certificate for $q>0$. On the protected instance one can insist on term variables, or solve (3) for two spatial divergence-free fields. Equivalently there are two coupled equations (5) in four rational variables. Their integrating rows give a single divergence equation (7) over a finite extension. These are reductions only. The certificate remains open.

### First constructive step

Use (5) or (7) to seek a rational transport for $m,l$ with the indicated volume. Allow both fields and poles moving on the genus-four curve. Try to construct a seed on a family through the instance and propagate as in the [transverse argument](cyclic-prym-cubic-locus.md). Also compare the derivative of the algebraic row to the remaining divergence in the [full wave calculation](cyclic-prym-wave-balance.md). Preserve the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_strict.py
~~~

Use Python 3.10 or later with SymPy and PyYAML. Expect Fermat checks for $q=1,2,3$, term index 108, spatial identities and both integrating-row equations. The general projection and trace arguments are for review.

## Earlier checkpoint on balancing the moving wave source

**[Algebraic motions with one divergence left](cyclic-prym-wave-balance.md).** In the original [wave equation (8)](cyclic-prym-wave.md#the-moving-term) the full third-order adjoints can change the actual source so it fits (3) with algebraic moving points. The residue at infinity and the moving ones close automatically. At zero there remains one linear equation (6), a single $C$ derivative (8) for the initial prescription. A double residue forces the use of more than the wave operator in this scheme. The universal operator solutions with zero defect described in the note give only sources in the proper adjoint image. The protected certificate remains open.

### First constructive step

Seek a **non-exact** residue. Try the moving terms of the [three-point system](cyclic-prym-wave-cubic.md) in combination with the algebraic adjustment, allowing transverse changes of the elliptic coordinate. The unrestricted [interpolation criterion](cyclic-prym-wave-interpolation.md) is available. Another direction is to use the $Ru^3$ variation, since its second [elliptic moment](cyclic-prym-wave-moment.md) detects the protected sector. Study how the first integrals change when the elliptic moment is prescribed. Keep the [strategic guidance](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_poles wave_balance wave_cyclic; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect stationary ranks 9 and 10, double residue multiple 143, and the determinant of order 73 reducing to 982 and 533 at 1009 and 1013. The adjoint change, free operator construction and field obstruction are arguments for review.

## Earlier checkpoint on logarithmic interpolation and the moving cubic

**[Three moving poles](cyclic-prym-wave-cubic.md)** can match the actual coefficient $M$ in the original [wave equation (8)](cyclic-prym-wave.md#the-moving-term) locally analytically. A cubic and a quadratic evolve by (4), (5). The elliptic correction is forced by (2). Any algebraic solution on the given open set suffices. Separately, [logarithmic interpolation](cyclic-prym-wave-interpolation.md) gives an equivalent *unrestricted* test with a field primitive formula. It includes the full proper connection by an isomorphism on ten moving points from a single decic. No algebraic solution with the protected output is known.

### First constructive step

Look for algebraic motions solving (1), (4), (5), using the forced elliptic moments to design the three weights together. Try prescribing the cubic first and solving the three tangencies for the free quadratic. Test closedness separately. Look for an interpretation via a single algebraic correspondence that forces closedness. Keep the [rank-three reflected construction](cyclic-prym-wave-moving.md) available for comparison, and the [strategic priorities](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wedge interpolation cubic; do
    python3 -B "$d/cyclic_prym_wave_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect the rational determinant of order 39 to reduce to $51,301$ at $1009,1013$ and all three initial speeds to be nonzero. The equivalence, elliptic projection and analytic construction are for mathematical review.

## Earlier checkpoint on first-order equations on the reflection

**[Only first-order equations on moving poles](cyclic-prym-wave-moving.md)** are needed on the [reflection](cyclic-prym-wave-reflection.md). Match two algebraic functions at fixed shape coordinates $I,J,z$ by adding outputs of (5). The test is equivalent to the protected certificate. It retains the full scope of [wave equation (8)](cyclic-prym-wave.md#the-moving-term) through the earlier transfers. The [nine-graph lemma](cyclic-prym-wave-nine.md) constructs the whole zero-residue part using prescribed moving graphs, by an adjoint rank of 17 with three independent periods. Arbitrary residues can be put in the same first-order form. The nine graphs alone are not asserted sufficient for the protected source.

We have [algebraic motions with holomorphic residue classes](cyclic-prym-wave-moving.md#actual-algebraic-motions) for a family of outputs, and a [local analytic solution](cyclic-prym-wave-moving.md#prescribing-the-protected-output-locally) for the actual output. An algebraic solution for that output or a nonzero supported trace in the required character remains open.

### First constructive step

Use the family (7) and charts related by interchanging the branch points. Work out how to trace a weight back to the reflected source, including the radical $S$ and the change of the moving point with the three spatial parameters. Look for a geometric family that produces one surviving class. Another approach is to split the prescribed pair (1) among several graphs before solving the evolution (8), using the nine graphs to absorb proper derivatives. Check algebraicity separately from any local analytic or modular test. Keep the [strategic priorities](#research-priorities-across-restarts).

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in reflection moving nine; do
    python3 -B "$d/cyclic_prym_wave_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect the source pairs divided by $S$ to be $(3,9),(65,42)$, initial speeds $30,2$, and a nonzero rational minor of size 17 reducing to $97,736$ at $1009,1013$. The equivalence and analytic existence proofs are for mathematical review.

## Earlier checkpoint on reflection across the pencil

**[A reflection along the whole pencil](cyclic-prym-wave-reflection.md)** gives an equivalent test for the [protected certificate](../../data/cyclic-triple-residual/instance.rec). It uses a moving line and a quadratic independent of the pencil variable $t$. The discriminant becomes a cubic in $t$. In the resulting [equation (5)](cyclic-prym-wave-reflection.md#two-equivalent-tests) the proper relative system has rank three. The protected variation changes just the constant coefficient $E$ of the factor $DV+E$. We give a [direct trace of multiplier six](cyclic-prym-wave-reflection-trace.md) using all 24 moving positions. A volume and transpose argument proves faithfulness after differentiation at the fixed member.

The correspondence transfers the test. A primitive of (5), a compact weight giving a nonzero support pairing, or another construction is still required. The [full wave problem (8)](cyclic-prym-wave.md#the-moving-term) remains open.

### First constructive step

Use the freedom to translate $E$ while keeping the reflection, the cubic $P$ and the pencil parameter fixed. Look for a primitive on the new five-point cover with genuinely moving points. One can work directly with the genus-four equation (4) as well. Track the changes of the reflected spatial parameters when differentiating. Test any proposed construction by an absolute trace or by a field identity, since nonzero motion alone need not give support. The [off-paired strategy and the priorities](#research-priorities-across-restarts) continue to apply.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_affine wave_reciprocal wave_reflection; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint 0.9. Expect reflection derivatives of determinant 17 and 3, shape determinants 20 and 37, 24 moving positions at each example, and trace and target $24,4$ and $27,38$. The transfer arguments are for mathematical review.

## Earlier checkpoint on fourth-order motions

**[Two motions through degree four](cyclic-prym-cone-four.md)** on a family of dimension at least 62. Its closure contains the entire 55-dimensional cubic family. Seven transverse coefficients are free. The ambient sextic moves algebraically. The motion parameters are taken modulo $(s_1,s_2)^5$. The invariant trace is nonzero. A [scalar function of a plane](cyclic-prym-cone-scalar.md) gives the first two transverse tests by vanishing to order three along a three-plane of tangent directions. For ordinary displacements there are ten local scalar coordinates before eliminating the plane variables.

The previous isolated quadratic jets have thus been surpassed. A **reduced surface** carrying the trace, or another construction giving a supported class, is still required. The [protected certificate](../../data/cyclic-triple-residual/instance.rec) and [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) remain open.

### First constructive step

Use the geometry of the scalar condition (2) to look for a surface of solutions with a common displacement. The test comes from a single local hypersurface in nine variables, with first and second derivatives prescribed in three special directions. Seek an identity or a geometric family forcing these conditions. Avoid simply accumulating higher-order failures of individual jets. Also return to the [absolute moment](cyclic-prym-wave-moment.md) and look for an algebraic mechanism producing the needed contribution of moving poles in the full equation (8). The accepted off-paired proof and the strategic priorities above remain relevant.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_cone_mixed.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$d/cyclic_prym_cone_four.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. For the fourth-order construction expect ranks 36, 27, 28 and 90, 91, 105. The residual bound is $2^{-215}$, with inverse tests at sizes 470 and 486. The analytic, algebraic and cohomological arguments are for review.

## Earlier checkpoint on the mixed cone

**[The mixed cone](cyclic-prym-cone-mixed.md)** gives a family leaving the cubic pullbacks with two motions through quadratic order and nonzero invariant trace. The sextic itself moves algebraically. The two surface coordinates are truncated, and the two particular branches in the replay have isolated solutions by the next cubic terms. On the central sextic a general fixed first displacement lifts over a whole fourfold, with six independent averaged traces on its general tangent space. A [closed holomorphic two-form](cyclic-prym-cone-form.md) now gives the six exact remaining equations for ordinary nearby sextics. Its entire value must vanish along a surface. **The [protected certificate](../../data/cyclic-triple-residual/instance.rec) and [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) remain open.**

### First constructive step

Use the extra freedom of the first displacement $H$ and the odd tangent plane together. Seek a geometric reason for a surface of zeros of the full closed form. For the explicit two branches moving just the two graph coordinates cannot work. The two odd cubic equations must disappear identically if their tangent plane is to extend. Test the simultaneous conditions on $H$ with the six quadratic graph coefficients and a single second displacement $G$. Also seek a new source of moving poles carrying compact two-forms with nonzero [absolute moment](cyclic-prym-wave-moment.md). The earlier [contact test](cyclic-prym-wave-contact.md) provides a finite algebraic model for part of that search.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_cone.py"
python3 -B "$d/cyclic_prym_cone_mixed.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. Expect wedge rank six and lift ranks 8, 2, 20 at 37 and 61. Expect Sylvester determinants 9 and 2. The finite computations are exact. The analytic and geometric arguments and characteristic-zero conclusions are for review.

## Earlier checkpoint on the parity surface

**[A surface at the fixed member](cyclic-prym-cone.md)** with nonzero trace in the rotation-invariant summand $W$. All 22 normalized displacements with one power of $T$ now lift through first order on a common surface open. In the specified cone model three of their coefficients admit a simultaneous extension over an algebra with nonzero second products, but no nonzero ordinary scalar first displacement extends through second order over the entire germ. The [local calculation for the preceding determinant](cyclic-prym-determinant-local.md) identifies exactly the cubic family near a general presentation with at least two free motions. **The [protected certificate](../../data/cyclic-triple-residual/instance.rec) and [full wave equation (8)](cyclic-prym-wave.md#the-moving-term) remain open.**

### First constructive step

Use the cone quotient $V=w^2/u,\ B_0=u^2/w$. In (2) allow both linear forms to involve all of $v,x,y$, and take three general ternary cubics for $D,f,g$. The completed sextic is then a double plane. Seek a surface of presentations in which the first transverse displacement can be integrated by moving the linear forms too. Check that averaging the trace still gives a nonzero class. Also consider changing the base of the wave construction so a moving pole can carry a compact weight on a surface. The key criterion is still the [absolute moment](cyclic-prym-wave-moment.md).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_cone.py"
python3 -B "$d/cyclic_prym_cone_trace.py"
python3 -B "$d/cyclic_prym_determinant_local.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. Expect second ranks $4,12,84,264,267$ and trace ranks 806 and 807 at 37 and 61. For the local test expect restricted rank 4201 at 1009 and 1013. The geometric arguments and characteristic-zero consequences are for review.

## Earlier checkpoint on four determinant motions

**[Four motions with six independent traces](cyclic-prym-determinant-motion.md)** on the cubic family. The [new trace test](cyclic-prym-determinant-pair.md) uses two matrix products modulo the four cubics. On a general member of the 49-coefficient family each tangent plane in a smooth four-space contributes. All six classes first obtained are in the rotation-invariant summand $W$. Every plane has an explicit simultaneous displacement transverse to the cubic pullbacks through first order. **An actual surface off this locus and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) remain open.**

### First constructive step

Use the last two sections before verification in the motion note. Solve for a surface by displacing the presentation together with the two vertical directions. In particular the normal velocity must be the same over the surface, so first study the fibers of the map from general tangent planes to their one allowed normal line modulo trivial motions. Look for a family where the normal choice integrates. Allow changes in the central presentation. Check the [propagation criterion](cyclic-prym-cubic-locus.md) before claiming any implication from a surface. In parallel as a mathematical approach, keep searching for a direct compact weight or an algebraic primitive on the [reciprocal sections](cyclic-prym-wave-reciprocal.md).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_determinant_pair.py"
python3 -B "$d/cyclic_prym_determinant_direct.py"
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. Expect boundary ranks 161 and 167, normal ranks 20 and 9 and independent spatial ranks 806 and 812 at each of two primes. The complex, support and deformation arguments are for review.

## Earlier checkpoint on two motions of a section

**[Two motions of one section](cyclic-prym-wave-affine.md)** give a common formula at infinity for the absolute moments in a 30-position affine construction and a 24-position two-cube construction. The latter [deforms the moving contacts](cyclic-prym-wave-reciprocal.md) by the involution $U\mapsto\epsilon/U$. For fixed general involution the quadratic choices are given by a septic and a sign. The generator and both moments are explicit, including at the contact limit. On one [elliptic example](cyclic-prym-wave-elliptic-weight.md) regular weights on the complete generic curve prescribe the constant trace but none survive closedness. This concerns only the section $d=l=r=0$. **The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.**

### First constructive step

Use (3)–(5) of the reciprocal note. The two-dimensional motion allows one to prescribe a direction in the kernel of one form with the other still nonzero. Seek an algebraic family with a compact contribution, accounting for the full trace. One approach is to vary the involution with the pencil parameter to absorb the sixth-root factor. Another is to construct a relation on an enlarged coefficient family from the two motions themselves, using the determinant formula and checking its survival before specializing. Reassess against the [cubic-locus propagation theorem](cyclic-prym-cubic-locus.md), the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) and the [vanishing of free differential lifts](cyclic-prym-wave-lift.md#why-this-lift-has-zero-cohomology-class).

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in reciprocal affine elliptic_weight; do
    python3 -B "$d/cyclic_prym_wave_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9. Expect rational transfers $-36,-3/5$, seven affine cases and ranks $54,2,171$ at each of two primes. The proof notes give the points and interpretations. The geometric arguments require review.

## Earlier checkpoint on the free level and the root representation

**[A free level and 30 positions](cyclic-prym-wave-level.md)** transfer the entire wave system to sections of $A^2=q(R,u)-E$. At fixed level there are 240 choices. At fixed point on the elliptic boundary there are only [ten choices](cyclic-prym-wave-roots.md#ten-choices-over-the-elliptic-point) before taking a sixth root. The root representation in one primitive character gives exactly the nine directions by the [monodromy calculation](cyclic-prym-wave-roots.md#counting-the-root-part). The compact test (6) needs the first velocity of the section at infinity. **The [protected certificate](../../data/cyclic-triple-residual/instance.rec) remains open.**

### First constructive step

Use the ten-choice equations and the moment (5). The section variables before taking the sixth root depend on $z,m,b,c$ and the elliptic point, while $n$ enters only through $E=n-zr^3+mr^2-e^2$. Seek a moving choice yielding a compact weight with nonzero (6), or construct a primitive in (4) by varying the level. One way to enlarge the sections is to use the threefold $A^2=q(R,u)-T^6$ and allow $T$ affine in $u$. Track the change at infinity and test whether the motion gives a class surviving the [compact criterion](cyclic-prym-wave-moment.md). Compare with the existing analytic solution in the previous checkpoint. Retain the [restriction on possible sources](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_level.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect a nonzero rational transfer and rows `1009 298 832 263 143` and `1013 811 928 321 275`. These include determinants on eight opposite forms, critical level checks and the degree-ten elimination. The [replay details](cyclic-prym-wave-level.md#verification) distinguish these from the geometric arguments, which need review.

## Earlier checkpoint on a square plus a constant

**[A square plus a constant](cyclic-prym-wave-square.md)** replaces third-order contact and gives a group of 24 moving positions with one logarithmic differential for the second moment. The [outer trace](cyclic-prym-wave-square-trace.md) prescribes the nonzero constant after the center trace and parity. Regularity on complete generic curves is imposed. The constant cannot be prescribed separately for each cube root with closed weights, by a seventh-order jet calculation. With the three choices together there are convergent closed weights over a small bidisc. **Update.** The [second generic curve](cyclic-prym-wave-square-weights.md) rules out a shared compact weight with nonzero moment on this family. This leaves the local construction intact.

### Historical directions

The following suggestions predate the two-direction result. Use (8) in the outer trace note. Seek a class extending across the base, accounting for the [vanishing of free differential lifts](cyclic-prym-wave-lift.md#why-this-lift-has-zero-cohomology-class). One way to enlarge the family is to allow a cubic square in (1) of the inner note. With the level $E$ free, the identity $q(g,u)=H(u)^2+E$ with $g$ quadratic and $H$ cubic is a section of a degree-one del Pezzo surface, as in the [exceptional curve construction](cyclic-prym-exceptional-lines.md). Check the changed behavior at infinity and use the motion in $E$ to seek a surviving class. On the existing family test which two-forms can extend by viewing the weight field as a family of surfaces in $x,d$ over $\rho$. The needed two-form must come from a source satisfying the [width restriction](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_square.py"
python3 -B "$d/cyclic_prym_wave_square_jets.py"
python3 -B "$d/cyclic_prym_wave_square_weights.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect tangency and trace ranks 9 and 2, leading ranks 4, 8, 12, jet ranks 392 and 505, and joint rank 41. The [calculation](cyclic-prym-wave-square-trace.md#verification) includes two prime checks for the joint system. The geometric and analytic arguments require review.

## Earlier checkpoint on exceptional curves and normal motion

**[Exceptional curves over a moving line](cyclic-prym-exceptional-lines.md)** give a generically finite elliptic presentation of the quartic pair space. The 240 exceptional curves on each geometric degree-one del Pezzo surface are sections. A single component suffices. The [compact trace](cyclic-prym-exceptional-trace.md) identifies the 26 negative directions with normal velocities of a threefold in a fixed product of four curves. The first two are elliptic. We have three small equivalent field tests and a direct rank witness on one branch. **A nonzero supported contribution and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) remain open.**

### First constructive step

Use the normal motion in (5) of the compact trace. Seek an [algebraic period](cyclic-prym-wave-critical.md#the-two-constructions-on-a-pencil) over an elliptic coordinate or a sum of the two. A nonzero pairing with a holomorphic one-form times a holomorphic two-form on any finite cover would suffice. Examine the other exceptional sections through a point of the pair space for a correspondence producing a two-form. Keep the [width restriction](cyclic-prym-global.md#a-restriction-on-sources-for-a-construction) in view. Products of forms just from the four ambient curves cannot suffice. If this route stalls, look for a moving relation on an enlarged family which specializes to the same compact test. The preceding differential lift describes the distinction between trace matching and a class contributing in cohomology.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_exceptional_lines.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect leading derivative and coefficient 1 and 12, three product coefficients 2, 3 and 10, and determinant 3 modulo 13 in dimension 26. The finite checks verify the local computations. The compact comparison and geometric implications are arguments for review.

## Earlier checkpoint on lifting the full slope trace

**[A rational lift of the entire slope trace](cyclic-prym-wave-lift.md).** Five fifth-power graphs suffice for arbitrary rational slope inputs, with closed weights regular over the entire generic curves. The construction uses differential operators of order at most 24. The geometric period bound on the auxiliary rank and two exact specializations give the lift without expanding its rational minors. **Every such free differential lift is cohomologically zero over a base open.** Thus even the full rational trace with closed weights does not certify the compact input. A nonzero compact contribution and the [protected certificate](../../data/cyclic-triple-residual/instance.rec) remain open.

### First constructive step

Aim directly at the missing cohomology class. In the notation of (5) in the lift note seek a closed mixed part whose class in first cohomology of the moving curve system is nonzero and has nonzero Gysin image. A locally defined potential with locally constant period differences on overlaps is one way to formulate the task. Look for a geometric source or a universal family in which those differences can be computed and the class propagated. Another route is to lift a full prescribed plane symbol, keeping the obstruction from periods. Rational trace matching alone can now be imposed by adding exact terms and should not be used as a success criterion. Retain the compact [single-slope test](cyclic-prym-wave-slopes.md) for holomorphic forms on proper models.

### Verification

~~~sh
d=research/cyclic-triple-residual
export OPENBLAS_NUM_THREADS=1
python3 -B "$d/cyclic_prym_wave_fifth.py"
python3 -B "$d/cyclic_prym_wave_lift.py"
python3 -B "$d/cyclic_prym_wave_lift.py" --second
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Each run should give 105 auxiliary directions and 300 independent input conditions per graph, with combined rank 1300 at order 24. Allow about one GiB of working memory per run. The second check transposes the elimination and changes the spatial point and prime. The geometric and operator arguments require review.

## Earlier checkpoint on fixed moving positions

**[A fixed family of moving positions with a linear closedness equation](cyclic-prym-wave-fifth.md).** The fifth-power graph on the two tangent rulings gives a genus-50 curve. Weights regular over this complete generic curve prescribe the whole slope trace, including $s^3/(9(1+s^6))$. Closedness is a first-order linear system of 55 equations with 56 effective coefficients after fixing the trace. The leading projection is surjective in every direction. This gives closed weights on a small bidisc with the full slope trace, using positions already algebraic over the spatial field. **A rational closed weight with this trace, compact extension and the protected certificate remain open.**

### First constructive step

Try the adjoint construction (9) in that note for rational solutions, using several constants $\tau$ if useful. Prolong the 60 rows with 55 auxiliary unknowns per curve and four shared scalar inputs. Test whether the four inputs can be recovered by differential operators. Allow the solutions of the homogeneous adjoint supplied by the fiber cohomology. A rank test for generic recovery needs a matching upper bound on the auxiliary rank. An operator lifting the slope trace would still need a compact comparison or control of the other plane symbols. Keep that distinction when judging whether a lift helps with the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_fifth.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect discriminant degree 110, residual degree 90, odd entries 425, 11, 816, 823 and ranks 261 and 265. All 64 defects belong to dimension 55. Both leading projections and the cyclic span have rank 55. Geometric arguments require review.

## Earlier checkpoint on a tangent pair

**[A single pair on a tangent line](cyclic-prym-wave-tangent-pair.md).** Make the conic invariant a square. The positions with the same elliptic value and opposite weights are parametrized by a genus-three curve. With the full field trace and a holomorphic weight, (5) gives a scalar test equivalent to the whole [wave equation (8)](cyclic-prym-wave.md#the-moving-term), including all seven third-order adjoints. This changes the projection and allows arbitrary finite extensions. The [explicit point and closed weight](cyclic-prym-wave-tangent-weight.md) realize the prescribed local values $1/(54\xi^2)$ at all six slopes. **The weight has additional logarithmic poles. The compact condition and protected certificate remain open.**

### First constructive step

Seek a weight regular on the complete curve over generic $z,a$ keeping the nonzero slope data. Start from (1) in the local construction. On the unordered pair field use the twist $(E^2-4P)^3 b_0^6$ and impose extension of the absolute two-form (4) at the branch places. Determine the effect on the six residues. Then address closedness and the remaining divisors over the parameter surface. Allow changes of $P$ or propagation from a universal relation if necessary. A sum of pure logarithmic wedges by itself cannot give the required weight. Retain the full trace in every test.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_tangent_pair.py"
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. Expect an ordinary pair with positions 602, 176 and elliptic parameter 163 modulo 1009, then twelve simple tangents and residues 591, 63, 355, 355, 63, 591 in increasing order of slope representatives. Both local branches are lifted. The geometric arguments require review.

## Earlier checkpoint on a moving osculating quadratic

**[A moving osculating quadratic transfers the entire wave system](cyclic-prym-wave-contact.md).** Move the center on the trigonal curve. The resulting correspondence with 24 moving poles pulls $du/W$ back to $-6\,dr_2/W_*$ and gives a scalar after applying its transpose. This propagates by differentiation to all nine classes. The [four-variable equation (7)](cyclic-prym-wave-contact.md#four-independent-rational-variables) is equivalent to the full (8), including all seven third-order adjoints. Alternatively, a **single group of 24 with a common holomorphic weight** suffices, allowing a finite field of definition with full trace. The [test on such a weight](cyclic-prym-wave-contact-trace.md) needs only the coefficients at the contact. Two moving fourth contacts have nonzero local values. **A holomorphic weight giving a nonzero traced value, or an exact primitive in (7), remains open.**

### First constructive step

Seek a contact field carrying holomorphic two-forms. Use the quartic coefficient test (1) to check the pairing. A concrete place to look is where the binary cubic discriminant simplifies, for instance through a prescribed factorization of the residual cubic or a contact where the square multiplying $A_0$ vanishes. Try to build a surface quotient for the sixth-root cover or propagate a relation for (7) by varying the cubic. Keep the differential of $r_2$ and the full field trace. A local nonzero value or a meromorphic weight alone is insufficient.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_contact.py"
~~~

Use Python 3.10 or later with python-flint 0.9. Expect a rational fourth contact with three nonzero coefficients, then values 724, 532, the three coefficients 830, 689, 106 and squarefree product in degrees 12, 48, 288. The geometric arguments require review.

## Earlier checkpoint on two moving directions

**[Two moving directions on an enlarged family](cyclic-prym-lifted-jets.md).** Through a rational seed on a diagonal sextic, a family escaping the cubic locus and containing the line in its closure has plane cubics with two-parameter jets through degree four on general members. Their invariant normal pairing is nonzero. The constructed Hilbert point has length 25 and is isolated. This is a warning that even high-order jets with nonzero pairing need not give a surface. **A reduced moving relation and the protected certificate remain open.**

### First constructive step

Use (3) and (4) in that note to seek a common divisor of the three residuals on the weighted line threefold, with a reason for the divisor to persist in the full equations (2). The leading equations evaluate at the three contacts $C=0$. Seek a geometric incidence making those conditions dependent or a correspondence producing the same nonzero normal pairing. An actual surface on a transverse family would suffice by [propagation and specialization](cyclic-prym-cubic-locus.md). Return to the [tritangent system](cyclic-prym-tritangents.md) or [full wave evolution](cyclic-prym-wave-evolution.md) when this ceases to improve the construction.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_lifted_jets.py"
python3 -B "$d/cyclic_prym_lifted_rank.py"
~~~

Use Python 3.10 or later with NumPy, SymPy and python-flint 0.9. Expect quartic trace rank 3, contraction on 45 coordinates, quintic resultant between 26582 and 26583, and rank 268 at both primes. The geometric conclusions require review.

## Earlier checkpoint on moving matrices

**[A moving matrix relation](cyclic-prym-matrix-trace.md).** For an algebraic surface of cubic matrix factorizations with square the fixed equation, a single nonzero supertrace modulo the gradients in the protected sector suffices. The proof uses regularity at infinity as in the off-paired method and identifies the residue with the third Chern character. The same construction works over the [enlarged family](cyclic-prym-cubic-locus.md).

On the **fixed** sextic the [64-dimensional calculation](cyclic-prym-matrix-motion.md) gives two tangent directions with nonzero pairing against $uv^2x^2w$. The vector direction integrates algebraically. Together they solve the matrix equation through order two. The chosen exterior degree-five direction has an unavoidable obstruction $63/200$ at order three. **An actual algebraic surface with nonzero pairing and the protected certificate are open.**

### First constructive step

Vary the second motion itself, allowing a vector part and a change of the exterior degree-five term. Use (3) in the calculation to check cubic compatibility and keep the exterior pairing nonzero. Try to construct an algebraic family by presenting the change in the square as a determinant, keeping the fourfold fixed during the two motions. On a transverse family one nonzero invariant trace will suffice. The [tritangent system](cyclic-prym-tritangents.md) and [full wave evolution](cyclic-prym-wave-evolution.md) remain alternative approaches to a global algebraic solution.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_matrix_motion.py"
~~~

Use Python 3.10 or later with SymPy. Expect $-70$, block counts $1,6,0$ and $63/200$, over the rationals. The geometric arguments need review.

## Earlier checkpoint on the moving tritangents

**[Three differences of tritangent contacts](cyclic-prym-tritangents.md).** On the original genus-four curve two tritangents absorb all proper derivatives in a chosen sign. One difference is an invertible $3\times3$ matrix. Equation (7), equivalent via the protected problem to the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term), uses three fixed differences with exact weights and a trace from one closed point of arbitrary degree. Four tritangents absorb all proper derivatives in the full rank-eight group on the [enlarged family](cyclic-prym-cubic-locus.md). Both systems have local analytic solutions. **Algebraicity and the protected certificate are open.**

The [sheet calculation](cyclic-prym-contact-sheets.md) gives all simultaneously closed weights in the twenty spatial functions supplied by the negative targets. They are exact, with a single free function of $n$. Adjoining first derivatives spans the entire trace-zero space of dimension 71.

### First constructive step

Use the larger space to seek a global two-form on a moving contact cover, testing extension across the discriminant and at infinity, or solve the closedness system of (7) directly. Check whether the contact field supplies one holomorphic weight with nonzero Gysin image. On a transverse plane even a single invariant relation in the full group suffices. Keep the [wave evolution](cyclic-prym-wave-evolution.md) with all third-order adjoints and the [elliptic leading periods](cyclic-prym-wave-flex.md) as alternative routes to algebraization.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in tritangents contact_sheets sheets point cubic_locus; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, SymPy, NumPy and PyYAML. Expect wedge ranks up to 9, 9 and 24, then ranks 20, 71 and 1595 at both primes and a gain of 26 for each of the eight individual inversions at 29. The geometric arguments need review.

## Earlier checkpoint on the leading period

**[An elliptic leading period at slope zero](cyclic-prym-wave-flex.md).** At the fixed coefficient a family of 27 lines comes from the flexes of a plane cubic. On an explicit curve in the family the slope has order three. After cubic base change we get a nonzero leading coefficient of an actual period of order $s^{-1/3}$ for two targets. The two curve differentials extend over the complete cover of $2u^3=1+c^6$. In the [determinant test](cyclic-prym-curve-test.md) with the original elliptic mark, all preimages of $Q=0$ on this particular curve lose four orders. Its ordinary trace alone is zero. The leading period gives local data. **The protected certificate is open.**

### First constructive step

Use the cubic calculation to test local leading coefficients of proposed wedges. For the determinant test with the original mark, work with a curve crossing $Q=0$ where $b$ has a nonzero lower coefficient or include matching principal parts on several curves. Also try to transport a lower-dimensional construction by [coefficient differentiation and specialization](cyclic-prym-cubic-locus.md). The [degree-17 evolution](cyclic-prym-wave-evolution.md) still solves the full wave equation locally, with algebraicity in $z,a$ missing.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_flex.py"
~~~

Use Python 3.10 or later with python-flint, SymPy, NumPy and PyYAML. Expect two 26-residue checks, the symbolic checks and four cubic checks with determinants 25, 56, 216, 499. The geometric arguments need mathematical review.

## Earlier checkpoint on a determinant on one curve

**[One determinant on a curve](cyclic-prym-curve-test.md).** For a threefold mapping to the protected sextic, test the pullback of $u^3x^3$ by a function on a single complete curve. With a suitable projection to projective three-space its poles have order bounded by twice the fiber of infinity over one line. There is also a version with fixed projection and simple poles allowed at intersections with other lines. The same tests work for the elliptic pairing from the full wave equation. On the Fermat join a small example gives $32/63$ and one larger curve detects 100 directions. These examples use different coefficients. **The protected certificate is open.**

### First constructive step

Try the [weighted lines](cyclic-prym-wave-lines.md) with the moving elliptic point. Cut a complete curve and compute the sections of the normal determinant by integral closure in one variable. Remove restrictions from the whole threefold when both defining equations are global. Use the elliptic trace (6) on the remainder. In the direct test (2) look for a curve meeting the exceptional set on a resolution of a candidate divisor, as in the example. Keep the [degree-17 construction](cyclic-prym-wave-evolution.md) for the full equation and the [enlarged family](cyclic-prym-cubic-locus.md) available as well.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_curve_test.py"
~~~

Python 3.10 or later suffices. Expect $32/63$ at parameter two and the final counts 900, 42, 100. The geometric arguments need mathematical review.

## Earlier checkpoint on an extra coefficient direction

**[One extra direction](cyclic-prym-cubic-locus.md).** Let $F_k$ vary in the common mixed coefficient. To use a larger family, add $sH$ with **any fixed sextic invariant under the opposite cube roots on $u,w$ and simultaneous sign on $x,y,w$**, provided some term has $T$-exponent not divisible by three. The full invariant primitive sector of dimension 464 is then absolutely irreducible, even after generically finite base change. One moving relation anywhere in it suffices, even a trace on a $T^2$ input. The proof identifies the local Hodge locus of the projection onto the 92-dimensional cubic-cover summand. It has dimension 55 in the 92-dimensional coefficient space. There is no qualifying relation yet. **The protected certificate remains open.**

### First constructive step

Try to retain a moving curve with nonzero two-form when the degree-three covering is broken. The [four-product method](cyclic-complete-intersection.md) allows sparse monomial spaces. The base can be nonlinear if it contains the original line and escapes the cubic locus. For a plane try $T^4xy$ or $T^2 x^2 y^2$ as the extra term. Check actual motions and their alternating trace. Changes to the cubic in the same weighted double cover can leave the 92-dimensional summand intact, so verify transversality using (3). Also continue the full [plane wave construction](cyclic-prym-wave-plane.md) and the [one-slope test](cyclic-prym-wave-slopes.md) on the fixed instance.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_line.py"
python3 -B "$d/cyclic_prym_cubic_locus.py"
~~~

Use Python 3.10 or later with NumPy, SymPy and PyYAML. Expect middle rank 66 and end-constraint rank 337 at both 101 and 109. The Hodge and specialization arguments need mathematical review.

## Earlier checkpoint on one direction at infinity

**[One direction at infinity](cyclic-prym-wave-slopes.md).** For the plane wave cover and **any** compact moving point, average with its parity translate and take the residues (1) of $x\eta_e\wedge\sigma$ over $x=\infty$, $u/x\to\xi$, for one prescribed root $\xi^6=-1$. The six answers have the form $(C_3/\xi^2+C_1/\xi^4)/54$ with two constants. Nonzero at that one slope suffices and is necessary as an existence test. The ordinary moment detects $C_3$ alone. The algebraic divisibilities in the [degree-17 construction](cyclic-prym-wave-evolution.md) give a basis of all 28 plane symbols. Its local $Ru^3$ input gives $C_3=1,C_1=0$ at the six slopes. **There is no compact holomorphic two-form with nonzero residue known here. The certificate remains open.**

### First constructive step

Use the local formula (3) at $\xi^2=-1$ and the resolved plane family. Look for a global source of the mixed coefficient or the restriction of the two-form there. Study how the elliptic curve lying over the slope and the marked divisor vary with $z,a$. The [plane equations](cyclic-prym-wave-plane.md) remain a direct alternative, where an algebraic solution with closedness would suffice without checking compact extension. Keep the [period test](cyclic-prym-wave-periods.md) and the construction priorities above.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact wave_moment wave_plane wave_slopes; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy and PyYAML. Expect septic rank 23 and $Ru^3$ values $355v^4,544v^4$ in the slope algebra at 1009 and 1013. The replay imports and runs the evolution checks as well. The surface resolution, symbols and compactness arguments require mathematical review.

## Previous plane checkpoint

**[One moving curve for all three elliptic moments](cyclic-prym-wave-evolution.md).** The [plane equations (1)–(2)](cyclic-prym-wave-plane.md#plane-calculation) test the full scalar (8) with all seven adjoints and moving poles. Any solution gives a squarefree plane denominator working for the 26 labels, with plane degree at most $10800d$ starting from a support of degree $d$ on the sextic. Conversely any one nonzero constant combination suffices. In degree 17 the two divisibilities admit a general family with eight free entries. The equation for closedness can be solved locally by evolving 147 curve coefficients. The poles for $Ru^3$ give $0,0,1/9$ in (7), even before closedness. **The remaining problem is algebraicity over the spatial parameters. The certificate remains open.**

### First constructive step

Keep $S$ from $Ru^3$ and look for an algebraic motion in the plane equations. Study the residue (5) on the family of complete cyclic curves and the six contacts at infinity. The residual equation (4) is exactly closedness on that family. Try to supply a geometric source of closed forms or a choice of the free data making the evolution algebraic. A useful construction can also use a special curve where the general minors fail. Keep the [all-order period criterion](cyclic-prym-wave-periods.md) available as a separate route. Follow the construction priorities above.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs wave wave_targets wave_moment wave_plane wave_evolution; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy and PyYAML. Expect triples of determinants $(726,620,671)$ and $(950,88,65)$, last normalized sums 897 and 788. The plane equivalence, rank upper bounds, residue regularity and convergence arguments require mathematical review.

## Previous coefficient checkpoint

**[Coefficient construction for a constant period](cyclic-prym-wave-periods.md).** The secant lift gives all Taylor coefficients (1) by a single slope derivative. Test the 26 labels together. A functional as in (2) or (5) suffices, even allowing different cycles for different labels. A moving double cover passes by a binomial identity. For the protected member a first Cartier functional at one point modulo 13 keeps order zero and cancels orders $3,6,\ldots,78$, but fails at 81. These finite checks do not give a rank in characteristic-zero cohomology. **The all-order construction, the full wave equation and the protected certificate remain open.**

### First constructive step

Look for a trace or a symmetry of the secant chart giving a functional as in (5) with an all-order cancellation of the positive terms. Consider multiple points and the two moving elliptic differentials in [the pole calculation](cyclic-prym-wave-fiber.md#localizing-the-marked-pairing). Use the double cover to test proposed mechanisms. Also return directly to [equation (8)](cyclic-prym-wave.md#the-moving-term) with its full adjoints, using the construction priorities above. A longer list of modular columns at the same point alone would not settle (2).

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_secants.py"
python3 -B "$d/cyclic_prym_wave_periods.py"
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy, PyYAML and a C++17 compiler. Expect determinants 3 and 14 and the first failed order 81 with value 12. See the note for the samples, proof and limitations.

## Previous pole fiber checkpoint

**[Pole fiber of the elliptic mark](cyclic-prym-wave-fiber.md).** Over general $z,a$ the full normalized line curves have slope degree 891 and elliptic degree 2376 after the slope radical. The marked construction (5) on the stated threefold can be localized to the 66 finite secants and possible components over individual points on $a=0,-1/4$. Another 30 moving branches have only 20 available dimensions in the required character. The geometry requires review. **There is no global period, solution of the full wave equation or protected certificate yet.**

### First constructive step

Seek a constant period using the [finite secant surface](cyclic-prym-wave-secants.md#the-relative-two-form-on-the-secant-surface). Work in its étale lift (2) with $1/p_0$ as parameter. The relative form is a slope derivative divided by $3Zm_0\theta$ at the origin. Look for a single functional killing the positive derivatives, or a geometric way to construct a global two-form. An argument on compact cycles in this open can succeed without resolving the remaining point contributions. Alternate with the [full moving residue construction](cyclic-prym-wave.md#the-moving-term) and keep the [simultaneous marks](cyclic-prym-simultaneous.md) available.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_lines wave_targets wave_secants wave_fiber; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy, PyYAML and Singular 4.4 on `PATH`. Expect eight checks of length 284 with zero singular length and the two degrees above.

## Previous secant checkpoint

**[Moving secants at infinity](cyclic-prym-wave-secants.md).** Two transverse triple-root points give a line that lifts to all orders and moves with the coefficients. There is a single geometric family of 66 pairs. The limit (5) of the marked relative form on its open surface is the derivative of the slope times a common factor. The 26 derivatives are independent over the constants. The geometry requires review. **The global period, the full wave equation and the protected certificate remain open.**

### First constructive step

Try to lift a two-form from the secant surface or produce a constant period with nonzero value there. Use the [principal part calculation](cyclic-prym-wave-secants.md#a-way-to-use-the-special-fiber) for the elliptic mark. Include the other components of the fiber, in particular the limit $c\to\infty$ in the plane chart with $y=(x-st)/c$. In this chart the invariant $I$ has order at least two in $1/c$ and $J$ limits to $-(x^6+t^6)/z$. Compare their values at pairs of roots of the binary sextic. Keep the [simultaneous construction](cyclic-prym-simultaneous.md) available for another source of global two-forms.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_secants; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy and PyYAML. Expect Jacobians 11 and 5, agreement through order nine at both primes and secant velocity determinants 113 and 701. See the linked notes for prior checks.

## Previous simultaneous checkpoint

**[Simultaneous elliptic coordinates](cyclic-prym-simultaneous.md).** Use several weighted lines through one moving point of $X$. Four elliptic marks give independent coordinates by the determinant 11 modulo 13. The total relative degree in (5) is 864. The moving construction reduces to three constant-period tests (3)–(4) on surfaces over $E^2$. Passing one suffices. The geometry requires review. **The periods, the full wave equation and the protected certificate remain open.**

### First constructive step

For the first surface in (3) use the slice $g_3=p$. The contraction (7) gives a nonzero local product with the differential of the second mark, but the error (8) needs correction. Seek a closed two-form or a constant period in (4). Study the components over the common root and the double-root locus before computing a large system. Another approach is the [single branch sum](cyclic-prym-wave-branch.md) with the two moving coordinates from the [critical-value factorization](cyclic-prym-wave-critical.md#the-weighted-lines-and-the-pole-of-the-proposed-correction).

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in root_lines frame_product frame_mark simultaneous; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy and PyYAML. Expect total relative degree 864, evaluation minors $4,10,1,11$, ratio determinant 11, normalized motion 9 and closedness error 10. See the linked notes for prior checks.

## Previous checkpoint on one branch sum

**[One branch sum](cyclic-prym-wave-branch.md).** On a finite cover of the threefold of lines use a holomorphic one-form and two-form. Compute the scalar residue sum (2) on the generic curve, including trace and parity. A single fixed differential from $Bx^3$ and the single base direction $\partial_A$ detect all 26 compact outputs. A nonzero scalar for one pair suffices. The one-form must restrict nontrivially to the curve, even after arbitrary finite covers. Thus the [restricted two-variable test](cyclic-prym-wave-jacobian.md#the-test) is closed by the opposite-character calculation. The geometric arguments require review. **The full wave equation and the protected certificate remain open.**

### First constructive step

Study the successful example (11) in the new note. Find a covering curve with a map to the fixed elliptic curve and a second source for the relative component of a holomorphic two-form outside the cylinder. Try the two moving coordinates from [the factorization](cyclic-prym-wave-critical.md#the-weighted-lines-and-the-pole-of-the-proposed-correction) together or a new incidence with another curve. Use (2) to check interaction with the weighted lines. Another option is the previous [product test on a fourfold](cyclic-prym-products.md), which also allows arbitrary algebraic poles.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_lines wave_jacobian wave_compact wave_branch_sum global; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint 0.9, NumPy, SymPy, PyYAML and C++17. Expect the two branch sums to agree, the three opposite-character minors to be $894,422,955$ and the scalar test determinants to be 191 and 945 at 1009 and 1013. See the linked notes for the earlier arithmetic checks.

## Previous checkpoint on products of two-forms

**[Two closed two-forms on a cover](cyclic-prym-products.md).** The new test (2) asks for closed skew arrays with a sum of Pfaffians equal to the volume coefficient modulo ordinary divergence. Arbitrary algebraic entries and poles are allowed. Over the protected field use $vx\Omega_X/T^2$. The same test works for the four-form on the product with the elliptic curve in [the level integral](cyclic-prym-wave-integral.md#from-the-integral-to-moving-intersections). The compact test (3) just requires one nonzero cup map on $H^2(\mathcal O)$ of a cover. An extraction argument with the group at 37 gives the divisor in compact cohomology. The equivalences require mathematical review. **There is no protected certificate yet.**

### First constructive step

Use the split example (7) to look for a mixed relation that extends away from the split locus. Try changing the two surfaces together or using sums with mixed terms in (2). Include the quartic pair coordinates of [the three quadratic labels](cyclic-prym-wave-integral.md#three-targets-with-no-correction). Another possibility is to construct a cover directly by controlling the direct image of its structure sheaf and the cup map. Seek a relation with room for differentiation and specialization. The weight and rank restrictions in the new proof can help identify which covers to try.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in dual global wave_lines wave_integral products; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The new replay checks the split determinant, Pfaffian identity, widths and five exact examples for divisor extraction. See the linked notes for the comparison arguments and further arithmetic replays.

## Previous checkpoint on closed level integrals

**[An elliptic integral of closed moving residues](cyclic-prym-wave-integral.md).** There is a closed construction at each general level. Vary the level on one elliptic curve and its integral in rational de Rham cohomology gives exactly the 26 protected coefficients. Equations (5) and (7) give the remaining contribution. For three quadratic labels the identity holds directly with no exact correction. The spatial two-form in (8) there is holomorphic on a general surface. The geometric arguments are for review. **There is no protected certificate yet.**

### First constructive step

Work with (8) of the new note for $M=tx$ or either other quadratic. Investigate representing this four-form by products of two absolutely closed algebraic two-forms modulo exacts on a finite cover. Test the sufficiency of such products by the large group at 37 and polarizations on degree two. Also try combinations of relative forms, allowing cancellation between levels and varying the auxiliary family. The new elliptic integral explains the required coefficient and the motion of the six marks. The trace of the remaining term still needs a primitive.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_log_lift wave_integral; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. Expect matrix rank 282 and 13 generators at each of eight specializations, the exact elliptic identities, the 26 affine coefficient checks and the three simplifications. Both six-point comparisons at 13 and 19 are included.

## Earlier checkpoint on the log field

**[Logarithmic vector fields and moving intersections](cyclic-prym-wave-log-lift.md).** A spatial polynomial division problem with a wedge condition on the residues is equivalent to the protected test. The field may include both base derivatives. A construction using only spatial derivatives and a common divisor of weighted degree at most 56,337,120 suffices in the converse. This is a bound on the auxiliary spatial divisor only. The argument is for review. **There is no protected certificate yet.**

### First constructive step

Use (1) together with the divergence identity (2) of the new note. Seek a moving section on which the residue is already a closed wedge, allowing the elliptic factor or the two-form to move in both base and spatial variables. The example gives trace $1/9$ in a different family. In the protected pencil the elementary field gives all targets but its residues fail closedness. Investigate corrections by zero-target fields, and whether a useful construction on a larger family can be propagated to the protected coefficients. Keep the [compact product test](cyclic-prym-wave-compact.md) as a way to accept any nonzero projected symbol without prescribing a target.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact wave_log_lift; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The last replay gives $1/9$ over the rationals and 7 modulo 37 for the auxiliary examples. The two protected seeds give 8 and 12 for $xt^4$, with 26 comparisons each and 23 and 25 nonzero traces.

## Earlier checkpoint on compact symbols

**[The compact product test](cyclic-prym-wave-compact.md).** The compact image of the two-variable system in the required characters is exactly the 26 targets. On any finite base change one holomorphic one-form and one compact class of type $(3,1)$ on a fivefold suffice if the projected product is nonzero in the generic fiber Jacobian ring. One can also use holomorphic two-forms on the family of lines. The proof uses adjunction on the total family and two rescalings at $D=0$. The argument is for review. **There is no protected certificate yet.**

### First constructive step

Seek a compact input on a finite cover or use the pole test at the end of the new note for meromorphic pairs. It suffices to make the projected product nonzero, with no prescribed numerator. In parallel with that strategy, recover the missing entry of a [closed pair](cyclic-prym-wave-jacobian.md) by differentiation along the kernel of a scalar one-form. Check recovery with the explicit pair (3) there. Use it to design a construction with coupled forms. The two-variable method is sufficient. Retain the option of [other moving points](cyclic-prym-wave-moment.md) for the full wave equation.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian wave_compact; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The basis counts are $16+3+3+4$. The ranks in the two rescalings are $19,10$, jointly 25 with three further columns at first order.

## Earlier checkpoint on the two-variable test

**[A two-variable system and an explicit closed pair](cyclic-prym-wave-jacobian.md).** The line correspondence detects all of a rank-41 character of a sextic threefold. A sufficient test for the full wave equation uses pairs of weight-five polynomials with 13 algebraic and 28 first-order equations in just $z,A$. It is equivalent to the wedge construction with one-forms from finite covers of the parameter surface. The common surface at infinity supplies one closed pair. Its multiplier for the nine-term target has the explicit defect (4). The argument is for review. **There is no protected certificate yet.**

### First constructive step

Construct coupled closed pairs and closed multipliers satisfying (2). The square pencil in $A$ and the universal pair (3) give a starting point. Try propagation by differentiating in auxiliary coefficients preserving a surface, and use finite differentiation to recover an unknown pair from its wedge with a chosen one-form. Retain the option of allowing one-forms from the entire [line family](cyclic-prym-wave-lines.md) or seeking [one nonzero elliptic trace](cyclic-prym-wave-moment.md). The two-variable restriction is a sufficient strategy.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave_targets wave_lines wave_jacobian; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. Both cylinder jet ranks are 41 on the combined columns. At the two samples modulo 1009 the joint ranks are 26 and 13, with second derivative minors 782 and 471.

## Earlier checkpoint on degree and pullback

**[A degree bound and an equivalent equality test](cyclic-prym-degree.md).** An effective correspondence acting on the protected sign by $c$ gives the certificate if $|c|^2>d_1d_2$, with $d_i$ the two projection degrees. In the case $d_1=d_2=c>0$ it suffices to show that the pullbacks of the fixed class differ on a resolution. Such an equality case with differing pullbacks is also necessary, by translation on the frame product. For three marked orbits of intersections with a rational curve there is a triangle test on degrees. The example computes two triples and shows why the fixed direction in that family forces the triangle anyway. This is a mathematical argument for review. **There is no protected certificate yet.**

### First constructive step

Seek a correspondence near or beyond equality with the two blocks of projective directions both moving. Use the degree and divisibility tests, including multiple maps on a common source. Look for geometric relations or specializations that can be proved without constructing a high-degree denominator. Retain the alternative of [recovering moving poles from the target](cyclic-prym-wave-recovery.md), or constructing [one nonzero elliptic trace](cyclic-prym-wave-moment.md). The goal on either side is a positive relation.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in frame_product frame_mark contacts; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. The new replay checks the directions $12,336,36,96,420$ modulo $1009$ and the two triangle discriminants $221184,414720$.

## Earlier checkpoint on finite recovery

**[Recovery by differentiating the desired output](cyclic-prym-wave-recovery.md).** Given the polynomial of the levels, a rank condition gives the coefficients of the moving primitive by finite differentiation. It holds with two derivatives for two general levels and three derivatives for three. An analytic solution with these prescribed algebraic levels then gives a rational primitive. The extra compatibility equations are essential. Independently, a successful support in the smooth construction must carry at least 19 independent solutions invisible to the absolute one-form tests. These are two different ranks. The arguments are for review. The protected certificate is still open.

### First constructive step

Seek a geometric source of the closed two-forms, including the 19 directions in (6) of the new note. One possibility is a moving relation from an auxiliary presentation as in the off-paired proof. Another is to build a family of curves on a surface supplying these forms. Use (2) to reconstruct coefficients if level equations are prescribed, or the [linear recurrence](cyclic-prym-wave-series.md#a-linear-recurrence-in-place-of-the-separate-levels) if only sums are accessible. For a global construction the [one elliptic trace](cyclic-prym-wave-moment.md) suffices. Vary the geometry if it offers a better route than the complete intersections. General motions already realize many low derivatives, so prioritize algebraic or structural constructions over matching more jets.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse wave_targets wave_lines wave_moment wave_transport wave_series wave_recovery; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The last replay compares all 25 tangent columns at the first level, checks the scalar determinant $595$ modulo $1009$, and gives the two recovery rank tables.

## Earlier checkpoint on sums of moving levels

**[Linear equations for sums of moving levels](cyclic-prym-wave-series.md).** The new recurrence (6) in $n$ uses two base derivatives and no unknown positions. Algebraic generating functions for the 56 input coefficients of its lift would give a protected certificate by (8). The sums of the [preceding moving solution](cyclic-prym-wave-transport.md) give rational generating functions over a spatial completion. The remaining task is control of their coefficient field. The new note also gives a model with an explicit rational primitive and a nonzero elliptic moment, allowing a family of curves varying with $a$. Its rescaling in $z$ does not directly match our fixed data. The arguments are for mathematical review. The protected certificate remains open.

### First constructive step

Study (6)–(8) in the new note. Try constructing the generating functions over the actual base by transporting the example (9), or use a different algebraic family. Look for a structural proof of rationality after tracing. Exploit the freedom of the first-order linear system and of the target. The scalar pair in the previous note gives the prescribed $M$ directly. A single nonzero compact target, for instance the pair for $Ru^3$, also suffices. Verify candidate primitives by direct divergence. The earlier [global moment criterion](cyclic-prym-wave-moment.md) is useful for finding or testing a geometric construction.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse wave_targets wave_lines wave_moment wave_transport wave_series; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new determinants are $350,17,370,20$ modulo $1009$. The last script also checks the transport minor $967$, telescoping for symbolic $n$ and the model primitive.

## Earlier checkpoint on the spatial completion

**[A moving solution in a spatial completion](cyclic-prym-wave-transport.md).** The new construction gives the full prescribed scalar of [wave equation (8)](cyclic-prym-wave.md#the-moving-term) and all 26 compact variations over $\mathbb Q(a)((z-8))(x,u)$. The vector before division by $W$ has denominator of degree at most 372 in $x,u$. There are 31 moving levels $J=d_j(z,a)r^3$ on $r^2=I$. At each level there are twelve positions. The residue is closed and regular on the complete curves over a small bidisc. The transport determinant is $967$ modulo $1009$. The argument for all orders is for review. **The coefficient series in the spatial variable $z$ have not been proved algebraic. The protected problem remains open.**

### First constructive step

Seek algebraic solutions or algebraic sums in (6)–(10) of the new note. Study the linear maps in the level parameter $d$, including what happens when levels coalesce. Try combining them by a trace or a correspondence on a curve of levels. A finite algebraic extension suffices. Permit extra levels, gauges and other supports. Equation (11) uses the original scalar, and targeting any one nonzero compact variation also suffices. Check actual closedness and the full traced contribution. Specialization of an auxiliary coefficient is different from evaluation of a series in a spatial variable. The [global moment](cyclic-prym-wave-moment.md) remains available for global holomorphic constructions.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse wave_targets wave_lines wave_moment wave_transport; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The last replay checks tangent determinants $22,310$, the 62 individual divergence tests, the transport determinant $967$ and both target solves. The tests are exact in $\mathbb F_{1009}$.

## Earlier checkpoint on the single moment

**[A single elliptic moment](cyclic-prym-wave-moment.md).** The new test for the fixed certificate is to construct a point with a holomorphic two-form $\sigma$ giving $\operatorname{Tr}(u^2\eta_e\wedge\sigma)\ne0$ after parity. The trace lies in the line (4). The same expressions with $1$ or $u$ vanish. This is a test on forms with no differentiation of $\sigma$ and no adjoint solving. The proof uses the full [compact inverse theorem](cyclic-prym-wave-inverse.md) and specialization of the elliptic pairing on a family of proper curves. For the previous 24 moving poles the new trace is calculated by (11). Fixed osculation at infinity leaves no holomorphic form on the indicated base with the required character. The geometric proofs are for review. There is no protected certificate yet.

### First constructive step

Use (10) of the new note. With three finite positions their individual weights are prescribed by the differences of the coordinates. Try to realize them simultaneously on a covering threefold. Inspect the pole of (4) at $x=\infty$ to find the useful branches, and consider the freedom to vary the osculation or use another elliptic comparison. Check the full traced moment on any candidate. The goal is to construct a nonzero moment, with any number of positions. The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse wave_targets wave_lines wave_osculation wave_moment; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The last replay checks the universal coefficient functionals, the seven contributing labels, residue ranks $3,4,8,9$, the 26 moment pairs and the tangency minor $205$ modulo $1009$.

## Earlier checkpoint on the logarithmic test and osculation

**[A direct test for the full adjoints](cyclic-prym-wave-log.md) and [24 moving poles from one osculating quadratic](cyclic-prym-wave-osculation.md).** For logarithmic residue forms, zero modulo the wave operator and all seven third-order adjoints is equivalent to five linear equalities and a divergence identity. This uses a Hodge filtration argument with no bound on the poles of adjoint inputs. The new sum of 24 terms has rank three modulo the original differential and its first derivatives. It survives all adjoints for any nonzero logarithmic input before the required trace. The three choices of quadratic together span the four directions of weight through five in that quotient. A [different choice of two cubics](cyclic-prym-wave-split.md) in the smaller pencil lands in an elliptic direction. The geometric proofs are for review. The protected certificate remains open.

### First constructive step

Seek holomorphic two-forms in the character of (8) of the [osculating calculation](cyclic-prym-wave-osculation.md#the-prescribed-trace), allowing the point of osculation to vary. Apply the new test after the full trace and parity operation. To guide the construction, compute the restriction of the compact classes in $H^1$ of absolute three-forms on the generic proper curve. Check whether the four directions above are forced simultaneously by the [compact inverse theorem](cyclic-prym-wave-inverse.md). Use the [absolute lifts on the lines](cyclic-prym-wave-lines.md#why-this-is-a-compact-trace) for comparison. The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_poles wave_seven wave_coefficients wave_nonic wave_split wave_osculation; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. Each of $1,374,634$ modulo $1009$ gives 24 simple moving positions, three successful comparisons to the original formula and rank ten including three exact and four initial columns. Their combined rank is eleven.

## Earlier checkpoint on split levels

**[Closed residues from a split level](cyclic-prym-wave-levels.md).** The determinant identity (1) produces a moving pole and a closed residue from $B=GH+C R^6$. On a model nonic family, seven independent compact contributions survive the proper connection quotient for generic moving positions. The proof uses specialization with arbitrary denominators. For the [protected nonic](cyclic-prym-wave-nonic.md) six leading branches give exactly the top weighted part of $x^3\partial_n p$. Their expansions show why using only levels $p=C(A,t)$ cannot extend this construction. The geometric arguments are for review. No full protected identity is known yet.

### First constructive step

Keep the leading solution (5) in view. Seek a moving level with the sixth-power factor or a change of the two base coordinates that gives a nonzero determinant. The coefficient of $x^{12}$ in $p$ is a cubic with a double root. A term in $x^2$ in $R$ can change it while keeping the six leading positions. Test whether the freedom in the other two directions of the [full simple-pole criterion](cyclic-prym-wave-nonic.md#two-algebraic-congruences-and-one-differential-congruence) can continue the leading identity. Reassess alternatives including the [original wave test](cyclic-prym-wave.md#the-moving-term) and the [single-period test](cyclic-prym-wave-critical.md). The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_seven wave_wedge wave_nonic wave_levels; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new replay checks the model identities and both weighted parts. At $A=38,t=3$ modulo $1009$ the two values on the bounded branches are $790,496$. Two proper nonempty subsets survive the first trace coefficient and none survive both.

## Earlier checkpoint on the nonic projection

**[A rational vector field with simple poles](cyclic-prym-wave-nonic.md).** The protected problem is equivalent to (2) on a rational four-variable field. All poles in one variable can be simple, away from the nine finite branch values. The prescribed entries at infinity give a polynomial test (8) with two algebraic congruences and one first-order congruence. The algebraic part can always be solved by adjoining eight displayed moving positions. This uses the full proper group for a new projection and absorbs the connection terms. The proof is for mathematical review. The closedness part remains open, and there is no protected certificate yet.

### First constructive step

Try to construct a pole divisor and a closed residue with nonzero compact image. For example, examine a level $B=C(u,v)$ on which $du\wedge dv/C^{1/6}$ is available. Look for splitting or another mechanism to keep a nonzero image after trace. Test the effect of the special cubic-discriminant form (1), including through a family of presentations with motion at fixed coefficients. Keep the [single-period approach](cyclic-prym-wave-critical.md) and the [original full wave test](cyclic-prym-wave.md#the-moving-term) in view. The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_seven wave_wedge wave_nonic; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new replay checks the degrees nine and six, squarefreeness and moving determinants $331,518,470,557$. Independently the tangency and branch interpolation determinant is $951$ modulo $1009$.

## Earlier checkpoint on the seven coefficients

**[A seven-coefficient basis and a test of the critical positions](cyclic-prym-wave-coefficients.md).** The kernel in the second wave system is computed from sixteen polynomial coefficients by a change of basis with determinant $248832 b^2(b^2-c)$. Six moving positions associated to the critical values of $w^3+w$ plus one further position generate all the adjoint corrections by exact residues. However, on the marked cover with the actual twist the six positions give no holomorphic two-form in the required character. These arguments are for review. There is no protected certificate yet.

### First constructive step

Use the polynomial basis in the [closedness system](cyclic-prym-wave-wedge.md#first-order-equations-for-the-remaining-residues). Seek positions giving a cover with a holomorphic two-form, guided by the [branch tangency condition](cyclic-prym-wave-coefficients.md#a-tangency-condition-for-constructing-positions). Try arranging a factorization or a new projection that provides the form directly. The goal is a non-exact term with a surviving compact image. Reassess other constructions, including the [single-period criterion](cyclic-prym-wave-critical.md) and enlarged moving presentations. The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_seven wave_wedge wave_coefficients wave_branch; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The last two replays give the proper minor $266$, coefficient reduction rank $49$, moving determinant $542$, squarefree degree $59$ and plane rank $760$ modulo $1009$.

## Earlier checkpoint on the moving generators

**[Nine moving points absorb all adjoints](cyclic-prym-wave-wedge.md).** In [equation (8)](cyclic-prym-wave.md#the-moving-term) an explicit choice of nine moving positions with exact residue two-forms generates exactly the image of the wave operator and all seven third-order adjoints. Seven positions work in the [second quartic pencil](cyclic-prym-wave-seven.md). The proof for review gives a first-order system (6) and an equivalent test (5) by direct matching against closed residues. The [compact target](cyclic-prym-wave-targets.md) still needs a non-exact contribution. No protected certificate is claimed.

### First constructive step

Use the freedom in the additional positions to construct closed residues for (5). In the smaller system the critical points of $w_1^3+w_1$ suggest the six positions with $Q(-3,t)=0$. Test whether these can carry the desired two-forms. Seek a polynomial version of (6) with simple denominators by varying the coefficients of the cubic. Continue to reassess other constructions, including the [single-period criterion](cyclic-prym-wave-critical.md). The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_descent wave_targets wave_lines wave_seven wave_wedge; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The two moving determinants in the last replay should be $406,66$ modulo $1009$.

## Earlier checkpoint on the second quartic pencil

**[A second quartic pencil with seven derivatives](cyclic-prym-wave-seven.md).** Pairing the roots of a different quartic gives a genus-four family with two new cube identities. Together with the usual section at infinity they account for three independent elliptic directions. The new full system has seven basis elements. It includes three second-order and three third-order adjoints, moving poles and a correction for the varying leading coefficient at infinity. Each of four protected targets uses only the derivative in the constant term on one chart. This is a mathematical equivalence for review. A moving relation and the protected certificate remain open.

### First constructive step

Use the smaller system to seek one nonzero combination of the four right sides in [test (7)](cyclic-prym-wave-seven.md#operators-elliptic-projection-and-moving-points). Study the constant-term variation via the cubic $w_1^3+w_1$ in [the section calculation](cyclic-prym-wave-seven.md#two-new-sections). In particular try the finite correspondences over the two critical values and the moving elliptic points above them. Test whether they can be combined with the full adjoints. Continue to consider the [product and single-period approach](cyclic-prym-wave-critical.md) and alternative universal constructions. The strategic guidance above remains in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_descent wave_targets wave_lines wave_seven; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. In the last replay the elliptic minor is $143$ and the two full determinants are $456,248$ modulo $1009$.

## Earlier checkpoint on a single algebraic period

**[One moving coordinate and a local period test](cyclic-prym-wave-critical.md).** The full wedge decomposition through one coordinate is equivalent to algebraicity of all the relative periods. A single nonzero algebraic period would already suffice by the pairing criterion. At the [moving elliptic point](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar), two critical germs rule out the full decomposition through that coordinate on the indicated components, including arbitrary finite covers of the coordinate. This answers the closed-correction question there. The proof for review gives a product example with the same local behavior where one pairing succeeds. The pairing and protected certificate remain open.

### First constructive step

Aim for a single nonzero [pairing](cyclic-prym-wedge.md) on a cover of the line threefold. On the chosen pencil this is a search for one algebraic solution of the minimal relative equation. A different approach is to use more than one coordinate in the wedge decomposition. In [formula (4)](cyclic-prym-wave-critical.md#the-weighted-lines-and-the-pole-of-the-proposed-correction), the independent elliptic differential $da/\xi$ is regular and nonzero at both critical germs. Seek forms using the moving line coefficients and keep track of the trace. Reassess other geometric approaches to the full wave equation as well. The strategies and limits above remain in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave_system wave_descent wave_inverse wave_targets wave_lines wave_critical; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. At the new seeds modulo $23,29$ the line determinants are $17,25$ and the normalized Hessian determinants are $5,19$. The leading variations for $N_9$ are $22,17$, checked in two ways.

## Previous checkpoint on weighted lines

**[Weighted lines on the wave cover](cyclic-prym-wave-lines.md).** A second elliptic map detects the compact targets. The new proof for review gives the trace of all 26 as holomorphic three-forms on one threefold, each computed by a seven-by-seven linear solve. Two étale seeds give nonzero values, also checked by two residue methods. This yields an equivalent product and wedge test. The prescribed $M$ gives an explicit moving elliptic point and a factorization (12). The two-form there has a nonzero derivative. A supporting relation and the protected certificate remain open.

### First constructive step

Use [the moving point](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar) to seek a correction to (12) by a closed two-form, possibly on a cover with additional markings. One can also aim for a sum of products or any nonzero pairing by [the wedge test](cyclic-prym-wedge.md). With $q=(a+1/k^2)/z^2$ constant along $V_0$, try separating the $s,q$ differentials from the elliptic motion, retaining the twist in $a$. A trace must account for all the radical characters. Use the new family as an opportunity to construct a genuinely moving term in [equation (8)](cyclic-prym-wave.md#the-moving-term). The strategies and limits above remain in force.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave_system wave_descent wave_inverse wave_targets wave_lines; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The line replay gives determinants $10,9$ and sums $8,12$ at $13,19$, respectively. For each prime it compares the branch sum, the sum at $b=0$ and the leading derivative for all 26 targets, and checks the sum from the first elliptic map vanishes.

## Previous checkpoint on compact targets

**[Explicit compact targets for the full wave equation](cyclic-prym-wave-targets.md).** The new proof for review uses a 26-parameter family preserving the section $y=0$. Its simple form extends over the pencil after blowing up $x_0=y=0$. Differentiation gives a basis of the compact part from the previous checkpoint. The prescribed $M$ is a nonzero combination, even modulo all seven adjoints and the wave operator. Thus genuine moving contributions are needed. Any nonzero constant combination of the displayed targets will suffice. The moving relation and certificate remain open.

### First constructive step

Seek a geometric construction producing one of these classes. Work over the actual cover, using a multisection carrying holomorphic two-forms and testing one pairing by [the inverse theorem](cyclic-prym-wave-inverse.md#how-to-use-the-result), or construct a moving relation on an enlarged family. One possibility is to use $4I^3-J^2=27z^2D^3P$ to make a correspondence with a surface. Account for the elliptic trace projector. Also try producing one relation by varying a presentation of the whole equation, as in the accepted off-paired proof. Check the [earlier construction](cyclic-complete-intersection.md) and [fixed quadric example](cyclic-determinant.md) before repeating those methods.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs wave_system wave_descent wave_inverse wave_targets; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The last test checks all 26 variations, 676 quadratic terms, the nine-label divergence and the ranks $3,11,12$ modulo 1009.

## Previous checkpoint on the compact image

**[The compact part of the wave quotient](cyclic-prym-wave-inverse.md).** The new argument for review identifies exactly 26 dimensions from compact $(3,1)$ forms with the required characters, modulo the wave operator and all seven third-order adjoints. It gives the converse of the [compact contribution test](cyclic-prym-wave-descent.md). One successful closed point would already furnish all 26 directions by varying its holomorphic two-form. The point and the protected certificate are still missing.

### First constructive step

Identify the [prescribed scalar](cyclic-prym-wave.md#normalization) $M$ inside this space. Track the nine-term variation and if possible all 26 labels on proper families. Blow up the pencil $[x:y]$ before taking the simple residue with numerator $T/y$. The volume contributes a compensating factor $y$. Try differentiating the two correspondences over the parameter of the deformation by $yN/T$ and control any boundary terms. Then use the compact image to test a construction, looking for a multisection with holomorphic two-forms and nonzero pairing or a universal moving relation that specializes.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_inverse; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint. The new check gives degrees $51,63$ and coprimality modulo 1009, rank two on the critical graph and at infinity, and resultant bidegrees $(96,178),(120,176)$ with the two stated gcds over the rationals.

## Previous checkpoint on traced moving terms

**[A moving term that survives the full trace](cyclic-prym-wave-trace.md).** The new construction for review uses all 18 scale choices and six marked roots. Its outputs are $M$ times rational functions in $x,z^2,a$. They are independent modulo the wave operator and all seven adjoints, even though differentiating in the pole parameter gives zero there. These two-forms give weight six after Gysin. The protected weight-four class and the certificate remain open.

### First constructive step

Seek a source of compact two-forms on the actual point fields. One approach is a correspondence with a surface carrying the requisite character. Use the full equation $R^6=hP(x,u,z,a)$ for a point of the [curve family](cyclic-prym-wave-descent.md#the-space-and-the-trace). For a graph $u=f(x,z,a)$ write $F=hP(x,f,z,a)$ and test $\theta=\iota_b(dx\wedge dz\wedge da)/R$ using $6F\operatorname{div}b=b(F)$ and compact regularity. A multisection or another surface fibration may give more room. Look for a relation that survives trace in the same construction, using the [compact criterion](cyclic-prym-wave-descent.md). To use coefficient differentiation, vary the ambient equation as in the accepted proof.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_descent wave_trace; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint. The new check gives $339,859$ for the scaled Jacobian and $D$, $756,536$ for the collision derivatives and $146$ for the slice determinant modulo 1009.

## Previous checkpoint on compact descent

**[One compact moving contribution suffices](cyclic-prym-wave-descent.md).** This is a sufficient criterion for review. In the full wave equation take the trace to the original point field, project to the primitive sixth-root character and average under $\beta$. If any sum from holomorphic two-forms survives modulo all adjoints, the pairing and Prym correspondences give a protected certificate. The proof includes the boundary at infinity, the inverse on two families of surfaces and the incidence product on a quasi-finite open. A qualifying sum and Lean solution remain open.

### First constructive step

Couple a logarithmic residue to the actual root $W$ by taking $d\log(A-A_0)\wedge d\log(B-B_0-s W_t)$, summing with the character weights and tracing the remaining scale choices. Test nonvanishing at a transverse collision after the trace. This tests the descent part of the criterion. For a solution require compact holomorphic residues at the same time, or a sum meeting the [cancellation condition](cyclic-prym-wave-descent.md#a-version-allowing-cancellations). The [auxiliary double planes](cyclic-prym-wave-motion.md) already give holomorphic input on a different cover.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in traces pairs wave wave_system wave_descent; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new surface check gives squarefree product of degree 48 and determinant 488 modulo 1009.

## Previous checkpoint on the full wave system

**[A single moving point outside every adjoint image](cyclic-prym-wave-motion.md).** The [full system](cyclic-prym-wave-system.md) gives explicit third-order operators, a first-order equivalent and a formula for arbitrary moving contributions. At $t=C$ a transverse collision proves that a residue survives modulo the combined images of all adjoints. Degeneration of a double plane gives whole spaces of independent contributions from holomorphic two-forms, including 78 in degree 28. The example has an auxiliary character and does not yet descend to the protected $M$. Geometric arguments are for review. No protected certificate or Lean proof is known.

### Next constructive step

Build a moving relation that survives tracing to the specific cover in the [normalization](cyclic-prym-wave.md#normalization). For the new examples the extra square root changes the sign and averaging kills the output. Look for a geometric source tying the point and the two-form to the same twist as $M$, or a propagation argument on one family containing the prescribed member. Test actual nonvanishing after descent. In the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) the coefficient derivatives propagate an independent moving relation in the universal family before specialization. The auxiliary coefficient shifts used here still need such a relation in the protected component.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in wave wave_system wave_poles; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and python-flint. Expected row ranks are $8,57,157$, the leading determinant is $509$, the slice determinant is $884$ and the independent rational reduction gives minor $830$ modulo 1009.

## Previous checkpoint on the exceptional conic

**[The exceptional conic](cyclic-prym-conic-zero.md).** On $U/y^2=0$ the twelve zeros of $W$ give independent motion conditions of rank 11. There is no holomorphic two-form of the inverse character. This closes the case where $R$ is undefined. The geometric interpretation is for review. No protected certificate or Lean proof is known.

### First constructive calculation

Compare the [off-paired relation and propagation](https://github.com/hodge-computer/sextics/pull/325) with the [nine relative classes](cyclic-prym-wave.md#the-ten-relative-classes). Use the full third-order system to search for the first exact relation and test a moving contribution in (8). Seek parameters in which that relation differentiates to the required density and verify the specialization hypotheses. The other conic collisions and the separate study of algebraic curve classes on linear surface sections are paused.

### Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_conic_zero.py"
python3 -B "$d/cyclic_prym_wave.py"
python3 -B "$d/cyclic_prym_wave_poles.py"
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. The new test gives degree twelve, squarefree, rank eleven in both characteristics.

## Previous checkpoint on moving conics

**[Moving conics](cyclic-prym-conic-quotients.md).** On every smooth conic algebraic over $Z,a$ where $U$ has six distinct zeros and is coprime to $W$, the threefold $Y^6=4U^3-W^2$ has at most six holomorphic two-forms of character $\zeta^{-1}$. The primitive pair therefore has zero protected projection. This allows repeated roots of $W$ and of the branch polynomial. The geometric arguments are for review.

The [ordinary motion calculation](cyclic-prym-conics.md) rules out infinitesimal preservation of both plane invariants on any smooth conic. The [limit at infinity](cyclic-prym-conic-limits.md) bounds stationary ramification. Together these force a [quadratic or cubic intermediate map](cyclic-prym-conic-critical.md) if there are at least seven forms. The final calculation excludes both by exact resultants.

### First unresolved calculation

Test the remaining conics. At a collision of two zeros of $U$ with $U,W$ still coprime, the stationary bound loses one unit. Examine the limiting contact patterns and possible intermediate maps there. For common zeros of $U,W$, include the extra order and motion conditions at the roots of $G$ and recompute the degree of $R$. The conic $U/y^2=0$ is a separate case. Seek a construction with a nonzero protected image, or a moving term in (8) of the [wave calculation](cyclic-prym-wave.md). Higher genus and the [line field](cyclic-prym-two-ideals.md) remain open. No protected certificate or Lean proof is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in plane_covers plane_lines conics conic_limits conic_profiles conic_quotients; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy and python-flint. Expected new ranks modulo 1009 include 4526 on the reduced matrix, 525 on the limiting lines and five on the six tangent matrices. The final pairs of resultant degrees are 124 and 122, then 304 and 362.

## Previous checkpoint on plane covers and moving lines

**[Plane covers and the opposite-point quintic](cyclic-prym-plane-covers.md).** In the plane $(x,v,y)$ over $Z,a$, use $Y^6=G=4U^3-W^2$. At opposite elliptic points the equal values of $W$ give a smooth quintic. Its pulled-back threefold has no holomorphic two-form transforming as $1/Y$. The same holds for vertical limits retaining the full plane. The primitive pair of sixth-root characters on these threefolds has zero protected projection by the rank argument.

**[All moving lines](cyclic-prym-plane-lines.md).** Every line algebraic over the two parameters fails the holomorphic projection test for this pair. The maximal minors of (2) cut out a scheme of length 31, and the actual motion test accounts for every candidate. For rational plane curves of arbitrary degree, wedging with an elliptic differential forces the velocity equations (2) and (3) even with repeated branch roots. Both notes are for review.

### First unresolved calculation

Test smooth moving conics using the [24 by 21 matrix](cyclic-prym-plane-lines.md#a-test-for-rational-curves-of-any-degree). For a conic $F$ of deficient rank, require $V(F)=0$ on $F$ with parameter derivatives compatible with motion inside the rank locus. Identify components with enough independent directions before attempting lifts. Look for a genuine holomorphic projection or a moving term in (8) of the [wave calculation](cyclic-prym-wave.md). Higher genus, exceptional geometry over smaller subsets of a special plane and the [line field](cyclic-prym-two-ideals.md) remain open. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs fibers plane_covers plane_lines; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy, PyYAML and python-flint. Expected ranks modulo 1009 for the new replays include 212 for the quintic, 132 for the ordered pairs, and 204 and 369 on the two line charts.

## Previous checkpoint on elliptic fibers and multisections

**[An elliptic curve behind the first integrals](cyclic-prym-fibers.md).** At fixed $U,Z,a$, completing a square gives $E:H^2=U+h^2y^2-\ell y^3$. The function $W$ on $E$ has degree 24. The cover of the parameter surface over geometric generic $(U,W)$ has full symmetric group. The resulting curve above $E$ has genus 121, with just eight holomorphic forms of the character in (2). The group of rational sections of $E$ is infinite cyclic over the indicated field.

**[Multisections depending on the elliptic parameter](cyclic-prym-multisections.md).** For any algebraic point varying only with $S=\sqrt U$ and $\delta=S\ell/h^3$ as specified there, the geometric generic $W$ fiber on the resulting surface is integral. In particular holomorphic two-forms with coefficients algebraic over $(U,W)$ multiplying $dU\wedge dW$ cannot give the required projection on those threefolds. Both notes are for review.

### First unresolved calculation

Seek points on $E$ using a second parameter on the surface. Test the equality $W(H)=W(-H)$ away from $H=0$ by writing $W=(P_0+H P_1)/y^6$. The equation $P_1=0$ is quadratic in $U$. Study the resulting threefold, including the two sheets over $H^2$ and the sixth root $Y$. Check for a holomorphic two-form giving a nonzero projection, or a moving term in (8) of the [wave calculation](cyclic-prym-wave.md). More generally consider $W(Q)=W(nP-Q)$ with $P=(0,\sqrt U)$ on $E$ in $(y,H)$ coordinates. The full third-order adjoint test and the [line field](cyclic-prym-two-ideals.md) remain independent alternatives. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs wave wave_poles fibers; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy and PyYAML. The new replay uses SymPy only. At both specializations the 27 critical values are distinct, with coefficient checks $(677,719)$ and $(279,224)$ modulo 1009.

## Previous checkpoint on the wave equation

**[Nine derivatives and one elliptic line](cyclic-prym-wave.md).** At $y=1$ the pair equation gives a three-parameter family with discriminant $p(v)=\operatorname{disc}_r(-r^3+\alpha r^2+\beta vr+v^6+\gamma v^2+1)$. Its holomorphic form and eight derivatives through order two span the kernel of trace to a fixed elliptic curve. Equation (8) gives a scalar test in three variables with a term for arbitrary moving poles. Two harmonic moments show that the wave operator alone cannot supply the source.

**[A first-order system for two poles](cyclic-prym-wave-poles.md).** For two distinct nonzero ordinary points, cancellation of second derivatives before taking adjoints is controlled by one common line. The two flows have first integrals $U=I(t)/t^4,W=J(t)/t^6$. Equation (3) produces velocities using an arbitrary algebraic function of these integrals. The resulting scalar cannot equal the source using only the wave correction. The third derivatives and more general poles remain available. Both notes are for mathematical review.

### First unresolved calculation

Use the invariants $U,W$ of the two-point system as base coordinates of the total fourfold, with $t=v$. The remaining two coordinates can be taken to be $\alpha,t$ before the shape extension. On the actual inverse field of the shape parameters in (1) of the wave note, seek a moving curve on this surface giving a non-inherited divisor class. Compare to the connection test (8), in particular with non-exact residues involving the two first integrals. A second approach is to include the cubic operators (6) to match the harmonic moments and then use (2) of the two-point calculation. Keep the [moving coefficient on the line field](cyclic-prym-two-ideals.md) as an independent alternative. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in pairs wave wave_poles; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy and PyYAML. The two new replays use SymPy only. Expected determinants modulo 1009 are $475,341$ for the two reductions and $689,180$ for the two-point calculation. The harmonic moment determinant is $6697909879/16420446000$. See the previous checkpoint for the transfer to the pair equation.

## Previous checkpoint on quartic pairs and the Prym

**[Quartic pairs followed by the Prym](cyclic-prym-pairs.md).** The pair parameter gives a genus-four curve to which the two finite traces apply. After cancellation, the polynomial $P$ in (1) has degrees $(12,12,8,3)$ in $x,y,z,a$. All 67 labels transfer. With $f=a^4(1+4a)^5P$, it suffices to find a rational twisted divergence with right side $xJ/P$, or use (3) which only depends on $y,a$. The latter has an explicit correction along $y=0$.

**[The intrinsic pair parameter](cyclic-quartic-birational.md).** The pair space and its sign quotient have small birational automorphism groups. Neither admits a rational fibration by curves of genus at most two or by hyperelliptic curves. This limits a direct import from [`off-paired`](https://github.com/hodge-computer/sextics/pull/325). Both new arguments are for review.

### First unresolved calculation

Use the scaling variable $b=z^2/(4+4ak^2)$, which is fixed by $V$. Try extending the split boundary correction in the pair equation, allowing poles that move with $b$. Track the cubic $Q$ as well as its discriminant to keep the cusp explicit. Seek a new curve transfer or special pencil after the substitution. Another route is to realize a moving parameter (5) of the [two-ideal test](cyclic-prym-two-ideals.md) on a finite cover of the line field. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in quartic_pencil quartic_pairs prym_traces prym_scaling prym_pairs; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy and PyYAML. The final replay checks both normalizations, the open conditions on the genus-four curve, polynomial jets and parity for 67 labels, the protected source, a single dual numerator, and the nine-term combination. The birational argument uses the smooth toric model of the first replay.

## Previous checkpoint on moving hyperplanes and two ideals

**[Two multiplier ideals in one space](cyclic-prym-two-ideals.md).** Use $L+C=\delta=e^6\Delta$, with mark $t=-L/\delta$. The splitting obstruction is tested in $K_Y+5H$ on the field of the parameter. For a sufficient test, prescribe sections $P,Q$, solve the linear system $\delta=P^3A+Q^2B$, and seek failure of the other linear system $\Lambda_0=P\alpha+Q\beta$. Formula (4) adds the exceptional conditions. The [six-component example](cyclic-prym-six-phases.md) leads to a moving coefficient in (5), now on the divided chart itself.

**[Moving hyperplanes](cyclic-prym-moving-hyperplanes.md).** For a general spatial hyperplane the entire direction pencil on the frame has no algebraic period. Even an algebraic change chosen after the hyperplane cannot work. The argument covers a general hypersurface of each degree, including the six-coordinate system. It uses the motion of ordinary tangencies and the negative signs of their intersection forms. This does not cover a fixed special hyperplane such as $y=0$, nor dependence on further variables. Both new arguments are for mathematical review.

### First unresolved calculation

Construct a moving coefficient using more than the original elliptic point. In (5) of the two-ideal test on the divided chart, seek simultaneous factors in $a^2-12s q^2$ and $81a^2+144s p^3$ giving triple and double components, respectively. Check the residual bundles before using (2), then evaluate the remaining conditions of (4). Allow changes invisible at five. A different possibility suggested by the hyperplane calculation is a system with no moving ordinary tangency, for example one in which the images at fixed parameter are ruled by positive-dimensional linear spaces of contact. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in double_interpolation two_ideals frame_product moving_hyperplanes; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy. The new replays check 1,364 order triples, the pencil formulas and a second fundamental form of determinant 8 modulo 13. Direct substitution checks all eight binary directions through order two at seven values. The global monodromy argument uses the decomposition theorem, the projective Radon transform and Picard–Lefschetz theory.

## Previous checkpoint on the double cover

**[One interpolation on a double cover](cyclic-prym-double-interpolation.md).** Write $\delta=e^6\Delta$ and $C=\delta-P^3$ as sections of $6H$ on a smooth projective model of a finite extension of the unframed line field. Use the mark $t=-P^3/\delta$. A prescribed section modulo the multiplier ideal of $C/2$ always exists locally, including at the pencil base points. The desired result is **failure** of global extension in $K_Y+3H$. Both signs go to the same space, of dimension at least 67 in case of success. This is a mathematical argument for review.

**[Six components in characteristic zero](cyclic-prym-six-phases.md).** On a separate example the same three-form and the same discriminant give zero and nonzero pairings for two different choices of cube roots. There are exactly six choices meeting the first jets out of 729. Three lead to nonextension by the residue theorem. The example does not supply a map to the fixed line field.

### First unresolved calculation

Try to realize a nonzero obstruction on a finite cover of the actual unframed field. For $C=Q^2R$ and reduced $Z=(Q=0)$ start with (4) of the double-cover test. Seek a section $P$ before computing any space of forms, by prescribing the jets of $P$ on the components of $Z$. Try pulling the two quartics of the example back by a rational function, with a moving coefficient in the residual divisor, or use torsion on the normalized binary cubic to obtain several components. Track the class $3H-Z$ and test the trace down to the protected input. Also try the divided chart at five with a change of the mark disappearing on reduction. No protected certificate or Lean proof is known.

### Verification

~~~sh
d=research/cyclic-triple-residual
for t in frame_mark mark_fiber three_values double_interpolation; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy. The new replay checks 4,809 signed order comparisons, both character cancellations, the identities of the two quartics and the full phase enumeration. Of the 90 value solutions only six meet the jets. The geometric descent and cohomology arguments require review.

## Previous checkpoint on three subspaces

**[Three subspaces on unframed weighted lines](cyclic-prym-three-values.md).** A nonconstant algebraic parameter $t$ now gives a linear interpolation test on the field $\mathbf K(t)$ alone. No plane projection is needed. Use weights $2,3,1$ at $0,-1,\infty$ with the sixth-root discriminant correction. The desired result is **failure** to split one top form between two intersections. Partial sets of exceptional valuations suffice for a positive result. A successful exact test forces a quotient of dimension at least 26. This proposal is for mathematical review.

**[Polynomial choices at five](cyclic-prym-mark-five.md).** On the special chart with free $q$, fixed plane, separable $t=-12P(q)^3/\delta$ and proportional tuple $d_i=t^i d_0$, precisely $P=p$ and $P=p+9q^2/p^2$ work up to cube roots of unity. The traces in the given normalizations are $3,2$ modulo five. The second comes from an isogeny, so changing the original characteristic-zero mark by that formula still fails. For a [fixed additive change](cyclic-prym-mark-change.md) over characteristic zero, only a finite set of parameters can work. Compute a set containing them via three critical-value problems. Neither calculation excludes the general plane syzygy or a deformation specializing to the original mark.

**[Quartic pair pencils](cyclic-quartic-pencil.md).** Motivated by [upstream Section 3D.9 by `fqlx`](https://github.com/hodge-computer/sextics/blob/90dfe98cf0aabf0ac8812afbda3137257e355a99/docs/03d-hodge-loci.md#3d9-weierstrass-pencils-moving-curves-and-singular-pencil-specialization), a toric compactification gives six boundary loci that a pencil would have to meet horizontally to avoid a holomorphic three-form of the restricted protected character. Every Laurent monomial in the seven displayed coordinates retains one. The proof does not treat proper subspaces of the sector.

### First unresolved calculation

Seek a successful three-space test. Start with an explicit pencil having $t=0$ of multiplicity three, $t=-1$ with a double component and $t=\infty$ on the discriminant. Use formula (3) of [the test](cyclic-prym-three-values.md#testing-before-resolution) to design a dependence of evaluation functionals. In particular, try imposing different cube-root choices on components of the double fiber and track the base ideal. Study the dual test on actual characteristic-zero fields and the effect of specialization on the three subspaces. A general parameter in a fixed additive family is insufficient. The [full four-entry syzygy](cyclic-prym-plane-trace.md) remains available. No protected certificate or Lean result is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in quartic_five plane_trace three_values; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
for t in pairs pencil; do
    python3 -B "$d/cyclic_quartic_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. The new checks cover the signed orders, algebraic identities, two trace constants and separating functionals, and the three interior and six boundary forms on the pair space. There are 378 active faces, with 14 unit ideals, one invertible monomial and five coordinate sections after linear filtering. Geometric arguments and the classification require review.

## Previous plane trace checkpoint

**[An unframed trace with one algebraic parameter](cyclic-prym-plane-trace.md).** In the field of weighted lines let $\Delta$ be the discriminant of the cubic. Take two rational functions $U,V$ and one algebraic function $t$ as independent parameters. The test is a linear relation on four entries, their pole bounds using $\Delta t^4(1+t)^3$, and a nonzero scalar trace. A successful degree-$d$ divisor allows $[\mathbf K(t):\mathbf K]\le3d$. On the [special chart at five](cyclic-prym-plane-trace.md#a-rational-solution-on-the-surface-chart-at-five) a rational tuple gives trace $3$ in this normalization. It uses the previous plane projection. The original mark cannot supply a characteristic-zero lift.

**[A matrix on the dual octic](cyclic-prym-quartic-matrix.md).** In the quartic test one may remove the elliptic point entirely. The normal row of a twisted endomorphism must vanish along each component over the dual surface to at least half its multiplicity, rounded up. The scalar is obtained by a trace of the matrix. A scalar matrix cannot work. These two tests are alternative proposed equivalences, with no known successful input in characteristic zero.

### First unresolved calculation

Try to construct the parameter $t$ and the four sections simultaneously. In the divided chart one can keep the pole divisor of $t$ and deform its numerator, preserving triple and double components at $0,-1$. Check the entire bound on the normalization and the total trace. Also reassess [the quartic pairs](cyclic-quartic-pairs.md) in light of the [singular-pencil method of `fqlx` in upstream Section 3D.9](https://github.com/hodge-computer/sextics/blob/90dfe98cf0aabf0ac8812afbda3137257e355a99/docs/03d-hodge-loci.md#3d9-weierstrass-pencils-moving-curves-and-singular-pencil-specialization). The sign exchanges the fibers of the direct pair pencil, so another presentation would be needed. The [extreme-character test](cyclic-pencil-characters.md) applies to several direct pencils on the original sextic. No protected certificate or Lean result is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in trace_bundle frame_mark frame_surface quartic_five quartic_matrix plane_trace; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy and PyYAML. The new replays check the inverse matrix, octic determinant, traces in three quartic algebras, normal-order inequalities through index 64, linear equations and special-fiber constants. The geometry, descent and valuation arguments require mathematical review.

## Previous quartic trace checkpoint

**[A fixed quartic incidence and one scalar](cyclic-prym-quartic-trace.md).** The [Euler equations](cyclic-prym-trace-bundle.md) encode the wedge pairing by two systems of linear equations on a finite cover. One can fix the first class using a quartic on the elliptic curve $y^2=x^3+1$. Work over its incidence with projective three-space. Choose a generic frame over a finite extension, then four sections of degree three killed by the row of projective coordinates. The weighted trace of the first entry, times the derivative of the quartic along the curve, must be a nonzero constant. The proposed equivalence allows arbitrary finite degree.

**[A global section in characteristic five](cyclic-prym-quartic-five.md).** On the normalized closure of the surface through the seed, a determinant of order eight isolates this point in a fiber of a projection to the plane. A section constructed from the determinant gives plane trace $4$ and quartic trace $2\bmod 5$ in the specified scale, including a quadratic extension and an isogeny. This is a calculation on one special diagram. Other sheets could cancel it. The unchanged mark from $y=0$ cannot work in characteristic zero.

### First unresolved calculation

Push the four sections down along the four elliptic marks. Test whether a traceless tuple can be encoded by an endomorphism of the projective tangent bundle twisted by degree four, with its normal component vanishing to half the order of the pulled back discriminant, rounded up. If so, use this to seek a moving mark and regular sections with nonzero trace. In a mixed-characteristic lift include the base points of the plane projection and all contributions to the trace. The smaller-cover questions of the previous checkpoints remain open. There is no protected certificate or Lean proof.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in trace_bundle frame_surface quartic_five line_trace contact_pair; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint 0.9.0. The new replays check the cup coefficient three, the principal parts, the quartic derivative, the divided differences, the seed determinant and the plane trace calculation. The geometric arguments require review.

## Previous endpoint checkpoint

**[Twelve endpoints](cyclic-prym-delta-endpoints.md).** The double-root incidence has curves of singular points for roots at $(0,1,\rho,0,0)$ and $(0,1,0,0,\rho)$ with $\rho^6=-1$. At ordinary double roots the generic transverse discriminant is a node, checked by two coprime polynomials of degrees nine and sixteen. Over the [two triple families](cyclic-prym-delta-triples.md) the exceptional curves on the two small covers reduce to two elliptic curves and a genus-nine curve in each case. At 2017 a Cartier calculation excludes the fixed elliptic factor over the algebraic closure. These curves cannot supply the [necessary local contribution](cyclic-prym-delta-twists.md). This does not exhaust the bad locus.

### First unresolved calculation

Return to a positive construction on an arbitrary finite cover. The [wedge test](cyclic-prym-wedge.md) asks for a nonzero product $H^1(\mathcal O)\otimes H^2(\mathcal O)$ against the prescribed three-form. Try representing both classes by sections using the Euler sequence over a finite map to projective three-space. In particular, prescribe the first class by incidence with a curve and try to solve for the other factor while keeping a nonzero trace. Another option is the [pencil criterion](cyclic-prym-period-fibers.md).

The unresolved small-cover calculation is to bound the other bad curves of the marked double-root incidence and check their transverse quotients. In a reduction at five keep the divided equations and include limits with zero cubic. An exceptional curve with the elliptic factor would still require a global map and a nonzero pairing. No protected certificate or Lean proof is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in delta_doubles delta_triples; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint 0.9.0. The genus-nine point counts over the prime field are 1960 and 1911. The replay checks the Cartier blocks by local power series at four points in each case. The geometry and passage from the finite test to the geometric generic point require review.

## Previous discriminant checkpoint

**[Reduced discriminant on the weighted line scheme](cyclic-prym-delta.md).** For the fixed polynomial the cubic discriminant has order one on every surface component on the threefold of unframed lines. A norm on spatial points has degree 8928. Its restriction to a test line is squarefree, with 317 further values agreeing after interpolation. Two checks at five exclude hidden plane families and positive-dimensional families of zero cubics.

**[An exceptional curve is necessary for either small twist](cyclic-prym-delta-twists.md).** Mark a double root of the binary cubic. Call a point of this incidence bad if it is not smooth of dimension two, restricting to nonzero cubics. For either elliptic twist in the [degree-240 and degree-360 case](cyclic-prym-root-fields.md#what-to-try-at-the-smallest-degrees), a nonconstant map requires a bad curve and a transverse exceptional curve with an elliptic quotient. The intersection calculation treats both sign and standard components. At a good triple root all the relevant exceptional curves are rational. A [specific curve of triple roots](cyclic-prym-delta-twists.md#a-curve-where-smoothness-actually-fails) is bad.

### First unresolved calculation

Resolve the transverse singularity over $(t,1,\rho,0,\lambda t)$, $Z=q t^3$ with $\rho^6=-1$. Test the exceptional curves for the fixed elliptic factor on the two covers. Also examine lines through $(0,1,0,0,\rho)$, where two low coefficients disappear. To bound the rest of the bad locus on the double-root incidence, try the Plücker hyperplane of lines meeting the plane in the [zero-cubic test](cyclic-prym-delta.md#only-finitely-many-zero-cubics). In coordinates $aU+bV$ with $b$ the mark, use $Z=U^2(cU+e n V)$ with $e^2=5$. The coefficient $en$ is divisible by $e$ by the equation at position two. Divide positions two through four by five before reducing. For unit $c$ compare to the [surface at five](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic). When $c$ reduces to zero, use the [covariant quadratic](cyclic-prym-frame-five.md#the-divided-equations) on spatial lines. Check boundary points and ranks, including $n=0$. If a bad curve persists, test for the required elliptic quotient on its transverse resolution.

In parallel with this restriction the [wedge criterion](cyclic-prym-wedge.md) allows arbitrary finite covers. Seek a contributing pair on a larger cover, for example by prescribing a curve incidence in the Euler sequence. No protected certificate or Lean proof is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in root_lines delta_planes; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
python3 -B "$d/cyclic_prym_delta_norm.py" --jobs 3
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint 0.9.0. The [split replay](cyclic-prym-delta.md#replay) permits 24 separate parts for the longer norm check. The norm has leading coefficient 53042 modulo 65519. Both gcds are one. The arguments passing to characteristic zero, interpreting the resultant and studying the exceptional divisors require review.

## Previous root monodromy checkpoint

**[Full permutations and independent framing scales](cyclic-prym-root-lines.md).** At a common zero of the cubics on the spatial sextic the geometric group of the 120 lines with scales is $\mu_6^{120}\rtimes S_{120}$. On a line through $b$ normalized by $Z(b+z d)=z+Cz^3$, the prescribed top form is proportional to $C^{1/6}(vx(d)/(3C)-vx(b))\mu$, where $vx$ denotes the spatial quadratic and $\mu$ the local residue on $M=0$. The [difference of two directions](cyclic-prym-root-pair.md) has zero divergence on the cone. A determinant of order 90 excludes a single wedge using that direction and an algebraic differential of the scale ratio. Other two-forms and identities modulo exact forms remain possible.

**[The two fields in a wedge](cyclic-prym-root-fields.md).** Measure degrees over the spatial sextic. If both degrees are below 720 and one is below 360, nonzero pairing requires precisely the degree-240 and degree-360 subfields of the same frame. For this case there are just two elliptic twists to test on the degree-120 marked line field. The point must also pass the cup-product test. These bounds apply to a pair of input fields in the [wedge criterion](cyclic-prym-wedge.md). They do not bound denominator degrees in the protected problem.

### First unresolved calculation

Over the marked line field try the two equations $C Y^2=X^3+1$ and $C Y^2=X^3+C$ in the [twist table](cyclic-prym-root-fields.md#what-to-try-at-the-smallest-degrees). Seek a nonconstant elliptic map on the frame and evaluate its pairing, or test for these elliptic factors by restricting to a curve on the marked space. For the quadratic twist, ordering the other two roots gives an action of the full permutation group on three roots as the mark varies. Separate its sign and standard components. For the cubic twist, track the zeros and poles of the normalized coefficient $C$ using the discriminant and the marked derivative. A different approach to a larger cover is to use both cup-product factors in the Euler sequence.

The [fiber test](cyclic-prym-period-fibers.md) is available for general pencils, including a curve construction that does not prescribe either factor field. No contributing pair, protected primitive or Lean proof is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in frame_product frame_mark root_lines root_pair; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint 0.9.0. The last two replays check the [four fibers](cyclic-prym-root-lines.md#four-exact-fibers), the transverse zero of $C$, the field-bound arithmetic and the coefficient determinant 8 modulo 13. The geometric and group arguments require review.

## Previous multiple fiber checkpoint

**[Algebraic periods by linear equations on the parameter line](cyclic-prym-period-fibers.md).** For a pencil of surfaces on a threefold $Y$ with section $\Omega$, the canonical direct image has a flag at each nonreduced fiber. With these flags there is a finite linear test for *all* periods having a rational power. Any one nonzero output on a generically finite cover of the frame with the prescribed form would give existence of a protected certificate. There is also a test for an arbitrary specified curve cover and a [construction by a horizontal curve](cyclic-prym-period-fibers.md#constructing-a-map-by-a-curve). The sum of the allowed pole orders must be at least two, even for nonabelian monodromy. At equality only one radical needs testing.

**[The second elliptic differential](cyclic-prym-reciprocal-mark.md).** The differential $\eta/\xi$ suggested by completion at five comes from the reciprocal elliptic point. Its five weights are $1/3,1/3,1/3,1/2,1/2$. A divisorial estimate for the frame volume gives an interpolation test and vanishing at the original endpoint, every spatial hyperplane and certain quadrics. General members of linear pencils of direction equations give zero for both elliptic points. These conclusions leave special members and other algebraic marks open.

### First unresolved calculation

Try a pencil on a cover obtained from two distinct weighted lines meeting at a common zero of $Z$. On each normalized frame take $x=h_0-h_1$ and $d=h_0+h_1$. Then $M(x)=0$ and the affine line $x+s d$ has $Z=54s+18s^3$. With $x_2=t x_1$ the second direction $t^2 d_2$ at $x_1$ has cubic $54s+18t^6s^3$. Derive the differential of the scale $t$ and the volume in these coordinates. Look for a horizontal curve satisfying (6) of the [fiber test](cyclic-prym-period-fibers.md), a closed two-form for the [wedge criterion](cyclic-prym-wedge.md), or a pole-order bound that changes the choice of pencil. Check the boundary of the frames and the diagonal. For a different construction one can use the two cup-product factors on a finite cover via the Euler sequence.

The earlier [simultaneous smoothing](cyclic-prym-star-lift.md) obstructs at the next order and its protected trace cancels. The formal [completed wedge](cyclic-prym-frame-surface.md#one-wedge-after-completion) alone cannot give the field identity. No nonzero algebraic period on the required threefold or protected Lean certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in frame_product frame_mark mark_fiber reciprocal_mark period_fibers; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy and PyYAML. The last two checks verify the covariants, stationary point, logarithmic orders, local trace and 25,536 crossing slots. The positive example is a separate connected family with a genus-four cover. The geometric arguments require review, including the use of [invariant cycles](cyclic-prym-algebraic-periods.md) and [projection to the protected pair](cyclic-prym-centralizer.md#removing-every-other-character-at-the-same-prime).

## Previous simultaneous smoothing checkpoint

**[A simultaneous smoothing of 1291 lines modulo 25](cyclic-prym-star.md).** Allow the contact mark to vary. Along a general line the 1296 returns from lines with marked quadratic kernel sum to zero by residues. On a new surface six contacts coalesce with the central line. The remaining **1290** lines solve all the smoothing equations together on that surface. At the displayed point over $\mathbb F_{125}$ the protected source has nonzero central trace, canceled by the other lines. On a dense open the star cycle is $-185$ times the central line family up to ambient terms, explaining the cancellation on every class.

**[The next order fails](cyclic-prym-star-lift.md).** One rational map with 1290 simple poles handles the shared coefficients and ordinary rows. After elimination of the leaves, the next matrix has rank 6 and augmented rank 7. Direct substitution leaves 50 modulo 125 in the fourth power of the central parameter for $7F$. The two-dimensional first-order locus is smooth here, so ramification cannot produce an actual lift of its general configuration in this chart. This is a restriction on this particular family of maps. A different representation of a cycle is not excluded.

### First unresolved calculation

Switch from line smoothings to the [closed-form criterion](cyclic-prym-wedge.md) on the characteristic-zero frame field. The [completed chart](cyclic-prym-frame-surface.md#one-wedge-after-completion) adjoins $\xi^2=3AB$ to its two elliptic coordinates. Test the second elliptic differential $\eta/\xi$ there and on a general moving mark, using its poles on a projective model. Seek a nonzero cup product or an [algebraic period](cyclic-prym-algebraic-periods.md) of the resulting pencil. The original endpoint mark gives zero. A purely local splitting in the completed field is insufficient.

For a separate incidence construction retain the [compact pair test](cyclic-prym-contact-pair.md) and [boundary correction](cyclic-prym-regular-model.md). The star calculation shows why cancellation of the lifting equation must be checked together with the sum of the traces. No lifting family with nonzero trace, algebraic wedge or protected certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in line_trace line_nodes contact_pair star; do
    python3 -X faulthandler -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, PyYAML, python-flint 0.9.0 and a C++17 compiler. The [star replay](cyclic-prym-star-lift.md#exact-replay) reconstructs its own input, verifies the 1290 distinct directions in a finite étale algebra, gives opposite source traces $2b^2+1$ and $3b^2+4$, and checks the two ranks and residual 50. These are exact checks. The general geometric and lifting arguments require review.

## Previous shared node checkpoint

**[The shared node equation](cyclic-prym-line-nodes.md).** One special line carries a nonzero trace for the protected source, equal to 2 at the seed with the stated sign. The single-node plane conic fails on a dense open by a rank-454 minor. On a separable family, a middle line with just one further node still fails. A [nonlinear rational tail must have degree at least six](cyclic-prym-rational-tail.md) through this mark. At degree five a polynomial kernel argument and the two independent surface derivatives exclude the first collision of exponents. A single cover of a line of any degree cannot supply the missing smoothing term modulo 25. For graphs of diagonal translates with all node parameters divisible by five, the protected source trace must cancel, as must 28 of the 67 protected traces including it.

**[Pair correspondence](cyclic-prym-contact-pair.md).** The compact cycle of all marked contact lines, with the specified multiplicities, has pair action $-360$ on the entire primitive space at five. A characteristic-zero lift of the symmetric action for a combination of diagonal translates forces a constant Eisenstein norm on all 372 protected characters. In the indicated nodal graph model this forces **all** their coefficients to vanish modulo five. This condition needs control of the boundary. The [regular model test](cyclic-prym-regular-model.md) gives the full rank required on a special fiber, a correction for omitted curves, and a Picard number jump of at least 372 for a contributing smooth projective surface model.

### First unresolved calculation

Test an actual middle line with **two** further nodes. Use a rotation of $T$ with $\zeta^3=-1$, so its uncorrected mixed coefficient is nonzero. At each further node choose an incident line varying separably over the surface, allowing directions outside the diagonal orbit. Check the return equations on those branches, including the outer rows, and sum the protected traces over the same parameter. A second possibility is a degree-six tail with paired outside columns as at the end of the [tail note](cyclic-prym-rational-tail.md#replay-and-the-next-degree).

The [lifting test](cyclic-prym-line-trace.md#projecting-before-a-proposed-lift) needs an actual family with nonzero protected trace, or one can use the [intersection criterion](cyclic-prym-intersections.md). An algebraic lift of the diagonal expression for the pair cycle alone does not suffice. Other constructive targets remain the [closed-form equation](cyclic-prym-wedge.md) and an [algebraic period](cyclic-prym-algebraic-periods.md) on a pencil. No qualifying lift or certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_line_dimension.py" || exit 1
for t in frame_five frame_surface line_trace line_nodes contact_pair regular_model planes centralizer intersections; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint 0.9.0 and a C++17 compiler. The new checks give source trace 2, focal norm 4, rank 454, constants $12,-30,2052$, polar ranks 7, character counts $(67,372),(67,364),(28,104)$ and plane Gram ratio 2605. The finite calculations are exact. Geometric, lifting and cohomological implications are arguments for review.

## Previous line trace checkpoint

**[A surface detecting all 426 directions in characteristic five](cyclic-prym-line-trace.md).** On the Fermat reduction take ordinary lines with $T=U$, $y=V$. Of the three divided equations needed to lift a line, impose only the two at positions $3,4$ in $V$ and require the one at 2 to fail. On one smooth surface component, tracing the first-order classes to two-forms has rank 426, including the entire protected rank 67. The six translates by the diagonal group $K$ together preserve that rank 67 and kill the volume character. The [lifting test](cyclic-prym-line-trace.md#projecting-before-a-proposed-lift) would suffice for an actual mixed-characteristic family, allowing a nodal special fiber.

**[Origin of this surface](cyclic-prym-frame-surface.md).** Near a triple cubic the normalized frame acquires a moving elliptic point over precisely this surface. The reduction of the protected $\Omega$ factors into the line trace for the dual numerator and the elliptic differential. In the completed chart a convergent moment recurrence gives a single wedge up to an exact form. In a [second chart over five](cyclic-prym-frame-five.md) the leading form has torus weights $\pm3$ and $\Omega$ itself is exact after completion and inversion of five.

These are local results. The displayed elliptic mark is excluded over the algebraic field by its endpoint $y=0$. The [field test](cyclic-prym-wedge.md) still requires a wedge expression with algebraic coefficients. Other routes include finding an [algebraic period](cyclic-prym-algebraic-periods.md) of a surface pencil and moving marks on the [genus-four curve](cyclic-prym-point.md).

### First unresolved calculation

Try smoothing curves containing the special lines. The failed divided equation is in the single direction $U^4V^2$. A simple node at $U=0$ can supply this term by allowing a normal variation with a simple pole there. Check the coefficient on **both** branches, including the common smoothing scalar. Use the [trace formula](cyclic-prym-line-trace.md#a-formula-on-the-surface) to check survival of the protected class on the same parameter surface before higher lifting. A family of curves flat over a smooth mixed-characteristic surface and lifting with nonzero trace would establish the mathematical existence criterion. No such lift or protected certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in frame_product frame_five frame_surface line_trace; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, PyYAML and python-flint. Expect torus determinant terms $3,1$, lift modulo 625, surface minor 2 and determinant 4, line determinant 1, second lift modulo 3125 and the three trace determinants $1,1,4$. These are exact checks. The full trace determinant was also reproduced by a separate dense convolution calculation. The geometric, completion and lifting arguments require review.

## Previous wedge and period checkpoint

**[An arbitrary closed one-form and two-form](cyclic-prym-wedge.md).** Over the algebraic closure of the three-variable [frame field](cyclic-prym-frame-product.md#a-normalized-frame), the protected certificate exists exactly when the class of $\Omega=(v_0x_1+v_1x_0)\sigma$ belongs to the span of wedges $H^1\wedge H^2$ in field de Rham cohomology. Equation (3) allows arbitrary rational poles. Equivalently on some smooth projective generically finite cover $r\colon Y\to B$ the map $H^1(\mathcal O_Y)\to H^1(\omega_Y)$ by $r^*\Omega$ must have positive rank $m$. The [global group](cyclic-prym-global.md) forces the appropriate elliptic maps and $m$ copies of $V(1)$ in $H^2(Y)$. There is no need to choose the elliptic differential in advance.

**[Any algebraic period suffices](cyclic-prym-algebraic-periods.md).** Choose a pencil $f$ on a finite cover of $B$. For $w=[\Omega/df]$, one nonzero algebraic solution of its minimal Picard–Fuchs equation suffices. The number $m$ of independent algebraic solutions costs $67m$ holomorphic two-forms and at least $372m+1$ second Betti dimensions on the full general surface fiber. If $m>0$ some solution has sixth power of degree at most $(3^m-1)/2$. This gives a finite test once the equation and surface bounds are available.

For a specific elliptic mark one can use the [derivatives on one surface](cyclic-prym-mark-fiber.md) or the [second derivative interpolation](cyclic-prym-mark-hessian.md). For a binary direction polynomial of degree at least two the interpolation already succeeds, giving zero pairing, if the direction cover has only rational singularities before adjoining the cube root.

### First unresolved calculation

Try the [field equation](cyclic-prym-wedge.md#a-field-equation) on an explicit cover. One way to find candidates is to compute the map (2) using a cyclic cover of a spatial threefold, with character line bundles on a resolution of its branch divisor. Seek irregularity and failure of extension of the specific $\Omega$ on the same component. For rational functions on the frame, the [three-value linear test](cyclic-prym-mark-hessian.md#a-test-on-the-base-line-when-the-direction-is-rational) indicates how to use large multiplicities at three fibers. Check the [special surface bounds](cyclic-prym-mark-fiber.md#which-component-above-a-cyclic-branch-point) before a costly search.

Other active approaches are marks on the [original genus-four curve](cyclic-prym-point.md) and covers in [Fermat gluing](cyclic-prym-join-edges.md). No positive pairing for the protected problem or Lean certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in frame_product elliptic_poles mark_fiber mark_hessian algebraic_periods global; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint and a C++17 compiler. The new examples give branch derivative coefficients $1,0,0,1$, interpolation ranks 2 and 3, sixth-root exponents $(4,3)$ and an exact quadratic test with a rejected perturbation. The arithmetic input also uses the [centralizer check](cyclic-prym-centralizer.md#replay). These are exact finite checks. The comparison, differential equation and geometric arguments are proofs for review.

## Previous monodromy checkpoint

**[Full connected Galois group at the fixed member](cyclic-prym-global.md).** The two 37-adic signs are absolutely irreducible for the **global** Galois group of every finite extension of $\mathbb Q(\omega)$. The Zariski closure on the pair is $(A,cA^{-t})$ with $A\in\mathrm{GL}_{186}$ and arbitrary similitude $c$. Each of the six first-block factors forces full middle rank. This orders the Hodge steps of local subobjects, so purity of a global determinant rules out any proper one. In particular no comparison-compatible construction using only abelian cohomology and its tensor subquotients can work. For products of curves and surfaces at least one surface must have $p_g\ge67$ and $b_2\ge373$.

**[Geometric group on the original pencil](cyclic-prym-geometric.md).** The connected monodromy on a sign is $\mathrm{SL}_{186}$ by a separate complex argument. At a very general parameter, even a Hodge realization using tensor operations on curves, abelian varieties and surfaces requires a direct Hodge injection $V(1)\hookrightarrow H^2(D)$ into a single one of the surfaces. This last assertion about arbitrary Hodge structures is not claimed at $5/7$.

### First unresolved calculation

Construct a surface carrying the variation directly. In the [elliptic mark problem](cyclic-prym-frame-mark.md) let $r\colon J\to B$ be a generically finite cover of the frame threefold, $e\colon J\to E_f$ a nonconstant elliptic mark, $\Omega$ the prescribed top form on $B$ and $\eta$ the elliptic differential. Study the class of $r^*\Omega/e^*\eta$ on the surface fibers of $e$. Try to characterize the desired pairing by a **constant period** of this class. Check rigorously how to pass between the differential equation, compact classes and the fibers above the three cubic branch points. Look for marks on which the test reduces to a single surface computation. The group bound excludes any successful surface dominated by a product of curves.

Another route is a cover in the [Fermat gluing problem](cyclic-prym-join-edges.md) as described in the preceding checkpoint below. The obstruction there uses the birational hypothesis. Neither direction gives a protected certificate yet.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in line global centralizer; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint and a C++17 compiler. Expect Taylor ranks 119 and 1066 on the original pencil, all six middle ranks 119, minimum determinant deficit 2, no small-type weight of dimension 186, and 392001 independent coefficient checks. The scripts provide exact finite inputs. The comparisons, Lie algebra and Hodge arguments are proofs for review.

## Previous endpoint and gluing checkpoint

**[First-order motion with 100 independent evaluations](cyclic-prym-endpoint-grid.md).** In each coordinate plane of the parity split, select six of the twelve intersections of a conic and a Fermat sextic. Four transverse conditions on the conic suffice for first-order motion of the resulting degree-36 grids. The products of the two Abel–Jacobi traces jointly detect all 100 double poles of bidegree $(3,3)$, including 30 protected labels and the actual source. The [jet calculation](cyclic-prym-grid-jets.md) excludes a lift of the general grids in these samples modulo $z^{2e+1}$ over $t=z^e$, for every $e\ge1$. The proof allows symmetry breaking and does not assume that the lines or the two endpoint systems persist.

**[Gluing the threefolds](cyclic-prym-join-edges.md).** For a simple normal crossings union of birational modifications of the ten Fermat joins and ninety cones, take different images on adjacent components and require every double surface to map to a surface. A nonzero paired contribution to $uvTxyw$ then prevents even a first-order lift along $S$. The key is that a triple locus cannot enlarge the quadratic residue on an exchange surface. By the [limit rank theorem](cyclic-prym-limit-rank.md), this rules out such an unramified limit with protected detection, even if every ruling disappears.

### First unresolved calculation

Try a **cover** in the gluing problem. On a join take a cone indexed by $a=\eta b$ across the split with $\eta^6=-1$. The intersection resolved on the join is a blowup of the product of the two plane curves. It maps with degree six to the base of the cone. Pull back the cone ruling to that blowup and use the distinguished section to glue it to the join. Base forms on the join can now extend to the other component without the invariance that killed $uvTxyw$. Compute the first-order smoothing line, the residue of the normal velocity and the paired image for this gluing. Look for additional sections with compatible residues. A successful construction must still pass the [two rank tests](cyclic-prym-limit-rank.md).

An alternative is to change the endpoint schemes. The [three tests](cyclic-prym-grid-jets.md#three-finite-tests) indicate where to try ramification or overlapping components. Keep the cylinder nonzero on the same parameter family. A different approach on the fixed member is the [elliptic mark](cyclic-prym-frame-mark.md). No protected certificate has been found.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in endpoint_grid grid_jets join_edges limits; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint. At 11 the two trace determinants are 3 and 7 and the marked entries for $A$ are 1 and 3. Expect 20 nonsquare kernels, 100 matrices of rank twelve, and nonzero counts 100 and 98. The join test removes 2, 1, 2, 4, 1 splits in order. The protected counts in degree six are 67, 51, 54. These are exact finite checks. The geometric arguments and the characteristic-zero implications require review.

## Previous singular source checkpoint

**[A lifting criterion for singular threefolds](cyclic-prym-lci.md).** At Fermat one can use a reduced locally complete intersection $Y$ in a smooth projective family mapping to the pencil. Pair the ordinary restriction of four-classes with compatible degree-two classes on $Y$. The obstruction at any order, after contraction with the volume and Serre trace against these classes, is exactly the pairing with the corresponding Taylor coefficient of the volume, up to normalization. For the specified test space, injectivity on invariant obstructions, vanishing on the 41 invariant double poles and detection of one protected double pole suffice. A version for finite maps allows the embedding to vary.

**[Two necessary ranks](cyclic-prym-limit-rank.md).** On a limit with protected detection the ordinary restriction must see all 372 protected dimensions. For simple normal crossings the pairing with compatible forms must see all 67 protected double poles. These conditions allow cancellation of the unwanted sector between components.

**[A connected example](cyclic-prym-limit-example.md)** attains both ranks. Gluing 24 copies in each split gives precisely the primitive $K$-invariants in the paired image, of Hodge numbers $80,304,80$. But some double surfaces cannot smooth, forcing the persistence of a surface of lines even after ramification. The ten ordinary Fermat joins alone miss 16 protected double poles. The cones alone miss 13.

### First unresolved calculation

Try gluing along a surface dominating the parameter bases of **both** components. For a size-three split $I,J$ attach a cone $a=\eta b$ with $a$ in $I$, $b$ in $J$, $\eta^6=-1$. The common surface is a section over the generic product of the two plane curves, and maps with degree six to the cone base. Away from the endpoints the product of the two normal bundles is the seventh power of the hyperplane bundle. Test which collections allow the first-order normal motion from $S$ with a nonzero compatible protected pairing. Start with the septic smoothing coefficient on the intersection and track the two normal velocities together. Include the vanishing conditions introduced by resolving the wall at the endpoints. For several attachments account for their intersections. In particular the label $(1,1,1,1,1,1)$ requires a join contribution. Check whether its pairing can survive attachment of a cone, or whether one must glue some joins directly to other joins. A second option is a finite map with several branches using the quotient normal sheaf in the lifting criterion. The earlier conic test below remains open for general quadratics. No protected certificate has been obtained.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_limits.py"
python3 -B "$d/cyclic_prym_map_symmetry.py"
python3 -B "$d/cyclic_line_dimension.py"
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML, python-flint and a C++17 compiler. For degrees six and eighteen expect protected counts $(67,51,54)$ for total, joins and cones. In degree twelve expect $(238,184,226)$. The volume determinants are 29, 43 modulo 101 and 66, 106 modulo 109. The line check uses 26 points, six planes and three coordinate choices. These computations are exact. The geometric and cohomological arguments are for review.

## Previous reflection checkpoint

**[A first-order family with nonzero cylinder](cyclic-prym-three-reflections.md).** At Fermat the seven-dimensional locus invariant under the three reflections of $T,v+x,v-x$ has four independent protected cylinder forms of rank six. The individual curves lift to first order along $S$. But in this open the Fermat Hilbert scheme has three smooth eight-dimensional branches meeting along the locus, and the relative equations force $t^2=0$. Even ramification cannot lift these general curves over the pencil.

**[The separate obstruction for a moving map](cyclic-prym-map-symmetry.md).** For any smooth projective central threefold map that lifts formally over the original pencil and detects any of the protected pair, the **kernel of pullback has zero projection to the pair**. The uncorrected volume coefficients force vanishing on 67 other central labels. The image cannot be preserved by any coordinate permutation with phases unless it preserves or interchanges the triples $(u,v,T)$ and $(x,y,w)$. The exchange of $v,x$ fails already on $S$. Thus allowing the ruling itself to disappear during a deformation does not rescue the family above. The prior tilted construction fails in all 180 assignments, including the cases needing a separate character argument.

### First unresolved calculation

For a construction compatible with the permutation condition, use the reflections of $T,x+y,x-y$. On a conic $D$ in $[u:v:w]$ take $T^2=b$, $x^2+y^2=c$, $xy=d$ for quadratic sections satisfying $u^6+v^6+w^6+b^3+c^3-3cd^2=0$. Test a surface of such curves by the [seven cubic restrictions](cyclic-prym-map-symmetry.md#a-test-when-the-exchange-is-inside-one-triple). The case $b=\lambda uw$ fails even with varying $\lambda$. For other cases a first test for lifting individual curves is to require $uwb$ on $D$ in the span of $J_D,b^2,c^2-d^2,cd$, where $J_D$ is the quartic quotient of the displayed sextic by the equation of $D$ after choosing polynomial lifts. Look at the cases with and without a $J_D$ term separately. For a map the [ramification and lifting tests](cyclic-prym-maps.md) are still needed. No protected certificate is claimed.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in three_reflections map_symmetry; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML and python-flint. At 43 expect binary determinants 22, 34, seven direct checks of the quadratic terms, pair ranks 4, 4, 3 and cylinder ranks 6, 6, 6, 6 with span four. The uncorrected volume determinants are 29, 43 modulo 101 and 66, 106 modulo 109. Expect 72 permutations and assignment counts 108, 72. These checks are exact. The geometric and Hodge arguments are for review.

## Previous trace checkpoint

**[Tracing canonical forms at a base point](cyclic-prym-trace-jets.md).** On the fixed fourfold let a prime divisor of class $nH$ map to the plane by three forms of degree $h$ with finite curvilinear base scheme on the divisor. If its fiber components give a protected cylinder then
$$
                n\ge\max(6h,8h-3),\qquad (2h-4)a\le2g-2\le(n-6h)a-b ,
$$
where a geometric generic component has degree $a$, geometric genus $g$ and $b$ points above the base locus on its normalization. The lower genus bound comes from differentiating the family at the base points. The proof bounds the geometric genus of the **parameter surface** locally at any base point by $\binom{\lfloor\nu(L_z)\rfloor}{3}$, using the derivative of the local monic equation along a generic ray. This local bound can be sharp.

The [four-form argument](cyclic-prym-four-forms.md) rules out all cylinders of components of fibers of a projection to three-space given by four forms of equal degree with finite curvilinear common zeros on $X$. It includes projection from **any line**, with a separate argument for lines in $X$. The exceptional plane of parameters for a nonreduced curvilinear point needs the trace estimate. These results concern forms from the parameter surface and leave open additional two-forms on a resolution of the total family.

### First unresolved calculation

Return to the [ramified map test at Fermat](cyclic-prym-maps.md). Try threefolds covered by complete intersections of four quadrics. A candidate uses binary quadratics $a,b,c$ in $y,w$ and a binary linear form $\ell$ satisfying
$$
               a^3+b^3+c^3+y^6+w^6-3ca\ell^2=0.
$$
Take $u^2=a,\ T^2=b,\ vx=u\ell,\ v^2+x^2=c$. The family is inside the Fermat sextic and has elliptic quotients from $uT$ and $v^2-x^2$. Test whether a surface in these parameters can give the full required rank 67, including two-forms with one relative differential. Independently check first-order motion along the prescribed six terms and the ramification of the map. No positive example is claimed.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_trace_jets.py
~~~

Use Python 3.10 or later and SymPy. Expect five numerical cases, cost 56 and discriminant orders 88, 126, 84 and 90. The replay checks the degree inequalities and the local identities on four cyclic examples. The general arguments are geometric proofs for review.

## Previous map checkpoint

**[One threefold map at Fermat](cyclic-prym-maps.md).** Let $S$ be the sum of the six mixed monomials, $F_0$ Fermat and $A=u^3x^3$. On $X_0=(F_0=0)$ seek a morphism $f\colon Y\to X_0$ of generic rank three from a smooth projective threefold. One may use any subgroup $G$ of the 18 diagonal symmetries acting equivariantly, including the trivial subgroup. Put $N=\operatorname{coker}df$ and let $j\colon N\to\omega_Y$ contract with the residue volume. The following suffice.

1. $H^1(j)$ is injective on $H^1(N)^G$. With rank drop in codimension two this is one restriction test for canonical forms on the scheme of maximal minors of $df$, in the volume character.
2. $f$ lifts to first order along $F_0-tS$, allowing the source to deform.
3. $f^*$ detects the double-pole class of $A$. Both 2 and 3 can be checked by the normal sequence.

The map then lifts formally over the pencil. The [formal image proof](cyclic-prym-formal-image.md) finds a single equation containing the images to all orders without algebraizing the source. Its generic fiber detects $A$ even after resolving its singularities. Irreducibility on the line gives the transfer to $t=-5/7$. The initial map must already detect the **whole 372-dimensional pair**, so $h^{2,0}(Y)\ge67$.

### First unresolved calculation

Construct a ramified map for (1)–(3). Try a degree-$d$ divisor singular doubly along a surface with smooth strict transform, checking the canonical restriction at the branch curve of the two sheets. Another candidate is an ample threefold in a generically finite fourfold cover with a divisor class that contributes to the protected character. Check the lift of $S$ before higher orders. Every everywhere immersive projective threefold fails by Fulton–Hansen connectedness. The parity join of the two Fermat plane sextics fails at first order even on covers.

The [curve-family test](cyclic-prym-period-kernel.md), the [two-curve construction](cyclic-prym-two-curves.md) and the [moving marks](cyclic-prym-frame-mark.md) remain independent alternatives. No affirmative instance of the new criterion or Lean certificate is known.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in period_kernel maps; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML and a C++17 compiler. The middle calculation takes several minutes. Expect the earlier determinants 88 and 1, closure sizes 40, 74, 82 and 416 singleton signatures plus five doubletons. Multiplication by $S$ has a rank-41 minor of determinant 4. The corrected volume coefficients in orders 2 through 121 span all 120 invariant middle labels with determinants 101 and 86 modulo 127 and 131. These are exact finite checks. The deformation and Hodge arguments are proofs for review.

## Previous period kernel checkpoint

**[One vanishing direction at Fermat](cyclic-prym-period-kernel.md).** Let $F_0$ be Fermat and $S$ the six mixed monomials summed with coefficient one, so the fixed equation is $F_0+(5/7)S$. On $X_0=(F_0=0)$ seek a family of smooth connected curves, with general member $C$ and $N=N_{C/X_0}$, satisfying the following.

1. Its parameter open is smooth as an open of the **Hilbert scheme**, with a smooth projective compactification whose omitted set has codimension at least two. Arbitrary flat limits are allowed inside this open.
2. At the general curve, $\bigwedge^2 H^0(N)\to H^0(\bigwedge^2 N)$ is onto.
3. Writing $J_C$ for the normal image of $H^0(N_{C/\mathbb P^5})$ in $H^0(\mathcal O_C(6))$, check
$$
                 S|_C\in J_C,\qquad u^3x^3|_C\notin J_C .
$$
This would suffice for the fixed problem by [deformation and specialization](cyclic-prym-obstruction.md). The first membership is required generically for this fixed direction. One tangent computation does not certify the family.

The [trace argument](cyclic-prym-variational-ext.md) forces the cylinder kernel at Fermat to contain conjugates of its triple products. Correct the pencil at orders two through 28 to make the central $(3,1)$ projection of the volume linear in the parameter. Its $(1,3)$ coefficients force 26 monomials into the kernel. Products then force **all 82** invariant numerators for the order-six group. A successful component detects all 208 odd-parity numerator labels jointly and has rank 208 or 344 on $H^{3,1}$. No nonidentity automorphism can preserve each general curve individually. For [elliptic curves](cyclic-prym-elliptic-symmetry.md) some symmetry tests also work without the compactification hypothesis.

### First unresolved calculation

Construct a family without individual curve symmetries. For a rational parametrization $h$ of degree $e$ with normal splitting $\mathcal O^2\oplus\mathcal O(-2)$, the test is membership and nonmembership in $\sum_i h_i^5 H^0(\mathcal O(e))$ in the binary forms of degree $6e$. For a covering elliptic family $N$ is trivial and the wedge test is automatic. Try mixed sextic identities on an elliptic normal curve, first checking full tangent rank and the two normal tests on the same component. Also investigate whether the obstruction two-form can be extended across singular parameter divisors after a ramified lift. The compactness argument in the theorem does not cover a general such boundary.

On the fixed sextic, the [two-curve construction](cyclic-prym-two-curves.md) and [moving marks](cyclic-prym-frame-mark.md) remain independent alternatives. For mixed complementary planes use the [parity constraint](cyclic-prym-gap-six.md) at gap six and the [rotation test](cyclic-prym-rotation.md).

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in obstruction elliptic_symmetry period_kernel; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, NumPy, SymPy, PyYAML and a C++17 compiler. Expect determinants 88 and 1 modulo 101 and 109, closure sizes 40, 74, 82 and 416 singleton signatures plus five doubletons. The period check uses two gradient orders and a direct expansion through order six. Finite checks are exact. Geometric and Hodge arguments are proofs for review. No family satisfying the hypotheses and no Lean certificate have been found.

## Previous variational and two-curve checkpoint

**[A first-order test for a whole family of curves](cyclic-prym-obstruction.md).** One may work at Fermat, or at another smooth invariant sextic. Take an open of the Hilbert scheme which is smooth as a scheme and has smooth projective compactification with complement of codimension at least two. For a general smooth curve with normal bundle $N$, require $\bigwedge^2 H^0(N)\to H^0(\bigwedge^2 N)$ onto. Check that the 41 invariant numerator directions of type $(3,1)$ are in the image of the normal map to $H^0(\mathcal O_C(6))$. If so, the component moves with the original pencil. Detecting **one** protected direction outside the image would suffice. At Fermat the first 41 volume derivatives on that pencil already test all these invariant directions.

The [deformation proof](cyclic-prym-variational-ext.md) uses the first possible obstruction to lifting. Pairing it with two tangent fields gives a holomorphic two-form, extending even across arbitrary flat limits inside the smooth Hilbert open. Its cohomology class off the boundary comes from the corresponding volume derivative. Vanishing of the $(2,0)$ part forces the obstruction form itself to vanish. This does not handle a divisorial singular locus of the Hilbert scheme. For a surface of rational curves with general splitting $\mathcal O^2\oplus\mathcal O(-2)$ the wedge condition holds. A complete family of smooth rational curves with everywhere immersive evaluation is impossible by a Chern number inequality.

**[Two disjoint curves](cyclic-prym-two-curves.md).** With ideals $I,J$ as there, seek a homogeneous $C$ of degree $d-6$ with
$$
         FC\in I^a+J^b,\qquad AC\notin I^{a-2}+J^{b-2}+(F).
$$
This suffices even with multiplicities in the resulting divisor. The [rotation operator](cyclic-prym-rotation.md) excludes all pairs of ideals stable under $T\mapsto\rho T$ for a primitive cube root, including the original coordinate split. For complementary linear triples with smooth plane sections the gap $a+b-d$ must be at least six. At six, the divisor is prime and [both planes must preserve parity](cyclic-prym-gap-six.md). This uses the **odd** numerator parity of the protected labels.

### First unresolved calculation

Look for a moving family at Fermat passing the [first-order test](cyclic-prym-obstruction.md#the-test). For a rational parametrization $h$ of degree $e$ with the indicated splitting, the quotient of binary forms of degree $6e$ by $\sum h_i^5 H^0(\mathcal O(e))$ has dimension one. Test all 41 invariant monomials and at least one protected one there. For an elliptic curve with trivial normal bundle the wedge test also holds. Try curves with two commuting reflections, checking that no volume direction survives the cylinder and that the Hilbert open survives in codimension one. A tangent calculation alone does not prove any of the required Hilbert hypotheses.

For the two-curve construction start at gap six with complementary mixed parity planes that are moved by rotation. Use the [contact restriction modulo $T^2$](cyclic-prym-rotation.md#4-unstable-ideals-and-cancellation-of-rotated-values) and the degree inequality on the axis surfaces. The [plane specialization test](cyclic-prym-planes.md) and [moving marks](cyclic-prym-frame-mark.md) remain alternatives.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
for t in single centralizer adjoint rotation gap_six obstruction; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML, python-flint and a C++17 compiler. The projected quadratic and cubic ranks are 119 and 739. The period minors are 841 modulo 1009 and 991 modulo 1013. The finite checks are exact. The deformation, Hodge and intersection arguments are proofs for review. Neither a successful component nor a Lean solution is known.

## Previous intersection and specialization checkpoint

**[A numerical test on a family of curves](cyclic-prym-intersections.md).** On the fixed fourfold let $K$ be the order-six subgroup with weights $(2,0,0,3,3,1)$, and $\gamma$ rotation of $T$ by a primitive cube root. Take any integral-coefficient correspondence $\Gamma$ of codimension three on $B\times X$ for a smooth projective surface $B$. Put
$$
       S_j=\sum_{h\in K}\deg\big(\Gamma\cdot(1,h\gamma^j)_*\Gamma\big).
$$
Then $S_2=S_1$ and $S_1-S_0=3348m$ with $m$ a nonnegative integer. **One strictly positive difference suffices.** It is equivalent to a nonzero projected cylinder. This follows from the [endomorphism computation](cyclic-prym-centralizer.md), duality and the trace formula. There is also a mixed test with two cycles. Arbitrary choices of closure over the boundary of $B$ do not affect these differences.

**[A plane test at five](cyclic-prym-planes.md).** On the Fermat reduction put $U=(u,T,y)$, $W=(v,x,w)$, $L=\{W=\eta U\}$ for $\eta=1+\sqrt2\in\mathbb F_{25}$ and $\Delta=\sum_{h\in K}(hL-h\gamma L)$. A second plane $Q$ pairs to $-1$ with $\Delta$. With smooth projective reduction of $B$, the intersection on $B_0$ of the transposes of the specialized cylinder applied to $Q$ and $\Delta$ gives $m$ itself. More generally, for a [flat projective threefold model mapping to the sextic](cyclic-prym-planes.md#testing-a-threefold-without-lifting-divisors), one may test a Cartier divisor on the **whole special fiber**, or compatible classes on its components in the normal crossings case. A pushed class with nonzero pairing against $\Delta$ suffices. The model and morphism must extend. The special divisor itself need not lift. The simple Fermat join has difference 3240, so it cannot lift by itself with the indicated good reduction.

**[Toric fibers](cyclic-prym-toric-fibers.md).** For all 16 toric projections of curve genus through six, every family built from components of fibers has $m=0$. Two maximal minors or a cubic test control geometric integrality over a surface in the base. This leaves open two-forms on the total space that do not come from the parameter surface. The [vertical theorem](cyclic-prym-vertical.md) covers these too for the original genus-four projection.

### First unresolved calculation

Seek a degeneration to several Fermat components that passes the plane test. Start by testing whether a plane class on a join can be extended by compatible classes on adjacent components. Account for the multiplicities and compare with the single-join obstruction. In parallel construct a divisor singular along two disjoint curves using the [intermediate model criterion](cyclic-prym-rigid.md#a-pairing-on-an-intermediate-model). For example with $I=(u,v,T)$ and $J=(x,y,w)$ seek $a,b\ge3$ and a homogeneous $C$ satisfying
$$
           FC\in I^a+J^b,\qquad AC\notin I^{a-2}+J^{b-2}+(F).
$$
The first condition gives two polynomial lifts of one divisor with the stated orders. The second tests failure to interpolate the two normal derivatives. Check the reducedness and prime-component issues before using it. In the parity split the two mixed blocks of $F$ share the factor $y$. This prevents an immediate regular-sequence reduction. The [weighted graph](cyclic-prym-adjoint.md#2-starting-from-a-center) and [moving mark](cyclic-prym-frame-mark.md) routes remain alternatives.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
python3 -B "$d/cyclic_toric_curves.py"
for t in single centralizer intersections planes toric_fibers; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
python3 -B "$d/cyclic_prym_primitive.py" --cross-check
~~~

Use Python 3.10 or later, SymPy, NumPy, PyYAML, python-flint (tested with 0.9.0) and a C++17 compiler. Expect the plane triples $(19,-8,-8),(-1,2,2),(0,1,2)$, all 651 points checked on each of three planes, the join difference 3240 and 16 toric cases with no factor above degree six needed. The finite checks are exact. The geometric and arithmetic arguments require review. There is no successful degeneration, divisor or Lean certificate yet.

## Previous rigidity and endomorphism checkpoint

**[A rigid support](cyclic-prym-rigid.md).** On any smooth birational model where a contributing prime $Y$ becomes smooth, its strict transform $Y'$ must satisfy $h^0(mY')=1$ for every $m\ge1$. A pencil would force a nonzero invariant holomorphic two-form on a resolution of the pencil, birational to $X$. The [intermediate model test](cyclic-prym-rigid.md#a-pairing-on-an-intermediate-model) also applies before full resolution.

For an integral surface $S\subset X$ the [center test](cyclic-prym-adjoint.md#2-starting-from-a-center) asks for a degree-$d$ polynomial $D$ with $\nabla D|_S=\lambda\nabla F|_S$ and $A\lambda$ outside the image of degree-$d$ polynomials on $S$. Success is sufficient. On the full adjoint scheme of a reduced divisor there is an equivalence. If the test succeeds on $S$, the divisor is prime, the two generic transverse branches are distinct, and
$$
             H^0(X,\mathcal I_{S/X}^{(2m)}(md))=\mathbb C D^m
                                    \qquad(m\ge1).
$$
No lower degree is possible at those symbolic orders. The least degree of an equation of $S$ on $X$ exceeds $d/2$. The [double cover of the branches](cyclic-prym-rigid.md#the-two-transverse-branches) must supply 67 anti-invariant holomorphic two-forms and a map of rank 372.

**[All surface classes](cyclic-prym-primitive.md).** The filtered Frobenius test at 37 rules out a subrepresentation entirely in step two of the full primitive cohomology after any finite local extension. In particular every algebraic surface on $X$ has class $aH^2$ with $H$ the hyperplane class and $a$ integral. In particular [four homogeneous products](cyclic-prym-primitive.md#short-homogeneous-decompositions) are necessary and sufficient for $F$. Within the protected pair $V$ the [middle calculation](cyclic-prym-middle.md) finds no Tate eigenvalues at 37. The [endomorphism calculation](cyclic-prym-centralizer.md) gives $\mathbb Q(\omega)$ for rational endomorphisms built from the specified cohomological operations. Every constructed image in $H^4(X)$ with nonzero projection to $V$ contains **all 372 dimensions** before projection. This includes the image of one contributing divisor. These arguments do not classify arbitrary rational Hodge substructures.

**[The tangent surface is excluded](cyclic-prym-symbolic.md).** For a reduced rank-drop surface of pure codimension two from a split source mapping to the kernel of a basepoint-free row on $X$, every normal derivative interpolates on the whole surface. This includes arbitrary twists, arbitrary numbers of generators and the symbolic square. See also the [exterior square identity](cyclic-prym-kernel.md). A proper component or a nonsplit source calls for a separate test.

### First unresolved calculation

Build a surface with one symbolic square by lifting it to the graph $y=\lambda$ in weighted projective space, with $y$ of weight $d-6$. It lies in the singular locus of $D-yF$. Seek a presentation of that singular locus retaining a nonpolynomial $\lambda$ after multiplication by $A$. In parallel test a nonsplit source $\mathcal A$ in the [determinantal construction](cyclic-prym-symbolic.md#1-the-statement-including-nonsplit-sources). If the stated vanishings hold, the obstruction to deforming the bundle and its map to the ambient split bundle must see all 67 sextic directions. Test this before attempting to lift $D$. The [weighted cubic contact test](cyclic-prym-contact.md) remains a separate route through one moving mark. The mathematical arguments are for review. The finite checks below are exact. The protected certificate is open.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
for t in single adjoint kernel symbolic centralizer; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
python3 -B "$d/cyclic_prym_primitive.py" --cross-check
~~~

Use Python 3.10 or later, SymPy, NumPy, PyYAML, python-flint (tested with 0.9.0) and a C++17 compiler. The centralizer run includes the middle calculation. Expect 392,001 protected coefficient comparisons, endomorphism ranks $1680,1066,1066,675$, determinants $1,14$ on the two positive signs and 2,469,843 comparisons in the full primitive test with all 18 blocks reaching full rank. The geometric arguments need separate review.

## Previous adjoint, contact and node checkpoint

**[Start with a surface](cyclic-prym-adjoint.md#2-starting-from-a-center).** For an integral surface $S\subset X$ and a degree $d$, find $\lambda\in H^0(S,\mathcal O_S(d-6))$ and a degree-$d$ polynomial $D$ such that
$$
       D_i|_S=\lambda F_i|_S\quad(0\le i\le5),\qquad
       A\lambda\notin \operatorname{im}(S_d\to H^0(S,\mathcal O_S(d))) .
$$
Here $D_i,F_i$ are partials, $S_d$ denotes degree-$d$ polynomials and $A=u^3x^3$. These are linear tests. Success would give a prime support. For a given reduced divisor there is an **equivalence** using its full adjoint subscheme in place of $S$. If the divisor contributes, [one surface over its singular locus](cyclic-prym-adjoint.md#4-one-surface-over-the-singular-locus) must have at least 67 holomorphic two-forms. In particular ordinary isolated points alone require a point of multiplicity at least ten. The adjoint equations have [no degrees one through three and only five possible quartic directions](cyclic-prym-adjoint.md#3-saturation-and-the-jacobian-ring).

**[The cubic quotient](cyclic-prym-contact.md#the-test).** An alternative exact test uses a morphism $g\colon Y^3\to W$ where $Z=T^3$ on the weighted quotient. Resolve $B=\operatorname{div}(g^*Z)$ and lift the adjunction form $vx$ on $R=\{Z=0\}$ locally. Its pullback modulo $\lfloor B/3\rfloor$ must **fail** to extend to a single global section of $\omega_Y\otimes g^*\mathcal O_W(1)$. One may use a [moving direction on a weighted line](cyclic-prym-frame-mark.md), without choosing a cubic frame. For a degree-$d$ prime support it suffices to look at directions of field degree at most $3d$. The compact frame correspondence acts by $2160$ on the two relevant types after composition. [All constant levels](cyclic-prym-tangency.md) of $[T^3:L]$ and elliptic sums of their marks give zero.

**[Arithmetic input](cyclic-prym-node.md).** At $p=209306897$ the integral model is regular with one free orbit of 18 ordinary double points in the special fiber. The action on the vanishing cycles is a possible test of whether a proposed surface can contribute. The finite calculations are exact. The geometric criteria and bounds are proofs for review. There is no successful center, mark or protected certificate yet.

### First unresolved calculation

Compute the linear map $F\colon H^1(\mathcal I_S(d-6))\to H^1(\mathcal I_S^2(d))$ in projective space for smooth surfaces with a prescribed nonzero first space. Test $A$ on its kernel. One source to investigate is the rank-drop locus of three sections of $T_X(4)$ from skew matrices applied to $\nabla F$. When its cokernel sequence is $0\to\mathcal O_X(-4)^3\to T_X\to\mathcal I_{S/X}(12)\to0$, the first space for $d=12+j$ identifies with the Jacobian piece $R_j$ by the tangent and Euler sequences. Determine whether any equation vanishing doubly along $S$ gives a nonzero class. Also try rank-drop surfaces for kernels of other basepoint-free systems, where the corresponding module may be easier to control. On the line side try varying the direction so that cubic contact survives base resolution and the data in [equation (3)](cyclic-prym-contact.md#a-formula-on-marked-lines) fail simultaneous extension.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single traces dual frame_product elliptic_poles area tangency frame_mark contact adjoint node; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
python3 -B "$d/cyclic_line_dimension.py"
~~~

Use Python 3.10 or later, SymPy, NumPy, PyYAML, python-flint (tested with 0.9.0) and a C++17 compiler. Expect the marked Jacobian and contraction checks, adjoint ranks $1,6,21,56,121,156,67$, ordinary threshold 10, logarithmic Hessian determinant $25725008$ and $(7F)/p=134723294$ modulo the node prime. See the [frame connectivity](frame-cover-connectivity.md#reproduction-and-credit), [incidence](incidence-irreducibility.md#reproduction-credit-and-limits) and [arithmetic](cyclic-prym-single.md#reproduction) replays for background.

## Previous elliptic pencil and Riccati checkpoint

**[A single elliptic pencil](cyclic-prym-area.md).** On the [fixed frame threefold](cyclic-prym-frame-product.md#a-normalized-frame) use $\Omega=(v_0x_1+v_1x_0)\sigma$ from (1)–(2). A protected certificate exists exactly when some generically finite $r\colon C\to B$, rational pencil $z$ on $C$ and holomorphic top form $\Psi$ satisfy
$$
 z_*(i\Psi\wedge\bar\Psi)
   = c\frac{i\,ds\wedge d\bar s}{|s|^{4/3}|1+s|},
          \qquad \int_C\Psi\wedge r^*\bar\Omega\ne0 .
$$
One can take $\mathbb C(C)=\mathbb C(B)(z)$. The forms satisfying the measure condition constitute a **vector space** $L_z$. It is equivalent to [Gauss–Manin equation (3)](cyclic-prym-area.md#equivalent-algebraic-tests). It also suffices to find a rational vector field $u$ on $B$ with $u(z)=3z(1+z)$ and $\operatorname{div}_\Omega u=(2+5z)/2$. See the [explicit primitive and finite trace version](cyclic-prym-elliptic-poles.md). If the pairing succeeds, $\dim L_z\ge26$ and at least 67 independent flat holomorphic two-forms occur on a smooth full fiber after elliptic base change. At each of $0,-1,\infty$ the [leading coefficients on divisible fiber components](cyclic-prym-area.md#the-three-special-fibers) must have joint rank at least 26. The [original spatial frame current](cyclic-prym-frame-product.md#why-an-entire-spatial-current-cannot-suffice) cannot suffice even with arbitrary spatial poles.

**[Direct moving-point construction](cyclic-prym-riccati.md).** The preceding question about solving for the scalar and then the point is now a pair of Riccati equations with three free vector components. For regular $S$ a rational field regular and transverse at the generic point of $\ell=0$ cannot work. For each of the remaining three rows of the [negative table](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor) the natural choice in [the new table](cyclic-prym-riccati.md#the-other-three-coefficient-derivatives) cannot lift through the 72 spatial sheets. This covers all 26 basic fields, including arbitrary combinations within a row, for these choices of field and representative. The [one-pole criterion](cyclic-prym-one-pole.md) still allows general fields and correction modulo the full adjoint image. These are mathematical arguments for review.

### First unresolved calculation

Construct a rational $z$ from a marked direction $[S:T]$ of a fixed frame $h_0 S+h_1 T$. The Fermat elliptic quotient gives $z=-4S^3T^3/(S^3+T^3)^2$ on this chart. Try a moving direction for which the pole components acquire the needed multiplicity six on a resolution. Compute the leading two-forms there before trying (3). For a direct alternative on the sixth-root curve, choose $Q=0$ in [Riccati (1)](cyclic-prym-riccati.md#the-two-equations) with a field differing from the table by a divergence-free term. The residue field $V+tZ$ then fixes $(2-9t+27n)^2/(1-3t)^3$ when defined. Use this first integral to construct the other coefficient of a closed two-form and recover $Z$. No contributing pole, protected primitive or Lean certificate is known here.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single traces graphs dual sheets support leaves uniform vertical residues one_pole point riccati frame_product elliptic_poles area; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. In addition to the preceding checks, expect the two nonintegral orders and three lifted curve computations, the frame minor 11 and middle coefficient 1 modulo 13, the elliptic primitive and the branch indices 3, 2 and 6. The [arithmetic inputs](cyclic-prym-single.md#reproduction) have further replays.

## Previous vertical support and moving-pole checkpoint

**[Every contributing divisor dominates the spatial base](cyclic-prym-vertical.md).** For the projection $(r,c,d)=(uv/w^2,xv^2/w^3,yv^2/w^3)$ on the fixed member, this excludes all vertical supports and all zero-relative-residue primitives for the [67 tests (1)](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor). In particular [equation (6)](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move) with all four operators and arbitrary rational inputs cannot hold for a nonzero label combination. There are formal solutions of every order along $m=n=0$. The global obstruction uses [connectedness of the 72 sheets for every fixed pair of distinct Prym parameters](cyclic-prym-uniform.md), transport of the negative differential and an impossible order $2/3$. These are geometric arguments for review.

**[One irreducible moving pole](cyclic-prym-one-pole.md).** Put $K=\mathbb C(r,c,d)$, $b=m-\ell^2/4$, $D(p)=p^2-4p^3-4n+18np-27n^2$ as in the [setup](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor). Let $\mathscr I$ be the sum of the four operator images in (6). The 26 negative classes $[S]$ are independent in $K/\mathscr I$. A certificate exists exactly when some point $t$ algebraic over $K$ with
$$
               y_t^6=f(t)=(t-b)^5(t-m)^4D(t)\ne0
$$
has a compact holomorphic two-form of the prescribed character with **nonzero** [correction (5)](cyclic-prym-residues.md#a-formula-without-interpolation) modulo $\mathscr I$. For that point the correction map then has rank 26. The two holomorphic eigenspaces on the six-sheet algebra over $K(t)$ must have dimensions at least 26 and 41. One can also work [directly on the genus-four curve](cyclic-prym-point.md) with a nine-column linear system that includes the ramified cases. The [general scalar correction](cyclic-prym-residues.md) permits arbitrary residues and gives the primitive explicitly once the adjoint equation is solved.

### First unresolved calculation

Use the [tangent field in (5)–(6)](cyclic-prym-residues.md#a-formula-without-interpolation) to construct $t$ and the residue together. Try to make (5) equal to a specific $S$ before reduction modulo $\mathscr I$. For instance the label $vxT^4$ uses $\partial_\ell(c/J)$ at fixed $m,n$. Solve for $G$ using (5) and check the two differential constraints on $t$. For proposed compact residues the [fixed dual numerator](cyclic-prym-cm.md#one-fixed-numerator-suffices) can test a nonzero contribution after transfer to $X$. The [Picard chart](cyclic-prym-picard.md) and the [K3 rulings](cyclic-prym-rulings.md) remain alternative routes. No contributing point, protected primitive or Lean solution is known here.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single traces graphs dual sheets support leaves uniform vertical residues one_pole point; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. Expect the degree-72 arithmetic fiber tests, the twelve simple origin sheets, the transport and order calculation, the filtered operator, the moving-root identities, all 67 homogeneous derivatives and three rank-nine systems. The [arithmetic inputs](cyclic-prym-single.md#reproduction) have further replays.

## Previous two-moduli and Picard checkpoint

**[A three-variable equation](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move).** In equation (6) one can work entirely in $\mathbb C(r,c,d)$ with arbitrary poles. Use $J=\det\partial(\ell,m,n)/\partial(r,c,d)$ from the [72 sheets](cyclic-prym-sheets.md), and $\partial_i$ the coefficient derivatives in $\ell,m,n$ order. For example it suffices to represent
$$
 S=(\partial_1+\ell\partial_2/2)(c/J)
   =T_0 H-\left(\partial_1^2+\frac{\ell}{2}\partial_1\partial_2+\frac16\partial_2\right)U
           +P_b^* V+P_m^* Z_1 .
$$
This test characterizes primitives of (1) in the negative sign with zero relative residues on the generic Prym cover. It also works for any nonzero constant combination of the 26 negative labels. There is a [direct factorization on the original sextic](cyclic-prym-scaling.md#a-factorization-on-the-original-sextic) of the nine-term combination from the preceding checkpoint.

**[Two moduli](cyclic-prym-leaves.md).** On fixing both moduli these 67 representatives are independent modulo field exact forms, even allowing arbitrary poles on correspondences and algebraic coefficients in the moduli. Thus the $T_0$ term alone cannot suffice. The test uses simple ramification on the spatial cover and three full residue ranks. The same note gives a genus-three hyperelliptic chart for ordered pairs of spatial sheets at $k=5/7$.

**[Picard curve](cyclic-prym-picard.md).** A degree-three correspondence in both directions replaces the genus-four Prym by a cyclic cubic with quartic branch polynomial over a single flex extension. The composition is three on all three forms. An [elliptic graph at Fermat](cyclic-prym-picard-tail.md) has nonzero pairing on $vxT^4$. Its simplest [deformation through three branches](cyclic-prym-picard-corner.md) has zero projected Gysin image on the generic coefficient line when using the full cubic correspondence on forms from the indicated incidence. This leaves further covers, other incidences and the isolated protected point open. The geometric statements are arguments for review.

### First unresolved calculation

Seek a solution of (6) using the mixed second derivative, which after multiplying the input by $m-b$ commutes with $T_0$. Check its action on the residue obstruction, taking derivatives in the full spatial field before restricting to any curve. Include the other two operators, or allow genuine residue classes on moving horizontal divisors of the Picard equation. In that chart try changing the angular graph to include the $r$ sheet at shape infinity. A construction directly on the protected member can use the [fixed dual numerator](cyclic-prym-cm.md#one-fixed-numerator-suffices). The K3 correction below remains an alternative.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single traces graphs dual sheets six k3 rulings scaling leaves picard picard_tail picard_corner; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. Expect final residue ranks $26,4,37$ modulo 1009, both Picard traces, the Fermat trace and the two central charts. The [arithmetic inputs](cyclic-prym-single.md#reproduction) have further replays. No protected primitive or Lean certificate has been found.

## Previous K3 and scaling checkpoint

**[A separated right side](cyclic-prym-scaling.md).** At the fixed $k=5/7$ use the coordinates $(r,c,d,a)$ and twist $g_-$ of the [26-label equation](cyclic-prym-dual.md#moving-the-coordinate-with-the-graphs). It suffices to solve
$$
 \sum_{i=r,c,d,a}\left(\partial_i H_i-\frac{\partial_i g_-}{6g_-}H_i\right)
                     =\frac{400a^2+1739a+196}{a(4a+1)d}
$$
with arbitrary rational poles. The [second ruling](cyclic-prym-scaling.md#the-equation) gives an equivalent equation in $(L,C,D,a)$ with $D$ replacing $d$ and twist $a^4(a+1/4)^5 L^2 Q$. The differential in $L$ is holomorphic on the discriminant curve. A combination of nine labels removes the extra pole from a coefficient change. It is unique up to scale within the table of 19.

**[Switching K3 rulings](cyclic-prym-rulings.md).** The [K3 surface](cyclic-prym-k3.md) common to the two genus-four projections has geometric generic Picard number six. There is an explicit correspondence of degrees 14 and 18 between its discriminant curves, with multiplier six on the distinguished differentials both ways. The switch removes two constant elliptic factors and leaves rank eight in the selected character. The single label $u^4Tw$ gives equation (1) of the switching note.

**[Where to seek a support](cyclic-prym-pencils.md).** For the fixed member, on the fourfold of the two radical covers, a smooth fiber of any pencil contributes zero through ambient Gysin followed by any rational algebraic correspondence to $X$. This uses the [surface calculation](cyclic-prym-shape.md), which also excludes all correspondences from the stated threefolds imposing a relation between Fermat shape and twist. Separately, [four local traces](cyclic-prym-moving-trace.md) obstruct regular lifting of the specified nonzero Fermat pairing on all constant translates of the previous elliptic graph. These are geometric arguments for review. They leave special fibers, more general incidences and primitives with arbitrary poles open.

### First unresolved calculation

Work on the new equation in $L,C,D,a$. At $D=0$ the polynomial $Q$ becomes $-27(L^2+C^6)^2(L^2+1+ak^2)^2$. The [residue on both cubic branches](cyclic-prym-scaling.md#exact-residue-on-the-split-fiber) is exact. Seek a rational correction away from $D=0$ or a moving support through this degeneration, retaining the dependence of the ruling differential on $a$. Explore a splitting of the $L$ or $B$ sheets over a surface, including incidences that use the old $r$ sheet. For any proposed map directly to $X$ test the [fixed dual numerator](cyclic-prym-cm.md#one-fixed-numerator-suffices) and the [67-dimensional condition](cyclic-prym-single.md). The pair equation below and [elliptic product](cyclic-prym-fano.md) remain alternatives.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in single traces graphs dual six elliptic moving infinity moving_trace shape k3 rulings scaling; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. Expect four trace bounds $1,2,2,3$, surface bounds $1,7,19$, K3 and ruling derivative minors 401 and 170 modulo 1009, both rational trace values six, and rank 18 at the additional pole. For full first-slope checks see the single-divisor checkpoint below. The protected certificate and Lean verification remain open.

## Previous inverse-sheet and moving-graph checkpoint

**[Two inverse sheets](cyclic-prym-six.md).** At $k=5/7$ the polynomial $P(r)=m+a\ell^2$ has six inverse sheets over $p$, with group $S_6$ even over the two radical covers. Of the 67 label traces in $r$, 64 vanish and three are exact. A primitive for **one pair difference** suffices. In (1) of the linked note this is a scalar equation in four rational variables with unrestricted poles. The [elliptic chart](cyclic-prym-elliptic.md) identifies the cover after $q^3=c^6+d^6$ with a degree-24 cover of a product of four fixed elliptic curves. Its equations include a split cubic candidate (5).

**[A moving elliptic graph](cyclic-prym-moving.md).** On the original coefficient line let $e_\xi=e_\infty-e_N$ in the notation there. At Fermat the total Gysin pairing is nonzero on $2\sigma$ and the six rotations match forms on an adjacent chart over all three poles of $a$. This gives a starting class. There is no proof of an algebraic smoothing or nonvanishing at the protected point.

**[The second-order condition](cyclic-prym-second.md).** The displayed first-order lift of $2\sigma$ on this graph cannot persist unchanged to order two with the stated regularity. A closed lift needs a new mixed component of character $((3,5),(1,1))$. Its one-form on the central surface has just two coefficients over the elliptic and shape parameters. The proof for review compares a rational correction along the discriminant with its forced pole at $\pi=0$.

**[The shape-infinity obstruction](cyclic-prym-infinity.md).** An additional smooth chart on this graph rules out **any** first-order regular lift with nonzero value of the displayed Fermat pairing, allowing all other leading components. At $\pi=0$ with $c=\pi C$ general the two remaining coefficients would force a nonconstant function of $p,z$ to belong to $\mathbb C(c^2z/p)$. Translating the elliptic difference by a nonzero two-torsion point changes the chart while preserving the Fermat pairing.

### First unresolved calculation

Test the translated and mixed elliptic graphs on compact models. At the shape boundary analyze the chart $\alpha=\beta\pi$ and the possibility of smoothing several branches together. In the six-sheet equation use the part of holomorphic two-forms with trace zero in $r$, keeping the elliptic base differential in all regularity tests. If a graph stays too small, change the incidence so that the elliptic relation itself uses the $r$ sheet. A successful construction needs a nonzero projected Gysin value. The [single-divisor argument](cyclic-prym-single.md) and [residue sum](cyclic-prym-cm.md#one-fixed-numerator-suffices) apply directly at the protected point. The pair equation, the [eleven multipliers](cyclic-prym-dual.md) and the [elliptic product](cyclic-prym-fano.md) remain alternatives.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in traces graphs dual six elliptic moving second infinity single; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy and PyYAML. Expect five simple finite branch values, 64 zero traces, three derivative traces, checks of the two elliptic inverses and second-order identities, and determinant $-27V(4U^3-V^2)^2$ for the six conditions, followed by the two basis and leading-term checks. For all first-slope checks add the verification in the next section. Geometry and regularity require mathematical review. The target remains open.

## Previous single-divisor checkpoint

**[A single prime divisor suffices](cyclic-prym-single.md).** At $k=5/7$, if any smooth projective threefold mapping to $X$ has nonzero projected Gysin image on holomorphic two-forms in the target pair, its actual image contains all 67 classes. The argument for review uses the split and inert calculations below, coprimality of 41 and 26 and a slope $1/2$ in the competing parity sector. Thus a successful divisor has a prime component that works alone, of class at least eight and with at least 67 holomorphic two-forms on its resolution.

**[One finite test](cyclic-prym-cm.md#one-fixed-numerator-suffices).** For such a map it suffices to get a nonzero residue sum (1) with numerator $uv^4T^4xy^4w^4$ against one global holomorphic two-form. Vanishing for this numerator on a full basis excludes that map. For products of a curve with the constant elliptic curve of $j=0$ or a Fermat sextic curve, any algebraic correspondence of the required bidegree sends holomorphic two-forms to zero after projection to the target pair.

**[A consequence for denominators](cyclic-prym-single.md#the-jacobian-ideal-and-the-octic-direction).** Every successful denominator of degree at most eleven lies in $J(F)$. In degree eight this excludes all $t\ne0$ adjustments of the exceptional direction, even isolated ones. Together with earlier work this closes the proper invariant `12345` chart. The full octic problem remains parked. In degree twelve the joint first-equation kernel modulo $J(F)$ consists of two explicit determinant classes.

### First unresolved calculation

Find a contributing threefold on the fixed member or a primitive for one of the [small multipliers](cyclic-prym-dual.md). Continue the elliptic difference graph from the Fermat limit through the poles of $a$, using the six inverse $r$ sheets of $p=m+a\ell^2$ and their differences to track the required trace. Look for two-forms involving the other base coordinates that extend to a smooth compact model. The [elliptic product test](cyclic-prym-fano.md#a-geometric-way-to-look-for-a-primitive) and the residue sum above are alternative ways to verify a positive construction. Separately test the degree-twelve determinants against the second equation.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
for t in single traces dual graphs fano sheets support; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy, PyYAML and a C++17 compiler. In addition to the split and inert checks below expect 423,596 central multinomials giving $55\bmod121$, two Frobenius steps giving $5\bmod11$ independently, and quotient dimensions 2 and 0 in degrees 12 and 13. These are exact finite calculations. The comparison, single-support and residue arguments are mathematical proofs for review. No positive pairing, rational primitive or Lean certificate has been found.

## Previous fixed-member checkpoint

**[One relation on the fixed sextic suffices](cyclic-prym-fixed.md).** On the two order-three sectors trivial under the other symmetries, the kernel of restriction to the function field in $F^3$ is zero or all 67 dimensions. The proof for review takes all conjugates of a support. At good split primes 37 and 67 the slope-one factor degrees on the 41-dimensional end give only the common subset sums $0,41$. At the inert prime 11 the two-step product fills the 26-dimensional end. This does not decide which kernel occurs.

**[Eleven small multipliers](cyclic-prym-dual.md).** Set $(u,v,T,x,y,w)=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$. On $T=1$, a rational primitive of **$vx\,\Omega_X$** would suffice, with $\Omega_X$ the regular volume form. The equivalent reciprocal test is
$$
   \sum_{i=r,c,d,p}(\partial_i H_i-H_i\partial_i f_-/(6f_-))
       =c\left(1+\frac{\ell^2}{3(p-m)}\right),\qquad
   f_-=(p-b)^5(p-m)^4D .
$$
Use $k=5/7$, $\ell=k(r^3+rd+cd)$, $m=r^6+k(r^3cd+r^2cd+rd^3)$, $n=c^6+d^6$, $b=m-\ell^2/4$, $D=p^2-4p^3-4n+18np-27n^2$. One may replace $c$ by $r$ or $d$, or use any nonzero combination from the [26 rows](cyclic-prym-dual.md#moving-the-coordinate-with-the-graphs) or [41 labels](cyclic-prym-graphs.md) with their respective twists. Poles are unrestricted. The [elliptic product test](cyclic-prym-fano.md) also applies directly on the component with the fixed-member seed.

### First unresolved calculation

Find a primitive for one small multiplier, or a threefold mapping into the fixed member with nonzero projected Gysin image in $F^3$. Try the six inverse $r$ sheets of $p=m+a\ell^2$ at fixed $a,c,d$, and their pair differences. Test moving elliptic graphs on the resulting cover and the possibility of continuing a Fermat pairing through the poles of $a$. Keep the two directions of trace and the character of the test form explicit. The arithmetic method does not require the proposed support to have good reduction.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_frobenius.py" --cross-check
for t in traces dual graphs fano sheets; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

Use Python 3.10 or later, SymPy, NumPy, PyYAML and a C++17 compiler. Expect smoothness determinants $(5,9,62),(2,6,26)$ in prime order $11,37,67$, split degrees $(3,7,8,23),(2,39)$, inert determinant 6 and trace 1. The optional `--cross-check` compares every Frobenius coefficient by two methods. The proof uses comparison and weak admissibility in addition to the exact finite checks. There is no Lean proof of the criterion or certificate.

## Previous product and sheet checkpoint

**[A holomorphic three-form times an elliptic differential](cyclic-prym-fano.md).** On the original line in $k$ the generic equation is equivalent to field exactness of $\Omega_{\mathcal F}\wedge X_E\,dX_E/Y_E$ on $\mathcal F\times E$, $Y_E^2=1+X_E^3$. The threefold uses lines $M(h)+aL(h)^2=q^3$ and $\xi^6=a^2(a+1/4)$. Formula (3) computes the nonzero holomorphic three-form at the two roots of $q$. The geometric test (7) asks for a generically finite cover $r\colon J\to\mathcal F$ and a map $l\colon J\to E$ with some holomorphic two-form $\theta$ giving
$$
           \int_J\theta\wedge l^*(dX_E/Y_E)\wedge r^*\overline{\Omega_{\mathcal F}}\ne0 .
$$
Generically in $k$, both $l$ and $\theta$ must restrict nontrivially to a general surface fiber over the Stein curve of $a$. That surface must have geometric genus at least 98. There is also a nonzero incidence trace directly at the protected member.

**[Two sheets of the coefficient map](cyclic-prym-sheets.md).** The degree-72 map to $(\ell,m,n)$ has full symmetric monodromy. All 41 densities have zero total trace. A primitive on one ordered pair for the difference of the densities suffices. At fixed $\ell,m$ the coefficient curve has genus six. Its six holomorphic forms occur among the label factors. With $k$ free the pair space has a chart over a constant Fermat surface. Take differentials relative to $k$.

### First unresolved calculation

Find a nonzero pairing (7) or a rational primitive in (6) with poles mixing the two factors. Try marking a critical value of $L(h)^2/q^3$ along the line or using a moving elliptic point from the two cubic discriminants. Check any proposed pole on a smooth projective model. An alternative is to find a relation on the pair chart. In parallel, investigate whether a single nonzero $(3,1)$ relation at the fixed member suffices by testing the first crystalline slopes of the two characters at good primes.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in prym_line prym_graphs prym_parabolic prym_sheets prym_fano; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use NumPy, SymPy and PyYAML. Expect 90 distinct finite critical values modulo 1009 and 10007. The line trace sums are 23 and 63 modulo 59 and 71 at the reference member after scaling, and 10 modulo 11 at the protected member. The geometric, monodromy and cohomological arguments are for review. Neither test has supplied a primitive.

## Previous one-parameter checkpoint

**[One relation on the original line suffices](cyclic-prym-line.md).** Keep the six original mixed terms and let their common coefficient $k$ vary. Four Taylor orders at Fermat prove absolute simplicity of the 186-dimensional sector. Eight orders give the rank-95 auxiliary result. One can use all [five graph formulas](cyclic-prym-graphs.md) with $C=1$ and **no extra deformation coefficients**. An explicit sufficient test over $\mathbb C(k)$ is
$$
 \sum_{i=r,c,d,p}(\partial_i H_i-H_i f_i/(6f))
                      =\ell(9n-p)/(p-b).
$$
Here $\ell=k(r^3+rd+cd)$, $m=r^6+k(r^3cd+r^2cd+rd^3)$, $n=c^6+d^6$, $b=m-\ell^2/4$, $D=p^2-4p^3-4n+18np-27n^2$ and $f=(p-b)(p-m)^2D^5$. The opposite single graph with numerator $d^3\ell(1-3p)$ and denominator $p-m$ is another sufficient test. At the single fixed value $k=5/7$ use the [original equation](cyclic-prym.md).

**[Parabolic cohomology](cyclic-prym-parabolic.md)** of the twisted rank-95 system is exactly the 186-dimensional image. Two explicit elliptic quotients identify the finite convolution. One nonzero weight-four connecting class would suffice. The [total-space test](cyclic-prym-total.md) lifts the search to the threefolds swept out by polar surfaces. In the required character one may test an individual component without first finding a fiberwise Gysin relation. Equivalently, on a proposed principal open the compact-to-ordinary comparison for the rank-one system has rank **186 or zero**, and zero gives a generic solution.

### First unresolved calculation

Find a moving divisor with nonzero total Gysin image in [test (1)](cyclic-prym-total.md#setup-and-statement). In particular try the elliptic correspondence from the cusp and the $\xi$ curve, or the surfaces of lines on the auxiliary weighted sextic $V^3=M_6+aL_3^2$. For the line use $p=m+a\ell^2$, $\Delta=D(p,n)$, $\xi^6=a^2(a+1/4)$, $z^6=\Delta$ and $Y=\xi z^5$. Check the deck characters and the compact trace. A separate opportunity is to use the individual inverse sheets of $(r,c,d)\mapsto(\ell,m,n)$ and the marked curve in the preceding checkpoint. A sum over all sheets can have zero trace.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in prym prym_plane prym_graphs prym_line prym_boundary prym_parabolic; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use NumPy, SymPy and PyYAML. The middle ranks on the line are $40,79,118,119$ and $8,16,\ldots,64$, with end ranks 1066 and 184 modulo 101 and 109. The auxiliary leading multiplication has rank **32** here. One nonzero top coordinate suffices. The last replay checks the genus-four equation and the two elliptic maps. The Hodge, comparison and support arguments are mathematical proofs for review. The rational equations allow arbitrary poles. No protected primitive or Lean verification has been obtained.

## Previous boundary checkpoint

**[An exact boundary test](cyclic-prym-boundary.md).** On the [arithmetic plane](cyclic-prym-plane.md) use $Y=\xi z^5$, where $\xi^6=a^2(a+1/4)$ and $z^6=\Delta$. The elliptic correspondence identifies the entire compact part in the $\zeta$ character of $H^3$ of the open $z$ cover with a rank-95 variation from $R^6=M_6+aL_3^2$. All 186 original symbols inject into the cokernel of $\delta=\nabla_a-\xi'/\xi$ on that variation. A twisted horizontal boundary class with connecting image meeting this 186-dimensional space nontrivially would suffice by [equation (6)](cyclic-prym-boundary.md#sufficiency-of-a-nonzero-intersection). This is necessary for a solution on the plane. No such class is known.

On that plane the $a$ component of any primitive for any nonzero first-layer combination must itself have poles carrying the variation. A single orbit of polar surfaces on a smooth projective model must have total geometric genus at least 67, with prescribed monodromy around $0,-1/4,\infty$. A compact class or $H_a=0$ cannot work. These generic restrictions do not establish nonexistence at the protected member.

**[All four remaining $CD$ cases](cyclic-surface-products.md)** in the [component stabilizer test](cyclic-surface-stabilizer.md) are excluded by multiplying pairs of branch sections, controlling the allowed characters by degree and using the pointwise period differences. All 40 single-type choices fail under the nodal double-cover, irreducible contributing nonarrangement part and quadratic arc hypotheses. This does not cover unrestricted cycles.

### Calculation since pursued

Try to construct a class passing the boundary test. Determine whether the parabolic cohomology of the twisted rank-95 system on the $a$-line is **exactly** the 186-dimensional image, and whether a nonzero connecting class from weight four would therefore suffice. Look for a moving surface with the $\xi$ twist and test its connecting class. In the fixed coordinates an alternative is to write $z_{\rm alt}=D/y$, so $z_{\rm alt}^6=D/((p-b)(p-m)^2)$. The change $t=(p-m)/(p-b)$ puts the right side into the form of a cubic divided by $t^2$ with fixed value $-4$ at $t=1$. Investigate the associated marked curve and correspondences that avoid the zero total trace.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in two_parameter_simplicity prym_plane prym_boundary surface_quadratic surface_asymmetric surface_orbits surface_stabilizer surface_products; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use NumPy, SymPy and PyYAML. The auxiliary Hodge layers are $8,64,23$. End rank 592 out of 593 holds modulo 101 and 109. The sole remaining middle coordinate has second-order obstruction coefficients $4,4,1$ after scaling. The leading multiplication has rank 33. The product calculation checks both active mode sets, the exact norm over 64 radical signs and the degree contradictions. The geometric arguments are proofs for review. No protected certificate or Lean solution has been obtained.

## Previous finite trace checkpoint

**[Finite traces in both directions](cyclic-prym-traces.md).** The [rank-one equation](cyclic-prym.md) now has a direct function-field proof using degree-nine and degree-seven algebras. Their traces compose to six on all three holomorphic Prym differentials. Equation (6) gives the derivative corrections. Taking $H_p=-6N$ removes the explicit graph poles from the right side, leaving exactly three times the original weighted $n$ derivative.

**[Where new poles are needed](cyclic-prym-support.md).** At the fixed member the 41 first-layer right sides remain independent modulo twisted divergences with poles on $f=0$, $\ell=0$, any affine hyperplanes of the base, the cusp level $n=1/27$ and the specified regular $n$ levels. There is no multiplicity bound. The argument keeps three separate characters at crossings and uses a smooth compactification of the cusp level on the original sextic. It does not cover general rational supports.

**[The arithmetic plane](cyclic-prym-plane.md)** now admits a rank-one test for every first-layer label. In $P=M+aL^2=A s^3+B s^2+C s+E$ put $\Delta=\operatorname{disc}_s P$. For $f=a^2(a+1/4)\Delta^5$, a generic twisted divergence equal to $(9AE-BC)/(a+1/4)$ would suffice. This uses $T^3w^3$ generically and the [simplicity argument](cyclic-two-parameter-simplicity.md). A [second family](cyclic-prym-graphs.md) keeps $L(0)=0$ with three velocities and five short formulas. Neither changes the protected source.

### Calculation since pursued

Find a moving pole carrying the correct character. On the plane, separate $a$ by writing $Y=\xi z^5$, $\xi^6=a^2(a+1/4)$ and $z^6=\Delta$. Determine which boundary classes of a rational three-form on the varying $z$-threefold can survive with the $\xi$ twist. Test whether the $a$ component of a primitive can vanish or have only a class coming from a smooth compactification. Seek a constructive surface with the required motion if it cannot. Another possible route in the fixed coordinates is $z=D/y$, giving a cubic in $p$ via $D=z^6(p-b)(p-m)^2$. A split component needs a nonzero trace, since summing a whole fiber can lose the character. The [remaining $CD$ cases](cyclic-surface-stabilizer.md) are independent.

### Verification

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in toric_curves prym prym_counts two_parameter_simplicity prym_traces prym_plane prym_graphs prym_support; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use NumPy, SymPy and PyYAML. The six finite algebra traces agree at 397 and 283. The plane check covers 41 densities and twelve cubic variation identities. In the three-parameter check the middle sizes are $119,65,24,4,1,0$ and the end rank is 1066 at 101 and 109. The support replay reaches zero in array degree seven, checks 38 infinity faces and verifies four squarefree norms of degrees 114 and 120. These are exact checks. The mathematical arguments are for review. There is no protected primitive or Lean solution here.

## Previous Prym checkpoint

**[A rank-one equation in four variables](cyclic-prym.md).** On the chart $v=1$ put $r=u/w^2,\ c=x/w^3,\ d=y/w^3$. The order-six quotient has a genus-four fibration over $(r,c,d)$ with deck-invariant base. Two elliptic constructions on one auxiliary surface give an algebraic correspondence between the Prym and the primitive part of a sixth-root curve. Pullback and trace in both directions reduce the unchanged certificate question to **equation (1)** of the note. Its only unknowns are four ordinary rational functions of $r,c,d,p$. This is an equivalence for review, not yet a primitive.

### Calculation since pursued

Work on [equation (1)](cyclic-prym.md). Try to exploit the cusp $27D=4(1-3p)^3-(2-9p+27n)^2$ and the two branch graphs $p=m,b$. First check whether support on the obvious components can suffice, keeping track of the character under a log resolution. For a constructive route, look for new supports by finding moving curves on the cyclic cover $y^6=(p-b)(m-p)^2D^5$ or an additional transfer using the cusp. A correspondence must see the protected class and enough independent motions. Another opportunity is to adapt [the one-relation criterion](cyclic-two-parameter-simplicity.md) to this new presentation. Under the change of fiber coordinates an extra deformation may change the constant and linear coefficients of $M$ or add a constant term to $L$ in (2). Track all density factors. The [four remaining $CD$ tests](cyclic-surface-stabilizer.md) are independent.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_toric_curves.py
python3 -B research/cyclic-triple-residual/cyclic_prym.py
python3 -B research/cyclic-triple-residual/cyclic_prym_counts.py
~~~

There are 16 toric projections in the search through genus six and exactly two with deck over the base. The symbolic checks include the record, the two elliptic maps, the cubic moments and the final derivative. The independent finite-field character sums agree including the constant twist at 38,303 smooth triples up to sign. The correspondence argument is a proof for review. The finite-field comparison is evidence. No Lean solution has been obtained.

## Previous crepant checkpoint

**[All-degree section count on the crepant order-three quotient](cyclic-crepant-sections.md).** Blow up the transverse $A_2$ quotient at $u=w=0$. For two moving eigenform systems without fixed divisors on this resolution, assume both equations actually move on the smooth complete-intersection surface. The number of motions from varying the equations is at most the number of holomorphic two-forms in the protected character and its conjugate, counted without duplication. This holds with parity and with parity plus deck, allowing both exceptional valuations. It excludes a positive transverse surplus in these systems. Excess loci and other correspondences remain open.

### Calculation since pursued

Seek a different route to the [protected instance](../../data/cyclic-triple-residual/instance.rec). One possibility is projection of the quotient to a three-dimensional base with general fiber a curve. Classify low-genus toric projections, then test the associated moving surface families **over curves in that base** or a transfer by divisors on the generic curve. For the projection to $[v:T:x:y]$ the order-three quotient curve is of genus four, with canonical model on $UWZ=R^3$ in projective three-space. Check that any proposed trace can actually vary with the surface before investing in lifts. Also look for new positive approaches to the [one-relation criterion](cyclic-two-parameter-simplicity.md). The [four remaining $CD$ tests](cyclic-surface-stabilizer.md) are still an independent option.

### Verification

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_crepant_sections.py
~~~

The [integer replay](cyclic_crepant_sections.py) checks 792 polynomial estimates and two tails for each group. Only $(1,1)$ needs the sharper count, giving maximum 0 or $-1$. The geometric argument is written for review. No Lean solution is claimed.

## Previous coordinate checkpoint

**[Local branches along the coordinate line of splits](cyclic-axis-splits.md).** At $v=pT,\ y=0$ for general $p$ on the protected member the diagonal rank-four decomposition has six tangent directions including $p$. Even allowing arbitrary changes of the three-space and cubic generators, there are just three reduced local branches. They have $y=0$ and $v=pT+\lambda z$ for $z=u,w,x$ respectively. Their transverse multiplicities $4,4,3$ already attain the upper bound eleven from the Hilbert function. At each other normalized graded split along this line the local family just uses $z=x$. All have zero trace on the smooth fixed section $y=0$. The result concerns the specified incidence near general points of the line. Exceptional ratios and the rank-three limit remain separate.

### Calculation since completed

Return to a positive construction. Test Hodge loci on the crepant resolution of the quotient by the order-three symmetry acting oppositely on $u,w$. The [complete-intersection count](cyclic-pencil-characters.md#two-equivariant-surface-cuts-in-all-degrees) on the original smooth fourfold does not cover proper transforms with assigned multiplicities along $u=w=0$. For two moving sections count actual motions against invariant holomorphic two-forms after both exceptional valuations $(1,2),(2,1)$ on powers of $u,w$ (in thirds), with the parity sign and possible deck action. Check base loci and cohomology before drawing geometric conclusions. A surplus of two would justify testing a moving divisor class by the normal pairing. If the count stalls, move to another positive construction. The four $CD$ cases on the [stabilizer quotient](cyclic-surface-stabilizer.md) remain a separate option.

### Verification

~~~sh
g++ -O3 -std=c++17 research/cyclic-triple-residual/cyclic_axis_splits.cpp -o /tmp/cyclic-axis-splits
/tmp/cyclic-axis-splits
~~~

The [order-eleven replay](cyclic_axis_splits.cpp) gives $1,5,9,13,17,18,17,18,16,14,12,11$ at $p=1$ modulo 1009. The comparison in characteristic zero uses **cumulative** lengths. The geometry and local algebra are proofs for review. There is still no Lean proof of the protected instance.

## Previous split checkpoint

**[The split three-spaces and six dominant determinants](cyclic-split-restrictions.md).** The determinant example with $u,a,b$ in the [last checkpoint](cyclic-pfaffian-dominance.md) and five variants all dominate the 92-coefficient family. For each, a two-by-two minor is a product of fixed smooth hyperplane sections along the families in question. The entire cycle of every proper row or column deletion has zero trace, even for special presentations on the protected member and on the geometric generic [arithmetic plane](cyclic-two-parameter-simplicity.md).

**An exact branch calculation.** For $pd\ne0$, the projective three-spaces $v=pT,\ y=dx$ on which $F$ splits as two products of cubics (one pair of order-six grade 0 and one of grade 3) number **57 on the protected member and 66 generically on the arithmetic plane**. These are honest split presentations. Locally each rank-four symmetric presentation is an isolated point of length two, even allowing nonsymmetric changes of the three-space and the cubic generators. Its tangent is obstructed.

### Calculation since completed at general ratios

The non-coordinate split count leaves coordinate degenerations. On $y=0,\ v=pT$ with the second arithmetic parameter zero there is a whole line of split restrictions. The corresponding fixed-hyperplane family has zero trace. Check whether deformations **leaving** the hyperplane give two motions, using the eight-column test in the [new replay](cyclic_split_restrictions.py) and allowing a different choice of factors or a singular center. The coefficient $b$ of the second velocity need not be retained if a different simple parameter family through the exact member is proved. If this route stalls, seek a different moving correspondence or a direct relation, including on the [pair cover](cyclic-quartic-two-parameter.md). The four $CD$ tests on the [stabilizer quotient](cyclic-surface-stabilizer.md) are still available as an independent option.

### Verification

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_split_restrictions.py
~~~

The ranks at 53 are 220, 74, 81, 75 in both tests. The univariate degrees are 22 and 19, with irreducibility witnesses at 223 and 137. All six determinant differentials have rank 92. The script checks the record and both velocities. The geometric arguments are proofs for review. No new Lean verification is claimed.

## Previous Pfaffian checkpoint

**[Graded Pfaffians plus one product](cyclic-pfaffian-dominance.md).** On the [92-coefficient family](cyclic-complete-intersection.md#tests-on-bases-that-contain-the-exact-target), no order-six row-graded skew matrix of size at least six with positive-degree entries, plus one complementary product, dominates. This allows unequal entry degrees and sparse matrices. For presentations meeting the coordinate smoothness tests, the generic tangent dimension modulo explicit rational motions is at most one in 1,191 cases, and the other four have a fixed linear factor. The analogous four-product check gives zero remaining directions in all 89 cases passing the tests without a fixed linear factor. These give zero two-form trace for the whole cycle of the customary proper cuts at **general presentations of each type**. This leaves special loci, component selection after finite covers, other equivariance and other constructions open. The protected sextic passes every coordinate smoothness test.

### Calculation since completed

Test the different construction $\det M+Q_0S_0+Q_3S_3$ with cubic products of grades $0,3$ for the same order-six character. In the notation of the Pfaffian note, use
$$
 M=\begin{pmatrix}0&u&H\\a&C&G\\b&D&J\end{pmatrix}
$$
where $a,b$ are linear of grades $0,3$, $H$ quadratic of grade 0, $C,D$ cubic of grades $3,0$, $G,J$ quartic of grades $1,4$. Also exchange $u$ with $w$ and adjust grades. An exploratory finite-field test indicated dominance and two directions beyond generator changes. The first two rows split the minor locus into $(u,H)$ and $(a,uG-HC)$. Test whether $[a],[b]$ are fixed in a general fiber by counting split restrictions on $a=b=0$. Check smoothness of the hyperplane sections. If these examples stall, prioritize a new positive construction on a smaller family containing the protected member. The [order-216 surface quotient](cyclic-surface-stabilizer.md) remains a separate option, with its last four $CD$ cases recorded below.

### Verification

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_pfaffian_dominance.py
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_pfaffian_dominance.py --audit
~~~

The [replay](cyclic_pfaffian_dominance.py) should print 2,380 four-product multisets, 155 passing and 89 without a fixed linear factor. The four size rows after the pure-power test are 3546, 1870, 276 and 46. The second prime and different coefficient choices give the same counts. Modular ranks give lower bounds on independent vectors. All geometric arguments here are written proofs awaiting review, with no Lean verification of the target.

## Previous surface checkpoint

**[Order-six quotients and ranks on actual node orbits](cyclic-surface-orbits.md).** The four opposite-vertex and eight inactive-edge cases left by the [previous table](cyclic-surface-inertia.md#the-40-single-type-choices) are excluded for an irreducible branch. This works for every leading change $\tau^2(sS+bB)$ with $s\ne0$ under the [quadratic period](cyclic-surface-quadratic.md#1-the-surface-and-the-eighth-cut) and [nodal double cover](cyclic-surface-asymmetric.md#1-where-a-branch-derivative-is-required) assumptions on the assigned degree-540,432 Fermat cylinder. Use a general double fiber on any of the four projections or empty double locus. The branch after blowdown is $\Delta\sim2L_0$ on $W$. The 40 tests each allow an invariant numerical summand plus arbitrary coefficients at one type. These are individual exclusions. The 280-dimensional span is still open.

**Mechanism.** Write $Z$ for the contributing nonarrangement part and suppose it is irreducible. Put $t=\Delta\cdot Z$ and $d=F\cdot Z$. If $g_J$ preserves the numerical class of $\Delta$ then $B_J\cdot Z\le\max(t,2d-t)$. A larger intersection forces $Z$ to be invariant as a curve, with more fixed points than twice the degree of the branch sections. Their ratios descend, leaving at most two evaluation directions on a six-node orbit against three required by the arithmetic characters. The pole twist itself need not descend. This excludes 32 choices for just $Z$ irreducible, and the other eight if $t>0$.

**[The order-216 component stabilizer](cyclic-surface-stabilizer.md).** In the same nodal setup, $Z$ irreducible now excludes all four $AB$ choices even for $t\le0$, bringing the count to **36 of 40**. The quotient is a rational surface blown up at a six-by-six grid. Adjunction and Langer's logarithmic inequality bound the rank of evaluations of the complete series on each orbit of the inactive inertia by three. At $02$ the $AB$ orbit requires four. At $04$ the $CD$ test loses a column on the protected line and can also have a contribution from a vertex curve.

### Remaining calculation

For $CD$ with $Z$ irreducible but other components allowed and $t\le0$, keep all four pencils. On the protected line $b=0$ the complete series has generic $g_{CD}$ orbit rank two or three. Rank one fails at $04$. If the rank is two, all 36 curves over $D$ must contribute and $B_D\cdot Z=216$. This last condition holds at rank three as well if $b\ne0$. Try the determinant with the zeros at the other six cuts where $g_{CD}$ has trivial arithmetic characters. On the [stabilizer quotient](cyclic-surface-stabilizer.md#2-a-rational-quotient-with-36-grid-points) each such cut is one orbit of size 216. Distinguish mixed nodes from self-nodes on $Z$. A second approach is to use the compatibility of the mixed one-forms before passing to the normalization. Beyond these tests prioritize finding a moving relation, including on other parameter surfaces.

### Verification

Run from the repository root

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B research/cyclic-triple-residual/cyclic_surface_orbits.py
python3 -B research/cyclic-triple-residual/cyclic_surface_stabilizer.py
~~~

The [orbit replay](cyclic_surface_orbits.py) prints 108 exceptional curves, 288 active and at most 72 optional node images per quotient, ten character triples and counts 40 and 32. The [stabilizer replay](cyclic_surface_stabilizer.py) gives defect 12, colors 2514 and 2415 and the negative bound $-125712-9r-129n$. The previous 21 replays and separate inertia audit below also passed. The geometric arguments are written for review. No Lean solution is claimed.

## Previous inertia checkpoint

The original starting point was [9612eb49](https://github.com/hodgepodgeconjecture/sextics/commit/9612eb4996dc161a5648bba1a1e54a532fe1e8cf). Its twelve cases for irreducible branch have since been closed by the orbit argument above.

**Target and notation.** The [arithmetic plane](cyclic-two-parameter-simplicity.md) uses $F_0+sS+tB$ with protected point $(5/7,0)$. The [Taylor calculation](cyclic-surface-tensor.md) writes the same line as $F_0-tS$, so its parameter is $-5/7$ there. The protected source $X_0^3Y_0^3$ has label $300300$, one of 41 first-layer labels in the protected character. The [period matrix](cyclic-surface-quadratic.md#5-the-arithmetic-matrix) uses all 67 holomorphic inputs, including the conjugate sector, and has rank 23 on the protected line. In the surface calculations $F$ denotes the pole fiber. The degree below is $d=F\cdot\Delta$.

### Results in force

**[A nodal double cover at a reducible fiber](cyclic-surface-inertia.md).** Keep the [quadratic period hypotheses](cyclic-surface-quadratic.md) for the degree-540,432 Fermat assignment and the [nodal branch setup](cyclic-surface-asymmetric.md). Use a smooth general double fiber on one of the four projections or empty double locus, any neighbor and leading change $\tau^2(sS+bB)$ with $s\ne0$. When the two types at an active corner sum to the pole pencil, the 45-dimensional space of invariant classes plus **unrestricted zero-group-sum coefficients on both types** is excluded. This extends to the 70-dimensional span allowing any coefficients there if the node set over at least one of the two optional corners is invariant under both indicated generators. Use one row at a time. The proof uses numerical invariance under just the two inertias. For a contributing component through the chosen corner, one inertia fixes the curve and the other forces contact of order at least six with its translates. Two Hodge index comparisons finish the test even when only 144 points are forced.

**[Other pole pencils](cyclic-surface-inertia.md#6-when-the-pole-pencil-is-different).** On the protected $S$ line, of the 40 choices of one type and one pole pencil, 22 are excluded with zero group sums when just the contributing nonarrangement part $Z$ is irreducible. With [irreducible branch](cyclic-surface-inertia.md#7-irreducible-branch-on-the-protected-line), 28 are excluded even for arbitrary coefficients at the type. These are separate counts under different hypotheses. The proof gives eight 96-dimensional and eight 64-dimensional fixed subspaces tested against the indicated pencils, with room for bounded coefficient changes. These lists overlap. The general 280-dimensional arrangement span remains open.

### Verification and restart checks

All 21 programs below passed at the mathematical checkpoint. A second run gave identical output for each. The [inertia replay](cyclic_surface_inertia.py) should report 22 exclusions with irreducible $Z$ and zero group sums, then 28 exclusions and 12 degree bounds with irreducible $\Delta$. For a quick local check run that program and the supplemental audit below. For the full sequence run this block from the repository root with assertions enabled. The recorded environment used Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0, PyYAML 6.0.3 and GCC 14.2 with C++17.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in two_parameter_simplicity surface_periods veronese surface_conics surface_grids \
         surface_polygons polygon_nodes polygon_sieve surface_crossings surface_stars \
         surface_double_stars surface_single surface_tensor surface_boundary \
         surface_quotients surface_regular surface_quadratic surface_nodes surface_profiles \
         surface_asymmetric surface_inertia; do
    python3 "$d/cyclic_$t.py" || exit 1
done
~~~

An additional [matrix audit](cyclic_surface_inertia_audit.py) constructs all 360 curves directly by deck cosets. Integer traces check rank 280, the 20-dimensional spaces with all group sums zero, and the fixed dimensions 70, 96 and 64. It also compiles and runs a [second enumeration](cyclic_surface_inertia_audit.cpp) over every integer value of $u$ in [the two Hodge index comparisons](cyclic-surface-inertia.md#5-the-two-hodge-index-comparisons). The command uses a temporary build directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 research/cyclic-triple-residual/cyclic_surface_inertia_audit.py
~~~

Compare the five parameters in the [Hodge table](cyclic-surface-inertia.md#5-the-two-hodge-index-comparisons), since the programs print the cases in different orders. Both report the same minima with different scale factors.

| $(n_0,a,b,v,w)$ | Main replay, times 250 | Second enumeration, times 750 |
|---|---:|---:|
| $(129,24,24,216,432)$ | 887,400 | 2,662,200 |
| $(201,48,48,432,432)$ | 1,036,224 | 3,108,672 |
| $(129,48,144,432,216)$ | 344,808 | 1,034,424 |

These checks verify the finite calculations. The geometric arguments await mathematical review and have not been formalized in Lean.

**Other open directions.** For a reducible branch, try to extend [inequality (13)](cyclic-surface-inertia.md#a-single-contributing-curve-allowing-other-components) when different components have large intersection with different boundary types. Other ramification, higher arithmetic orders and covers of the [regular surface](cyclic-surface-regular.md) outside its projection lifting criteria remain open. Keep the fixed denominator search parked.

## Earlier checkpoints on the arithmetic plane and fixed member

**[Nodal double covers without numerical invariance](cyclic-surface-asymmetric.md).** Use the [quadratic period hypotheses](cyclic-surface-quadratic.md) on the degree-540,432 Fermat cylinder, with one smooth general double fiber on any of the four projections or empty double locus, and arbitrary neighbor. The smooth double cover meets each exceptional curve in two transverse branch points or has no branch points on it. Write $\Delta\sim2L_0$ for the branch after blowdown to the [six-line surface](cyclic-surface-nodes.md). For leading change $\tau^2(sS+bB)$ with $s\ne0$, all eight active sets require nodes. At least **1,620 of 1,728** nodes must have a nonzero branch derivative outside the arrangement. Let $Z$ sum the contributing nonarrangement components. On the protected $S$ line the six selected cuts have rank 20 and evaluations on $Z$ must supply at least 21 dimensions in the rank-23 space. If $Z$ is irreducible, $(F-L_0)\cdot Z\ge40$ and a [zero count](cyclic-surface-asymmetric.md#a-zero-count-on-the-protected-line) further bounds that degree below by the number of selected nodes with just one branch on $Z$.

**[What is excluded](cyclic-surface-asymmetric.md#6-consequences-for-asymmetric-classes).** Average the numerical class under the deck group and set $V(\Delta)=\bar\Delta^2-\Delta^2$. Necessarily $V(\Delta)\ge5412$. The residual squared norm after retaining the five corner difference spaces of any perfect matching must be at least 4,042. For irreducible $Z$ on the protected line these bounds rise to 6,942 and 5,476. This excludes any $L_0$ in one of the six 30-dimensional matching spaces plus **any subset of the 360 individual arrangement curves**, even with trivial stabilizer. More generally the additional coefficients can have range at most one within each type. The lower bounds use the actual intersection $\Delta\cdot Z\le2F\cdot Z$. A separate [proportional bound](cyclic-surface-asymmetric.md#3-a-proportional-obstruction) uses Langer's inequality. General asymmetric classes remain open.

**[The second-order period on a branched exceptional curve](cyclic-surface-quadratic.md).** Return to the degree-540,432 Fermat cylinder with a positive-genus double fiber. Write the leading fourfold change as $\tau^2(sS+bB)$. For a double cover meeting a $45$ exceptional curve in two simple branch points, its rational preimage has square $-2$. The quadratic period is $-\pi i\gamma(B_0-B'_0)$, with $\gamma$ the obstruction to deforming the curve and the two coefficients the branch derivatives of the mixed part of the cylinder. The $030003$ and $010113$ tests give the same nonzero multiplier times $s$ and $b$ at each such center. A cancellation using both variations works on all 67 holomorphic columns.

**[Joint ranks on any generically finite parameter cover](cyclic-surface-quadratic.md#5-the-arithmetic-matrix).** Eight sets of 216 exceptional curves give 36 character rows with joint ranks $23,24,33,34$ for $S,B,S+B$ and all other mixed directions. On the protected line the rank is 23. For the total correspondence setup and a double locus $D$ missing those curves one needs at least that rank in $H^0(N,\Omega^1_{N/W}(D))$, with $W$ the surface before blowing up the centers. For smooth cyclic covers there are [branch section bounds](cyclic-surface-quadratic.md#6-turning-the-rank-into-a-branch-test) and, for double covers branched at nodes, a [difference test on the normalization](cyclic-surface-quadratic.md#7-differences-on-the-normalization-in-the-two-point-case).

**[Numerical exclusions for the six-line model](cyclic-surface-nodes.md).** Assume a smooth general double fiber on any one of the four projections or empty double locus, with arbitrary neighbor. For smooth double covers transverse to the exceptional curves with zero or two branch points on each, invariance of the numerical branch class after blowdown suffices to exclude the quadratic arc. [Section 5](cyclic-surface-nodes.md#5-higher-multiplicities) gives ranges with varying multiplicities for any cyclic degree. [Section 6](cyclic-surface-nodes.md#6-all-3456-small-multiplicity-profiles-on-the-ten-orbits) excludes **all 3,456 profiles** left by persistence for any smooth cyclic root cover with transverse branch, invariant numerical class on the blown up surface and root multiplicities at most two. These profiles are constant within each of ten orbits. The branch divisor itself need not be invariant. A six-point period rank and a conic handle the last cases in degree two. These are obstructions for this assignment at arithmetic order two.

**[A cubic test rules out tensors of curve cohomology](cyclic-surface-tensor.md).** On each of $F_0-tS$ and $F_0-t(S+B)$, and all but finitely many lines through Fermat, all but countably many smooth points have no nonzero rational Hodge map from the protected pair twisted to weight two to any tensor subquotient of weight-one structures of curve type. The cubic grading block has rank 26 and the conjugate Taylor columns through order seven have rank 186, checked at 101 and 109. Hence every protected cylinder is orthogonal to all products of one-forms along a good line, including under ramified base change. This pointwise result allows exceptional fibers and does not decide whether $t=-5/7$ on the first line is exceptional.

**[The positive-genus boundary test](cyclic-surface-boundary.md)** excludes the original degree-540,432 surface with one smooth general fiber as double curve on any of its four projections, for any nonconstant arithmetic arc and any neighbor. Seven sets of exceptional curves detect both directions. On an arbitrary generically finite cover the exclusion holds in first order. Over a good line the matching one-form classes must be orthogonal to the whole 20-dimensional subspace from the opposite curve. With cycle agreement on a very general fiber the neighbor must see 51 independent inputs for $Y_4$ or 19 for $Y_5$. Also, arbitrary ordered line configurations with rational boundary kill the source. Of 996,336 diagonal subgroups of the original surface only ten pass the initial dimension test for a single quotient, and all ten fail the matching test.

**[A connected projector on a surface with no one-forms](cyclic-surface-regular.md).** Four Fermat surfaces and three resolved opposite-scaling quotients carry a new degree-483,516 family on one smooth irreducible parameter surface $M$ with $H^1(M)=0$. It has two motions at Fermat and realizes the full primitive projector times $-1296^2\deg(M/Q_0)$. All 186 Fourier transforms, 73 quotient checks and 21 mixed intersection coefficients replay. The source is on $Q_0$, and the two derivative hits $313410,430401$ are on different Fermat factors. A [vanishing and projection lifting argument](cyclic-surface-regular.md#5-a-vanishing-on-the-resolved-quotient) still excludes any smooth deformation of this cylinder over a nonconstant arithmetic arc, allowing arbitrary base ramification. The [cover extension](cyclic-surface-regular.md#8-changing-the-parameter-surface-by-a-cover) includes first order for any smooth generically finite parameter cover, and all orders under the indicated cohomology surjectivity.

**[Cover tests for the regular surface](cyclic-surface-regular.md#9-one-order-less-is-enough).** For arithmetic order $n$ it suffices to lift the projection through order $n-1$. The obstruction in the remaining order pairs to zero by trace. The [double cover argument](cyclic-surface-regular.md#10-double-covers-from-the-source-factor) covers branch from a single ruling. Cyclic covers with the specified exterior twists also fail. For [both rulings together](cyclic-surface-regular.md#11-cyclic-covers-involving-both-rulings), every smooth cyclic cover with root bundle $g^*(kF_1+lF_2)$, $k,l>0$, is excluded at all base orders. Here one uses nonvanishing of the actual $300300$ form along the exceptional chains to force lifting in the lower orders. General ramified covers remain open.

**[One connected cycle on one irreducible parameter surface realizes the full Fermat projector](cyclic-surface-single.md).** Over the complex numbers, a cover of the four-coordinate Fermat surface with two sixth roots carries an effective family of degree 540,432 with positive line multiplicities and two actual independent motions. All 372 protected inputs including conjugates have distinct output characters. On primitive cohomology the projected adjoint product is $-60{,}466{,}176$ times the projector onto $V\oplus\bar V$, including every off-diagonal equation. The replay constructs the 186 matched pairs and checks all 45 integer Fourier transforms. This is a cycle construction at Fermat.

**[The same correspondence cannot deform with a smooth parameter surface](cyclic-surface-single.md#6-the-two-directions-of-the-arithmetic-plane).** For the actual source $300300$, the $313410$ and $430401$ rows of the $S,B$ derivative give the identity. They are orthogonal to a persistent product of two curve cohomologies containing the source image. This excludes every nonconstant arc, even with ramification and generically finite parameter covers. The [semistable extension](cyclic-surface-single.md#7-isolating-one-component-of-a-semistable-degeneration) excludes this component even among other arbitrary components if all double curves on it kill its holomorphic one-forms, including rational boundaries. It uses a flat orthogonal projector constructed from the two curve maps.

**[Double stars fail the arithmetic-plane test](cyclic-surface-double-stars.md).** Only the 195 alternating split lists among 49,020 four-line paths pass the single-active-line screen. A connected 16-line double star violates the earlier seven-label inequality while killing both even sectors. The replacement thirteen-label inequality uses 67 first-layer and 120 middle restrictions, retaining relative phases. The replay checks 195 central and 4,860 outer matrices. A separate nine-label inequality excludes families of full crossing quadrics sharing a line. Each result permits diagonal grids on other components. Mixtures of the two larger classes are untested.

**[Connected twelve-line polygons realize the full scalar identity at Fermat](cyclic-surface-polygons.md#2-positive-integer-solution-of-the-fermat-equations).** A list of 110 patterns and the $x,y$ exchanges has positive integral multiplicities with equal normalized totals on all $41+119+26$ protected labels. The collection kills $W\oplus\bar W$. A separate phase check tests all 748 labels in these four sectors, retaining cross terms within each polygon.

**[Reduced diagonal polygons alone cannot give a successful degeneration](cyclic-surface-polygons.md#3-cutting-at-the-four-coordinate-endpoints).** This is over the two-parameter arithmetic plane in characteristic zero, with arbitrary base ramification. Separating the nodes on the four-coordinate side gives a conic equation at each opposite node. Of 215 nontrivial shifts, 211 have no early correction and four single sign flips share a quartic value across the two branches. The resulting endpoint constraints and the 67 even tests exclude the label $010140$ in degrees 6, 10 and 12. In degree 8 the inequality $d_{223122}\ge d_{203322}+d_{403344}$ contradicts equal positive totals. The earlier grid result and inactivity cover the other lengths. The assertion uses actual reduced nodal Hilbert limits.

**[Many partitions meeting one central line also fail](cyclic-surface-stars.md).** For arbitrary multiplicities of neighboring joins meeting the central join on the coordinate torus, a seven-label inequality follows from 25 central and 585 paired rational matrix checks. It also holds for diagonal grids on other parameter components. The [two-partition proof](cyclic-surface-crossings.md) treats all 195 crossing pairs on their quadrics and gives a shorter inequality for that class. Neither argument handles arbitrary sums of these configurations on a common parameter component.

**[Four-line grids hit all 41 labels individually but violate the scalar identity](cyclic-surface-grids.md).** Of 8,605 shift patterns on the Fermat member, 478 kill the 67 even labels while seeing a protected label. Together they hit all 41 plus all 26 conjugates. For arbitrary endpoint maps on a grid, the normalized squared traces satisfy $3(d_{010113}-d_{010023})\ge d_{010140}$. This is incompatible with equal positive totals on these three labels. A successful degeneration must have a contributor outside this class, even with ramification. All diagonal grids also fail the ordinary $B$ direction. Run `python research/cyclic-triple-residual/cyclic_surface_grids.py` for each original label's witnesses after the checks below.

**[Conic families over the arithmetic plane give zero on all 41 labels](cyclic-surface-conics.md).** At Fermat the 67 vanishing tests force the protected label $v x^3 y^2$ to die on every parameter component for smooth conics, pairs of intersecting lines, and double lines. The injectivity test then rules out a generic nonzero trace, including after ramified base changes. This does not classify conics confined to the fixed target. Of 720 general Veronese assignments, none gives a protected trace in isolation while passing the vanishing tests. Run `python research/cyclic-triple-residual/cyclic_surface_conics.py` after the arithmetic checks below.

**[A single successful family on the arithmetic plane must carry 67 independent two-forms](cyclic-surface-test.md).** The 41 protected and 26 conjugate first-layer labels inject jointly. On the surface carrying the cycles this requires $p_g\ge67$ and $h^{1,1}\ge239$. On the other hand, all 67 first-layer forms in the sectors of the holomorphic four-form and its conjugate must vanish. The 190 derivatives through order 18 have rank 188 at Fermat, checked modulo 101 and 109. For degenerations to any smooth member, including Fermat and the exact target, vanishing holds on each resolved parameter component and injection holds across their sum, with curve components counted with multiplicity. The argument uses simplicity after finite extension and the cylinder adjoint. This is a written proof for review. Run `python research/cyclic-triple-residual/cyclic_two_parameter_simplicity.py` and `python research/cyclic-triple-residual/cyclic_surface_periods.py` with assertions enabled and a C++17 compiler.

**The last two earlier patterns are excluded.** For the [triple-root plane](cyclic-elliptic-triple.md), smooth elliptic reduction at five, birational reduced projection, degree-four common divisor $D$ of the reduced $u,q$ and $v$ a unit on $D$, the combined bound is **at most one motion in characteristic zero**. Arbitrary coefficient ramification is allowed. The reduced equation forces $D\le3K_0+K_\infty$ for the residual degree-two pencil. The cases are as follows.

| Part of $D$ over infinity | Part over zero | Bound and argument |
|---|---|---|
| Full fiber | Any allowed | [No lift](cyclic-elliptic-triple-infinity.md) |
| One unramified mark | Any allowed | [No lift](cyclic-elliptic-triple-single.md) |
| One branched mark | $2P+P'$ over unramified zero | [At most one motion](cyclic-elliptic-triple-mixed-marks.md) |
| One branched mark | $3P$ over unramified zero | [No lift](cyclic-elliptic-triple-branched.md) |
| One branched mark | $3P$ over branched zero | [At most one motion at the ordinary scale](cyclic-elliptic-triple-both.md), [no earlier split](cyclic-elliptic-triple-clusters.md) or [earlier triple](cyclic-elliptic-triple-deep.md) |
| None | Unramified zero | [Two doubles](cyclic-elliptic-triple-projection.md) give at most one motion, [triple and simple](cyclic-elliptic-triple-split.md) admit no lift |
| None | Branched zero | [Only one value](cyclic-elliptic-triple-values.md) can lift, with [at most one motion](cyclic-elliptic-triple-branch.md) |

**[The earlier triple pattern](cyclic-elliptic-triple-deep.md) admits no characteristic-zero lift.** The small quartic coefficient has order $p$. Five unit ideals resolve the tie at $2p$. The only later quadratic endpoint forces the correction from infinity to be scalar on reduction. Degrees four and two then force $p=1/7$, where degree three leaves the negative cube of a unit. A [separate calculation modulo $\pi^{52}$](cyclic_elliptic_triple_direct.py) with $\pi^7=5$ recomputes the eight high equations from the original sextic and verifies this coefficient for eight local inputs. The general proofs are written for review with polynomial replays.

**[The earlier double and simple pattern](cyclic-elliptic-triple-clusters.md) admits no characteristic-zero lift.** This handles both possibilities for the value of $T$ at the simple root. The two disks use one common quotient by all three zeros of $q$. A separate derivative test at the simple root covers a double zero of $T$ at the other root. The proof includes a later split under the stated bounds, with arbitrary coefficient ramification.

**[Earlier scales with both fibers branched](cyclic-elliptic-triple-early.md) require a repeated root.** The first cubic $Q$ and quadratic $T$ must share that root. Either $Q=Z^3,\ T=Z(Z-a)$ with $a\ne0$, or $Q$ has a double and a simple root. In the second case $T$ shares the simple root as well unless a quadratic correction occurs at $\delta>1/4$. This covers arbitrary coefficient ramification as a necessary condition.

**[Both fibers branched, with a triple point over zero](cyclic-elliptic-triple-both.md) gives at most one motion under four bounds.** This includes every unramified lift through this configuration. On a disk of weight $1/3$ a cubic congruence forces a fifth power. The next derivative determines a coefficient of the global cubic. Two specializations prove nonidentity of the remaining constraint both on and off the rank divisor. The result is conditional on the four bounds in (1) of the note. For earlier scales its Sections 1 and 2 give a necessary factorization without those bounds.

**[A double and a simple mark over zero with branched infinity](cyclic-elliptic-triple-mixed-marks.md) give at most one motion.** This treats $D=2P+P'+O$ with $K_0=P+P'$ and $K_\infty=2O$. A common scale and six unit ideals give finiteness over the reduced data. One more order of the odd equation controls the two roots of a quadratic, including the repeated-root case. This is a dimension bound for actual lifts with arbitrary coefficient ramification, with a written proof and exact checks for review.

**[A triple point over unramified zero and a simple mark over branched infinity](cyclic-elliptic-triple-branched.md) admit no characteristic-zero lift.** This settles the earlier working lead. The improved error bound $14/3$ at infinity validates the quadratic comparison. At the triple point the term from $\binom64=15$ forces weight $4/9$ and leaves two signs. One fails locally and the other is incompatible with a global section in the last linear coefficient. The result allows arbitrary coefficient ramification and does not need birationality. The proof and exact replay are for review.

**[One unramified common zero at infinity](cyclic-elliptic-triple-single.md) also precludes a lift.** This covers every distribution of the other three marks, with arbitrary splitting rates of their roots, on the triple-root plane under the assumptions below. When infinity is branched and only one common zero lies there, the same argument forces the correction $A$ to vanish at every mark on reduction and the coefficient $c$ of $q$ in $C$ to have valuation greater than three.

**Scope and replay.** These results narrow the search for a two-dimensional family in this chart. They supply no nonzero supported relation or Lean certificate. The protected record is unchanged. Use Python with NumPy and SymPy and a C++17 compiler. Keep assertions enabled in the local replays. From the repository root use

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in audit equal dual split branch values infinity single branched mixedmarks both early clusters deep direct; do
    python "$d/cyclic_elliptic_triple_$t.py" || exit 1
done
~~~

**[A full common fiber at infinity](cyclic-elliptic-triple-infinity.md) admits no characteristic-zero lift.** On the same triple-root plane take smooth elliptic reduction, a common divisor of degree four and $v$ a unit there. The two points over infinity force two scalar coefficients of the correction $C$. At zero a cubic must attain a prescribed nonzero value. A final derivative excludes the exceptional double point. The result allows ramified fibers, arbitrary coefficient ramification and nonbirational projections.

**[Every nonzero value at the ramified mark](cyclic-elliptic-triple-values.md) is now covered.** In the same smooth birational setup with common divisor $4P$ over zero, every actual lift has $v(P)=3$ on reduction when $v$ is a unit there. The uniform calculation over $\overline{\mathbb F}_5$ treats the exceptional value 2 separately. A six by six derivative of determinant $(V+2)B^4$ rules out the remaining primitive cube roots, even when the leading constants on the two sheets differ. Together with the results below this bounds the dimension by one for every common divisor of degree four supported entirely over zero on this plane, assuming smooth source reduction, birational projection and $v$ a unit on the divisor. These are written proofs and exact replays for review, with no new Lean proof.

**[The moving branch at four merged zeros](cyclic-elliptic-triple-branch.md) gives at most one motion when $v(P)=3$.** This includes the ramified specialization of the original family. Assume smooth elliptic reduction, a birational projection and common divisor $4P$ with $2P$ the fiber over zero. The result allows arbitrary coefficient ramification and motion of the branch value. The surviving scale assigns orders $1,1/2$ to $x,Y$. Two exceptional factorizations and a finite calculation with 4932 odd coordinates give a dimension bound without requiring the normalized zeros to be simple. The proof and replays are for review.

**[When the two marks merge](cyclic-elliptic-triple-dual.md), the ordinary scaling has no birational lift.** At the ramified fiber $2P$ over zero with common divisor $4P$, smooth elliptic reduction and $v$ a unit, the two evaluations become a value and a derivative. Polynomial row elimination gives 280 constant pivots. This excludes every algebraic $\lambda$ under the stated valuation bounds. Other scalings remain open.

**[Three common zeros at one point and one at the other](cyclic-elliptic-triple-split.md) give a sharp precision bound on the triple-root plane.** At an unramified fiber $P+P'$ over zero with common divisor $3P+P'$, smooth elliptic reduction and $v$ a unit there, six parameters solve the first divided equation. Three parameters lift through original modulus $5^5=3125$. No lift reaches $5^6=15625$, even with arbitrary coefficient ramification. The conflicting jets of $C$ at the two marks exclude the entire configuration, including nonbirational projections. The proof and replay are for review.

**[Two double zeros on the triple-root plane](cyclic-elliptic-triple-projection.md) give at most one motion.** This resolves the preceding priority by dimension, including singular leading data. Assume smooth elliptic reduction, a birational projection, common divisor twice the unramified fiber over zero and $v$ a unit there. Arbitrary coefficient ramification and coincident values of $v$ are allowed. The two-sheet system at distinct values is finite over the algebraic closure in the ordinary scaling. The exceptional $h=1$ and $h=2$ have no such solutions. The primitive-root scaling leaves dimension zero. At coincident values a rank-700 calculation excludes a horizontal surface. The [leading coefficient correction](cyclic-elliptic-triple.md#4-a-finite-projection-over-the-algebraic-closure) changes the gcd used in the earlier proof and preserves the bound 162. These are written proofs with exact replays for review.

**[A triple root on a different plane](cyclic-elliptic-triple.md) gives 72 new isolated smooth elliptic normal sextics.** The combined lower bound on the fixed member is now **4,698**, including the [18 with full reduced frame](cyclic-elliptic-normal.md) separately from the 4,608 below. On the new plane three parameters of reduced images lift through original modulus $5^8$, two through $5^9=1,953,125$, and one through $5^{10}$. Two explicit choices and their conjugates lift to characteristic zero, with full rank there. The reduced two-parameter family gives no characteristic-zero pairing so far. The weighted equations give a nine-variable test for two motions. Over the algebraic closure each sheet has [at most 162 possible triples](cyclic-elliptic-triple.md#4-a-finite-projection-over-the-algebraic-closure) for fixed $s,\lambda,a$. Over $\mathbb F_{25}$ exactly two normalized leading data pass the compatibility equations. Both have Jacobian rank nine, excluding two actual motions in these charts.

**[Three marks including infinity on the earlier plane](cyclic-elliptic-separate.md) give dimension zero.** This settles the previous priority, including opposite signs, repeated signs and the collinear case. Assume smooth elliptic reduction, three distinct simple common zeros with $v$ a unit, at least one mark over infinity and no marked ramification over zero. The argument allows arbitrary coefficient ramification. The finite leading-term bounds are on normalized parameters and do not count actual lifts. These results and the new plane are written proofs with exact replays for review.

**At least 4,608 isolated smooth elliptic normal sextics on the fixed member.** The [two-fiber calculation](cyclic-elliptic-sign.md) produces 384 normalized solutions at a double root over the algebraic closure at five, giving 192 distinct projected images and 3,456 characteristic-zero curves after symmetries. The requested $1,1,0$ distribution accounts for 576 of these. A [separate Newton replay](cyclic_elliptic_sign_audit.py) verifies one example against all 72 original coefficients through modulus $5^{10}$. The extra parameter at distinct roots satisfies a degree-seven resultant. For this paired plane, smooth elliptic reduction, three distinct common zeros at finite values, $v$ a unit there and the residual pencil unramified over $0,\pm1,\infty$, every actual family has dimension at most one.

**[Two reductions require ramification index divisible by eight](cyclic-elliptic-eighth.md).** A marked simple branch at infinity and a pair over either sign give two explicit examples. For each, all 32 geometric lifts in its residue neighborhood are isolated and have one coordinate increment of valuation $1/8$. The two examples give 1,152 additional curves after translation. Their special-fiber derivatives have rank 33 in 36 variables, rising to 35 after the two necessary finite conditions on $A$. The [general pole calculation](cyclic-elliptic-infinity.md) bounds the dimension by one throughout this repeated-sign chart. With the same infinity mark and two unramified marks over zero, no lift is possible. These are written proofs with exact replays, pending review. None of the isolated curves supplies the two motions needed on the fixed member.

**[Three noncollinear marks on a trigonal elliptic curve](cyclic-elliptic-trigonal.md).** Keep the paired plane, smooth source reduction at five, $v$ a unit on the three distinct common zeros and residual pencil unramified over $0,\pm1,\infty$. For one mark over each of $0,\pm1$ with $\mathcal L\ne\mathcal O(2\Delta)$ or two over zero and one over either sign, the actual dimension is at most one, allowing arbitrary ramification. A new three-parameter family over characteristic five and a second example over $\mathbb F_{25}$ lift through original modulus 3,125. At a double root at infinity the necessary next conditions permit just finitely many normalized reductions in each of these distributions. The one-over-each example fails at modulus 15,625. The proofs are written with exact checks, pending review.

**[Three marks in one fiber](cyclic-elliptic-fiber.md).** This settles the previous priority on the same plane with three distinct common zeros, smooth source and $v$ a unit there. Two four-dimensional families solve the reduced birational equation, with smooth points over $\mathbb F_{25}$. A local quadratic term excludes lifts. The conic projections also cannot open into elliptic normal embeddings, including the two exceptional cases detected over the algebraic closure. These are written arguments with computational checks.

**[Upstream methods checked on this member](cyclic-pencil-characters.md).** Upstream main through [6076d976](https://github.com/hodge-computer/sextics/commit/6076d97632ca3ddfb84c246c7964c66731ebf36b) includes the [accepted cycle-q2 solution](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/cycle-q2/solution.md) and [Klein character analysis](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/klein-coupled-character/why.md). The incidence-to-relation step is a useful precedent. On our complex fourfold the full protected sector on a general threefold retains an extreme Hodge number for every smooth eigenform pencil and every primitive monomial pencil under the indicated diagonal actions. For smooth equivariant complete-intersection surfaces of any two positive degrees with both cuts moving, the number of motions minus the count of Hodge conditions is at most zero. This concerns the transverse count. Excess loci, smaller summands and singular models remain possible.

**[Three distinct shared zeros on a plane cubic](cyclic-elliptic-three.md).** There is an explicit two-parameter surface through modulus 3,125 of the original equation on the fixed member. A first derivative mismatch excludes the next digit on a nonempty open even with ramification. With $\mathcal L=\mathcal O(2\Delta)$ and independent $s,t,d$, all 100 million normalized pairs over $\mathbb F_5$ give 70 smooth reductions. Of these, 69 have no lift even with ramification. The last may admit an individual ramified lift but an independent cubic obstruction excludes two motions. This is a written argument with computational checks, pending review.

**[Four distinct shared zeros give at most one motion](cyclic-elliptic-four.md).** This holds on the fixed member for a smooth elliptic source, the specified paired plane, birational projection and $v$ nonvanishing at the four points. The argument allows arbitrary ramification. A [single common correction](cyclic-elliptic-compatibility.md) imposes a seventh equation on the marked surface. A degree-15 leading monomial calculation and the seven rational points bound the dimension, and three further calculations treat the boundary. These are written arguments with exact checks, pending review.

**[The branch at infinity gives two moving parameters through modulus 15,625](cyclic-elliptic-branch.md).** Two explicit points pass modulus 78,125. [Neither passes modulus 390,625](cyclic-elliptic-digits.md) even with every later digit free, provided the initial divided coordinates agree modulo five. The dimension result above also handles changes of valuation strictly between zero and one.

**[The rank-three test gives six moving parameters through modulus 625](cyclic-elliptic-drop.md).** The images are birational to smooth elliptic curves on the reduction, and the ambient coefficients stay fixed. For the explicit family the next digit is impossible, including under ramification. At this plane the four-common-zero chart also fails for any other birational projection with four distinct zeros over unramified values. The proof uses all transverse corrections. The positive result is at finite precision only.

**[A free orbit of 18 smooth elliptic normal sextics](cyclic-elliptic-normal.md) exists on the exact member.** An explicit point modulo 125 with Jacobian determinant of valuation one lifts to characteristic zero. Each curve spans the full projective space, has nonzero restriction of $A$ and is reduced and isolated. The curves persist as the ambient coefficients vary. This gives no two-form on the fixed member. The dimension is at most one through any smooth elliptic normal reduction at five, and a free sign action cannot have such a reduction. For a smooth elliptic source with collapsing frame, the reduced column span has dimension at most three.

**[Degree three with a simple pole](cyclic-twisted-fibers.md) has dimension at most one on the exact sextic.** A [degeneration at infinity](cyclic-twisted-cubic.md) prevents a solution over general pairs of the cubic parameter and pole position. The fixed-data argument treats the exceptional fibers, including all 12 remaining divisors at contact six. This completes the no-pole and one-simple-pole cases of (6) for nonconstant ratios on $E_c$. These are written proofs with exact checks, pending review. They do not cover arbitrary covers of $E_c$, larger pole degree or varying $c$ along a curve.

**[A moving simple pole in degree two](cyclic-twisted-pole.md) still gives dimension at most one.** This includes exceptional values of $c$, pole positions and multiple roots of the limiting section. In addition to the fixed-data argument, dominance over $(c,R)$ would force a fourth-power identity in characteristic five. The exceptional quartic specializes to four distinct roots. The proof is written with a replay of the local and special-fiber calculations.

**[The pole-free elliptic lifts](cyclic-twisted-limits.md) have dimension at most one on the exact member.** This covers the six- and nine-coefficient cases of (6), with all square roots, arbitrary variation of $c$ and multiple zeros at infinity. In degree two the pencil involution eliminates the sextic part. In degree three the boundary would give vertical lines or a special cubic. The final contact-six calculation uses the actual coefficient $2j/c$. The result is a written argument with exact polynomial checks. It does not cover meromorphic lifts, arbitrary projected curves or varying $c$ along a curve.

**[Elliptic sections give infinitely many curves on the exact member](cyclic-twisted-sections.md).** The tangent at infinity cuts out a section of infinite order. Its multiples sweep a dense subset of $v=0$. That fixed hyperplane gives zero trace. To escape it in this chart the sixth-root cover must split at least into the three choices of a cube root. The first test with $c,v/u,T/u$ constant on each curve fails to provide two motions with trace.

**[A nodal complete intersection on the exact member](cyclic-nodal-twist.md) has a nonzero infinitesimal pairing on the protected source.** The two directions of shift two are obstructed at second order. The full embedded germ has length 42. The genus-ten normalization has three other tangent directions and is isolated by three cubic obstructions. Neither is a moving surface. A new [eight-parameter family](cyclic-nodal-twist.md#5-a-family-for-further-constructions) connects all 429 labels in the twisted order-six sector. Five velocities preserve the first derivatives on $v=0$. The remaining task is one nonzero generic relation there or on an earlier arithmetic base.

**[The last four rank-one models](cyclic-quartic-invariant.md) admit at most one motion in characteristic zero.** This closes the smooth $3K$ chart of the quadratic-field enumeration with nonzero binary $B$ and no base points. For rank-three projection into a Hermitian tangent plane it also works with arbitrary algebraic initial coefficients. The proof allows ramification and moving bundles. It does not rule out isolated curves or different constructions.

The [symmetric](cyclic-quartic-moving-divisor.md) and [skew](cyclic-quartic-skew.md) arguments now bound the dimension by one through all 24 genus-two reductions in the prime-field list. The [trigonal classification](cyclic-quartic-trigonal.md) extends the bound to arbitrary algebraic branch and $B$ coefficients for a rank-three projection into a Hermitian tangent plane. These results concern smooth reductions with initial bundle $3K$, no common zero of the four projected rows, and $B$ different on the two sheets. For nonzero $B$ the same on both sheets, the [full-rank calculation](cyclic-quartic-full.md) now excludes even an individual lift in the stated finite-field chart without requiring the reflection to preserve the marking cubic. The [finite-precision family](cyclic-quartic-radical-lift.md) has two independent motions on the **exact coefficients** modulo 25. Both conjugate examples are obstructed modulo 125. The [genus-55 family](cyclic-quartic-double.md) has an actual nonzero trace in characteristic zero on reflection I, and its [unitary orbit](cyclic-quartic-double-unitary.md) has no lift on the target. The [genus-16 multisection](cyclic-quartic-exact.md) still has just one actual motion on the protected member. The [rational equation](cyclic-quartic-pairs.md#three-rational-coordinates-for-the-primitive) remains available for checking any proposed primitive.

**[The quartic pair transfer](cyclic-quartic-pairs.md) gives an exact alternative formulation.** Take $U=u^3,W=w^3,R=uw,C=R^3,L=(5/7)(T^3+vxy)$ and write $F_*=U^2+W^2+LU+M$. The quotient by $\gamma$ is a quartic with group $S_4$. Summing the source over pairs and tracing back multiplies it by two. On the six-pair space the certificate is equivalent to the displayed rank-three rational divergence equation over $\mathbb C(T,x,y,R)$ on $v=1$. The eight-velocity family also allows the simpler source $R^3$ over its generic point. The primitive is open.

**[The rank-three equation now works on the arithmetic plane](cyclic-quartic-two-parameter.md).** With the original two velocities write $F=U^2+W^2+LU+JW+M$ where $J=-\beta x^3$. Use $f=(z^2-4)(Cz-M)-L^2-J^2+zLJ$ and $H=f'(z)$. In the cubic algebra the generic numerator $C=R^3$ gives the right side $C(3zH-(z^2-4)H')/H^3$. Solving that one equation over the generic plane suffices by arithmetic simplicity. At the fixed fiber the exact test still uses $Ux^3$. No primitive is known.

**[A pole must move across the pair parameter](cyclic-quartic-support.md).** Neither the two discriminant divisors nor the coordinate sections nor any finite collection of cubics in $\langle U,W,L\rangle$ supports a nonzero class in the 41-dimensional protected $(3,1)$ space, even taken together. In particular poles over constant values of the parameter $a$ do not suffice.

**[The first moving sections](cyclic-quartic-sections.md) have dimension at most one.** For $a=s/t$ and $X=(v,T,x,y)$ linear in $s,t$, a section has $R=rst$. The fifth coefficient rules out surfaces even when the entire projected line collapses modulo five. For quadratic $X$ and quartic $R$, every reduction has dependent projected rows. The incidence quadratic on the section now has an octic discriminant.

**[The nonzero middle coefficient](cyclic-quartic-sections.md#the-nonzero-middle-coefficient) is finished.** A surface of degree-two sections must reduce entirely to $R=0$. For $R\ne0$ in the reduction the first divided constraint and two forms on the tangent line give dimension at most one, including ramified lifts.

**[The two-dimensional spans with vanishing middle coefficient](cyclic-quartic-planes.md) have a short list of exceptions.** Of 756 planes at five, the reduction of a surface can have general row rank two only on one of the 108 paired planes. On each such plane $T$ must be a nonzero multiple of $s^2-t^2$. The argument includes arbitrary ramification, the common-factor boundary and all four choices of rank and coincidence of the two marked evaluations.

**[The higher paired-plane test](cyclic-quartic-paired.md) closes the rank-two reductions.** Below valuation $1/3$ the index 3 and 9 sum obstructs the lift. At or above $1/3$ only two common-factor configurations survive the first equations. At their general points the ninth, fourth and first coefficients rule out lifting to the protected member. This is a dimension bound at all rank-two reductions, including ramified lifts.

**[The collapsed boundary](cyclic-quartic-collapsed.md) is bounded over a dense open of each component of the Fermat curve.** For $X=pH$ the marking condition forces $\ell(p)=0$ or $H$ proportional to $s^2-t^2$. For $p$ general on $C_0$ only finitely many $[H]$ can lift. The proof treats distinct ordinary roots, one special root and the repeated-root case by rescaling. The [two-mark calculation](cyclic-quartic-marks.md) also rules out a surface specializing over the general point of the Fermat surface when $H$ is proportional to $s^2-t^2$.

**[The exceptional points](cyclic-quartic-points.md) and [two tangent directions](cyclic-quartic-tangents.md) reduce the degree-two question to 18 fixed points.** A surface must reduce to $X=pH$ with $[H]$ general, $p$ defined over the field of 25, $T=0$ and one more zero coordinate. The other two coordinates have ratio of sixth power $-1$. In particular all 108 points with nonzero $T$ are excluded, including the transition at valuation $1/3$.

**[At the remaining 18 points](cyclic-quartic-axes.md) the smaller endpoint valuation is at least $1/2$.** Use $j=H=lm$, $i=\beta H+\omega$ for the two nonzero rows with $\beta^6=-1$, and $T,z$ for the missing rows. The proof includes central changes of order below the endpoint scale, and a further paired degeneration where both transverse changes vanish to higher order.

**[The last two slots](cyclic-quartic-two-slots.md) and [the last six points](cyclic-quartic-six.md) finish the dimension bound.** Minimal sections with quadratic projected rows have dimension at most one at the fixed member. The [limiting equation](cyclic-quartic-limit.md) retains both the mixed sextic and the squared marking term. The affine test at one pair of endpoints gives a constant pivot at degree 18 and row rank 1128. The two points at infinity are treated by separate arc arguments. This excludes the proposed surface of sections in degrees one and two. It gives no exclusion for general moving supports. The finite calculations have replays. The valuation arguments are mathematical proofs subject to review and have not been formalized in Lean.

**[The first positive multisection](cyclic-quartic-multisection.md) comes from reflection I.** Adjoin a second root to the distinguished root on the cyclic quotient of the degree-eighteen curve. The resulting trigonal source is connected, has genus 28 and maps with degree 18 to $a$. Reverse incidence and cyclic pullback give twice the original curve plus a full pullback of zero trace. The two actual motions therefore have nonzero pairing on $A$. At the indicated lifts the 24 collisions force the projected motion to descend, even if the smooth source changes. The six marked roots then recover the binary map deformation. Removing the two extra monomials raises the rank from 36 to 37, excluding even a ramified branch in that pencil at these lifts.

**[The shared-root degeneration](cyclic-quartic-vertical.md) has two vertical lines, each attached twice to a genus-26 normalization.** The horizontal motion still descends and the simple marks on the two vertical lines determine their smoothing parameters. This limit is also confined to the reflection member.

**[The genus-16 multisection on the exact member](cyclic-quartic-exact.md) is an actual degree-12 cover of the parameter.** It comes from the marked genus-four lift. There are 12 collisions, the normal ranks are 12 and 13, and the recovered binary equation has rank 25 on 30 inputs. After frames the local family has exactly one motion. This rules out a second independent motion even when one starts by deforming the pair map without a distinguished quartic root.

**[Quadratic pairs without a distinguished root](cyclic-quartic-double.md) realize the second possibility in the [orbit test](cyclic-quartic-orbits.md).** The projected curve has genus two and degree two over the pair parameter. Both discriminants are nonsquares. The smooth incident genus-55 curves on reflection I give a surface with nonzero trace for the exact numerator and rank 60 on the full $\gamma$-invariant coefficient space. The direction removing the extra terms is obstructed. The local locus preserving a surface of these pair curves is precisely the reflection locus.

**[The fixed member fails at every unitary orientation of that seed](cyclic-quartic-double-unitary.md).** Of 2,278,368 frames satisfying the marks, 144 pass the unmarked equation at the first divided order and none pass both equations. This rules out even an individual lift in the chart at this orbit, including ramification and changes of the source and line bundle.

**[Different R values on the two sheets](cyclic-quartic-odd.md) force a tangent plane in the prime-field search.** With $z^2=Z$, $R=st(b+l z)$, $l\ne0$, and $Z,b,l$ over five, arbitrary algebraic projected rows in $\pi^*\mathcal O(3)$ must have rank three if they have no common zero. A calculation over the field of $5^6$ elements excludes the four full-rank cases. Each remaining projection has a fixed divisor $\Delta$ of degree three. There are 12 symmetric and 12 skew-symmetric patterns.

**[Moving the common divisor](cyclic-quartic-radical.md) explains all eight unmarked motions at the 12 symmetric patterns.** Five vary the row in the radical and three move the common divisor. This accounts for all deformations modulo five even over ramified bases. Of 65,520 choices of tangent point and direction, 3,180 + 222 + 126 pass the first local conditions. The 12 skew patterns have one or two further tangent vectors, obstructed at second order as described below.

**[Two parameters through 25](cyclic-quartic-radical-lift.md) are possible on the actual coefficients.** The example and its conjugate satisfy the two remaining global conditions with independent derivatives but fail at 125. All 126 exceptional directions are excluded on the eight symmetric patterns avoiding the marks. At the other four patterns 120 of the exceptional directions are excluded.

**[The moving divisor closes the twelve symmetric patterns](cyclic-quartic-moving-divisor.md).** A surface through a nonexceptional flag would require both an identity along an entire pencil and vanishing at all four marks. None passes. At the six exceptional directions left where the divisor meets a mark, the divisor cannot move and the remaining two equations have coprime homogeneous parts after a row operation. The characteristic-zero dimension bound of one allows arbitrary ramification and changes of the source and bundle in this chart. It is a mathematical argument with finite checks, pending review.

**[The twelve skew patterns](cyclic-quartic-skew.md) have reduced unmarked germs of dimension eight.** The extra tangent directions change the branch sextic and are quadratically obstructed. The obstruction can still contribute to the first divided equation in a ramified lift. A square condition on the length-three divisor handles the exceptional simultaneous contribution. No moving pencil survives the 207,360 signed tests for nonzero $L$. The dimension bound on the marked characteristic-zero family is one.

**[Two cubic pencils](cyclic-quartic-trigonal.md) account for every Hermitian tangent-plane projection under the hypotheses above.** After removing the common divisor, Riemann–Hurwitz forces degree three. The six isotropic fibers determine $s^2(t+e s),t^2(t-e s)$ with $e=2,3$. The marked and isotropic divisors have earlier representatives. Elsewhere the divided equations and 36 exceptional alignment tests give the same dimension bound. This does not classify rank four, other projected planes, other initial line bundles or singular reductions.

**[Full-rank exchanges](cyclic-quartic-exchanges.md) are obstructed when the reflection preserves the marking cubic.** Take smooth $Z$, nonzero binary $B$ over five, $X=P+c_0z$ of rank four over the quadratic field, $c_0\ne0$, and initial bundle $3K$. The odd reduced equation forces a reflection. When it preserves $T^3+vxy$ as a polynomial, there are three possible exchanges. Among 22,148 normalized presentations eight exact phase tests pass before restoring the marks, none afterwards. Even when the three mixed coefficients vary independently, either $Rvy^3$ or $RT^3y$ must lose its first divided coefficient. Odd injectivity suffices for the argument even at singular points of the even deformation space.

**[Full rank with unrestricted marking](cyclic-quartic-full.md) gives 20 solutions modulo 25 and none modulo 125.** Assume $Z,B$ over five with smooth cover and $B$ a nonzero binary form, initial bundle $3K$, and $X=P+c z$ over the quadratic field with $c\ne0$ and rank four. Allowing the reflection to move the cubic gives 1,346,700 normalized marked frames and 48,481,200 phase tests. Only 60 pass the first odd obstruction. All 60 require the Picard directions. The second odd test has rank four, augmented rank five in every case, excluding lifts for every ramification index. The proof uses the actual coefficient of the squared marking term.

**[Lower rank with the same values of B](cyclic-quartic-low.md) gives no positive-dimensional lift in that chart.** Isotropic $c$ is impossible. The four rank-two Gram data yield 11,634 marked frames after symmetry. Enlarging the odd derivative by the full space of fifth powers leaves 648 phase choices. A first derivative, the odd marked test or the cubic term of the missing row excludes a moving family at each, allowing arbitrary ramification. Isolated lifts are not ruled out at lower rank.

**[Over the quadratic field only Gram rank one remains for a moving family in this chart](cyclic-quartic-field.md).** Assume a smooth double cover, initial bundle $3K$, $Z$ and nonzero binary $B$ over $\mathbb F_{25}$, and $X=P+c z$ over that field with $c\ne0$ and no common zero. Of 1,876 normalized smooth pairs, only four have rank one. The new rank-two and rank-three pairs are excluded by a common zero or the divided tests. Each rank-one pair has a two-parameter marked family in characteristic five. In the even subsystem a smooth conic of additional directions passes order four but fails order five. For the displayed family with $T=N,y=2N$ a local cubic coefficient excludes every lift. For radical supported on $v,x$, all 2,304 marked phase tests fail the global product identities. A later cubic term rules out escaping the test by ramification. The arguments are written proofs with computational checks, pending review.

**[The invariant fibers](cyclic-quartic-invariant.md) complete the two cubic pencils.** The common displacement of all three ramification points and a divided local cubic separate moving divisors from the remaining boundary. Of 65,520 flags, 126 are exceptional and 492 regular flags have zero polar coefficient. At each of four models the latter leave 2,736 marked frames. The divided odd polynomial has a nonzero term of degree 3, 2 or 0 according to the support. The last exchange case also requires the rank-eleven test along a departing arc. These are written arguments with finite replays, pending review.

**[Discussion 155 follow-up](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20425577).** `kejace` reports an exact obstruction for a fixed octic representative, negative checks on eleven degree-eight and degree-nine choices, and zero traces in a rational trigonal family and in the tested reducible Cramer curves. These are reported results, with no independent replay here. Keep the nonlinear denominator search parked. For future moving-curve candidates, test the restriction of the relevant numerator and rank two of the normal evaluation on the same component before investing in lift calculations. A cylinder two-form extending regularly to a smooth projective parameter surface needs $p_g>0$ there. Apply this to the actual parameter surface, including any necessary cover. These are necessary screens for this route and do not give a nonzero trace. On the arithmetic plane test all relevant source labels when looking for one generic relation. [The Klein calculation](https://github.com/hodge-computer/sextics/pull/311) is a precedent for allowing loss of symmetry and base ramification. Its Pfaffian obstruction is specific to other curves.

Avoid further isolated counts. The constructive objective remains one nonzero generic relation on the [arithmetic plane](cyclic-two-parameter-simplicity.md) or the [eight-parameter base](cyclic-nodal-twist.md#5-a-family-for-further-constructions). The protected certificate remains open.

**Discussion 155.** The [global line result](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20369648) and the [two-parameter arithmetic reduction](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20369661) have separate replies with replay archives.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_nodal_twist.py"
python "$d/cyclic_nodal_normalization.py"
python "$d/cyclic_twisted_sections.py"
python "$d/cyclic_twisted_limits.py"
python "$d/cyclic_twisted_pole.py"
python "$d/cyclic_twisted_cubic.py"
python "$d/cyclic_elliptic_normal.py"
python "$d/cyclic_elliptic_normal_audit.py"
python "$d/cyclic_elliptic_drop.py"
python "$d/cyclic_elliptic_branch.py"
python "$d/cyclic_elliptic_digits.py"
python "$d/cyclic_elliptic_compatibility.py"
python "$d/cyclic_elliptic_three.py"
python "$d/cyclic_elliptic_three_jets.py"
python "$d/cyclic_elliptic_fiber.py"
python "$d/cyclic_elliptic_trigonal.py"
python "$d/cyclic_elliptic_sign.py"
python "$d/cyclic_elliptic_sign_audit.py"
python "$d/cyclic_elliptic_eighth.py"
python "$d/cyclic_elliptic_infinity.py"
python "$d/cyclic_elliptic_separate.py"
python "$d/cyclic_elliptic_total.py"
python "$d/cyclic_elliptic_collinear.py"
python "$d/cyclic_elliptic_triple_audit.py"
python "$d/cyclic_elliptic_triple_nine.py"
python "$d/cyclic_elliptic_triple_finite.py"
python "$d/cyclic_elliptic_triple_projection.py"
python "$d/cyclic_elliptic_triple_ramification.py"
python "$d/cyclic_elliptic_triple_equal.py"
python "$d/cyclic_elliptic_triple_split.py"
python "$d/cyclic_elliptic_triple_dual.py"
python "$d/cyclic_elliptic_triple_branch.py"
python "$d/cyclic_elliptic_triple_values.py"
python "$d/cyclic_elliptic_triple_infinity.py"
python "$d/cyclic_elliptic_triple_single.py"
python "$d/cyclic_elliptic_triple_branched.py"
python "$d/cyclic_elliptic_triple_mixedmarks.py"
python "$d/cyclic_elliptic_triple_both.py"
python "$d/cyclic_elliptic_triple_early.py"
python "$d/cyclic_elliptic_triple_clusters.py"
exe=$(mktemp)
g++ -O3 -std=c++17 "$d/cyclic_elliptic_triple.cpp" -o "$exe" && "$exe"
rm -f "$exe"
python "$d/cyclic_pencil_characters.py"
python "$d/cyclic_surface_sections.py"
python "$d/cyclic_quartic_pairs.py"
python "$d/cyclic_quartic_two_parameter.py"
python "$d/cyclic_quartic_support.py"
python "$d/cyclic_quartic_sections.py"
python "$d/cyclic_quartic_planes.py"
python "$d/cyclic_quartic_paired.py"
python "$d/cyclic_quartic_collapsed.py"
python "$d/cyclic_quartic_marks.py"
python "$d/cyclic_quartic_points.py"
python "$d/cyclic_quartic_tangents.py"
python "$d/cyclic_quartic_axes.py"
node "$d/cyclic_quartic_limit.js"
node "$d/cyclic_quartic_multisection.js"
node "$d/cyclic_quartic_exact.js"
python "$d/cyclic_quartic_double.py"
python "$d/cyclic_quartic_double_span.py"
python "$d/cyclic_quartic_double_unitary.py"
python "$d/cyclic_quartic_odd.py"
python "$d/cyclic_quartic_radical.py"
python "$d/cyclic_quartic_radical_lift.py"
python "$d/cyclic_quartic_moving_divisor.py"
python "$d/cyclic_quartic_skew.py"
python "$d/cyclic_quartic_trigonal.py"
python "$d/cyclic_quartic_exchanges.py"
python "$d/cyclic_quartic_full.py"
python "$d/cyclic_quartic_low.py"
python "$d/cyclic_quartic_field.py"
python "$d/cyclic_quartic_invariant.py"
~~~

## Degree-eighteen curves

**[The unrestricted calculation at reflection seed I](cyclic-reflection-divided.md) rules out a surface at every one of the 28,800 orthogonal orientations over the field of five.** It includes arbitrary changes of the smooth source, line bundle and map, with ramification. Of the 5,612 passing the constant equation, all but eight are forced onto the invariant locus on reduced horizontal components. Each of the last eight gives an actual one-parameter family on the fixed target with completed map ring $\mathbb C[[p,t]]/(t^2)$ at the marked lift. The positive shift-one row obstructs the extra tangent. Seed II and other residue points remain open.

**[Mixed degree eighteen](cyclic-mixed-eighteen.md) completes the proposed calculation.** With $B,C,U,L$ over $\mathbb F_5$ and four sextic rows over $\mathbb F_{25}$, there are 52 normalized Gram data giving embeddings. Every one lifts to a one-parameter family on the actual target. The full local Hilbert dimension at each reduction is one, even allowing a change of the source, line bundle and symmetry. The same dimension holds for the map germs at ten further full-rank immersions with collisions. The embedding classification includes dependent rows. This does not exclude bad reduction or other fields and charts.

**[The new crossing](cyclic-mixed-eighteen.md#the-crossing-and-its-smoothing) explains a modular false positive on the exact target.** With $E=uT^3yw$ and $G_c=7F_*+(c-5)E$ there is a genuine node with nonzero protected trace at an algebraic $c_0=5+2\cdot5^7\bmod 5^8$. At $c=5$ the integral completed local Hilbert ring at the reduction is $\mathbb Z_5[[p,q]]/(pq-5^7)$. The relative two-form for $A$ generates a torsion module of length seven. There are smooth Hilbert points in characteristic zero on the exact target. The trace disappears there.

**[Two actual surfaces](cyclic-reflection-surfaces.md) explain the earlier single-branch-type degree-eighteen jets.** Both give nonzero protected pairings with two independent motions in characteristic zero. After an orthogonal choice of base rows, I works on $F_*+(5/7)(uvx^3w+uT^3xw)$, retaining all six target terms, and II on the two terms even in $u$ added to Fermat. In the 180-dimensional space of $\gamma$-invariant coefficients the local locus for a surface in either binary chart is exactly a codimension-60 reflection locus. The fixed target does not belong, in any unitary orientation. For I the unrestricted test above now covers all prime-field orthogonal orientations.

## Earlier curve checkpoints

**A [genus-four construction on the exact target](cyclic-genus-four.md) gives 96 distinct smooth embedded curves in 32 free deck orbits.** Each lies on a one-dimensional family on the fixed fourfold and has nonzero restriction of $A$. The construction persists over the 92-coefficient base that passes arithmetic simplicity. The full local Hilbert ring at each marked point is $\mathbb C[[r,s]]/(r^2)$. The extra tangent changes the embedding line bundle and fails at second order.

**The [ordinary crossing](cyclic-genus-four-node.md) has a nonzero protected pairing on the six-term line.** With $E=uT^3yw$ and $F_-=F_*-(5/7)E$, the smooth genus-four curve lies on $F_-+s_0E$, where $7s_0=20\bmod25$ at a place over five. The protected value would give 5. Each of two independent motions is tangent to an actual branch. They belong to different branches, and the full completed local ring is $\mathbb C[[p,q,r]]/(pq,r^2)$. This explains why even a positive tangent trace with two integrable directions can fail to give the surface needed for support.

**The [character restriction and binary test](cyclic-character-indices.md) apply beyond these examples.** For any faithfully acting subgroup of the 18 diagonal symmetries the invariant and two motion characters cannot all have the required sections from their normal indices alone. For curves with order-three symmetry $\gamma$ and rational quotient, look for a one-dimensional invariant cokernel, twisted kernel of dimension two and nonzero projection of $A$ into the ordinary cokernel. Together these give the desired tangent pairing in the binary model. [Two degree-eighteen examples](cyclic-character-indices.md#two-degree-eighteen-tests) pass full two-parameter jets through order thirteen at five. In 28,800 orientations per example every case with nonzero reduced source test fails by order three modulo 25 on the exact target.

**A [second construction on the fixed target](cyclic-character-indices.md#two-different-branch-types-on-the-same-cover) uses both kinds of order-three branching.** Two cubic branch divisors give smooth embedded genus-four curves of degree nine and another one-parameter family. At five, the next two degrees of the binary presentation with independent base forms give only multiples of the cubic model in the normalized prime-field chart.

Run the active and previous curve replays from the repository root with the dependencies below.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_genus_four.py"
python "$d/cyclic_character_indices.py"
python "$d/cyclic_genus_four_node.py"
python "$d/cyclic_degree_eighteen.py"
python "$d/cyclic_mixed_branch.py"
python "$d/cyclic_square_census.py"
python "$d/cyclic_mixed_eighteen.py"
python "$d/cyclic_mixed_deformations.py"
python "$d/cyclic_mixed_crossing.py"
python "$d/cyclic_reflection_surfaces.py"
python "$d/cyclic_reflection_transverse.py"
python "$d/cyclic_reflection_divided.py" --workers 4
~~~

## Complete intersections and arithmetic bases

**The [seven-prime census](cyclic-complete-smoothing.md#a-seven-prime-search-for-other-centers) completes the proposed rank search in the specified sample.** At $t=5/7$ there are 19,462 normalized tests after omitting the deck locus. Only 59 pass the first lifting equation and only the known rank-91 center passes both. There is no rank-89 candidate here. The general complete intersection question remains open.

**The [genus-73 construction](cyclic-complete-intersection.md) serves the exact source on a five-term member.** Write $E=uT^3yw$, $F_*$ for the protected sextic, $F_-=F_*-(5/7)E$ and $A=u^3x^3$. Smooth complete intersections of two quadrics and two cubics give a nonzero alternating trace on $A$ and dominate a 38-coefficient family containing $F_-$. A connected graph on 168 labels then proves certificate existence for all 32 first-layer labels on every smooth member, including $A$ on $F_-$. At the characteristic-zero lift of the seed modulo 19 one can restore $E$ to first order. The next term obstructs even ramified deformations of this curve toward $F_*$.

**The [second seed](cyclic-complete-smoothing.md) gives an actual smooth curve on $F_-+sE$ with $s\ne0$.** All other coefficients are fixed exactly. This lift has $v_{17}(s)=1/3$, so $s\ne5/7$. The divided equations separate the three weights before specializing $s^3$ to zero. Their coefficient differential has rank 91. After lifting, at most one direction remains modulo Koszul directions, so the alternating form is zero. This solves the deformation problem for one curve at a different point of the line, leaving the supported relation open.

**[Arithmetic options for the fixed target](cyclic-complete-intersection.md#tests-on-bases-that-contain-the-exact-target).** For individual monomial velocities at Fermat, connectedness of the label graph suffices by comparing leading terms at opposite primes. Adding $330000,400101$ to the six individual mixed directions is the unique connecting pair among the other 35 invariant box monomials. Even removing $E$ from those velocities preserves connectivity, allowing it to enter at second order. The [two-parameter proof](cyclic-two-parameter-simplicity.md) with nonmonomial velocities still applies independently. Dropping the deck symmetry gives a 92-coefficient base through $F_*$ with a connected 464-label graph. A [determinant plus two products](cyclic-determinant.md) dominates that base and gives two independent curve motions, but fixes a quadric in the general fiber and has zero trace.

Run the earlier replays from the repository root.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_complete_intersection.py"
python "$d/cyclic_complete_smoothing.py"
python "$d/cyclic_determinant.py"
~~~

## Previous curve constructions

**The [Veronese construction](cyclic-veronese.md) gives a positive example.** Two actual vertical motions of smooth genus-ten curves at Fermat give independent evaluations of two labels. The geometry persists on a six-parameter family containing two of the six mixed terms. It proves existence of certificates there for $T^3xy^2$ and $u^3xy^2$. The extra symmetry separates the protected source. The direct velocity $S$ fails to lift at this general seed. A different triple of velocities passes simplicity and first-order lifting, but its second direction fails a second-order test even allowing arbitrary invariant corrections.

**[Second-order test](cyclic-veronese-jets.md).** Over $\mathbb C(p,q)$ with the sixth roots adjoined, allow any number of invariant velocities and any invariant second derivatives, with ambient coefficients independent of the curve parameters. For every assignment of the six Veronese monomials, lifting through order two is incompatible with the 41-to-26 end-layer expansion test. Of 60 symmetry orbits, 30 fail already in first order and 30 fail after polarized obstructions. This closes the proposed arithmetic test at the general seed. It does not prove reducibility of the connection.

**[Local dimension and ramification](cyclic-veronese-arcs.md).** On the specified $S,B$ plane through the fixed target the relative Hilbert scheme has local dimension exactly three in total at every general seed above, including all 720 assignments. Two independent curve motions over the plane would need at least four. No assignment lifts the general seed even along a ramified arc toward the target on the $S$ line. For the original assignment `012345` there is no nonconstant base arc in this plane at the general seed. Its dimension upper bound holds also at the simple exceptional divisors specified in the note, including general $pq=1$. These are local exclusions. The positive six-parameter construction still stands.

**Parked Veronese question.** Test the original assignment at general $p=q$ with $p(p-1)(p+1)\ne0$. Both original trace factors are nonzero there, but they evaluate the full two-parameter Fermat motions. Only one such motion stays on the diagonal. The differential has rank 71, losing one pivot in each of `024 114 204`. Rows `114 033` force both first-order plane velocities to vanish. For a ramified family keep the three new kernel coordinates and $p-q$, use the six old nonzero kernel directions modulo plane reparametrization, and eliminate the base variables with those two rows. Compute the residual quadrics and higher initial forms after fixing the common parameter. A finite local slice by two more generic linear forms would give total dimension at most three. If a larger component survives, test dominance and two actual vertical motions on it. The other parameter diagonals, the finite exceptional set in the open chart and different curve constructions remain open.

**Other routes.** The [line proof](cyclic-line-dimension.md) gives dimension exactly one for every component on the fixed sextic. The [conic calculation](cyclic-conic-slices.md) excludes a two-dimensional germ at all 5,292 matches in a specified sample of smooth conic reductions on paired planes at five. This is not a global exclusion for conics. The [common-denominator consequence](cyclic-two-parameter-simplicity.md#consequence-for-the-previous-octic-search) forces every degree-eight denominator moving over the new plane into the Jacobian ideal, even for mixed characters. The earlier zero-scalar theorem precludes any such limit on the proper invariant five-component chart. Isolated solutions there remain possible.

Run the earlier checks from the repository root.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_veronese.py"
python "$d/cyclic_veronese_jets.py"
python "$d/cyclic_veronese_arcs.py"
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

Keep the active section near the top. Move superseded results into the earlier checkpoints. Update the restart point and mark the last completed mathematical commit separately from documentation updates. Avoid references that require the prior chat, a transient process ID or a scratch directory.

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
