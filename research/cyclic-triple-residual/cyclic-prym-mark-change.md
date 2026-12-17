# A finite set of parameters for an additive change of mark

**Result for review over $\mathbb C$.** Choose a smooth projective threefold $Y$ mapping generically finitely and dominantly to the frame. Write $\Omega$ for the pulled-back three-form. Let $x_0,h$ be rational functions on $Y$ with $h\ne0$ and take
$$
                      x_c=x_0+c h,\qquad c\in\mathbb C .
$$
For each nonconstant $x_c$ use the full double cover $y^2=1+x_c^3$ and the map $(x_c,y)$ to $E\colon y^2=1+x^3$. Use a smooth projective model, including both components if split. Only **finitely many** $c$ can give a nonzero [elliptic pairing](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator). The three functions below give a finite set containing them. Thus a general perturbation can lose a pairing that is visible at a particular value. No successful exceptional value is known for the protected problem. Prepared with OpenAI Codex assistance.

### Where to test

Use the three roots $\alpha$ of $\alpha^3=-1$. Form
$$
                         b_\alpha=(\alpha-x_0)/h .
$$
On a common smooth projective model resolve $x_0,h,b_\alpha$ to morphisms to the projective line. Arrange that all zeros and poles of $h,x_0-\alpha,b_\alpha$ are supported on a simple normal crossings divisor $D$, omitting identically zero functions. Take the following finite subset of the affine $c$-line.
* Include zero.
* Include every finite critical value of each $b_\alpha$ on every stratum of $D$, **including the open complement**. For a constant restriction include its value when finite.

Here one may use all components of all intersections instead of locally closed strata. Finiteness follows by generic smoothness on the finitely many smooth strata in characteristic zero. The set can depend on the chosen resolution. The test is only necessary. For an exceptional value one can use the [three-space criterion](cyclic-prym-three-values.md) with $t=x_c^3$ and with the field enlarged to include $Y$.

For example, in the [divided chart](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) use $\delta=12p^3+81q^2$ and $\rho^6=\delta$. On a cover carrying the frame and these coordinates take $\xi^3=-12$ and a fixed nonzero rational function $f$. The proposed change
$$
             t_c=-12(p+c q^2\delta f)^3/\delta
$$
uses $x_0=\xi p/\rho^2$ and $h=\xi q^2\delta f/\rho^2$. It is subject to the finite test for **each fixed** $f$. The original characteristic-zero mark is already unsuccessful. For the special surface chart see the [separate calculation](cyclic-prym-mark-five.md). Allowing an arbitrary scalar and then absorbing it into $f$ does not remove any possibility from the union over functions.

## Why the general value gives zero

The total family is birational to $Y\times E$ via the pencil
$$
                         c=(x-x_0)/h .
$$
Take a smooth projective resolution $M$ of this pencil with projection $\pi$ to the product. For $i$ the inclusion of a smooth general fiber, the [invariant-cycle argument](cyclic-prym-pencils.md#global-invariant-cycles-for-a-pencil) gives
$$
         i_* H^{2,0}(\text{fiber})=[\text{fiber}]\smile H^{2,0}(M).
$$
All the forms on the right are pulled back from $Y\times E$ by birational invariance. The pushforward of the general fiber divisor is a sum of classes from the two factors. Indeed clear the denominators of $x_0,h$ and use $x$ with its double pole at the origin. This gives a pencil in an exterior product line bundle. After removing common divisors on $Y$ there is no other fixed divisor. Over the generic point of $Y$ the numerator and denominator have no common zero on $E$, and any remaining divisor over a proper subvariety of $Y$ would have to come from $Y$.

Let $\eta=dx/y$. The product $\overline\Omega\wedge\eta$ has zero cup product with a divisor class pulled from either factor, by type on that factor. Thus its pairing with every $i_*$ above is zero by projection to $Y\times E$. This proves the assertion for the general member, including disconnected fibers. General fibers of the resolution give the indicated double covers birationally because the equation on the dense open defines them and only finitely many parameters can acquire extra fiber components in the complement.

## Simultaneous resolution off the finite set

Let $U$ be the complement of the finite subset just specified. The moving divisors $c=b_\alpha$ on $Y\times U$ are smooth over $U$ and transverse to all fixed strata. We explain why one can resolve the double covers smoothly over this entire open. This detail is needed to use just the three lists of critical values.

Where $h$ is a unit, use
$$
                        x_c-\alpha=h(c-b_\alpha).                   \tag{1}
$$
Finite branch values are separated, and at a pole of $x_0$ the pole of $x_c$ is the same up to a unit. At a zero of $h$ the map $x_c$ is regular as a map to the projective line, using $x_0+c h$. Near a finite branch value use (1) if $b_\alpha$ is finite. At a pole of $b_\alpha$ use $(x_0-\alpha)(1-c/b_\alpha)$. These are monomials in the fixed boundary parameters times units, possibly times one moving transverse parameter. The fiber at infinity near a pole of $x_0$ is again fixed here.

Near a pole of $h$, put $v=1/h$. All three $b_\alpha$ differ by constant multiples of $v$. If they have poles, or if they are finite with common value different from $c$ on $v=0$, the map is regular at infinity by (1) and the pole divisor has normal crossings. Otherwise fix one $\alpha$ and set $w=c-b_\alpha$. The local expression is
$$
             x_c=\alpha+w/v,\qquad v=\text{unit}\cdot\prod_j u_j^{a_j},
                    \qquad a_j>0 ,
$$
where $w$ is a relative regular parameter transverse to the coordinates $u_j$ of the pole components. Resolve the ratio by blowing up $w=u_j=0$ successively, using the strict transform of $w=0$ and using each component $a_j$ times. More precisely in the chart $w=u_j w'$ the new ratio is $w'/(v/u_j)$, decreasing the remaining exponent by one. In the other chart $u_j=w u'_j$ the ratio is the reciprocal of a monomial times a unit and no more blowups are needed there. The pole is supported on coordinate components in this chart. Where the reciprocal is finite and nonzero the finite branch loci are the levels of a smooth relative coordinate. To see this along the new exceptional divisor, a nonzero value of $v/w$ at $w=0$ requires $a_j=1$ and the other remaining factors to be units. The derivative in $u'_j$ there is nonzero. Away from the exceptional divisor the earlier charts apply. At the end of the first charts the remaining denominator is a unit, so the three finite levels are separated and smooth there as well. Equivalently, near the original base locus absorb the unit in $v$ into $w$ before starting, which gives literal monomial charts.

These centers are global over $U$ by choosing an order on the pole components of $h$ and using the moving divisor for one fixed $\alpha$. At later steps the component to cut is the one appearing in the **remaining denominator** in the first chart. It may be exceptional. Each center is closed on the strict transform of the moving divisor, which stays isomorphic to that divisor because the center in it is Cartier. In particular all steps are smooth over $U$.

The four branch fibers of the resolved map now have relative simple normal crossings with fixed multiplicities, componentwise. Blow up the intersections of pairs of odd-multiplicity components until these components are disjoint. This process is finite since each new exceptional has even multiplicity and the chosen pair separates. The normalization in the double cover is then smooth over $U$, by removing square factors locally. The map to $E$ extends by integrality over the projective line. This gives smooth proper models with the full generic double-cover algebra on every fiber, also when split. A constant $x_c$ away from the branch values gives zero pairing in any case.

Finally the pullback of the fixed class $\Omega\wedge\bar\eta$ to these fibers is flat. It vanishes on the general member by the preceding pairing argument and Serre duality, hence everywhere over $U$. The pairing is unchanged as a vanishing test on passing to another smooth projective model by pullback, trace, and birational invariance of holomorphic two-forms.

## Verification and scope

The resolution, invariant-cycle and specialization arguments require mathematical review. The algebra in (1), the blowup ratios and the divided-chart identities are checked by `python3 -B research/cyclic-triple-residual/cyclic_prym_three_values.py` with SymPy. This finite reduction concerns the additive change of a **fixed rational function on a fixed cover**. It supplies no uniform finite list for all covers or all directions.
