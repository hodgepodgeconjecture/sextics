# A shared smoothing equation on the surface of lines

**First-order results for review.** The [characteristic-five trace surface](cyclic-prym-line-trace.md) has a nonzero trace for the actual source $u^3x^3$. One node can cancel the failed divided equation on the selected line. There are restrictions from the other branch.

* For the two-line plane conic at the marked point, the [seed obstruction in Discussion 155](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20462921) holds on a dense open. This test uses no separability condition.
* On a separably varying family over this surface, a line through the mark has six possible directions including the original one. A second simple node on that line cannot complete the first-order lift in the model below. Nor can a single rational tail of any degree mapping to a line. In fact [degree through five forces a line image](cyclic-prym-rational-tail.md).
* For arbitrary graphs made of **diagonal translates** over the same parameter the node equations cancel in certain characters. This forces the protected source trace to vanish and covers 28 of the 67 protected labels. With only sign changes, or only cube rotations, it covers all 67.

These are necessary conditions within their hypotheses. They do not exclude general mixed-characteristic lifts, multiple nodes with nonlinear branches or inseparable changes of the base.

## The line and the local calculation

Use the smooth component through the seed in the [surface chart](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic), over $\overline{\mathbb F}_5$. Use $A,B$ for **vectors** in record order $u,v,T,x,y,w$, and $H(R,S)=R^{[5]}\cdot S$. At the seed
$$
                 A=(0,2,1,1,0,2),\qquad B=(3,3,0,4,1,0).
$$
Write $U=T,V=y$ on the selected line $AU+BV$. Divide the middle binary coefficients of the fixed $F$ by five before reduction, obtaining $E_j$ in order of the exponent $j$ of $V$. Use the [covariant quadratic](cyclic-prym-frame-five.md#the-divided-equations)
$$
         \Phi=E_2 U^2+(E_3/2) UV+E_4 V^2 .
$$
At a change of variables substitute in the quadratic and multiply by the determinant squared. One can divide before reducing because the three coefficients vanish identically modulo five for arbitrary line vectors. In the change of variables the four outside coefficients on a special line are themselves divisible by five and their multipliers into the middle positions are divisible by five. The selected line has $\Phi=-2p U^2$ with $p\ne0$ and $E_2=1$ at the seed. At that point the [trace](cyclic-prym-line-trace.md#a-formula-on-the-surface) is
$$
             [s^4]\,3^3(4+s)^3(1+4s+s^2)=2\bmod 5 .
$$

Consider maps of nodal curves to the fixed model, at the generic point of a family, first modulo 25 over an unramified trait. Assume split nodes on the special fiber. Use components mapping isomorphically to their lines unless stated otherwise. At $B$ take coordinates $x=U/V$ on the first component and $z$ on the other branch with image $B+zC+O(z^2)$. Write $xz=5\lambda$ for the local deformation modulo 25. Only the residue of $\lambda$ enters. The contribution to the quadratic on the first component is
$$
                              \lambda H(A,C)U^2 .                      \tag{1}
$$

Indeed choose any ordinary linear lift of the line to projective space. On the smooth part the difference from the map, divided by five, gives a normal variation with values in $\mathcal O(1)\otimes(k^6/\langle A,B\rangle)$ for residue field $k$. One can use linear projection onto the chosen lift to compare the domains. At the node its principal part is $\lambda C V^2/U$ modulo the line. To see this, lift the map in a target affine chart. On the punctured branch substitute $z=5\lambda/x$. Terms of degree at least two in $z$ vanish, and only its linear coefficient at the node can give a pole. Changes of scale or coordinate affect only regular terms or directions in the line. Pair with the Fermat gradient $A^{[5]}U^5+B^{[5]}V^5$, using $H(B,C)=0$. This gives (1) at the middle coefficients. For several nodes use coordinates adapted to each one and subtract the resulting meromorphic sections. The remaining normal section is regular on the entire line. Such a section lifts to linear changes of all coordinates and affects only positions $0,1,5,6$. Thus $\Phi$ plus the sum of the node contributions must vanish. A node contributes a multiple of the square of a linear form vanishing at that point.

The same calculation holds after ramification if **every incident smoothing parameter is divisible by five**, working modulo $5\pi$ with uniformizer $\pi$. Indeed modulo five all these nodes persist, so the branch is a deformation of a marked projective line, possibly with moving marks. After separating the persistent nodes the line is still a projective line locally on the Artin base, with its degree-one map given by linear forms. This follows from $H^1(T_{\mathbb P^1})=H^1(\mathcal O_{\mathbb P^1})=0$ and lifting a basis of linear sections. Lift that line once more and use the above square-zero calculation. More generally, if the smallest valuation $s$ among its node parameters is below $v(5)$, use $\pi^s$ in place of five modulo $\pi^{s+1}$. The initial equation then has **no** $\Phi$ term. On a line with at most three distinct nodes with nonzero cross pairings this is impossible, since the corresponding squares are independent by the Vandermonde determinant. This last observation is local to such a line. It does not impose divisibility on a general graph.

## The plane conic on a dense open

Take distinct lines $AU+BV$ and $CW+BV$. For $UW=5\lambda V^2$ modulo 25 and a linear plane map, (1) gives
$$
 \begin{aligned}
        &E_2(A,B)+\lambda H(A,C)=0,\\
        &E_2(C,B)+\lambda H(C,A)=0,\qquad E_3(C,B)=E_4(C,B)=0 .
 \end{aligned}                                                        \tag{2}
$$
Equivalently the only cross terms of the Fermat form modulo five involving $U,W$ are $H(A,C)U^5W,H(C,A)W^5U$. Terms already multiplied by five and involving $UW$ vanish modulo 25. The shared scalar is essential. All changes of the linear map by multiples of five give only the outside rows. A change of the conic equation by five times a quadratic can be reduced to the displayed form by changing $U,W$ by multiples of five times linear forms, absorbing every quadratic term except $V^2$. This calculation by itself concerns just the stated plane model.

Since $B_y=1$, subtract a multiple of $B$ to impose $C_y=0$ and use projective direction coordinates. These basis changes are allowed by changing the plane coordinates and renormalizing the conic deformation. Equivalently the simultaneous vanishing of $E_3,E_4$ and the transformed $E_2$ condition follows from the quadratic rule. Solve $H(B,C)=0$ for $C_u$ on $B_u\ne0$. At the seed, $C=(2h-v,v,t,h,0,w)$ and $H(C,B)=0$ follows. Away from the seed we may **drop** the latter necessary equation. On $\mathbb P^3_{[v:t:h:w]}$ retain
$$
 H(C,C),\quad E_3(C,B),\quad E_4(C,B),\quad
            E_2(A,B)H(C,A)-E_2(C,B)H(A,C).                           \tag{3}
$$
They are homogeneous of degrees $6,3,2,5$. The matrix of all monomial multiples of (3) in degree 12 has 710 rows, 455 columns and rank 454 at the seed. The [replay](cyclic_prym_line_nodes.py) constructs this matrix by binomial convolution from the protected record and uses dense elimination, independently of the chart and sparse checks in the discussion calculation.

A nonzero minor of size 454 persists on a dense open of our component. The diagonal $C=A$ always survives (3). Two distinct geometric solutions would give two independent evaluations in degree 12, by taking powers of linear forms separating the points, which contradicts that minor. The diagonal fails (2). This proves the asserted dense-open obstruction.

## The middle line of a chain

Work over a separably generated extension of the surface field. For any $C$ with $H(C,B)=0$, the vector $C^{[5]}$ annihilates $B,\delta_1 B,\delta_2 B$, using derivations extending the surface coordinates $b_w,p$. At the seed
$$
        \delta_1 B=(1,1,0,1,0,1),\qquad
        \delta_2 B=(0,3,0,4,0,0).
$$
These have rank three together with $B$. Their annihilator is generically spanned by $A^{[5]},B^{[5]},e_T$, since these three annihilate the same columns by differentiation and are independent. Thus $C\in\langle A,B,e_T\rangle$. Isotropy on that plane gives precisely
$$
      C=aR+bB,\qquad R=A+(\zeta-1)e_T,\quad \zeta^6=1,\quad a\ne0
$$
for $C$ independent of $B$. In fact on the plane the equation is $T^6-U^6=0$ for spatial point $a_{\rm spatial}U+b_{\rm spatial}V$. This leaves **six**, including the original line. On $RU+BV$,
$$
        E_4=0,\qquad E_3=(\zeta^3-1)L_*(B)/7 ,
        \qquad L_*=u^3+uyw+vxy ,
$$
since the only change in the divided middle terms comes from $T^3 L_*/7$. At the seed $L_*(B)=4$ modulo five.

Suppose the selected line is a leaf with its only node at $B$ and the next component maps to the line through $B,C$. Assume the modulo-five splitting used in (1) on these lines. If it has one further node choose $C$ at that other endpoint. In its coordinates $CW+BV$ the further correction affects only the $V^2$ quadratic coefficient, by (1) with the two coordinates interchanged. The quadratic on this line before correction is
$$
   a^2\left(E_2(R,B)a^2 W^2+\tfrac12 E_3(R,B)aW(bW+V)\right).
$$
Consequently its mixed row forces $\zeta^3=1$. This also applies with no further node. Now $E_2(R,B)=E_2(A,B)$ and the $W^2$ coefficient is independent of $b$. The two shared equations become
$$
 E_2(A,B)+\lambda a(\zeta-1)=0,\qquad
 a^4 E_2(A,B)+\lambda a^5(\zeta^5-1)=0.
$$
Thus $\zeta^5=\zeta$, leaving only $\zeta=1$ among the cube roots. This fails the first equation. Changing the local parameters rescales the smoothing coefficient with their product and the tangents inversely, so it adds no freedom. Two further nodes on the middle component can change the mixed coefficient, and this proof does not handle them.

## Line covers of any degree

Keep the selected leaf and suppose its sole neighbor is a smooth rational tail mapping with degree $d$ to a line through $B$, with no other nodes on that tail. Work modulo 25 as above. A zero tangent at the node cannot help the leaf. Otherwise the line cover is separable. By the endpoint argument its target is $RU+BV$ as above. Use $U/V$ as local parameter on the tail at the node, meaning its pullback under the cover. In these parameters the correction on the leaf is $\lambda(\zeta-1)U^2$.

On the tail compare the map to any lift of the target line, projecting to that line first. This gives the same regular-away-from-the-node normal variation as above, now a section of the pulled-back normal bundle of the target line in projective space, allowed a single simple pole. The equation before correction is the pullback of the divided residual sextic on a lift of $RU+BV$. Take finite trace to the target line. The residual acquires factor $d$, and the normal section traces to a meromorphic normal section there, regular except for principal part $\lambda A V^2/U$ modulo the line. This follows from the isomorphism of completed local rings at the marked unramified sheet and regularity of the other sheets. The gradient is pulled back from the target line and commutes with trace. Thus the second condition is
$$
                     d\,\Phi(R,B)+\lambda(\zeta^5-1)U^2=0 .
$$
If $5\mid d$ this contradicts the first equation. Otherwise again $\zeta^3=1$ and $d(\zeta-1)=\zeta^5-1$, impossible since $(\zeta^5-1)/(\zeta-1)=-1/\zeta$ is outside $\mathbb F_5$ for either nontrivial cube root. The argument uses trace only, with no division by the degree.

## Cancellation on graphs of diagonal translates

Use a general line of the indicated surface component, and a nodal configuration with all components mapping isomorphically to translates of that line by $\mathcal D=\mu_6^6/\mu_6$, with no contracted components. Assume all smoothing parameters are divisible by five. Let $n_g$ count vertices of type $g$, over this same parameter, and $c_m=\sum n_g g^m$ for any label with coordinate sum zero modulo six. Use the character values in characteristic five here.

The six rows $\ell_i=A_i U+B_i V$ have distinct zeros generically, as the replay checks by first jets. Two distinct translates meet only by a single coordinate rotation. Indeed if the two parameters of a common point differ, none of the rows can vanish at either, and the six ratios of row values are distinct, exhausting the sixth roots up to scalar. The six row zeros would then be projectively equivalent to those six constant points. This is impossible since a cross ratio is nonconstant. For example the zeros for $u,y$ coincide at the seed while those for $v,T$ and the common zero are distinct there. A cross ratio tending to zero due to this collision is nonzero generically. At equal parameters a rotation must be scalar on all but the vanishing coordinate, proving the claim.

For an edge from $g$ to $g'$ differing by rotation $\xi$ of coordinate $i$, use $U'=\ell_i,V'=\ell_j$ for any independent row $j$ on the parameter line. Take compatible representatives of the translates, so the vectors at the node agree when $V'=1$. The tangent vectors in the affine parameter $U'/V'$ differ just in coordinate $i$, with values $g_i,\xi g_i$. By (1) the two contributions on returning to $U,V$ are
$$
                \tau(\xi-1)\ell_i^2,\qquad
                \tau(\xi^{-1}-1)\ell_i^2
$$
with the **same** scalar $\tau$, absorbing the common determinant factor. Indeed each tangent pairs to zero with itself and $g_i^6=1$. Coincident lines contribute zero.

Write $Q_0$ for the divided Fermat quadratic and $Q_s$ for the quadratic of the monomial of exponent $s$ divided by seven, for the six mixed terms of the protected record. The quadratic at a vertex before correction is $Q_0+\sum_s g^s Q_s$. Multiply the vertex equation by $g^m$ and sum. The edge coefficient is now proportional to
$$
                       (\xi-1)(1-\xi^{m_i-1}).
$$
If all edge orders divide $d\mid6$, take $m_i=1\bmod d$ except possibly at two spatial indices $j,k$ (excluding $T$). Polarize the summed quadratic at the zeros of $\ell_j,\ell_k$. All remaining edge terms disappear. Calling this polarization $P_{jk}$ gives
$$
                c_m P_{jk}(Q_0)+\sum_s c_{m+s}P_{jk}(Q_s)=0.         \tag{4}
$$
For each of the ten spatial pairs the seven functions are linearly independent over constants. The replay evaluates the first eight coefficients on the [trace arc](cyclic-prym-line-trace.md#one-arc-and-two-independent-tangent-columns), using the zero vectors $(B_j,-A_j),(B_k,-A_k)$ in the two slots. The resulting ten matrices have rank seven. Thus all seven character sums vanish. Their negatives in the character group vanish as well since $c_{-m}=c_m^5$.

For a protected label $t$, test $m=\pm t-s$ with $s$ one of the six mixed exponents or zero. The counts of forced vanishings are

| Allowed orders divide | Of 67 | Of 372 |
|---|---:|---:|
| 2 | 67 | 372 |
| 3 | 67 | 364 |
| 6 | 28 | 104 |

In particular $t=(4,1,1,4,1,1)$ for the source is covered in the last row. On its eigenclass the summed trace has factor $c_t$ and so vanishes. If in addition the [compact pair condition](cyclic-prym-contact-pair.md#a-norm-condition-on-the-whole-diagonal-orbit) holds, **all** protected character sums vanish modulo five, since a common Eisenstein norm must be divisible by 25. These results concern the leading trace. A vanishing reduction does not imply the characteristic-zero trace is zero.

## Replay

Use Python 3.10 or later, SymPy, PyYAML and python-flint.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_line_nodes.py"
python3 -B "$d/cyclic_prym_contact_pair.py"
~~~

The first calculation gives endpoint rank 3, source trace 2, [focal norm 4](cyclic-prym-rational-tail.md), and Macaulay ranks $277,360,454$ in degrees $10,11,12$. The second checks the polar ranks and counts. The finite checks are exact. The geometric implications require review. The seed conic calculation and suggestion to test a second node are due to the preceding work of `hodgepodgeconjecture` with OpenAI Codex assistance. This note and replays were also prepared with OpenAI Codex assistance.
