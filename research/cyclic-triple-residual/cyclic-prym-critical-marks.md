# Four critical values and a correction for all 26 compact inputs

**Construction for review on the fixed fourfold.** The two cubic lifts of a spatial line give four moving elliptic points, from the critical values of the ratio of the cubics. Their differentials and the differential of their normal have full rank. They supply the four initial points in the [unrestricted test](cyclic-prym-normal-weights.md#an-equivalent-test-with-a-moving-fourth-point).

On just these points we construct algebraic two-form weights with the following properties.

* The prescribed three-form is obtained **exactly**, also after trace over the choices of marks. This works for every one of the 26 inputs on the smaller sign. The resulting sum has full compact return to $X$.
* The exterior derivatives of all four weights vanish through Taylor degree four at the specified branch, including after the ordering trace. The construction uses two diagonal corrections. All 35 local conditions are independent and can be met without changing the prescribed sum.
* The scalar choice in [equation (5)](cyclic-prym-normal-weights.md#a-scalar-test-and-two-diagonal-corrections) has no nonzero solution among the 26 inputs. The [compact example](cyclic-prym-normal-weights.md#a-compact-example-with-a-nonzero-trace) shows why that restriction can matter.

The full compact return here is for the **sum of forms**. It uses the given compact input. A construction by support would require globally closed weights. No propagation beyond the finite order or [protected certificate](../../data/cyclic-triple-residual/instance.rec) is asserted.

This builds on the [isotrivial frame calculation](cyclic-prym-frame-product.md) and the [moving mark criterion](cyclic-prym-frame-mark.md), with the isotrivial interpretation credited to `benediamond` and the original incidence work credited to `rbajaj5`. Argument and [replay](cyclic_prym_critical_marks.py) prepared with OpenAI Codex assistance.

## Two cubic lifts on a line

Over $\mathbb C$ use the [fixed notation](cyclic-prym-frame-product.md#a-normalized-frame) $F=T^6+LT^3+M$ with $k=5/7$. Fix a separable binary cubic $Z$ in a frame. A different constant choice from the Fermat cubic simply changes binary coordinates after extending constants. On the frame threefold the spatial columns of $h(q)=P+qd$ satisfy
$$
             Z^2+L(h)Z+M(h)=0,\qquad
             Q=-L(h)-Z,\qquad Z Q=M(h).
$$
The conjugate cubic $Q$ varies in all three **projective** directions. This will follow from the determinant below.

Put $R=ZQ'-QZ'$ with prime denoting $d/dq$. Work on the open where it has four distinct finite roots $q_i$, disjoint from the zeros of $Z,Q,Z+Q$. Set
$$
        t_i=\frac{Q(q_i)}{Z(q_i)},\qquad
        x_i^3=-t_i,\qquad v_i^3=1+t_i .
$$
This gives points on the fixed $E:x^3+v^3=1$. For the invariant differential $dx/v^2$ use the notation
$$
         \omega_i\ \sim\ \frac{dt_i}{(t_i(1+t_i))^{2/3}},
         \qquad dt_i=\frac{(d_{\rm base} Q)(q_i)}{Z(q_i)} .           \tag{1}
$$
Here $\sim$ allows a nonzero constant and consistent cube roots. The last equality holds because motion of the critical direction has coefficient zero. In particular the marks come from taking the three cube roots of $Z,Q,L(h)$ up to common scaling. On the lifted line the Fermat differential vanishes at the critical directions away from the branch points, but in base directions it gives the nonzero covectors (1).

## A trace formula for the 26 inputs

For any of the [26 box monomials](cyclic-prym-fixed.md#labels-and-consequences) with $T$ exponent 1 or 4, write $N=T H(h,Z)$ along the line, replacing $T^3$ by $Z$. Let $b=(b_1,b_2,b_3)$ be étale frame coordinates, $db$ their ordered volume, and put
$$
 C=2Z+L(h)=Z-Q,\qquad F_i=ZL_i(h)+M_i(h),\qquad
 E_i=\det[h,e_i,h_{b_1},h_{b_2},h_{b_3}] .
$$
The partials indexed by $i$ are spatial. Suppose $Z C$ has degree six with distinct roots and $F_i$ is invertible there. Compute
$$
 H E_i=A F_i+B_0 Z C,\qquad \deg A\le5,\quad\deg B_0\le4 .
$$
Equivalently take $A$ by reduction modulo $Z C$. The degree bounds follow by $\deg H\le5$, $\deg E_i\le4$, $\deg F_i\le5$. In a common normalization the compact three-form is
$$
        \boxed{\displaystyle
           \Psi_N=G_0\,db,\qquad G_0=\frac{[q^5]A}{[q^6](Z C)} .}       \tag{2}
$$

Indeed the [compact graph identity](cyclic-prym-frame-mark.md#the-compact-evaluation) and the rotation on $E$ put the pullback of the double-pole class in $H^{3,0}\otimes H^{0,1}$. Pair with $dq/T^2$ on the constant elliptic curve $T^3=Z$. In the [double-pole trace](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic) use the normal lifts in $T$ and in spatial position $i$. Before the elliptic residue, the one-form up to common sign is
$$
        \frac{T H E_i}{3T^2 C F_i}\frac{dq}{T^2}
                   =\frac{H E_i}{3 Z C F_i}\,dq .
$$
Sum over the zeros of $F_T$ on the elliptic curve. At each root of $C$ there are three unramified points, and at each root of $Z$ one point of index three. Thus the sum equals the residue sum of $A\,dq/(Z C)$ at its finite poles, giving (2). The leading coefficient of $Z C$ excludes a further zero at infinity. This calculation identifies the rational expression with a holomorphic form on a smooth projective frame model. It also proves independence of $i$.

The [compact push-pull identity](cyclic-prym-frame-mark.md#the-compact-evaluation) gives $2160$ times the original class upon returning the elliptic tensor of (2) to $X$ with its original common normalization. In what follows decompose the three-form itself on the frame base. Taking normalized traces of such identities and then using the same tensor gives that compact return, even before checking closedness of the separate weights. This does not make any individual weight a compact Gysin input.

## The local correction

Use $\xi_i,p_i,h,\mu,\nu$ and $S(G,C)$ of the [normal coordinate construction](cyclic-prym-normal-weights.md). Here $h$ in that construction denotes the Hessian, separately from the spatial frame above. Write $\Psi_N=G_N\mu$. Use
$$
         C_1=\operatorname{diag}(1,0,-1),\qquad
         C_2=\operatorname{diag}(0,1,-1).
$$
The replay proves the following ranks through Taylor degree four in the three frame parameters, at the branch below, after lifting to characteristic zero.
$$
\begin{array}{c|c|r}
 \text{columns} & \text{number of columns} & \text{rank}\\ \hline
 G_N &26&26\\
 L_I G_N &26&26\\
 L_{C_1}G_N,\ L_{C_2}G_N &52&35
\end{array}                                                          \tag{3}
$$
The first rank can equivalently use the coefficients of $db$, since multiplication by a common unit preserves rank on truncated series.

In particular take any prescribed constant combination $G$ of the 26 functions. Set
$$
       S=S(G,I/3)+S(G',C_1)+S(G'',C_2).
$$
Choose $G',G''$ in that same span by solving the last surjection in (3) with right side $-L_I G/3$ truncated through degree four. The first independent 35 columns in the indicated ordering suffice. The [two identities for diagonal weights](cyclic-prym-normal-weights.md#a-scalar-test-and-two-diagonal-corrections) give the exact contraction $G\mu$ and a double divergence zero modulo the fifth power of the maximal ideal. Apply (2)–(3) of that note. All operations use algebraic functions and constants. The middle rank in (3) proves the scalar assertion, since an identity would have to hold to this order as well. It places no restriction on the full symmetric system.

### Tracing the four positions

One can retain the local correction on passing from ordered to unordered roots. Use the finite étale algebra of all orderings on the open, including all components. Write $a_i$ for the four distinct lifted values $t_i$ at the selected ordering over the center. Take one-variable polynomials $e_i$ equal to $\delta_{ij}$ modulo $(t-a_j)^7$ for all $j$, by the Chinese remainder theorem. With $u=\prod_i e_i(t_i)$ put
$$
                 w=u/\sum_{\rho\in S_4}\rho u .
$$
Replace $S$ by $w S$ **before** reconstructing the weights. The denominator is a unit over the center. There $w$ equals one through degree six at the selected ordering and zero through degree six at every other ordering. The second-order residual still vanishes through degree four everywhere above that center. All ordering charts are regular there by independence of any three covectors and the nondegenerate second fundamental form, which is intrinsic up to a unit under changing the omitted index. The contraction sums to the prescribed form since $\sum_\rho \rho w=1$.

Take ordinary trace over the orderings for each distinguished mark. More explicitly, collect the contributions using a given root over all positions it occupies and all choices of the other roots. This defines a weight over the field of that root and its elliptic point. Constant rescalings of the differentials cancel with inverse rescalings of the weights by (5) of the normal coordinate note. Equivalently one can average over the root choices for the elliptic points, keeping the differential at the distinguished point fixed. The weights still have the asserted vanishing of their derivatives, since the covers are étale there. The sum over the four roots, with normalized trace over the cube roots, gives the original three-form exactly.

## Verification over 19

Use the following spatial columns and cubic, with powers in ascending order.
$$
         P=(2,1,2,18,10),\quad d=(1,0,2,3,13),\quad
         Z=(11,3,1,14).
$$
Use $d_x,d_y,d_w$ for the last three free entries. For the seven frame equations evaluate at $q=0,\ldots,6$. The first seven entries in the order $P,d$ have Jacobian determinant 8. The conjugate cubic is $(18,1,4,9)$. Its coefficient column followed by its three derivatives has determinant 9. The critical directions are $6,8,13,16$ with values $2,5,16,13$ respectively. The cubics $Z,Q,Z+Q,Z-Q$ are separable and all required denominators are units.

Take formal local integrals in (1), scaled to have linear coefficient one in $t_i-t_i(0)$. Put $J=\partial_b(\xi_1,\xi_2,\xi_3)$ with the gradients as rows and
$$
    \mathcal H=\operatorname{Hess}_b \xi_4
                         -\sum_{i=1}^3p_i\operatorname{Hess}_b\xi_i
                     =J^{\mathsf t}h J.
$$
Then $\det J=5$, $p=(7,5,18)$, $\det\mathcal H=4$. This checks both independence conditions and independence of every triple of the four one-forms.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_critical_marks.py
~~~

Use Python 3.10 or later with NumPy and python-flint 0.9. Expect
~~~text
Frame, conjugate, determinant, directions, values 8 [18, 1, 4, 9] 9 [6, 8, 13, 16] [2, 5, 16, 13]
Critical differentials and Hessian 5 [7, 5, 18] 4
Compact, scalar, diagonal differences 26 26 35
Correction determinant 7
~~~

The script uses Taylor series through degree eight. It solves for the seven entries and then for each critical direction one homogeneous degree at a time. The formal primitive uses only integration of polynomials of degree at most seven. Products are truncated by monomial indices with integer arithmetic modulo 19. For (2) the eleven evaluations at $0,\ldots,10$ determine the degree-ten identity. The result is checked independently at every spatial index, through degree seven. The three combinations for $T C$ times $uw,vx,vy$ also agree with the [binary trace](cyclic-prym-elliptic-hessian.md#full-trace-calculation) up to a common unit.

For the scalar operator the script uses
$$
   L_I G=(\det J)^{-1}\operatorname{div}_b
                 ((\det J)\mathcal H^{-1}\operatorname{grad}_b G).
$$
For the three individual diagonal entries it compares changing coordinates in $L_C$ with computing the double divergence directly in $p$. The latter needs at most four derivatives from the order-eight input. Every comparison is through degree four. Rows in (3) are monomials of total degrees zero to four, with the first and second exponents increasing within each degree. The columns use lexicographic record order of the six exponents and, within each label, $C_1$ then $C_2$. The selected 35-column minor is 7. The script solves all 26 right sides and multiplies back, omitting a common factor $1/3$ on both sides.

For the lift keep the indicated integer cubic and free entries, lift the seven dependent entries by the Jacobian minor and lift the four simple critical directions. These solutions are algebraic by isolation. The nonsingular frame changes, elliptic normalizations and all inverses are defined after finite extension with unit denominators. Only the indicated truncated orders are reduced modulo 19. Nonzero minors therefore give the maximal ranks (3) at the characteristic-zero lift. The construction solves with those lifted matrices in characteristic zero. It does not infer a vanishing identity from a reduction modulo 19.
