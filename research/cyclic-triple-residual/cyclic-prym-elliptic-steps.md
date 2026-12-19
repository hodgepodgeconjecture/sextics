# Successive elliptic moves and a nonzero return of the differences

**Construction for review on the fixed member.** Starting at a fixed point, move on four elliptic curves, choosing a new weighted line through the current point after each move. At the endpoint choose a fifth line and translate its mark by any integral combination of the previous increments. On taking differences from the untranslated evaluation and pairing two differences, the full compact return on the protected pair is
$$
       \boxed{\displaystyle
               \sum_{i=1}^4 d_i m_i n_i\ \mathrm{Id}_V,
                      \qquad d_i>0.}                                 \tag{1}
$$
In particular all four moving terms survive in paired returns. A single difference paired with the untranslated map gives zero in this construction. The positive numbers are degrees of explicit generically finite maps. The argument includes the independent choices of frame.

With **three** preceding moves the corresponding differences have self-pairing zero. A nonzero difference in cohomology there would give a certificate. We give the exact criterion in (5). Formula (1) is a nonzero compact correspondence on $X$, and does not prove that any contribution survives in (5) or solves the [wave equation](cyclic-prym-wave.md#the-moving-term).

This uses the isotrivial elliptic curves credited to `benediamond` and the incidence calculation credited to `rbajaj5`. Compare the [simultaneous marks](cyclic-prym-simultaneous.md), the [degree and equality tests](cyclic-prym-degree.md), and the independent marking symmetries used by `kejace` in [Discussion 155](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20497988). Here the successive choices of line can refer to different points of the fourfold. Argument and [replay](cyclic_prym_elliptic_steps.py) prepared with OpenAI Codex assistance.

## Geometry of the steps

Work over $\mathbb C$. Use the [compact evaluation identity](cyclic-prym-frame-mark.md#the-compact-evaluation) on the graph of $e:B\times E\dashrightarrow X$. On a smooth projective source with a frame $r$ and mark $u$ generically in the evaluation open this gives
$$
       e(r,u)^*\gamma=c\, r^*\Omega\wedge u^*\bar\eta,\qquad
       \gamma=[T(2T^3+L)vx]_X,\qquad c\ne0 .                         \tag{2}
$$
Here $\Omega$ is the [holomorphic three-form of the frame](cyclic-prym-frame-product.md#compact-trace-of-the-same-quadratic) and $\eta$ a nonzero invariant differential on $E$. Resolve maps as needed. Formula (2) holds even for a map of smaller dimensional image. Indeed the map to the evaluation graph lifts after resolution on the source since it meets the good open generically. Use a fixed origin for the elliptic group law.

Start at a general point $x_0$ of $X$. Choose a frame $r_1$ and mark $q_1$ mapping to it. Go to $x_1=e(r_1,q_1+t_1)$ with $t_1$ free on $E$. Choose $(r_2,q_2)$ over $x_1$ and continue. In general
$$
       x_{i-1}=e(r_i,q_i),\qquad x_i=e(r_i,q_i+t_i).
$$
At each selection take the fiber product with the étale part of the framed evaluation. Use components through the simultaneous choices below with increments zero. These choices persist on an open of starting points by étaleness. Each new choice before the next free move is generically finite over the preceding parameter space. A smooth projective model after $j$ free moves and selection of the next frame has dimension $j$, with a generically finite dominant map to $E^j$ by the increments.

At zero increments the differential of $x_4$ in the four elliptic variables consists of the tangent vectors of the first four curves, up to individual nonzero factors. Indeed a move by zero is the identity even as its incoming point varies. The [witness below](#five-branches) supplies **five** curves such that any four tangent vectors are independent. Thus $x_4$ is dominant generically finite. On choosing $(r_5,q_5)$ over $x_4$, the functions
$$
                 (r_5,t_i):Y_4\dashrightarrow B\times E
                          \quad(1\le i\le4)
$$
are all dominant generically finite on the selected fourfold $Y_4$. In fact the kernel of $dr_5$ at the witness maps to the direction of the fifth curve. Its components in all four increment directions are nonzero. The same argument gives dominance of $r_4:Y_3\dashrightarrow B$ after three free moves, since the fourth direction is transverse to the first three. Use here the connected [frame cover](frame-cover-connectivity.md) and the [incidence component](incidence-irreducibility.md).

## Trace back to the fourfold

On $Y_4$ write
$$
 F_m=e\left(r_5,q_5+\sum_{i=1}^4[m_i]t_i\right),\qquad
 J_i=e(r_5,t_i).
$$
Use all independent re-framings of the five selected lines. More explicitly one can take the union of the images of the chosen component under the five frame groups, each component once, then resolve. Degrees and pushforwards sum over this union. The maps $J_i$ remain dominant on each transform, as a change of frame multiplies the increment by an automorphism of $E$ fixing the origin. Write $d_0=\deg F_0$ and $d_i=\deg J_i$. All five degrees are positive.

By (2) and additivity on $H^1(E)$,
$$
      F_m^*\gamma=F_0^*\gamma+\sum_i m_i J_i^*\gamma.                \tag{3}
$$
These five summands before scaling are mutually orthogonal for the Hermitian intersection pairing. Indeed change just the $i$-th frame, $1\le i\le4$, by the order-three rotation of the elliptic coordinate. Both its incoming and outgoing marks transform by the same automorphism. The increment transforms by its linear part, even if the automorphism includes a translation. All points $x_j$, subsequent frames and other increments are unchanged. Hence only $J_i^*\gamma$ acquires a nontrivial phase in (2). The sum of integral pairings over the chosen components is invariant under this operation. One can compute all pairings on a common equivariant resolution for the finite group or compare on common refinements.

Each of the five self-pairings is its degree times $\int_X\gamma\wedge\bar\gamma$, nonzero by primitivity and Hodge–Riemann. Therefore
$$
     \boxed{\displaystyle
         (F_n)_* F_m^*\big|_V
              =\left(d_0+\sum_i d_i n_i m_i\right)\mathrm{Id}_V .}    \tag{4}
$$
Indeed the [scalar correspondence calculation](cyclic-prym-degree.md#the-matrix-for-several-maps) makes the pairing with $\bar\gamma$ sufficient. The result on its sign is real rational, so the conjugate sign has the same scalar. All maps in a given pairing can be resolved together, giving an algebraic correspondence. Taking $m=n$ proves dominance and the degree formula for every $F_m$. Subtract the two unmoved terms and restore their common intersection to obtain (1), namely the action of $((F_n)_*-(F_0)_*)(F_m^*-F_0^*)$. In fact the five pullbacks by $F_0,J_1,\ldots,J_4$ give a direct sum of five copies of $V$ by the same calculation.

The return includes the full pushforward through the generically finite maps. A trace on just one moving sheet, or a choice of related phases without the frame sum, would not prove (4). The nonzero diagonal in (1) also means this pairing still sees a four-dimensional contribution.

## The three-dimensional term

On the model $Y_3$ with the fourth frame chosen, $x_3^*\gamma=0$. In fact $x_3=e(r_3,q_3+t_3)$ and $r_3$ depends only on two moves and finite choices. Its pullback of $\Omega$ is zero. Thus also $r_4^*\Omega\wedge q_4^*\bar\eta=0$ in cohomology by (2).

Allow a generically finite cover of $Y_3$ and use the same notation there. Take a morphism $s:Y_3\to E$ after resolution. On $Y_3\times E_t$ let
$$
                  G_{s,m}=e(r_4,q_4+s+[m]t),\qquad G=G_{0,1}.
$$
Then
$$
  G_{s,m}^*\gamma=mG^*\gamma+\operatorname{pr}_{Y_3}^* C_s,\qquad
  C_s=c\,r_4^*\Omega\wedge s^*\bar\eta\in H^{3,1}(Y_3).
$$
Here $G^*\gamma=c\,r_4^*\Omega\wedge\bar\eta_t$ has an elliptic leg. These identities are read on a common resolution, pulling the right sides from the product. Consequently $G_*G_{s,m}^*$ acts by $m\deg G$ on $V$. The extra term pairs to zero both with the first term and with itself by dimension. For $m=1$ this gives two maps of the same degree with the same return as $G_*G^*$.

The precise remaining test is
$$
   \boxed{\qquad C_s\ne0\quad\text{for some cover and }s .\qquad}     \tag{5}
$$
Indeed it is the pullback by $e(r_4,q_4+s)$, so sufficiency follows from the [single-support theorem](cyclic-prym-single.md) or the [equality test](cyclic-prym-degree.md). Conversely the [marked fiber criterion](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator) gives such data over a generically finite cover of $B$. Take a component of the compositum with the field of $Y_3$ over $B$. Nonvanishing persists by pullback and trace. The increments $t_1,t_2,t_3$ give concrete candidates already on $Y_3$. One can test any one by the relative two-form $r_4^*\Omega/dt_i$, using $dt_i$ for the pullback of $\eta$. The test is whether its relative class lies outside the span of its positive Gauss–Manin derivatives. Allowing arbitrary covers is essential to the necessity argument.

## Five branches

Use $v=1$ and the [spatial polynomial](cyclic-prym-elliptic-hessian.md#the-second-derivatives) $Z^2+LZ+M$ with $Z=T^3$. Modulo 13 use $P=(0,1,12,0,1)$ in spatial order $(u,v,x,y,w)$ and $T^3=6$. In each row substitute $P+\xi d$ for the spatial variables and $6+b\xi+c\xi^2+h\xi^3$ for $Z$.

| $d$ | $(b,c,h)$ |
|---|---|
| $(1,0,1,0,3)$ | $(12,8,5)$ |
| $(1,0,1,0,9)$ | $(9,11,11)$ |
| $(1,0,3,0,1)$ | $(1,8,11)$ |
| $(0,0,1,1,3)$ | $(4,4,6)$ |
| $(0,0,1,12,9)$ | $(4,4,6)$ |

All seven coefficients vanish and the cubic discriminants are units. One can work with each of these fixed cubics in place of the Fermat binary cubic since the change to the latter is constant and invertible after extending the field. The seven derivatives in the ten spatial frame entries have rank seven. For a basis of their kernel take the variations in the first column to form the three columns $V$. The five columns $P,V,d$ are independent. In the chart $v=1$ with $2T^3+L\ne0$ and $T\ne0$ the spatial coordinates are étale coordinates after dropping $v$. Thus evaluation with the elliptic mark is étale. Its mark covector is proportional to the last row of $[P,V,d]^{-1}$, since it vanishes along variations at fixed mark and evaluates nontrivially on $d$.

One may lift the starting point by fixing the spatial coordinates and lifting the simple $T$ root. Lift each fixed binary cubic with integral coefficients. Solve the seven equations in the frame entries together with the four spatial evaluation equations using the ten entries and the mark parameter near $\xi=0$. The Jacobian just checked is invertible. The cubic coordinate at the mark is determined by the same simple branch on the lift. This proves simultaneous lifting to characteristic zero and the rank assertions on a nonempty open there. The lifts at fixed starting point are algebraic since the systems are isolated there.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic_steps.py
~~~

Use Python 3.10 or later with python-flint 0.9. The script checks each polynomial identity and the two lists of minors, omitting one row at a time in order and dropping the $v$ column. The direction determinants are the ones needed for (1). The covector determinants also check independence of the simultaneous marks at these branches.

~~~text
Discriminants 9 4 4 3 3
Directions 1 2 1 1 12
Marks 12 11 12 6 7
~~~

In particular the fifth direction has coordinates $(1,11,1,12)$ in the first four, up to rescaling the tangent parameters. None is zero.
