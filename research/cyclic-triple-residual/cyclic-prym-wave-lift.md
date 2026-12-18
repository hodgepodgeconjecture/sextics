# A rational differential lift of the whole slope trace

**Theorem for review over the protected coefficient.** Take the [fifth-power graph](cyclic-prym-wave-fifth.md) for $\tau=1,2,3,4,5$ and the indicated sixth-root covers. The following construction works over $\mathbb Q(z,a)$.

For **any** four rational functions $m$ there are closed two-forms (4) on those five position fields, regular over the entire generic curves, whose summed odd evaluations $\mathcal E$ equal $m$. In fact there is a single matrix of **linear differential operators of order at most 24** giving such weights for all choices of $m$. Thus the full [slope trace](cyclic-prym-wave-fifth.md#the-slope-trace) can be prescribed by rational data. In particular the trace $s^3/(9(1+s^6))$ is realized, including parity. Neither a series extension in $z$ nor a search for denominators in the spatial variables is needed.

**Limitation.** These universal differential lifts have **zero cohomology class** over a sufficiently small open of the parameter surface. Thus the full slope trace can be nonzero on closed rational weights even when their Gysin contribution vanishes. Over compact models a nonzero slope trace would suffice. It is important to keep this distinction in seeking a solution of [equation (8)](cyclic-prym-wave.md#the-moving-term) for the [protected instance](../../data/cyclic-triple-residual/instance.rec).

The proof uses the periods of the moving curves to bound a rank from above and [finite calculations](cyclic_prym_wave_lift.py) for the reverse inequalities. The proof of exactness at the end applies to arbitrary finite-order lifts of this kind. Prepared with OpenAI Codex assistance.

## The operators to construct

Keep the notation of the [linear system](cyclic-prym-wave-fifth.md#closedness). The signs here use the mixed part of the contracted volume in the order
$$
              da\otimes v_z-dz\otimes v_a.
$$
Each $v_i$ here denotes a relative form via multiplication by $d\lambda/(M F_\rho)$. Use rational frames for the 60 effective tangent directions for each constant. We write $P_i b_i,N_i b_i$ for the coordinates in $\mathcal B$ of $v_z,v_a$, $L_i b_i$ for the four odd evaluations, and
$$
      \mathcal D_i b_i=\partial_z(P_i b_i)+\partial_a(N_i b_i)+C_i b_i       \tag{1}
$$
for the 55 coordinates of the closedness defect. Include the motion of the basis when computing $C_i$. The frame can be taken with $P_i=(1_{55},0)$. We claim there are operators $\Psi_i$ with
$$
                   \mathcal D_i\Psi_i=0,\qquad
                         \sum_{i=1}^5 L_i\Psi_i=1_4.                     \tag{2}
$$
In particular take $b_i=\Psi_i m$. For the two compact slope directions choose the odd coefficients from [formula (6)](cyclic-prym-wave-fifth.md#the-slope-trace). Its right side is independent of $\tau$, so the sum uses exactly the same normalization.

## The 105 period directions

This part works over $\mathbb C$ on a sufficiently small smooth open of the $z,a$ surface. Work first with one graph and suppress $i$. Let $Y$ be the smooth proper family obtained by normalizing the $M$-cover of the curve $\mathcal C$ of genus 50. Write $B_*$ for the corresponding $M$-cover of the $\lambda$ line alone. Use the pullback character $\chi$ of $1/M$ under sheet rotation. The trace kernel
$$
              \mathcal V=\ker\big(H^1(Y)_\chi\longrightarrow
                                           H^1(B_*)_\chi\big)
$$
is a flat summand since the trace after pullback is multiplication by six. We use fiber cohomology with its Gauss–Manin connection. Write $\mathcal F=F^1\mathcal V$.

The dimensions are
$$
 \begin{array}{c|rrr}
                       &H^1_\chi&H^{1,0}_\chi&H^{0,1}_\chi\\\hline
             Y         &110&59&51\\
             B_*       &5&4&1\\
             \mathcal V&105&55&50 .
 \end{array}                                                          \tag{3}
$$
Indeed the only branch points of the $M$-cover on $\mathcal C$ are the twelve over zero and infinity. Over $D_*$ the order of $M$ is two with no ramification. On the $\lambda$ line there are seven branch points, including the five roots of $q$. The character is faithful. Branch fibers have no contribution in this character, so the Euler characteristics are those of the punctured bases, by the rank-one local systems there. Degree zero and degree two vanish in the character. This gives the totals.

For relative holomorphic forms use $v\,d\lambda/(M F_\rho)$ on $\mathcal C$. The [chart orders](cyclic-prym-wave-fifth.md#a-space-of-regular-weights) identify the allowed $v$ with sections of
$$
                       \mathcal O_{\mathcal C}(14,4)(-2D_*).
$$
In detail, away from $\lambda=\infty$ one uses the usual adjunction generator in both ruling charts. The numerator needs two zeros at $D_*$. At zero the order five of $M$ on the cover is compensated exactly by $d\lambda$. At infinity replace $M$ by $M/\lambda^5$ and $F$ by $F/\lambda^{11}$, so the numerator transforms by $\lambda^{-14}$. These conditions are also necessary. The degree is 108, giving 59 sections. On $B_*$ the forms are polynomials of degree at most three times $d\lambda/M$, since the order of $M$ at the five other branch values on the cover is two and the ramification index is three. This proves (3). The 55-dimensional space $\mathcal B$ maps isomorphically to $\mathcal F$. Its numerators have $\rho$ degree at most four, so the trace vanishes by interpolation on the sextic. They inject since $F$ has degree six in $\rho$.

### Why first derivatives see the remaining 50

Denote the Kodaira–Spencer maps on this summand by
$$
              B_z,B_a\colon\mathcal F\longrightarrow\mathcal V/\mathcal F,
                        \qquad B_j(v)=\nabla_j v\bmod\mathcal F .
$$
Both are surjective. Here is a verification to ensure that the period count gives independent jets.

For the smooth family $\pi:Y\to S$ over the parameter open, restrict the absolute two-form sequence
$$
  0\longrightarrow\pi^*\Omega_S^2\longrightarrow\Omega_Y^2
       \longrightarrow\pi^*\Omega_S^1\otimes\Omega^1_{Y/S}\longrightarrow0
$$
to the generic fiber. A pair $v_z,v_a\in\mathcal F$ lifts as $da\otimes v_z-dz\otimes v_a$ precisely when
$$
                              B_z v_z+B_a v_a=0.                       \tag{4}
$$
Indeed the boundary map is exterior multiplication of the base factor with the Kodaira–Spencer boundary of a relative differential. This follows by wedging local lifts of that differential and taking their differences. The boundary of the relative differential is the connection modulo relative holomorphic forms. The trace summand is preserved. The lift in the character $\chi$ is unique since holomorphic functions on the complete fiber are constant.

We show **all** these lifts occur in [equation (4) of the graph](cyclic-prym-wave-fifth.md#a-space-of-regular-weights). On the function field, contract the volume to recover a tangent vector $v$ uniquely. Its coefficients descend to $\mathcal C$ by character. Its $z,a$ components have already been identified. The other components are as follows.

* Away from $D_*$ and $\lambda=0,\infty$ use the regular residue generator, including at $\rho=\infty$ by changing the vector coordinate. At $D_*$ use $\rho$ as local coordinate with the two base coordinates. Then $v_\rho$ must vanish to order at least two. The tangency equation with $F_\lambda$ a unit forces order at least four for $v_\lambda$ since $F_\rho,F_z,F_a$ vanish to order at least two.
* At zero and infinity of $\lambda$, use the local coordinate on the ruling, changing the trivializations at infinity as above. In this chart the coefficient without the ruling differential must have a zero downstairs before division by the local sixth root. Thus $v_\lambda$, as a section with two extra degrees in the first ruling from the tangent coordinate, vanishes on both fibers. Tangency determines a regular transformed $\rho$ component there since the fibers are separable.

Consequently $v_\rho$ is a section of $\mathcal O_{\mathcal C}(14,6)(-2D_*)$. This space has degree 130 and dimension 81. The space $\mathcal R$ gives all of it, since its 85 coefficients include the four multiples $G F$ in the kernel. For $v_\lambda$ the bundle before the vanishing conditions is $\mathcal O_{\mathcal C}(16,4)$. Divide by the section of degree two cutting out zero and infinity, and by $q$ with divisor $3D_*$. Thus $v_\lambda=\lambda q W$ in the affine chart, with
$$
             W\in H^0\big(\mathcal C,K_{\mathcal C}(-D_*)\big),
                      \qquad K_{\mathcal C}=\mathcal O_{\mathcal C}(9,4).
$$
This space has dimension $39+h^0(\mathcal O_{\mathcal C}(D_*))=40$. Indeed multiplying a section in the last count by $q$ gives a section of $\mathcal O_{\mathcal C}(5,0)$ vanishing at $D_*$. These sections before vanishing come from polynomials in $\lambda$ alone by the restriction sequence with kernel $\mathcal O(-6,-6)$ on the product. The five distinct roots force divisibility by $q$. Hence the 40-dimensional $\mathcal W$ gives all choices of $W$. Lifting the vector entries to these polynomials gives the required polynomial tangency by divisibility by $F$.

It follows from the [tangency rank](cyclic-prym-wave-fifth.md#why-the-linear-equations-are-soluble) that the space in (4) has dimension $64-4=60$. Its projections to the two copies of $\mathcal F$ are surjective. The replay below checks these ranks for all five constants. Thus the sum of the images of $B_z,B_a$ has dimension $110-60=50$, and the two images are equal by the projections. This proves the assertion.

### The homogeneous adjoint

In the stated coordinates let $j$ be the inclusion $\mathcal F\hookrightarrow\mathcal V$. Differentiating the absolute form (4) of the graph family gives
$$
       \nabla_z j(P b)+\nabla_a j(N b)=j(\mathcal D b).                \tag{5}
$$
For clarity, the mixed part is a relative one-form with a single base differential. Its connection derivative is represented by the two-base-factor part of the exterior derivative of a lift. This is the definition from the filtration by base differentials. The coefficient of that derivative was computed explicitly in [equation (7)](cyclic-prym-wave-fifth.md#closedness). It is holomorphic on the complete fibers and in the trace kernel.

Take a local flat linear functional on $\mathcal V$ and denote its evaluations on the frame $j$ by the column $w$. Pairing (5) with it, differentiating the evaluations and cancelling the coefficient derivatives gives
$$
                        -P^t w_z-N^t w_a+C^t w=0 .                     \tag{6}
$$
The subscripts here denote derivatives of $w$. The values $w,w_a$ at an ordinary point determine the functional, since $j$ and $\nabla_a j$ span by surjectivity of $B_a$. Thus for every nonnegative $n$, in the linear system from (6) and all derivatives of total order at most $n$, on the jets through $n+1$, **nullity is at least 105**. The bound holds on a complex open and therefore over the rational function field.

## The finite construction

In the five systems replace (6) by
$$
          -P_i^t (w_i)_z-N_i^t (w_i)_a+C_i^t w_i+L_i^t h=0              \tag{7}
$$
with a **common** column $h$ of length four. Use $n=24$. We show that the rows of this system and their derivatives through order $n$ span the 1300 coordinates of the full $n$-jet of $h$ over $\mathbb Q(z,a)$, treating all jet entries as independent variables.

Since $P_i=(1_{55},0)$, the first 55 equations eliminate all positive $z$ orders of $w_i$. One can work by increasing total order and then increasing $z$ order. This leaves 1430 auxiliary columns, from $55\cdot26$ pure $a$-jet entries, per curve. The five remaining equations give $5\binom{26}{2}=1625$ rows per curve. By (6) the auxiliary rank in each block is at most $1430-105=1325$.

Here are the checks at two ordinary specializations. Either suffices. The discriminant entries are the five leading coefficients for the smoothness check in the graph calculation.

| Prime | $(z,a)$ | Discriminants | Auxiliary rank per block | Rank on $h$ per block after elimination | Combined rank on $h$ |
|---|---|---|---|---|---|
| 1009 | $(8,1)$ | 130, 941, 907, 998, 387 | 1325 | 300 | 1300 |
| 1013 | $(13,7)$ | 917, 970, 44, 540, 97 | 1325 | 300 | 1300 |

For each block the [replay](cyclic_prym_wave_lift.py) verifies the geometric open conditions and tangent ranks, chooses a rational frame by minors, constructs its Taylor coefficients, and eliminates the auxiliary entries. The five groups of 300 relations on $h$ give the last column. The rank of the full reduced matrix at the specialization is therefore $5\cdot1325+1300$. Since all chosen denominators are units, this is a lower bound over the characteristic-zero function field. The auxiliary rank bound gives the reverse inequality, proving the claim about all 1300 entries.

In particular linear combinations of the prolonged equations give the four **order-zero** coordinates of $h$ independent of the $w_i$. Taking the same combinations of differential operators gives matrices $R_i$ of order at most 24 with
$$
           \sum_i R_i(\mathcal D_i^* w_i+L_i^t h)=h
$$
as an identity on arbitrary inputs. Each $w_i$ is independent. Take formal adjoints, with $\partial_j^*=-\partial_j$ and multiplication acting by transpose. This gives (2) with $\Psi_i=R_i^*$. The coefficients can be specified by linear solves on the jet matrices, without expanding the rational minors.

## Why this lift has zero cohomology class

Consider **any** such differential operator with $\mathcal D\Psi=0$, on one graph. The mixed part
$$
       \alpha=da\otimes j(P\Psi)-dz\otimes j(N\Psi)
$$
is an operator to $\mathcal V$-valued one-forms satisfying $\nabla\alpha=0$ by (5). There is a differential operator $G$ to $\mathcal V$ with $\alpha=\nabla G$. Indeed in order $r\ge1$, for each input column, its leading symbol $b_z\,dz+b_a\,da$ satisfies
$$
                            \xi_z b_a-\xi_a b_z=0 .
$$
Thus $(b_z,b_a)=(\xi_z,\xi_a)b$ with $b$ a polynomial symbol of degree $r-1$. Choose any operator with symbol $b$ and subtract its connection derivative, dropping the order. Flatness preserves the identity. In order zero the same symbol equation forces both coefficients to vanish.

For a rational input shrink to a smooth affine open of the parameter surface on which the coefficients and data are regular. In character $\chi$, fiber degrees zero and two vanish. Hence on this open the degree-two cohomology of the proper family in this character is identified by Leray with the first cohomology of the degree-one system. The mixed part computes the class there, by the same filtration as in (5). It is a connection derivative, so the form has zero class. In particular it restricts to zero on the smaller opens used for the moving Gysin terms. If the forms extended holomorphically to smooth projective models, vanishing on a dense open would force their holomorphic classes to vanish, since a kernel supported on a boundary in degree two has type $(1,1)$.

Thus a free differential lift permits **adjusting the rational trace without altering the open cohomology class**. It cannot create a nonzero compact input. The missing information concerns the class of a closed weight modulo connection derivatives, including how it extends over the spatial boundary. The rational trace by itself cannot detect this.

## Verification

~~~sh
d=research/cyclic-triple-residual
export OPENBLAS_NUM_THREADS=1
python3 -B "$d/cyclic_prym_wave_fifth.py"
python3 -B "$d/cyclic_prym_wave_lift.py"
python3 -B "$d/cyclic_prym_wave_lift.py" --second
~~~

Use Python 3.10 or later with python-flint 0.9 and NumPy. Allow about one GiB of working memory per run. The first lift run uses forward substitution. The second uses the transposed elimination, starting with the last five rows at each order and cancelling positive $z$ orders in reverse. Both compare the methods through order five. The rank and field linear algebra use the prime field. The geometry, rank bound and comparison with cohomology require review.

### Details of the replay

* The frame is computed by clearing $D^{12}(3z)^6$ in $F$, dividing back in the truncated Taylor ring and differentiating before truncating to order 24. Its pivot rows for $v_z$ and tangency are fixed at the center and used at every order. The remaining five coordinates are chosen by independence of the $v_a$ projections on $v_z=0$. Thus the 60 directions project independently to the mixed part. The $T^2$ basis derivatives enter $C_i$ even though derivatives of the coordinate vectors have been separated. All 60 columns are checked to give defects in $\mathcal B$ through order 24.
* Taylor entries are normalized by factorials. Only denominators prime to the chosen characteristic occur, including the small factorials implicit in the comparison with ordinary derivatives. No conclusion is drawn from a modular dimension drop alone.
* Array products use binary64 on integers with exact results. For the bounds here let $p\le1013$. Reduced factors have absolute value at most $p$. The frame convolution sums at most $325\cdot325$ products of two reduced factors before reduction. The adjoint contractions sum at most $2\cdot325\cdot60$ products with an extra factor at most 25. The final relation product sums 1625 products. Scalar series convolutions have at most 351 terms. In the polynomial shifts the unreduced factors $2k$, $\tau$, the derivative degrees and the binomial sums are bounded by $2p,5,15,70$ respectively. The shifts by $T$ and $q$ are reduced after each multiplication. In the defect the two parts of $W$ and of $v_\rho$ each sum at most two reduced arrays before differentiation. Including multiplication by the inverse of six, these estimates keep all intermediate integer sums and products below $2^{45}$. They lie in the exact integer range. Centered reduction subtracts an integral multiple of $p$. The quotient before rounding is at distance at least $1/(2p)$ from half-integers, larger than its binary64 rounding error at these bounds.
