# How small can the two fields of a wedge be?

**Restriction for review.** Use $K=\mathbb C(R)$, the field of the spatial sextic in the [root calculation](cyclic-prym-root-lines.md). The frame field is an extension of $K$ by using the marked point $b$ in (2) of that calculation. Write $K_i/K$ for one of the 120 branches of the unframed line, and
$$
       B_i=K_i(a_i),\qquad a_i^6=1/(8748 C_i).
$$
Their degrees over $K$ are $120,720$. Choose the frame and the protected holomorphic top form $\Omega_i$ on it. Let $L_1,L_2$ be **any** finite extensions in the common algebraic closure of $K$. Write $d_j=[L_j:K]$ in increasing order. Say the pair contributes if there is a holomorphic one-form from one of the fields and a holomorphic two-form from the other, denoted by $\alpha,\theta$, such that
$$
                       \int \alpha\wedge\theta\wedge\bar\Omega_i\ne0  \tag{1}
$$
on a common smooth projective model of a finite extension carrying the three fields. Further extensions multiply the integral by their degree.

If $d_1<360$ and $d_2<720$, a contributing pair necessarily has
$$
      \boxed{\quad L_1=K_i(a_i^3),\qquad L_2=K_i(a_i^2),\qquad
                       (d_1,d_2)=(240,360).\quad}                     \tag{2}
$$
Thus a search with these degree bounds can be made entirely on the original frame. The two factors can be taken in the order-two and order-three characters of the cyclic group over $K_i$. We do not know if (2) contributes. The result gives **no lower bound on degrees over the frame field itself**.

By the [wedge criterion](cyclic-prym-wedge.md), a contribution suffices for existence of a protected certificate. Conversely in a proposed expression for $[\Omega_i]$ as a sum of wedges of closed algebraic one-forms and two-forms modulo an exact form, at least one of the field pairs must contribute, even if there are arbitrary poles. Indeed take smooth opens in models of the separate fields where the forms are regular. Pass to a common smooth projective model and a small open mapping to all those opens where the equality holds in cohomology. Apply strictness to the sum of the cup product maps from the separate opens as in the [bottom-weight argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles). Type $(3,0)$ comes from products of holomorphic forms on the original models of the pairs. Restriction of holomorphic top forms to the open is injective on cohomology. Pair with $\bar\Omega_i$ and use positivity.

Prepared with OpenAI Codex assistance. The [replay](cyclic_prym_root_lines.py) checks the integer bounds in addition to the monodromy inputs.

## What the compositum must remember

Use a finite Galois extension containing the two fields and the [full splitting field](cyclic-prym-root-lines.md#passage-to-geometric-monodromy). Its group $H$ surjects onto $G=\mu_6^{120}\rtimes S_{120}$. Write $\pi$ for the permutation quotient and $D=\ker\pi$ **in $H$**. Put $H_j=\operatorname{Gal}(-/L_j)$ and denote the kernel of the action on $H/H_j$ by $N_j$. These are the normal cores of $H_j$.

The conjugates of $\Omega_i$ are the 120 forms $\Omega_r$ from the different lines and their sixth-root multiples. Indeed the formula in the [root normalization](cyclic-prym-root-lines.md#recovering-the-selected-frame-and-the-volume) transforms by the inverse of the phase on $a_r$. The 120 are linearly independent by the independent phase characters and nonvanishing of $\Omega_i$. One can take all integrals on an equivariant smooth projective model.

Put $J=H_1\cap H_2$. By (1) the average of $\Omega_i$ over $J$ is nonzero. It is supported on the entire orbit of the letter $i$ under $\pi(J)$, of size $k$, since that orbit is transitive. An element fixing a letter in that orbit must preserve its coefficient, so must fix its phase. The average is a sum with coefficients differing only by sixth roots of unity. Its stabilizer in $H$ has index $6^k\binom{120}{k}$ by (1) of the root calculation. Thus
$$
                    6^k\binom{120}{k}\mid [H:J]\le d_1d_2.           \tag{3}
$$
For $k\ge2$ the minimum on the left is 257040, attained at two, and every larger $k$ gives more than $359\cdot719$. Under our bounds this would force $[H:J]=257040$. Then $d_1$ divides that number and $d_1\ge358$, impossible for both 358 and 359. Thus $J$ fixes $i$ and its phase. In particular
$$
                                B_i\subset L_1 L_2 .                  \tag{4}
$$

## The two separate actions

For $p=2,3$, use the quotient of $G$ with phase group $\mathbb F_p^{120}$ in additive notation. Write $U_p$ for its coordinate-sum-zero subspace.

**First**, $N_1\cap D$ maps onto at least $U_3$ in the phase group. Indeed any normal subgroup of $\mathbb F_3^{120}\rtimes S_{120}$ outside the scalar diagonal contains $U_3$ in its pure phases. A nonidentity permutation gives a difference of coordinate vectors by commuting with a coordinate shift. A nonscalar pure phase gives a nonzero multiple of a difference by commuting with a transposition. Conjugation supplies all differences. If the image of $N_1$ were contained in the diagonal, the permutation group on the $d_1$ cosets would surject onto the quotient by that diagonal. Its order would be divisible by $3^{119}120!$, whereas
$$
                        v_3(359!)=176<119+v_3(120!)=177 .
$$

**Second**, suppose $N_j\cap D$ contains all of $U_p$ in its image for one of the primes, and write $H_l$ for the other field subgroup. Then $H_l$ fixes the letter $i$ and $120p$ divides $d_l$. Here we only use $d_l<720$ and (4).

To prove this, $N_j\cap H_l$ is normal in $H_l$ and fixes $i$ with its phase. It therefore fixes each letter and phase in the $H_l$-orbit $I$ of $i$. Write $r=|I|$. If $\pi(N_j)$ is nontrivial it contains $A_{120}$ by normality. For $r\ge2$ the index of $N_j\cap H_l$ in $N_j$ is then at least $120\cdot119$, impossible. If $\pi(N_j)$ is trivial we have
$$
 d_l=[H:N_j H_l]\,[N_j:N_j\cap H_l]
              \ \ge\ \binom{120}{r}p^{\min(r,119)}.
$$
The first factor comes from preserving the subset $I$, the second from restricting $U_p$ to its coordinates. This too precludes $r\ge2$. Hence $H_l$ lies inside the letter stabilizer. Within that stabilizer the normal subgroup $N_j\cap D$ maps onto the order-$p$ phase at $i$ and its intersection with $H_l$ kills that phase. Factoring the index through $(N_j\cap D)H_l$ proves the divisibility.

Apply this with $j=1,p=3$. We obtain $d_2=360$ and the action on $H/H_2$ has 120 blocks of size three lying over the 120 letters.

**Third**, $D$ acts on each such block through a cyclic group of order three. For the block over $i$, take $N=N_1\cap D$. Its orbit of the coset $H_2$ has size at least three by the phase, hence fills the block. Its action there is the regular order-three action via the phase at $i$, since $N\cap H_2$ lies in the kernel of that phase and both have index three. Conjugation by $D$ preserves $N$ and the phase, so its image on this block centralizes a three-cycle. This proves the claim there, and all blocks are conjugate.

Consequently every cube of an element of $D$ is in $N_2$. Cubing preserves all mod-two phases. The second step with $j=2,p=2$ now gives $d_1=240$ and $H_1$ also fixes $i$. The two fields thus contain $K_i$ and have relative degrees two and three. By (4) their compositum equals $B_i$, and the unique intermediate fields of the cyclic extension give (2). In (1) only the phases whose product equals the primitive phase of $\Omega_i$ can pair, proving the assertion on characters.

## What to try at the smallest degrees

The quadratic extension in (2) orders the other two zeros of $Z$ on the marked line, since they are the roots of $1+C_i z^2$. The cubic extension adjoins a cube root of $C_i$. There is a test on $K_i$ for the remaining possibility. Write $w^6=C_i$ and let $\tau$ act by $w\mapsto\zeta w$ for a primitive sixth root. Then $\tau^*\Omega_i=\zeta\Omega_i$ by (3) of the root calculation.

In (2) it is necessary and sufficient to find a point on one of two elliptic twists over $K_i$ with the nonvanishing below. Use $E\colon y^2=x^3+1$ with origin at infinity, $\eta=dx/y$.

| Field for the one-form | Equation over $K_i$ | Point $e=(x,y)$ on $E$ over $B_i$ | Exponent $j$ on $e^*\eta$ |
|---|---|---|---|
| Quadratic | $C_i Y^2=X^3+1$ | $(X,w^3Y)$ | 3 |
| Cubic | $C_i Y^2=X^3+C_i$ | $(w^{-2}X,Y)$ | 4 |

On a smooth projective model of $B_i$ the requirement is
$$
                 [\Omega_i]\smile e^*[\bar\eta]\ne0
                                    \quad\text{in }H^1(\omega).     \tag{5}
$$
Resolve the maps if necessary. A point alone is insufficient. Indeed (5) supplies a holomorphic two-form by duality. Project it to exponent $1-j$, which keeps the pairing and descends to the other field in (2) by normalized trace.

Conversely, start with a nonzero pairing and take its one-form component of exponent $j$. The [weight-one recovery argument](cyclic-prym-wedge.md#recovering-a-map-on-the-same-threefold) gives an elliptic map with the same nonvanishing after projection to this exponent. More explicitly, for the contributing two-form the functional in (5) of the wedge note, evaluated on $\bar\gamma_0$, is nonzero on this eigenspace. Use invariant polarizations. The projected Hermitian adjoints of the spanning rational Hodge maps cannot all be killed by the functional, by positivity on that eigenspace. Choose one such rational adjoint and clear denominators to obtain a map $e_0$ to $E$. Here we use the [width calculation](cyclic-prym-wedge.md#a-width-argument-for-the-image) to supply the rational maps of type $(0,0)$.

Let $u_j$ be the group automorphism $(x,y)\mapsto(\zeta^{-2j}x,\zeta^{-3j}y)$ of $E$. The elliptic sum
$$
                     e=\sum_{n=0}^5 u_j^{-n} e_0\tau^n
$$
has differential six times the projected differential and satisfies $e\tau=u_j e$ as a map. The coordinates of such a nonconstant point give exactly the table. This proves the equivalence for the small pair. The case $d_1\ge360$ or $d_2\ge720$ is not classified by (2).
