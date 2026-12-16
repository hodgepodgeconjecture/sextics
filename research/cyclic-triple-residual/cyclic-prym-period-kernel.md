# One normal test and the full kernel at Fermat

**Sufficient criterion and rigidity result for review.** On the Fermat fourfold $X_0$ impose the [Hilbert open and wedge hypotheses](cyclic-prym-obstruction.md#the-test). Write $S$ for the sum of the six mixed monomials in the [original pencil](cyclic-prym-line.md), each with coefficient one, and $A=u^3x^3$. For the general smooth member $C$ of the curve family put
$$
              J_C=\operatorname{im}\big[H^0(N_{C/\mathbb P^5})
                                 \to H^0(\mathcal O_C(6))\big].
$$
It suffices to find such a family with
$$
                   \boxed{S|_C\in J_C,\qquad A|_C\notin J_C.}        \tag{1}
$$
This uses just **one vanishing direction**, the velocity of the original pencil. Every successful family of this kind would have cylinder rank **208 or 344** on $H^{3,1}(X_0)$ and would move even over a larger family than the original pencil. No nonidentity automorphism of $X_0$ could preserve each general curve setwise.

The hypotheses are essential to the argument. The parameter open $U$ must be smooth as an open of the Hilbert scheme, with a smooth projective compactification $B$ for which $B\setminus U$ has codimension at least two. The general curve is smooth and connected, and $\bigwedge^2 H^0(N)\to H^0(\bigwedge^2 N)$ must be onto for its normal bundle $N$ in $X_0$. An isolated tangent calculation, a whole component of the reduced scheme in the presence of nilpotents, or a parameter space with unexamined boundary divisors does not establish these conditions.

This note and the [Python](cyclic_prym_period_kernel.py) and [C++](cyclic_prym_period_kernel.cpp) replays were prepared with OpenAI Codex assistance. They do not supply a family satisfying (1).

## From a first-order kernel to triple products

Write $P\colon H^4(X_0)\to H^2(B)$ for the cylinder defined using closure of the universal cycle. In the Fermat Jacobian ring
$$
                    R=\mathbb C[u,v,T,x,y,w]/(u^5,v^5,T^5,x^5,y^5,w^5)
$$
let $L\subset R_6$ be the kernel of $P$ on $H^{3,1}$. The identification uses the degree-six residue frame. By the [trace formula](../../docs/03-geometric-support.md#two-forms-on-curve-families) and wedge surjectivity, membership of a sextic class in $L$ is equivalent to membership of its restriction in $J_C$ at a general curve. A finite list of fixed directions can be tested on a common dense open. In particular a basis of $L$ vanishes there. The kernel at a single curve may be larger than $L$. Take the symbols
$$
              [D]_F=i!\operatorname{Res}(D\Omega/F^{i+1})
                              \quad(\deg D=6i)
$$
with the ambient projective volume numerator $\Omega$. At $F_0$ all box labels are pure by their diagonal characters.

Here is a consequence of the [variational proof](cyclic-prym-variational-ext.md). Take **any** polynomial deformation $F(t)$ of $F_0$ through smooth sextics near zero. In flat coordinates let $v_j$ be the order-$j$ Taylor coefficient of $[1]_{F(t)}$. If the central $(3,1)$ projections of $v_1,\ldots,v_n$ lie in $L$, then
$$
                  P\big(v_j^{1,3}\big)=0\quad(1\le j\le n).          \tag{2}
$$
Indeed the induction in that proof gives smoothness of the relative Hilbert scheme along $U$ through order $n$, since each step only uses the corresponding coefficient. Taking the smooth jets **through** order $n$ in the [fiber integral calculation](cyclic-prym-variational-ext.md#identifying-the-cohomology-class) gives vanishing through order $n$ of the integrated forms on the smooth-curve open. Thus $P(v_j)$ restricts to zero there. The kernel of restriction on $H^2(B)$ consists of divisor classes, giving (2) by taking type $(0,2)$.

For any $D\in L$, choose box sextics $E,G$ in the deformation
$$
                           F_0-tD-t^2E-t^3G
$$
so that $v_2^{3,1}=v_3^{3,1}=0$. Indeed the coefficients in flat coordinates are
$$
         v_1=[D],\quad v_2=[E]+\tfrac12[D^2],\quad
         v_3=[G]+[DE]+\tfrac16[D^3]
$$
at Fermat, by differentiating the residue. Thus one can choose $E$ and then $G$ by the isomorphism $R_6\simeq H^{3,1}$. No invariance is required of this auxiliary deformation. Only the degree-18 box terms of $D^3$ contribute to $v_3^{1,3}$. By (2) and polarization in $D$, the cylinder kills the class in $H^{1,3}$ of every product of three elements of $L$ in $R$.

Conjugation in Betti cohomology induces an antilinear bijection $J\colon R_{18}\to R_6$. It sends each box monomial $z^b$ to a **nonzero scalar** times $z^{\mathbf4-b}$, where $\mathbf4=(4,4,4,4,4,4)$. Indeed the full diagonal group acts by the character of $b+\mathbf1$, and the opposite character occurs just there. The constants need not be known. Since the cylinder is real we have shown
$$
                         J(L\cdot L\cdot L)\subset L.                \tag{3}
$$

## A single velocity forces 82 directions

Use the weights
$$
 \begin{aligned}
   w(b)&=(b_T\bmod3,\ b_u-b_w\bmod3,\ b_x+b_y+b_w\bmod2),\\
   k(b)&=2b_u+3b_x+3b_y+b_w\bmod6.
 \end{aligned}
$$
These are **numerator** weights. Thus $k=0$ means invariance under the order-six group $K$, and $w=0$ additionally imposes invariance under rotation of $T$. Suppose $S\in L$.

### Correcting the higher coefficients

Take $F(t)=F_0-\sum_{n=1}^{28} t^n G_n$ with $G_1=S$. As above, uniquely choose the higher box sextics so that $v_n^{3,1}=0$ for $2\le n\le28$. All $G_n$ have weight $w=0$ by induction using the equivariance of periods. We compute that
$$
        v_3^{1,3},\ldots,v_{28}^{1,3}\quad\text{span the 26-dimensional
          degree-18 box sector of weight }w=0.                        \tag{4}
$$
By (2) and conjugation all 26 box sextics of weight $(1,0,0)$ therefore belong to $L$. Denote their set by $Q$.

For the verification of (4), let $g_b(t)$ be the coefficient of $z^b$ in $\sum t^n G_n$, for the 41 labels of weight zero in degree six. Use $R_a(t)=[z^a]_{F(t)}$ projected in flat coordinates onto the **central** types $(3,1)$ and $(1,3)$, in the indicated sector. It is a vector with $41+26$ entries. For a box label use
$$
                 R_a'(t)=\sum_b g_b'(t)R_{a+b}(t).                    \tag{5}
$$
For any $i$ with $a_i\ge5$ use
$$
          6R_a(t)=(a_i-5)R_{a-6e_i}(t)
                   +\sum_{b_i>0} b_i g_b(t) R_{a-6e_i+b}(t).         \tag{6}
$$
Omit the first term for $a_i=5$. These are the [connection and gradient reduction identities](cyclic-two-parameter-simplicity.md#connection-and-reduction-at-fermat), the second applied to $z^{a-5e_i}\partial_i F(t)$ in factorial normalization. Degree 24 suffices, as the last box labels of weight zero occur in degree 18. The replay uses all 10,942 nonnegative exponent vectors of weight zero in degrees $0,6,12,18,24$.

Initialize the box entries at order zero by the two indicated identity blocks, taking all other box entries zero. At each positive order $n$ first apply (5) at $a=0$, using $G_n=0$ provisionally for $n\ge2$. Adding $G_n$ changes just the first 41 coordinates of this result by its coefficient vector. Set them to zero by choosing its negative correction, then use the resulting $G_n$ in all other rows of (5). Compute nonbox symbols at each order, including zero, from (6) by increasing degree. Only its strictly lower degree term uses the same Taylor order, since every $g_b(0)=0$.

In lexicographic order of the degree-18 labels, the determinants of the 26 rows of (4) are **88 modulo 101** and **1 modulo 109**. The only divisions in (5) and (6) are by orders through 28 and by six. These nonzero determinants certify the rank over characteristic zero. The two choices of first or last admissible axis in (6) give identical velocity and volume coefficients. The replay also checks the volume directly through order six by expanding powers of $\sum t^n G_n$ divided by the corresponding factorials and applying the Fermat exponent formula.

### Closing under products

For two elements of $Q$ multiply their product by the original six-term $S$ in $R$. Keep cases where a single monomial survives. Taking complements as in (3) gives **14** of the 15 sextics of weight $(2,0,0)$, all except $T^2y^4$. Adjoin them to $Q$. Next adjoin complements of all surviving triple products of known monomials, twice. The successive sizes are
$$
                                 40,\ 74,\ 82 .
$$
This finite check gives every box sextic of weight $k=0$. Write $U_0$ for their set. In particular $S\in L$ already implies all 41 vanishings in the [deformation test](cyclic-prym-obstruction.md). The converse follows by linearity.

## Classifying the entire kernel

We must allow arbitrary linear combinations in $L$. For every exponent $h$ of a nonzero product of two elements of $U_0$ there is a map on $R_6$
$$
                            T_h(c)=J(z^h c).
$$
There are 307 such exponents. Each map preserves $L$ by (3). On a basis monomial $z^a$ it is zero unless $a+h\le\mathbf4$ coordinatewise, in which case it gives a nonzero multiple of $z^{\mathbf4-a-h}$. Thus $T_h^2$ is **linear and diagonal**, nonzero exactly on those coordinates where the first map is nonzero. Polynomial interpolation on its finite spectrum shows that the coordinate projection onto this support preserves $L$. This does not assume equal diagonal constants.

For a label $a$ record the set of $h$ for which $a+h\le\mathbf4$. Projection onto any class with a specified set preserves $L$, by composing the preceding projections and their complements. The 426 labels give 416 singleton classes and five classes of size two. Each label has at least one image under some $T_h$ in a singleton class. Hence if $c\in L$ has a nonzero entry at $a$, one can apply $T_h$ for such an image, project to the singleton and apply $T_h$ again. The surviving term has no cancellation since the map is injective on its supported coordinates. Thus $z^a\in L$. This proves that $L$ is a coordinate space.

Join two labels when one is an image of the other by some $T_h$ up to scalar. The replay finds four connected components. Each must be included or omitted in full.
$$
\begin{array}{c|rrrr}
          k &0&1,5&2,4&3\\\hline
          \text{size}&82&128&136&80
\end{array}
$$
Testing (3) on the unions which include $U_0$ leaves precisely the following possibilities for the weights of $L$.
$$
                       \{0\},\quad\{0,3\},\quad\{0,2,4\},
                                     \quad\mathbb Z/6 .
$$
Here the list gives necessary possibilities only. The protected labels have $k=3$. Thus detection of $A$ is equivalent, under $S\in L$, to detection of **any** one of the 80 weight-three labels. If so $P$ is injective jointly on all 208 odd-parity numerator labels. Its rank is 344 or 208, and $h^{2,0}(B)$ is at least that rank.

In fact the relative Hilbert scheme is smooth along this open over the whole space of sextics invariant under $K$ if $L$ has weights $\{0\}$, and under parity alone if $L$ has weights $\{0,2,4\}$. For either group every flat derivative of the volume on an invariant line stays in the volume character, whose type $(3,1)$ consists of just those numerator weights. Use the [variational criterion](cyclic-prym-variational-ext.md) and the completed local argument on all lines in the [first-order test](cyclic-prym-obstruction.md#why-the-criterion-suffices). In particular (1) suffices by specialization in that test.

## No symmetry preserving each general curve

Suppose (1) holds. An automorphism $g$ of $X_0$ preserving each general curve setwise acts trivially after the cylinder on $H^{3,1}$. Indeed this holds on the smooth open by integration over the curves, and restriction detects holomorphic two-forms. Thus $g^*c-c\in L$ for every $c\in H^{3,1}$. As in the [elliptic calculation](cyclic-prym-elliptic-symmetry.md#the-symmetry-group), the Fermat automorphisms are monomial matrices with sixth-root entries modulo scalars. Since $L$ is supported only on even labels, $g$ fixes each odd label **with scalar one**. The 208 odd labels distinguish all six coordinate positions, so the permutation is trivial.

For a diagonal lift the characters are the rows $a+\mathbf1$ for these labels $a$. Their Smith factors are $1,1,1,1,2,12$, giving $2\cdot6$ elements in the common kernel modulo six. These are precisely the six scalars and their products with parity. Thus the only remaining possible nonidentity automorphism is parity $\tau$.

Parity fixes just two plane curves on $X_0$, so a general moving integral curve is not pointwise fixed. If preserved, its fixed points are isolated with tangent eigenvalue $-1$. The tangent trace on $X_0$ there is $1-3=-2$. Thus the trace on $N$ is $-1$ at any such point. The trace difference is
$$
             \operatorname{Tr}(\tau|H^0(N))-\operatorname{Tr}(\tau|H^1(N))
                    =-\tfrac12\# C^\tau\le0 .
$$
Indeed for the quotient $q\colon C\to C/\tau$, the two eigenbundles of $q_*N$ have equal rank three. Pulling the plus bundle back to $N$ gives a map with cokernel of length two at each fixed point and zero elsewhere. For the minus bundle the length is one. To see this, choose a parameter on which $\tau$ acts by negation and an eigenframe lifting the eigenbasis at the point by averaging. Each opposite-sign basis vector must then be multiplied by the parameter. The displayed equality follows by comparing degrees, dividing by two and using Riemann–Roch on the quotient.

But $H^0(N)$ is fixed since the automorphism acts trivially on an open of the smooth Hilbert component. By wedge surjectivity the action on $H^0(\bigwedge^2 N)$ is trivial as well. Equivariant adjunction gives $\bigwedge^2 N=N^\vee\otimes K_C\otimes K_{X_0}^{-1}|_C$, with the trivial line $K_{X_0}^{-1}$ carrying the sign of parity. Therefore $H^1(N)$ has only eigenvalue $-1$ by Serre duality. The left side is strictly positive, a contradiction. This concerns automorphisms preserving every general curve individually. An action moving the parameters remains possible.

## Replay

From the repository root use Python 3.10 or later, NumPy, SymPy, PyYAML and a C++17 compiler.
~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B research/cyclic-triple-residual/cyclic_prym_period_kernel.py
~~~
The replay checks the period coefficients, monomial closure, support projections and finite group counts. The Hodge and deformation arguments require mathematical review. The construction of the family and the certificate remain open.
