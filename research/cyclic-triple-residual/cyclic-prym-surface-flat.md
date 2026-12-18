# A constant map through two derivatives

**Finite-order construction over $\mathbb C$, for review.** Take the [original line](cyclic-prym-line.md) with local equation $7F_{5/7}-tS$ about $t=0$. Take also the resolved cyclic surfaces
$$
 \lambda_i=i^{21}\xi^{21}+i^{-21}\quad(i=1,2,3),\qquad
 G=\prod_{i=1}^3(U-\lambda_i),\qquad g=(\xi-1-t)^{42}-5^{42},\qquad
 h^6=\frac{G}{Ug}.                                                      \tag{1}
$$
All the motion is a translation. This is a twist of the [surface of the four lifts](cyclic-prym-four-lifts.md#a-compact-surface-and-polynomial-weights). After taking $h_*=g^{1/6}h$, its weights $p\,d\xi\wedge dU/(Ugh)$ use the factor $p g^{-5/6}$ with the old differential $dU/(Uh_*)$.

There are **constant** injections in flat coordinates from both twisted protected signs into the corresponding surface signs, preserving the mutual pairing, which preserve the moving Hodge filtrations modulo $t^3$. This goes beyond [matching the Higgs arrows](cyclic-prym-surface-higgs.md). It compares filtrations at the level of second Taylor coefficients. It uses a different surface. There is also a sharp limit for (1). A split matching modulo $t^4$ is impossible, already by the span of the top derivatives.

The maps here are over complex vector spaces, without reality or Betti rationality conditions. A finite jet does not prove any geometric correspondence or an exact relation in the [wave equation](cyclic-prym-wave.md#the-moving-term). The residue connection below applies at all orders. Prepared with OpenAI Codex assistance.

## Reducing a pair of filtrations to two injections

For one sign write the three dimensions as $(e,w,b)$. In flat coordinates let $E(t)$ be an $e$-column frame of the top filtration space and $F(t)$ a $b$-row frame annihilating the middle filtration space. Thus $F$ is a frame of the opposite top via the pairing. Horizontality gives
$$
                      FE=FE'=F'E=0
$$
where here primes denote derivatives. Write $E_j,F_j$ for ordinary Taylor coefficients, including factorial denominators. Set
$$
 V_0=\operatorname{im}E_0,\quad V_1=V_0+\operatorname{im}E_1,\qquad
 Y=-F_1E_1,\quad P=\ker Y .
$$
Suppose $\dim V_1=2e$ and $Y$ is onto. In particular $V_1\subset\ker F_0$. We use the two maps
$$
 \begin{aligned}
 d_P &: P\longrightarrow \ker F_0/V_1,\qquad v\longmapsto E_2v\bmod V_1,\\
 c_P &: P\longrightarrow\mathbb C^b,\qquad
           v\longmapsto (F_1E_2+2F_2E_1)v .                            \tag{2}
 \end{aligned}
$$
Indeed $2F_0 E_2=Y$ and $F_1E_2+2F_2E_1=-3F_3E_0$. These identities also show that frame changes act naturally on (2). For example changes in $F_3$ from lower coefficients vanish against $E_0 P$.

**Normal form.** When both maps in (2) are injective, the filtered jet modulo $t^3$ is determined up to constant change of basis by the dimensions. Moreover a pair of such jets admits a split inclusion if the three numbers
$$
                       p=e-b,\qquad b-p,\qquad u-p,\quad u=w-e         \tag{3}
$$
for the source are bounded by those for the target in the indicated order.

To prove this, normalize the frames in three fixed blocks as
$$
         E=(1,D,H)^t,\qquad F=(-K,-L,1)
$$
where the first expression means vertical stacking. The four varying blocks vanish at zero. Then $H'=L D'$ and $K'=-L'D$. Write $D_1=M$, $L_1=N$ so that $NM=Y$. Identify the first block with $B\oplus P$ and the middle with $B\oplus P\oplus U_0$ where $B=\mathbb C^b$ and $\dim U_0=u$. We can take $M$ to be inclusion and $N$ projection onto $B$. We have $H_2=Y/2,K_2=-Y/2$. An upper triangular constant change
$$
             \begin{pmatrix}1&a&0\\0&1&f\\0&0&1\end{pmatrix}
$$
followed by frame normalization adds
$$
              \tfrac12 fY-MaM\quad\text{to }D_2,\qquad
              \tfrac12 Ya-NfN\quad\text{to }L_2 .
$$
On the two $B$-to-$B$ blocks the coefficient matrix has diagonal $-1$ and off-diagonal $1/2$, hence is invertible. Use the $P$ row of $a$ to kill the $P$ row of $D_2$, the $U_0$ row of $f$ to kill its $B$-to-$U_0$ block, and the $B$ row of $a$ on $P,U_0$ to kill $D_2$ from $P$ to $B$ and $L_2$ on $U_0$. What remains is $d_P$ from $P$ to $U_0$ and $-c_P/2$ from $P$ to $B$. Independent bases in $U_0,B$ now put both in inclusion form. Splitting off matching basis vectors proves (3). Dualizing the retraction gives the pairing-preserving inclusion on the other sign.

The [replay](cyclic_prym_surface_flat.py) proves the following ranks using the formulas below.

| Family | $(e,w,b)$ | $\dim V_1$ | $\operatorname{rank}Y$ | $\operatorname{rank}d_P$ | $\operatorname{rank}c_P$ | (3) |
|---|---|---:|---:|---:|---:|---|
| Protected | $(41,119,26)$ | 82 | 26 | 15 | 15 | $(15,11,63)$ |
| Surface | $(61,144,41)$ | 122 | 41 | 20 | 20 | $(20,21,63)$ |

This proves the claimed construction once the matrices are identified.

## Derivatives on the protected line

Use the same character and box monomials as in the [three-direction calculation](cyclic-prym-surface-higgs.md#two-arrows). Use the frame with columns
$$
          j!\operatorname{Res}\frac{m\,\Omega}{(7F_{5/7}-tS)^{j+1}},
                     \qquad \deg m=6j,\qquad j=1,2,3.
$$
Here $\Omega$ is the projective volume numerator. Write the derivative of this frame as the frame times
$$
        A=\begin{pmatrix}H&*&*\\ M&J&*\\0&N&*\end{pmatrix}.
$$
Use the first columns for $E$ and last rows of the inverse frame for $F$. Thus $Y=NM$. Twice $d_P$ uses the restriction of $\dot M+JM$ modulo the columns of $M$. Twice $c_P$ uses
$$
                   N(MH+JM-\dot M)-2\dot N M                           \tag{4}
$$
on $P$. Indeed $2E_2$ uses the first columns of $A^2+\dot A$, while $2F_2$ uses the last rows of $A^2-\dot A$. Terms with right factor $NM$ vanish on $P$.

For $M,N$ multiply by $S$ and project in the Jacobian ring. For a relation given by a monomial $q$ times the $i$th partial of $7F_{5/7}$, reduction by one pole order uses $\partial_i q$ in the factorial frame. Project this in the next lower degree to get the rule for $H,J$. For $\dot M,\dot N$ differentiate the top projection, whose values on the box are constant. Its value on the same relation is the projection of $q\partial_i S$. All used reduction equations are checked also on the unused partial multiples.

## Surface cohomology over the base line

Put $d=21$ and $\lambda_0=0$. Work on the ruled surface compactifying $\mathcal O(d)$ with infinity section $I$ and fiber class $f$. In addition to $I$ and the four graphs, the branch locus has $2d$ vertical fibers. The six differences and $g$ have simple, mutually disjoint finite roots near $t=0$, as checked at zero by reduction. The branch divisor has normal crossings. Take a simultaneous resolution as in the [crossing calculation](cyclic-prym-surface-higgs.md#the-crossing-calculation). Use the signs of $h$ and $1/h$. The function eigensheaves now have classes $-2I-3df$ and $-3I-3df$, from the integral parts of the two signed divisors divided by six. Multiplying by the log canonical bundle gives top frames
$$
  h(q_0+Uq_1)\,\frac{d\xi\wedge dU}{G},\qquad
                p\,\frac{d\xi\wedge dU}{Ugh},
 \qquad \deg q_0,\deg p\le 2d-2,\quad \deg q_1\le d-2.                 \tag{5}
$$

Remove from the base the $8d$ points $z$ above which a pair of graphs meets or $g$ vanishes. On the remaining base the signed relative $H^1$ of the smooth curves has frame
$$
              e_i^\pm=h^{\pm1}\frac{dU}{U-\lambda_i},\quad i=1,2,3 .
$$
Indeed there are five punctures on the fiber line, with all five local characters nontrivial. Partial fractions modulo exacts give these three classes, with $e_0^\pm=\sum e_i^\pm$. The residues of the rank-one connection in $U$ at the three nonzero graphs, zero and infinity are $\pm(1,1,1,-1,-2)/6$. This also gives the relative pairing, up to a common scalar, as
$$
                  H=2\,\mathrm{Id}-{\bf 1}{\bf 1}^t,\qquad
                            {\bf 1}=(1,1,1)^t .
$$
In fact, pair logarithmic residues by dividing by the rank-one connection residue at each puncture and summing. The three nonzero graphs give the diagonal and infinity gives the all-ones term. This rule follows by using local primitives for one of the two forms.

In the plus frame the connection matrix is $\sum_z R_z\,d\log(\xi-z)$ including motion in $t$. The minus frame uses its negative. Write $a_i$ for the $i$th standard column. Then
$$
  6R_z=\begin{cases}
      (a_i-a_j)(a_i-a_j)^t &\lambda_i=\lambda_j,\quad 1\le i<j,\\
      ({\bf 1}-a_j)a_j^t &\lambda_j=0,\quad j>0,\\
      -\mathrm{Id}& g=0 .
  \end{cases}                                                          \tag{6}
$$
Indeed differentiating $e_i^+$ gives, modulo relative exacts,
$$
       \sum_{j\ne i}\alpha_j(e_i^+-e_j^+)\,d\log(\lambda_i-\lambda_j)
                           -e_i^+\,d\log g/6
$$
with $\alpha_0=-1/6,\ \alpha_j=1/6$ for $j=1,2,3$. The leading coefficients are fixed. At base infinity use the rescaled fiber coordinate. The relative frame is regular there and $\sum R_z=0$.

**Parabolic description.** In each sign the compact surface $H^2$ identifies with
$$
        \frac{\{(v_z): v_z\in\operatorname{im} R_z,\quad\sum v_z=0\}}
             {\{(R_z c)_z:c\in\mathbb C^3\}},                         \tag{7}
$$
using representatives $\sum v_z\,d\xi/(\xi-z)$. Here is a dimension and restriction argument.

* Deleting the special fibers injects the signed $H^2$ into that of the open surface. The kernel is generated by fiber components, all stable under the deck group. At a graph collision the cover of the remaining fiber is connected by a simple branch exponent, and at a vertical branch the fiber is totally ramified. At every crossing one exponent is a unit modulo six, with one point in the normalization, and the resolving components are stable under torus translation.
* On this open surface the Leray sequence identifies signed $H^2$ with $H^1$ of the base with the displayed rank-three coefficients. There are no signed $H^0,H^2$ on a smooth fiber. The signed surface $H^1$ vanishes since it injects on deletion and there are no invariant sections, by the scalar monodromy at a root of $g$. The compact signed $H^2$ therefore has dimension $12d-6$ by Euler characteristic. Indeed the branch complement in the ruled surface has Euler characteristic $6d-6+3(2d)$, and the boundary contributes zero in these characters.
* A class extending across a special fiber restricts to zero on the corresponding punctured disk with these coefficients. This follows by proper base change on a small disk, since $H^2$ of the special fiber has trivial deck action. On the punctured base the de Rham classes are logarithmic forms modulo derivatives of constant sections in the chosen frame. To see this, the residues have no nonzero integral eigenvalues. The logarithmic complex computes the local cohomology by eliminating all nonconstant Laurent powers, and globally its two bundles are sums of $\mathcal O$ and $\mathcal O(8d-2)$ with vanishing $H^1$. Local triviality of a class means the residue lies in $\operatorname{im}R_z$. This gives (7). Its dimension is $6d+3(2d)-3-3=12d-6$, since any scalar residue block is invertible. This proves equality and gives the middle dimension 144 by (5).

For a minus array $w$ and a plus array $v$ the pairing, up to overall normalization, is
$$
                       \sum_z w_z^t H R_z^\sharp v_z,                 \tag{8}
$$
where $R_z R_z^\sharp$ is the identity on the image. This is the local primitive formula again. A primitive near $z$ has constant term a preimage of $v_z$. Pairing with the other form and summing the residues computes the compact pairing by excision. The choice of preimage disappears since $H R_z=R_z^t H$, and (7) kills constant-section ambiguities.

## Transport to every order

Set $\sigma=1,-1$ for the two signs. For (7) the parameter connection takes the form
$$
        (\nabla_t v)_z=\dot v_z+
          \sigma\sum_{y\ne z}\frac{\dot z-\dot y}{z-y}
                            (R_y v_z-R_z v_y).                         \tag{9}
$$
In fact take the logarithmic lift $\sum v_z\,d\log(\xi-z)$ and differentiate with the connection (6). Partial fractions give (9), with the double poles cancelled. It descends on (7), also directly since only scalar residues move.

For the plus forms (5) the only nonzero residues occur at $\lambda_i=\lambda_j$ with $i,j>0$. With $\ell$ the remaining index they are
$$
       (a_i-a_j)
        \frac{q_0(z)+\lambda_i(z)q_1(z)}
             {(\lambda_i'-\lambda_j')(z)(\lambda_i-\lambda_\ell)(z)}.
$$
This is partial fraction expansion in $U$ and then in $\xi$. For the minus forms they occur at roots of $g$ and equal $\mathbf 1 p(z)/g'(z)$, where the primes in these formulas differentiate in $\xi$. Use powers of $\xi-1-t$ as the basis for $p$. Both initial arrays are now constant in these coordinates.

In (9) write $A$ for the connection term including the sign. If $X$ is such a constant array, its first three flat derivatives are
$$
           AX,\qquad (A'+A^2)X,\qquad
                       (A''+A'A+2AA'+A^3)X.
$$
A scalar $u=(\dot z-\dot y)/(z-y)$ has derivatives $-u^2,2u^3$ here. This computes (2) using (8). In particular the ranks in the table are ranks of algebraic matrices. Reduction is legitimate at primes where all roots split simply and stay distinct, as one can lift the labeled roots locally at the prime. The replay uses 2311 and 3109. Every rank used for the construction reaches the elementary size bound after the previous ranks have been fixed, so the lower bounds from reduction prove equality in characteristic zero.

## A limit on splitting

The same computation gives
$$
                \dim\sum_{j=0}^3\operatorname{im} E_j^{\rm surface}
                              =244=4\cdot61.
$$
If a split inclusion preserved the filtrations modulo $t^4$, this span would lie in the sum of the constant complement of dimension $246-186=60$ and the image of the corresponding protected span of dimension at most $4\cdot41=164$. This contradicts $244>224$. Inclusions on the two signs preserving the mutual pairing would give such a retraction by duality. This limit applies to (1). In using other surfaces one can plan the allowed size of the derivative span in advance. In particular, if four full top frames are independent on the proposed surface, one needs at least $186-4\cdot41=22$ dimensions left after taking their span.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_surface_flat.py"
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint. At each prime expect `(61, 122, 41, 20, 142, 20)` with third span 244, and `(41, 26, 15, 56, 15)`. These include the ranks after adjoining the columns for $d_P$ to the preceding columns. For the sextic only the middle block is needed there. The script verifies the residue and pairing identities through the third derivatives on the surface and the partial reductions on the sextic. The geometric interpretation and normal form are for review.
