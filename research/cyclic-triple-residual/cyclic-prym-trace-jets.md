# A degree bound from tracing two-forms

**Theorem for review on the [fixed fourfold](../../data/cyclic-triple-residual/instance.rec).** Let $D\subset X$ be an integral divisor in $|nH|$ with $H$ the hyperplane class. Use three forms $Q_0,Q_1,Q_2$ of the same degree $h>0$ for a map
$$
                          D\dashrightarrow\mathbb P^2.
$$
Assume their common zero scheme on $D$ is finite and curvilinear. Take the cover of the plane parametrizing the irreducible components of the geometric generic fiber, and let $B$ be its smooth projective model. If $p_g(B)\ge67$, then
$$
                                 n\ge\max(6h,8h-3).                              \tag{1}
$$
In particular this bound holds for a [contributing cylinder](cyclic-prym-intersections.md) of these components, even if the construction uses a further cover. Indeed the correspondence acts through $B$ on holomorphic two-forms by trace. After resolving the rational maps the cycles agree generically and terms over proper subsets of a parameter surface act by zero. Apply the [rank-67 theorem](cyclic-prym-single.md).

The important point is the size of a jet forced by 67 forms. A trace to a smooth three-dimensional germ gives a factor of order three. The orders of the independent trace conditions then give a local inequality valid at each branch, forcing order at least nine in the different. This addresses also the exceptional parameter planes of the [four-form argument](cyclic-prym-four-forms.md). It does not bound a construction using other two-forms on the total threefold. Prepared with OpenAI Codex assistance.

## The curve and its local equation

The intersection of $D$ with the three forms has positive length $6nh^3$. Over $K=\mathbb C(\rho,\sigma)$ the whole curve $C$ is given on $D$ by
$$
                   Q_1=\rho Q_0,\qquad Q_2=\sigma Q_0 .
$$
It is a complete intersection of dimension one, since a surface would meet $Q_0=0$ in positive dimension. Off the finite base this is the generic fiber of a dominant map from an integral variety. It is integral there and remains reduced geometrically in characteristic zero. There are no embedded points. The $r=[\mathbb C(B):K]$ geometric components $C_i$ are permuted transitively. Equivalently $\mathbb C(B)$ is the algebraic closure of $K$ inside $\mathbb C(D)$. Each component has degree
$$
                          a=6nh^2/r\ge2 .
$$
A line would give a surface of distinct lines, impossible by the [line theorem](cyclic-line-dimension.md). Write $g$ for the genus of the normalization of $C_i$ and $b$ for the number of points on that normalization over the base locus, so $b\ge1$. We prove
$$
                          2g-2\le (n-6h)a-b .                        \tag{2}
$$
This gives $n\ge6h$. The lower bound on genus below gives the other term in (1).

Fix a base point $P$ and trivialize the forms on an affine chart as $y_0,y_1,y_2$ using a common frame. The map to the three $y$ coordinates is a finite map of analytic germs by the isolated fiber. It is flat by Cohen–Macaulayness and has the following local algebra over $R=\mathbb C\{y_0,y_1,y_2\}$,
$$
                R[z]/(L),\qquad L(z,0)=z^m,\quad L\text{ monic of degree }m .
$$
Indeed the special fiber has algebra $\mathbb C[z]/(z^m)$ by curvilinearity. Lift the generator and use Nakayama and freeness on the powers through $m-1$. One may lift it by an algebraic local function. Work along $y=t(1,\rho,\sigma)$ with $t=y_0$. The resulting $L$ over $\overline K[[t]]$ is separable over the fraction field since the completed local curve is reduced, or by the nonzero discriminant of the finite germ. It factors as
$$
                  L=\prod_{i=1}^r L_i,\qquad L_i(z,0)=z^{m/r},
$$
grouping the branches of each $C_i$. In fact $P$ belongs to all components by transitivity, and the orders of $t$ on the branches sum to the same value for each component by the same transitivity. The polynomials can be obtained by grouping Puiseux roots. In particular $r\mid m$ at every base point.

## Traces on the finite germ

For $\theta\in H^0(B,\omega_B)$ write $\theta_i=\alpha_i\,d\rho\wedge d\sigma$ over the $r$ embeddings of the function field. If $\theta\ne0$ every $\alpha_i$ is nonzero. For every $k\ge0$ take the moment
$$
       M_k(t)=\sum_{i=1}^r \alpha_i
                  \sum_{L_i(\xi)=0}\xi^k .
$$
We claim
$$
 [t^j]M_k=0\quad(j<3),\qquad
 [t^j]M_k\in\mathbb C[\rho,\sigma]_{\le j-3}\quad(j\ge3).              \tag{3}
$$
For this use the rational map $D\dashrightarrow B$ given by the field inclusion. On a resolution of its graph pull back $\theta$ and multiply by $z^k$, then wedge with $dy_0/y_0$. Over the punctured $y$ space this form is holomorphic. Indeed we may use $dy_i/y_i$ wherever $y_i\ne0$, since the difference is logarithmic in a base ratio and wedges to zero against a two-form from $B$. The trace is a holomorphic three-form on the punctured smooth target. One can take representatives of the finite germs and use proper pushforward of top forms from the resolution. Equivalently check in codimension one on the normalization, where the trace of a regular top form is regular by the different formula. It extends over the origin by Hartogs.

Along the generic ray, $dy_0\wedge dy_1\wedge dy_2=t^2dt\wedge d\rho\wedge d\sigma$. On the dense open the coefficient before tracing is $z^k\alpha/y_0^3$, writing $\theta=\alpha\,d\rho\wedge d\sigma$ on $B$. The traced coefficient in this volume is $t^{-3}M_k(t)$. Indeed the rational map to $B$ has constant value on the generic component $C_i$ over $\overline K$. This gives precisely the indicated grouping of the conjugates in the trace. Taylor expansion of a regular germ proves (3).

## The local dimension inequality

Let $\nu(t)=1$ on the Puiseux field. For **any** root $\xi$ of $L$, put $s=\lfloor\nu(L_z(\xi))\rfloor$. Then
$$
                           p_g(B)\le\binom{s}{3}.                     \tag{4}
$$
In particular $\nu(L_z(\xi))\ge9$ in our problem since $\binom83=56<67$. The dimension estimate takes account of the orders at which independent trace conditions first occur.

For $0\le k<m$ and order $j\ge0$ take the row over $\overline K$ with entries $[t^j]\sum_{L_i(\xi')=0}(\xi')^k$ indexed by $i$. Let $V_j$ be the span through order $j$, with $d_j=\dim V_j$. Fix the index $i$ of the group containing $\xi$. If the coordinate row $\mathbf e_i\notin V_j$, then
$$
                             s\ge j+r-d_j.                           \tag{5}
$$
Indeed in the matrix of the rows through this order, column $i$ is in the span of the other columns. Choose a relation $\beta$ with $\beta_i=1$ supported on a set $I$ of size at most $d_j+1$. Thus the moments with these constant weights in place of the $\alpha_i$ vanish modulo $t^{j+1}$ for every $0\le k<m$.

Set $L_I=\prod_{\ell\in I}L_\ell$. Use the polynomial $L_I(Z)/(Z-\xi)$ in an indeterminate $Z$. Its coefficients have nonnegative valuation. The corresponding linear combination of these moments equals $L_I'(\xi)$ by evaluation, so $\nu(L_I'(\xi))\ge j+1$. Every omitted group has $\nu(L_\ell(\xi))\ge1$ since its monic polynomial agrees with $L_i$ modulo $t$. Thus
$$
              \nu(L_z(\xi))\ge j+1+r-|I|\ge j+r-d_j ,
$$
which proves (5).

Consequently $\mathbf e_i\in V_s$. Otherwise $d_s<r$ contradicts (5). Stop at the first $j_0\le s$ with $\mathbf e_i\in V_{j_0}$. Take a basis through this level by adding independent rows in order. For $1\le k\le j_0$ the number of selected rows of order at least $k$ is at most
$$
                       r-d_{k-1}\le s+1-k
$$
by (5). Each order-$j$ pairing with $(\alpha_i)$ costs zero scalar conditions to kill for $j<3$, and at most $\binom{j-1}2$ for $j\ge3$ by (3). Since the cost increases, the total cost is at most that of one row of each order from three through $s$. Equivalently, in descending order the $\ell$th positive-cost row has order at most $s+1-\ell$. The sum is $\binom{s}3$. But killing these pairings kills $\alpha_i$ and hence $\theta$. This proves (4).

## Dualizing differentials

The whole curve has $\omega_C=\mathcal O_C(n+2h)$ by adjunction on $X$. On the normalization of each component its pulled-back dualizing bundle contains the canonical bundle, by finite duality for normalization. Locally the inclusion is given by viewing ordinary regular differentials as dualizing differentials, with the conductor as the difference of the bundles.

At a point over $P$ let $e$ be the order of $t$. The local equation above gives a generator $dt/L_z$, up to a unit, of the dualizing bundle of the **whole** curve. This is plane residue for the completed equation, equally the monic different formula. Its order on the normalized branch is
$$
                          e-1-e\nu(L_z(\xi))\le-8e-1 .
$$
Thus the loss of degree on passing to the canonical bundle of the normalization is at least $8e+1$. Over all base points on this component the $e$ sum to $ha$, the degree cut by $Q_0$. There are no other zeros since $Q_1=\rho Q_0,\ Q_2=\sigma Q_0$. All further losses are nonnegative. Subtracting $8ha+b$ from $(n+2h)a$ proves (2).

## Motion at the base points

In fact
$$
                          (2h-4)a\le 2g-2 .                         \tag{6}
$$
Combined with (2) this gives $(n-8h+4)a\ge b>0$, proving (1). Resolve the rational map from $D$ to $B$, obtaining a smooth projective threefold with evaluation $f$ to $X$. The general fiber is the normalization of a generic component, by generic smoothness and the choice of the component field. On it the volume form of $X$ gives a nonzero map
$$
             T_{\widetilde C_i}\longrightarrow f^*\Omega_X^1
$$
up to a constant line. Indeed contract the volume with the images of a curve tangent and lifts of two independent base tangents. Adding vertical fields to the lifts changes nothing. The map is nonzero since the evaluation has generic rank three.

Every base point $P$ is singular on $D$. We have $r\ge2$ since the plane has no holomorphic two-forms. Thus $m\ge2$ and $L(0,t(1,\rho,\sigma))$ is divisible by $t^r$ by the factorization. There is no linear term in the local equation. Curvilinearity on the smooth fourfold now implies $dy_0,dy_1,dy_2$ are independent at $P$. Use them as part of a local coordinate system with a fourth coordinate vanishing at $P$.

After finite separable extension, mark a branch above $P$ and use a local fiber parameter $w$ vanishing on that section. The first three coordinates under evaluation are $(t,\rho t,\sigma t)$, with $w^e$ dividing $t$. The last coordinate vanishes along the section. Every three-row minor of the differential vanishes to order at least $2e$. Indeed differentiation along the base preserves these vanishing orders, and differentiation in $w$ lowers one by at most one. The least sum before lowering is $2e+1$. Thus the map of the tangent line vanishes on a divisor of degree at least $2ha$.

The bundle $T_X(4)$ is generated by global sections. In homogeneous coordinates use the vector fields $F_i\partial_j-F_j\partial_i$, which span the gradient kernel at each point and then its quotient by the radial vector, with the displayed twist. Some contraction therefore gives a nonzero map into $f^*\mathcal O_X(4)$ with at least the same zeros. Degrees give $2-2g+2ha\le4a$, proving (6).

## Scope of verification

The proof is geometric and uses the earlier line and rank results. The dimension bound (4) applies independently of the fixed-member arithmetic. The [exact replay](cyclic_prym_trace_jets.py) checks the numerical bounds and illustrates (3)–(4) on finite germs including a cyclic cover with many forms. The examples use smooth cyclic covers $\lambda^r=R$ of the plane, with $R$ the affine equation of a smooth branch curve of degree $qr$. Adjunction gives forms with coefficients $\lambda^{-j}$ times a polynomial of degree at most $qj-3$ for $1\le j<r$. On the ray take $L=(z^l-t)^r-t^{qr}R$, using the homogeneous branch polynomial in the original three coordinates. The replay compares full Newton sums with grouped sums and tests interpolation modulo $L$. In the last example the local dimension bound is an equality. The checks illustrate the proof and do not assert a realization of these germs on $X$.

From the repository root use Python 3.10 or later and SymPy.

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_trace_jets.py
~~~
