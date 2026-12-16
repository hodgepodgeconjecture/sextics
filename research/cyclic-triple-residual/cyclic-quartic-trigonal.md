# Two cubic pencils over the algebraic closure

**Theorem.** Use the [marked genus-two chart](cyclic-quartic-skew.md#1-data-and-tangent-vectors) on the fixed fourfold. Suppose the initial map in characteristic five satisfies the following conditions.

* The smooth genus-two curve $\pi:\Gamma\to\mathbb P^1$ has degree two over the parameter, the initial bundle is $\mathcal L=3K$ with $K=\pi^*\mathcal O(1)$, and $X=(v,T,x,y)$ has rank three and no common zero.
* The image of $[v:T:x:y]$ spans the plane tangent to the Fermat surface at an $\mathbb F_{25}$-point $[n]$. Equivalently the Frobenius pairing on the underlying three-space has a common left and right radical of dimension one.
* The section $B$ of $4K$ is not pulled back from the parameter line.

Every characteristic-zero component specializing through this datum has dimension at most one, allowing arbitrary changes of the cover, the map and the line bundle. **The coefficients of the branch sextic and of $B$ can be arbitrary in $\overline{\mathbb F}_5$.** The tangent-plane hypothesis is a restriction on the projection. For the prime-field data it follows from the [earlier calculation](cyclic-quartic-odd.md), which also ruled out the other ranks there.

The central geometric fact is that the stripped map to the pencil through $n$ has degree three. Its six isotropic fibers force one of two explicit binary pencils. The [replay](cyclic_quartic_trigonal.py) checks the short field computations and polynomial identities below.

## 1. The degree and the ramification

Work over the algebraic closure. Project from $n$, remove the common divisor $E$ of the two quotient sections and write $f:\Gamma\to\mathbb P^1$ for the resulting map of degree $m$. It is nonconstant by the rank assumption and $m\le6$. Write $\mathcal D=f^*\mathcal O(1)$ and $U,W$ for its two base-point-free sections. Thus $\mathcal L=\mathcal D+E$, and the quotient rows are $hU,hW$ for a section $h$ cutting out $E$.

The quotient pairing is a nondegenerate binary Hermitian form, with six distinct isotropic directions. Choose coordinates taking them to $\mathbb P^1(\mathbb F_5)$. For example take two isotropic basis vectors and scale their cross pairing to have opposite signs in the two orders. The reduced unmarked equation is

$$
 c h^6(U^5W-W^5U)=D B^3,\qquad D=(st)^2(s^2+t^2).
$$

The map $f$ is separable, since otherwise $m=5$ and the degree-one map after Frobenius would give a rational source. Let $a$ be the number of axes ramified in $\pi$, and $b$ the number of ramified values among the two zeros of $s^2+t^2$. The divisor of the six special fibers of $f$ is congruent to $\pi^*\mathrm{div}(D)$ modulo three. Its least nonnegative remainder has degree $12-3a$ and support size $8-a-b$. In particular a ramified axis has order four before taking the remainder and one afterwards. The rest is three times an effective divisor of degree $2m-4+a$. Thus there are at most $2m+4-b$ distinct points over the six values. Riemann–Hurwitz gives

$$
 4m-4+b\ \le\ 2m+2 .
$$

A degree-two map would be the hyperelliptic pencil. At an unramified axis its multiplicity one disagrees with two modulo three, and at a ramified axis two disagrees with four. Hence $m=3$, $b=0$ and all inequalities are equalities. The residual divisor consists of $2+a$ distinct further points, all totally ramified for $f$. The other multiplicities are $4-2a$ doubles and $4+a$ singles. There is no other ramification of $f$.

## 2. The pencil of binary cubics

The map $(\pi,f)$ embeds the curve since its two degrees are coprime and the image has arithmetic genus two. Consequently the binary cubics cutting out the six fibers in the parameter line depend quadratically on the coordinate of $f$. They have no common root. Their span has dimension two or three, with distinct cubics for distinct values in the latter case by the Veronese embedding. Every fiber maps isomorphically onto its length-three divisor in the parameter line.

If $a=2$, four fibers are cubes. In span dimension three this is impossible since four distinct cubes are independent. In dimension two the two remaining fibers are triples of distinct base points. Both have to contain the two roots of $s^2+t^2$ and each contains one of the two axes. They span a pencil with common roots, impossible.

If $a=1$, there are two fibers with a double point at the unramified axis. The three remaining single points in the all-simple fiber must lie over the other axis and the two roots of $s^2+t^2$. Thus the two double fibers use different simple roots. With the unramified axis at $s=0$ the three cubics span

$$
 s^3,\qquad s^2t,\qquad t(t^2+s^2).
$$

This space has at most two distinct cubes since the coefficient of $st^2$ vanishes. The three total fibers would have to be distinct cubes. This proves $a=0$.

Now there are four fibers of type $2+1$, each double at an axis and simple at a zero of $s^2+t^2$. If the span had dimension three, all four would be distinct. The four available cubics are independent. Hence the span has dimension two, with one cubic for each axis, and the two simple roots must be different. Write the pencil as

$$
 A=s^2(t+e s),\qquad C=t^2(t-e s),\qquad e\in\{2,3\}.
$$

Comparing coefficients gives a unique cube in the pencil up to scalar, $C+3A=(t-e s/3)^3$. Put $l$ proportional to $t-e s/3$. Its zero is a mark. Each of $A,C,l^3$ occurs twice. The two triple points are the two points over $l=0$, so this mark is unramified for $\pi$.

The degree-two map from the $f$ line to the cubic pencil interchanges the six distinguished values in three pairs under its deck involution. This involution belongs to $\mathrm{PGL}_2(\mathbb F_5)$ since it permutes those six points. There are ten such fixed-point-free involutions on the six points. The group acts transitively on the 60 ordered triples of their pairs, as checked directly. Once the three pairs and their three images are prescribed, the degree-two map is unique by the quotient property. Thus for each $e$ there is a single model for $(\pi,f)$ up to the allowed changes of coordinates on the $f$ line. The replay gives a skew representative for each model.

The deck involution of $\pi$ therefore induces this same involution on the $f$ line. In particular $\iota^*\mathcal D=\mathcal D$ for the hyperelliptic involution $\iota$. Since every point plus its conjugate represents $K$, one has $2\mathcal D=3K$. Thus $E\in|\mathcal D|$. The initial $E$ is a fiber of $f$ and $B$ is a scalar multiple of $h^2l$ by the divisor identity. If $E$ contains a ramification point of $\pi$ it is an invariant fiber. Then $h^2$ is pulled back from the base. Indeed the involution on $H^0(3K)$ has the binary cubics and the single odd generator $z$ as its eigenspaces, and the divisor of $z$ has only simple zeros. This would make $B$ pulled back, contrary to the hypothesis.

## 3. Special fibers already covered

For each $e$ the replay finds representatives from the [skew list](cyclic-quartic-skew.md) with $E$ over each of $A,C,l^3$. Each representative and its hyperelliptic conjugate account for both choices. It also finds a [symmetric representative](cyclic-quartic-moving-divisor.md) with $E$ meeting the other mark. Its conjugate takes care of the second point over that mark. Both marks are unramified and those last two points are in distinct $f$ fibers by the embedding.

For this use of representatives, once the isomorphism of the two maps and the common divisor are fixed, a scalar change of the weight-one line bundle matches $B$ since its divisor is fixed. The two quotient rows differ from the chosen basis by an invertible matrix. The reduced equation determines its Gram matrix because the four monomials $U^6,U^5W,UW^5,W^6$ are linearly independent. The previous bounds allowed all orientations and all free radical rows with that Gram matrix. This uses the normalization solely in the special fiber.

It remains to treat $E$ disjoint from the zeros of $D,l,d$ and from the ramification of $\pi$, where $d=s^2-t^2$. Use a skew representative for the fixed stripped data, with $W/U$ the coordinate of $f$. The eight-dimensional family of [the skew analysis](cyclic-quartic-skew.md#3-away-from-the-initial-divisor) is smooth and exhausts the unmarked special-fiber germ here. In fact the bound on first-order variations there gives $H^0(E-2K)=0$ since $\gcd(E,\mathrm{div}(D l^2))=0$. This argument allows arbitrary nearby effective divisors $E$ of degree three, including changes of the bundle.

## 4. Restrictions on a proposed surface

Use the notation and equation (3) of the [first divided calculation](cyclic-quartic-skew.md#4-first-divided-equation-on-the-fixed-member), now with $\widetilde Q=0$ throughout the germ. Consider a general point of a special component in a horizontal closure as there. If $L$ is not identically zero, a moving divisor is impossible for a surface by exactly the pencil identity and 207,360 marked tests of that calculation. The argument uses only the fixed stripped data and the whole pencil, so it is independent of which fiber is the starting divisor.

For fixed $E$, choose coordinates $U',W'$ of the stripped pencil with $h=W'$. Write $a',b'$ for the corresponding two vectors in the quotient. The sections $(U')^2,S$ are independent on $E$, since the kernel of restriction on $H^0(2\mathcal D)$ is $W'\langle U',W'\rangle$ and $S=\epsilon stl$ is independent of the three quadratic products of $U,W$. The evaluations of $U'W',(W')^2$ on the four marks have rank two. Indeed $W'$ is a unit at each mark and the marks have distinct $f$ values.

Here and below $Y_e$ denotes the transverse coefficient in (3), with its subscript indexing the valuation of five independently of the choice of cubic pencil.

If $L|_E\ne0$, equation (3) confines $N$ to the span of $L,U'W',(W')^2$, and the marks leave at most one dimension. If $L|_E=0$ then $\chi=\beta(a')=0$, $Y_e=0$, and the next coefficient requires

$$
 \zeta' N+\delta(a')(U')^2+\omega(a')S=0\quad\text{on }E,
$$

where $\zeta'$ is the polar term on $a',b'$. When $\zeta'\ne0$ the possible $N$ differ by the span of $U'W',(W')^2$, again sufficient. Otherwise $\delta(a')=\omega(a')=0$. If the binary quadratic $\beta$ is nonzero, its double root $[a']$ is defined over $\mathbb F_{25}$ in a rational quotient frame. The isotropic checks in the skew calculation and the nonisotropic double-root test in this replay leave only the two supports $v,x$ and $x,y$, where the quadratic is actually zero. In testing $\zeta'$ any complementary vector works since $\beta(a')=0$.

The condition $L=0$ identically singles out the same two supports. We treat both, including moving $E$, next.

### The aligned cases

For support $x,y$ put $x=N,y=\eta N$ with $\eta^6=-1$. Write $T=h T_1,v=h v_1$. Equation (3) now requires $S v_1$ to vanish along $E$, up to a nonzero constant. Since $S$ is a unit there, $E$ is the divisor of $v_1$ and $h$ is proportional to $v_1$. For support $v,x$ put $v=N,x=\eta N,T=hT_1,y=h y_1$. The same alignment occurs if $y_1$ vanishes on the entire $E$.

In either case the second stripped coordinate is proportional to $h=W-qU$. The two-coordinate frame has skew Gram matrix, so $q$ belongs to $\mathbb F_{25}\setminus\mathbb F_5$ and $T_1$ is proportional to $W-q^5 U$. Indeed the frame entries are in $\theta\mathbb F_{25}$ up to radical choices, and the two rows pair to zero for the inverse skew form. A row parallel to an isotropic pencil value would give zero in that coordinate at an isotropic direction, impossible. After rescaling $N$ by a constant, the four marked values must satisfy

$$
 N^2=(W-qU)(W-q^5U)^3 .
$$

The replay takes all square roots over $\mathbb F_{625}$ of the evaluated right sides, which lie in $\mathbb F_{25}$. The difference between the two sheet values divided by the difference of the corresponding $z$ values must agree over the two marks for a section of $3K$. For each of the 18 directions avoiding the marks in each pencil, no sign choice satisfies this. Thus the aligned cases are impossible.

## 5. The second divided test for support $v,x$

It remains to handle $v=N,x=\eta N,T=hT_1,y=h y_1$ when $y_1$ does not vanish identically on $E$. At a fixed fiber of the pencil it is then a unit there. We also allow a general moving divisor. For this paragraph denote the valuation of five by $m$ to distinguish it from the pencil index $e$.

Lift the smooth special-fiber description locally through order $m-1$ along $E$, using $\eta^6=-1$ exactly. The same argument as in the [calculation through 125](cyclic-quartic-radical-lift.md#an-obstruction-at-125-including-ramified-lifts) gives $x-\eta v=25Y_2$. Indeed modulo $(25,h^4)$ each other contribution vanishes, and restriction to $4E$ is injective at every successive order. For the divisibility assertion, proceed successively at every valuation below $2m$. The rows $T,y$ are multiples of $h$ up to changes of valuation at least $m$, and $B$ is similarly divisible by $h^2$. Their sixth and third powers are therefore zero modulo $(25,h^4)$, including the linear changes. In the terms with coefficient $5/7$ one may discard all such changes, and the squared marking term has valuation at least $2m$. The remaining linear term in $x-\eta v$ has unit coefficient on $E$.

Write $B=h^2 b_0+5 B_2$ with $b_0=\epsilon l$ in the reduction. The coefficient of $h^4$ at order five gives

$$
 3D b_0^2 B_2=\eta N^2 T_1^3 y_1/7\quad\text{on }E .
$$

At order 25 restriction to $2E$ gives $Y_2=0$ there. In the coefficient of $h^2$ at order 25, the contributions apart from the transverse row are $-3D b_0 B_2^2$ and $(st)^2\eta^2 N^4 y_1^2/(49d^2)$. Changes to the mixed terms still have at least three powers of $h$. Thus

$$
 \eta^5 N^5(Y_2/h^2)+
 \frac{\eta^2 N^4 y_1^2}{49}
 \left(\frac{(st)^2}{d^2}-\frac{T_1^6}{3D b_0^3}\right)=0
 \quad\text{on } E.                                             \tag{4}
$$

If $Y_2$ is zero as a global section in the reduction, $E$ is a subdivisor of the zero divisor of

$$
 y_1^2\left(3 D b_0^3(st)^2-d^2T_1^6\right).
$$

This fixed section is nonzero since at a point over an axis both stripped coordinates are nonzero by isotropy. This forces $E$ to be fixed. Otherwise $\mathcal D+E\sim 2E$ by degree, so $E$ belongs to the pencil and $Y_2/h^2$ is a nonzero scalar. Thus in all cases still needed $E$ is a pencil fiber.

Write its binary cubic as $C+rA$ with $r$ finite, and set $s=1$. On this divisor $T_1^6/(3D b_0^3)$ is a scalar $b$ since $D b_0^3$ is the stripped skew form. Also $y_1^2$ is a nonzero scalar multiple of $A$ there. To see this, $A$ is a quadratic expression in the stripped pencil sections by the equation of the degree-two quotient on the $f$ line, and its zeros are two other fibers. The embedded divisor has the exact binary coordinate algebra modulo $C+rA$, even in the presence of multiplicities.

The remainder of $d^2$ modulo $C+rA$ is

$$
 (r+1)-2er t+(2-r)t^2 .
$$

It is never proportional to $t^2$. This excludes $Y_2=0$ in (4). Consequently $N|_E$ is proportional to $A(t^2/d^2-b)$. For a fixed $E$ the marks restrict $N$ to finitely many affine translates of $d\langle s,t\rangle$. The restriction of this two-space to $E$ is injective by the cubic model and the invertibility of $d$. The proportionality therefore leaves at most one dimension.

For a moving $E$ the same restriction leaves at most a finite set of $N$ for general $E$. In the basis $1,t,t^2$ of remainders, use columns $d^3,td^3$ and third column $At^2$ or $Ad^2$. The two determinants are respectively

$$
 2e(r+2)^2(r^2-2r-1),\qquad -2e(r-2)^2(r+2)^2.
$$

Their ratio cannot equal $b$ identically on the $f$ line. It is finite at $r=0$, whereas $b$ has a pole there, since $D b_0^3$ vanishes on the two isotropic fibers over $C$ and $T_1$ is nonzero there. Thus the columns with third entry $A(t^2-bd^2)$ have full rank for general $E$. This proves the claim, and with the single pencil parameter proves the dimension bound.

## Replay

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_skew.py"
python "$d/cyclic_quartic_trigonal.py"
~~~

The geometric argument and exact finite checks are research results. They have not been formalized in Lean. They exclude a surface in this part of the genus-two chart. They give no obstruction to unrelated sources of a certificate.
