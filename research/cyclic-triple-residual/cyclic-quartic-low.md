# Lower rank with the same values of B on both sheets

**Result.** Keep the [full-rank hypotheses](cyclic-quartic-full.md) except for the rank. In particular $Z,B$ are over $\mathbb F_5$, $Z$ is squarefree, $B$ is a nonzero binary quartic and $X=P+c z$ has coefficients in $\mathbb F_{25}$ with $c\ne0$. The initial bundle on the smooth double cover is $3K$. There is no positive-dimensional characteristic-zero family of marked maps on the fixed sextic specializing through these data. This includes changes of the source, line bundle and sections with arbitrary ramification. The dimension assertion allows isolated lifts.

For fixed notation use (1) and (2) of the [full-rank calculation](cyclic-quartic-full.md#1-reduction-to-a-finite-list-of-frames), in particular $E$ for the equation multiplied by seven and $d=s^2-t^2$, $D=(st)^2(s^2+t^2)$, $R=stB$. The two equations at the marks mean both coefficients of $T^3+vxy$ vanish modulo $d$. Normalization removes the two presentation scales throughout.

## 1. Why four more pairs suffice

The even coefficient vectors are again in $c^\perp$. First suppose $c$ is isotropic. The quotient $c^\perp/\langle c\rangle$ is a nondegenerate Hermitian plane. Its form on a pair of binary cubics must equal $DB^3$. The two cubics cannot be proportional, since the orders at the axes are two modulo three. Remove their common factor, getting a nonconstant separable map on the parameter line of degree $m\le3$. The six distinct isotropic values of the binary form have fibers with total divisor congruent to $\operatorname{div}(D)$ modulo three. The least nonnegative remainder has degree six and four support points. Thus there are at most $4+(6m-6)/3=2m+2$ points in the six fibers. Their ramification is at least $4m-2$, exceeding $2m-2$. This excludes isotropic $c$.

Normalize $\langle c,c\rangle=3$ and the leading nonzero coefficient of $B$ to one as before. Of the 90 symmetric squarefree matches, 56 have Gram rank four, 30 rank three and four rank two. Rank four for $G$ is impossible in $c^\perp$, and rank three gives the [previous theorem](cyclic-quartic-full.md). For rank two the coefficient vectors of $P$ span a nondegenerate two-space. A three-space would exhaust $c^\perp$ and have Gram rank three.

After $t\mapsto-t$ with simultaneous negation of $x,y$, the four remaining pairs are represented by the following two. Strings list coefficients in ascending $t$-degree on $s=1$.

| Case | $Z$ | $B$ | Even derivative rank before removing scale |
|---|---|---|---:|
| I | 1232321 | 11311 | 19 |
| II | 3101013 | 12221 | 17 |

Take $P=m_1 K_1+m_2 K_2$ with the $K_i$ binary cubics from the Gram factorization, and complete the two orthonormal vectors to an orthonormal basis $m_1,m_2,n$ of $c^\perp$. The missing row along $n$ gives five tangent directions, four even and one odd. The unmarked odd differential now has rank ten. In particular the earlier injectivity argument does not apply directly.

## 2. A necessary equation valid along the whole special component

We derive an equation on the special fiber of any flat horizontal closure. Work in the smooth local presentation of the [gluing calculation](cyclic-quartic-full.md#2-coordinates-allowing-the-bundle-to-move). Write the four free sections before gluing as $P_i+c_i z$, allowing all these coefficients to vary. Write $B=b+l z$ and denote the two Picard parameters by $\gamma$. At the starting point $l=\gamma=0$. As before one may extend $H$ from the marking locus by division on the finite chart. Use the 16 low coefficients of the odd part of $E$.

At $l=\gamma=0$ the odd row, apart from the term divisible by 25, is
$$
42\sum_i(c_i P_i^5+c_i^5 P_i Z^2)+140 Z\sum_i c_i^3P_i^3+5\,\operatorname{odd}(\mathrm{mix}).
$$
Here $\operatorname{odd}$ extracts the coefficient of $z$ and mix is the parenthesis with phases in (2) of the full-rank note. Let $\Phi(P)$ have zero entries at indices $0,5,10,15$ and the other coefficients of $P^5/5$. These divisions are integral by Frobenius. In the special fiber define
$$
 W=2\sum_i c_i\Phi(P_i)+3 Z\sum_i c_i^3 P_i^3+\operatorname{odd}(\mathrm{mix}).
$$

Use the following twelve columns $C$ in degree 15, with the two last ones written using $[\,]_+$ for nonnegative powers.

* All four monomials of indices $0,5,10,15$.
* $Z^2$ times all binary cubics, and $D b^2$ times both linear monomials.
* For $j=1,2$ the Picard columns
$$
 \sum_i\left(P_i^5[P_i/t^j]_++c_i^6 Z^2[Z/t^j]_+\right)
     +4Db^2[b/t^j]_+ .
$$

These last columns come from the weighted Euler variation with $z/t^j$. Terms above degree 15 vanish on the locus of the unmarked reduced equation. The column space at the point is the ordinary ten-dimensional odd image enlarged by all fifth powers of cubics. Indeed variations of the four odd row coefficients supply the fifth powers of $K_1,K_2$, the even changes in the $c$ direction give $Z^2$ times any cubic, and the remaining four columns are the $B$ and Picard variations. The [replay](cyclic_quartic_low.py) checks rank twelve.

Here is the reason for enlarging the image. Before reduction write the odd equation exactly as a matrix of twelve columns times twelve functions, plus five times an error. Use the four pure-index coefficients of $42\sum c_i P_i^5$, the four coefficients of $42\sum c_i^5P_i$, and the four parameters of $l,\gamma$ as the twelve functions. For the last four columns simply factor out the variables in the difference from $l=\gamma=0$. Their reductions at the point are the four displayed derivative columns up to units. The error reduces to $W$. The matrix has a unit minor. Thus all twelve functions vanish modulo five on the flat closure. Dividing by five there and using flatness gives, in the special fiber,
$$
 l=\gamma=0,\qquad
 \sum_i c_i P_i^5=\sum_i c_i^5 P_i=0,\qquad W\in\operatorname{im} C.       \tag{3}
$$
The powers in (3) are taken in characteristic five. The same argument can be made in the completed local ring, where the unit minor persists. This treats nilpotent parameters in ramified bases and permits nearby points of higher row rank. Projecting only to the original odd cokernel at the initial point would in general omit possible contributions.

## 3. Marked frames and linear tests

Use the [frame enumerator](cyclic_quartic_full.cpp) with `--rank-three`. In case I the even vector at $t=-1$ is zero and $Z$ there is nonzero, so require $\ell(c)=0$. The even vector at the other mark starts a basis for the two-space. In case II the two marked vectors already form a basis. The completing vector $n$ with zero cubic does not affect the initial map, so retain only one choice. Minimize the three used vectors under the diagonal phases and test the same 36 coefficient pairs per frame. Stabilizers may now be nontrivial. Counts are of tested choices, without a claim of distinct isomorphism classes.

| Case | Frames | Phase choices satisfying (3) | Supports of $(c,n)$ and counts |
|---|---:|---:|---|
| I | 10,752 | 504 | $(v,y)$ 36, $(x,y)$ 36, $(vx,y)$ 216, $(xy,T)$ 216 |
| II | 882 | 144 | $(xy,vT)$ 36, $(x,T)$ 108 |

The initial enumeration uses sixteen evaluations as before. The replay recomputes (3) by polynomial arithmetic for each survivor.

To compute the tangent write the varying sections in the constant frame $(m_1,m_2,n,c)$ using cubics $(K_1,K_2,N,S)$ and odd vector $(a_1,a_2,\lambda,1)$. Initially $N=S=a_1=a_2=\lambda=0$. The last one in the odd vector fixes the generator scale. The two cross conditions of (3) give
$$
 3S=-a_1^5 K_1-a_2^5 K_2-\lambda^5 N,\qquad
 \sum_{i=1}^2(a_i-a_i^{25})K_i^5+(\lambda-\lambda^{25})N^5=0.           \tag{4}
$$
In particular $a_i$ and $S$ vanish to order at least six in the local maximal ideal, since the two $K_i^5$ are independent. The tangent vectors before including marks and the projected error are therefore the kernel of the even derivative with one scale fixed, and one extra vector changing $\lambda$. They have dimensions five and seven in cases I and II.

For the projected error solve $Cu+W=0$ at the point. The differential is represented by $\dot C u+\dot W$ modulo the image of $C$. Stack these four conditions with the four differentials of the marks. Call the resulting map $J$.

* When $n$ has support $y$, $J$ has rank five on the five tangent variables. Thus the special germ is isolated there.
* For support $vT$, one has $c=(0,0,2,2)$ and $P_x=-P_y$. The reflection interchanges $x,y$ with minus signs, so the marking cubic is invariant. The sole kernel vector of the original odd derivative is the odd change along $n$. Its derivative in the odd marking equation is nonzero at a mark. The combined odd differential is therefore injective. The [exchange argument](cyclic-quartic-exchanges.md#3-why-the-first-divided-condition-holds-at-singular-points) forces the odd displacements to vanish modulo five. But the actual unmarked odd error raises the original rank ten to eleven. Here the pure part cancels exactly using opposite even rows and equal odd coefficients in $x,y$, so $W$ represents the actual error. This excludes any lift through these points.
* For support $T$, $T=0$ initially and $J$ has kernel exactly the five variations of $T$. In case I $J$ has rank zero. In case II the projected part alone has rank two. It remains to treat these tangent directions.

## 4. The cubic term when T vanishes

Take a nonconstant arc in the reduced special germ of (3) satisfying the unmarked and marked equations. Let $r$ be its first nonconstant order. By the tangent test only $T$ moves then. Write its first term as $N_0+\lambda_0 z$, suppressing the uniformizer power and absorbing the scale of $n$. All the other variables stay fixed through order $3r-1$. Indeed, after (4), the dependence on these five $T$ coordinates alone starts at order six for the even unmarked equation and the columns of $C$, and at order three for the marks and $W$. The derivative is injective on the remaining coordinates. This gives the assertion successively at each smaller order. At order $3r$ the other changes must lie in the even kernel used above. Their contributions to the eight equations lie in $\operatorname{im}J$.

In case I the latter image is zero, so the cube of $N_0+\lambda_0 z$ vanishes at all four marks. Both marks are unramified, forcing $\lambda_0=0$ and $N_0=d L$ for a binary linear form $L$. In case II the initial $x$ is purely odd, while $v,y$ are even. Their ordinary even changes therefore have no effect on the even mark. This forces $N_0^3+3\lambda_0^2 Z N_0=0$ at $t=\pm1$. Again $N_0=d L$ if $\lambda_0=0$.

For $\lambda_0=0$ the only new cubic contribution after evaluating the marks is the projection onto the cokernel of $C$ of
$$
 d^3 L^3 \big(c_x P_v P_y + c_y P_v P_x + \beta R c_y\big).
$$
Reduce the combined eight-vector further modulo $\operatorname{im}J$. Its coordinates give homogeneous cubics on the two coefficients of $L$. Their spans have dimension four in case I and two in case II. Multiplication by the three quadratic monomials gives rank six in degree five in every case. Thus there is no projective zero, even over the algebraic closure.

In case II if $\lambda_0\ne0$, normalize it to one. Equation (4) forces $N$ into the span of the two varying $K_i$ on the arc, hence $N_0$ is in their initial span. Each marked value has exactly three choices by the even mark equation. All three are in $\mathbb F_{25}$. The two evaluations determine $N_0$ uniquely in the span, leaving nine tests. Put
$$
 e=N_0^3+3ZN_0,\qquad o=3N_0^2+Z.
$$
Append to the four mark values of $e,o$ the projection of $c_x P_vP_y e+\beta R P_y o$. Each of the nine vectors raises the rank of $J$ from two to three. This exhausts the cubic terms and contradicts the existence of the arc.

## Conclusion and replay

A positive-dimensional characteristic-zero component through the reduction gives a positive-dimensional special component in its flat closure. A curve section and normalization would give a nonconstant arc of the kind just excluded. Together with the full-rank proof this proves the stated result for the smooth double-cover chart. The argument does not bound other fields of definition, the locus $c=0$, different initial bundles or singular covers. It has not been formalized in Lean.

~~~sh
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_full.py"
python "$d/cyclic_quartic_low.py"
~~~
