# Every component of the line scheme has dimension one

The [fixed sextic](../../data/cyclic-triple-residual/instance.rec) has no plane and no two-dimensional family of distinct lines over $\mathbb C$. This includes lines defined over extensions of the ground field. Consequently the generic member of any irreducible family through this sextic, including the [two-parameter family](cyclic-two-parameter-simplicity.md), has no surface of lines either. This closes lines as a source of a two-form by integration over a family of curves.

## Divided equations

Use $7F=7\sum Z_i^6+5S$ with $S$ the six mixed monomials with coefficient one. A line has coordinates $P+zQ$. The coefficients of $z^2,z^3,z^4$ are divisible by five as integral polynomials. Divide them before reducing. The resulting three necessary conditions over $\overline{\mathbb F}_5$ are
$$
 E_k(P,Q)=c_k\sum_i P_i^{6-k}Q_i^k+[z^k] S(P+zQ)=0,\qquad
 (c_2,c_3,c_4)=(1,3,1).
$$
The other four coefficients require $P^{[5]}\cdot P=P^{[5]}\cdot Q=Q^{[5]}\cdot P=Q^{[5]}\cdot Q=0$, with coordinatewise powers. All these equations hold for **every** pair of vectors of the reduced line. Indeed lift the vectors in the integral lattice of the original line, which is a direct summand over a valuation ring. The same argument applies to a plane. A complex incidence over algebraic data has an algebraic point if nonempty. It can be reduced at a place over five, allowing arbitrary ramification.

## A projective plane missed by all lines

Use $\mathbb F_{25}=\mathbb F_5[\eta]/(\eta^2-2)$ and encode $a+b\eta$ by $a+5b$, with digits from zero to four. Put
$$
\begin{aligned}
 r&=(12,4,1,23,24,13),&s&=(24,7,24,13,9,0),\\
 u&=(2,5,1,0,0,0),&v&=(24,5,0,1,0,0).
\end{aligned}
$$
Write $R=\langle r,s\rangle$. Its Hermitian orthogonal complement has basis $r,s,u,v$, and $u$ has norm 3. Lift the projective plane spanned by $r,s,u$ to characteristic zero, for example by lifting $\eta$ to $\sqrt2$. Its reduction meets the Fermat special fiber set-theoretically in $\mathbb P(R)$ since its restricted equation is a nonzero multiple of the sixth power of the last coordinate. A line meeting the lifted plane would reduce to a line meeting $\mathbb P(R)$.

**Points rational over the quadratic field.** For each of the 26 points $P$ of $\mathbb P(R)(\mathbb F_{25})$, choose $Q$ in $P^\perp$ modulo $P$ by setting one coordinate to zero. There are four variables. The second orthogonality condition is automatic by Frobenius. The three divided equations and $\sum Q_i^6=0$ have degrees $2,3,4,6$. In every case their multiples span all 455 monomials of degree 12, excluding nonzero solutions over the algebraic closure.

**All other points.** Write $P=r+\lambda s$ with $\lambda^{25}\ne\lambda$. The two cross equations give orthogonality of $Q$ to $r^{[5]}+\lambda^5 s^{[5]}$ and $r^{[5]}+\lambda^{1/5}s^{[5]}$ under the ordinary dot product. Thus $Q\in R^\perp$. The norm equation on $R^\perp/R$ is a nonzero binary sextic with six distinct roots already over $\mathbb F_{25}$, verified in the replay. The line must lie in one of the six resulting projective planes through $\mathbb P(R)$, including the possibility of $\mathbb P(R)$ itself.

In each plane with basis $e_0,e_1,e_2$, write $b$ for the dual point of a line. The vectors $b_i e_j-b_j e_i$ span that line. Apply all three $E_k$ to each of their three pairs, giving nine sextics in $b$. In each plane their quadratic multiples span all 45 degree-eight monomials. This finishes the incidence exclusion.

## Excluding planes in the fourfold

An integral lift of a contained plane gives a three-dimensional vector space $W$ in the special fiber with $W^{[5]}=W^\perp$ for ordinary dot product, by polarization of the Fermat equation and equality of dimensions. Hence $W^{[25]}=W$, so its unique reduced row basis has coefficients in $\mathbb F_{25}$.

No coordinate vanishes identically on $W$, since the corresponding coordinate vector would belong to $W^{[5]}$ and has nonzero norm. If coordinates 0 and 2 are proportional, $W$ contains a vector $P$ supported on precisely that pair by orthogonality. For $Q\in W$ with $Q_0=Q_2=0$, the equation $E_2$ becomes $P_0P_2^3 Q_4Q_5=0$. Both remaining coordinate functions are nonzero on this subspace because they vanish on $P$. This is impossible.

Otherwise use coordinates $0,2,k$ as pivots with $k\in\{3,4,5\}$. Such a $k$ exists since the common kernel of coordinates 0 and 2 in $W$ cannot be supported on coordinate 1 alone. In these pivots choose the rows with values $(1,0,0)$ and $(0,1,0)$. The other three entries of each row have norm $-1$ and the two triples are orthogonal. There are 3,150 first triples, each with 120 second triples. For each $k$ the replay checks all 378,000 pairs. None satisfies all three divided equations.

## Dimension and replay

A two-dimensional family of distinct lines sweeps a variety of dimension at least three unless its image is a plane. Indeed, on a swept surface the lines through a general smooth point form a positive-dimensional subset of the projective line of tangent directions. Their closure fills the tangent plane. Any projective variety of dimension at least three in $\mathbb P^5$ meets the plane constructed above. Both possibilities are excluded.

Lines exist, for example by pairing the four remaining sixth powers on $X_0=Y_1=0$. Seven coefficient equations on the eight-dimensional Grassmannian give local dimension at least one. Thus every component has dimension exactly one. Upper semicontinuity for the projective line incidence gives the generic bound stated above.

The [replay](cyclic_line_dimension.py) interpolates the restricted equations over the quadratic field, checks the inverse evaluation matrices, and uses the existing prime-field rank program on both scalar multiples of each row in the basis $1,\eta$. The two full-rank checks certify absence of geometric points without enumerating an algebraic closure.

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/cyclic_line_dimension.py
~~~
