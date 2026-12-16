# A triple root on a different plane at five

**Results for review.** On the [fixed sextic](../../data/cyclic-triple-residual/instance.rec) there are **72 additional isolated smooth elliptic normal sextics** in characteristic zero. The new curves have two double common zeros on reduction. The previous [3,456](cyclic-elliptic-sign.md) and [1,152](cyclic-elliptic-eighth.md) use another pairing of the coordinates. There are also [18 with full rank on reduction](cyclic-elliptic-normal.md). This gives a combined lower bound of **4,698**.

There are three parameters of reduced images lifting through modulus $5^8$, two through $5^9=1,953,125$ and one through $5^{10}$ locally at the new examples. Here and below a lift through $5^n$ means vanishing of $7F_*$ modulo $5^n$ on a lifted curve, keeping all ambient coefficients fixed. The parameters measure variation of the images in characteristic five. The exact lifts below are isolated. In particular the finite precision families do not give the required characteristic-zero pairing.

For two motions in the weighted chart of Section 2, a necessary condition is **a singular zero of nine explicit equations in nine variables**, together with a further scalar equation. The leading data defined over the field of 25 elements fail this test, including those giving the 72 curves. The [subsequent projection argument](cyclic-elliptic-triple-projection.md) excludes two motions even at singular leading data over the algebraic closure, including other valuations through these reductions.

## 1. A different pairing

Let $e=5$. Take $j,K\equiv2\bmod 5$ with $j^2=-1$ and $7K^6+5K^3+7=0$. Both are simple roots on reduction. Write the ambient coordinates in the order of the record as
$$
       (u,v,K(u+eA),j(v+eC),q,j(q+eB)).
$$
Here $q$ is a section, and the protected pole parameter stays one. The change of frame is invertible after inverting five. For $\Phi=7F_*/e$, the reduced equation is
$$
  3u^3qv^2+(3u^2q^3+2u q^4)v+u^4q^2
       =2(u^5A+q^5B+v^5C).                                           \tag{1}
$$
The coefficient of $v^2$ has a triple root at $u=0$. In particular the [simple slope argument](cyclic-elliptic-separate.md) for the other pairing does not apply.

Use the quartic double cover $Y^2=H(x)=\sum_{i=0}^4 h_i x^i$, with $H$ squarefree and $h_4\ne0$. The bundle is three times the degree-two pencil, with basis $1,x,x^2,x^3,Y,xY$. Work first in characteristic five. Use parameters $\beta,h,\lambda$ with $\beta\lambda\ne0$, $h\notin\{0,1,4\}$. Set
$$
 \begin{aligned}
 h_0&=h,& h_1&=(-\lambda-\beta)/\beta^5,&
 h_2&=2(1-\beta^4 h_1)/\beta^3,\\
 h_3&=-2\beta h_2-\beta^2h_1,& h_4&=-2\beta h_3-\beta^2 h_2.
 \end{aligned}
$$
Take
$$
 u=x^3,\quad q=x^2,\quad v=3+2x+(1+\beta x)Y,\quad
 A=\lambda x^2,\quad C=0.
$$
After removing $x^{10}$ from (1), define $B$ by
$$
 2(x^5 A+B)=3xv^2+(3x^2+2x)v+x^6 .
$$
The odd part vanishes. The choices of $h_3,h_4,h_2$ kill the coefficients of $x^4,x^5,x^6$ in succession, and $\lambda=4\beta^2h_4$ gives the coefficient of $x^7$ after division by two. Thus $B=B_1x+B_2x^2+B_3x^3$, with $B_1=4(h+1)$.

The two points over zero have $v=3\pm\sqrt h\ne0$, and there is no base point, including at infinity. The reduced map spans the plane $X_2=2X_0,\ Y_0=2X_1,\ Y_2=2Y_1$. It is birational since $u/q=x$ and $v/q$ recovers the other generator. The image determines the polynomial $(x^2 v/q-3-2x)^2=(1+\beta x)^2 H$. Its unique multiple root determines $\beta$, then $H$ and $\lambda$ are recovered. Thus these parameters move the images.

## 2. Rescaling all 36 equations

Lift the displayed formulas for $h_i$ literally and use the following integral representatives for $B_2,B_3$:
$$
 B_2=3(3(h_1+2\beta h+12)+13),\qquad
 B_3=3(3(h_2+2\beta h_1+\beta^2 h+4)+6).
$$
Add arbitrary corrections to the six rows and to $H$. The power of $e$ multiplying each correction is specified here.

| Row | $1$ | $x$ | $x^2$ | $x^3$ | $Y$ | $xY$ |
|---|---:|---:|---:|---:|---:|---:|
| $u$ | 3 | 2 | 1 | 1 | 3 | 2 |
| $q$ | 2 | 1 | 1 | 1 | 2 | 1 |
| $v$ | 1 | 1 | 1 | 1 | 1 | 1 |
| $A$ | 2 | 1 | 1 | 1 | 2 | 1 |
| $B$ | 1 | 1 | 1 | 1 | 1 | 1 |
| $C$ | 11 | 10 | 9 | 8 | 11 | 10 |

Use exponent one on all five corrections to $H$. The three base parameters and these 41 corrections give 44 variables. The redundancy is useful for seeing the reduced images.

Reduce $\Phi$ by $Y^2=H$ using the corrected quartic. Denote by $E$ its 19 scalar coefficients and 17 coefficients of $Y$, each divided by
$$
                      e^{\max(1,11-i)}
$$
at the power $x^i$. This system is integral as a function of the 44 variables with $\beta$ a unit. Indeed (1) is an identity on the initial family. For the remaining powers give $x,e$ weight one. The minimum weights of $u,q,A,B,C$ are $3,2,2,1,11$. The pure sixth powers in each pair after division have weights at least $17,11,11$ respectively. In the first pair combine the mixed $X_0^3X_2^3$ with the pure terms using the equation of $K$. All other mixed terms have weight at least 11. Reduction by $Y^2=H$ cannot lower weight.

Write $E_{\ge r}$ for the rows of index $i\ge r$ in both parts. The [direct replay](cyclic_elliptic_triple.py) verifies the following ranks at each point of Section 6. The indicated parameters are held fixed when computing the ranks.

| System | Rows | Parameters held fixed | Rank | Modulus guaranteed for $7F_*$ |
|---|---:|---|---:|---:|
| $E_{\ge5}$ | 26 | $\beta,h,\lambda$ | 26 | $5^8$ |
| $E_{\ge4}$ | 28 | $\beta,h$ | 28 | $5^9$ |
| $E_{\ge3}$ | 30 | $\beta$ | 30 | $5^{10}$ |
| $E$ | 36 | none | 35 | further test needed |

For each of the first three systems an invertible minor makes the projection to the indicated parameters smooth locally on the special fiber. Thus the reduced images vary in at least the indicated number of parameters, and Hensel lifts the selected rows at every geometric point on this open, allowing unramified extensions. The omitted coefficients have the required divisibility automatically. The rank 35 in the last row alone rules out two actual motions at lifts of those scaled points by the chart argument in Section 6.

## 3. Two sheets and nine equations

The following describes the reduction of $E$. First consider the 14 coefficients at $i\ge11$. Except for $x^{16}Y$, all 13 are free to solve by a linear block which leaves the lower weighted terms fixed. In fact the derivatives in the scalar corrections to $B$ at $x,x^2,x^3$ give scalar degrees 11 through 13. The corrections of $h_1,\ldots,h_4$ give $3x^{11}(1+\beta x)^2 x^i$ for $i=1,\ldots,4$, with leading degrees 14 through 17. The cubic correction of $A$ gives degree 18. In the odd part use the $xY$ correction of $B$ and the four scalar corrections of $v$. The latter give $x^{11}(1+\beta x)x^iY$ for $i=0,\ldots,3$, enough for the remaining degrees since $\beta\ne0$.

Take $x=eZ$ at either point over zero. Write $s^2=h$, $V=3\pm s$. The initial forms of $u,q,A,B$ after division by their assigned minimum weights are
$$
 Z^3+u_2 Z^2+u_1 Z+u_0,\quad Z^2+rZ+q_0,\quad
 \lambda Z^2+A_1Z+A_0,\quad B_1 Z+B_0 .
$$
Here $u_2$ is common to both points. Each of $r,A_1,B_0,u_1,q_0,A_0,u_0$ has independent values on the two sheets since evaluation at $Y=\pm s$ is invertible. The exceptional high coefficient $x^{16}Y$ is computed at infinity, where $q=A=0$ initially and $v$ has leading value $\beta Y/x^2$ in the cubic frame. Its equation is
$$
 3\beta^2h_4 [Y]r-2[Y]A_1=0.
$$
Here $[Y]$ extracts the coefficient of $Y$ in the pair of values at $Y=\pm s$. Equivalently $a=A_1-\lambda r$ must be common.

A common translation in $Z$ sets $u_2=0$. The allowed leading forms of $C$ after division by $e^{11}$ are cubics with common cubic and quadratic coefficients and independent linear and constant coefficients. A common translation preserves this convention. Now center each quadratic separately by replacing the old variable by $Z-r/2$. The four polynomials become
$$
 U=Z^3+fZ^2+gZ+c,\qquad Q=Z^2+D,\qquad
 L=\lambda Z^2+aZ+b,\qquad M=B_1 Z+W
$$
with $f=-3r/2$. All these changes are invertible with the common translation recorded.

The initial equation before the contribution from $C$ is the polynomial
$$
 P=2V^2Q\big(U^3+3(U+L)^3\big)+2VUQ^3(Q+M)
       -2\big(Q^5 M+M^5(Q+M)\big).                                     \tag{2}
$$
The remaining term is $-2 V^5$ times the translated cubic of $C$. This follows by direct substitution into the mixed terms and the pure sixth powers, as checked by the [audit](cyclic_elliptic_triple_audit.py). In particular the fifth powers in (2) are essential.

Write $P_i=[Z^i]P$. The top coefficient $P_{11}$ vanishes since $B_1=4V^2+V$. Set $P_{10},P_9,P_8$ to zero, solving successively for $W,g,c$ with slopes $-2,V(2-V),V(2-V)$. These are units by the restrictions on $h$.

The remaining nine variables are
$$
       s,\lambda,a,\quad f_+,D_+,b_+,\quad f_-,D_-,b_- .
$$
The **nine equations** are
$$
 P_{7,\pm}=P_{6,\pm}=P_{5,\pm}=P_{4,\pm}=0,\qquad
 \frac{P_{3,+}}{V_+^5}=\frac{P_{3,-}}{V_-^5}.                         \tag{3}
$$
The last equation uses one common cubic coefficient of $C$. To include the common quadratic coefficient we also need
$$
 \frac{P_{2,+}-f_+P_{3,+}}{V_+^5}
     =\frac{P_{2,-}-f_-P_{3,-}}{V_-^5}.                               \tag{4}
$$
The $fP_3$ terms undo the separate centering. The linear and constant coefficients of $C$ impose no further conditions on reduction.

All changes through (3) preserve the equations of $E_{\ge3}$ up to invertible operations on the special fiber. For instance changing $Z$ is triangular on coefficients in descending degree, and $P_{11}$ is identically zero. The 30 rows account for 13 high pivots, the shared $a$, six pivots for $W,g,c$, one cubic pivot for $C$, and (3). Consequently a nonsingular solution of (3) gives rank 30, independently of $\beta$ and the unused corrections. Conversely rank 30 implies that the nine-variable Jacobian is invertible. The additional rows for $C$ at indices $2,1,0$ give at least five more pivots.

Thus near such a solution, the normalized leading data in (3) are isolated and only $\beta$ can move the reduced images through original modulus $5^{10}$ with these weights. For actual curves **the Jacobian of (3) must be singular to have two motions**, even at ramified lifts with integral scaled variables. More precisely the full rank on reduction equals 26 plus the rank of the ten equations (3) and (4) in the nine variables. The additional six rows beyond $E_{\ge3}$ contribute the five pivots just described and (4). So the ten equations must have rank at most eight. Checking these Jacobians can precede any further high-precision lifting.

## 4. A finite projection over the algebraic closure

**For each fixed $s,\lambda,a$, each sheet has at most 162 possible triples $f,D,b$.** This holds before the two comparisons between the sheets. The [symbolic replay](cyclic_elliptic_triple_finite.py) works in characteristic five. The argument includes coefficients for which the first linear equation in $b$ degenerates.

After eliminating $W,g,c$, write $P_i=L_i b+R_i$ for $i=7,6$. For fixed $f$, $L_7$ is constant in $D$, $L_6$ at most linear, and $R_7,R_6$ at most quadratic. The important coefficients are
$$
 L_7=\frac{V^2((2+V)\lambda+2f+4B_1)}{2-V},\qquad
 [D^2]R_7=\frac{-2V^3(V+2)}{(2-V)^2},\qquad
 [D]L_6=\frac{2V^2(V-1)}{(2-V)^2}.
$$
Thus $G_6=L_7 R_6-L_6 R_7$ has degree three in $D$ with leading coefficient a unit under our restrictions. The degrees of $P_5,P_4$ in $b$ are at most two. Their quadratic coefficients after multiplication by $(2-V)^2/(2V^2)$ are
$$
 V^2+V+1,\qquad (f+\lambda)(V^2+V+1)-2\lambda V^2.
$$
They cannot both vanish. So even when the two linear coefficients vanish there are at most two choices of $b$ per $D$.

For $i=5,4$ put $G_i=L_7^2P_i|_{b=-R_7/L_7}$ as cleared polynomials. At $L_7=0$ any solution has $R_7=0$, so these consequences remain necessary. With weights $1,2,3$ on $f,D,b$, each $P_i$ for $7\ge i\ge4$ has weight at most $11-i$. Hence $G_6,G_5,G_4$ have weights at most $6,8,9$ and $D$-degrees at most $3,4,4$. The two resultants in $D$ of $G_6$ with the others have $f$-degrees at most 24 and 27. Indeed a term in either Sylvester determinant uses four coefficients of $G_6$ and three of the other polynomial, with total $D$-index 12.

To check the coefficients of $f^{24},f^{27}$, take the top weighted parts at $f=1$. Give $Z$ weight one and $W,g,c$ weights $1,2,3$. Set $\lambda,a,B_1$ to zero and **keep only the terms of weight eleven** in (2) and its successive solves. In particular $W=3V(2-V)f$ can remain nonzero. Retain $Q^5W$, discard $2VUQ^3W$ and discard the whole $W^5(Q+W)$ term. This corrects the earlier leading-coefficient calculation. In this calculation $L_7=2V^2/(2-V)$ is a unit. Substitute for $b$, clear denominators, and remove factors $V,V-2$ from the three inputs. The two resultants now have monic gcd
$$
                         (V+2)(V-2)^{12}.
$$
The excluded $h=0,1,4$ remove every exceptional value as well as every inverted factor. In particular at least one resultant in $f$ is nonzero after any allowed specialization of the shared parameters. This gives at most 27 choices of $f$, then at most three of $D$ and two of $b$ as claimed.

## 5. Finite search

The [C++ replay](cyclic_elliptic_triple.cpp) treats the leading data over $k=\mathbb F_5,\mathbb F_{25}$. It loops over $h\notin\{0,1,4\},\lambda\ne0,a$ in $k$. For a square $h$ the two centered triples are independent over $k$. For a nonsquare take one triple over the quadratic extension and the conjugate triple on the other sheet. The choice of sign of $s$ is fixed once per $h$. This convention counts data once before any Frobenius identification of the base parameters.

For fixed $f$, $W$ is constant, $g$ is affine in $D$ and $c$ is affine in $D,b$. The audit checks these bounds. Use $G_6$ of Section 4 to eliminate $b$. Solve the resulting cubic by translation to $X^3+pX+q$ and tabulation of all roots. The code handles lower degree, an identically zero resultant and simultaneous loss of the two linear coefficients. Each survivor is tested directly in (2).

| Base field | Through $P_4$ on both sheets | Also (3) | Also (4) |
|---|---:|---:|---:|
| $\mathbb F_5$ | 2 | 0 | 0 |
| $\mathbb F_{25}$ | 36 | 2 | 2 |

In the prime-field case there are $2\cdot4\cdot5\cdot25^3=625000$ tuples before eliminating $D,b$. These counts concern leading data only.

Code $i+5j+25k+125l$ means $i+j\omega+kt+l\omega t$, $\omega^2=2,\ t^2=\omega$ with digits zero through four. Both survivors are nonsplit. In order $h,\lambda,a,f,D,b$ they are
$$
            (14,22,23,396,463,540),\qquad(19,7,8,506,543,310).
$$
They are conjugate up to naming the sheet. For the first take $s$ of code 325. Undoing the centering with $u_2=0$ gives the following pairs of coefficients in $1,Y$:
$$
\begin{array}{c|rrrrrrr}
 &r&A_1&B_0&u_1&q_0&A_0&u_0\\ \hline
 1&21&7&15&23&5&11&8\\
 Y&23&3&7&19&7&19&3
\end{array}
$$
The direct replay uses this table and finds rank 30 in Section 2. By Section 3 both normalized solutions are nonsingular in (3). A [separate Jacobian calculation](cyclic_elliptic_triple_nine.py) verifies (3) and (4) at both points and gives rank nine directly. It carries nine independent derivatives over the field of 625 elements, including the derivative of $s$, with the two triples varied independently. This excludes two motions throughout the indicated finite-field list, including any choice of $\beta$ giving a smooth quartic. It does not bound the dimension at other algebraic leading data.

## 6. Two exact lifts and their translates

Take the first table and $\beta$ of code 5 or 23. The quartics in ascending order have codes
$$
                (14,5,16,8,19),\qquad (14,18,24,20,5).
$$
Both have invertible Sylvester matrix with their derivative. Number the parameters from zero, starting with $\beta,h,\lambda$, then the row corrections in the order of Section 2, then the quartic corrections. The [direct replay](cyclic_elliptic_triple.py) solves the remaining linear equations modulo five and constructs an integral center for each choice. It checks $E=0\bmod 5^6$ in every entry. The [evaluation audit](cyclic_elliptic_triple_audit.py) separately checks $7F_*=0\bmod 5^8$ by multiplying in the quadratic algebra of $Y$ at 19 distinct residues of $x$. This suffices for both polynomial parts by their degree bounds and the unit Vandermonde determinant.

Keep the 36 variables with indices $0$ through $28$, $31$ through $36$ and $38$. Central differences of step five compute their derivative modulo 25 because $E$ is integral with unit denominators. For the resulting matrix $X+\omega Y$ take the integer determinant of
$$
                    \begin{pmatrix}X&2Y\\Y&X\end{pmatrix}.
$$
The norms are respectively 25 and 100 modulo 125. Each lifted determinant thus has valuation one in the unramified quadratic ring, which is determined by its residue modulo 25. The step used to find the centers is immaterial to this test.

The frame with rows $u,q,v,A,B,C$ has determinant of valuation 12, with leading code 21 in both cases. Newton iteration on the chosen square system from error of order $n\ge6$ gives a correction of order at least $n-1$ and new error of order at least $2n-2$. The derivative stays fixed modulo 25. All variables stay fixed modulo $5^5$, and the row $C$ has the uniform factor $5^8$. Factoring it out, the remaining determinant has valuation four and is unchanged modulo $5^5$. Thus the limit has full frame, and all original coefficients vanish. After inverting five the ambient coordinate change preserves independence.

For clarity on dimension, the 41 direct chart variables consist of the six rows and the five quartic coefficients. They cover nearby elliptic normal embeddings. Use a degree-two pencil whose cube is the given degree-six bundle, a finite étale choice in characteristic zero. Its coordinates and square-root generator yield the quartic presentation. Equivalently, the open of smooth binary quartics has one modulus, and matching a given degree-six bundle by translation leaves finitely many choices. The presentation therefore adds four dimensions for the quartic model and one for common frame scale. Thus rank at least 35 on the 36 equation coefficients bounds the dimension of actual embedded curves by $41-35-5=1$. This rank bound follows whenever it holds in the 44 rescaled variables, by the chain rule after inverting five. At the two Newton limits rank 36 gives reduced isolated points. One may also use the smooth local presentation by the pencil coordinates, square-root scaling and common frame scaling to read this on the Hilbert scheme. Isolation over the number field of the chart gives algebraic points and hence complex curves.

The two reduced images are distinguished by $\beta$. Quadratic conjugation adds two more, with $h$ of code 19 instead of 14. The [diagonal group of order 18](cyclic-elliptic-normal.md#4-distinguishing-the-curves) has trivial stabilizer on the reduced plane. Indeed preserving the first pair requires $i=j$ in the group indices, the second kills the sign, and the third forces $i=0$. Its translates retain this pairing of the axes, different from the pairing for the 4,608 curves above. They are also distinct from the earlier 18 with full reduced frame.

These distinctions persist in characteristic zero. An isomorphism identifying two generic images extends over good elliptic reduction, after choosing compatible origins and passing to a common extension, as in the [earlier count](cyclic-elliptic-eighth.md#5-simple-roots-and-exact-embedded-curves). The maps agree up to common unit under the identification since each frame has a nonzero reduction. Thus different reduced images, spans or span dimensions separate the generic curves. This proves the additional $4\cdot18=72$. The protected numerator restricts nontrivially to each since the images span the ambient projective space. No two independent actual motions follow.

## Replay

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_elliptic_triple_audit.py"
python "$d/cyclic_elliptic_triple_nine.py"
python "$d/cyclic_elliptic_triple_finite.py"
exe=$(mktemp)
g++ -O3 -std=c++17 "$d/cyclic_elliptic_triple.cpp" -o "$exe" && "$exe"
rm -f "$exe"
~~~

The audit includes the direct replay, which can also run alone. Use NumPy and SymPy with assertions enabled. The exact existence checks use the fixed polynomial directly and are independent of exhaustiveness of the finite search.
