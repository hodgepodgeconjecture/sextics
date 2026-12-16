# The two invariant fibers of the cubic pencil

**Result.** In the [marked pair chart](cyclic-quartic-full.md#1-reduction-to-a-finite-list-of-frames) on the fixed sextic, assume the initial characteristic-five curve is a smooth double cover of the parameter line and the bundle of weight one is $3K$, where $K$ is the pullback of $\mathcal O(1)$. Suppose the four rows have no common zero, have rank three, and span the plane tangent to the Fermat surface at an $\mathbb F_{25}$-point. If $B$ is a nonzero binary quartic, every characteristic-zero component specializing through these data has dimension at most one after removing presentation scales. Arbitrary ramification and deformations of the cover, bundle and rows are allowed. The initial coefficients may be algebraic over $\mathbb F_5$.

This completes the [trigonal calculation](cyclic-quartic-trigonal.md) for this type of plane. It also handles all four outstanding rank-one data of the [quadratic-field enumeration](cyclic-quartic-field.md). Together those results exclude a surface throughout that enumeration's chart. No assertion about the other initial bundles, singular reduction, or general projected spaces over the algebraic closure follows. The proof is for review, with a [finite replay](cyclic_quartic_invariant.py). It is not a Lean proof or a solution of the protected instance.

## 1. The initial maps and the three discs

Write $D=(st)^2(s^2+t^2)$, $d=s^2-t^2$, $R=stB$ and use row order $(v,T,x,y)$. Recall the equations
$$
\begin{split}
 dH&=\ell=T^3+vxy,\\
 0&=\sum X_i^6-DB^3+\frac57(vT^3xy+R(vy^3+T^3y)+R^2xy)
                 +\frac{25}{49}(st)^2H^2 .
\end{split}                                                        \tag{1}
$$
The four marks are the points over $d=0$. Use the second equation alone through precision 25 when taking unmarked derivatives.

The [degree and pencil proof](cyclic-quartic-trigonal.md#1-the-degree-and-the-ramification) through its identification of the two pencils works before imposing the parity of $B$. In that proof $B$ is proportional to $h^2 l$, where $h$ cuts out a fiber of the degree-three pencil, and $l$ vanishes at a mark. Since $B$ is binary the fiber is invariant under the hyperelliptic involution. On the pencil line this is a nonidentity involution, hence it fixes two values. Each fixed fiber consists of three distinct ramification points in our models.

Here are representatives for both fibers of each pencil. Use the [four explicit triples](cyclic_quartic_invariant.py) of binary cubics $k,g$ and linear form $l$ satisfying
$$
 k^3+3g^3=Dl^3,\qquad z^2=Z=kg,\qquad B=kl .
$$
In the degree-three bundle with section $U$ cutting out $\Delta$ over $k=0$ write $U^2=k$, $UW=z$, $W^2=g$. The pencil $[U:W]$ has degree three, has the required six special fibers by $U^6+3W^6=Dl^3$, and the involution acts by $W\mapsto-W$ in these coordinates. The two choices of the mark of $l$ distinguish the two pencils. The replay checks that for each, exchanging the two factors of $Z$ up to scalars occurs on the list. Thus both invariant fibers are represented, by uniqueness in the pencil proof. Both $d$ and $D$ are units along $\Delta$, and the four marks are unramified. The three forms $k,g,S=stl$ are independent.

Rescale the weight-one bundle to match $B$. With $\langle a,b\rangle=a^{[5]t}b$ the four rows are
$$
 nN+a k+b z,\qquad
 \langle n,n\rangle=0,\quad a,b\in n^\perp,\quad
 [a,b]^{[5]t}[a,b]=\operatorname{diag}(1,3).
$$
Here $n$ represents the rational radical and $N=N_0+\rho z$ is a section of $3K$, a unit along $\Delta$. The quotient Gram matrix is forced by independence of the four terms of the binary Frobenius form on the pencil. In a rational orthonormal quotient basis its change matrix $M$ satisfies $M^{[5]t}M=\operatorname{diag}(1,3)$, hence $M^{[25]}=M$. Take rational representatives by absorbing radical shifts in $N$.

Complete the frame by an isotropic $m$ orthogonal to $a,b$ pairing to one with $n$. Over the quadratic field this is done by orthogonal projection and subtraction of a multiple of $n$. In the varying presentation write the rows as
$$
 nN+a A+b J+mY .
$$
The initial values are $A=k,J=z,Y=0$. In characteristic five the pure sum is exactly $A^6+3J^6+N^5Y+NY^5$. Use any constant lifts of the frame. The difference of the pure sum from this expression is divisible by five. Include its quotient by five in the first divided error, together with $1/7$ times the three mixed terms of (1). Denote this polynomial by $F_1$.

## 2. The mixed second derivative

Use the [smooth presentation](cyclic-quartic-radical.md#all-the-unmarked-motions-in-the-symmetric-case), with the two scales removed. First consider just the quotient equation
$$
 A^6+3J^6-DB^3=0                                                     \tag{2}
$$
on the special fiber. The even inputs are a cubic, a sextic and a quartic with one scale removed. The nine odd inputs are the coefficient of $z$ in $A$, four binary coefficients in $J$ with its $z$ coefficient fixed, two odd coefficients in $B$ and the two Picard coordinates. Here parity uses the deck change combined with negating $J$. Take equivariant coordinates by averaging, valid since two is a unit. The derivative has ranks 12 and 6 on the two blocks. Denote the odd image in degree 15 by $O$.

The three odd kernel directions move the common divisor. Keep the cover fixed, strip $U$ off $k,z$ and $U^2$ off $B$, then multiply back by $h,h,h^2$ for any nearby divisor $E=(h)$ of degree three, changing the bundle to $\mathcal O(\Delta+E)$. The even kernel consists of
$$
 (\dot A,\dot Z,\dot B)=(V,2gV,2lV),\qquad V\bmod k
$$
as in the [conic calculation](cyclic-quartic-field.md#3-a-conic-through-order-four-with-a-fifth-order-obstruction). The even quadratic obstruction is $3k^4V^2$ modulo the even image. It gives one nonsingular ternary quadratic $Q(V)$. The replay also checks that its restriction to $d$ times linear forms is nonsingular. It is diagonal in evaluation at the three roots of $k$ over the algebraic closure. Indeed products divisible by $k$ give multiples of $k^5$ already in the image. All three diagonal weights are nonzero.

Use three local discs about $\Delta$. On each take the zero of the varying $J$, which is simple, and denote the value of $A$ there by $P_i$ in a local frame. Use the cover generator at that zero as $u_i$. At the starting point $\dot P_i=-V(t_i)$ since $Z$ changes by $2gV$, and the three $\dot u_i$ freely move the divisor. The $P_i,u_i$ can be taken even and odd respectively. For $P_i$ one can average the trivializations, leaving its zero condition unchanged. These are six coordinates on the germ obtained by solving the 18 pivot equations. Choose the pivots respecting parity.

**Mixed derivative.** Project the odd derivative differentiated along $V$ on the three odd kernel vectors modulo $O$. The resulting map on the tensor product has rank three and the same kernel as
$$
  (V,\dot u)\longmapsto (V(t_i)\dot u_i)_{i=1}^3.
$$
The replay verifies equality of row spaces by computing multiplication modulo $k$. It differentiates the columns including both Picard columns, using the coefficient linear in $V$. The even directions are independent of the divisor parameters at the base point. Pivot corrections have no effect on this calculation modulo the initial image. Write $O^+$ for $O$ with these mixed columns adjoined. The replay checks that $O^+$ is a nine-space inside $k^2 H^0(\mathcal O(9))$, of codimension one there.

We need the following refinement for movements of unequal orders. After pivot elimination the residual equations have the form
$$
 \Phi(P,u)=\sum_i P_i u_i L_i(u)+O((P)^2),                             \tag{3}
$$
where the odd projections of $L_i(0)$ are independent and their even projections vanish. The notation for the remainder means the square of the ideal of all three $P_i$. Indeed $\Phi(0,u)=0$ by the moving-divisor family. At every such datum with $u_i=0$ there is an infinitesimal variation with $\dot P_i\ne0$ and the other $\dot P_j=0$. To see it, move just that branch value of the double cover. Off the ramification point identify the covers infinitesimally at fixed base coordinate. Near this point the change of the old parameter $z$ has a simple pole with nonzero leading coefficient, from differentiating $z^2=Z$. Write the two quotient sections locally as $z f,z g_1$ with $f$ having a simple zero and $g_1$ a unit, and $B=z^2 b_1$. On the punctured disc change the weight-one gluing by the ratio of the new local parameter to the transported old one. The new sections are the new parameter times the transported $f,g_1$ and its square times the transported $b_1$. These extend across the disc, since the infinitesimal changes have at most simple poles. The equation holds by restriction to the punctured disc and homogeneity. The change in the double-zero row has nonzero value, unaffected by moving the simple zero. At other zeros the common zero persists. This construction works also over a varying divisor fixing the indicated point. Consequently the $i$th linear column vanishes on $u_i=0$, giving (3). The constant terms of its factors are the mixed calculation above.

In particular, if the minimum order of $P$ on a trait through the starting point is $r$ and the equation holds through order $2r$, all $P_i u_i$ have order at least $2r$ by independence. The even equation then requires $Q(V)=0$ for the leading displacement. If every leading value of $P$ is nonzero, the odd equations factor through $u$ by parity. Their linear matrix after removing order $r$ is injective at the point. More precisely on substituting $P_i=\pi^r P'_i$, the odd residual is $\pi^r$ times a matrix on $u$ of full column rank when all $P'_i$ are units. Thus the odd inputs have order at least $j-r$ if (2) holds modulo $\pi^j$. This also holds before pivot elimination, since the pivots were solved equivariantly. When using this statement in mixed characteristic below, only the ring modulo five is in use.

## 3. A divided equation that survives ramification

Work on the flat closure of any proposed horizontal component in the smooth chart, locally completed at the starting point. As in the [dimension argument](cyclic-quartic-moving-divisor.md#working-on-the-whole-special-fiber-germ), a generic dimension at least two requires a special component of dimension at least two. All equations derived by dividing by five below are first derived on the flat closure. Only then pass to the reduced special component.

On each disc use $X=J/N$ as local parameter, $V=A/N$ as a function of $X$, and $C=B/N^2$. In this section $V$ denotes the local ratio. Write
$$
 Y=cN+a_1 A+b_1 J+Y_\perp
$$
using a fixed complementary two-space of sections. The initial subspace $\langle N,k,z\rangle$ is exactly the sections taking a common value after division by $N$ at the three points. Thus the two differences of values detect the complement. Take the small solution $q_i$ of
$$
 V'(q_i)^5 V(q_i)+3q_i=0,\qquad p_i=V(q_i).
$$
The derivative is a unit. The order of $p_i$ equals that of $V(0)$ since $q_i$ is a small multiple of $p_i$ here. The ideal of $p_i$ equals that of $P_i$.

In the full special fiber, including nilpotents,
$$
 Y_\perp=0,\quad c+c^5=0,\quad a_1+p_i^5=b_1+3q_i^5=0,\quad C=\widehat C_i
                                                                         \tag{4}
$$
where $\widehat C_i$ has a double zero at $q_i$. To verify this set $w=X-q_i$. Modulo five,
$$
 V^6+3X^6=p_i^5 V+3q_i^5 X+
 w^5\left(\left(\frac{V-p_i}{w}\right)^5 V+3X\right).
$$
The parenthesis vanishes simply at $q_i$. With the same lifted expression use a cube root of a unit to write its product with $w^5$ as $D\widehat C_i^3$, matching the initial $C$. To prove (4) induct on the maximal ideal in the special fiber. At the next order, the difference of the cubes is a unit times $X^4$ times the difference. The other terms are the three scalar errors of (4) multiplying $1,V,X$, and $Y_\perp/N$ at that order. The fifth power of the latter contributes nothing. Evaluation at the three centers gives common values for $Y_\perp/N$, forcing this complementary section to vanish. Independence of $1,V,X$ modulo $X^4$ at the starting point and injectivity of multiplication by $X^4$ give the other assertions.

In the reduced special fiber the three $p_i$ are therefore equal to a common $p$ and the three $q_i$ to a common $q$. On $p=0$ we have $Y=0$, $P=0$, so the maps belong to the moving-divisor family of Section 2 with arbitrary free section $N$. At $P=0$ the pivot equations already give exactly that family.

The errors in (4) are multiples of five on the flat closure. Divide (1) in these coordinates by $N^6$, use the preceding decomposition and divide the errors by five. The difference of cubes then vanishes modulo $w^4$ on reduction. Up to the resulting local span of $1,V,X$, the remaining terms are
$$
 F_1/N^6 + Y_\perp/(5N) + \text{binomial corrections}.                 \tag{5}
$$
The binomial corrections come from expanding $V^5,X^5$ at $p_i,q_i$ and the fifth power of $Y/N$. They vanish at $p=0$ and to first order in $p$ modulo $w^4$. Indeed the divided term linear in a center contains $w^4$, higher terms have at least two center factors, and the coefficients of $Y/N$ in (4) start in degree five in $p$. The squared term of (1) has zero reduction at this step. At $p=0$ the divided complementary section is zero. Evaluate at the centers as before, since $F_1/N^6$ there is the same constant and the divided coefficient of $1$ is common. The same conclusion holds modulo $(p)$ on the reduced component. These conclusions use the direct summand of sections chosen above, which persists by a unit minor.

At $E=\Delta$ define $c_{ij}$ as the coefficient of $X^i V^j$ in the part of $F_1/N^6$ independent of $R$ at $Y=0$. Define $m_{ij}$ similarly for the coefficient of $R/N^2$. Only integral divided coefficients with $2\le i+j\le4$ of the pure term are needed. Set
$$
 \beta=c_{20},\quad\delta=c_{30},\quad\zeta=c_{11},\qquad
 \chi=m_{00},\quad\omega=m_{10}.
$$
Now $V=X^2 N/g$, $C=X^2l/g$, $N=N_0+\rho z$. Eliminating $X^2$ by $V$ and taking the cubic term in (5) gives
$$
 \zeta N_0+(\delta-\rho\beta)g+(\omega-\rho\chi)S=0\pmod k .           \tag{6}
$$
Indeed $N=N_0(t_i)(1+\rho X)+O(X^2)$ there, and binary functions of the base have no linear term.

## 4. The finite list needed for a surface

At each mark off the divisor the cubic in the free value of $N$ is nonzero as a polynomial by the [line argument](cyclic-quartic-moving-divisor.md#effect-of-the-marks). At $E=\Delta$ this leaves finitely many choices of the four values, hence of $\rho$ and the two marked values of $N_0$. If $\zeta\ne0$, equation (6) then determines $N_0$ up to $k$ and a mark fixes the last scalar. Thus only finitely many such points occur at $E=\Delta$. If $\zeta=0$, independence of $k,g,S$ requires $\delta=\rho\beta$ and $\omega=\rho\chi$.

The replay enumerates the 3,276 rational radical points and the twenty nonisotropic lines for $b$ in each quotient. Its orthogonal line supplies $a$. Normalize to norms $3,1$ respectively. The two remaining scales run independently over sixth roots of unity.

* If $\zeta=\beta=\chi=\delta=\omega=0$, there are 120 flags with support $v,x$ and six with support $x,y$. The first are [already excluded](cyclic-quartic-field.md#6-why-ramification-cannot-rescue-the-second-orientation), including arbitrary algebraic $N$. In the latter $T$ is proportional to $z$, $v$ to $k$, and $x,y$ to $N$. The marks require $N^2$ proportional to $g z$ with the same nonzero constant. On each pair of sheets the two values differ by a factor with square $-1$. Taking the fourth power of their difference divided by the difference of the $z$ values gives $\rho^4$ proportional to $g/k$ independently of the sign choice. These ratios differ at the two marks.
* With $(\beta,\chi)\ne(0,0)$ there are 492 flags satisfying $\zeta=\beta\omega-\chi\delta=0$ before the two scales. Absorb the forced $\rho$ in $b$ by $b\gets b+\rho n$. The new initial $N$ is the binary cubic $N_0$, and $\zeta=\delta=\omega=0$ for this frame. Choose the complementary $m$ anew. Of $492\cdot36$ scaled frames per model, 2,736 pass the marks. At each base mark the two cubics in $N_0$ must have a common root. The gcd calculation includes all roots over the algebraic closure.

Write $L=c_{02}k+\zeta z+\beta g+\chi S$. For all 2,736 frames $L$ does not vanish at all four marks. This also holds whenever $\zeta\ne0$ by taking the difference on the sheets. No other frames are needed through the starting points in question.

## 5. Odd errors on the fixed divisor

We give a test used twice below. In a shifted frame of Section 4 consider the odd coefficient of $F_1$ on the initial sections, as a polynomial in the binary cubic $N_0$. Test membership in
$$
 O^+ + \langle N_0^5\rangle.                                         \tag{7}
$$
In fact every transverse column $N_0^5 Y$ has its odd coefficient in this space. The coefficient of $X$ in the divided pure term gives just a multiple of $N_0^5$, and the terms with $X^5$ or $X V^5$ give multiples of $Z^2$ times cubics or of $k^5$, respectively, already in $O$. After removing these, the coefficient of $z$ is divisible by $k^2$ by $\zeta=\delta=\omega=0$. Since $N_0$ is a unit along $\Delta$, the extra column cannot help on this subspace. Apply the single functional on $k^2 H^0(\mathcal O(9))$ annihilating $O^+$.

The replay expands each term $X^i V^j (R/N^2)^h$ with odd $i$. After division by $z k^2$ the polynomial factor is
$$
 Z^{(i-1)/2} k^j(kS)^h N_0^{6-i-j-2h}/k^2 .
$$
It checks vanishing of every higher coefficient on unrestricted cubics and nonvanishing of the leading part on the two directions $d$ times linear forms. Here are the results for each of the four models.

| Support of $n$ | Frames | Leading degree on the marked plane |
|---|---:|---:|
| $T,x,y$ | 144 | 3 |
| $v,T,x,y$ | 1,296 | 2 |
| $v,T,x$ | 1,296 | 0 |

Thus (7) fails generically on each marked affine plane. In the last row it fails everywhere.

## 6. Components on which $p=0$

Consider a general point of a reduced special component of the horizontal closure. A trait through it in mixed characteristic supplies the necessary divided equations, by normalization at the generic point as in the [moving-divisor argument](cyclic-quartic-moving-divisor.md#working-on-the-whole-special-fiber-germ). Write $\pi$ for a uniformizer, $e$ for the order of five. Let $r$ be the minimum of $e$ and the orders of $P_i$ on this trait. By (4), $Y$ has order at least $\min(e,5r)$. Equation (2) holds modulo $\pi^{\min(e,5r)}$.

### Moving $E$

If $E$ moves, at least one $u_i$ has nonzero residue at the general point. If $r<e$, (3) forces each leading displacement to vanish at such an index, since the three columns remain independent. If $5r<e$, (4) would force all leading $p_i$ equal, impossible. Thus $5r\ge e$.

Use a lifted frame with $n$ on the pure sextic plus $(5/7)vT^3xy$ and $a,b$ tangent there, possible by the unit transverse derivative. This removes the constant and linear errors of that polynomial. On each disc the divided equation modulo the fourth power of the moving divisor is
$$
 N^5 Y_e+h^2 N^4 L+h^3 N^3 M+\text{correction}=0 .                     \tag{8}
$$
Here $Y_e$ is the reduction of $Y/5$, $M$ is the cubic term on the fixed stripped rows plus the first variation of the coefficient of $R$ times $S$, and $h$ cuts out $E$. This follows from the expansion of Section 3 at order $e$. The only possible correction comes from $p_i^5 V+3q_i^5 X$ when $5r=e$. It is zero at every moving point. At a fixed point of $\Delta$ the ratio of the two stripped rows vanishes, so $V$ has order two in $X$ and $q_i$ has higher valuation than $r$. The correction therefore vanishes on $2E$ in all cases.

Consequently $Y_e$ vanishes on $2E$. If zero, (8) forces the fixed nonzero $L$ to vanish at the moving points, impossible. Otherwise $\mathcal O(\Delta+E)=\mathcal O(2E)$ by degree, so $E$ moves in the pencil. All three points then move, so the correction is zero. Write $Y_e=m_0 h^2$. As in the [pencil argument](cyclic-quartic-moving-divisor.md#a-moving-pencil), $m_0 N+L=h Z_1$, where $Z_1$ is in the stripped pencil and $Z_1 L=m_0 M$ on $E$. Thus $Z_1/m_0$ is fixed modulo $h$ for general $E$. The free directions for $N$ lie in $\langle L,h^2\rangle$. At the marks $N$ has finitely many possible values. A surface would require the evaluations of $L,h^2$ to be dependent for general $h$. The squares span at least two evaluation directions since $k,g$ have independent values, and $L$ does not vanish at all marks. This excludes a surface.

### Fixed $E=\Delta$

For a surface the general $N_0$ would vary over an entire affine plane with the two marked values fixed, by Section 4. Work at this general point, using the shifted frame. Write $N_i=N_0(t_i)$ and $L_i=(\beta g+\chi S)(t_i)$ at the roots of $k$. At least one $L_i$ is nonzero. Any pair of the three $N_i$ is independent as affine coordinates, since $d$ is a unit and the three roots are distinct.

If $5r>e$, equation (8) has no correction. Then $Y_e$ is a multiple of $k$ since its divisor contains $2\Delta$. Comparing the next term gives $L_i$ proportional to $N_i$ simultaneously, impossible generically. If $5r<e$, (4) gives a common nonzero leading value of the $p_i$. Hence the leading binary displacement $V_1$ of Section 2 is proportional to $N_0$ modulo $k$. Equation (3) through order $2r$ requires $Q(V_1)=0$, impossible on the general marked plane by the restriction of $Q$.

Suppose $5r=e$. The same quadratic condition holds. Comparing the coefficient of $k$ in (8), where $Y_e$ is again a multiple of $k$, gives
$$
 V_1(t_i)^5 = \lambda N_i^4(L_i-\mu N_i)                               \tag{9}
$$
for a common nonzero scalar $\lambda$ and some $\mu$. Indeed the leading $p_i$ equal $-V_1(t_i)/N_i$ and the $q_i$ have higher order. All three entries of $V_1$ must be nonzero at the general point. If entry $i$ vanishes, substitute $\mu=L_i/N_i$ into $Q(V_1)^5=0$. For the other two indices $j$ the remaining terms are nonzero weights times the squares of
$$
 N_j^4(L_j N_i-L_i N_j).
$$
These two polynomials cannot be proportional if both nonzero, by the distinct affine factors of multiplicity at least four. They cannot both vanish identically since not all $L_i$ vanish. This proves the claim.

By Section 2 the odd inputs now have order at least $e-r$. At order $e$ the odd coefficient of the pure quotient equation can contribute only $O$ plus the mixed image. Indeed at order $e-r$ the odd part is a kernel vector, the first even change has order $r$ with tangent $V_1$, and higher products do not enter. Take unramified reference lifts with $A,B$ even and $J=z$ so the reference quotient equation has no odd error. Changes of $N$ only enter the transverse term and the divided error at their initial values. Hence (7) is necessary, contradicting Section 5.

## 7. Components on which $p$ is not identically zero

Take an irreducible reduced special component through the starting point on which $p$ is nonzero generically. In its local ring all $P_i$ are $p$ times units and $Y$ has a factor $p^5$ by (4). In particular the quotient equation, hence also the pivot residual (3), holds modulo $p^5$. Divide (3) by $p$. The independent columns imply $u_i=0$ on the boundary $p=0$. Thus this boundary has fixed $E=\Delta$. It must have dimension at least one for a surface, by the principal ideal theorem. This excludes $\zeta\ne0$ already.

Use the shifted frame for the other cases. The condition of belonging to the moving-divisor family on $p=0$ is intrinsic, since the frame change preserves the quotient sections when $Y=0$. Alternatively repeat (4) in the shifted frame. Consider an equal-characteristic arc in the reduced component from a boundary point with $p$ nonzero generically, writing $r$ for its order. Such arcs exist by taking a curve section and normalizing. By (3) and odd parity, all odd quotient inputs vanish through order $r$, since $5r>2r$ and the three leading values are nonzero. Through order $r-1$ only $N$ varies. The leading even displacement at order $r$ is $V_1=-N_0$ modulo $k$, using $p$ as the leading scalar. This follows from $P_i/N_i=p$ to this order in the initial trivializations. A multiple of $k$ is a scale change. Choose the scale so $V_1=-N_0$.

### First variation of the divided cubic

The initial odd coefficient of $N$ is zero after shifting. It stays zero below order $r$ by (6), since $(\beta,\chi)\ne(0,0)$. At order $r$ write it as $p\,\dot\rho$. Through that order set $k'=k-2p N_0$. Then $Z'=k'g$, $B'=k'l$ and $A=k'+pN_0$. In the linear variation one may equivalently use $n'=n+p a$ and $A'=k'$ in the divided error.

To justify the cubic comparison, $Y_\perp/5$ in (5) vanishes modulo $p$ on this arc. At order $r$ it contributes an initial global section divided by $N_0$. This belongs locally to $\langle1,V,X\rangle$ modulo $X^4$. After subtracting a constant to kill its value and a multiple of $z/N_0$ for the odd part, the remaining binary numerator is a multiple of $k$ modulo fourth order on the disc. Here and in this comparison the span is taken separately on each disc. The binomial corrections of (5) have higher order modulo the fourth power. Replacing $V$ by $V-p$ does not change the span. In the divided polynomial replacing $n$ by $n+p a$ differentiates the displayed coefficients by ordinary substitution. The subtracted pure $V^6$ has no effect at the needed degrees, since its first variation starts at degree five. With $X=J/N$ the same elimination of $X^2$ as in (6) gives
$$
 2c_{12}N_0 + (c_{31}-\dot\rho\beta)g+(m_{11}-\dot\rho\chi)S=0
 \pmod{k}.                                                          \tag{10}
$$
Variations in the roots, or lower variations of the even part of $N$, multiply zero initial coefficients in this equation.

For all 1,296 four-coordinate frames $c_{12}=0$ and $c_{31}\chi\ne m_{11}\beta$, impossible. For the 144 frames with support $T,x,y$, $c_{12}\ne0$ and the marked evaluations of $k,\beta g+\chi S$ are independent. Hence (10) and the finite marked values leave finitely many $N_0$ on the boundary, again insufficient for a surface.

### Exchange at the last 1,296 frames

The shifted frame for support $v,T,x$ has $a$ supported on $y$, $b$ on $v,x$, and
$$
 n_v^6=n_x^6=1,\quad n_T^6=3,\quad b_v/n_v=-b_x/n_x .
$$
Thus negating $J$ interchanges $v/n_v$ and $x/n_x$. The complementary vector $m$ can be chosen in the fixed plane of this exchange. The pure equation and the marks are invariant, and the unmarked special equation is $A^6+3J^6+N^5Y+NY^5-DB^3=0$. Lift the frame with the same exchange, taking the two sixth roots exactly. Use the exchange together with the deck change, so $N,Y,A,B$ are initially even and $J$ odd as sections. In the presentation the eleven odd variables are the previous nine and the odd coefficients of $N,Y$.

We give the rank argument in detail because rank drops at the original point. Use the sixteen odd equation rows and one odd mark. Each marked cubic has simple roots by the replay. The odd $N$ change is detected by this mark since the two cubic polynomials on opposite sheets are identical, their derivatives are nonzero and the sheet coordinate is a unit. At the initial point the odd derivative has rank eight. Its unmarked image is $O+\langle N_0^5\rangle$ and the odd $N$ supplies a pure mark direction. Its kernel has three directions, the odd quotient kernel corrected using this last variable.

On an arc as above consider the odd derivative of the special equations. Its first change on that kernel, modulo the initial image, at order $r$ is the mixed map with $V_1$ from Section 2. Indeed up to lower orders the varying even $N_0$ changes only the transverse column and the mark corrections. One can adjust the three kernel vectors by the odd $N$ column on the varying reference with just this even $N_0$ changing. This column is unmarked zero there. At order $r$ the unmarked pure quotient has the stated even displacement and $Y$ still vanishes. The induced mixed map has rank three since $V_1$ is a unit at all three points and $N_0^5$ is independent of $O^+$. After dividing the three corrected columns by order $r$ the limiting unmarked span is precisely (7), of dimension ten, with one further pure mark row.

The same rank argument first shows that the odd variables of the arc are identically zero. They have order at least $r$ since the quotient odd inputs vanish through that order, $Y$ has order at least $5r$, and the odd change of $N$ is zero below $r$. Factor the odd equations as a matrix times the odd variables. By parity this matrix differs from the derivative at zero odd inputs by terms of order at least $2r$ in the arc parameter. The preceding rank-eleven minor therefore still works over the arc field, forcing all odd inputs to vanish. If the component escaped this fixed locus, a curve section escaping it would give such an arc. The rank-eleven test also holds at its general point.

Finally at that general point a mixed-characteristic trait must have its odd displacements divisible by five. The odd pure equation and odd mark vanish identically at zero odd inputs and their combined differential is injective. The first smaller displacement would therefore be a kernel vector. Dividing the odd equations by five requires the first error column to belong to their image. But along the equal-characteristic arc the limiting image after the three column divisions has unmarked part (7). By the **constant** nonzero test in Section 5 the added error increases rank there. The corresponding augmented minor is nonzero generically, a contradiction. This last step uses the mixed terms of the fixed sextic, without assuming the exchange preserves them.

This exhausts the special components through the indicated invariant fibers and proves the dimension bound.

## Replay

Run from the repository root. The first two programs check the prior pencil classification and the four models, including the earlier exceptional support. The last checks the mixed tensor, the four marking searches, the divided odd polynomials and the boundary tests.

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/cyclic_quartic_trigonal.py"
python "$d/cyclic_quartic_field.py"
python "$d/cyclic_quartic_invariant.py"
~~~
