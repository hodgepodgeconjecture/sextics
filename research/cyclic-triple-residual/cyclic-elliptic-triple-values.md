# All nonzero values at the ramified mark

**Result for review.** Keep the [triple-root plane](cyclic-elliptic-triple.md) on the [fixed sextic](../../data/cyclic-triple-residual/instance.rec). Suppose the elliptic source has smooth reduction at five, the reduced projection is birational and the common divisor of $u,q$ is $4P$ with $2P$ the fiber over zero of the residual pencil $x=u/q$. Require $v$ to be a unit at $P$. In the reduced frame $u=x^3,q=x^2$, **any lift to characteristic zero has $v(P)=3$ on reduction**. Arbitrary coefficient ramification is allowed.

Together with the [moving-branch bound](cyclic-elliptic-triple-branch.md) this gives dimension at most one for any actual family through such a lift. In particular, it rules out two motions in this configuration. It gives no certificate.

## 1. The scale when the value differs from three

Use $e=5$, $\nu(e)=1$, $\Psi=7F_* /(2e)$, the rows $A,B,C$ and the [normalized pencil](cyclic-elliptic-triple-branch.md#1-the-scale-of-the-moving-branch). Write $Y^2=H(x)$, so $H_0=0$ on reduction and $H_1$ is a unit. The odd part of $v$ is nonzero by birationality. As in the earlier argument it cannot be just a multiple of $xY$, since this forces $H_1=0$ on reduction. Normalize $[Y]v=1$. Put $V=\overline{v(P)}\ne0$ and assume $V\ne3$. On reduction $C=0$ and
$$
                  2(x^5A+B)=3xv^2+(3x^2+2x)v+x^6.
$$
The odd coefficients of degrees two through four give
$$
 v=3+2x+(V-3)(1-\beta x+\beta^2x^2-\beta^3x^3)+(1+\beta x)Y.
$$
In particular $B_0=0$ in both entries, the scalar slope of $B$ is $V-V^2$, and $[Y]A=-(V-3)\beta^4/2$. If $\beta=0$, the scalar constant of $A$ is nonzero, since otherwise $H_3=H_4=0$ by degrees four and five, violating smoothness of the binary quartic.

Use the largest $\delta\le1$ as in the linked argument. With $\eta=\nu(H_0)$ on the lift and $\sigma=\min(\eta,\delta)/2$, give $x,Y$ weights $\delta,\sigma$ and require the individual terms of $u,q,eA,B$ to have orders at least $3\delta,2\delta,3\delta,\delta$. Then
$$
          3\delta\le1+\sigma\quad(\beta\ne0),\qquad
          3\delta\le1\quad(\beta=0).
$$
Thus $\delta\le2/5$. Choose $T,S$ of orders $\delta,\sigma$ and use
$$
  X=x/T,\quad y=Y/S,\quad
  U=u/T^3,\quad Q=q/T^2,\quad L=eA/T^3,\quad M=B/T,\quad N=C/T^{11}.
$$
For $\eta<\delta$ take $S^2=H_0$ so $y^2=1$ on reduction. Otherwise take $S^2=TH_1$ so $y^2=X+z$ on reduction. The same weight estimate gives integrality of $N$ since $V$ is a unit. Now $\epsilon=e/T$ has positive order. The coefficient of $X$ in $L$ has order at least $1-2\delta>0$. Thus the initial forms are
$$
 \begin{aligned}
 U&=X^3+G X+C_0,\qquad Q=X^2+A_1 X+D,\qquad L=B_*,\\
 M&=(V-V^2)X+W,\qquad
 N=n_3 X^3+n_2X^2+n_1X+n_0+(n'_1X+n'_0)y ,
 \end{aligned}
$$
where $G,C_0,A_1,D,B_*,W$ are linear combinations of $1,y$. Here $C_0,A_1$ denote coefficients of the scaled polynomials only. The equation is
$$
 P=V^2Q\big(U^3+3(U+L)^3\big)+VUQ^4-Q^5M=V^5 N.                 \tag{1}
$$

## 2. A uniform polynomial calculation

For $y^2=X+z$ write the polynomials in $y$:
$$
 \begin{aligned}
 U&=y^6+f y^4+g y^3+h y^2+i y+j,\qquad f=-3z,\\
 Q&=y^4+r y^3+d y^2+s y+m,\quad
 L=b y+c,\qquad M=(V-V^2)y^2+p y+w .
 \end{aligned}
$$
The right side of (1) has degree at most six and no degree five. With $R=P/Q$, the equations are exactly $\deg R\le2$ and $R_1+rR_2=0$. Over the algebraic closure the following list is exhaustive.

* If $r\ne0$, dilate $y$ to make $r=1$. Then
  $$
    U=(y-2)^2(y+1)^4,\quad Q=(y-2)(y+1)^3,\quad L=0,\quad
    M=V(y-2)(y+1)-V^2(y-2)^2.
  $$
* If $r=0$, then $Q=X^2$, $M=(V-V^2)X$, $L=c$ and $U=X^3$ when $c=0$. The only other possibility is
  $$
             V^2+V+1=0,\qquad U=X^3+(2V-1)c,\quad c\ne0.            \tag{2}
  $$

Here are details of the [symbolic calculation](cyclic_elliptic_triple_values.py) and [row reduction](cyclic_elliptic_triple_values.cpp). For $V\ne2$ divide $R$ by $V(1+2V)$ and put $t=V/(1+2V)$. This is a variable with $t\ne0,3$. After rescaling the free $p,w$ the polynomial is
$$
    t\big(U^3+3(U+L)^3\big)+(1-2t)UQ^3-Q^4\big((1-3t)y^2+p y+w\big).
$$
Degrees 17 through 12 solve for $p,w,g,h,i,j$ in order, with constant unit slopes. Divide the remaining ten equations by the common factor $t$. For $V=2$ keep $R$ unscaled and instead solve the six degrees for $p,w,s,m,b,c$, again with constant unit slopes. This avoids division by the vanishing coefficient of $g$.

Use the three charts $(r,f)=(0,0),(0,1),(1,f)$ by dilation, dividing $U,Q,L,M$ by the corresponding powers $6,4,6,2$ of the dilation factor. The table gives values and exponents in the stated order of the variables. Each test verifies that the indicated power of the difference from the displayed value vanishes. A dash leaves the coordinate free.

| Case | $(r,f)$ | Variables | Values | Exponents |
|---|---|---|---|---|
| variable $t$ | $(0,0)$ | $c,b,m,s,d$ | $-,0,0,0,0$ | $-,4,5,6,9$ |
| variable $t$ | $(0,1)$ | $c,b,m,s,d$ | $-,0,4,0,4$ | $-,3,9,5,9$ |
| variable $t$ | $(1,f)$ | $c,b,m,s,d,f$ | $0,0,3,0,2,4$ | $3,3,10,10,10,10$ |
| $V=2$ | $(0,0)$ | $j,i,h,g,d$ | $0,0,0,0,0$ | $3,3,5,6,9$ |
| $V=2$ | $(0,1)$ | $j,i,h,g,d$ | $3,0,2,0,4$ | $5,5,5,5,9$ |
| $V=2$ | $(1,f)$ | $j,i,h,g,d,f$ | $4,2,4,1,2,4$ | $9,5,10,9,10,10$ |

The reduction uses weights $6,5,4,3,2$ for the first five variables in each row, two for $f$ when free and one for $t$ when present. Starting with the column 1, append at weight $k$ the variables times retained columns of complementary weight. Impose the input equations at their maximum weights and commutations $x_i(x_j D)=x_j(x_i D)$ using the multiplication tables already obtained in lower weights. Eliminate starting with the new columns. Each surviving column represents a monomial, and every computed product equals its expression in these columns on the required locus.

Cancellations of the top weight can produce identities among old columns. Propagate them by multiplication up to the current weight, then substitute the triangular relations in all retained products. For the variable $t$ also eliminate on the products $(t-a)D$ for $a=3,0$, keeping the corresponding combinations of the $D$. Whenever the products reduce to zero, their preimage gives a valid new identity since $t-a$ is invertible on the locus. Start this step at weight 18 for $r=1$ and 16 otherwise. Iterate until no new relations arise at that weight. These rules only require implications from the input equations. They use no independence assumption about the columns. Through weight 28 the six tests retain respectively $1109,979,1712,49,44,75$ columns. The tables suffice to reduce all 30 indicated powers to zero.

Back substitution gives the displayed polynomials. In the $r=0$ rows with variable $t$ one has $U=X^3+tc$, and the coefficient of $y^6$ in the normalized $R$ is
$$
          t c^2(3t^2+9(t+1)^2)
             =4t c^2(V^2+V+1)/(1+2V)^2.
$$
At a primitive value $t=2V-1$, giving (2). The same classification applies separately to the two sheets of $y^2=1$. Indeed on each sheet introduce a fresh variable $Y'$ by $X=(Y')^2$. Equation (1) then has the required shape with $r=f=0$, including the missing degree five. This use of the classification requires no relation between the sheets.

## 3. Applying the list

When all small coefficients vanish, $U=X^3$, $Q=X^2$, $L=0$, $M=(V-V^2)X$ in the original scaled variables. This contradicts maximality of $\delta<1$. In the separated case the conclusion holds if both sheets have $c=0$, by invertibility of evaluation at the two signs.

The factorization with $r=1$ is impossible by the [second rescaling at the triple and simple marks](cyclic-elliptic-triple-branch.md#4-excluding-the-triple-and-simple-marks-after-rescaling). To check that argument for the present $V$, the six jet columns are unchanged, $L$ reduces to zero, and its $Xy$ and higher scalar terms have order at least $1-\delta=\nu(\epsilon)$ by the same infinity bound on $[xY]A$. In fact at infinity $q$ has order at least $\delta-\sigma$ and $u$ is a unit, so the pure $u$ term gives $\nu([xY]A)\ge\delta-\sigma$. The leading $M$ vanishes at 2 and has value $-9V^2$ at $-1$. At $-1$ the leading coefficients of $U,Q$ are $9,-3$ in degrees four and three. After making both monic by local parameter and frame scales, the new $M$ value is minus the square of the new $v$ value. This follows also from the degree-15 cancellation there. Thus the [triple-mark polynomial](cyclic-elliptic-triple-split.md#3-a-necessary-cubic-at-the-triple-mark) is unchanged after division by the square of a unit. Its forced cubic jet of $N$ is nonzero. At 2 the frame $v=1$ is available, so the incompatible simple-mark equations are unchanged as well. No subsequent step needs the value three.

It remains to exclude (2). Direct substitution into (1) gives $P=2V c^3X^2$. In the separated case the shared quadratic coefficient of $N$ therefore forces $c_+^3=c_-^3$, so both are units if either is. In the merged case $c$ is a nonzero scalar. In both cases
$$
                            1-2\delta>\sigma .
$$
Indeed $\sigma\le\delta/2$ and $\delta\le2/5$. Equality requires the merged scale, $\delta=2/5$ and $\beta\ne0$. Then the nonzero $[Y]A$ would give a nonzero $y$ coefficient in $L$, excluded above.

## 4. The six high coefficients at a primitive value

Work through order $\sigma$, meaning modulo elements of order strictly greater than $\sigma$. This quotient has characteristic five. The following comparison uses the free pair basis $1,y$ before taking any further initial form. In it $y^2$ is affine in $X$ through this order, since the terms of degree at least two have order at least $2\delta-2\sigma>\sigma$. Write $B$ for the actual constant pair of $L$ in $X$ in this section. Then
$$
 \begin{aligned}
 L&=B,\qquad v=v_0+S y,\qquad M=W+M_1 X,\\
 Q&=X^2+A_1X+D,\qquad U=X^3+G X+C_0 .
 \end{aligned}
$$
Here $v_0$ is scalar and all other free coefficients may be pairs. The displayed expressions use $1-2\delta>\sigma$, $\delta>\sigma$, and the exact normalizations of $u,q,v$. The coefficients of $X^{10},\ldots,X^5$ in
$$
             v^2Q\big(U^3+3(U+B)^3\big)+vUQ^4-Q^5 M                 \tag{3}
$$
vanish through order $\sigma$. Indeed the $v^5 N$ term contributes only through degree three since $v^5=v_0^5$ to this order. The terms omitted from the [original expansion](cyclic_elliptic_triple_audit.py) carry $T$, $\epsilon$, $e$ or higher orders. In particular the mixed $u^2$ term carries $T$ and the pure $u$ difference carries at least $T^4$ after scaling. Pair reduction preserves these bounds.

Choose a lift $V_*$ of $V$ satisfying $V_*^2+V_*+1=0$. Compare (3) to the model with the **actual** $B,M_1$ and
$$
      (W,G,C_0,A_1,D,v)=(0,0,(2V_*-1)B,0,0,V_*).
$$
The model gives exactly
$$
                  2V_* B^3 X^2+(V_*-V_*^2-M_1)X^{11}
$$
to the stated precision. The pair $B^3$ has degree at most one in $X$ through this order, even when the two constants on the separated sheets differ. Thus all six compared coefficients vanish for the model too.

With $B$ held fixed the six rows in descending order have derivative in the indicated six variables with determinant
$$
                                  (V+2) B^4
$$
on reduction, as checked in the replay. For separated sheets evaluate at both signs, getting two invertible matrices. In the merged case the reduced $B$ is scalar, so multiplication by all coefficients of the linearization preserves the two entries separately. The same matrix acts twice. Consequently the six deviations from the model must all have order greater than $\sigma$. Otherwise divide the difference of the equations by an element of the smallest order among the deviations and reduce. The resulting linear system has a nonzero solution, impossible. But the odd coefficient of $v-V_*$ is exactly $S$, of order $\sigma$. This excludes the final possibility.

## Replay

From the repository root, with Python, NumPy, SymPy and g++ supporting C++17, keep assertions enabled and run

~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in audit equal dual split branch values; do
    python "$d/cyclic_elliptic_triple_$t.py" || exit 1
done
~~~

The new test compiles in a temporary directory. The scalar implementation suffices. Optional byte shuffles accelerate the same additions over the prime field.
