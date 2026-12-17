# Closed weights on the inverse sheets

**Classification for review.** Use the fixed member and the coordinates of the [tritangent construction](cyclic-prym-tritangents.md). The 26 negative inputs supply twenty independent spatial functions over the field of the three coefficients. Their first derivatives complete them to the entire 71-dimensional trace-zero space. There is a one-function formula for **all** simultaneously closed two-forms in the original twenty functions. They are exact. Thus the wider space really matters for constructing moving terms. We also test direct inversion of the eight individual contact differences. The global problem with general weights remains open.

The [replay](cyclic_prym_contact_sheets.py) checks identities in characteristic zero and ranks at two finite primes. Prepared with OpenAI Codex assistance.

## Functions on the 72 sheets

Use $k=5/7$ and
$$
 x=(\ell,m,n)=(k(r^3+rd+cd),\ r^6+k((r^3+r^2)cd+rd^3),\ c^6+d^6).
$$
Let $J=\det\partial x/\partial(r,c,d)$ and use $\delta$ for exterior differentiation to distinguish it from the variable $d$. Write $\Omega=\delta\ell\wedge\delta m\wedge\delta n$. Put
$$
 L_0=\mathbb C(x),\qquad K_0=\mathbb C(r,c,d),\qquad
 A=\overline L_0\otimes_{L_0}K_0=\overline L_0^{\,72}.
$$
Here we use [finiteness, degree, trace and monodromy](cyclic-prym-sheets.md). Differentiate on all factors of $A$, with the same coefficient functions in $\overline L_0$ on each. Use the following monomials $h=r^i c^a d^b$ with $0\le a,b\le4$.

| $i$ | $a+b$ |
|---|---|
| 0 | 0, 1, 2, 3, 5 |
| 1 | 0, 2 |
| 2 | 1 |

Write $H_h=h/J$ in $A$ and $E=\sum_h\overline L_0 H_h$. This is precisely the span of the scalar factors in [formula (2)](cyclic-prym-tritangents.md#a-family-with-and-without-the-rotation) for the 26 negative inputs. There are 23 distinct monomials there. Use $r^3=\ell/k-rd-cd$ on $r^3c,r^3d,r^4$. All $H_h$ have trace zero by the weight bound $2i+3(a+b)<28$, and derivatives preserve this condition. The replay gives the matching lower bounds
$$
      \dim E=20,\qquad \dim\Big(E+\sum_{i=1}^3\partial_i E\Big)=71,
      \qquad \partial_i=\partial/\partial x_i .                     \tag{1}
$$

## All the closed two-forms with slots in E

For $V_i\in E$ the form $\iota_V\Omega$ is closed on every sheet **if and only if** it is
$$
      \delta\left[r f(n)\left(\delta c-\frac cd\,\delta d\right)\right],
               \qquad f\in\overline{\mathbb C(n)} .                 \tag{2}
$$
In particular no assumption on the pole degrees of coefficients in $\overline L_0$ is needed.

First compute (2) relative to $\delta r\wedge\delta c\wedge\delta d$. The vector is $(-r(f+6nf')/d,cf/d,f)$. Thus with respect to $\Omega$ the coefficient column is
$$
         V=(f+6nf')U_1+fU_2,\qquad
 U_j=\frac{X_j(x)}{J},\quad
 X_1=-\frac rd\partial_r,\qquad X_2=\frac cd\partial_c+\partial_d.      \tag{3}
$$
These two columns are independent. To see that they have slots in $E$, use $S=\ell/k$ and the identities
$$
\begin{aligned}
 (S^2-m)/d&=2Sr+(2-k)Sc-(1-k)c^2d-(2-k)rcd-r^2d-kr^2c-krd^2,\\
 X_1(x)&=(-3\ell/d+k(2r+3c),\ -6m/d+k(3r^3c+4r^2c+5rd^2),\ 0),\\
 X_2(x)&=(k(r+2c),\ k(2r^3c+2r^2c+3rd^2),\ 6n/d).
\end{aligned}
$$

Conversely write $V_i=\sum_h H_h F_{hi}$ and introduce $D_h$. The equations are
$$
       \sum_h\left(H_h D_h+\sum_{i=1}^3(\partial_iH_h)F_{hi}\right)=0
               \quad\text{in }A,\qquad
             D_h=\sum_i\partial_i F_{hi}.                              \tag{4}
$$
Take ordinary Taylor coefficients in $x$ at a generic point, through total order three in the first equation and two in the second. This gives $72\cdot20+20\cdot10=1640$ rows on the $80\cdot20=1600$ coefficients of $D,F$ through order three. The rank is **1595**. The computational lower bound is explained below.

For the upper bound use (3) with the functions $1,n,\ldots,n^4$. Their Taylor data in (4) are independent over the field of values at the generic center. Indeed one can prescribe the five coefficients of $f$ there arbitrarily by linear combination with constant Taylor multipliers. Recover $f,f'$ through order three from $V$ by inverting the two independent columns and $6n$. This recovers all five coefficients. These families therefore exhaust the kernel. In degree zero every solution has the form $(g+6nh)U_1+gU_2$ for unique algebraic functions $g,h$ of $x$. Applying the same recovery in degree one gives $\partial_\ell g=\partial_m g=0$, $\partial_n g=h$. By separability in characteristic zero this implies $g$ is algebraic over $\mathbb C(n)$, for instance by differentiating its monic minimal polynomial over $L_0$. This proves (2).

## Exact lower bounds

Use the specializations
$$
           (p,\ell,m,n)=(29,14,8,12),\ (1009,12,17,11).
$$
After eliminating $c$ put $U=\ell/k-r^3-rd$. The two equations are
$$
     r^6+k((r^3+r^2)U+rd^3)-m=0,\qquad U^6+d^{12}-nd^6=0.
$$
Use the resultant $P(r)$ and linear subresultant in $d$. In each case the replay checks degree 72, separability and invertibility of the denominators, recovers $d$ and $c=U/d$ in $\mathbb F_p[r]/P$, and checks the three original equations and the Jacobian unit. This really gives 72 distinct unramified points. Compute the simultaneous Taylor expansions through degree four by correction with the inverse Jacobian in each degree. Check the composed series and the reciprocal of $J$. Form the matrices of (1) and (4) by coefficient convolution and ordinary differentiation. Using the power basis in the finite algebra amounts after splitting to an invertible constant change of rows for each Taylor coefficient.

Both primes give dimensions 20 and 71 in (1) and rank 1595 in (4). All 72 points lift simultaneously to characteristic zero and to varying $x$ by the unit Jacobians. The computed series are the reductions of those lifts in the corresponding truncated rings. Thus the nonzero minors give lower bounds at the generic point, and the trace and (3) give the upper bounds. No Taylor classification in positive characteristic is asserted.

## Consequences for the tritangents

Over $L_0$ adjoin the four lifted tritangents of the [contact table](cyclic-prym-tritangents.md#fixed-contacts), their square roots $b$ and all the ordered roots of those cubics. These data depend just on $x$. The 72 sheets stay transitive over this extension.

Indeed the contact divisor $D$ of a row satisfies $2D\sim K_C$ by weighted adjunction. The bundle $\mathcal O_C(1)$ is already a square root of $K_C$. Moreover $h^0(D)=1$, since otherwise varying the section and squaring it would give varying canonical planes through the given plane in the parameter space. The canonical basis in affine notation is $1,T,T^2,s$. Being a graph with distinct finite contacts is open, so these would give a family of solutions $F(T,P)=b^2$ through the row, contradicting the invertible Jacobian. Thus the tritangent is determined by the corresponding element of $\operatorname{Jac}(C)[2]$. A Galois field of definition for all data has degree dividing $|\operatorname{GL}_8(\mathbb F_2)|$ times powers of two and three, by adjoining the two-torsion and then the signs and root permutations, including conjugates. Its degree is prime to 71. The normal subgroup left in $S_{72}$ therefore contains $A_{72}$, proving transitivity.

Consequently any closedness identity on one sheet with the $F_{hi}$ in this coefficient extension holds simultaneously on all 72. The same applies to any coefficient extension preserving transitivity. By (2) such weights are exact. By [formula (6)](cyclic-prym-tritangents.md#the-closedness-test) they can only produce a proper connection derivative when wedged with the flat contact forms. This cannot give a nonzero constant combination of the 26 inputs, which are [independent in the proper quotient](cyclic-prym-one-pole.md#the-compact-part-of-the-quotient). Normalized trace descends any proper primitive over a finite extension.

There is a further direct test for each of the eight individual differences, with no other term allowed. All the negative $B_j$ are invertible at the seed. In $B_jv=G$ the unique $v$ belongs to the twenty-function space. In fact its divergence never vanishes for a nonzero constant combination $G$. For the label $N$ with scalar $h_N/J$ and proper column $R_N=[T^t s^{(2i+3a+3b+q+3)/6}]$, the divergence modulo $E$ is represented by
$$
                  \sum_i (B_j^{-1}R_N)_i\,\partial_i(h_N/J).
$$
Derivatives on the matrix or proper column only give terms in $E$. At the first specialization the replay appends these 26 vectors to the twenty columns and finds rank 46 for each difference. The simultaneous lifts of the contacts and sheets give the same lower bound generically. This last test concerns these eight choices. It says nothing against introducing other pole terms and using (1) to enlarge the weights.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_sheets.py"
python3 -B "$d/cyclic_prym_tritangents.py"
python3 -B "$d/cyclic_prym_contact_sheets.py"
~~~

Use Python 3.10 or later with python-flint, NumPy, SymPy and PyYAML. All seeds and ranks are fixed in the replays. The geometric arguments and the passage from the jet calculation to the function field require mathematical review.
