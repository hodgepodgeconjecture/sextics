# The full wave system in first derivatives

**Equivalent test for review over the fixed member.** The [wave test (8)](cyclic-prym-wave.md#the-moving-term) can be run using first derivatives only. There are 66 slots, with 57 independent algebraic relations whose entries are affine linear in the three coordinates. The moving term uses two polynomial divisions by $v-t$. We also give seven explicit third-order operators if a scalar equation is preferred. A [single moving point](cyclic-prym-wave-motion.md) gives examples outside the combined images of the wave operator and **all seven adjoints**. Finding the prescribed right side is open. Prepared with OpenAI Codex assistance.

The use of coefficient derivatives and moment shifts was suggested by the [off-paired solution by `fqlx`](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md). The coefficients here belong to an auxiliary cubic. They are distinct from independent parameters of the fourfold.

## Slots and rules

Use $A,B,C$ for $\alpha,\beta,\gamma$, and $M,K,\Omega,\phi$ from [the normalization](cyclic-prym-wave.md#normalization). In particular $K=\overline{\mathbb C(A,B,C)}$, and $\phi=dv/Y$ with $Y^6=p(v)$ for
$$
 q=-r^3+Ar^2+Bvr+v^6+Cv^2+1,\qquad
 p=\operatorname{disc}_r q,\quad
 I=A^2+3Bv,\quad J=2A^3+9ABv+27(v^6+Cv^2+1).
$$
Write $T^m_{ij}$ for a formal slot where
$$
         0\le m\le n,\qquad i,j\ge0,\qquad 2i+j\le6m .
$$
Its meaning on the relative curve is the class of
$$
    v^j\,dv\,
    \left.\partial_{q_{a_1}}\cdots\partial_{q_{a_m}}
        (\operatorname{disc}_r \textstyle\sum_{l=0}^3 q_l r^l)^{-1/6}
    \right|_{q_l=[r^l]q},
       \qquad 0\le a_l\le3,\quad\sum_l a_l=i .
$$
The [three binary cubic identities](cyclic-prym-wave.md#operators-from-the-curve) equate the two-step derivatives with equal sums of indices. One can balance any tuple by these steps, proving independence of the choices. In particular $T^0_{00}=[\phi]$. Every slot has zero elliptic trace. Distribute $j$ among the $m$ factors with capacities $6-2a_l$, and vary the entire cubic by the resulting monomials in $r,v$. The discriminant still has degree twelve with simple roots on an open neighborhood. Its sixth root gives the same elliptic correspondence using the two cubic invariants. The holomorphic differential $dv/Y$ traces to zero by character throughout the family, and the mixed derivative has the asserted class. The invariants here are $q_2^2-3q_3q_1$ and $2q_2^3-9q_3q_2q_1+27q_3^2q_0$.

The connections on the slots increment $m$ by one and add to $(i,j)$ the vectors
$$
                  s_A=(2,0),\quad s_B=(1,1),\quad s_C=(0,2).
$$
For each $1\le m\le n$ put $T=T^m$, $L=T^{m-1}$ in the following rows. Use $i,j\ge0$ and the indicated limits on $w=2i+j$. Omit any summand with zero prefactor.
$$
\begin{array}{rll}
 (R)&-3T_{i+2,j}+2A T_{i+1,j}+B T_{i,j+1}+i L_{i-1,j}=0
                    & w+4\le6m,\\
 (V)&6T_{i,j+5}+B T_{i+1,j}+2C T_{i,j+1}+j L_{i,j-1}=0
                    & w+5\le6m,\\
 (E)&(w+5-6m)L_{ij}-6T_{ij}-2A T_{i+2,j}-3B T_{i+1,j+1}-4C T_{i,j+2}=0
                    & w+6\le6m,\\
 (Q)&(1-3m)L_{ij}+3(T_{i+3,j}-T_{i,j+6}-T_{ij}-A T_{i+2,j}-B T_{i+1,j+1}
                           -C T_{i,j+2})=0 & w+6\le6m .
\end{array}
$$
Use one further row for the projective change of $v$,
$$
            (P)\qquad 2A T^1_{21}+3B T^1_{12}+4C T^1_{03}+6 T^1_{01}=0 .
$$

Here is a derivation. For $(R)$ use translation and scaling of $r$ on the inverse sixth root of the discriminant. The translation derivative vanishes and the scaling weight is $-1$. Differentiate the translation equation by $m-1$ coefficient derivatives of total index $i$ when $i\le3m-3$. The differentiated coefficients give $iL_{i-1,j}$. For $i=3m-2$ differentiate the scaling equation by $m-1$ derivatives of index three. The additional one in the coefficient of $L$ comes from the weight. The row $(V)$ is the exact derivative in $v$ with multiplier $v^j$ on the preceding coefficient derivative. Coefficient homogeneity $-2/3$ gives $(Q)$. Twice the row $(R)$ at $i+1,j$ plus the row $(V)$ at $i,j+1$ gives
$$
  -6T_{i+3,j}+6T_{i,j+6}+4A T_{i+2,j}+3B T_{i+1,j+1}
                       +2C T_{i,j+2}+(w+3)L_{ij}=0 .
$$
Adding twice $(Q)$ gives $(E)$. At $m=1,i=0,j=1$ the same formal calculation uses $T^1_{31},T^1_{07}$ and $v\phi$ temporarily. These terms cancel, using $d_v(v^2/Y)$ for the shifted $(V)$, giving $(P)$.

For $n=1,2,3$ the numbers of slots are $17,66,166$, and the ranks of the rows are $8,57,157$. For $n=1$ a basis modulo the rows is
$$
             T^1_{ij},\quad i=0,1,\quad 0\le j\le4,\quad (i,j)\ne(0,1).
$$
For $n=2,3$ one can use $T^m_{i,2m-i}$ for $0\le m\le2,\ 0\le i\le2m$. These last slots are precisely the [nine independent derivatives](cyclic-prym-wave.md#the-ten-relative-classes). For each $n$ the replay computes a lower bound on the row rank and independence of nine images in cohomology at $(1,2,3)$ modulo 1009. The rows are identities and the images are in the nine-dimensional trace kernel. This proves both ranks over the function field and completeness of the rows.

## Moving term with the elliptic projection already taken

For a finite position take $t\in K$ with $p(t)\ne0,\ Y_t^6=p(t)$. Use $b=(b_A,b_B,b_C)$ with $\sum_i\partial_i b_i=0$. On polynomials in $v$ use
$$
 \dot g=\sum_i b_i\partial_i g+u g',\qquad
 u=\sum_i b_i\partial_i t,\qquad
 \lambda=\frac{\dot p(t)}{p(t)},\qquad
 \rho=\frac{(3J\dot I-2I\dot J)(t)}{27p(t)} .
$$
Here primes differentiate in $v$ and dots act before evaluation. Put
$$
 \begin{aligned}
 R&=\frac{\lambda I-3\dot I-\rho J}{v-t}+\frac{\rho}{6}J',\\
 F&=\frac{-\lambda J+2\dot J+4\rho I^2}{v-t}-\rho I I' .
 \end{aligned}
$$
Both divisions are exact by $27p=4I^3-J^2$. The degrees are at most four and five respectively. The term in $J'$ cancels the leading term of the quotient in $R$. With $T_i^1(g)=\sum_j [v^j]g\, T^1_{ij}$ the contribution to use is
$$
            \boxed{\quad
              N(t,b)=\frac{Y_t}{162}
                     \big(-18T_1^1(R)+3T_0^1(F+2A R)\big).
            \quad}                                                    \tag{1}
$$
Indeed
$$
 4I^2 R+JF=27\,\frac{\lambda p-\dot p}{v-t}
                        +\frac{\rho}{3}I(2IJ'-3I'J).
$$
The last term represents the elliptic line with common factor $\phi/p$. The factors of $T^1_{0j},T^1_{1j}$ relative to $\phi/p$ are $v^j J/3,\ v^j(2AJ-4I^2)/18$ respectively. This proves (1) by [the original moving term](cyclic-prym-wave.md#the-moving-term), since each slot has trace zero. At infinity use
$$
       N(\infty,b)=-Y_\infty(b_A T^1_{21}+b_B T^1_{12}+b_C T^1_{03}),
                    \qquad Y_\infty^6=-27.
$$

## Two forms of the equation

Take $n=2$ and let $U^l_{ij}\in K$ for $l=A,B,C$ and for the nine indices of the $n=1$ basis above. The required equality modulo the $K$-span of the rows is
$$
 M T^0_{00}=\sum_{l,i,j}
      \big((\partial_l U^l_{ij})T^1_{ij}+U^l_{ij} T^2_{(i,j)+s_l}\big)
                  +\sum_{t,b} N(t,b).                                \tag{2}
$$
The point sum is finite and arbitrary algebraic extensions are allowed. This is exactly the connection quotient with moving terms because the $n=1$ basis spans the entire second-kind trace kernel. In particular (2) has no inverse matrix or implicit differentiation of high-degree coefficients.

Here are scalar operators giving the same test. Use lower subscripts $A,B,C$ for derivatives of an input $h$ and impose $h_{BB}=h_{AC}$. Define
$$
\begin{aligned}
 D_0&=-(1+2A\partial_A+3B\partial_B+4C\partial_C)/6,\qquad
 k=D_0 h,\quad k_2=(D_0-1)k,\\
 U&=(2A k_A+B k_B+k)/3,& V&=(2A k_B+B k_C)/3,\\
 P&=(3h_{AA}-2AU-BV)/2,& S&=(3h_A-2AP)/B,\\
 W&=(3h_{AB}-2A V-S)/B,& Z&=(3h_{AC}-2A W)/B,\\
 P_0&=-(5P+2A U+3B V+4C W)/6,&
 S_0&=-(6S+2A V+3B W+4C Z)/6,\\
 F_{05}&=-(BP_0+2C S_0)/6,&
 F_{32}&=(2A h_{AC}+B h_{BC}+h_C)/3,\\
 F_{23}&=(2A h_{BC}+B h_{CC})/3,&
 r&=-6S-2A(2A h_B+B h_C)/3,\\
 r_1&=-6W-2A F_{32}-3B F_{23},&
 r_2&=-6Z-2A F_{23}-4C F_{05},\\
 F_{14}&=(B r_1+C r_2-r)/(7BC),&
 G&=(r_2-3B F_{14})/4 .
\end{aligned}
$$
The following list gives the seven operators on $h$,
$$
 \boxed{\quad P_A-U,\quad P_B-V,\quad P_C-W,\quad
 6h_{BCC}+B(k_2)_A+2C(k_2)_B,\quad
 6h_{CCC}+B(k_2)_B+2C(k_2)_C+k_2,\quad G_B-F_{14},\quad G_C-F_{05} .\quad} \tag{3}
$$

To verify (3), take $h=[\phi]$. Then $k=T^1_{00}$ and $k_2=T^2_{00}$ by $(E)$. In the order shown $U,V,P,S,W,Z$ are $T^2_{30},T^2_{21},T^1_{10},T^1_{01},T^2_{12},T^2_{03}$ by $(R)$. The next two are $T^2_{10},T^2_{01}$ by $(E)$ and each $F_{ij}$ is $T^2_{ij}$. For the last assertion the first three follow from $(V),(R),(R)$, and for the fourth take $G=T^1_{03}$ and $L=T^1_{12}$. The three equations from $(P),(E),(E)$ are
$$
         3B L+4C G=r,\qquad 3L+4C F_{14}=r_1,\qquad
                                  4G+3B F_{14}=r_2 .
$$
This gives $F_{14}$ and $G$. Now the two order-three expressions beginning with six follow directly from $(V)$ at $m=3$. The other five follow by coefficient shifts. The leading matrix of all seven rows, using $T^3_{i,6-i}$ for $i=0,\ldots,6$ in that order, has determinant $509$ at the test point modulo 1009. Thus over $K$ the operators span all seven normalized equations modulo the wave equation, by independence through order two.

Take adjoints as in [equation (5)](cyclic-prym-wave.md#operators-from-the-curve), so the adjoint of $c\partial^\alpha$ acts by $(-1)^{|\alpha|}\partial^\alpha(c\,\cdot)$. An invertible left change of the rows gives the transpose change of their input functions **before** applying the adjoints, preserving the sum of images. Derivatives of the wave equation add only its own image. This proves the scalar version of (2), with the slots of (1) reduced and integrated by parts as in the wave test. All these are identities over function fields. In particular division by $B,C$ in (3) does not impose a regularity condition at their zeros.

## Replay

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave.py"
python3 -B "$d/cyclic_prym_wave_system.py"
~~~

Use Python 3.10 or later with SymPy and python-flint. The [second script](cyclic_prym_wave_system.py) checks the ranks, compares every specialized slot against direct polynomial differentiation and relative reduction, checks all seven equations at that point, and verifies the moving polynomial identities symbolically. Its last test is used in the [moving example](cyclic-prym-wave-motion.md).
