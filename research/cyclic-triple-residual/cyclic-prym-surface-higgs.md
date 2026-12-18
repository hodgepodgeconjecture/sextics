# Fitting the derivatives to the surface of moving weights

**Construction over characteristic zero, for review.** Use the [surface of the four lifts](cyclic-prym-four-lifts.md#a-compact-surface-and-polynomial-weights). Its two signed sectors have different sizes. This gives a test for how to choose the motion of the surface. We construct maps on the Hodge pieces commuting with the Higgs fields, that is, with the parts of the Gauss–Manin connections lowering the filtration by one. In detail,

* Along the [original line](cyclic-prym-line.md) at $k=5/7$, both protected sectors after twist embed in the surface sectors in this sense, with their mutual pairing.
* For two more explicitly specified directions we keep the same embedding in the first sign. The first arrows together generate the middle and all second compositions are matched. The construction works on a Zariski open set of the coefficient and velocity data around this example.
* The opposite sign **cannot** embed for this three-direction example. Even two of these directions force an impossible second rank. This singles out a condition on motions for constructions with extra parameters.

All maps are on complex graded spaces. The linear systems admit rational choices in the indicated algebraic frames. There is no claim that the maps respect complex conjugation or rational Betti structures, or are flat. In particular there is no correspondence or solution of [equation (8)](cyclic-prym-wave.md#the-moving-term) here. Prepared with OpenAI Codex assistance.

## Two arrows

Write the first sign of the primitive protected sector after twist as
$$
   E\xrightarrow{M_i} W\xrightarrow{N_i} B,
          \qquad (\dim E,\dim W,\dim B)=(41,119,26).
$$
These are the $(2,0),(1,1),(0,2)$ spaces and $i=0,1,2$ numbers directions. The other sign is the dual diagram with arrows reversed up to sign. By hypersurface residues use the Jacobian ring of $7F_{5/7}$ in degrees $6,12,18$ in variables $(u,v,T,x,y,w)$ as in the [line calculation](cyclic-prym-line.md). The monomial character is
$$
  (m_T\bmod 3,\ (m_u+2m_w)\bmod 3,\ (m_x+m_y+m_w)\bmod 2)=(0,0,1).
$$
Both arrows are multiplication by the direction, absorbing the nonzero residue scalars into the frames. Take direction zero to be $S=\partial_k F_k$ and the other two to be the combinations of the 41 box monomials of degree six and character $(0,0,0)$ in `sextic` in the [replay](cyclic_prym_surface_higgs.py). Box means all powers at most four. The box bases and independence of the selected velocities in the Jacobian ring follow also by reduction at 5, where the partials are powers up to units. Smoothness there gives the complete intersection Hilbert series in characteristic zero, also character by character.

Use primes on spaces for the surface and denote its arrows by $A_i,C_i$. The desired maps in this sign are injections $P:E\to E'$, $Q:W\to W'$, $B_0:B\to B'$ satisfying
$$
             A_i P=Q M_i,\qquad C_i Q=B_0 N_i.                         \tag{1}
$$

## The crossing calculation

Let $n\ge 2$, $d=3n$. On the ruled surface $Y$ compactifying the line bundle $\mathcal O(d)$ on the $\xi$-line let $D$ consist of the negative section $I$ at infinity and four graphs $D_i$ of $U=\lambda_i(\xi)$ for $i=0,\ldots,3$. Set $\lambda_0=0$. The other three are polynomials of degree $d$ with nonzero distinct leading coefficients. Require the six differences to have simple roots, all disjoint. Write $Z$ for the $6d$ crossings and $f$ for a fiber. Take the resolved cyclic cover
$$
             h^6=G/U,\qquad G=\prod_{i=1}^3(U-\lambda_i).
$$
Thus $h$ transforms with degree $n$ at base infinity. Write $+$ and $-$ for the characters of $h,h^{-1}$ respectively. The spaces of holomorphic two-forms in these signs are
$$
 \begin{array}{ll}
 E':& h\,q\,d\xi\wedge dU/G,\quad q=q_0+U q_1,\quad
                 \deg q_0\le 5n-2,\quad \deg q_1\le 2n-2,\\
 (B')^\vee:& p\,d\xi\wedge dU/(Uh),\qquad\deg p\le n-2 .
 \end{array}                                                           \tag{2}
$$
They have dimensions $7n-2,n-1$. The middle in each sign has dimension $10n-3$.

Here are details of the sheaf calculation. The two function eigensheaves $L_+,L_-$ on $Y$ have classes $-2I-4nf,-3I-8nf$ respectively. Indeed take the integral parts of $\pm\operatorname{div}(G/U)/6$ including the fiber at base infinity. Put
$$
  \mathcal A_\pm=K_Y(D)\otimes L_\pm,\quad
  [\mathcal A_+]=I+(5n-2)f,\qquad [\mathcal A_-]=(n-2)f.
$$
The pushforwards of differential forms of degree $a$ in these characters are $\Omega^a_Y(\log D)\otimes L_\pm$. Away from crossings this follows by the power map, since the characters are nontrivial along every component. At a crossing use the normalization and a toric resolution of the local root cover. A local generator of the function eigensheaf has strictly positive orders along both boundary rays upstairs, hence also on interior rays. It therefore cancels the possible logarithmic poles, and the converse inclusion extends on $Y$ across points by local freeness. This proves (2).

For the middle use the Leray injection from $H^1(Y,\Omega_Y^1(\log D)\otimes L_\pm)$ and the identification of this sheaf with $\mathcal T\otimes \mathcal A_\pm$, where $\mathcal T=T_Y(-\log D)$. There is an exact sequence
$$
  0\to\mathcal T\to T_Y(-\log I)\to\bigoplus_{i=0}^3 N_{D_i/Y}\to0
$$
by transversality. The middle term has vertical line bundle $I+df$ and quotient $2f$. After tensoring by $\mathcal A_\pm$ both have vanishing $H^1$ by projection to the base. A global section of the twisted kernel has horizontal component vanishing at all crossings. On each graph this has degree at most $5n$ and $3d$ zeros, hence it vanishes, and then it vanishes everywhere by its fiber degree. The remaining vertical term vanishes on the four graphs and has fiber degree at most two. This proves $H^0=0$ and the cokernel on global sections has dimension
$$
  4(8n-1)-(22n-1)=10n-3\quad\text{or}\quad
  4(4n-1)-(6n-1)=10n-3.
$$
This accounts for the whole middle. Indeed the same $H^0$ vanishing kills holomorphic one-forms in either sign. The signed Euler characteristic is $e(Y\setminus D)=6d-6$ by additivity, since the open cover has rank one in each sign, the boundary stabilizers act nontrivially in these characters, and the exceptional curves over each crossing are fixed as components by torus translation. Thus Hodge symmetry and duality give the claimed dimension.

For a velocity $H=(H_i)$, $H_i=\delta\lambda_i$, $H_0=0$, set
$$
 v_z(H)=\frac{H_j-H_i}{\lambda_i'-\lambda_j'}(z)
       \quad\text{at } z\in D_i\cap D_j,\qquad U_z=\lambda_i(z).
$$
This is the speed of the crossing in the base. For clarity here and below evaluation at $z$ uses its $\xi$-coordinate. The Higgs image of $q$ in (2) has representatives
$$
           \big(v_z(H)\,q(z,U_z)\big)_{z\in Z}
 \pmod{\big(q_0(z)+U_z q_1(z)\big)_z,\ \deg q_0\le 5n,\ \deg q_1\le 2n}.
                                                                         \tag{3}
$$
For $p$ use $v_z(H)p(z)$ modulo polynomials of degree at most $n$.

Indeed the Kodaira–Spencer class is given by local lifts of the normal velocities in the exact sequence above. Such lifts locally trivialize the moving branch pair to first order, and lift to the root cover and its simultaneous toric resolution, taking roots of the units. Contracting their differences with the top forms gives the connecting class of the normal velocities multiplied by $q$ or $p$. Common choices of sign can be absorbed in the middle frame. For general normal data $r_i$ in this cokernel, take the same differences as for $v_z$ with $H_i$ replaced by $r_i$. A lifted base component accounts for exactly the stated evaluation ambiguity, by the vertical $H^1$ vanishing. When all differences are zero the $r_i$ glue to a vertical section over the four graphs. It extends because the vertical bundle twisted by $\mathcal A_\pm$ and by $-\sum_iD_i$ has vanishing $H^1$. Its Serre dual bundle is respectively $nf$ or $I+5nf$. Thus (3) tests equality.

For a second velocity $K$, the second arrow on a general representative $a_z$ of the first sign, paired with $p$, is up to a common nonzero normalization
$$
      \sum_{i<j}\sum_{z\in D_i\cap D_j}
        \frac{ a_z\,v_z(K)\,p(z)}
          {\prod_{\ell\notin\{i,j\}}(U_z-\lambda_\ell(z))}.              \tag{4}
$$
In particular after (3) it is symmetric in the two velocities.

To see (4), use the dual first arrow on $p$ and cup with the connecting class of $r_i$ giving $a_z$. On logarithmic tangent vectors the pairing is the wedge with the two top forms. The product of their coefficients in (2) is $p q/(UG)$. Pushing the pairing down multiplies by the cover degree. For the connecting class we may use a lift tangent to $I$ in the first slot. The wedge now permits simple poles on the four graphs, with no double residue since the second vector is tangent to both branches at a crossing. The residue on $D_i$ uses the normal component $r_i$ of the first vector and the tangential component of the second. Explicitly the tangential component lands in
$T_{D_i}(-Z_i)\otimes\mathcal A_-|_{D_i}$, with $Z_i=Z\cap D_i$. It is the boundary of the values $v_z(K)p(z)$, as the local lifts of $K$ have these horizontal values after multiplication by $p$. The multiplier for its Serre pairing is
$$
                 \frac{r_i(d\xi)^2}{\prod_{j\ne i}(\lambda_i-\lambda_j)}
             \in K_{D_i}^2(Z_i)\otimes\mathcal A_-^{-1}|_{D_i}.
$$
Here and in the evaluation formulas the displayed expressions use the finite-chart frames. Equivalently, wedge a local lift of $r_i$ with the Čech cocycle in the second slot and take its coboundary. This gives the cup product, so the traces are the sum of traces of these residues by adjunction. At $D_i\cap D_j$ the two denominators have opposite first derivatives. Combining their principal parts gives $(r_i-r_j)/(\lambda_i'-\lambda_j')$ times the remaining factor in (4), with the overall sign depending only on conventions. This proves (4) after rescaling the bottom frame.

## Solving (1)

Use $n=27$, the smallest value with $\dim B'\ge26$. Take the three polynomials and three velocity triples generated in `surface` in the replay. Thus $(\dim E',\dim W',\dim B')=(187,267,26)$. Write
$$
 M=[M_0\ M_1\ M_2],\qquad A=[A_0\ A_1\ A_2],
 \quad Y=(N_i M_j)_{i\le j},\qquad J=(C_i A_j)_{i\le j}
$$
where the last two are stacked vertically. Here $Y$ denotes a matrix. The ranks over both test fields are
$$
 \begin{array}{c|cccc}
  & M & A & Y & J\\\hline
  \mathrm{rank} &119&267&41&156.
 \end{array}
$$
All reach the size bound. Let $k^a=(k_i^a)_{i=0}^2$, $1\le a\le4$, be a basis of $\ker M$. The twelve components in $E$ are independent. It suffices to find $B_0$ and $P$ such that
$$
 J P = B_0^{\oplus 6}Y,\qquad (P k_i^a)_i\in\ker A.                      \tag{5}
$$
Indeed the kernel constraint defines $Q$ by the first half of (1), and then surjectivity of $M$ gives the second half.

Consider
$$
 D\colon \ker A\longrightarrow (B')^{18},\qquad (v_i)_i\mapsto (Jv_i)_i .
$$
Its rank is 294, the full dimension of its domain. To prescribe the images of the twelve components we need precisely
$$
                 \big(B_0^{\oplus6}Y k_i^a\big)_i\in\operatorname{im}D
                         \quad (1\le a\le4).                           \tag{6}
$$
A bound on the number of conditions matters here. For each $a$, the two sides already lie in the kernel of the contraction sending a triple of six-tuples $w$ to
$$
                         \left(\sum_i w_{i,ij}\right)_{j=0}^2
$$
where pairs are unordered. Indeed $N_j M_i=N_i M_j$ and the same holds on the surface. This contraction is onto, using the diagonal entries. Thus (6) gives at most
$$
                  4(18\cdot26-3\cdot26-294)=384
$$
linear conditions on the 676 entries of $B_0$. The computed rank is **384**. This is why solutions can be lifted, even though finding one solution in a finite field alone need not imply any in characteristic zero.

Choose $B_0$ from the 292-dimensional kernel, and take the unique preimages in (6). They prescribe $P$ on the twelve components. Extend it on a complement by (5), possible since $J$ is onto. The replay makes choices in the free spaces and verifies (1) entry by entry, with ranks $41,119,26$ for $P,Q,B_0$. All the rank bounds, including the one just proved, hold in characteristic zero. All eliminations therefore work over the localization at the test prime, using minors invertible there and lifting the free coordinates. Nonzero rank witnesses stay nonzero. The same pivot construction gives rational maps on an open neighborhood with the stated coefficient and tangent parameters. The middle frame from (3) can be used on this neighborhood because $A$ attains the whole middle.

## Splitting along the line and the extra condition

For direction zero, $M_0,A_0$ are injective, $N_0M_0$ is onto and
$$
                 \operatorname{rank}[Q\ A_0]=265=119+187-41 .
$$
The last is maximal by (1), so the intersection is exactly $A_0 P E$. To retract (1) on this direction, put $\tau=B_0^{-1}$ and take a left inverse $\pi$ of $P$ with
$$
                    N_0 M_0\pi=\tau C_0 A_0 .
$$
This holds on $PE$ already and one can lift on a complement by surjectivity. Define $\rho:W'\to W$ by $\rho Q=1$ and $\rho A_0=M_0\pi$ on the sum of the two images. The intersection calculation proves consistency. Extend $\rho$ by $N_0\rho=\tau C_0$ on a complement. Dualizing this retraction embeds the opposite sign and gives the mutual pairing. The sign convention on dual arrows is the same on source and target.

In contrast, the opposite sign starts with the full $(B')^\vee$ if it embeds at all, by equality of dimensions. Its second images for two directions already span dimension $3\cdot26=78$ in $(E')^\vee$, by transposing three blocks of the full row rank matrix $J$. For three directions this becomes 156. They would have to lie in dimension 41. Thus extending the construction in the two signs requires special velocities or a change of surface. With larger $n$ a necessary test is to find a 26-plane in $(B')^\vee$ on which the second images together span at most 41. For a construction on the one line it is more relevant to test the next derivatives of a **flat** map. Rationally varying solutions of (1) need not give such a map.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_surface_higgs.py"
~~~

Use Python 3.10 or later with NumPy, SymPy, PyYAML and python-flint (tested with 0.9.0). The replay works separately modulo 1009 and 1013. The velocities use Python's `Random(2026)` and `Random(8)` in monomial and increasing power order respectively. Free choices use `Random(45)`. In the sextic calculation one reduction per overflow is followed by a check of all partial multiples. On the surface each crossing block is computed modulo its degree-$d$ difference $f$. The sum of a polynomial $g$ on the roots is the coefficient of degree $d-1$ of $g f'/\operatorname{lc}(f)$ reduced modulo $f$, by interpolation. The script checks the disjointness and simplicity hypotheses, that (4) kills the evaluation ambiguity, symmetry, and the ranks and identities above. The interpretation by residues and the lifting argument are for review.
