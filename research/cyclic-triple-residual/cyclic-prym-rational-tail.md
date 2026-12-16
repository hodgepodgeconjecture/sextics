# The first collision of exponents does not give a nonlinear tail

**Result for review.** Work on the smooth component of the [surface of lines](cyclic-prym-frame-surface.md#a-chart-near-a-triple-cubic) through the trace seed. Let $K$ be a separably generated extension of its function field over $\overline{\mathbb F}_5$, with the surface map dominant. Use the line $AU+BV$ in record order $(u,v,T,x,y,w)$, with $U=T,V=y$. Then

> Every nonconstant map $\mathbb P^1_K\to X_5$ of degree at most **five** taking a rational marked point to $B$ has image a line.

Here $X_5$ is the Fermat fiber. This is a statement about actual maps in characteristic five. No lift is assumed. It applies after a further separable extension to split or parametrize a marked smooth rational component. For a single such tail attached at $B$ the [line-cover calculation](cyclic-prym-line-nodes.md#line-covers-of-any-degree) then rules out a first-order smoothing in the indicated model. It does not handle a base change killing the two surface derivatives or nonlinear components of arbitrary degree.

## The moving endpoint

Write $H(L,M)=L^{[5]}\cdot M$, using coordinate fifth powers. By the [endpoint argument](cyclic-prym-line-nodes.md#the-middle-line-of-a-chain),
$$
      H(P,B)=0\quad\Longrightarrow\quad
      P\in N=\langle A,B,e_T\rangle_K.                                \tag{1}
$$
All of $N$ is killed by $H(B,-)$. Every isotropic $P$ in $N$ independent of $B$ has the form $aR+bB$, where $R=A+(\zeta-1)e_T$, $\zeta^6=1$ and $a\ne0$.

Use two derivations $\delta_1,\delta_2$ extending those in $b_w,p$. They exist by separability. There is no totally isotropic three-dimensional vector space containing $B$, where totally isotropic means $H$ vanishes on *all* ordered pairs in the space. Indeed differentiating $H(L,B)=0$ for its vectors shows both $\delta_i B$ belong to their three-dimensional right annihilator, which equals the space. But $H(\delta_1 B,\delta_1 B)$ is nonzero, being 4 at the seed.

We need a finer exclusion. There is no totally isotropic vector plane $M$ stable under both derivations and containing an isotropic point of $N$ independent of $B$. To see this, take such a point on the rotated line. Its derivatives lie in $M$. Modulo the rotated line these two derivatives must be dependent, since the point itself lies in the line and in $M$. The condition at $B+sR$ is
$$
      D(s)=\det[a,b,\delta_1 b+s\delta_1 a,\delta_2 b+s\delta_2 a,e_y]=0 ,
                                                                         \tag{2}
$$
in the spatial coordinates of the [trace formula](cyclic-prym-line-trace.md#a-formula-on-the-surface). Indeed the two derivatives without the derivatives of $s$ have zero $y,T$ entries, and are already in the right annihilator of $R,B$ by differentiation. **For (2) only the implication from dependence is needed**. The same determinant uses the leading term at infinity. At the seed $D(s)=1+4s+s^2$, so neither endpoint is possible generically and the two roots are simple. They are regular on a finite étale cover near the seed, and $\delta_1 s$ is regular there by implicit differentiation.

The necessary condition $H(\delta_1(B+sR),\delta_1(B+sR))=0$ fails on both roots. At the seed the terms with $\delta_1 s$ disappear since $R$ is isotropic and pairs both ways to zero with $\delta_1 B,\delta_1 R$. The nonzero entries to use for $\delta_1 B,\delta_1 R$ in order $u,v,x,w$ are $(1,1,1,1),(1,2,4,1)$. Hence
$$
  H(\delta_1 B+s\delta_1 R,\delta_1 B+s\delta_1 R)
                =4+3(s+s^5)+2s^6\equiv4\pmod {1+4s+s^2}.             \tag{3}
$$
The vanishing required over the function field is thus impossible. Formally, the norm of the necessary expression in the degree-two étale algebra is a unit at the seed, also when the algebra splits generically. This argument tests both surface directions and the derivative of a variable root.

## Using the full polynomial map

Choose a base point free vector polynomial
$$
          g(t)=B+C_1t+\cdots+C_dt^d,\qquad C_0=B,
$$
of degree $d$ with $C_d\ne0$, using the mark at zero. Write $V$ for the span of its coefficients and $r=\dim V$. For $d<5$, the powers $5i+j$ in $H(g,g)$ are distinct, giving total isotropy of $V$. Hence $r=2$ by the preceding argument.

Take $d=5$, put $D_5=C_5$ and let $M=\langle C_1,\ldots,C_4\rangle$. All the conditions are
$$
 \begin{gathered}
 H(V,M)=0,\qquad H(B,B)=H(D_5,D_5)=0,\\
 H(C_i,D_5)+H(C_{i+1},B)=0\qquad(0\le i\le4).
 \end{gathered}                                                        \tag{4}
$$
In particular the first collision alone allows $H(C_1,B)\ne0$ if $H(B,D_5)\ne0$.

Suppose $r\ge3$. The classes of $B,D_5$ modulo $M$ must be independent. Otherwise, if $B$ belongs to $M$, (4) gives total isotropy, and if $D_5=cB\bmod M$, the recurrence starting with $H(B,B)=0$ gives the same contradiction. Thus $m=\dim M=r-2$ and $r+m\le6$ by (4). Only $r=3,4$ remain.

We claim that $M$ must contain a nonzero $P$ with $H(P,B)=0$. If $H(B,D_5)=0$, take the first nonzero $C_i$ in $M$ by (4). To treat $H(B,D_5)\ne0$, work **over $k=K^5$**. Take the $k$-space $W$ spanned by the vectors $C_i^{[5]}$, of dimension $r$. Use two $k$-linear maps $L_0,L_1\colon W\to K$ given by dot product with $B,D_5$. The polynomial
$$
              h(z)=\sum_{i=0}^5 C_i^{[5]} z^i
$$
satisfies $(L_0+z L_1)h(z)=0$ by (4). Its coordinates in a $k$-basis of $W$ have no common factor, by base point freeness after taking fifth roots of any putative common zero. They have maximum degree five.

If $L_0$ had rank at least $r-1$, the pencil would have generic rank exactly $r-1$. Take $r-1$ generically independent rows after choosing coordinates on the finite-dimensional image sum. The signed maximal minors give a nonzero polynomial kernel vector of degree at most $r-1\le3$. It is a rational function multiple of $h$, hence a polynomial multiple by coprimality. This is impossible by degree. Thus $\ker L_0$ has dimension at least two over $k$. Taking coordinate fifth roots gives at least two independent vectors $v\in V$ over $K$ with $H(v,B)=0$. By (1) these satisfy $H(B,v)=0$ as well. Since $H(B,D_5)\ne0$ and $H(B,M)=0$, they lie in $KB+M$. Subtracting the $B$ part gives the claimed $P$.

If $r=3$, this $P$ spans $M$, so $H(B,D_5)=0$ by (4), then $H(M,D_5)=0$ and $H(D_5,B)=0$. Again $V$ is totally isotropic. If $r=4$, the right annihilator of $V$ is exactly $M$ by dimension. Differentiating $H(V,M)=0$ therefore shows that $M$ is stable under both derivations. It contains $P\in N$ independent of $B$ and is totally isotropic, contradicting (2) and (3). This proves the assertion, even when $C_1=0$.

## Replay and the next degree

The [node replay](cyclic_prym_line_nodes.py) checks both tangent columns and the nonzero remainder in (3). The remaining steps are geometric and linear algebra arguments for review. At degree six the right-annihilated coefficients are $C_2,C_3,C_4$ and there are **two** coupled recurrences for the outside columns. The same minors argument can use pairs of columns $(B,C_1),(C_5,C_6)$. The dimension bound in this note alone does not settle that case. There is no characteristic-zero certificate here. Prepared with OpenAI Codex assistance.
