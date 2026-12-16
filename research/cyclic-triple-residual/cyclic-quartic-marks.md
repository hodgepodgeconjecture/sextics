# The quadratic vanishing at both marks

The [collapsed-boundary calculation](cyclic-quartic-collapsed.md) leaves a possible surface over the general point $p$ of the Fermat surface with $X$ reducing to $p(s^2-t^2)$. This note rules out that possibility. It uses the exact coefficient $k=5/7$. We keep the [section notation](cyclic-quartic-sections.md#equations) and allow arbitrary ramification at five.

Use $l=s+t,m=s-t$ and write
$$
 X=P lm+Y l^2+Z m^2,\qquad B=b_0l^2+b_1lm+b_2m^2.
$$
Here $P$ reduces to $p$, the other slots reduce to zero and $\ell(Y)=\ell(Z)=0$ exactly. We take $\ell(p)\ne0$. Write $e=\nu(Y)\le f=\nu(Z)$ by choosing the first mark. Exchanging marks changes the sign of $st$, which is accounted for by using $R=st B$ below. The cubic factor $D=(l^2-m^2)^2(l^2+m^2)/32$ is a unit at either end. If an endpoint vector vanishes identically, then $J=\ell(X)/(lm)$ vanishes there to order at least two, so $B$ must vanish to order at least two by (1). Such a factor can be removed from a nonminimal presentation.

## Endpoint estimates

For the first end use $l=1$ and ascending powers of $m$. By expanding the cubic, the five coefficients of $J$ have valuation at least
$$
                       2e,\ e,\ 0,\ f,\ 2f ,
$$
and the middle coefficient is a unit. These estimates are needed because division by the marking polynomial is singular here. Put $E=\min(e,1/2)$. From the constant coefficients at both ends we have $\nu(b_0),\nu(b_2)\ge2E$. Otherwise the cubic would be the unique term of lowest valuation, using the bounds $6e$ on pure powers and $2+4e$ on the term involving $J^2$ at the first end.

Index 3 gives $\nu(b_1)\ge\min(2E,E+1/3)$. Indeed below the minimum the cubic has valuation $3\nu(b_1)$. The pure and ordinary mixed sextics have valuation at least $1+3E$. The terms involving $k R,k R^2$ have valuation at least $1+\min(3E,2E+\nu(b_1),E+2\nu(b_1))$. The $J^2$ term has valuation at least $2+E$. Each bound exceeds the proposed valuation of the cube.

If $e>1/2$, index 4 contains just one term at order two, namely $-k^2\ell(p)^2/16$ to leading order. The pure sixth powers have a factor five and at least two endpoint factors. In the terms involving $R$, a possible contribution with no endpoint factor uses $b_0$ of valuation strictly greater than one by the constant equation. The cubic has valuation at least $5/2$. This is a contradiction.

## Tangent and small valuations

Thus $e\le1/2$. Divide indices 5 and 1 by elements of valuations $e$ and $5e$ respectively. They give $p^{[5]}\cdot q=p\cdot q^{[5]}=0$ for the leading direction $q$ of $Y$. The estimates above ensure higher valuation for the other terms. In particular $2+3e>5e$ at index 1. At a general $p$ the two linear conditions after taking the fifth root of the second define a two-space spanned by $p,n$ with $F_0(n)\ne0$. As $\ell(q)=0$ and $\ell(p)\ne0$, normalize $q=n+h p$, choosing the element $\eta$ of valuation $e$ so $Y/\eta$ reduces to $q$. The constant equation then gives $\nu(b_0)=2e$.

When $e\le1/4$, $B/\eta^2$ is integral. At indices $0,2,3,9,10,12$, divide by $\eta^6$. The mixed terms and the $J^2$ term disappear and the only surviving pure terms come from the two endpoint vectors. If $e=f$ write the leading vector of $Z/\eta$ as $g n+h'p$ by the reversed tangent calculation. If $f>e$ take $g=h'=0$. The normalized six coefficients must equal $1,g,0,0,g^5,g^6$ after common scaling, by the orthogonality equations. But the coefficients of
$$
           (1-m^2)^2(1+m^2)(1+a m+b m^2)^3
$$
cannot satisfy these identities. The [replay](cyclic_quartic_marks.py) checks the unit ideal in $a,b,g$ over the field of five.

## The two remaining orders

For $1/4<e\le1/2$, put $w=\overline{R(1,0)/\eta^2}$ and $z=2$ or $-2$ according to the chosen end. The constant equation gives $z w^3=F_0(n)$. Write
$$
 Q(q)=[u^2]M_0(P+u q)/k,\qquad C(q)=[u^3]M_0(P+u q)/k
$$
with the indicated coefficients reduced modulo five after division. These are integral coefficient operations, since $15/k$ and $20/k$ are integers. Put $L_1=d\ell_p(q)$ and $M_{11}=d(M_1)_p(q)$.

Index 4 divided by $k\eta^2$ gives
$$
           Q(q)+w M_1(p)=\lambda\ell(p)^2,\qquad
                   \lambda=\overline{k/(16\eta^2)}.
$$
Here $3\min(2e,e+1/3)>1+2e$ handles the cubic. Terms involving higher indices of $R$ have extra endpoint factors. For $e<1/2$ this forces a zero left side.

For $e=1/2$, index 2 first forces $\nu(b_1)\ge1$. Otherwise $3 b_0 b_1^2/32$ would be the only term of valuation below three. In particular the two pure contributions at this index have orders at least $1+4e$ and $5e+f$, and the $J^2$ contribution has order at least $2+2e$. With this improved estimate the entire cubic has order at least three. Index 3 divided by $k\eta^3$ gives
$$
                   C(q)+w M_{11}=2\lambda\ell(p)L_1.
$$
Indeed $J$ has middle coefficient reducing to $\ell(p)$ and index 1 coefficient reducing to $L_1$ after division by $\eta$. Eliminate $\lambda$ between the last two displays.

## Checking the general point

The replay uses $r^3+r+1=0$ and
$$
 p=(1,r^2,r,3r^2+3r),\quad
 n=(2r^2+2r+4,3r^2+3r+2,3r^2+4r+2,0).
$$
It verifies the Fermat and tangent conditions, $F_0(n)\ell(p)M_1(p)\ne0$ and independence of the two tangent tests. For each $z=\pm2$ impose $\ell(n+hp)=0$, $z w^3=F_0(n)$. Adding either of
$$
 Q(q)+w M_1(p)=0,\qquad
 \ell(p)(C(q)+w M_{11})-2L_1(Q(q)+wM_1(p))=0
$$
gives the unit ideal. This suffices for a general $p$. After adjoining fifth roots of the coordinates we may choose $n$ varying regularly near the test point by solving the independent linear equations and fixing its complementary coordinates. This purely inseparable base change preserves the underlying open sets. The two equations for $h,w$ are finite there because $\ell(p)$ and $z$ are units. The extra equations therefore have closed image, missing the test point. The Fermat surface is smooth and irreducible.

This excludes a surface over the general point for the quadratic $s^2-t^2$. The case of a fixed exceptional $p$ with general quadratic is separate.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_marks.py
~~~
