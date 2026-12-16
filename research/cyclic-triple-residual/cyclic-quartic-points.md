# The exceptional point must be rational over the field of 25

We continue the [collapsed boundary](cyclic-quartic-collapsed.md) for degree-two sections through the [quartic pairs](cyclic-quartic-pairs.md). The previous bounds leave only a fixed exceptional point $p$ on $C_0$ with **general** quadratic $H$ as a possible two-dimensional reduction, once the [two-mark case](cyclic-quartic-marks.md) is removed. Here we prove that such a point must be one of the **126** points of $C_0(\mathbb F_{25})$.

Assume $p$ is not rational over that field. In particular $p_T\ne0$, since at $T=0$ one other coordinate vanishes and the ratio of the two remaining coordinates has sixth power $-1$. Use $T=1$. The two tangent equations $p^{[5]}\cdot n=p\cdot n^{[5]}=0$ with $n_T=0$ now define a single direction. In this note it may have $F_0(n)=0$.

Take the two ordinary endpoints with $T=lm$, $X=P lm+Y l^2+Z m^2$, $\nu(Y)=e\le f=\nu(Z)$ as in the ordinary-root proof. For $H$ general we may take $s=l+m$, $t=x l+y m$ after choosing the common scale. All our tests hold for either choice of the first endpoint. Use the estimates on $b_i$ in that proof. They do not require $F_0(n)\ne0$. The leading vectors of $Y$ and $Z$ are proportional to $n$.

## Two general endpoint tests

Write $D=s^2t^2(s^2+t^2)$ and $E_i$ for index $i$ of $D B_*^3$ with $B_*$ a nonzero quadratic in $l,m$. Put $a=1-x^2$, $b=1-y^2$. Neither of the following conditions holds for general ordered endpoints.

1. $E_3=E_9=0$ and
   $a^5 E_{10}=b^5 E_0$, $a^5 E_{12}=b^5 E_2$.
2. $E_3=E_9=0$ and $[E_0:E_2:E_{10}:E_{12}]=[1:g:g^5:g^6]$ for some $g$, allowing infinity by homogenization.

For the second test the four entries cannot all be zero given the two vanishing indices. Vanishing of the outside two forces $B_*$ proportional to $lm$ and then index 3 is nonzero. Both tests are closed on the ordinary endpoint open by projection from projective spaces. Specialize $y=x+1$, $x^3+x+1=0$. If the first coefficient of $B_*$ vanishes then index 3 forces its middle coefficient to vanish too. Test 1 now fails at index 12. In test 2 only $g=\infty$ could work, and index 10 is nonzero by the coefficient of index 4 of $D$. Otherwise normalize $B_*=l^2+q lm+r m^2$. In test 2 use $g=E_2/E_0$. The [replay](cyclic_quartic_points.py) obtains unit ideals for both systems over the algebraic closure. Thus the tests do not require an enumeration of the exceptional points outside the field of 25.

## Nonisotropic tangent

Suppose $F_0(n)\ne0$. If $e\le 1/4$, both outside coefficients of $B$ have valuation at least $2e$ and index 3 gives that bound for the middle one as well. The constant at the first end has valuation exactly $2e$ by the constant equation. Use $B_*$ at this scale. The six positions of the small-valuation comparison in the ordinary-root proof give precisely test 2. Here $g$ is the ratio of the two leading tangent vectors at the common scale, with $g=0$ if $f>e$. We have no need of a nonvanishing derivative of the marking cubic.

If $e>1/4$, use the higher-valuation comparison at the first end. When $M_1(p)\ne0$ it fixes $a_*+1/a_*$, impossible for a varying endpoint. If $M_1(p)=0$, then $vxy=-1$ and $vy^2=-1$ imply $x=y$. Take $n=(0,0,1,-1)$. It satisfies both tangent equations. The quadratic coefficient in that comparison is
$$
                    Q_p(n)=2x^4-v=(2x^6+1)/x^2=-v^6/x^2\ne0.
$$
Thus $Q_p(n)+r_* M_1(p)=0$ fails as well.

## Isotropic tangent

Now $p,n$ span a totally isotropic plane. Its marking cubic has simple roots by the [census](cyclic-quartic-planes.md), so $d\ell_p(n)\ne0$. Both endpoint vectors have the same valuation $e$ and their ratio in reduction is $g=b/a$, by evaluating at the two marks. The quadratic coefficient $Q_p(n)$ is nonzero. Indeed it is the first central coefficient on that plane in the basis $p,n$, hence the value of the plane quadratic at the marked point up to a unit. The only possible marked radical would be on a paired plane with $T=0$ there.

The constant coefficients of $B$ at both ends now have valuation strictly greater than $2e$ since $F_0(n)=0$. For $e>1/4$ the same index 4 comparison as before gives $Q_p(n)=0$, impossible. Let $e\le1/4$ and write $b'=\nu(B)\ge2e$. Then
$$
                            3b'\le1+2e.
$$
Otherwise index 4 at the first end would still give $Q_p(n)=0$. The cubic would be negligible and the contribution from $R M_1$ at the relevant order uses only the outside coefficient of $B$, of valuation greater than $2e$.

At order $3b'$ use the leading quadratic $B_*$. Indices 3 and 9 force $E_3=E_9=0$. In the four outside positions $0,2,10,12$ only the following pure terms can match $DB^3$ at or below that order:
$$
                  Y^{[5]}\cdot Y,\quad 6Y^{[5]}\cdot Z,
                  \quad 6 Z^{[5]}\cdot Y,\quad Z^{[5]}\cdot Z .
$$
Here brackets denote individual fifth powers of the actual entries. All other terms in these four positions have valuation greater than $1+2e$. The same holds in positions 3 and 9.

Care is needed since the displayed four products may cancel at their first possible order. Choose an actual unit $g'$ with residue $g$ so $Z'=Z-g'Y$ has one further coordinate zero in addition to $T$, choosing a slot in which $n$ is nonzero. We claim every entry of $(Z')^{[5]}$ has valuation at least $3b'$.

* Positions 5 and 7 give $P^{[5]}\cdot Z'$ of valuation at least $\min(1+e,3b')$. In those positions the only pure terms without a binomial factor divisible by five are the linear changes with multiplier six.
* Positions 1 and 11 give $P\cdot Y^{[5]}$ and $P\cdot Z^{[5]}$ of valuation at least $3b'$. Hence $P\cdot (Z')^{[5]}$ has the same bound. The cross terms in the fifth power have valuation at least $1+5e$.
* Raising the first bound to the fifth power gives the same bound $3b'$ on $P^{[25]}\cdot (Z')^{[5]}$. The two rows $p,p^{[25]}$ are independent on the two remaining slots. On the three slots outside $T$ their common kernel is exactly the line $n^{[5]}$, since $p$ is not rational over the field of 25. The additional zero slot kills that line.

This proves the claim. Substitute $Z^{[5]}=(g')^5Y^{[5]}+O(5^{3b'})$ in the four positions. The errors gain a further $e$ in the dot products, and six reduces to one. Thus $E_{10}=g^5E_0$ and $E_{12}=g^5E_2$ as in test 1. This gives the contradiction even when the leading isotropic values cancel.

## Remaining points

Enumerating the projective points over $\mathbb F_{25}$ gives 18 on $T=0$ and 108 on $T=1$. In the second chart $(v^6,x^6,y^6)$ is a permutation of $(1,-1,-1)$. For these 126 points the two tangent conditions become dependent and the single-direction argument above no longer applies. The enumeration asserts only necessary residue possibilities.

~~~sh
python research/cyclic-triple-residual/cyclic_quartic_points.py
~~~
