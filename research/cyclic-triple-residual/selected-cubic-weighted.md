# Weighted elimination at the selected mixed cubic

The weight-three motion in the [selected seed](selected-cubic-seed-audit.md) cannot balance the sixth power of the free plane motion. This closes the proposed leading balance. It leaves open higher-contact branches tangent to the two surviving loci.

Use the earlier coordinates and splitting field, write the distinguished tangent as $a=\alpha\ell$, and write $b=B=L+cT$ with $L=uS+vZ$. Assign weight three to $\alpha$ and one to $u,v,c$. Fix the coefficient of $Z^3$ in the first cubic factor and use the $S$ coefficient of $a$ as the distinguished parameter. The complementary linear map has 24 independent columns: 19 factor corrections, three $x$ corrections and the $Z,T$ coefficients of $a$. A unit 24-row minor at 73 permits formal elimination at the characteristic-zero lift. Each column is homogeneous in binary degree (degree in $S,Z$). The [driver](selected_cubic_weighted.py) actually solves this system at each weight over the residue field. Run it with Python from the research directory.

Through weight three the only corrections are the known distinguished tangent and its associated factor motions $\alpha k r T^2 q_g,\alpha k r T^2 q_h$. At weight four the residual before elimination is $kSZ^3\alpha\ell B$. Every term has binary degree at least five and lies in the binary factor ideal $(g,h)$, whose quotient has socle degree four. It is killed entirely by factor corrections. At weight five the residual is $k S^2T\alpha\ell B^2$. In the driver's cokernel coordinates it reduces to $24 Z^3T^3\alpha c^2$ modulo 73. The weight-five corrections include no $x$ term because the residual has binary degree at least three. Write $a_5$ for the complementary plane correction at this weight.

At weight six the residual before final elimination is
$$
B^6-\alpha^2(kr)^2q_gq_hT^4+kSZ^3a_5B.
$$
The last summand has binary degree at least four. The entire linearized incidence map has zero component in binary degree two. Thus even after *all* complementary corrections the coefficient of $T^4$ must satisfy the following exact equation over the splitting field:
$$
15 c^4 L^2=\alpha^2(kr)^2 q_gq_h.
$$
The left side is a scalar times a square. On the right the binary quadratic $(kr)^2q_gq_h$ has discriminant 4 modulo 73 and hence nonzero discriminant in characteristic zero. Taking discriminants forces $\alpha=0$, then $cL=0$. This deduction uses the degree calculation over the number field and a nonzero reduction for the discriminant. Modular vanishing alone would not prove it. Reparametrizing higher coefficients of a weighted arc cannot change the displayed degree-two equation: weight four vanishes identically after elimination and weight five takes values in binary degree three.

Both surviving loci have exact lifts. For $c=a=0$, keep $x=rT$ and $b=L$. The plane sextic is the binary form $f+L^6$. Near the seed its simple roots lift to give the selected cubic. All cycles in this two-parameter family lie in the fixed surface $X\cap\{a=0,x=rT\}$, the cone on the smooth plane sextic $f(S,Z)+b^6=0$. On resolving that cone its fourth cohomology has only type $(2,2)$, so pulling the protected $(3,1)$ class to the family gives zero. Equivalently, resolve the correspondence and lift the map to the resolved surface by resolving its graph. For $L=a=0$, take $b=cT$ and $x=r(c)T$ with $r(c)^6=-1-c^6$, $r(0)=r$. The binary factorization stays fixed and the parameter base has dimension one.

A weighted leading direction with nonzero distinguished amplitude is now excluded. The calculation through weight six does not identify the entire reduced local Hilbert scheme. An additional component could have higher contact with the binary plane or scalar line above. Investigating such a component would require a transverse calculation along one of those exact families. No positive cylinder or exact target membership follows. A separate candidate screen can impose smoothness or exclude plane cubics whose swept image is contained in a fixed surface before evaluating their pairing.

Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
