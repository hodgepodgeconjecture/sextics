# Reduced singular conics and the protected alternating pairing

This extends the [smooth-conic source census](pointed-source.md) to every reduced singular plane conic over the prime field of 13 elements. A node of a rational pair is rational; the two distinct line components are either individually rational or exchanged by quadratic Frobenius. The test counts actual conics, with the finite-field labels expanded under the diagonal group.

| Line pair | Conics | Nonzero source obstruction | Nonzero alternating pairing | Pairing-nonzero tangent plane extending to order two |
| --- | ---: | ---: | ---: | ---: |
| Split | 25,938 | 4,536 | 1,296 | 0 |
| Conjugate | 1,386 | 468 | 468 | 0 |

The split count includes 8,640 pairs on which the restricted source polynomial vanishes. The 531 conjugate records at point-orbit representatives expand to 1,386 conics. The last column excludes a simultaneous extension of the two paired directions to the second-order neighborhood of a smooth base, including tangent planes over the algebraic closure of the residue field. Higher-contact branches and pairings at different fibers remain possible.

## Computation and geometry

At each rational center enumerate all rational line directions by exact substitution into the sextic. For conjugates use $u^2=2$ over $\mathbf F_{13}$ and work in the tangent hyperplane modulo the center. A line direction is a point of projective three-space over $\mathbf F_{169}$. Impose the quadratic Taylor equation in each echelon chart, including identically zero quadratics. Along an eligible direction $v$, $F(v+kP)$ now has degree at most three in $k$; four evaluations finish the line test. Frobenius fixes the pivot coordinate. Retaining the first nonzero imaginary coordinate with coefficient between 1 and 6 selects one of the conjugates. Each node is intrinsic, so weighting its records by its point-orbit size counts each pair once.

For a plane section $F=qH$, the normal map on the conic has three quintic columns and one quartic factor column; the source is $A|_C$. Use the three free ambient coordinates times all linear forms and the five independent conic corrections. On a split pair use $q=st$ and on a conjugate pair $q=t^2-2s^2$. The latter uses the rational and imaginary parts of values along one geometric branch for exact base-field linear algebra. The checked polynomial in the programs is $7F$; the nonzero scaling has no effect on these rank tests.

For the alternating form use $\det N_{C/X}=\omega_C$ and the trace of $\delta(A)\wedge v\wedge w$. Choose two normal-map input sections of degree minus one whose quintic outputs $f,g$ are coprime on both branches and nonzero for the first pivot at infinity. The two lifts of $A$ give the determinant numerator $n$ (including $A$) over $fg$. On a branch the residue sum at the zeros of $f$ is the top coefficient of $(n/g)\bmod f$, divided by the leading coefficient of $f$. This follows by polynomial division or expansion at infinity and allows repeated roots. Solve $n=gu+fv$ with both multipliers of degree at most four to compute it. The two affine branch trivializations have opposite signs for $q=st$. For the conjugate pair the dualizing factor on $s=1$ is $1/(2u)$, so the sum of conjugate residues is the imaginary coefficient. The two-pivot calculation also checks surjectivity of the normal map on the conic wherever the positive pairing test is used. A second independent pivot choice reproduces the nonzero split matrices.

For a tangent with ambient motion $v$, conic correction $dq$, and complementary factor correction $dH$, compute $dH=(dF(v)-H\,dq)/q$. Differentiate in the transverse variable on each branch to evaluate this polynomial. Project the polarization of $D^2F(v,v)-2\,dq\,dH$ into the cokernel of the entire incidence differential. A quadratic obstruction annihilating the radical of a rank-two pairing descends to its two-dimensional quotient. Any pairing-nonzero plane maps isomorphically onto that quotient, so one nonzero descended quadratic excludes it. This test excludes all 1,296 split cases and the 414 conjugate cases with rank-two pairing.

## The 54 exceptional rank-four traces in characteristic zero

The other 54 have a different obstruction. Set $(X,x,w,y,a,b)=(s,z,ds,rz,0,t)$ with $r^6=-1$, $d^3=-1$, $k=5/7$ and $\lambda^3=k-2$. Select $q=t^2-\lambda s^2$; the sextic factor is $H=t^4+\lambda s^2t^2+\lambda^2s^4$. This gives 54 distinct characteristic-zero seeds. The script matches all rank-four residue-field records after the coordinate scaling on $t$.

Allow plane corrections in $w,y,a$. Modulo $q$ the $y$ derivative is $6r^5z^5$ and $H=3\lambda^2s^4$. Both remaining derivatives are linear multiples of $H$. A nonzero linear $y$ motion cannot be divisible by $s^4$ after multiplication by $z^5$ (the conic ring is free over the binary $s,z$ ring with basis $1,t$). Thus all six tangents are arbitrary linear motions $W=W_0z+ws+vt$ in $w$ and $E=E_0z+as+bt$ in $a$. The target is $r^3s^3z^3$. With pivots $F_y,H$, the residue trace is, up to a common nonzero scalar,
$$
 W_0\wedge b+v\wedge E_0.
$$
Indeed on the two branches at the vertex $z=1,t=\pm\sqrt\lambda s$ the alternating determinant in $W,E$ is multiplied by a unit times $ds/(\pm\sqrt\lambda s^2)$. Only its term linear in $t$ survives the sum.

A convenient first factor correction is $dq=LsW+(Mz+Nt)E$ where $L=d^2\lambda$, $M=kr/(3\lambda)$, $N=-k/(3\lambda^2)$. Its complementary correction modulo $q$ is $-3\lambda s^2(LsW+NtE)$. The driver derives both from the full sextic. Write $\mu=-k/(3\lambda^2d^2)$. Up to a nonzero scalar the quadratic obstruction in the degree-six quotient by $(q,s^4,z^5)$ is
$$
s^2\left(3z^2WE+stWE/r+\lambda szWE+\mu tzE^2\right).
$$
Three independent coefficient positions already require $W_0E_0=0$, $W_0a+E_0w=0$ and $3(W_0b+E_0v)+\mu E_0^2=0$. On a two-dimensional linear tangent plane the first identity forces either $W_0$ or $E_0$ to vanish identically. If both vanish the pairing vanishes. If only $W_0$ vanishes then $v=-\mu E_0/3$ on the plane, again giving zero pairing. If only $E_0$ vanishes then $b=0$ on the plane. This proves the exclusion over characteristic zero without promoting a modular vanishing to an identity. The replay also compares all four independent quadratic coefficients and the trace with the independent numerical normal calculation at 13.

## Reproduction

Run from this directory. The split input is all rational point representatives, including nodes with $A(P)=0$.

```sh
python pointed_source.py centers > centers
python split_pair_census.py < centers > split
python nodal_dualizing.py < split > positive
python nodal_pair_gate.py < positive
c++ -std=c++17 -O3 conjugate_lines.cpp -o conjugate_scan
./conjugate_scan < centers > conjugates 2> node-tallies
python conjugate_pair_gate.py < conjugates > conjugate-positive
python resonant_conic_identity.py
python resonant_conic_replay.py < conjugate-positive
```

These are local geometric and exact algebraic results. A global supported target class and the protected certificate remain open. Prepared with OpenAI Codex assistance for `hodgepodgeconjecture`.
