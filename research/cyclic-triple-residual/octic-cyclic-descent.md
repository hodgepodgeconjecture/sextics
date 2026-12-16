# Descent of a denominator with nontrivial cyclic character

Let $x=X_2$ and let $g$ replace $x$ by $\zeta_3 x$ while fixing the other five variables. For the [fixed instance](../../data/cyclic-triple-residual/instance.rec), suppose a homogeneous denominator of degree $d$ satisfies $D(gZ)=\zeta_3^rD(Z)$, with $r=1$ or $2$. **A certificate with this denominator gives a certificate for the same source with an invariant denominator of degree $d-r$** (invariant here means under $g$ alone). No assumption on the other symmetries is needed.

Consequently neither nontrivial cyclic character can occur for a degree-eight denominator. The [unrestricted degree bound](unrestricted-septic-and-octic-section.md) excludes the resulting degrees seven and six. The same reasoning excludes character two in degree nine. These statements allow arbitrary mixtures of the other symmetry characters within either cyclic class. Denominators mixing different cyclic characters remain possible.

## Proof

Write $v=N/D$ and $L(v)=-v(F)+F\operatorname{div}v$. The contract is $A+L(v)\in(F^2)$ in the localization away from $F$. Both $A$ and $F$ are fixed by $g$. Averaging the three conjugate vector fields preserves the contract, their homogeneous degrees, and the common denominator $D$ up to scalars. Thus we may take $v(gZ)=g v(Z)$. In $N_i$ the exponents of $x$ are congruent to $r$ modulo three for $i\ne 2$, and to $r+1$ modulo three for $i=2$.

For $q=1$ the identity $L(Fw)=F^2\operatorname{div}w$ shows that changing the rational field by a multiple of $F$ preserves the contract. In particular we can change $D$ modulo $F$, keeping $N$ fixed, or change any numerator modulo $F$. The allowed denominators are units in this localization. As $F$ is irreducible, a denominator congruent to $D$ modulo $F$ is still coprime to $F$.

The same argument applies if only the class of $D$ modulo $F$ has character $r$. Project $D$ to its $r$-part first. This gives a homogeneous representative congruent to $D$ modulo $F$, to which the averaging argument applies.

For $r=1$, both $D$ and all six numerators have a factor $x$. Divide it out. For $r=2$, put $F_0=F|_{x=0}$. This polynomial is irreducible over the complex numbers. Indeed $7F_0$ reduces at five to a smooth Fermat sextic in five variables. Properness of the projective singular locus gives smoothness in characteristic zero. A reducible projective hypersurface in this dimension would have intersecting components, hence a singular point.

Write $D=x^mE$ with $x\nmid E$. We may arrange that $F_0\nmid E|_{x=0}$. If $E|_{x=0}=F_0 S$, subtract $x^m F S$ from $D$, taking $S$ independent of $x$. The result has the same degree and cyclic character, represents the same nonzero class modulo $F$, and has strictly higher order in $x$. The order cannot exceed $d$, so the procedure stops. Continue to write $D=x^m E$ for this representative. Here $m\equiv2\pmod3$.

Clearing the contract gives
$$
F^2\mid D(AD-N(F))+F\big(D\operatorname{div}N-N(D)\big).
$$
First reduce modulo $F$ and use coprimality to write $AD-N(F)=FB$. The remaining divisibility is
$$
F\mid D(B+\operatorname{div}N)-N(D).
$$
Divide out $x^{m-1}$, which is coprime to $F$, and restrict to $x=0$. This gives $F_0\mid m E|_{x=0} N_2|_{x=0}$. Since $F_0$ is prime and the normalized $E$ does not vanish identically on its hypersurface, $N_2|_{x=0}=F_0 T$ for a polynomial $T$ in the other five variables. Replace $N_2$ by $N_2-FT$. Its constant term in $x$ now vanishes and all its powers of $x$ are multiples of three, so $x^3$ divides this numerator. All five other numerators were already divisible by $x^2$. Cancel $x^2$ from the six numerators and the denominator. In both cases the resulting denominator has cyclic character zero, the required degree and is coprime to $F$.

## Checks

The [replay](octic_cyclic_descent.py) reads the pinned target, checks its cyclic weights and the five branch partial derivatives at five, and exercises cancellation on the same sextic with a separate known source. In the character-two control the original denominator requires normalization modulo $F$ and the normal numerator has a nonzero constant term divisible by $F_0$. It checks the cleared identity before changing representatives, after changing the denominator, and after canceling. The proof above applies to the protected source.

```sh
python research/cyclic-triple-residual/octic_cyclic_descent.py
```
