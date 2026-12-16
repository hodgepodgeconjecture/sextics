# Quadratic multiples of the Fermat triple denominators at five

Let $H=\sum_{i=0}^5 Z_i^6$ be the reduction of the pinned sextic at five. For a three-element subset $I$ containing exactly one of $X_0,Y_0$, let $H_I=\sum_{i\in I}Z_i^6$. These are the denominators of the [twelve oriented Fermat certificates](first-octic-direction.md#control-on-the-fermat-fiber). Multiplying one by an invariant quadratic gives a family of octic residue denominators that may acquire arbitrary higher-order corrections. Over any finite unramified extension of $\mathbb Q_5$, every such family fails the necessary denominator equations through 25. The result allows any numerator and any higher-order changes to the denominator, including changes outside the family.

To see why there are six projective families, use $H_{I^c}=H-H_I$ and take denominator classes modulo $H$. Representatives can therefore be chosen among the triples omitting $Y_2$. For such a triple the invariant field $P\sum_{i\in I} Z_i\partial_i$ already belongs to the Euler-reduced basis; it gives $PH_I$ at five. The four invariant quadratic monomials give four independent columns. Using this basis, restrict the [unramified first-digit solver](octic-unramified-shear-families.md) to the residue parameters of the triple. For a lift of a residue parameter vector, the derivative terms still involve all 36 ambient denominator coordinates. Eliminate these correction variables from the necessary mod-25 equations and test the resulting projective charts over the algebraic closure of the residue field. All six parameter spaces have empty lift locus. The same geometric test excludes the whole $X_0$ single-component space through 25.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_fermat_triple_residues.py
```
