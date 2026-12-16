import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
The exact two-step partial current for w^6 + beta*w^3 + C = 0.

This research module does not claim HasCertificate. It retains the explicit
remainder and proves no assertion that that remainder has a rational primitive.
Prepared with OpenAI Codex assistance for hodgepodgeconjecture.
-/

noncomputable section

namespace DiscriminantFreeCurrent

variable {K : Type*} [Field K] [CharZero K]

def criticalFactor (β w : K) : K := β + 2*w^3

def profileT (β w : K) : K :=
  -(30*w^4 + 6*β*w)/(6*w^5 + 3*β*w^2)^3

def profileP (β w : K) : K := -1/(3*w^5*criticalFactor β w)

def profileQ (w : K) : K := -1/(5*w^5)

def densityDerivative (E : Derivation ℤ K K) (h f : K) : K := E f + h*f

/-- Differentiate the actual root relation, with C held fixed. -/
theorem root_derivative (E : Derivation ℤ K K) (β C w : K)
    (hw : w ≠ 0) (hcrit : criticalFactor β w ≠ 0)
    (hroot : w^6 + β*w^3 + C = 0) (hβ : E β = 1) (hC : E C = 0) :
    E w = -w/(3*criticalFactor β w) := by
  have hzero : E (w^6 + β*w^3 + C) = 0 := by rw [hroot, map_zero]
  simp only [map_add, Derivation.leibniz, Derivation.leibniz_pow,
    smul_eq_mul, nsmul_eq_mul, hβ, hC] at hzero
  have hmul : w^2*(3*criticalFactor β w*E w+w) = 0 := by
    dsimp [criticalFactor]
    linear_combination hzero
  have hlinear : 3*criticalFactor β w*E w+w = 0 :=
    (mul_eq_zero.mp hmul).resolve_left (pow_ne_zero _ hw)
  apply (eq_div_iff (mul_ne_zero (by norm_num) hcrit)).2
  linear_combination hlinear

/-- First of the two rational antiderivatives; no existence premise. -/
theorem profileQ_derivative (E : Derivation ℤ K K) (β w : K)
    (hw : w ≠ 0) (hcrit : criticalFactor β w ≠ 0)
    (hwjet : E w = -w/(3*criticalFactor β w)) :
    E (profileQ w) = profileP β w := by
  have h5 : E (5:K) = 0 := E.map_natCast 5
  simp only [profileQ, profileP, Derivation.leibniz_div, map_neg,
    Derivation.map_one_eq_zero,
    Derivation.leibniz, Derivation.leibniz_pow, h5, hwjet,
    smul_eq_mul, nsmul_eq_mul]
  field_simp
  ring

/-- The derivative of profileP is the double-pole residue coefficient. -/
theorem profileP_derivative (E : Derivation ℤ K K) (β w : K)
    (hw : w ≠ 0) (hcrit : criticalFactor β w ≠ 0)
    (hβ : E β = 1) (hwjet : E w = -w/(3*criticalFactor β w)) :
    E (profileP β w) = profileT β w := by
  have h2 : E (2:K) = 0 := E.map_natCast 2
  have h3 : E (3:K) = 0 := E.map_natCast 3
  have hfactor : 6*w^5 + 3*β*w^2 = 3*w^2*criticalFactor β w := by
    dsimp [criticalFactor]
    ring
  have hcriticalJet : E (criticalFactor β w) = 1+6*w^2*E w := by
    simp only [criticalFactor, map_add, Derivation.leibniz, Derivation.leibniz_pow,
      h2, hβ, smul_eq_mul, nsmul_eq_mul]
    ring
  simp only [profileP, profileT, Derivation.leibniz_div, map_neg,
    Derivation.map_one_eq_zero, Derivation.leibniz, Derivation.leibniz_pow,
    h3, hcriticalJet, hwjet, smul_eq_mul, nsmul_eq_mul]
  rw [hfactor]
  field_simp
  dsimp [criticalFactor]
  ring

omit [CharZero K] in
/-- Product-rule reduction including the divergence correction h. -/
theorem density_two_step (E : Derivation ℤ K K) (h A T P Q : K)
    (hP : E P = T) (hQ : E Q = P) :
    A*T = densityDerivative E h (A*P-densityDerivative E h A*Q) +
      densityDerivative E h (densityDerivative E h A)*Q := by
  simp only [densityDerivative, map_add, map_sub, Derivation.leibniz,
    smul_eq_mul, hP, hQ]
  ring

/-- The complete two-step identity on the sextic root field.
The final term is an explicit remainder, not assumed to vanish. -/
theorem partial_current (E : Derivation ℤ K K) (h A β C w : K)
    (hw : w ≠ 0) (hcrit : criticalFactor β w ≠ 0)
    (hroot : w^6 + β*w^3 + C = 0) (hβ : E β = 1) (hC : E C = 0) :
    A*profileT β w =
      densityDerivative E h
        (A*profileP β w-densityDerivative E h A*profileQ w) -
      densityDerivative E h (densityDerivative E h A)/(5*w^5) := by
  have hwjet := root_derivative E β C w hw hcrit hroot hβ hC
  have hid := density_two_step E h A (profileT β w) (profileP β w) (profileQ w)
    (profileP_derivative E β w hw hcrit hβ hwjet)
    (profileQ_derivative E β w hw hcrit hwjet)
  simpa only [profileQ, mul_neg, mul_one, mul_div, neg_div, sub_eq_add_neg] using hid

def jacobianFrame (Dx Dy : Derivation ℤ K K) (C H : K) : Derivation ℤ K K :=
  (Dy C/H) • Dx - (Dx C/H) • Dy

omit [CharZero K] in
/-- The determinant frame differentiates beta and holds C fixed. -/
theorem jacobian_frame_values (Dx Dy : Derivation ℤ K K) (β C H : K)
    (hH : H ≠ 0) (hdet : H = Dx β*Dy C-Dy β*Dx C) :
    jacobianFrame Dx Dy C H β = 1 ∧ jacobianFrame Dx Dy C H C = 0 := by
  simp only [jacobianFrame, sub_apply, smul_apply, smul_eq_mul]
  constructor
  · field_simp
    linear_combination -hdet
  · ring

omit [CharZero K] in
/-- Commuting mixed partials give the required volume correction. -/
theorem jacobian_frame_divergence (Dx Dy : Derivation ℤ K K) (C H : K)
    (hH : H ≠ 0) (hcomm : Dx (Dy C) = Dy (Dx C)) :
    Dx (Dy C/H)-Dy (Dx C/H) = -jacobianFrame Dx Dy C H H/H := by
  simp only [jacobianFrame, sub_apply, smul_apply,
    Derivation.leibniz_div, smul_eq_mul, hcomm]
  field_simp
  ring

def weightedDerivative (L : Derivation ℤ K K) (H f : K) : K :=
  (H*L f-f*L H)/H^2

omit [CharZero K] in
/-- Identify the weighted derivative with the corrected divergence operator. -/
theorem weighted_is_density (L : Derivation ℤ K K) (H f : K) (hH : H ≠ 0) :
    weightedDerivative L H f = densityDerivative ((H⁻¹:K) • L) (-L H/H^2) f := by
  simp only [weightedDerivative, densityDerivative, smul_apply, smul_eq_mul]
  field_simp
  ring

omit [CharZero K] in
/-- The second weighted derivative, with all denominator powers retained. -/
theorem second_weighted_derivative (L : Derivation ℤ K K) (H A : K)
    (hH : H ≠ 0) :
    weightedDerivative L H (weightedDerivative L H A) =
      (H*L (H*L A-A*L H)-3*(H*L A-A*L H)*L H)/H^4 := by
  dsimp [weightedDerivative]
  simp only [Derivation.leibniz_div, Derivation.leibniz_pow, smul_eq_mul,
    nsmul_eq_mul]
  field_simp
  ring

/-- Assemble the root-field reduction with the explicit weighted remainder.
Here L beta = H and L C = 0; there is no primitive-existence hypothesis. -/
theorem weighted_partial_current (L : Derivation ℤ K K) (H A β C w : K)
    (hH : H ≠ 0) (hw : w ≠ 0) (hcrit : criticalFactor β w ≠ 0)
    (hroot : w^6 + β*w^3 + C = 0) (hβ : L β = H) (hC : L C = 0) :
    A*profileT β w =
      weightedDerivative L H
        (A*profileP β w-weightedDerivative L H A*profileQ w) -
      (H*L (H*L A-A*L H)-3*(H*L A-A*L H)*L H)/(5*w^5*H^4) := by
  let E : Derivation ℤ K K := (H⁻¹:K) • L
  have hEβ : E β = 1 := by simp [E, hβ, hH]
  have hEC : E C = 0 := by simp [E, hC]
  have hid := partial_current E (-L H/H^2) A β C w hw hcrit hroot hEβ hEC
  dsimp [E] at hid
  simp only [← weighted_is_density L H _ hH, second_weighted_derivative L H A hH,
    div_div] at hid
  simpa only [mul_comm] using hid

end DiscriminantFreeCurrent

#print axioms DiscriminantFreeCurrent.root_derivative
#print axioms DiscriminantFreeCurrent.profileQ_derivative
#print axioms DiscriminantFreeCurrent.profileP_derivative
#print axioms DiscriminantFreeCurrent.density_two_step
#print axioms DiscriminantFreeCurrent.partial_current
#print axioms DiscriminantFreeCurrent.jacobian_frame_values
#print axioms DiscriminantFreeCurrent.jacobian_frame_divergence
#print axioms DiscriminantFreeCurrent.weighted_is_density
#print axioms DiscriminantFreeCurrent.second_weighted_derivative
#print axioms DiscriminantFreeCurrent.weighted_partial_current
