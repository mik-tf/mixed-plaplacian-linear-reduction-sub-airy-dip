import Mathlib

namespace MixedPlapAiry

theorem secant_sign {a b x D V s d : ℝ}
    (hab : a < b)
    (hin : a ≤ x → x ≤ b → D ≤ 0 ∧ V ≤ s * x + d)
    (hout : x < a ∨ b < x → 0 ≤ D ∧ s * x + d ≤ V) :
    0 ≤ (V - s * x - d) * D := by
  by_cases hxa : x < a
  · obtain ⟨hD, hV⟩ := hout (Or.inl hxa)
    exact mul_nonneg (by linarith) hD
  · by_cases hbx : b < x
    · obtain ⟨hD, hV⟩ := hout (Or.inr hbx)
      exact mul_nonneg (by linarith) hD
    · obtain ⟨hD, hV⟩ := hin (not_lt.mp hxa) (not_lt.mp hbx)
      exact mul_nonneg_of_nonpos_of_nonpos (by linarith) hD

theorem strict_secant_integral {α : Type} (x D V : α → ℝ)
    (J : (α → ℝ) → ℝ) (a b s d : ℝ) (hab : a < b)
    (hin : ∀ i, a ≤ x i → x i ≤ b → D i ≤ 0 ∧ V i ≤ s * x i + d)
    (hout : ∀ i, x i < a ∨ b < x i → 0 ≤ D i ∧ s * x i + d ≤ V i)
    (hne : ∃ i, V i ≠ s * x i + d ∧ D i ≠ 0)
    (hJ : ∀ w : α → ℝ, w = (fun i => (V i - s * x i - d) * D i) →
      (∀ i, 0 ≤ w i) → (∃ i, w i ≠ 0) → 0 < J w) :
    0 < J (fun i => (V i - s * x i - d) * D i) := by
  apply hJ _ rfl
  · intro i
    exact secant_sign hab (hin i) (hout i)
  · obtain ⟨i, hV, hD⟩ := hne
    refine ⟨i, mul_ne_zero ?_ hD⟩
    intro hzero
    apply hV
    linarith

theorem right_lobe_forced {a X M : ℝ}
    (ha : 0 ≤ a) (hm : M < 0) (hx : 0 ≤ X) (h : X < a * M) : False := by
  nlinarith

theorem nonlinear_excluded {X M E s d Y : ℝ}
    (hx : 0 ≤ X) (hm : M < 0) (he : 0 < E)
    (hs : 0 ≤ s) (hd : d ≤ 0) (hy : Y ≤ 0)
    (hi : Y = E + s * X + d * M) : False := by
  nlinarith

theorem escape_bound {a b A B K C : ℝ}
    (ha : 0 < a) (hA : 0 < A) (hk : 0 < K) (hc : 0 ≤ C)
    (h1 : A ≤ K * a) (h2 : b ≤ B) (h3 : C * a ≤ b) :
    C / K ≤ B / A := by
  rw [div_le_div_iff₀ hk hA]
  have h4 : C * A ≤ C * (K * a) := mul_le_mul_of_nonneg_left h1 hc
  have h5 : K * (C * a) ≤ K * b := mul_le_mul_of_nonneg_left h3 hk.le
  have h6 : K * b ≤ K * B := mul_le_mul_of_nonneg_left h2 hk.le
  linarith

theorem airy_dip {a b e f : ℝ} (ha : 0 < a) (he : 0 < a - e)
    (h : b * e < a * f) : (b - f) / (a - e) < b / a := by
  rw [div_lt_div_iff₀ he ha]
  linarith

end MixedPlapAiry
