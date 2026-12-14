/-
CatalanExponent.lean (13 Dec 2026; 14 Dec: G_summable, G_hasSum, the restatements with Mathlib's default
instances; after the first compile of the independence part: import of Dirichlet.TrivialIndex (defines DLIndex.zeta),
the OneKummerTheory instance, the log 2 cases of pi_log2_indep and pi_log2_mem_F1, and the order of the families from
sumElim_of_tower), Marcos Costa Santos Carreira; prepared with AI assistance (Claude).
Catalan's constant G = ∑ (-1)^j/(2j+1)^2 has irrationality exponent 2.
Compiled inside OpenAI's math release (github.com/openai/math, 12 Dec 2026), lean/ folder, Lean 4.34.1.
Ingredients, all from the release:
  * OAI.InternalCatalan.catalan_irrational (module OAI.NumberTheory.Catalan.Main): G is irrational;
  * MixedTate.DirichletCurve.assemblyStep: every Dirichlet L-value of the DLIndex family lies in Curves.periodField,
    with the instances Curves.FreeLine.assembled, Curves.CurveTopo.assembled and Curves.IteratedComparison.assembled;
  * MixedTate.DLIndex.catalan_val_eq: the L-value of the character mod 4 at 2 equals G;
  * CurvePeriods.real_curve_period_approximation: every irrational real element of the curve-period field has
    irrationality exponent 2.
The statement below has the same form as CurvePeriods.irrationality_exponent, specialized to G.
-/
import OAI.NumberTheory.Transcendence.CurvePeriods.ApproximationAndSubspace
import OAI.NumberTheory.Transcendence.MixedTate.PeriodValues
import OAI.NumberTheory.Transcendence.MixedTate.Dirichlet.Index
import OAI.NumberTheory.Transcendence.Proofs.CurvePeriodFoundations
import OAI.NumberTheory.Transcendence.Proofs.PolynomialApproximation
import OAI.NumberTheory.Catalan.Main
import OAI.NumberTheory.Transcendence.MixedTate.NumericalPeriods
import OAI.NumberTheory.Transcendence.Proofs.CommonPeriodFields
import OAI.NumberTheory.Transcendence.MixedTate.OverOne
import OAI.NumberTheory.Transcendence.MixedTate.OneKummer
import OAI.NumberTheory.Transcendence.Shared.Logs
import OAI.NumberTheory.Transcendence.Shared.TatePi
import OAI.NumberTheory.Transcendence.MixedTate.Dirichlet.TrivialIndex

namespace CatalanExponent

open Filter OAI.NumberTheory.Transcendence

/-- Catalan's constant, written exactly as in `OAI.InternalCatalan.catalan_irrational`. -/
noncomputable def G : ℝ := ∑' j : ℕ, (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2

theorem G_eq : G = ∑' m : ℕ, (-1 : ℝ) ^ m / (2 * m + 1) ^ 2 := by
  unfold G
  exact tsum_congr fun j => by
    simp only [Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one]

/-- The series defining `G` converges absolutely, so `∑'` (which is 0 for non-summable families) is its usual sum. -/
theorem G_summable : Summable (fun j : ℕ => (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2) := by
  have hs : Summable (fun j : ℕ => 1 / ((j + 1 : ℕ) : ℝ) ^ 2) :=
    (summable_nat_add_iff 1).mpr (Real.summable_one_div_nat_pow.mpr (by norm_num : 1 < 2))
  apply Summable.of_norm_bounded hs
  intro j
  have h1 : ((j + 1 : ℕ) : ℝ) ^ 2 ≤ ((2 * j + 1 : ℕ) : ℝ) ^ 2 := by
    gcongr
    omega
  have h0 : (0 : ℝ) < ((j + 1 : ℕ) : ℝ) ^ 2 := by positivity
  calc ‖(-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2‖ = 1 / ((2 * j + 1 : ℕ) : ℝ) ^ 2 := by
        first
          | simp
          | rw [norm_div, norm_pow, norm_neg, norm_one, one_pow, norm_pow, Real.norm_natCast]
    _ ≤ 1 / ((j + 1 : ℕ) : ℝ) ^ 2 := one_div_le_one_div_of_le h0 h1

theorem G_hasSum : HasSum (fun j : ℕ => (-1 : ℝ) ^ j / ((2 * j + 1 : ℕ) : ℝ) ^ 2) G := by
  unfold G
  exact G_summable.hasSum

theorem G_irrational : Irrational G := OAI.InternalCatalan.catalan_irrational

theorem G_mem_periodField : (G : ℂ) ∈ Curves.periodField := by
  have : Curves.FreeLine := Curves.FreeLine.assembled
  have : Curves.CurveTopo := Curves.CurveTopo.assembled
  have : Curves.IteratedComparison := Curves.IteratedComparison.assembled
  have h : MixedTate.DLIndex.catalan.1.val ∈ Curves.periodField :=
    (MixedTate.DirichletCurve.assemblyStep :
      ∀ i : MixedTate.DLIndex, i.val ∈ Curves.periodField) MixedTate.DLIndex.catalan.1
  rw [MixedTate.DLIndex.catalan_val_eq, ← G_eq] at h
  exact h

/-- Catalan's constant has irrationality exponent 2 (same form as `CurvePeriods.irrationality_exponent`). -/
theorem catalan_irrationality_exponent :
    (⨆ w : ℝ, ⨆ (_ : ∃ᶠ n : ℕ in atTop, ∃ m : ℤ,
      G ≠ m / n ∧ |G - m / n| < n ^ (-w)), (w : EReal)) = 2 :=
  CurvePeriods.real_curve_period_approximation.irrational G
    (CurvePeriods.mem_periodReal.mpr G_mem_periodField) G_irrational

/-! ## Algebraic independence of π, log 2 and G (added 13 Dec 2026)
Ingredients from the release:
  * MixedTate.algebraicIndependent_pi_primeLogs (module MixedTate.NumericalPeriods; comparator challenge
    ComplexLogarithms): π and the logarithms of all primes are algebraically independent over the algebraic numbers;
  * MixedTate.DirichletOverOne.assembled (Proofs.CommonPeriodFields): the Dirichlet L-values of the DLIndex family are
    algebraically independent over F1, the field of periods of 1-motives;
  * MixedTate.logField_le_F1, mem_logField, tatePeriod_mem_iff_pi: π and log 2 lie in F1.
Mathlib's AlgebraicIndependent.sumElim_of_tower combines the two independence statements. -/

-- as in the release's challenge file ComplexLogarithms.lean: match the complex instances of the solution;
-- restored below with `attribute [instance]`, as in the release's challenge file LipschitzHilbert.lean
attribute [-instance] instCommCStarAlgebraComplex

local notation "ℚ̄" => algebraicClosure ℚ ℂ

theorem pi_log2_indep : AlgebraicIndependent ℚ̄ ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] := by
  have h := MixedTate.algebraicIndependent_pi_primeLogs
  let e : Fin 2 → Option Nat.Primes := ![none, some ⟨2, Nat.prime_two⟩]
  have he : Function.Injective e := by
    intro a b hab
    fin_cases a <;> fin_cases b <;> simp_all [e]
  convert h.comp e he using 1
  funext i
  fin_cases i
  · simp [e]
  · show ((Real.log 2 : ℝ) : ℂ) = ((Real.log (((⟨2, Nat.prime_two⟩ : Nat.Primes) : ℕ) : ℝ) : ℝ) : ℂ)
    first
      | norm_num
      | simp

theorem G_indep_F1 : AlgebraicIndependent MixedTate.F1 (fun _ : Unit => (G : ℂ)) := by
  have h2 := MixedTate.DirichletOverOne.assembled.all.comp
    (fun _ : Unit => MixedTate.DLIndex.catalan.1) (fun a b _ => Subsingleton.elim a b)
  convert h2 using 1
  funext u
  rw [Function.comp_apply, MixedTate.DLIndex.catalan_val_eq, ← G_eq]

theorem pi_log2_mem_F1 :
    Set.range ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] ⊆ Set.range (algebraMap MixedTate.F1 ℂ) := by
  have : MixedTate.OneKummerTheory := MixedTate.OneKummerTheory.assembled
  rintro _ ⟨i, rfl⟩
  fin_cases i
  · exact ⟨⟨_, (tatePeriod_mem_iff_pi _).mp (MixedTate.logField_le_F1 (mem_logField (by simp)))⟩, rfl⟩
  · refine ⟨⟨_, MixedTate.logField_le_F1 (mem_logField ?_)⟩, rfl⟩
    -- fin_cases leaves the coercion of log 2 unfolded to ⟨Real.log 2, 0⟩; restate it as a coercion first
    show Complex.exp ((Real.log 2 : ℝ) : ℂ) ∈ _
    rw [← Complex.ofReal_exp, Real.exp_log (by norm_num)]
    first
      | exact_mod_cast natCast_mem (algebraicClosure ℚ ℂ) 2
      | simpa using natCast_mem (algebraicClosure ℚ ℂ) 2

/-- π, log 2 and Catalan's constant are algebraically independent over the algebraic numbers
(the family is (π, log 2) followed by G). -/
theorem pi_log2_G_algebraicIndependent :
    AlgebraicIndependent ℚ̄
      (Sum.elim ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] (fun _ : Unit => (G : ℂ))) := by
  -- Mathlib's sumElim_of_tower gives the family in the order (G) then (π, log 2); reorder with Sum.swap
  have h := pi_log2_indep.sumElim_of_tower (S := MixedTate.F1) pi_log2_mem_F1 G_indep_F1
  have hs : Function.Injective (Sum.swap : Fin 2 ⊕ Unit → Unit ⊕ Fin 2) :=
    fun a b hab => by simpa using congrArg Sum.swap hab
  convert h.comp Sum.swap hs using 1
  funext s
  cases s <;> rfl

theorem G_zeta3_indep_F1 : AlgebraicIndependent MixedTate.F1 ![(G : ℂ), riemannZeta 3] := by
  let f : Fin 2 → MixedTate.DLIndex := ![MixedTate.DLIndex.catalan.1, MixedTate.DLIndex.zeta 0]
  have hn : ∀ i, (f i).n = ![2, 3] i := by
    intro i
    fin_cases i <;> rfl
  have hf : Function.Injective f := by
    intro a b hab
    have h := congrArg MixedTate.DLIndex.n hab
    rw [hn, hn] at h
    fin_cases a <;> fin_cases b <;> simp_all
  convert MixedTate.DirichletOverOne.assembled.all.comp f hf using 1
  funext i
  fin_cases i
  · show (G : ℂ) = MixedTate.DLIndex.catalan.1.val
    rw [MixedTate.DLIndex.catalan_val_eq, ← G_eq]
  · show riemannZeta 3 = (MixedTate.DLIndex.zeta 0).val
    rw [MixedTate.DLIndex.zeta_val]
    norm_num

/-- π, log 2, Catalan's constant and ζ(3) are algebraically independent over the algebraic numbers
(the family is (π, log 2) followed by (G, ζ(3))). -/
theorem pi_log2_G_zeta3_algebraicIndependent :
    AlgebraicIndependent ℚ̄
      (Sum.elim ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] ![(G : ℂ), riemannZeta 3]) := by
  have h := pi_log2_indep.sumElim_of_tower (S := MixedTate.F1) pi_log2_mem_F1 G_zeta3_indep_F1
  have hs : Function.Injective (Sum.swap : Fin 2 ⊕ Fin 2 → Fin 2 ⊕ Fin 2) :=
    fun a b hab => by simpa using congrArg Sum.swap hab
  convert h.comp Sum.swap hs using 1
  funext s
  cases s <;> rfl

-- Restore Mathlib's default instance, then restate both theorems with the default instances.
-- `exact` succeeds only if the two statements agree definitionally.
attribute [instance] instCommCStarAlgebraComplex

/-- `pi_log2_G_algebraicIndependent`, stated with Mathlib's default instances. -/
theorem pi_log2_G_algebraicIndependent_default :
    AlgebraicIndependent (algebraicClosure ℚ ℂ)
      (Sum.elim ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] (fun _ : Unit => (G : ℂ))) := by
  exact pi_log2_G_algebraicIndependent

/-- `pi_log2_G_zeta3_algebraicIndependent`, stated with Mathlib's default instances. -/
theorem pi_log2_G_zeta3_algebraicIndependent_default :
    AlgebraicIndependent (algebraicClosure ℚ ℂ)
      (Sum.elim ![(Real.pi : ℂ), ((Real.log 2 : ℝ) : ℂ)] ![(G : ℂ), riemannZeta 3]) := by
  exact pi_log2_G_zeta3_algebraicIndependent

end CatalanExponent

#print axioms CatalanExponent.catalan_irrationality_exponent
#print axioms CatalanExponent.pi_log2_G_algebraicIndependent
#print axioms CatalanExponent.pi_log2_G_zeta3_algebraicIndependent
#print axioms CatalanExponent.G_hasSum
#print axioms CatalanExponent.pi_log2_G_algebraicIndependent_default
#print axioms CatalanExponent.pi_log2_G_zeta3_algebraicIndependent_default
