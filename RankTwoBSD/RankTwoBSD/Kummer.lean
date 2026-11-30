module

public import Mathlib.Algebra.Module.Submodule.Equiv

/-!
# Splitting the Kummer sequence by auxiliary evaluation

The arithmetic interpretation is `MW = E(ℚ)/q`, `Sel = Sel_q(E/ℚ)` and
`Sha = Ш(E/ℚ)[q]`. Exactness and the auxiliary evaluation on rational
points are inputs. The resulting identification with the evaluation kernel
is proved below and requires no bound on the dimension of the Selmer group.
-/

@[expose] public section

namespace RankTwoBSD

/-- An abstract short exact sequence presenting the residual Kummer sequence. -/
structure KummerSequence (F MW Sel Sha : Type*) [Field F]
    [AddCommGroup MW] [Module F MW] [AddCommGroup Sel] [Module F Sel]
    [AddCommGroup Sha] [Module F Sha] where
  kummer : MW →ₗ[F] Sel
  quotient : Sel →ₗ[F] Sha
  kummer_injective : Function.Injective kummer
  range_eq_ker : LinearMap.range kummer = LinearMap.ker quotient
  quotient_surjective : Function.Surjective quotient

namespace KummerSequence

variable {F MW Sel Sha Aux : Type*} [Field F]
    [AddCommGroup MW] [Module F MW] [AddCommGroup Sel] [Module F Sel]
    [AddCommGroup Sha] [Module F Sha] [AddCommGroup Aux] [Module F Aux]
variable (d : KummerSequence F MW Sel Sha)
variable (eval : Sel →ₗ[F] Aux) (e : MW ≃ₗ[F] Aux)
variable (h : eval.comp d.kummer = e.toLinearMap)

@[simp] theorem quotient_kummer (m : MW) : d.quotient (d.kummer m) = 0 := by
  apply LinearMap.mem_ker.mp
  rw [← d.range_eq_ker]
  exact LinearMap.mem_range.mpr ⟨m, rfl⟩

include h

theorem eval_kummer (m : MW) : eval (d.kummer m) = e m :=
  congrArg (fun f : MW →ₗ[F] Aux => f m) h

/-- Subtract the rational Kummer image with the same auxiliary evaluations. -/
def normalizedLift (s : Sel) : LinearMap.ker eval :=
  ⟨s - d.kummer (e.symm (eval s)), by
    apply LinearMap.mem_ker.mpr
    rw [map_sub, d.eval_kummer eval e h, e.apply_symm_apply, sub_self]⟩

/-- The two summands recover the original Selmer class. -/
theorem normalizedLift_add_kummer (s : Sel) :
    (d.normalizedLift eval e h s : Sel) + d.kummer (e.symm (eval s)) = s :=
  sub_add_cancel _ _

/-- Normalization preserves the class in the last term of the Kummer sequence. -/
@[simp] theorem quotient_normalizedLift (s : Sel) :
    d.quotient (d.normalizedLift eval e h s : Sel) = d.quotient s := by
  change d.quotient (s - d.kummer (e.symm (eval s))) = d.quotient s
  rw [map_sub, d.quotient_kummer, sub_zero]

/-- The projection to Ш[q] is bijective when restricted to the evaluation kernel. -/
theorem quotient_kernel_bijective :
    Function.Bijective (d.quotient.domRestrict (LinearMap.ker eval)) := by
  constructor
  · intro x y hxy
    change d.quotient (x : Sel) = d.quotient (y : Sel) at hxy
    have hdiff : (x : Sel) - (y : Sel) ∈ LinearMap.ker d.quotient := by
      apply LinearMap.mem_ker.mpr
      rw [map_sub, hxy, sub_self]
    rw [← d.range_eq_ker] at hdiff
    obtain ⟨m, hm⟩ := LinearMap.mem_range.mp hdiff
    have hx : eval (x : Sel) = 0 := LinearMap.mem_ker.mp x.property
    have hy : eval (y : Sel) = 0 := LinearMap.mem_ker.mp y.property
    have hmzero : m = 0 := by
      apply e.injective
      rw [map_zero, ← d.eval_kummer eval e h, hm, map_sub, hx, hy, sub_self]
    apply Subtype.ext
    apply sub_eq_zero.mp
    rw [← hm, hmzero, map_zero]
  · intro z
    obtain ⟨s, hs⟩ := d.quotient_surjective z
    exact ⟨d.normalizedLift eval e h s, (d.quotient_normalizedLift eval e h s).trans hs⟩

/-- The canonical equivalence sends a kernel element to its Kummer quotient class. -/
noncomputable def kernelEquivSha : LinearMap.ker eval ≃ₗ[F] Sha :=
  LinearEquiv.ofBijective (d.quotient.domRestrict (LinearMap.ker eval))
    (d.quotient_kernel_bijective eval e h)

@[simp] theorem kernelEquivSha_apply (x : LinearMap.ker eval) :
    d.kernelEquivSha eval e h x = d.quotient (x : Sel) := rfl

/-- The inverse accepts any lift of a Sha class and subtracts its rational component. -/
theorem kernelEquivSha_symm_apply_quotient (s : Sel) :
    (d.kernelEquivSha eval e h).symm (d.quotient s) = d.normalizedLift eval e h s := by
  apply (d.kernelEquivSha eval e h).injective
  rw [LinearEquiv.apply_symm_apply, kernelEquivSha_apply, quotient_normalizedLift]

end KummerSequence

end RankTwoBSD
