module

public import RankTwoBSD.Kummer

/-!
# Restricting the global Kummer sequence to locally trivial classes

In the arithmetic application, `X` is H¹(ℚ,E[q]) and `Y` is H¹(ℚ,E)[q].
The input sequence is unrestricted. Local Kummer exactness identifies the
finite condition with the kernel of the local forgetful map.
-/

@[expose] public section

namespace RankTwoBSD

variable {F MW X Y ι : Type*} [Field F]
    [AddCommGroup MW] [Module F MW] [AddCommGroup X] [Module F X]
    [AddCommGroup Y] [Module F Y]
variable {Xv Yv : ι → Type*} [∀ v, AddCommGroup (Xv v)] [∀ v, Module F (Xv v)]
    [∀ v, AddCommGroup (Yv v)] [∀ v, Module F (Yv v)]

/-- Localization of both global cohomology terms is compatible with forgetting
the residual coefficients. Exactness at each local residual term is an input. -/
structure KummerDiagram (g : KummerSequence F MW X Y) (Xv Yv : ι → Type*)
    [∀ v, AddCommGroup (Xv v)] [∀ v, Module F (Xv v)]
    [∀ v, AddCommGroup (Yv v)] [∀ v, Module F (Yv v)] where
  locX (v : ι) : X →ₗ[F] Xv v
  locY (v : ι) : Y →ₗ[F] Yv v
  forget (v : ι) : Xv v →ₗ[F] Yv v
  finiteLocal (v : ι) : Submodule F (Xv v)
  finite_eq_ker (v : ι) : finiteLocal v = (forget v).ker
  commutes (v : ι) (x : X) : forget v (locX v x) = locY v (g.quotient x)

namespace KummerDiagram

variable {g : KummerSequence F MW X Y} (D : KummerDiagram g Xv Yv)

/-- Impose the finite local condition at every place. -/
def selmer : Submodule F X := ⨅ v, (D.finiteLocal v).comap (D.locX v)

/-- Locally trivial classes inside the global Weil–Châtelet torsion term. -/
def shaTorsion : Submodule F Y := ⨅ v, (D.locY v).ker

/-- Local exactness and naturality identify the Selmer group with the inverse
image of the locally trivial subgroup under the global forgetful map. -/
theorem mem_selmer_iff (x : X) : x ∈ D.selmer ↔ g.quotient x ∈ D.shaTorsion := by
  simp only [selmer, shaTorsion, Submodule.mem_iInf, Submodule.mem_comap,
    D.finite_eq_ker, LinearMap.mem_ker, D.commutes]

/-- The global Kummer map with codomain restricted to Selmer classes. -/
def selmerKummer : MW →ₗ[F] D.selmer :=
  g.kummer.codRestrict D.selmer fun m => (D.mem_selmer_iff _).mpr (by
    rw [g.quotient_kummer]
    exact D.shaTorsion.zero_mem)

/-- The global forgetful map on classes satisfying the local conditions. -/
def selmerQuotient : D.selmer →ₗ[F] D.shaTorsion :=
  (g.quotient.domRestrict D.selmer).codRestrict D.shaTorsion fun s =>
    (D.mem_selmer_iff s.1).mp s.2

/-- The Selmer short exact sequence obtained from global exactness and the local squares. -/
def selmerSequence : KummerSequence F MW D.selmer D.shaTorsion where
  kummer := D.selmerKummer
  quotient := D.selmerQuotient
  kummer_injective := fun _ _ h => g.kummer_injective (congrArg Subtype.val h)
  range_eq_ker := by
    ext s
    rw [LinearMap.mem_range, LinearMap.mem_ker]
    constructor
    · rintro ⟨m, rfl⟩
      exact Subtype.ext (g.quotient_kummer m)
    · intro hs
      have hzero : g.quotient (s : X) = 0 := congrArg Subtype.val hs
      have hmem : (s : X) ∈ g.kummer.range := by
        rw [g.range_eq_ker]
        exact LinearMap.mem_ker.mpr hzero
      obtain ⟨m, hm⟩ := LinearMap.mem_range.mp hmem
      exact ⟨m, Subtype.ext hm⟩
  quotient_surjective := by
    intro t
    obtain ⟨x, hx⟩ := g.quotient_surjective t.1
    have hxSel : x ∈ D.selmer := (D.mem_selmer_iff x).mpr (hx ▸ t.2)
    exact ⟨⟨x, hxSel⟩, Subtype.ext hx⟩

end KummerDiagram

end RankTwoBSD
