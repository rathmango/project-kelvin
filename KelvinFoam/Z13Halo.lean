module

public import KelvinFoam.Z13Unique

@[expose] public section

/-!
# Pure-Alphabet `{Z12, Z13_iso_0, Z14(0,12,2)}` 3D Foam Halo & Discharging Theorems

Zero `sorry`, zero `native_decide`, constructive Lean 4 kernel axioms `[propext, Quot.sound]` only.
-/

namespace KelvinFoam

/-- The pure three-cell alphabet `{Z12(0,12,0), Z13_iso_0(1,10,2), Z14(0,12,2)}`. -/
inductive CellType where
  | Z12
  | Z13
  | Z14
  deriving DecidableEq, Repr

/-- Underlying verified planar dual triangulation for each cell type. -/
def CellType.dualRot : CellType → RotSys
  | .Z12 => Z12_dual
  | .Z13 => Z13_iso_0
  | .Z14 => Z14_dual

def CellType.quadCount : CellType → Nat
  | .Z12 => 0
  | .Z13 => 1
  | .Z14 => 0

def CellType.pentCount : CellType → Nat
  | .Z12 => 12
  | .Z13 => 10
  | .Z14 => 12

def CellType.hexCount : CellType → Nat
  | .Z12 => 0
  | .Z13 => 2
  | .Z14 => 2

/-- No cell in `{Z12, Z13_iso_0, Z14(0,12,2)}` has two adjacent hexagons. -/
theorem alphabet_no_adjacent_hexagons (t : CellType) :
    hasAdjacentHexagons t.dualRot = false := by
  cases t
  · exact z12_no_adj_hex
  · exact z13_no_adj_hex
  · exact z14_no_adj_hex

/-- Every cell type in the pure alphabet is a verified simple 3-connected planar triangulation. -/
theorem alphabet_valid_triangulations (t : CellType) :
    match t with
    | .Z12 => validSimpleTriangulation t.dualRot 12 0 12 0 = true
    | .Z13 => validSimpleTriangulation t.dualRot 13 1 10 2 = true
    | .Z14 => validSimpleTriangulation t.dualRot 14 0 12 2 = true := by
  cases t
  · exact z12_dual_valid
  · exact z13_iso_0_valid
  · exact z14_dual_valid

/-- Every cell with a hexagonal face in `{Z12, Z13, Z14}` is not `Z12`. -/
theorem has_hex_ne_z12 {t : CellType} (h : t.hexCount > 0) : t ≠ .Z12 := by
  cases t <;> simp [CellType.hexCount] at h ⊢

/-- Only `Z13` possesses a quadrilateral face in `{Z12, Z13, Z14}`. -/
theorem has_quad_eq_z13 {t : CellType} (h : t.quadCount > 0) : t = .Z13 := by
  cases t <;> simp [CellType.quadCount] at h ⊢

/-- Cyclic degree of the 4 side-faces bordering `Z13_iso_0`'s unique quad (indices `0..3`). -/
def z13QuadSideDeg (k : Fin 4) : Nat :=
  (quadRingDegrees Z13_iso_0 0).getD k.val 0

theorem z13QuadSideDeg_vals :
    z13QuadSideDeg 0 = 5 ∧ z13QuadSideDeg 1 = 6 ∧ z13QuadSideDeg 2 = 5 ∧ z13QuadSideDeg 3 = 6 := by
  decide

/-- Relative dihedral glue twist `rot : Fin 4` between two `Z13_iso_0` cells glued face-to-face
    across their unique quadrilateral face. Even `rot` is `0°`-aligned; odd `rot` is `90°`-twisted. -/
def dimerEdgePair (rot k : Fin 4) : Nat × Nat :=
  let kb : Fin 4 := ⟨(rot.val + 4 - k.val) % 4, Nat.mod_lt _ (by decide)⟩
  (z13QuadSideDeg k, z13QuadSideDeg kb)

/-- For every even twist (`0°`-aligned), some quad edge presents `(6, 6)`. -/
theorem aligned_dimer_forces_adj_hex (rot : Fin 4) (hEven : rot.val % 2 = 0) :
    ∃ k : Fin 4, dimerEdgePair rot k = (6, 6) := by
  have hall : ∀ r : Fin 4, r.val % 2 = 0 → ∃ k : Fin 4, dimerEdgePair r k = (6, 6) := by decide
  exact hall rot hEven

/-- For every odd twist (`90°`-twisted), every quad edge presents `(5, 6)` or `(6, 5)`. -/
theorem twisted_dimer_every_edge_has_hex (rot : Fin 4) (hOdd : rot.val % 2 = 1) (k : Fin 4) :
    dimerEdgePair rot k = (5, 6) ∨ dimerEdgePair rot k = (6, 5) := by
  have hall : ∀ r k : Fin 4, r.val % 2 = 1 →
      dimerEdgePair r k = (5, 6) ∨ dimerEdgePair r k = (6, 5) := by decide
  exact hall rot k hOdd

/-- Avoiding `(6, 6)` on all four quad edges forces `rot` to be odd (`90°`-twisted). -/
theorem dimer_no_adj_hex_implies_twisted (rot : Fin 4)
    (hNo66 : ∀ k : Fin 4, dimerEdgePair rot k ≠ (6, 6)) :
    rot.val % 2 = 1 := by
  by_cases h : rot.val % 2 = 0
  · obtain ⟨k, hk⟩ := aligned_dimer_forces_adj_hex rot h
    exact absurd hk (hNo66 k)
  · omega

/-- Abstract finite incidence record over `{Z12, Z13_iso_0, Z14(0,12,2)}` carrying assumed local
    quad-partner and equatorial/pentagonal compatibility fields. Note: `quadPartner_ne` forbids
    self-quad partners, whereas `eqNbr` and `pentNbr` do not forbid self-incidence and no
    Euclidean/periodic geometric realization or extraction map is encoded inside Lean. -/
structure PureCellSimpleFoam (N : Nat) where
  ctype : Fin N → CellType
  quadPartner : (c : Fin N) → ctype c = .Z13 → Fin N
  quadPartner_ne : ∀ c h, quadPartner c h ≠ c
  quadPartner_has_quad : ∀ c h, (ctype (quadPartner c h)).quadCount > 0
  quadPartner_invol : ∀ c h,
    let p := quadPartner c h
    let hp : ctype p = .Z13 := has_quad_eq_z13 (quadPartner_has_quad c h)
    quadPartner p hp = c
  dimerTwist : (c : Fin N) → ctype c = .Z13 → Fin 4
  eqNbr : (c : Fin N) → ctype c = .Z13 → Fin 4 → Fin N
  eqNbr_no_66 : ∀ c h k, dimerEdgePair (dimerTwist c h) k = (6, 6) →
    hasAdjacentHexagons (ctype (eqNbr c h k)).dualRot = true
  eqNbr_has_hex : ∀ c h k,
    (dimerEdgePair (dimerTwist c h) k = (5, 6) ∨ dimerEdgePair (dimerTwist c h) k = (6, 5)) →
    (ctype (eqNbr c h k)).hexCount > 0
  pentNbr : (c : Fin N) → ctype c = .Z13 → Fin 10 → Fin N
  pentNbr_eq0 : ∀ c h, pentNbr c h 0 = eqNbr c h 0
  pentNbr_eq1 : ∀ c h, pentNbr c h 1 = eqNbr c h 2

/-- Every `Z13` cell's unique quad glues to another distinct `Z13` cell. -/
theorem z13_quad_glues_to_z13 {N : Nat} (F : PureCellSimpleFoam N) (c : Fin N) (h : F.ctype c = .Z13) :
    F.ctype (F.quadPartner c h) = .Z13 ∧ F.quadPartner c h ≠ c :=
  ⟨has_quad_eq_z13 (F.quadPartner_has_quad c h), F.quadPartner_ne c h⟩

/-- Every `Z13` dimer is `90°`-twisted and all 4 equatorial neighbors are strictly not `Z12`. -/
theorem foam_z13_dimer_twisted_and_forbids_z12 {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) :
    (F.dimerTwist c h).val % 2 = 1 ∧ ∀ k : Fin 4, F.ctype (F.eqNbr c h k) ≠ .Z12 := by
  have hNo66 : ∀ k : Fin 4, dimerEdgePair (F.dimerTwist c h) k ≠ (6, 6) := by
    intro k hk
    have hAdj := F.eqNbr_no_66 c h k hk
    have hNotAdj := alphabet_no_adjacent_hexagons (F.ctype (F.eqNbr c h k))
    rw [hNotAdj] at hAdj
    exact Bool.false_ne_true hAdj
  have hOdd := dimer_no_adj_hex_implies_twisted (F.dimerTwist c h) hNo66
  refine ⟨hOdd, fun k => ?_⟩
  have h56 := twisted_dimer_every_edge_has_hex (F.dimerTwist c h) hOdd k
  exact has_hex_ne_z12 (F.eqNbr_has_hex c h k h56)

/-- Both quad-bordering pentagons of each `Z13` cell avoid `Z12`. -/
theorem z13_quad_bordering_pents_avoid_z12 {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) :
    z13QuadSideDeg 0 = 5 ∧ z13QuadSideDeg 2 = 5
      ∧ F.ctype (F.eqNbr c h 0) ≠ .Z12 ∧ F.ctype (F.eqNbr c h 2) ≠ .Z12 := by
  have hExcl := (foam_z13_dimer_twisted_and_forbids_z12 F c h).2
  exact ⟨z13QuadSideDeg_vals.1, z13QuadSideDeg_vals.2.2.1, hExcl 0, hExcl 2⟩

/-- Number of pentagonal faces of a given `Z13` cell `c` whose neighbor has type `Z12`. -/
def PureCellSimpleFoam.z13CellZ12Pents {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) : Nat :=
  (List.finRange 10).countP (fun p => F.ctype (F.pentNbr c h p) == .Z12)

private theorem countP_fin10_le_8 (P : Fin 10 → Bool) (h0 : P 0 = false) (h1 : P 1 = false) :
    (List.finRange 10).countP P ≤ 8 := by
  have hlist : List.finRange 10 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9] := by decide
  rw [hlist]
  simp only [List.countP_cons, List.countP_nil, h0, h1]
  cases P 2 <;> cases P 3 <;> cases P 4 <;> cases P 5 <;> cases P 6 <;>
    cases P 7 <;> cases P 8 <;> cases P 9 <;> decide

/-- Per-cell bridge theorem: every `Z13_iso_0` cell in any `PureCellSimpleFoam N` has at most 8
    of its 10 pentagons touching `Z12` cells. -/
theorem z13_cell_z12_pents_le_8 {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) :
    F.z13CellZ12Pents c h ≤ 8 := by
  unfold PureCellSimpleFoam.z13CellZ12Pents
  have hExcl := (foam_z13_dimer_twisted_and_forbids_z12 F c h).2
  have h0 : (F.ctype (F.pentNbr c h 0) == .Z12) = false := by
    rw [F.pentNbr_eq0 c h]
    exact beq_false_of_ne (hExcl 0)
  have h1 : (F.ctype (F.pentNbr c h 1) == .Z12) = false := by
    rw [F.pentNbr_eq1 c h]
    exact beq_false_of_ne (hExcl 2)
  exact countP_fin10_le_8 _ h0 h1

/-- Total number of `Z13` cells in `F`. -/
def PureCellSimpleFoam.countZ13 {N : Nat} (F : PureCellSimpleFoam N) : Nat :=
  (List.finRange N).countP (fun c => F.ctype c == .Z13)

/-- Total `(Z13, Z12)` pentagonal incidences summed over `Fin N`. -/
def PureCellSimpleFoam.totalZ13toZ12Pents {N : Nat} (F : PureCellSimpleFoam N) : Nat :=
  ((List.finRange N).map fun c =>
    if h : F.ctype c = .Z13 then F.z13CellZ12Pents c h else 0).sum

private theorem sum_map_le_8_countP {α : Type} (xs : List α) (pred : α → Bool) (f : α → Nat)
    (hBound : ∀ x, (if pred x = true then f x else 0) ≤ if pred x = true then 8 else 0) :
    (xs.map fun x => if pred x = true then f x else 0).sum ≤ 8 * xs.countP pred := by
  induction xs with
  | nil => simp
  | cons a as ih =>
    simp only [List.map_cons, List.sum_cons, List.countP_cons]
    have ha := hBound a
    cases hp : pred a <;> simp [hp] at ha ⊢ <;> omega

/-- Global derived bridge theorem: total `(Z13, Z12)` pentagonal incidences satisfy `≤ 8 * countZ13`. -/
theorem foam_z13_halo_pent_cap_derived {N : Nat} (F : PureCellSimpleFoam N) :
    F.totalZ13toZ12Pents ≤ 8 * F.countZ13 := by
  unfold PureCellSimpleFoam.totalZ13toZ12Pents PureCellSimpleFoam.countZ13
  have hEq :
      ((List.finRange N).map fun c => if h : F.ctype c = .Z13 then F.z13CellZ12Pents c h else 0)
      = ((List.finRange N).map fun c =>
          if (F.ctype c == .Z13) = true then
            (if h : F.ctype c = .Z13 then F.z13CellZ12Pents c h else 0)
          else 0) := by
    congr 1
    funext c
    by_cases h : F.ctype c = .Z13
    · simp [h]
    · simp [h]
  rw [hEq]
  apply sum_map_le_8_countP
  intro c
  by_cases h : F.ctype c = .Z13
  · simp [h, z13_cell_z12_pents_le_8 F c h]
  · simp [h]

/-- Exact undirected half-face accounting interface for a finite pure `{Z12, Z13_iso_0, Z14}` foam. -/
structure PureFoamFaceAccounting where
  n12 : Nat
  n13 : Nat
  n14 : Nat
  e13_13_hex : Nat
  e13_14_hex : Nat
  e14_14_hex : Nat
  hex_sum_13 : 2 * n13 = e13_14_hex + 2 * e13_13_hex
  hex_sum_14 : 2 * n14 = e13_14_hex + 2 * e14_14_hex
  e12_12_pent : Nat
  e12_13_pent : Nat
  e12_14_pent : Nat
  e13_13_pent : Nat
  e13_14_pent : Nat
  e14_14_pent : Nat
  pent_sum_12 : 12 * n12 = 2 * e12_12_pent + e12_13_pent + e12_14_pent
  pent_sum_13 : 10 * n13 = e12_13_pent + 2 * e13_13_pent + e13_14_pent
  pent_sum_14 : 12 * n14 = e12_14_pent + e13_14_pent + 2 * e14_14_pent
  z13_halo_pent_cap : e12_13_pent ≤ 8 * n13

/-- Exact double-counting-free hexagon conservation: `n14 + e13_13_hex = n13 + e14_14_hex`. -/
theorem exact_hexagon_balance (A : PureFoamFaceAccounting) :
    A.n14 + A.e13_13_hex = A.n13 + A.e14_14_hex := by
  have h1 := A.hex_sum_13
  have h2 := A.hex_sum_14
  omega

/-- Strict-ring inequality: `e13_13_hex = 0` implies `n13 ≤ n14`. -/
theorem strict_ring_n14_ge_n13 (A : PureFoamFaceAccounting) (hStrict : A.e13_13_hex = 0) :
    A.n13 ≤ A.n14 := by
  have hBal := exact_hexagon_balance A
  omega

/-- Unconditional global `Z12` pentagon discharging bound on `PureFoamFaceAccounting`. -/
theorem global_z12_pentagon_discharging_unconditional (A : PureFoamFaceAccounting) :
    12 * A.n12 ≤ 2 * A.e12_12_pent + 8 * A.n13 + 12 * A.n14 := by
  have h12 := A.pent_sum_12
  have h14 := A.pent_sum_14
  have hCap := A.z13_halo_pent_cap
  omega

/-- Sharpened strict-ring global `Z12` pentagon discharging bound. -/
theorem global_z12_pentagon_discharging_strict_ring (A : PureFoamFaceAccounting)
    (hStrictPent : 2 * A.n13 ≤ A.e13_14_pent) :
    12 * A.n12 ≤ 2 * A.e12_12_pent + 6 * A.n13 + 12 * A.n14 := by
  have h12 := A.pent_sum_12
  have h14 := A.pent_sum_14
  have hCap := A.z13_halo_pent_cap
  omega

/-- Exact mean-face-count lower bound on strict-ring zero-`Z12` cores (`⟨F⟩ ≥ 13.5`). -/
theorem strict_ring_zero_z12_mean_faces (A : PureFoamFaceAccounting)
    (hStrict : A.e13_13_hex = 0) :
    27 * (A.n13 + A.n14) ≤ 2 * (13 * A.n13 + 14 * A.n14) := by
  have hle := strict_ring_n14_ge_n13 A hStrict
  omega

end KelvinFoam
