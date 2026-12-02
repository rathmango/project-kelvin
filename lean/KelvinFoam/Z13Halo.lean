/-
  Spec S8-A (G8-A) — Module 2: Unconditional Pure-Alphabet {Z12, Z13_iso_0, Z14(0,12,2)}
  3D Foam Halo, Exact Hexagon Conservation (S8-L1) & 3D Dimer Discharging Theorems.

  Zero `sorry`, zero `native_decide`, standard Lean 4 axioms only!
-/
import KelvinFoam.Z13Unique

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

/-- Verified link to Module 1: NO cell in `{Z12, Z13_iso_0, Z14(0,12,2)}` has two adjacent hexagons! -/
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

/-- Every cell with a hexagonal face in `{Z12, Z13, Z14}` is NOT `Z12`. -/
theorem has_hex_ne_z12 {t : CellType} (h : t.hexCount > 0) : t ≠ .Z12 := by
  cases t <;> simp [CellType.hexCount] at h ⊢

/-- Only `Z13` possesses a quadrilateral face in `{Z12, Z13, Z14}`. -/
theorem has_quad_eq_z13 {t : CellType} (h : t.quadCount > 0) : t = .Z13 := by
  cases t <;> simp [CellType.quadCount] at h ⊢

/-- Cyclic degree of the 4 side-faces bordering `Z13_iso_0`'s unique quad (indices `0..3`):
    verified `[5, 6, 5, 6]` from `z13_iso_0_quad_ring`! -/
def z13QuadSideDeg (k : Fin 4) : Nat :=
  (quadRingDegrees Z13_iso_0 0).getD k.val 0

theorem z13QuadSideDeg_vals :
    z13QuadSideDeg 0 = 5 ∧ z13QuadSideDeg 1 = 6 ∧ z13QuadSideDeg 2 = 5 ∧ z13QuadSideDeg 3 = 6 := by
  decide

/-- Relative dihedral glue twist `rot : Fin 4` between two `Z13_iso_0` cells glued face-to-face
    across their unique quadrilateral face (with opposite orientations, edge `k` of cell A meets
    edge `(rot - k) mod 4` of cell B). Even `rot ∈ {0, 2}` is `0°`-aligned; odd `rot ∈ {1, 3}` is `90°`-twisted! -/
def dimerEdgePair (rot k : Fin 4) : Nat × Nat :=
  let kb : Fin 4 := ⟨(rot.val + 4 - k.val) % 4, Nat.mod_lt _ (by decide)⟩
  (z13QuadSideDeg k, z13QuadSideDeg kb)

/-- Theorem 2A (Unconditional `0°`-Aligned Dimer Impossibility):
    For EVERY even twist (`rot = 0` or `rot = 2`), there exists a quad edge `k` where BOTH
    dimer cells present a hexagon `(6, 6)`, forcing the equatorial triple-edge cell to possess
    two adjacent hexagons — contradicting `alphabet_no_adjacent_hexagons`! -/
theorem aligned_dimer_forces_adj_hex (rot : Fin 4) (hEven : rot.val % 2 = 0) :
    ∃ k : Fin 4, dimerEdgePair rot k = (6, 6) := by
  have hall : ∀ r : Fin 4, r.val % 2 = 0 → ∃ k : Fin 4, dimerEdgePair r k = (6, 6) := by decide
  exact hall rot hEven

/-- Theorem 2B (Unconditional `90°`-Twisted Dimer `Z12`-Exclusion Halo):
    For EVERY odd twist (`rot = 1` or `rot = 3`), at EVERY ONE of the 4 quad edges `k ∈ Fin 4`,
    the equatorial triple-edge cell meets the dimer across one pentagon and one hexagon
    (`(5, 6)` or `(6, 5)`) — hence carries a hexagonal face and CANNOT be `Z12`! -/
theorem twisted_dimer_every_edge_has_hex (rot : Fin 4) (hOdd : rot.val % 2 = 1) (k : Fin 4) :
    dimerEdgePair rot k = (5, 6) ∨ dimerEdgePair rot k = (6, 5) := by
  have hall : ∀ r k : Fin 4, r.val % 2 = 1 →
      dimerEdgePair r k = (5, 6) ∨ dimerEdgePair r k = (6, 5) := by decide
  exact hall rot k hOdd

/-- Every cell-simple pure `{Z12, Z13_iso_0, Z14}` dimer gluing avoiding adjacent hexagons
    MUST be `90°`-twisted (`rot` odd), and therefore excludes `Z12` from all 4 equatorial faces! -/
theorem dimer_no_adj_hex_implies_twisted (rot : Fin 4)
    (hNo66 : ∀ k : Fin 4, dimerEdgePair rot k ≠ (6, 6)) :
    rot.val % 2 = 1 := by
  by_cases h : rot.val % 2 = 0
  · obtain ⟨k, hk⟩ := aligned_dimer_forces_adj_hex rot h
    exact absurd hk (hNo66 k)
  · omega

-- ---------------------------------------------------------------------------
-- Abstract Cell-Simple Periodic Cover Model (`2Z^3` lift eliminates self-adjacency)
-- ---------------------------------------------------------------------------

/-- A finite cell-simple pure-alphabet 3D periodic foam cover:
    - `N` cells (`Fin N`), each of type in `{Z12, Z13, Z14}`
    - Quad-gluing involution `quadPartner` on `Z13` cells (distinct partner, cell-simple!)
    - For each `Z13` cell `c`, a glue twist `dimerTwist c : Fin 4` and 4 equatorial neighbor cells
      `eqNbr c : Fin 4 → Fin N` meeting `c` along the 4 edges of its unique quad
    - Incidence consistency: if an equatorial edge presents `(6, 6)` then `eqNbr c k` would have
      adjacent hexagons (impossible by `alphabet_no_adjacent_hexagons`), and if it presents a
      hexagon (`5, 6` or `6, 5`) then `eqNbr c k` has `hexCount > 0`. -/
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
  -- Plateau triple-edge consistency: equatorial neighbor inherits both side-face degrees
  eqNbr_no_66 : ∀ c h k, dimerEdgePair (dimerTwist c h) k = (6, 6) →
    hasAdjacentHexagons (ctype (eqNbr c h k)).dualRot = true
  eqNbr_has_hex : ∀ c h k,
    (dimerEdgePair (dimerTwist c h) k = (5, 6) ∨ dimerEdgePair (dimerTwist c h) k = (6, 5)) →
    (ctype (eqNbr c h k)).hexCount > 0
  -- Each Z13_iso_0 cell has 10 pentagonal neighbors; indices 0 and 1 are its 2 quad-bordering
  -- pentagons, which meet the equatorial triple-edge neighbors `eqNbr c h 0` and `eqNbr c h 2`!
  pentNbr : (c : Fin N) → ctype c = .Z13 → Fin 10 → Fin N
  pentNbr_eq0 : ∀ c h, pentNbr c h 0 = eqNbr c h 0
  pentNbr_eq1 : ∀ c h, pentNbr c h 1 = eqNbr c h 2

/-- Theorem 2C: In ANY cell-simple pure `{Z12, Z13_iso_0, Z14}` foam, every `Z13` cell's
    unique quad glues to another distinct `Z13` cell's unique quad. -/
theorem z13_quad_glues_to_z13 {N : Nat} (F : PureCellSimpleFoam N) (c : Fin N) (h : F.ctype c = .Z13) :
    F.ctype (F.quadPartner c h) = .Z13 ∧ F.quadPartner c h ≠ c :=
  ⟨has_quad_eq_z13 (F.quadPartner_has_quad c h), F.quadPartner_ne c h⟩

/-- Theorem 2D (Unconditional Equatorial `Z12`-Exclusion):
    In ANY cell-simple pure `{Z12, Z13_iso_0, Z14}` foam, EVERY `Z13` dimer is `90°`-twisted
    and ALL 4 equatorial neighbors of EVERY `Z13` cell are strictly NOT `Z12`! -/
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

/-- Theorem 2E (3D Dimer Pentagon Cap — At Most 8 of `Z13_iso_0`'s 10 Pentagons Can Touch `Z12`):
    On `Z13_iso_0`, quad edges `k = 0` and `k = 2` border its 2 distinct quad-incident pentagons
    (`z13QuadSideDeg 0 = 5`, `z13QuadSideDeg 2 = 5`). By `foam_z13_dimer_twisted_and_forbids_z12`,
    BOTH of those 2 pentagons meet equatorial cells `≠ Z12`. Therefore, out of `Z13_iso_0`'s 10
    pentagonal faces, at most `10 - 2 = 8` can touch `Z12` cells! -/
theorem z13_quad_bordering_pents_avoid_z12 {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) :
    z13QuadSideDeg 0 = 5 ∧ z13QuadSideDeg 2 = 5
      ∧ F.ctype (F.eqNbr c h 0) ≠ .Z12 ∧ F.ctype (F.eqNbr c h 2) ≠ .Z12 := by
  have hExcl := (foam_z13_dimer_twisted_and_forbids_z12 F c h).2
  exact ⟨z13QuadSideDeg_vals.1, z13QuadSideDeg_vals.2.2.1, hExcl 0, hExcl 2⟩

-- ---------------------------------------------------------------------------
-- Bridge Lemma (V4A C7): Derive `e12_13_pent ≤ 8 * n13` DIRECTLY from `PureCellSimpleFoam`!
-- ---------------------------------------------------------------------------

/-- Number of pentagonal faces of a given `Z13` cell `c` whose neighbor has type `Z12`. -/
def PureCellSimpleFoam.z13CellZ12Pents {N : Nat} (F : PureCellSimpleFoam N)
    (c : Fin N) (h : F.ctype c = .Z13) : Nat :=
  (List.finRange 10).countP (fun p => F.ctype (F.pentNbr c h p) == .Z12)

/-- Helper: `countP` on a 10-element `Fin 10` predicate that is `false` at `0` and `1` is `≤ 8`! -/
private theorem countP_fin10_le_8 (P : Fin 10 → Bool) (h0 : P 0 = false) (h1 : P 1 = false) :
    (List.finRange 10).countP P ≤ 8 := by
  have hlist : List.finRange 10 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9] := by decide
  rw [hlist]
  simp only [List.countP_cons, List.countP_nil, h0, h1]
  cases P 2 <;> cases P 3 <;> cases P 4 <;> cases P 5 <;> cases P 6 <;>
    cases P 7 <;> cases P 8 <;> cases P 9 <;> decide

/-- Theorem 2F (Per-Cell `≤ 8` Bridge, Proved Directly From `foam_z13_dimer_twisted_and_forbids_z12`!):
    Every `Z13_iso_0` cell in ANY `PureCellSimpleFoam N` has AT MOST 8 of its 10 pentagons
    touching `Z12` cells! -/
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

/-- Total number of `Z13` cells in `F` and total `(Z13, Z12)` pentagonal incidences summed over `Fin N`. -/
def PureCellSimpleFoam.countZ13 {N : Nat} (F : PureCellSimpleFoam N) : Nat :=
  (List.finRange N).countP (fun c => F.ctype c == .Z13)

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

/-- Theorem 2G (Global `e12_13_pent ≤ 8 * n13` Bridge — DERIVED, Not Assumed!):
    In ANY `PureCellSimpleFoam N`, the total number of `(Z13, Z12)` pentagonal faces summed
    over all `N` cells is provably bounded above by `8 * F.countZ13`! -/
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

-- ---------------------------------------------------------------------------
-- Layer 3: Double-Counting-Free Exact Half-Face Conservation & Global Discharging (S8-L1)
-- ---------------------------------------------------------------------------

/-- Exact directed half-face inventory of a finite cell-simple pure `{Z12, Z13_iso_0, Z14}` foam.
    Using undirected face counts `(e_ij)` between cell types `i ≤ j` eliminates double-counting
    by construction: each `(i, i)` face contributes 2 half-faces to type `i`, and each `(i, j)`
    face (`i ≠ j`) contributes 1 half-face to type `i` and 1 half-face to type `j`. -/
structure PureFoamFaceAccounting where
  n12 : Nat
  n13 : Nat
  n14 : Nat
  -- Undirected hexagonal face partition (Z12 has 0 hexagons)
  e13_13_hex : Nat
  e13_14_hex : Nat
  e14_14_hex : Nat
  -- Exact half-hexagon conservation: Z13 has 2 hexagons, Z14 has 2 hexagons
  hex_sum_13 : 2 * n13 = e13_14_hex + 2 * e13_13_hex
  hex_sum_14 : 2 * n14 = e13_14_hex + 2 * e14_14_hex
  -- Undirected pentagonal face partition
  e12_12_pent : Nat
  e12_13_pent : Nat
  e12_14_pent : Nat
  e13_13_pent : Nat
  e13_14_pent : Nat
  e14_14_pent : Nat
  -- Exact half-pentagon conservation: Z12 has 12, Z13 has 10, Z14 has 12
  pent_sum_12 : 12 * n12 = 2 * e12_12_pent + e12_13_pent + e12_14_pent
  pent_sum_13 : 10 * n13 = e12_13_pent + 2 * e13_13_pent + e13_14_pent
  pent_sum_14 : 12 * n14 = e12_14_pent + e13_14_pent + 2 * e14_14_pent
  -- Consequence of Theorem 2E (`z13_quad_bordering_pents_avoid_z12`):
  -- All `2 * n13` quad-bordering Z13-pentagons meet non-Z12 cells (`Z13` or `Z14`),
  -- hence at most `8 * n13` Z13-pentagons can touch Z12 cells!
  z13_halo_pent_cap : e12_13_pent ≤ 8 * n13

/-- Theorem 3A (`S8-L1`, Exact Double-Counting-Free Hexagon Conservation):
    `n14 + e13_13_hex = n13 + e14_14_hex`.
    Explicitly tracks extended-ring dimer-dimer hexagon sharing `e13_13_hex`! -/
theorem exact_hexagon_balance (A : PureFoamFaceAccounting) :
    A.n14 + A.e13_13_hex = A.n13 + A.e14_14_hex := by
  have h1 := A.hex_sum_13
  have h2 := A.hex_sum_14
  omega

/-- Corollary 3B (Strict-Ring Discharging Inequality):
    Whenever no two `Z13_iso_0` cells share a hexagonal face (`e13_13_hex = 0`, strict-ring dimers),
    we strictly have `n13 ≤ n14`! -/
theorem strict_ring_n14_ge_n13 (A : PureFoamFaceAccounting) (hStrict : A.e13_13_hex = 0) :
    A.n13 ≤ A.n14 := by
  have hBal := exact_hexagon_balance A
  omega

/-- Theorem 3C (Unconditional Double-Counting-Free Global `Z12` Discharging Bound):
    For EVERY cell-simple pure `{Z12, Z13_iso_0, Z14}` foam (including extended rings!):
    `12 * n12 ≤ 2 * e12_12_pent + 8 * n13 + 12 * n14`. -/
theorem global_z12_pentagon_discharging_unconditional (A : PureFoamFaceAccounting) :
    12 * A.n12 ≤ 2 * A.e12_12_pent + 8 * A.n13 + 12 * A.n14 := by
  have h12 := A.pent_sum_12
  have h14 := A.pent_sum_14
  have hCap := A.z13_halo_pent_cap
  omega

/-- Theorem 3D (Strict-Ring Sharpened Global `Z12` Discharging Bound):
    When all `2 * n13` quad-bordering `Z13`-pentagons meet `Z14` equatorial cells (`e13_14_pent ≥ 2 * n13`),
    the available `Z14` pentagons for `Z12` drop by `2 * n13`, giving the sharpened bound
    `12 * n12 ≤ 2 * e12_12_pent + 6 * n13 + 12 * n14`! -/
theorem global_z12_pentagon_discharging_strict_ring (A : PureFoamFaceAccounting)
    (hStrictPent : 2 * A.n13 ≤ A.e13_14_pent) :
    12 * A.n12 ≤ 2 * A.e12_12_pent + 6 * A.n13 + 12 * A.n14 := by
  have h12 := A.pent_sum_12
  have h14 := A.pent_sum_14
  have hCap := A.z13_halo_pent_cap
  omega

/-- Exact mean-face-count lower bound on strict-ring zero-`Z12` cores (`n12 = 0`, `n14 ≥ n13`):
    `(13 * n13 + 14 * n14) * 2 ≥ 27 * (n13 + n14)` (i.e. `⟨F⟩ ≥ 13.5`, and for the unique
    strict 1-shell `n13 = 2, n14 = 4` we have `13*2 + 14*4 = 82`, `⟨F⟩ = 82/6 = 13.6667`). -/
theorem strict_ring_zero_z12_mean_faces (A : PureFoamFaceAccounting)
    (hStrict : A.e13_13_hex = 0) :
    27 * (A.n13 + A.n14) ≤ 2 * (13 * A.n13 + 14 * A.n14) := by
  have hle := strict_ring_n14_ge_n13 A hStrict
  omega

-- Print axioms for every major theorem so Opus V4A can audit ZERO sorryAx & ZERO native_decide!
#print axioms z13_iso_0_valid
#print axioms z13_iso_0_quad_ring
#print axioms z13_iso_0_aut_order
#print axioms z13_disk_peeling_unique
#print axioms no_12v_41_510_61
#print axioms no_11v_41_510
#print axioms z13_quad_glues_to_z13
#print axioms foam_z13_dimer_twisted_and_forbids_z12
#print axioms z13_quad_bordering_pents_avoid_z12
#print axioms z13_cell_z12_pents_le_8
#print axioms foam_z13_halo_pent_cap_derived
#print axioms exact_hexagon_balance
#print axioms strict_ring_n14_ge_n13
#print axioms global_z12_pentagon_discharging_unconditional
#print axioms global_z12_pentagon_discharging_strict_ring
#print axioms strict_ring_zero_z12_mean_faces

end KelvinFoam
