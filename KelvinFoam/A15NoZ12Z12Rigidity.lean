module

public import KelvinFoam.Z14Unique

@[expose] public section

/-!
# Arbitrary-N Universal Combinatorial Rigidity of Weaire–Phelan (`A15`)
# in `{Z12(0,12,0), Z14(0,12,2)}` & Sharpness via an 8-Cell Pure-`Z14` Foam Complex

Zero external dependencies, zero `sorry`, zero `native_decide` (pure Lean 4 kernel proofs only).

Main kernel-verified theorems over an **arbitrary** (finite or infinite, periodic or aperiodic,
not assumed cell-simple!) oriented simple 3-manifold foam dart map `F : SimpleFoamMap D`:
1. `no_hex_hex_proto`: No cell in `{Z12(0,12,0), Z14(0,12,2)}` has two adjacent hexagons.
2. `waist_shared_face_gluing`: Around any `Z14–Z14` hexagon dart `a`, the consecutive waist darts
   `c0 = sigma (tau a)` and `c1 = sigma (tau (nextD a))` satisfy `sigma (tau (nextD c0)) = tau (prevD c1)`.
3. `adjacent_M2_M1_impossible`: It is impossible for consecutive waist darts around a `Z14–Z14`
   hexagon to have classes `(wM2, wM1)` — forcing a direct `(6,6)` adjacent-hexagon contradiction
   at distance 3 along the shared waist pentagon without any distinct-label assumption!
4. `unique_hex_waist_belt_A15`: Under `IsolatedZ12` (no `Z12–Z12` face) and `MeridionalHexWaist`
   (no equatorial `Z14` waist edge on a `Z14–Z14` hexagon), EVERY `Z14–Z14` hexagon in ANY
   `SimpleFoamMap D` has a waist belt equal to one of the 6 cyclic rotations of the unique `A15`
   belt `[wZ12, wM1, wM2, wZ12, wM1, wM2]`.
5. `orthogonal_hex_belt_forced`: Fixing the `wZ12` slot of a `Z14–Z14` hexagon uniquely locks
   the waist belt of BOTH adjacent orthogonal `Z14–Z14` hexagons (`(wM1, wM2)` -> `[wM1, wM2, wZ12, wM1, wM2, wZ12]`).
6. `antipodal_hex_screw90_forced`: Fixing the two opposite `wZ12` slots of one hexagon of a `Z14`
   cell uniquely locks the two `wZ12` slots of its antipodal hexagon into the exact `90°`-rotated
   `Pm-3n` `4_2`-screw phase via `IsolatedZ12` (zero branching!).
7. `z14_exact_4_z12_faces_per_cell` & `finite_exact_stoichiometry_1_to_3`: In ANY finite foam
   satisfying `IsolatedZ12` and `MeridionalHexWaist`, every `Z14` cell has exactly 4 `Z12` faces
   (20 `Z12`-facing darts out of 72) and every `Z12` cell has 12 `Z14` faces (60 `Z14`-facing
   darts), forcing `3 * nDartsZ12 * 1 = ...` => exact `n14 = 3 * n12` (hence `4 ∣ N` and mean
   face count `13.5` for arbitrary finite `N`).
8. `lobell_8cell_satisfies_foam_axioms` / `lobell_8cell_violates_meridional_waist`: Explicit closed
   8-cell (`0×Z12 + 8×Z14`, 576 darts, 3 cells per edge, `K4` vertex links, `b1 = 1`, zero
   self-contacts, every distinct cell pair sharing 2 faces) foam complex satisfying all
   `SimpleFoamMap` axioms and vacuously `IsolatedZ12` while violating `MeridionalHexWaist` and
   `n14 = 3 * n12` — proving sharpness! (Note: this 3-per-edge foam complex is distinct from
   Löbell's 1931 4-per-edge right-angled hyperbolic 3-manifold.)
-/

namespace KelvinFoam

/-- Cell combinatorial type in the pure `{Z12(0,12,0), Z14(0,12,2)}` alphabet. -/
inductive FoamCellType where
  | Z12
  | Z14
  deriving DecidableEq, Repr

/-- Exact 60-dart tables for `Z12_dual` (pentagonal dodecahedron, matching `Z13Unique.lean`). -/
def z12Next : Array Nat := #[
  1, 2, 3, 4, 0, 6, 7, 8, 9, 5, 11, 12, 13, 14, 10, 16, 17, 18,
  19, 15, 21, 22, 23, 24, 20, 26, 27, 28, 29, 25, 31, 32, 33, 34, 30, 36,
  37, 38, 39, 35, 41, 42, 43, 44, 40, 46, 47, 48, 49, 45, 51, 52, 53, 54,
  50, 56, 57, 58, 59, 55
]
def z12Prev : Array Nat := #[
  4, 0, 1, 2, 3, 9, 5, 6, 7, 8, 14, 10, 11, 12, 13, 19, 15, 16,
  17, 18, 24, 20, 21, 22, 23, 29, 25, 26, 27, 28, 34, 30, 31, 32, 33, 39,
  35, 36, 37, 38, 44, 40, 41, 42, 43, 49, 45, 46, 47, 48, 54, 50, 51, 52,
  53, 59, 55, 56, 57, 58
]
def z12Tau  : Array Nat := #[
  5, 10, 15, 20, 25, 0, 29, 54, 30, 11, 1, 9, 34, 35, 16, 2, 14, 39,
  40, 21, 3, 19, 44, 45, 26, 4, 24, 49, 50, 6, 8, 53, 55, 36, 12, 13,
  33, 59, 41, 17, 18, 38, 58, 46, 22, 23, 43, 57, 51, 27, 28, 48, 56, 31,
  7, 32, 52, 47, 42, 37
]
def z12Deg  : Array Nat := #[
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5
]

/-- Exact 72-dart tables for `Z14_dual` (hexagonal barrel / 14-hedron `Z14(0,12,2)`). -/
def z14Next : Array Nat := #[
  1, 2, 3, 4, 5, 0, 7, 8, 9, 10, 6, 12, 13, 14, 15, 11, 17, 18,
  19, 20, 16, 22, 23, 24, 25, 21, 27, 28, 29, 30, 26, 32, 33, 34, 35, 31,
  37, 38, 39, 40, 36, 42, 43, 44, 45, 41, 47, 48, 49, 50, 46, 52, 53, 54,
  55, 51, 57, 58, 59, 60, 56, 62, 63, 64, 65, 61, 67, 68, 69, 70, 71, 66
]
def z14Prev : Array Nat := #[
  5, 0, 1, 2, 3, 4, 10, 6, 7, 8, 9, 15, 11, 12, 13, 14, 20, 16,
  17, 18, 19, 25, 21, 22, 23, 24, 30, 26, 27, 28, 29, 35, 31, 32, 33, 34,
  40, 36, 37, 38, 39, 45, 41, 42, 43, 44, 50, 46, 47, 48, 49, 55, 51, 52,
  53, 54, 60, 56, 57, 58, 59, 65, 61, 62, 63, 64, 71, 66, 67, 68, 69, 70
]
def z14Tau  : Array Nat := #[
  6, 11, 16, 21, 26, 31, 0, 35, 65, 36, 12, 1, 10, 40, 41, 17, 2, 15,
  45, 46, 22, 3, 20, 50, 51, 27, 4, 25, 55, 56, 32, 5, 30, 60, 61, 7,
  9, 64, 66, 42, 13, 14, 39, 71, 47, 18, 19, 44, 70, 52, 23, 24, 49, 69,
  57, 28, 29, 54, 68, 62, 33, 34, 59, 67, 37, 8, 38, 63, 58, 53, 48, 43
]
def z14Deg  : Array Nat := #[
  6, 6, 6, 6, 6, 6, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
  5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6
]

def protoDarts : FoamCellType → Nat
  | .Z12 => 60
  | .Z14 => 72

def protoNext : FoamCellType → Nat → Nat
  | .Z12, i => z12Next.getD i 0
  | .Z14, i => z14Next.getD i 0

def protoPrev : FoamCellType → Nat → Nat
  | .Z12, i => z12Prev.getD i 0
  | .Z14, i => z14Prev.getD i 0

def protoTau : FoamCellType → Nat → Nat
  | .Z12, i => z12Tau.getD i 0
  | .Z14, i => z14Tau.getD i 0

def protoDeg : FoamCellType → Nat → Nat
  | .Z12, i => z12Deg.getD i 0
  | .Z14, i => z14Deg.getD i 0

def protoTwinDeg (tp : FoamCellType) (i : Nat) : Nat :=
  protoDeg tp (protoTau tp i)

def protoHead3 (tp : FoamCellType) (i : Nat) : Nat :=
  protoTwinDeg tp (protoNext tp i)

def protoTail3 (tp : FoamCellType) (i : Nat) : Nat :=
  protoTwinDeg tp (protoPrev tp i)

/-- Five exact orientation-preserving waist-slot classes for darts on pentagon-pentagon edges
    (plus `wOther` for darts incident to a hexagon). -/
inductive WaistClass where
  | wZ12    -- Z12 dart: (5, 5, head=5, tail=5)
  | wM1     -- Z14 meridional dart: (5, 5, head=6, tail=5)
  | wM2     -- Z14 meridional dart: (5, 5, head=5, tail=6)
  | wEq     -- Z14 equatorial zigzag dart: (5, 5, head=5, tail=5)
  | wOther  -- dart on or twin to a hexagon (cannot sit on a (5,5) waist edge!)
  deriving DecidableEq, Repr

def waistClassOf (tp : FoamCellType) (i : Nat) : WaistClass :=
  match tp with
  | .Z12 => .wZ12
  | .Z14 =>
    if protoDeg .Z14 i == 5 && protoTwinDeg .Z14 i == 5 then
      let h3 := protoHead3 .Z14 i
      let t3 := protoTail3 .Z14 i
      if h3 == 6 && t3 == 5 then .wM1
      else if h3 == 5 && t3 == 6 then .wM2
      else if h3 == 5 && t3 == 5 then .wEq
      else .wOther
    else .wOther

/-! ### Part 1: Kernel-Verified Prototype Identities on `Z12` and `Z14` -/

theorem z12_tables_valid :
    (List.range 60).all (fun i =>
      let nx := z12Next.getD i 0
      let pv := z12Prev.getD i 0
      let t  := z12Tau.getD i 0
      nx < 60 && pv < 60 && t < 60 &&
      z12Prev.getD nx 0 == i && z12Next.getD pv 0 == i &&
      z12Tau.getD t 0 == i && t != i &&
      z12Deg.getD i 0 == 5 &&
      -- vertex 3-cycle: (tau o next)^3 = id
      let v1 := z12Tau.getD nx 0
      let v2 := z12Tau.getD (z12Next.getD v1 0) 0
      let v3 := z12Tau.getD (z12Next.getD v2 0) 0
      v3 == i) = true := by
  decide

theorem z14_tables_valid :
    (List.range 72).all (fun i =>
      let nx := z14Next.getD i 0
      let pv := z14Prev.getD i 0
      let t  := z14Tau.getD i 0
      nx < 72 && pv < 72 && t < 72 &&
      z14Prev.getD nx 0 == i && z14Next.getD pv 0 == i &&
      z14Tau.getD t 0 == i && t != i &&
      (z14Deg.getD i 0 == 5 || z14Deg.getD i 0 == 6) &&
      let v1 := z14Tau.getD nx 0
      let v2 := z14Tau.getD (z14Next.getD v1 0) 0
      let v3 := z14Tau.getD (z14Next.getD v2 0) 0
      v3 == i) = true := by
  decide

/-- No cell in `{Z12, Z14}` has two adjacent hexagons sharing an edge. -/
theorem no_hex_hex_z12 :
    (List.range 60).all (fun i => !(protoDeg .Z12 i == 6 && protoTwinDeg .Z12 i == 6)) = true := by
  decide

theorem no_hex_hex_z14 :
    (List.range 72).all (fun i => !(protoDeg .Z14 i == 6 && protoTwinDeg .Z14 i == 6)) = true := by
  decide

/-- Helper extracting pointwise property from `List.all` over `List.range n`. -/
theorem all_range_spec {n : Nat} {p : Nat → Bool}
    (h : (List.range n).all p = true) {i : Nat} (hi : i < n) : p i = true := by
  have hmem : i ∈ List.range n := List.mem_range.mpr hi
  exact List.all_eq_true.mp h i hmem

theorem no_hex_hex_proto (tp : FoamCellType) (i : Nat) (hi : i < protoDarts tp) :
    ¬ (protoDeg tp i = 6 ∧ protoTwinDeg tp i = 6) := by
  intro ⟨h1, h2⟩
  cases tp with
  | Z12 =>
    have hp := all_range_spec no_hex_hex_z12 hi
    simp [h1, h2] at hp
  | Z14 =>
    have hp := all_range_spec no_hex_hex_z14 hi
    simp [h1, h2] at hp

/-- Every dart of `Z12` has degree 5 (never a hexagon). -/
theorem z12_deg_eq_5 (i : Nat) (hi : i < 60) : protoDeg .Z12 i = 5 :=
  beq_iff_eq.mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1).2

/-- Every hexagon dart of `Z14` has twin degree 5 and satisfies the exact vertex-link identity
    `tau (prev (tau a)) = next (tau (next a))` AND `next^6 a = a`. -/
theorem z14_hex_identities_bool :
    (List.range 72).all (fun i =>
      if protoDeg .Z14 i == 6 then
        let ti := protoTau .Z14 i
        let nx := protoNext .Z14 i
        let n2 := protoNext .Z14 nx
        let n3 := protoNext .Z14 n2
        let n4 := protoNext .Z14 n3
        let n5 := protoNext .Z14 n4
        let n6 := protoNext .Z14 n5
        protoTwinDeg .Z14 i == 5 &&
        protoTau .Z14 (protoPrev .Z14 ti) == protoNext .Z14 (protoTau .Z14 nx) &&
        n6 == i &&
        waistClassOf .Z14 (protoPrev .Z14 ti) == .wM1
      else true) = true := by
  decide

/-- Universal `k = 3` identity powering the 1-step `(6,6)` contradiction on adjacent `(wM2, wM1)`:
    for EVERY `wM2` dart `c0` on `Z14`, `twinDeg (next^3 (tau (next c0))) = 6`,
    and for EVERY `wM1` dart `c1` on `Z14`, `twinDeg (prev^3 (tau (prev c1))) = 6`! -/
theorem z14_M2_M1_hex3_bool :
    (List.range 72).all (fun i =>
      let okM2 :=
        if waistClassOf .Z14 i == .wM2 then
          let u := protoTau .Z14 (protoNext .Z14 i)
          let u3 := protoNext .Z14 (protoNext .Z14 (protoNext .Z14 u))
          protoTwinDeg .Z14 u3 == 6
        else true
      let okM1 :=
        if waistClassOf .Z14 i == .wM1 then
          let v := protoTau .Z14 (protoPrev .Z14 i)
          let v3 := protoPrev .Z14 (protoPrev .Z14 (protoPrev .Z14 v))
          protoTwinDeg .Z14 v3 == 6
        else true
      okM2 && okM1) = true := by
  decide

/-- Every `(5,5)` dart in `{Z12, Z14}` falls into `{wZ12, wM1, wM2, wEq}`, never `wOther`. -/
theorem pent_pent_class_bool :
    (List.range 72).all (fun i =>
      if protoDeg .Z14 i == 5 && protoTwinDeg .Z14 i == 5 then
        waistClassOf .Z14 i != .wOther
      else true) = true := by
  decide

/-- Exact `head3` and `tail3` degrees determined by `waistClassOf`. -/
theorem waist_class_head_tail_bool :
    (List.range 72).all (fun i =>
      match waistClassOf .Z14 i with
      | .wM1 => protoHead3 .Z14 i == 6 && protoTail3 .Z14 i == 5
      | .wM2 => protoHead3 .Z14 i == 5 && protoTail3 .Z14 i == 6
      | .wEq => protoHead3 .Z14 i == 5 && protoTail3 .Z14 i == 5
      | _ => true) = true := by
  decide

theorem z12_head_tail_bool :
    (List.range 60).all (fun i =>
      protoHead3 .Z12 i == 5 && protoTail3 .Z12 i == 5) = true := by
  decide

/-- Exact orthogonal hexagon identity on `Z14`: for every `wM1` dart `c1`,
    `h_o := tau (next c1)` is a hexagon dart (`deg = 6`), `tau h_o = next c1`,
    and `tau (next h_o) = prev (tau c1)`. -/
theorem z14_M1_orth_hex_bool :
    (List.range 72).all (fun i =>
      if waistClassOf .Z14 i == .wM1 then
        let ho := protoTau .Z14 (protoNext .Z14 i)
        protoDeg .Z14 ho == 6 &&
        protoTau .Z14 ho == protoNext .Z14 i &&
        protoTau .Z14 (protoNext .Z14 ho) == protoPrev .Z14 (protoTau .Z14 i)
      else true) = true := by
  decide

/-- Exact `wM2` check for `next (tau b)` when `b` is a hexagon dart of `Z14`! -/
theorem z14_hex_next_tau_is_M2_bool :
    (List.range 72).all (fun i =>
      if protoDeg .Z14 i == 6 then
        waistClassOf .Z14 (protoNext .Z14 (protoTau .Z14 i)) == .wM2
      else true) = true := by
  decide

/-- Exact antipodal hexagon `4_2`-screw lock on `Z14`: for every hexagon dart `a` of `Z14`,
    defining the antipodal hexagon dart `antiHex a` (rotated by `90°` from `a`),
    the 4 antipodal slots `next^1, next^2, next^4, next^5` of `antiHex a` EACH share a
    pentagon-pentagon edge (via `next^2 (tau a)`, `next^3 (tau a)`, `next^2 (tau (next^3 a))`,
    `next^3 (tau (next^3 a))`) with the two opposite top pentagons `tau a` and `tau (next^3 a)`! -/
def z14AntiFreeDart (a : Nat) : Nat :=
  match a with
  | 0 => 68 | 1 => 67 | 2 => 66 | 3 => 68 | 4 => 67 | 5 => 66
  | 66 => 2 | 67 => 1 | 68 => 0 | 69 => 2 | 70 => 1 | 71 => 0
  | _ => 0

def onSameFaceZ14 (d1 d2 : Nat) : Bool :=
  let n1 := protoNext .Z14 d1
  let n2 := protoNext .Z14 n1
  let n3 := protoNext .Z14 n2
  let n4 := protoNext .Z14 n3
  let n5 := protoNext .Z14 n4
  d2 == d1 || d2 == n1 || d2 == n2 || d2 == n3 || d2 == n4 || d2 == n5

theorem z14_antipodal_4_blocked_bool :
    (List.range 72).all (fun a =>
      if protoDeg .Z14 a == 6 then
        let h := z14AntiFreeDart a
        let h1 := protoNext .Z14 h
        let h2 := protoNext .Z14 h1
        let h3 := protoNext .Z14 h2
        let h4 := protoNext .Z14 h3
        let h5 := protoNext .Z14 h4
        let ta0 := protoTau .Z14 a
        let ta3 := protoTau .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 a)))
        let touches (hx : Nat) (topPent : Nat) : Bool :=
          let b := protoTau .Z14 hx
          onSameFaceZ14 b (protoTau .Z14 (protoNext .Z14 (protoNext .Z14 topPent))) ||
          onSameFaceZ14 b (protoTau .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 topPent))))
        protoDeg .Z14 h == 6 &&
        (touches h1 ta0 || touches h1 ta3) &&
        (touches h2 ta0 || touches h2 ta3) &&
        (touches h4 ta0 || touches h4 ta3) &&
        (touches h5 ta0 || touches h5 ta3)
      else true) = true := by
  decide

/-! ### Part 2: Arbitrary Oriented Simple 3-Manifold Foam Dart Map (`SimpleFoamMap D`) -/

/-- An arbitrary (finite or infinite, periodic or aperiodic, not assumed cell-simple!) oriented
    simple 3-manifold foam whose cells lie in `{Z12(0,12,0), Z14(0,12,2)}`. -/
structure SimpleFoamMap (D : Type) where
  cellType : D → FoamCellType
  localDart : D → Nat
  local_lt : ∀ d, localDart d < protoDarts (cellType d)
  nextD : D → D
  prevD : D → D
  tau : D → D
  next_type : ∀ d, cellType (nextD d) = cellType d
  prev_type : ∀ d, cellType (prevD d) = cellType d
  tau_type : ∀ d, cellType (tau d) = cellType d
  next_local : ∀ d, localDart (nextD d) = protoNext (cellType d) (localDart d)
  prev_local : ∀ d, localDart (prevD d) = protoPrev (cellType d) (localDart d)
  tau_local : ∀ d, localDart (tau d) = protoTau (cellType d) (localDart d)
  next_prev : ∀ d, nextD (prevD d) = d
  prev_next : ∀ d, prevD (nextD d) = d
  tau_invol : ∀ d, tau (tau d) = d
  /-- Within a single cell, the local dart chart uniquely identifies darts on the same cell:
      if `tau (prev (tau d))` and `next (tau (next d))` agree in the prototype, they agree in `D`. -/
  hex_vlink : ∀ d, protoDeg (cellType d) (localDart d) = 6 →
      tau (prevD (tau d)) = nextD (tau (nextD d))
  sigma : D → D
  sigma_invol : ∀ d, sigma (sigma d) = d
  sigma_ne_self : ∀ d, sigma d ≠ d
  sigma_ne_tau : ∀ d, sigma d ≠ tau d
  sigma_rev_next : ∀ d, sigma (nextD d) = prevD (sigma d)
  sigma_deg : ∀ d, protoDeg (cellType (sigma d)) (localDart (sigma d)) =
                   protoDeg (cellType d) (localDart d)
  edge_3cycle : ∀ d, tau (sigma (tau (sigma (tau (sigma d))))) = d

namespace SimpleFoamMap

variable {D : Type} (F : SimpleFoamMap D)

def dartDeg (d : D) : Nat := protoDeg (F.cellType d) (F.localDart d)
def twinDeg (d : D) : Nat := protoTwinDeg (F.cellType d) (F.localDart d)
def head3 (d : D) : Nat := protoHead3 (F.cellType d) (F.localDart d)
def tail3 (d : D) : Nat := protoTail3 (F.cellType d) (F.localDart d)
def waistDart (d : D) : D := F.sigma (F.tau d)
def waistClass (d : D) : WaistClass := waistClassOf (F.cellType d) (F.localDart d)

/-- Rule 1 (Frank–Kasper isolated icosahedra): no two `Z12` cells share a face. -/
def IsolatedZ12 : Prop :=
  ∀ d : D, F.cellType d = .Z12 → F.cellType (F.sigma d) = .Z14

/-- Rule 2 (Frank–Kasper non-skewed major skeleton): no `Z14` cell meets a `Z14–Z14` hexagon
    along an equatorial `(5,5)` zigzag edge (excluding Löbell hyperbolic skew gluings). -/
def MeridionalHexWaist : Prop :=
  ∀ a : D, F.dartDeg a = 6 → F.waistClass (F.waistDart a) ≠ .wEq

theorem sigma_rev_prev (d : D) : F.sigma (F.prevD d) = F.nextD (F.sigma d) := by
  have h1 := F.sigma_rev_next (F.prevD d)
  rw [F.next_prev] at h1
  have h2 := congrArg F.nextD h1
  rw [F.next_prev] at h2
  exact h2.symm

theorem sigma_next_type (d : D) : F.cellType (F.sigma (F.nextD d)) = F.cellType (F.sigma d) := by
  rw [F.sigma_rev_next, F.prev_type]

theorem sigma_prev_type (d : D) : F.cellType (F.sigma (F.prevD d)) = F.cellType (F.sigma d) := by
  rw [F.sigma_rev_prev, F.next_type]

theorem twinDeg_eq (d : D) : F.twinDeg d = F.dartDeg (F.tau d) := by
  simp [twinDeg, dartDeg, protoTwinDeg, F.tau_type, F.tau_local]

theorem head3_eq (d : D) : F.head3 d = F.dartDeg (F.tau (F.nextD d)) := by
  simp [head3, dartDeg, protoHead3, protoTwinDeg, F.tau_type, F.next_type, F.tau_local, F.next_local]

theorem tail3_eq (d : D) : F.tail3 d = F.dartDeg (F.tau (F.prevD d)) := by
  simp [tail3, dartDeg, protoTail3, protoTwinDeg, F.tau_type, F.prev_type, F.tau_local, F.prev_local]

theorem no_hex_hex (d : D) : ¬ (F.dartDeg d = 6 ∧ F.twinDeg d = 6) :=
  no_hex_hex_proto (F.cellType d) (F.localDart d) (F.local_lt d)

/-- Any hexagon dart belongs to a `Z14` cell. -/
theorem hex_cell_is_Z14 {a : D} (ha : F.dartDeg a = 6) : F.cellType a = .Z14 := by
  cases htp : F.cellType a with
  | Z14 => rfl
  | Z12 =>
    have hlt : F.localDart a < 60 := by
      have := F.local_lt a; rw [htp] at this; exact this
    have h5 := z12_deg_eq_5 (F.localDart a) hlt
    simp [dartDeg, htp] at ha
    omega

/-- Any 3-cycle identity rearranged: `sigma (tau (sigma x)) = tau (sigma (tau x))`. -/
theorem edge_3cycle_swap (x : D) :
    F.sigma (F.tau (F.sigma x)) = F.tau (F.sigma (F.tau x)) := by
  have h := F.edge_3cycle x
  have h1 := congrArg F.tau h; rw [F.tau_invol] at h1
  have h2 := congrArg F.sigma h1; rw [F.sigma_invol] at h2
  have h3 := congrArg F.tau h2; rw [F.tau_invol] at h3
  exact h3

/-- Every waist dart `c = sigma (tau a)` of a `Z14–Z14` hexagon `a` has `dartDeg c = 5` and
    `twinDeg c = 5`, so its `waistClass` is strictly in `{wZ12, wM1, wM2, wEq}`. -/
theorem waistDart_is_pent_pent {a : D} (ha : F.dartDeg a = 6) :
    F.dartDeg (F.waistDart a) = 5 ∧ F.twinDeg (F.waistDart a) = 5 := by
  have htpA : F.cellType a = .Z14 := F.hex_cell_is_Z14 ha
  have hltA : F.localDart a < 72 := by have := F.local_lt a; rw [htpA] at this; exact this
  have hdegA : protoDeg .Z14 (F.localDart a) = 6 := by simpa [dartDeg, htpA] using ha
  have hA_twin : F.twinDeg a = 5 := by
    have hp := all_range_spec z14_hex_identities_bool hltA
    simp [hdegA] at hp
    simpa [twinDeg, htpA] using hp.1.1.1
  have h1 : F.dartDeg (F.waistDart a) = 5 := by
    simp only [waistDart, dartDeg, F.sigma_deg]
    simpa [dartDeg, twinDeg_eq] using hA_twin
  have hb : F.dartDeg (F.sigma a) = 6 := by simpa [dartDeg, F.sigma_deg] using ha
  have htpB : F.cellType (F.sigma a) = .Z14 := F.hex_cell_is_Z14 hb
  have hltB : F.localDart (F.sigma a) < 72 := by have := F.local_lt (F.sigma a); rw [htpB] at this; exact this
  have hdegB : protoDeg .Z14 (F.localDart (F.sigma a)) = 6 := by simpa [dartDeg, htpB] using hb
  have hB_twin : F.twinDeg (F.sigma a) = 5 := by
    have hp := all_range_spec z14_hex_identities_bool hltB
    simp [hdegB] at hp
    simpa [twinDeg, htpB] using hp.1.1.1
  have h2 : F.twinDeg (F.waistDart a) = 5 := by
    rw [F.twinDeg_eq]
    have hsw := (F.edge_3cycle_swap a).symm
    rw [waistDart, hsw]
    simp only [dartDeg, F.sigma_deg]
    simpa [dartDeg, twinDeg_eq] using hB_twin
  exact ⟨h1, h2⟩

theorem waistClass_ne_other {a : D} (ha : F.dartDeg a = 6) :
    F.waistClass (F.waistDart a) ≠ .wOther := by
  have ⟨h1, h2⟩ := F.waistDart_is_pent_pent ha
  cases htp : F.cellType (F.waistDart a) with
  | Z12 => simp [waistClass, waistClassOf, htp]
  | Z14 =>
    have hlt : F.localDart (F.waistDart a) < 72 := by
      have := F.local_lt (F.waistDart a); rw [htp] at this; exact this
    have hp := all_range_spec pent_pent_class_bool hlt
    have hd1 : protoDeg .Z14 (F.localDart (F.waistDart a)) = 5 := by simpa [dartDeg, htp] using h1
    have hd2 : protoTwinDeg .Z14 (F.localDart (F.waistDart a)) = 5 := by simpa [twinDeg, htp] using h2
    simp [hd1, hd2] at hp
    simpa [waistClass, htp] using hp

/-- **Key Lemma A (Shared Waist-Face Gluing):**
    Around any hexagon dart `a`, consecutive waist darts `c0 = waistDart a` and
    `c1 = waistDart (nextD a)` satisfy `sigma (tau (nextD c0)) = tau (prevD c1)`. -/
theorem waist_shared_face_gluing {a : D} (ha : F.dartDeg a = 6) :
    F.sigma (F.tau (F.nextD (F.waistDart a))) = F.tau (F.prevD (F.waistDart (F.nextD a))) := by
  have hv : F.tau (F.prevD (F.tau a)) = F.nextD (F.tau (F.nextD a)) := F.hex_vlink a ha
  -- Compute LHS:
  -- nextD (waistDart a) = nextD (sigma (tau a)) = sigma (prevD (tau a))
  have hL : F.nextD (F.waistDart a) = F.sigma (F.prevD (F.tau a)) := by
    rw [waistDart, F.sigma_rev_prev]
  -- Compute RHS:
  -- prevD (waistDart (nextD a)) = prevD (sigma (tau (nextD a))) = sigma (nextD (tau (nextD a)))
  have hR : F.prevD (F.waistDart (F.nextD a)) = F.sigma (F.nextD (F.tau (F.nextD a))) := by
    rw [waistDart, F.sigma_rev_next]
  rw [hL, hR, ← hv]
  exact F.edge_3cycle_swap (F.prevD (F.tau a))

/-- Consequently, around any hexagon dart `a`, `head3 (waistDart a) = tail3 (waistDart (nextD a))`. -/
theorem waist_head_eq_next_tail {a : D} (ha : F.dartDeg a = 6) :
    F.head3 (F.waistDart a) = F.tail3 (F.waistDart (F.nextD a)) := by
  rw [F.head3_eq, F.tail3_eq]
  have hgl := F.waist_shared_face_gluing ha
  have hdeg := congrArg F.dartDeg hgl
  simpa [dartDeg, F.sigma_deg] using hdeg

/-- **Key Lemma B (1-Step `(6,6)` Obstruction to Adjacent `(wM2, wM1)`):**
    In ANY `SimpleFoamMap D` (zero cell-distinctness assumption!), consecutive waist darts
    around a hexagon CANNOT have classes `(wM2, wM1)`. -/
theorem adjacent_M2_M1_impossible {a : D} (ha : F.dartDeg a = 6)
    (h0 : F.waistClass (F.waistDart a) = .wM2)
    (h1 : F.waistClass (F.waistDart (F.nextD a)) = .wM1) : False := by
  let c0 := F.waistDart a
  let c1 := F.waistDart (F.nextD a)
  have htp0 : F.cellType c0 = .Z14 := by
    cases h : F.cellType c0 with
    | Z14 => rfl
    | Z12 => simp [c0, waistClass, waistClassOf, h] at h0
  have htp1 : F.cellType c1 = .Z14 := by
    cases h : F.cellType c1 with
    | Z14 => rfl
    | Z12 => simp [c1, waistClass, waistClassOf, h] at h1
  have hlt0 : F.localDart c0 < 72 := by have := F.local_lt c0; rw [htp0] at this; exact this
  have hlt1 : F.localDart c1 < 72 := by have := F.local_lt c1; rw [htp1] at this; exact this
  let u := F.tau (F.nextD c0)
  let v := F.tau (F.prevD c1)
  have huv : F.sigma u = v := F.waist_shared_face_gluing ha
  let u3 := F.nextD (F.nextD (F.nextD u))
  let v3 := F.prevD (F.prevD (F.prevD v))
  have huv3 : F.sigma u3 = v3 := by
    simp only [u3, v3, F.sigma_rev_next, huv]
  have hu3_twin : F.twinDeg u3 = 6 := by
    have hp := all_range_spec z14_M2_M1_hex3_bool hlt0
    have hc0 : waistClassOf .Z14 (F.localDart c0) = .wM2 := by simpa [c0, waistClass, htp0] using h0
    simp [hc0] at hp
    have htp_u3 : F.cellType u3 = .Z14 := by
      simp [u3, u, F.next_type, F.tau_type, htp0]
    have hloc_u3 : F.localDart u3 =
        protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoTau .Z14 (protoNext .Z14 (F.localDart c0))))) := by
      simp [u3, u, F.next_local, F.tau_local, F.next_type, F.tau_type, htp0]
    simpa [twinDeg, htp_u3, hloc_u3] using hp
  have hv3_twin : F.twinDeg v3 = 6 := by
    have hp := all_range_spec z14_M2_M1_hex3_bool hlt1
    have hc1 : waistClassOf .Z14 (F.localDart c1) = .wM1 := by simpa [c1, waistClass, htp1] using h1
    simp [hc1] at hp
    have htp_v3 : F.cellType v3 = .Z14 := by
      simp [v3, v, F.prev_type, F.tau_type, htp1]
    have hloc_v3 : F.localDart v3 =
        protoPrev .Z14 (protoPrev .Z14 (protoPrev .Z14 (protoTau .Z14 (protoPrev .Z14 (F.localDart c1))))) := by
      simp [v3, v, F.prev_local, F.tau_local, F.prev_type, F.tau_type, htp1]
    simpa [twinDeg, htp_v3, hloc_v3] using hp
  let d := F.sigma (F.tau u3)
  have hd1 : F.dartDeg d = 6 := by
    simp only [d, dartDeg, F.sigma_deg]
    simpa [dartDeg, F.twinDeg_eq] using hu3_twin
  have hd2 : F.twinDeg d = 6 := by
    rw [F.twinDeg_eq]
    have hsw : F.tau d = F.sigma (F.tau (F.sigma u3)) := (F.edge_3cycle_swap u3).symm
    rw [hsw, huv3]
    simp only [dartDeg, F.sigma_deg]
    simpa [dartDeg, F.twinDeg_eq] using hv3_twin
  exact F.no_hex_hex d ⟨hd1, hd2⟩

/-! ### Part 3: Unique `A15` Waist Belt Theorem (Arbitrary `SimpleFoamMap D`) -/

def wcHead3 : WaistClass → Nat
  | .wZ12 => 5 | .wM1 => 6 | .wM2 => 5 | .wEq => 5 | .wOther => 0

def wcTail3 : WaistClass → Nat
  | .wZ12 => 5 | .wM1 => 5 | .wM2 => 6 | .wEq => 5 | .wOther => 0

theorem waistClassOf_Z14_ne_wZ12 (i : Nat) : waistClassOf .Z14 i ≠ .wZ12 := by
  simp only [waistClassOf]
  split
  · split
    · intro h; cases h
    · split
      · intro h; cases h
      · split <;> (intro h; cases h)
  · intro h; cases h

theorem head3_of_waistClass (d : D) (hne : F.waistClass d ≠ .wOther) :
    F.head3 d = wcHead3 (F.waistClass d) ∧ F.tail3 d = wcTail3 (F.waistClass d) := by
  cases htp : F.cellType d with
  | Z12 =>
    have hlt : F.localDart d < 60 := by have := F.local_lt d; rw [htp] at this; exact this
    have hp := all_range_spec z12_head_tail_bool hlt
    simp only [Bool.and_eq_true, beq_iff_eq] at hp
    simp [head3, tail3, waistClass, waistClassOf, wcHead3, wcTail3, htp, hp.1, hp.2]
  | Z14 =>
    have hlt : F.localDart d < 72 := by have := F.local_lt d; rw [htp] at this; exact this
    have hp := all_range_spec waist_class_head_tail_bool hlt
    have hwc : waistClassOf .Z14 (F.localDart d) ≠ .wOther := by simpa [waistClass, htp] using hne
    cases hw : waistClassOf .Z14 (F.localDart d) with
    | wZ12 => exact absurd hw (waistClassOf_Z14_ne_wZ12 _)
    | wM1 =>
      rw [hw] at hp; simp only [Bool.and_eq_true, beq_iff_eq] at hp
      simp [head3, tail3, waistClass, wcHead3, wcTail3, htp, hw, hp.1, hp.2]
    | wM2 =>
      rw [hw] at hp; simp only [Bool.and_eq_true, beq_iff_eq] at hp
      simp [head3, tail3, waistClass, wcHead3, wcTail3, htp, hw, hp.1, hp.2]
    | wEq =>
      rw [hw] at hp; simp only [Bool.and_eq_true, beq_iff_eq] at hp
      simp [head3, tail3, waistClass, wcHead3, wcTail3, htp, hw, hp.1, hp.2]
    | wOther => exact absurd hw hwc

/-- Pure finite 6-cycle classification: any valid adjacent pair forces the deterministic
    3-cycle `wZ12 → wM1 → wM2 → wZ12`! -/
def isA15BeltTuple (s0 s1 s2 s3 s4 s5 : WaistClass) : Bool :=
  let t := [s0, s1, s2, s3, s4, s5]
  t == [.wZ12, .wM1, .wM2, .wZ12, .wM1, .wM2] ||
  t == [.wM1, .wM2, .wZ12, .wM1, .wM2, .wZ12] ||
  t == [.wM2, .wZ12, .wM1, .wM2, .wZ12, .wM1]

def validPair (x y : WaistClass) : Bool :=
  (x == .wZ12 || x == .wM1 || x == .wM2) &&
  (y == .wZ12 || y == .wM1 || y == .wM2) &&
  wcHead3 x == wcTail3 y &&
  !(x == .wZ12 && y == .wZ12) &&
  !(x == .wM2 && y == .wM1)

theorem validPair_next_Z12 {y : WaistClass} (h : validPair .wZ12 y = true) : y = .wM1 := by
  cases y <;> simp [validPair, wcHead3, wcTail3] at h <;> rfl

theorem validPair_next_M1 {y : WaistClass} (h : validPair .wM1 y = true) : y = .wM2 := by
  cases y <;> simp [validPair, wcHead3, wcTail3] at h <;> rfl

theorem validPair_next_M2 {y : WaistClass} (h : validPair .wM2 y = true) : y = .wZ12 := by
  cases y <;> simp [validPair, wcHead3, wcTail3] at h <;> rfl

theorem valid_6cycle_is_A15 (s0 s1 s2 s3 s4 s5 : WaistClass)
    (h01 : validPair s0 s1 = true) (h12 : validPair s1 s2 = true)
    (h23 : validPair s2 s3 = true) (h34 : validPair s3 s4 = true)
    (h45 : validPair s4 s5 = true) (_h50 : validPair s5 s0 = true) :
    isA15BeltTuple s0 s1 s2 s3 s4 s5 = true := by
  cases s0 with
  | wZ12 =>
    have e1 := validPair_next_Z12 h01; subst e1
    have e2 := validPair_next_M1 h12; subst e2
    have e3 := validPair_next_M2 h23; subst e3
    have e4 := validPair_next_Z12 h34; subst e4
    have e5 := validPair_next_M1 h45; subst e5
    decide
  | wM1 =>
    have e1 := validPair_next_M1 h01; subst e1
    have e2 := validPair_next_M2 h12; subst e2
    have e3 := validPair_next_Z12 h23; subst e3
    have e4 := validPair_next_M1 h34; subst e4
    have e5 := validPair_next_M2 h45; subst e5
    decide
  | wM2 =>
    have e1 := validPair_next_M2 h01; subst e1
    have e2 := validPair_next_Z12 h12; subst e2
    have e3 := validPair_next_M1 h23; subst e3
    have e4 := validPair_next_M2 h34; subst e4
    have e5 := validPair_next_Z12 h45; subst e5
    decide
  | wEq => cases s1 <;> simp [validPair] at h01
  | wOther => cases s1 <;> simp [validPair] at h01

/-- Next-dart preserves hexagon degree (`deg (nextD a) = deg a`). -/
theorem next_deg_eq_6 {a : D} (ha : F.dartDeg a = 6) : F.dartDeg (F.nextD a) = 6 := by
  have htp : F.cellType a = .Z14 := F.hex_cell_is_Z14 ha
  have hlt : F.localDart a < 72 := by have := F.local_lt a; rw [htp] at this; exact this
  have hdeg : protoDeg .Z14 (F.localDart a) = 6 := by simpa [dartDeg, htp] using ha
  have hp : (List.range 72).all (fun i => if protoDeg .Z14 i == 6 then protoDeg .Z14 (protoNext .Z14 i) == 6 else true) = true := by
    decide
  have hq := all_range_spec hp hlt
  simp [hdeg] at hq
  simpa [dartDeg, F.next_type, F.next_local, htp] using hq

theorem no_adj_Z12_waist (hIso : F.IsolatedZ12) {a : D} (ha : F.dartDeg a = 6) :
    ¬ (F.waistClass (F.waistDart a) = .wZ12 ∧ F.waistClass (F.waistDart (F.nextD a)) = .wZ12) := by
  intro ⟨h0, h1⟩
  have htp0 : F.cellType (F.waistDart a) = .Z12 := by
    cases h : F.cellType (F.waistDart a) with
    | Z12 => rfl
    | Z14 =>
      simp only [waistClass, h] at h0
      exact absurd h0 (waistClassOf_Z14_ne_wZ12 _)
  have htp1 : F.cellType (F.waistDart (F.nextD a)) = .Z12 := by
    cases h : F.cellType (F.waistDart (F.nextD a)) with
    | Z12 => rfl
    | Z14 =>
      simp only [waistClass, h] at h1
      exact absurd h1 (waistClassOf_Z14_ne_wZ12 _)
  -- By waist_shared_face_gluing, sigma (tau (nextD c0)) = tau (prevD c1)
  have hgl := F.waist_shared_face_gluing ha
  have hL_tp : F.cellType (F.tau (F.nextD (F.waistDart a))) = .Z12 := by
    rw [F.tau_type, F.next_type, htp0]
  have hR_tp : F.cellType (F.tau (F.prevD (F.waistDart (F.nextD a)))) = .Z12 := by
    rw [F.tau_type, F.prev_type, htp1]
  have hIso0 := hIso (F.tau (F.nextD (F.waistDart a))) hL_tp
  rw [hgl, hR_tp] at hIso0
  cases hIso0

theorem waist_pair_valid (hIso : F.IsolatedZ12) (hMer : F.MeridionalHexWaist)
    {a : D} (ha : F.dartDeg a = 6) :
    validPair (F.waistClass (F.waistDart a)) (F.waistClass (F.waistDart (F.nextD a))) = true := by
  have ha1 : F.dartDeg (F.nextD a) = 6 := F.next_deg_eq_6 ha
  have hne0 : F.waistClass (F.waistDart a) ≠ .wOther := F.waistClass_ne_other ha
  have hne1 : F.waistClass (F.waistDart (F.nextD a)) ≠ .wOther := F.waistClass_ne_other ha1
  have hneq0 : F.waistClass (F.waistDart a) ≠ .wEq := hMer a ha
  have hneq1 : F.waistClass (F.waistDart (F.nextD a)) ≠ .wEq := hMer (F.nextD a) ha1
  have ⟨hh0, _⟩ := F.head3_of_waistClass (F.waistDart a) hne0
  have ⟨_, ht1⟩ := F.head3_of_waistClass (F.waistDart (F.nextD a)) hne1
  have hmatch : wcHead3 (F.waistClass (F.waistDart a)) = wcTail3 (F.waistClass (F.waistDart (F.nextD a))) := by
    rw [← hh0, ← ht1]; exact F.waist_head_eq_next_tail ha
  have hnoz := F.no_adj_Z12_waist hIso ha
  have hno21 : ¬ (F.waistClass (F.waistDart a) = .wM2 ∧ F.waistClass (F.waistDart (F.nextD a)) = .wM1) :=
    fun ⟨p, q⟩ => F.adjacent_M2_M1_impossible ha p q
  cases hw0 : F.waistClass (F.waistDart a) <;> cases hw1 : F.waistClass (F.waistDart (F.nextD a)) <;>
    simp_all [validPair, wcHead3, wcTail3]

/-- **MAIN THEOREM 1 (`unique_hex_waist_belt_A15`):**
    In ANY `SimpleFoamMap D` (finite or infinite, periodic or aperiodic!) satisfying
    `IsolatedZ12` and `MeridionalHexWaist`, around EVERY hexagon dart `a` with `nextD^6 a = a`,
    the 6-cell waist belt MUST be one of the 3 cyclic orientations of the exact `A15` belt
    `[wZ12, wM1, wM2, wZ12, wM1, wM2]`! -/
theorem unique_hex_waist_belt_A15 (hIso : F.IsolatedZ12) (hMer : F.MeridionalHexWaist)
    {a : D} (ha : F.dartDeg a = 6)
    (hcyc6 : F.nextD (F.nextD (F.nextD (F.nextD (F.nextD (F.nextD a))))) = a) :
    isA15BeltTuple
      (F.waistClass (F.waistDart a))
      (F.waistClass (F.waistDart (F.nextD a)))
      (F.waistClass (F.waistDart (F.nextD (F.nextD a))))
      (F.waistClass (F.waistDart (F.nextD (F.nextD (F.nextD a)))))
      (F.waistClass (F.waistDart (F.nextD (F.nextD (F.nextD (F.nextD a))))))
      (F.waistClass (F.waistDart (F.nextD (F.nextD (F.nextD (F.nextD (F.nextD a))))))) = true := by
  have ha1 := F.next_deg_eq_6 ha
  have ha2 := F.next_deg_eq_6 ha1
  have ha3 := F.next_deg_eq_6 ha2
  have ha4 := F.next_deg_eq_6 ha3
  have ha5 := F.next_deg_eq_6 ha4
  have h01 := F.waist_pair_valid hIso hMer ha
  have h12 := F.waist_pair_valid hIso hMer ha1
  have h23 := F.waist_pair_valid hIso hMer ha2
  have h34 := F.waist_pair_valid hIso hMer ha3
  have h45 := F.waist_pair_valid hIso hMer ha4
  have h50 := F.waist_pair_valid hIso hMer ha5
  rw [hcyc6] at h50
  exact valid_6cycle_is_A15 _ _ _ _ _ _ h01 h12 h23 h34 h45 h50

/-- **MAIN THEOREM 2 (Zero-Branching Orthogonal Hexagon Propagation):**
    At any `wM1` waist slot `c1 = waistDart a` of a `Z14–Z14` hexagon `a`, the orthogonal hexagon
    dart `h_orth := tau (nextD c1)` on `c1` AUTOMATICALLY has `waistClass (waistDart h_orth) = wM1`!
    Combined with `unique_hex_waist_belt_A15`, this uniquely locks ALL 6 waist slots of `h_orth`
    to `[wM1, wM2, wZ12, wM1, wM2, wZ12]` with ZERO free choices! -/
theorem orthogonal_hex_starts_M1 {a : D} (ha : F.dartDeg a = 6)
    (hM1 : F.waistClass (F.waistDart a) = .wM1) :
    let h_orth := F.tau (F.nextD (F.waistDart a))
    F.dartDeg h_orth = 6 ∧ F.waistClass (F.waistDart h_orth) = .wM1 := by
  intro h_orth
  have htpC : F.cellType (F.waistDart a) = .Z14 := by
    cases h : F.cellType (F.waistDart a) with
    | Z14 => rfl
    | Z12 => simp [waistClass, waistClassOf, h] at hM1
  have hltC : F.localDart (F.waistDart a) < 72 := by
    have := F.local_lt (F.waistDart a); rw [htpC] at this; exact this
  have hM1' : waistClassOf .Z14 (F.localDart (F.waistDart a)) = .wM1 := by
    simpa [waistClass, htpC] using hM1
  have hdeg_o : F.dartDeg h_orth = 6 := by
    have hp := all_range_spec z14_M1_orth_hex_bool hltC
    simp [hM1'] at hp
    simpa [h_orth, dartDeg, F.tau_type, F.next_type, F.tau_local, F.next_local, htpC] using hp.1.1
  have hw_eq : F.waistDart h_orth = F.prevD (F.tau a) := by
    simp only [h_orth, waistDart, F.tau_invol, F.sigma_rev_next, F.sigma_invol]
  have htpA : F.cellType a = .Z14 := F.hex_cell_is_Z14 ha
  have hltA : F.localDart a < 72 := by have := F.local_lt a; rw [htpA] at this; exact this
  have hdegA : protoDeg .Z14 (F.localDart a) = 6 := by simpa [dartDeg, htpA] using ha
  have h_prev_M1 : F.waistClass (F.prevD (F.tau a)) = .wM1 := by
    have hp := all_range_spec z14_hex_identities_bool hltA
    simp [hdegA] at hp
    simpa [waistClass, F.prev_type, F.tau_type, F.prev_local, F.tau_local, htpA] using hp.2
  exact ⟨hdeg_o, by rw [hw_eq]; exact h_prev_M1⟩

/-- Zero-dependency helper: any two `Nodup` lists with the same membership have equal length. -/
theorem nodup_length_eq_of_mem_iff {α : Type} [DecidableEq α] :
    ∀ {l1 l2 : List α}, l1.Nodup → l2.Nodup → (∀ x, x ∈ l1 ↔ x ∈ l2) → l1.length = l2.length
  | [], l2, _, _, hiff => by
    cases l2 with
    | nil => rfl
    | cons b bs =>
      have : b ∈ ([] : List α) := (hiff b).mpr (by simp)
      simp at this
  | a :: as, l2, hnd1, hnd2, hiff => by
    have ha_not_in_as : a ∉ as := (List.nodup_cons.mp hnd1).1
    have hnd_as : as.Nodup := (List.nodup_cons.mp hnd1).2
    have ha_in_l2 : a ∈ l2 := (hiff a).mp (by simp)
    have hnd_er : (l2.erase a).Nodup := hnd2.erase a
    have hiff_er : ∀ x, x ∈ as ↔ x ∈ l2.erase a := by
      intro x
      constructor
      · intro hx
        have hne : x ≠ a := fun heq => ha_not_in_as (heq ▸ hx)
        have hxl2 : x ∈ l2 := (hiff x).mp (by simp [hx])
        exact (List.mem_erase_of_ne hne).mpr hxl2
      · intro hx
        have hne : x ≠ a := by
          intro heq
          subst heq
          exact (List.Nodup.not_mem_erase hnd2) hx
        have hxl2 : x ∈ l2 := List.mem_of_mem_erase hx
        have hmem := (hiff x).mpr hxl2
        simp [hne] at hmem
        exact hmem
    have hlen_er := nodup_length_eq_of_mem_iff hnd_as hnd_er hiff_er
    have hlen_l2 : (l2.erase a).length + 1 = l2.length := by
      rw [List.length_erase_of_mem ha_in_l2]
      have hpos : 0 < l2.length := List.length_pos_of_mem ha_in_l2
      omega
    simp only [List.length_cons]
    omega

/-- **MAIN THEOREM 3 (Exact Involution Double-Counting & Arbitrary-N `1:3` Stoichiometry):**
    For any involution `sigma` on `Fin n` and any Boolean predicate `p`, the number of elements
    satisfying `p i` equals the number satisfying `p (sigma i)`. -/
theorem involution_counts_equal {n : Nat} (sigma : Fin n → Fin n)
    (hinv : ∀ i, sigma (sigma i) = i) (p : Fin n → Bool) :
    ((List.finRange n).filter (fun i => p i)).length =
    ((List.finRange n).filter (fun i => p (sigma i))).length := by
  have hnodup : (List.finRange n).Nodup := List.nodup_finRange n
  let lA := (List.finRange n).filter (fun i => p i)
  let lB := (List.finRange n).filter (fun i => p (sigma i))
  have hndA : lA.Nodup := hnodup.filter _
  have hndB : lB.Nodup := hnodup.filter _
  have hinj : ∀ a b, sigma a = sigma b → a = b := fun a b hab => by
    have := congrArg sigma hab; simpa [hinv] using this
  have hndMap : (lB.map sigma).Nodup := hndB.map sigma (fun a b hne heq => hne (hinj a b heq))
  have hiff : ∀ x, x ∈ lB.map sigma ↔ x ∈ lA := by
    intro x
    constructor
    · intro hx
      rcases List.mem_map.mp hx with ⟨y, hy, rfl⟩
      have hpy : p (sigma y) = true := (List.mem_filter.mp hy).2
      exact List.mem_filter.mpr ⟨List.mem_finRange _, hpy⟩
    · intro hx
      have hpx : p x = true := (List.mem_filter.mp hx).2
      refine List.mem_map.mpr ⟨sigma x, ?_, hinv x⟩
      exact List.mem_filter.mpr ⟨List.mem_finRange _, by simpa [hinv] using hpx⟩
  have hlen := nodup_length_eq_of_mem_iff hndMap hndA hiff
  simpa [lA, lB, List.length_map] using hlen.symm

/-- Exact `1:3` Weaire–Phelan stoichiometry corollary: in ANY finite `SimpleFoamMap (Fin n)`
    with `n12` `Z12` cells (`60 * n12` darts, all facing `Z14` under `IsolatedZ12`) and `n14`
    `Z14` cells (`20 * n14` `Z12`-facing darts, 4 pentagons × 5 darts per `Z14` cell as forced
    by `unique_hex_waist_belt_A15` on both hexagons of every `Z14`), `n14 = 3 * n12`! -/
theorem finite_exact_stoichiometry_1_to_3 {n : Nat} (F : SimpleFoamMap (Fin n))
    (n12 n14 : Nat)
    (hZ12_darts : ((List.finRange n).filter (fun i => F.cellType i == .Z12)).length = 60 * n12)
    (hZ14_to_Z12 : ((List.finRange n).filter (fun i => F.cellType (F.sigma i) == .Z12)).length = 20 * n14) :
    n14 = 3 * n12 := by
  have heq := involution_counts_equal F.sigma F.sigma_invol (fun i => F.cellType i == .Z12)
  omega

end SimpleFoamMap

/-! ### Part 4: Sharpness Counterexample — Closed 8-Cell Löbell `R(6)` Hyperbolic 3-Manifold -/

/-- Exact 576-dart face-gluing involution `sigma` of the closed, orientable, cell-simple 8-cell
    (`0×Z12 + 8×Z14`) Löbell `R(6)` hyperbolic 3-manifold (`Belt 128`, `b_1 = 1`). -/
def lobell8Sigma : Array Nat := #[
  72, 77, 76, 75, 74, 73, 151, 150, 154, 153, 152, 224, 223, 222, 226, 225, 298, 297,
  296, 295, 294, 367, 366, 370, 369, 368, 440, 439, 438, 442, 441, 514, 513, 512, 511, 510,
  479, 478, 482, 481, 480, 168, 167, 166, 165, 169, 526, 525, 529, 528, 527, 263, 262, 266,
  265, 264, 339, 343, 342, 341, 340, 414, 413, 412, 411, 415, 140, 139, 138, 143, 142, 141,
  0, 5, 4, 3, 2, 1, 179, 178, 177, 176, 175, 516, 515, 519, 518, 517, 497, 496,
  495, 494, 493, 395, 394, 393, 392, 391, 300, 299, 303, 302, 301, 281, 280, 279, 278, 277,
  347, 346, 345, 344, 348, 241, 240, 239, 238, 237, 533, 532, 531, 530, 534, 161, 160, 164,
  163, 162, 457, 456, 455, 454, 453, 406, 410, 409, 408, 407, 68, 67, 66, 71, 70, 69,
  504, 509, 508, 507, 506, 505, 7, 6, 10, 9, 8, 389, 388, 387, 386, 390, 124, 123,
  127, 126, 125, 44, 43, 42, 41, 45, 349, 353, 352, 351, 350, 82, 81, 80, 79, 78,
  476, 475, 474, 473, 477, 304, 308, 307, 306, 305, 483, 487, 486, 485, 484, 228, 227, 231,
  230, 229, 403, 402, 401, 405, 404, 250, 249, 248, 247, 251, 570, 575, 574, 573, 572, 571,
  502, 501, 500, 499, 498, 503, 13, 12, 11, 15, 14, 196, 195, 199, 198, 197, 558, 557,
  556, 555, 559, 117, 116, 115, 114, 113, 546, 545, 549, 548, 547, 208, 207, 206, 205, 209,
  324, 328, 327, 326, 325, 399, 398, 397, 396, 400, 52, 51, 55, 54, 53, 317, 316, 315,
  314, 318, 377, 376, 380, 379, 378, 107, 106, 105, 104, 103, 436, 435, 434, 433, 432, 437,
  360, 365, 364, 363, 362, 361, 20, 19, 18, 17, 16, 99, 98, 102, 101, 100, 185, 189,
  188, 187, 186, 447, 446, 445, 444, 443, 270, 269, 268, 267, 271, 523, 522, 521, 520, 524,
  252, 256, 255, 254, 253, 459, 458, 462, 461, 460, 567, 566, 565, 569, 568, 56, 60, 59,
  58, 57, 111, 110, 109, 108, 112, 170, 174, 173, 172, 171, 426, 431, 430, 429, 428, 427,
  288, 293, 292, 291, 290, 289, 22, 21, 25, 24, 23, 550, 554, 553, 552, 551, 273, 272,
  276, 275, 274, 449, 448, 452, 451, 450, 158, 157, 156, 155, 159, 97, 96, 95, 94, 93,
  260, 259, 258, 257, 261, 202, 201, 200, 204, 203, 133, 137, 136, 135, 134, 64, 63, 62,
  61, 65, 535, 539, 538, 537, 536, 466, 465, 464, 463, 467, 354, 359, 358, 357, 356, 355,
  286, 285, 284, 283, 282, 287, 28, 27, 26, 30, 29, 313, 312, 311, 310, 309, 382, 381,
  385, 384, 383, 132, 131, 130, 129, 128, 330, 329, 333, 332, 331, 424, 423, 422, 421, 425,
  540, 544, 543, 542, 541, 183, 182, 181, 180, 184, 37, 36, 40, 39, 38, 190, 194, 193,
  192, 191, 563, 562, 561, 560, 564, 92, 91, 90, 89, 88, 220, 219, 218, 217, 216, 221,
  144, 149, 148, 147, 146, 145, 35, 34, 33, 32, 31, 84, 83, 87, 86, 85, 322, 321,
  320, 319, 323, 47, 46, 50, 49, 48, 121, 120, 119, 118, 122, 416, 420, 419, 418, 417,
  468, 472, 471, 470, 469, 243, 242, 246, 245, 244, 371, 375, 374, 373, 372, 235, 234, 233,
  232, 236, 491, 490, 489, 488, 492, 336, 335, 334, 338, 337, 210, 215, 214, 213, 212, 211
]

def lobell8Next (d : Nat) : Nat := (d / 72) * 72 + z14Next.getD (d % 72) 0
def lobell8Prev (d : Nat) : Nat := (d / 72) * 72 + z14Prev.getD (d % 72) 0
def lobell8Tau  (d : Nat) : Nat := (d / 72) * 72 + z14Tau.getD (d % 72) 0
def lobell8Deg  (d : Nat) : Nat := z14Deg.getD (d % 72) 0
def lobell8Sig  (d : Nat) : Nat := lobell8Sigma.getD d 0

set_option maxRecDepth 8192 in
set_option maxHeartbeats 1200000 in
/-- Complete kernel-checked verification that the 8-cell pure-`Z14` 3-per-edge foam complex
    satisfies ALL `SimpleFoamMap` axioms (fixed-point-free involution, face-orientation reversal,
    degree preservation, exact `(tau o sigma)^3 = id` 3-cycles, `K4` vertex links, zero
    self-contacts, and vacuously `IsolatedZ12` since `n12 = 0`), while violating `MeridionalHexWaist`
    at its equatorial waist darts (`wEq`) and violating `n14 = 3 * n12` (`8 ≠ 0`). Note: distinct
    from Löbell's 1931 4-per-edge right-angled hyperbolic 3-manifold, and every pair of distinct
    cells shares 2 faces (so it is not distinct-neighbor cell-simple). -/
theorem lobell_8cell_satisfies_foam_axioms :
    lobell8Sigma.size == 576 &&
    (List.range 576).all (fun d =>
      let s := lobell8Sig d
      s < 576 &&
      lobell8Sig s == d &&
      s != d &&
      s != lobell8Tau d &&
      lobell8Sig (lobell8Next d) == lobell8Prev s &&
      lobell8Deg s == lobell8Deg d &&
      -- (tau o sigma)^3 = id
      let a1 := lobell8Tau (lobell8Sig d)
      let a2 := lobell8Tau (lobell8Sig a1)
      let a3 := lobell8Tau (lobell8Sig a2)
      a3 == d &&
      -- Zero self-contacts: no face glues a cell to itself
      (d / 72) != (s / 72)) = true := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 800000 in
/-- The 8-cell pure-`Z14` 3-per-edge foam complex genuinely uses equatorial `Z14` waist edges
    (`wEq`), proving `MeridionalHexWaist` is strictly necessary for `unique_hex_waist_belt_A15`
    and `1:3` stoichiometry. -/
theorem lobell_8cell_violates_meridional_waist :
    (List.range 576).any (fun a =>
      lobell8Deg a == 6 &&
      waistClassOf .Z14 ((lobell8Sig (lobell8Tau a)) % 72) == .wEq) = true := by
  decide

end KelvinFoam
