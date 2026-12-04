module

public import KelvinFoam.A15NoZ12Z12Rigidity
public import KelvinFoam.A15UniversalCoverData

@[expose] public section

/-!
# Universal-Cover Rigidity & Unconditional Exact Stoichiometry of Weaire–Phelan (`A15`)

Zero external dependencies, zero `sorry`, zero `native_decide` (pure Lean 4 kernel proofs only).
-/

namespace KelvinFoam.A15UC

open KelvinFoam
open SimpleFoamMap

/-! ### Part 1: Fast Prototype Tables & `CellCompleteFoam C` -/

theorem z12_trees_match :
    (List.range 60).all (fun i =>
      z12NextTree.getD i 0 == protoNext .Z12 i &&
      z12PrevTree.getD i 0 == protoPrev .Z12 i &&
      z12TauTree.getD i 0 == protoTau .Z12 i) = true := by
  decide

theorem z14_trees_match :
    (List.range 72).all (fun i =>
      z14NextTree.getD i 0 == protoNext .Z14 i &&
      z14PrevTree.getD i 0 == protoPrev .Z14 i &&
      z14TauTree.getD i 0 == protoTau .Z14 i &&
      z14DegTree.getD i 0 == protoDeg .Z14 i) = true := by
  decide

theorem proto_bounds (tp : FoamCellType) (i : Nat) (hi : i < protoDarts tp) :
    protoNext tp i < protoDarts tp ∧
    protoPrev tp i < protoDarts tp ∧
    protoTau tp i < protoDarts tp := by
  cases tp with
  | Z12 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1
    have h7 := ((Bool.and_eq_true _ _).mp h8).1
    have h6 := ((Bool.and_eq_true _ _).mp h7).1
    have h5 := ((Bool.and_eq_true _ _).mp h6).1
    have h4 := ((Bool.and_eq_true _ _).mp h5).1
    have h3 := ((Bool.and_eq_true _ _).mp h4).1
    have h2 := (Bool.and_eq_true _ _).mp h3
    have h1 := (Bool.and_eq_true _ _).mp h2.1
    exact ⟨of_decide_eq_true h1.1, of_decide_eq_true h1.2, of_decide_eq_true h2.2⟩
  | Z14 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z14_tables_valid hi)).1
    have h7 := ((Bool.and_eq_true _ _).mp h8).1
    have h6 := ((Bool.and_eq_true _ _).mp h7).1
    have h5 := ((Bool.and_eq_true _ _).mp h6).1
    have h4 := ((Bool.and_eq_true _ _).mp h5).1
    have h3 := ((Bool.and_eq_true _ _).mp h4).1
    have h2 := (Bool.and_eq_true _ _).mp h3
    have h1 := (Bool.and_eq_true _ _).mp h2.1
    exact ⟨of_decide_eq_true h1.1, of_decide_eq_true h1.2, of_decide_eq_true h2.2⟩

theorem proto_invs (tp : FoamCellType) (i : Nat) (hi : i < protoDarts tp) :
    protoPrev tp (protoNext tp i) = i ∧
    protoNext tp (protoPrev tp i) = i ∧
    protoTau tp (protoTau tp i) = i := by
  cases tp with
  | Z12 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1
    have h7 := ((Bool.and_eq_true _ _).mp h8).1
    have h6 := ((Bool.and_eq_true _ _).mp h7).1
    have h5 := (Bool.and_eq_true _ _).mp h6
    have h4 := (Bool.and_eq_true _ _).mp h5.1
    have h3 := (Bool.and_eq_true _ _).mp h4.1
    exact ⟨beq_iff_eq.mp h3.2, beq_iff_eq.mp h4.2, beq_iff_eq.mp h5.2⟩
  | Z14 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z14_tables_valid hi)).1
    have h7 := ((Bool.and_eq_true _ _).mp h8).1
    have h6 := ((Bool.and_eq_true _ _).mp h7).1
    have h5 := (Bool.and_eq_true _ _).mp h6
    have h4 := (Bool.and_eq_true _ _).mp h5.1
    have h3 := (Bool.and_eq_true _ _).mp h4.1
    exact ⟨beq_iff_eq.mp h3.2, beq_iff_eq.mp h4.2, beq_iff_eq.mp h5.2⟩

def protoNextFin (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) :=
  ⟨protoNext tp i.val, (proto_bounds tp i.val i.isLt).1⟩

def protoPrevFin (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) :=
  ⟨protoPrev tp i.val, (proto_bounds tp i.val i.isLt).2.1⟩

def protoTauFin (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) :=
  ⟨protoTau tp i.val, (proto_bounds tp i.val i.isLt).2.2⟩

abbrev CellDart {C : Type} (cellTypeOf : C → FoamCellType) : Type :=
  (c : C) × Fin (protoDarts (cellTypeOf c))

theorem cellDart_ext_same {C : Type} {cellTypeOf : C → FoamCellType} {c : C}
    {i j : Fin (protoDarts (cellTypeOf c))} (h : i.val = j.val) :
    (⟨c, i⟩ : CellDart cellTypeOf) = ⟨c, j⟩ := by
  have : i = j := Fin.ext h
  subst this; rfl

theorem cellDart_ext {C : Type} {cellTypeOf : C → FoamCellType}
    {c1 c2 : C} {i1 : Fin (protoDarts (cellTypeOf c1))} {i2 : Fin (protoDarts (cellTypeOf c2))}
    (hc : c1 = c2) (hv : i1.val = i2.val) :
    (⟨c1, i1⟩ : CellDart cellTypeOf) = ⟨c2, i2⟩ := by
  subst hc; exact cellDart_ext_same hv

structure CellCompleteFoam (C : Type) where
  cellTypeOf : C → FoamCellType
  sigma : CellDart cellTypeOf → CellDart cellTypeOf
  sigma_invol : ∀ d, sigma (sigma d) = d
  sigma_ne_self : ∀ d, sigma d ≠ d
  sigma_ne_tau : ∀ d, sigma d ≠ ⟨d.1, protoTauFin (cellTypeOf d.1) d.2⟩
  sigma_rev_next : ∀ d,
    sigma ⟨d.1, protoNextFin (cellTypeOf d.1) d.2⟩ =
    ⟨(sigma d).1, protoPrevFin (cellTypeOf (sigma d).1) (sigma d).2⟩
  sigma_deg : ∀ d,
    protoDeg (cellTypeOf (sigma d).1) (sigma d).2.val =
    protoDeg (cellTypeOf d.1) d.2.val
  edge_3cycle : ∀ d,
    let s1 := sigma d
    let t1 : CellDart cellTypeOf := ⟨s1.1, protoTauFin (cellTypeOf s1.1) s1.2⟩
    let s2 := sigma t1
    let t2 : CellDart cellTypeOf := ⟨s2.1, protoTauFin (cellTypeOf s2.1) s2.2⟩
    let s3 := sigma t2
    (⟨s3.1, protoTauFin (cellTypeOf s3.1) s3.2⟩ : CellDart cellTypeOf) = d

namespace CellCompleteFoam

variable {C : Type} (M : CellCompleteFoam C)

abbrev Dart := CellDart M.cellTypeOf

def nextD (d : M.Dart) : M.Dart := ⟨d.1, protoNextFin (M.cellTypeOf d.1) d.2⟩
def prevD (d : M.Dart) : M.Dart := ⟨d.1, protoPrevFin (M.cellTypeOf d.1) d.2⟩
def tau (d : M.Dart) : M.Dart := ⟨d.1, protoTauFin (M.cellTypeOf d.1) d.2⟩

def nextN : Nat → M.Dart → M.Dart
  | 0, d => d
  | k + 1, d => M.nextD (nextN k d)

theorem hex_vlink_aux : ∀ d : M.Dart, protoDeg (M.cellTypeOf d.1) d.2.val = 6 →
    M.tau (M.prevD (M.tau d)) = M.nextD (M.tau (M.nextD d)) := by
  rintro ⟨c, i⟩ hd
  let iv : Nat := i.val
  cases htp : M.cellTypeOf c with
  | Z12 =>
    have hi : iv < 60 := Eq.mp (congrArg (fun tp => iv < protoDarts tp) htp) i.isLt
    have h5 := z12_deg_eq_5 iv hi
    have hd' : protoDeg .Z12 iv = 6 := Eq.mp (congrArg (fun tp => protoDeg tp iv = 6) htp) hd
    cases (h5.symm.trans hd')
  | Z14 =>
    have hi : iv < 72 := Eq.mp (congrArg (fun tp => iv < protoDarts tp) htp) i.isLt
    have hd' : protoDeg .Z14 iv = 6 := Eq.mp (congrArg (fun tp => protoDeg tp iv = 6) htp) hd
    have hp := all_range_spec z14_hex_identities_bool hi
    rw [hd'] at hp
    have hp' : (protoTwinDeg .Z14 iv == 5 &&
        protoTau .Z14 (protoPrev .Z14 (protoTau .Z14 iv)) == protoNext .Z14 (protoTau .Z14 (protoNext .Z14 iv)) &&
        protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 iv))))) == iv &&
        waistClassOf .Z14 (protoPrev .Z14 (protoTau .Z14 iv)) == .wM1) = true := hp
    have h1 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp hp').1).1).2
    apply cellDart_ext_same
    change protoTau (M.cellTypeOf c) (protoPrev (M.cellTypeOf c) (protoTau (M.cellTypeOf c) iv)) =
      protoNext (M.cellTypeOf c) (protoTau (M.cellTypeOf c) (protoNext (M.cellTypeOf c) iv))
    rw [htp]
    exact beq_iff_eq.mp h1

def toSimpleFoamMap : SimpleFoamMap M.Dart where
  cellType d := M.cellTypeOf d.1
  localDart d := d.2.val
  local_lt d := d.2.isLt
  nextD := M.nextD
  prevD := M.prevD
  tau := M.tau
  next_type _ := rfl
  prev_type _ := rfl
  tau_type _ := rfl
  next_local _ := rfl
  prev_local _ := rfl
  tau_local _ := rfl
  next_prev := fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).2.1
  prev_next := fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).1
  tau_invol := fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).2.2
  hex_vlink := M.hex_vlink_aux
  sigma := M.sigma
  sigma_invol := M.sigma_invol
  sigma_ne_self := M.sigma_ne_self
  sigma_ne_tau := M.sigma_ne_tau
  sigma_rev_next := M.sigma_rev_next
  sigma_deg := M.sigma_deg
  edge_3cycle := M.edge_3cycle

def IsolatedZ12 : Prop := M.toSimpleFoamMap.IsolatedZ12
def MeridionalHexWaist : Prop := M.toSimpleFoamMap.MeridionalHexWaist

theorem nextD_hex_cyc6 (d : M.Dart) (hd : protoDeg (M.cellTypeOf d.1) d.2.val = 6) :
    M.nextD (M.nextD (M.nextD (M.nextD (M.nextD (M.nextD d))))) = d := by
  rcases d with ⟨c, i⟩
  cases htp : M.cellTypeOf c with
  | Z12 =>
    have hi : i.val < 60 := by simpa [htp, protoDarts] using i.isLt
    have h5 := z12_deg_eq_5 i.val hi
    have hd' : protoDeg .Z12 i.val = 6 := by simpa [htp] using hd
    omega
  | Z14 =>
    have hi : i.val < 72 := by simpa [htp, protoDarts] using i.isLt
    have hd' : protoDeg .Z14 i.val = 6 := by simpa [htp] using hd
    have hp := all_range_spec z14_hex_identities_bool hi
    simp [hd'] at hp
    apply cellDart_ext_same
    simp only [nextD, protoNextFin, htp]
    exact hp.1.2

/-! ### Part 2: `no_adj_z12_neighbors`, Exact `90°` Antipodal Screw Lock, and Unconditional `n14 = 3 * n12` -/

theorem no_adj_z12_neighbors (hIso : M.IsolatedZ12) (u : M.Dart) :
    ¬ (M.cellTypeOf (M.sigma u).1 = .Z12 ∧ M.cellTypeOf (M.sigma (M.tau u)).1 = .Z12) := by
  intro ⟨h1, h2⟩
  have hx : M.toSimpleFoamMap.cellType (M.tau (M.sigma u)) = .Z12 := by
    simpa [toSimpleFoamMap, tau] using h1
  have h14 : M.cellTypeOf (M.sigma (M.tau (M.sigma u))).1 = .Z14 := by
    simpa [toSimpleFoamMap] using hIso (M.tau (M.sigma u)) hx
  have hsw : M.sigma (M.tau (M.sigma u)) = M.tau (M.sigma (M.tau u)) :=
    M.toSimpleFoamMap.edge_3cycle_swap u
  have h14' : M.cellTypeOf (M.sigma (M.tau (M.sigma u))).1 = .Z14 := h14
  rw [hsw] at h14'
  have h14'' : M.cellTypeOf (M.sigma (M.tau u)).1 = .Z14 := h14'
  rw [h2] at h14''
  cases h14''

def z14NextFin (i : Fin 72) : Fin 72 := protoNextFin .Z14 i
def z14PrevFin (i : Fin 72) : Fin 72 := protoPrevFin .Z14 i
def z14TauFin (i : Fin 72) : Fin 72 := protoTauFin .Z14 i

def mkZ14 (c : C) (htp : M.cellTypeOf c = .Z14) (i : Fin 72) : M.Dart :=
  ⟨c, ⟨i.val, by rw [htp]; exact i.isLt⟩⟩

theorem mkZ14_next (c : C) (htp : M.cellTypeOf c = .Z14) (i : Fin 72) :
    M.nextD (M.mkZ14 c htp i) = M.mkZ14 c htp (z14NextFin i) :=
  cellDart_ext_same (by simp [mkZ14, z14NextFin, protoNextFin, htp])

theorem mkZ14_tau (c : C) (htp : M.cellTypeOf c = .Z14) (i : Fin 72) :
    M.tau (M.mkZ14 c htp i) = M.mkZ14 c htp (z14TauFin i) :=
  cellDart_ext_same (by simp [mkZ14, z14TauFin, protoTauFin, htp])

theorem sigma_next_cellType (d : M.Dart) :
    M.cellTypeOf (M.sigma (M.nextD d)).1 = M.cellTypeOf (M.sigma d).1 :=
  M.toSimpleFoamMap.sigma_next_type d

theorem sigma_type_const_on_pent (c : C) (htp : M.cellTypeOf c = .Z14)
    (a b : Fin 72) (hface : onSameFaceZ14 a.val b.val = true) :
    M.cellTypeOf (M.sigma (M.mkZ14 c htp b)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a)).1 := by
  let a1 := z14NextFin a
  let a2 := z14NextFin a1
  let a3 := z14NextFin a2
  let a4 := z14NextFin a3
  let a5 := z14NextFin a4
  have hn1 : M.cellTypeOf (M.sigma (M.mkZ14 c htp a1)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a)).1 := by
    rw [← M.mkZ14_next c htp a]; exact M.sigma_next_cellType _
  have hn2 : M.cellTypeOf (M.sigma (M.mkZ14 c htp a2)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a1)).1 := by
    rw [← M.mkZ14_next c htp a1]; exact M.sigma_next_cellType _
  have hn3 : M.cellTypeOf (M.sigma (M.mkZ14 c htp a3)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a2)).1 := by
    rw [← M.mkZ14_next c htp a2]; exact M.sigma_next_cellType _
  have hn4 : M.cellTypeOf (M.sigma (M.mkZ14 c htp a4)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a3)).1 := by
    rw [← M.mkZ14_next c htp a3]; exact M.sigma_next_cellType _
  have hn5 : M.cellTypeOf (M.sigma (M.mkZ14 c htp a5)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp a4)).1 := by
    rw [← M.mkZ14_next c htp a4]; exact M.sigma_next_cellType _
  simp only [onSameFaceZ14, Bool.or_eq_true, beq_iff_eq] at hface
  rcases hface with ((((h0 | h1) | h2) | h3) | h4) | h5
  · have : b = a := Fin.ext h0; subst this; rfl
  · have : b = a1 := Fin.ext h1; subst this; exact hn1
  · have : b = a2 := Fin.ext h2; subst this; exact hn2.trans hn1
  · have : b = a3 := Fin.ext h3; subst this; exact hn3.trans (hn2.trans hn1)
  · have : b = a4 := Fin.ext h4; subst this; exact hn4.trans (hn3.trans (hn2.trans hn1))
  · have : b = a5 := Fin.ext h5; subst this; exact hn5.trans (hn4.trans (hn3.trans (hn2.trans hn1)))

theorem waistClass_eq_wZ12_iff (d : M.Dart) :
    M.toSimpleFoamMap.waistClass d = .wZ12 ↔ M.cellTypeOf d.1 = .Z12 := by
  constructor
  · intro h
    cases htp : M.cellTypeOf d.1 with
    | Z12 => rfl
    | Z14 =>
      have h' : waistClassOf .Z14 d.2.val = .wZ12 := by
        simpa [SimpleFoamMap.waistClass, toSimpleFoamMap, htp] using h
      exact absurd h' (waistClassOf_Z14_ne_wZ12 _)
  · intro h
    simp [SimpleFoamMap.waistClass, toSimpleFoamMap, waistClassOf, h]

theorem z14_hex_waist_3cases (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (c : C) (htp : M.cellTypeOf c = .Z14) (a : Fin 72) (ha : protoDeg .Z14 a.val = 6) :
    let d0 := M.mkZ14 c htp a
    let w (k : Nat) : FoamCellType := M.cellTypeOf (M.sigma (M.tau (M.nextN k d0))).1
    (w 0 = .Z12 ∧ w 1 = .Z14 ∧ w 2 = .Z14 ∧ w 3 = .Z12 ∧ w 4 = .Z14 ∧ w 5 = .Z14) ∨
    (w 0 = .Z14 ∧ w 1 = .Z12 ∧ w 2 = .Z14 ∧ w 3 = .Z14 ∧ w 4 = .Z12 ∧ w 5 = .Z14) ∨
    (w 0 = .Z14 ∧ w 1 = .Z14 ∧ w 2 = .Z12 ∧ w 3 = .Z14 ∧ w 4 = .Z14 ∧ w 5 = .Z12) := by
  intro d0 w
  have ha' : M.toSimpleFoamMap.dartDeg d0 = 6 := by
    simp [SimpleFoamMap.dartDeg, toSimpleFoamMap, d0, mkZ14, htp, ha]
  have hcyc : M.toSimpleFoamMap.nextD (M.toSimpleFoamMap.nextD (M.toSimpleFoamMap.nextD
      (M.toSimpleFoamMap.nextD (M.toSimpleFoamMap.nextD (M.toSimpleFoamMap.nextD d0))))) = d0 :=
    M.nextD_hex_cyc6 d0 (by simpa [d0, mkZ14, htp] using ha)
  have hbelt := M.toSimpleFoamMap.unique_hex_waist_belt_A15 hIso hMer ha' hcyc
  have wc_Z12 (d : M.Dart) : M.toSimpleFoamMap.waistClass d = .wZ12 → M.cellTypeOf d.1 = .Z12 :=
    (M.waistClass_eq_wZ12_iff d).mp
  have wc_Z14 (d : M.Dart) (h : M.toSimpleFoamMap.waistClass d = .wM1 ∨ M.toSimpleFoamMap.waistClass d = .wM2) :
      M.cellTypeOf d.1 = .Z14 := by
    cases htp2 : M.cellTypeOf d.1 with
    | Z14 => rfl
    | Z12 =>
      have : M.toSimpleFoamMap.waistClass d = .wZ12 := (M.waistClass_eq_wZ12_iff d).mpr htp2
      rcases h with h1 | h2 <;> rw [this] at * <;> cases ‹_›
  simp only [isA15BeltTuple, Bool.or_eq_true, beq_iff_eq, List.cons.injEq, and_true] at hbelt
  rcases hbelt with (⟨s0, s1, s2, s3, s4, s5⟩ | ⟨s0, s1, s2, s3, s4, s5⟩) | ⟨s0, s1, s2, s3, s4, s5⟩
  · left
    exact ⟨wc_Z12 _ s0, wc_Z14 _ (Or.inl s1), wc_Z14 _ (Or.inr s2),
           wc_Z12 _ s3, wc_Z14 _ (Or.inl s4), wc_Z14 _ (Or.inr s5)⟩
  · right; right
    exact ⟨wc_Z14 _ (Or.inl s0), wc_Z14 _ (Or.inr s1), wc_Z12 _ s2,
           wc_Z14 _ (Or.inl s3), wc_Z14 _ (Or.inr s4), wc_Z12 _ s5⟩
  · right; left
    exact ⟨wc_Z14 _ (Or.inr s0), wc_Z12 _ s1, wc_Z14 _ (Or.inl s2),
           wc_Z14 _ (Or.inr s3), wc_Z12 _ s4, wc_Z14 _ (Or.inl s5)⟩

theorem z14_touching_pent_not_both_z12 (hIso : M.IsolatedZ12)
    (c : C) (htp : M.cellTypeOf c = .Z14) (p1 p2 : Fin 72)
    (htouch : onSameFaceZ14 p2.val (protoTau .Z14 (protoNext .Z14 (protoNext .Z14 p1.val))) = true ∨
              onSameFaceZ14 p2.val (protoTau .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 p1.val)))) = true)
    (hz1 : M.cellTypeOf (M.sigma (M.mkZ14 c htp p1)).1 = .Z12) :
    M.cellTypeOf (M.sigma (M.mkZ14 c htp p2)).1 ≠ .Z12 := by
  intro hz2
  let q1 := z14NextFin p1
  let q2 := z14NextFin q1
  let q3 := z14NextFin q2
  have hn1 : M.cellTypeOf (M.sigma (M.mkZ14 c htp q1)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp p1)).1 := by
    rw [← M.mkZ14_next c htp p1]; exact M.sigma_next_cellType _
  have hn2 : M.cellTypeOf (M.sigma (M.mkZ14 c htp q2)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp q1)).1 := by
    rw [← M.mkZ14_next c htp q1]; exact M.sigma_next_cellType _
  have hn3 : M.cellTypeOf (M.sigma (M.mkZ14 c htp q3)).1 = M.cellTypeOf (M.sigma (M.mkZ14 c htp q2)).1 := by
    rw [← M.mkZ14_next c htp q2]; exact M.sigma_next_cellType _
  rcases htouch with hA | hB
  · have hu1 : M.cellTypeOf (M.sigma (M.mkZ14 c htp q2)).1 = .Z12 := (hn2.trans hn1).trans hz1
    have hu2 : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp q2))).1 = .Z12 := by
      rw [M.mkZ14_tau c htp q2]
      exact (M.sigma_type_const_on_pent c htp p2 (z14TauFin q2) hA).trans hz2
    exact M.no_adj_z12_neighbors hIso (M.mkZ14 c htp q2) ⟨hu1, hu2⟩
  · have hu1 : M.cellTypeOf (M.sigma (M.mkZ14 c htp q3)).1 = .Z12 := (hn3.trans (hn2.trans hn1)).trans hz1
    have hu2 : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp q3))).1 = .Z12 := by
      rw [M.mkZ14_tau c htp q3]
      exact (M.sigma_type_const_on_pent c htp p2 (z14TauFin q3) hB).trans hz2
    exact M.no_adj_z12_neighbors hIso (M.mkZ14 c htp q3) ⟨hu1, hu2⟩

theorem z14AntiFreeDart_lt (a : Nat) : z14AntiFreeDart a < 72 := by
  unfold z14AntiFreeDart
  split <;> omega

/-- **MAIN THEOREM 1 (`antipodal_hex_screw90_forced`, closing `V5A-1`):**
    Fixing waist slot `a` of one hexagon of a `Z14` cell to `Z12` uniquely forces the
    antipodal hexagon's `Z12` slots to the exact `90°`-rotated `4_2`-screw pair `h` and `next^3 h`. -/
theorem antipodal_hex_screw90_forced (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (c : C) (htp : M.cellTypeOf c = .Z14) (a : Fin 72) (ha : protoDeg .Z14 a.val = 6)
    (hZ12 : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp a))).1 = .Z12) :
    let h : Fin 72 := ⟨z14AntiFreeDart a.val, z14AntiFreeDart_lt a.val⟩
    let dH := M.mkZ14 c htp h
    M.cellTypeOf (M.sigma (M.tau dH)).1 = .Z12 ∧
    M.cellTypeOf (M.sigma (M.tau (M.nextN 1 dH))).1 = .Z14 ∧
    M.cellTypeOf (M.sigma (M.tau (M.nextN 2 dH))).1 = .Z14 ∧
    M.cellTypeOf (M.sigma (M.tau (M.nextN 3 dH))).1 = .Z12 ∧
    M.cellTypeOf (M.sigma (M.tau (M.nextN 4 dH))).1 = .Z14 ∧
    M.cellTypeOf (M.sigma (M.tau (M.nextN 5 dH))).1 = .Z14 := by
  have hp := all_range_spec z14_antipodal_4_blocked_bool a.isLt
  simp only [ha, beq_self_eq_true, ↓reduceIte, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hp
  intro h dH
  have hh_deg : protoDeg .Z14 h.val = 6 := hp.1.1.1.1
  have htop := M.z14_hex_waist_3cases hIso hMer c htp a ha
  have hZ12_3 : M.cellTypeOf (M.sigma (M.tau (M.nextN 3 (M.mkZ14 c htp a)))).1 = .Z12 := by
    rcases htop with h0 | h1 | h2
    · exact h0.2.2.2.1
    · have h0' : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp a))).1 = .Z14 := h1.1
      rw [hZ12] at h0'; cases h0'
    · have h0' : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp a))).1 = .Z14 := h2.1
      rw [hZ12] at h0'; cases h0'
  let ta0 : Fin 72 := z14TauFin a
  let ta3 : Fin 72 := z14TauFin (z14NextFin (z14NextFin (z14NextFin a)))
  have hta0 : M.cellTypeOf (M.sigma (M.mkZ14 c htp ta0)).1 = .Z12 := by
    rw [← M.mkZ14_tau c htp a]; exact hZ12
  have hta3 : M.cellTypeOf (M.sigma (M.mkZ14 c htp ta3)).1 = .Z12 := by
    have heq : M.tau (M.nextN 3 (M.mkZ14 c htp a)) = M.mkZ14 c htp ta3 := by
      dsimp only [nextN, ta3]
      rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]
    rw [← heq]; exact hZ12_3
  let h1f : Fin 72 := z14NextFin h
  let h2f : Fin 72 := z14NextFin h1f
  have hnot1 : M.cellTypeOf (M.sigma (M.tau (M.nextN 1 dH))).1 ≠ .Z12 := by
    have htouch1 := hp.1.1.1.2
    have heq1 : M.tau (M.nextN 1 dH) = M.mkZ14 c htp (z14TauFin h1f) := by
      dsimp only [dH, h1f, nextN]
      rw [M.mkZ14_next, M.mkZ14_tau]
    rw [heq1]
    rcases htouch1 with ht0 | ht3
    · exact M.z14_touching_pent_not_both_z12 hIso c htp ta0 (z14TauFin h1f) ht0 hta0
    · exact M.z14_touching_pent_not_both_z12 hIso c htp ta3 (z14TauFin h1f) ht3 hta3
  have hnot2 : M.cellTypeOf (M.sigma (M.tau (M.nextN 2 dH))).1 ≠ .Z12 := by
    have htouch2 := hp.1.1.2
    have heq2 : M.tau (M.nextN 2 dH) = M.mkZ14 c htp (z14TauFin h2f) := by
      dsimp only [dH, h2f, h1f, nextN]
      rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]
    rw [heq2]
    rcases htouch2 with ht0 | ht3
    · exact M.z14_touching_pent_not_both_z12 hIso c htp ta0 (z14TauFin h2f) ht0 hta0
    · exact M.z14_touching_pent_not_both_z12 hIso c htp ta3 (z14TauFin h2f) ht3 hta3
  have hbot := M.z14_hex_waist_3cases hIso hMer c htp h hh_deg
  rcases hbot with hb0 | hb1 | hb2
  · exact hb0
  · exact absurd hb1.2.1 hnot1
  · exact absurd hb2.2.2.1 hnot2

def z14DartPentSlot (i : Nat) : Nat :=
  if i < 6 then 12
  else if i < 11 then 0
  else if i < 16 then 1
  else if i < 21 then 2
  else if i < 26 then 3
  else if i < 31 then 4
  else if i < 36 then 5
  else if i < 41 then 6
  else if i < 46 then 11
  else if i < 51 then 10
  else if i < 56 then 9
  else if i < 61 then 8
  else if i < 66 then 7
  else 12

def z14SlotBaseDart (s : Nat) : Nat :=
  match s with
  | 0 => 6 | 1 => 11 | 2 => 16 | 3 => 21 | 4 => 26 | 5 => 31
  | 6 => 38 | 7 => 63 | 8 => 58 | 9 => 53 | 10 => 48 | 11 => 43
  | _ => 0

theorem z14SlotBaseDart_lt (s : Nat) : z14SlotBaseDart s < 72 := by
  unfold z14SlotBaseDart
  split <;> omega

theorem z14_slot_face_membership_bool :
    (List.range 72).all (fun i =>
      let s := z14DartPentSlot i
      if s < 12 then onSameFaceZ14 (z14SlotBaseDart s) i
      else protoDeg .Z14 i == 6) = true := by
  decide

theorem z14_slot_counts_20 (kTop kBot : Fin 3) :
    ((List.finRange 72).filter (fun i =>
      let s := z14DartPentSlot i.val
      (s == kTop.val || s == kTop.val + 3 || s == kBot.val + 6 || s == kBot.val + 9))).length = 20 := by
  revert kTop kBot
  decide

/-- **MAIN THEOREM 2 (`z14_exact_20_z12_darts`):**
    Every `Z14` cell in any `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist`
    has **EXACTLY `20`** darts (4 pentagons) mated to `Z12` cells! -/
theorem z14_exact_20_z12_darts (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (c : C) (htp : M.cellTypeOf c = .Z14) :
    ((List.finRange 72).filter (fun i =>
      M.cellTypeOf (M.sigma (M.mkZ14 c htp i)).1 == .Z12)).length = 20 := by
  have htop := M.z14_hex_waist_3cases hIso hMer c htp ⟨0, by decide⟩ (by decide)
  have hbot := M.z14_hex_waist_3cases hIso hMer c htp ⟨66, by decide⟩ (by decide)
  have get_top : ∃ kTop : Fin 3,
      ∀ s : Fin 6, (M.cellTypeOf (M.sigma (M.mkZ14 c htp ⟨z14SlotBaseDart s.val, z14SlotBaseDart_lt s.val⟩)).1 == .Z12) =
      (s.val == kTop.val || s.val == kTop.val + 3) := by
    have hiter : ∀ (s : Fin 6),
        M.tau (M.nextN s.val (M.mkZ14 c htp ⟨0, by decide⟩)) =
        M.mkZ14 c htp ⟨z14SlotBaseDart s.val, z14SlotBaseDart_lt s.val⟩ := by
      rintro ⟨sv, slt⟩
      match sv with
      | 0 => dsimp only [nextN]; rw [M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 1 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 2 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 3 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 4 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 5 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
    rcases htop with ⟨t0, t1, t2, t3, t4, t5⟩ | ⟨t0, t1, t2, t3, t4, t5⟩ | ⟨t0, t1, t2, t3, t4, t5⟩
    · refine ⟨⟨0, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
    · refine ⟨⟨1, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
    · refine ⟨⟨2, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
  have get_bot : ∃ kBot : Fin 3,
      ∀ s : Fin 6, (M.cellTypeOf (M.sigma (M.mkZ14 c htp ⟨z14SlotBaseDart (s.val + 6), z14SlotBaseDart_lt (s.val + 6)⟩)).1 == .Z12) =
      (s.val == kBot.val || s.val == kBot.val + 3) := by
    have hiter : ∀ (s : Fin 6),
        M.tau (M.nextN s.val (M.mkZ14 c htp ⟨66, by decide⟩)) =
        M.mkZ14 c htp ⟨z14SlotBaseDart (s.val + 6), z14SlotBaseDart_lt (s.val + 6)⟩ := by
      rintro ⟨sv, slt⟩
      match sv with
      | 0 => dsimp only [nextN]; rw [M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 1 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 2 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 3 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 4 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
      | 5 => dsimp only [nextN]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]; exact cellDart_ext_same rfl
    rcases hbot with ⟨t0, t1, t2, t3, t4, t5⟩ | ⟨t0, t1, t2, t3, t4, t5⟩ | ⟨t0, t1, t2, t3, t4, t5⟩
    · refine ⟨⟨0, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
    · refine ⟨⟨1, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
    · refine ⟨⟨2, by decide⟩, fun ⟨sv, slt⟩ => ?_⟩
      dsimp only at t0 t1 t2 t3 t4 t5
      rw [← hiter ⟨sv, slt⟩]; dsimp only
      match sv with
      | 0 => rw [t0]; rfl | 1 => rw [t1]; rfl | 2 => rw [t2]; rfl
      | 3 => rw [t3]; rfl | 4 => rw [t4]; rfl | 5 => rw [t5]; rfl
  rcases get_top with ⟨kTop, hkTop⟩
  rcases get_bot with ⟨kBot, hkBot⟩
  have hpred : ∀ i : Fin 72,
      (M.cellTypeOf (M.sigma (M.mkZ14 c htp i)).1 == .Z12) =
      (let s := z14DartPentSlot i.val
       s == kTop.val || s == kTop.val + 3 || s == kBot.val + 6 || s == kBot.val + 9) := by
    intro i
    have hmem := all_range_spec z14_slot_face_membership_bool i.isLt
    by_cases hs12 : z14DartPentSlot i.val < 12
    · simp only [hs12, ↓reduceIte] at hmem
      by_cases hs6 : z14DartPentSlot i.val < 6
      · let s : Fin 6 := ⟨z14DartPentSlot i.val, hs6⟩
        have hsame := M.sigma_type_const_on_pent c htp ⟨z14SlotBaseDart s.val, z14SlotBaseDart_lt s.val⟩ i hmem
        rw [hsame, hkTop s]
        have hf6 : (z14DartPentSlot i.val == kBot.val + 6) = false := beq_false_of_ne (by omega)
        have hf9 : (z14DartPentSlot i.val == kBot.val + 9) = false := beq_false_of_ne (by omega)
        dsimp only; rw [hf6, hf9]; simp [s]
      · let s : Fin 6 := ⟨z14DartPentSlot i.val - 6, by omega⟩
        have hseq : s.val + 6 = z14DartPentSlot i.val := by dsimp only [s]; omega
        have hsame := M.sigma_type_const_on_pent c htp ⟨z14SlotBaseDart (s.val + 6), z14SlotBaseDart_lt (s.val + 6)⟩ i (by simpa [hseq] using hmem)
        rw [hsame, hkBot s]
        have hf0 : (z14DartPentSlot i.val == kTop.val) = false := beq_false_of_ne (by omega)
        have hf3 : (z14DartPentSlot i.val == kTop.val + 3) = false := beq_false_of_ne (by omega)
        have heq6 : (z14DartPentSlot i.val == kBot.val + 6) = (s.val == kBot.val) := by
          cases h : (s.val == kBot.val)
          · exact beq_false_of_ne (by have := ne_of_beq_false h; omega)
          · exact beq_iff_eq.mpr (by have := eq_of_beq h; omega)
        have heq9 : (z14DartPentSlot i.val == kBot.val + 9) = (s.val == kBot.val + 3) := by
          cases h : (s.val == kBot.val + 3)
          · exact beq_false_of_ne (by have := ne_of_beq_false h; omega)
          · exact beq_iff_eq.mpr (by have := eq_of_beq h; omega)
        dsimp only; rw [hf0, hf3, heq6, heq9]; simp
    · simp only [hs12, ↓reduceIte, beq_iff_eq] at hmem
      have hdeg_s : M.toSimpleFoamMap.dartDeg (M.sigma (M.mkZ14 c htp i)) = 6 := by
        simp only [SimpleFoamMap.dartDeg, toSimpleFoamMap, M.sigma_deg]
        simpa [mkZ14, htp] using hmem
      have h14 : M.cellTypeOf (M.sigma (M.mkZ14 c htp i)).1 = .Z14 :=
        M.toSimpleFoamMap.hex_cell_is_Z14 hdeg_s
      have hf0 : (z14DartPentSlot i.val == kTop.val) = false := beq_false_of_ne (by omega)
      have hf3 : (z14DartPentSlot i.val == kTop.val + 3) = false := beq_false_of_ne (by omega)
      have hf6 : (z14DartPentSlot i.val == kBot.val + 6) = false := beq_false_of_ne (by omega)
      have hf9 : (z14DartPentSlot i.val == kBot.val + 9) = false := beq_false_of_ne (by omega)
      dsimp only; rw [h14, hf0, hf3, hf6, hf9]; rfl
  have hfun : (fun i : Fin 72 => M.cellTypeOf (M.sigma (M.mkZ14 c htp i)).1 == .Z12) =
      (fun i : Fin 72 => let s := z14DartPentSlot i.val
        s == kTop.val || s == kTop.val + 3 || s == kBot.val + 6 || s == kBot.val + 9) :=
    funext hpred
  rw [hfun]
  exact z14_slot_counts_20 kTop kBot

theorem nodup_map_of_inj {α β : Type} {f : α → β} {l : List α}
    (hinj : ∀ a b, f a = f b → a = b) (hnd : l.Nodup) : (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons a as ih =>
    rcases List.nodup_cons.mp hnd with ⟨ha, hnd_as⟩
    refine List.nodup_cons.mpr ⟨?_, ih hnd_as⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
    exact ha (hinj b a hfb ▸ hb)

theorem involution_list_counts_equal {α : Type} [DecidableEq α]
    (l : List α) (hnd : l.Nodup) (σ : α → α)
    (hinv : ∀ x, σ (σ x) = x) (hmem : ∀ x, x ∈ l) (p : α → Bool) :
    (l.filter p).length = (l.filter (fun x => p (σ x))).length := by
  let lA := l.filter p
  let lB := l.filter (fun x => p (σ x))
  have hndA : lA.Nodup := hnd.filter _
  have hndB : lB.Nodup := hnd.filter _
  have hinj : ∀ a b, σ a = σ b → a = b := fun a b hab => by
    have := congrArg σ hab; simpa [hinv] using this
  have hndMap : (lA.map σ).Nodup := nodup_map_of_inj hinj hndA
  have hiff : ∀ x, x ∈ lA.map σ ↔ x ∈ lB := by
    intro x
    constructor
    · intro hx
      rcases List.mem_map.mp hx with ⟨a, ha, rfl⟩
      have hpa : p a = true := (List.mem_filter.mp ha).2
      exact List.mem_filter.mpr ⟨hmem (σ a), by simpa [hinv] using hpa⟩
    · intro hx
      have hpx : p (σ x) = true := (List.mem_filter.mp hx).2
      exact List.mem_map.mpr ⟨σ x, List.mem_filter.mpr ⟨hmem (σ x), hpx⟩, hinv x⟩
  have hlen := SimpleFoamMap.nodup_length_eq_of_mem_iff hndMap hndB hiff
  simpa [List.length_map] using hlen

def allDarts {N : Nat} (M : CellCompleteFoam (Fin N)) : List M.Dart :=
  (List.finRange N).flatMap (fun c => (List.finRange (protoDarts (M.cellTypeOf c))).map (fun i => ⟨c, i⟩))

theorem mem_allDarts {N : Nat} (M : CellCompleteFoam (Fin N)) (d : M.Dart) :
    d ∈ M.allDarts := by
  rcases d with ⟨c, i⟩
  unfold allDarts
  exact List.mem_flatMap.mpr ⟨c, List.mem_finRange c, List.mem_map.mpr ⟨i, List.mem_finRange i, rfl⟩⟩

theorem nodup_flatMap_sigma {α : Type} {β : α → Type}
    (l : List α) (hl : l.Nodup) (f : (a : α) → List (β a))
    (hf : ∀ a, (f a).Nodup) :
    (l.flatMap (fun a => (f a).map (fun b => (⟨a, b⟩ : (x : α) × β x)))).Nodup := by
  induction l with
  | nil => simp
  | cons a as ih =>
    rcases List.nodup_cons.mp hl with ⟨ha_not, hnd_as⟩
    simp only [List.flatMap_cons]
    refine List.nodup_append.mpr ⟨?_, ih hnd_as, ?_⟩
    · exact nodup_map_of_inj (fun b1 b2 h => by cases h; rfl) (hf a)
    · intro x hx y hy hxy
      subst hxy
      rcases List.mem_map.mp hx with ⟨b, _, rfl⟩
      rcases List.mem_flatMap.mp hy with ⟨a', ha', hy'⟩
      rcases List.mem_map.mp hy' with ⟨b', _, heq⟩
      have : a = a' := congrArg Sigma.fst heq.symm
      exact ha_not (this ▸ ha')

theorem allDarts_nodup {N : Nat} (M : CellCompleteFoam (Fin N)) :
    M.allDarts.Nodup :=
  nodup_flatMap_sigma (List.finRange N) (List.nodup_finRange N)
    (fun c => List.finRange (protoDarts (M.cellTypeOf c)))
    (fun _ => List.nodup_finRange _)

theorem filter_flatMap_length {α β : Type} (l : List α) (f : α → List β) (p : β → Bool) :
    ((l.flatMap f).filter p).length = (l.map (fun a => ((f a).filter p).length)).sum := by
  induction l with
  | nil => simp
  | cons a as ih =>
    simp [List.flatMap_cons, List.filter_append, List.length_append, ih]

theorem sum_map_const_split {α : Type} (l : List α) (t : α → FoamCellType) (c12 c14 : Nat)
    (g : α → Nat) (h12 : ∀ a, t a = .Z12 → g a = c12) (h14 : ∀ a, t a = .Z14 → g a = c14) :
    (l.map g).sum =
      c12 * (l.filter (fun a => t a == .Z12)).length +
      c14 * (l.filter (fun a => t a == .Z14)).length := by
  induction l with
  | nil => simp
  | cons a as ih =>
    have hne1 : (FoamCellType.Z12 == FoamCellType.Z14) = false := rfl
    have hne2 : (FoamCellType.Z14 == FoamCellType.Z12) = false := rfl
    cases ht : t a with
    | Z12 =>
      have hg := h12 a ht
      simp only [List.map_cons, List.sum_cons, List.filter_cons, ht, beq_self_eq_true, hne1,
        Bool.false_eq_true, ↓reduceIte, List.length_cons, hg, ih]
      have hm : c12 * ((as.filter (fun x => t x == .Z12)).length + 1) =
                c12 * (as.filter (fun x => t x == .Z12)).length + c12 := Nat.mul_succ _ _
      omega
    | Z14 =>
      have hg := h14 a ht
      simp only [List.map_cons, List.sum_cons, List.filter_cons, ht, beq_self_eq_true, hne2,
        Bool.false_eq_true, ↓reduceIte, List.length_cons, hg, ih]
      have hm : c14 * ((as.filter (fun x => t x == .Z14)).length + 1) =
                c14 * (as.filter (fun x => t x == .Z14)).length + c14 := Nat.mul_succ _ _
      omega

theorem filter_const_true {α : Type} (l : List α) : l.filter (fun _ => true) = l := by
  induction l with | nil => rfl | cons a as ih => simp [ih]

theorem filter_const_false {α : Type} (l : List α) : l.filter (fun _ => false) = [] := by
  induction l with | nil => rfl | cons a as ih => simp [ih]

/-- **MAIN THEOREM 3 (`unconditional_finite_a15_stoichiometry`, CLOSES `V5A-1` COMPLETELY!):**
    In ANY finite `CellCompleteFoam (Fin N)` satisfying `IsolatedZ12` and `MeridionalHexWaist`,
    with ZERO extra stoichiometry hypotheses, `n14 = 3 * n12` and `N = 4 * n12`! -/
theorem unconditional_finite_a15_stoichiometry {N : Nat} (M : CellCompleteFoam (Fin N))
    (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist) :
    let n12 := ((List.finRange N).filter (fun c => M.cellTypeOf c == .Z12)).length
    let n14 := ((List.finRange N).filter (fun c => M.cellTypeOf c == .Z14)).length
    n14 = 3 * n12 ∧ N = 4 * n12 := by
  intro n12 n14
  have hcnt := involution_list_counts_equal M.allDarts M.allDarts_nodup M.sigma M.sigma_invol
    M.mem_allDarts (fun d => M.cellTypeOf d.1 == .Z12)
  have hLHS : (M.allDarts.filter (fun d => M.cellTypeOf d.1 == .Z12)).length = 60 * n12 := by
    unfold allDarts
    rw [filter_flatMap_length]
    have hsplit := sum_map_const_split (List.finRange N) M.cellTypeOf 60 0
      (fun c => (((List.finRange (protoDarts (M.cellTypeOf c))).map (fun i => (⟨c, i⟩ : M.Dart))).filter
        (fun d => M.cellTypeOf d.1 == .Z12)).length)
      (fun c hc => by
        rw [List.filter_map, List.length_map]
        have htr : ((fun d : M.Dart => M.cellTypeOf d.1 == .Z12) ∘ fun i => (⟨c, i⟩ : M.Dart)) = fun _ => true :=
          funext (fun _ => by simp [hc])
        rw [htr, filter_const_true, List.length_finRange, hc]; rfl)
      (fun c hc => by
        rw [List.filter_map, List.length_map]
        have hfl : ((fun d : M.Dart => M.cellTypeOf d.1 == .Z12) ∘ fun i => (⟨c, i⟩ : M.Dart)) = fun _ => false :=
          funext (fun _ => by simp [hc])
        rw [hfl, filter_const_false]; rfl)
    rw [hsplit]; omega
  have hRHS : (M.allDarts.filter (fun d => M.cellTypeOf (M.sigma d).1 == .Z12)).length = 20 * n14 := by
    unfold allDarts
    rw [filter_flatMap_length]
    have hsplit := sum_map_const_split (List.finRange N) M.cellTypeOf 0 20
      (fun c => (((List.finRange (protoDarts (M.cellTypeOf c))).map (fun i => (⟨c, i⟩ : M.Dart))).filter
        (fun d => M.cellTypeOf (M.sigma d).1 == .Z12)).length)
      (fun c hc => by
        rw [List.filter_map, List.length_map]
        have hfl : ((fun d : M.Dart => M.cellTypeOf (M.sigma d).1 == .Z12) ∘ fun i => (⟨c, i⟩ : M.Dart)) = fun _ => false := by
          funext i
          have h14 := hIso ⟨c, i⟩ (by simpa [toSimpleFoamMap] using hc)
          simp only [toSimpleFoamMap] at h14
          simp [h14]
        rw [hfl, filter_const_false]; rfl)
      (fun c hc => by
        rw [List.filter_map, List.length_map]
        have h20 := M.z14_exact_20_z12_darts hIso hMer c hc
        have hcast : ∀ (n : Nat) (hn : n = 72) (f : Fin n → Bool) (g : Fin 72 → Bool),
            (∀ i : Fin 72, f ⟨i.val, hn ▸ i.isLt⟩ = g i) →
            ((List.finRange n).filter f).length = ((List.finRange 72).filter g).length := by
          intro n hn; subst hn; intro f g hfg
          exact congrArg (fun fn => ((List.finRange 72).filter fn).length) (funext hfg)
        have heq_len := hcast (protoDarts (M.cellTypeOf c)) (by simp [hc, protoDarts])
          ((fun d : M.Dart => M.cellTypeOf (M.sigma d).1 == .Z12) ∘ fun i => (⟨c, i⟩ : M.Dart))
          (fun i => M.cellTypeOf (M.sigma (M.mkZ14 c hc i)).1 == .Z12)
          (fun i => rfl)
        exact heq_len.trans h20)
    rw [hsplit]; omega
  have hN : N = n12 + n14 := by
    have hsplit := sum_map_const_split (List.finRange N) M.cellTypeOf 1 1 (fun _ => 1)
      (fun _ _ => rfl) (fun _ _ => rfl)
    have hsum1 : ((List.finRange N).map (fun _ => 1)).sum = N := by
      have : ∀ k, ((List.finRange k).map (fun _ => 1)).sum = k := by
        intro k; induction k with
        | zero => simp
        | succ k ih =>
          rw [List.finRange_succ, List.map_cons, List.sum_cons, List.map_map]
          have : (fun _ : Fin (k + 1) => 1) ∘ Fin.succ = fun _ => 1 := rfl
          rw [this, ih]; omega
      exact this N
    rw [hsum1] at hsplit
    simpa [Nat.one_mul] using hsplit
  rw [hLHS, hRHS] at hcnt
  omega

end CellCompleteFoam

/-! ### Part 3: Explicit Infinite Periodic Universal Cover `a15Inf : CellCompleteFoam A15Cell` -/

section A15InfSection
set_option maxRecDepth 2048

abbrev A15Cell : Type := Int × Int × Int × Fin 8

def a15TypeOfCell : Nat → FoamCellType
  | 0 => .Z12
  | 1 => .Z12
  | _ => .Z14

def a15CellTypeOf (c : A15Cell) : FoamCellType :=
  a15TypeOfCell c.2.2.2.val

def a15GlobalIdx (c : Fin 8) (i : Fin (protoDarts (a15TypeOfCell c.val))) : Fin 552 :=
  ⟨a15CellOff c.val + i.val, by
    rcases c with ⟨cv, clt⟩
    have hi := i.isLt
    match cv with
    | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 =>
      simp only [a15CellOff, a15TypeOfCell, protoDarts] at hi ⊢; omega⟩

theorem a15_cell_lt_bool : (List.range 552).all (fun d => a15CellTree.getD d 0 < 8) = true := by decide
theorem a15_local_lt_bool : (List.range 552).all (fun d =>
    a15LocalTree.getD d 0 < protoDarts (a15TypeOfCell (a15CellTree.getD d 0))) = true := by decide
theorem a15_idx_eq_bool : (List.range 552).all (fun d =>
    a15CellOff (a15CellTree.getD d 0) + a15LocalTree.getD d 0 == d) = true := by decide
theorem a15_sigma_lt_bool : (List.range 552).all (fun d => a15SigmaTree.getD d 0 < 552) = true := by decide
theorem a15_sigma_invol_bool : (List.range 552).all (fun d => a15SigmaTree.getD (a15SigmaTree.getD d 0) 0 == d) = true := by decide
theorem a15_sigma_ne_bool : (List.range 552).all (fun d =>
    a15SigmaTree.getD d 0 != d && a15SigmaTree.getD d 0 != a15TauTree.getD d 0) = true := by decide
theorem a15_shift_anti_bool : (List.range 552).all (fun d =>
    let sd := a15SigmaTree.getD d 0
    a15DxTree.getD d 0 + a15DxTree.getD sd 0 == 0 &&
    a15DyTree.getD d 0 + a15DyTree.getD sd 0 == 0 &&
    a15DzTree.getD d 0 + a15DzTree.getD sd 0 == 0) = true := by decide
theorem a15_npt_eq_bool : (List.range 552).all (fun d =>
    let c := a15CellTree.getD d 0
    let ld := a15LocalTree.getD d 0
    let tp := a15TypeOfCell c
    a15NextTree.getD d 0 == a15CellOff c + protoNext tp ld &&
    a15PrevTree.getD d 0 == a15CellOff c + protoPrev tp ld &&
    a15TauTree.getD d 0 == a15CellOff c + protoTau tp ld) = true := by decide
theorem a15_sigma_rev_next_bool : (List.range 552).all (fun d =>
    let nx := a15NextTree.getD d 0
    let sd := a15SigmaTree.getD d 0
    a15SigmaTree.getD nx 0 == a15PrevTree.getD sd 0 &&
    a15DxTree.getD nx 0 == a15DxTree.getD d 0 &&
    a15DyTree.getD nx 0 == a15DyTree.getD d 0 &&
    a15DzTree.getD nx 0 == a15DzTree.getD d 0) = true := by decide
theorem a15_sigma_deg_bool : (List.range 552).all (fun d =>
    let sd := a15SigmaTree.getD d 0
    let tp1 := a15TypeOfCell (a15CellTree.getD d 0)
    let tp2 := a15TypeOfCell (a15CellTree.getD sd 0)
    protoDeg tp2 (a15LocalTree.getD sd 0) == protoDeg tp1 (a15LocalTree.getD d 0)) = true := by decide
theorem a15_edge_3cycle_bool : (List.range 552).all (fun d =>
    let d1 := a15TauTree.getD (a15SigmaTree.getD d 0) 0
    let d2 := a15TauTree.getD (a15SigmaTree.getD d1 0) 0
    let d3 := a15TauTree.getD (a15SigmaTree.getD d2 0) 0
    d3 == d &&
    a15DxTree.getD d 0 + a15DxTree.getD d1 0 + a15DxTree.getD d2 0 == 0 &&
    a15DyTree.getD d 0 + a15DyTree.getD d1 0 + a15DyTree.getD d2 0 == 0 &&
    a15DzTree.getD d 0 + a15DzTree.getD d1 0 + a15DzTree.getD d2 0 == 0) = true := by decide
theorem a15_iso_mer_bool : (List.range 552).all (fun d =>
    let c := a15CellTree.getD d 0
    let ld := a15LocalTree.getD d 0
    let sd := a15SigmaTree.getD d 0
    let tp := a15TypeOfCell c
    let tps := a15TypeOfCell (a15CellTree.getD sd 0)
    !(tp == .Z12 && tps == .Z12) &&
    (if protoDeg tp ld == 6 then
      let wd := a15SigmaTree.getD (a15TauTree.getD d 0) 0
      let wtp := a15TypeOfCell (a15CellTree.getD wd 0)
      waistClassOf wtp (a15LocalTree.getD wd 0) != .wEq
    else true)) = true := by decide
theorem a15_cell_off_roundtrip :
    (List.range 8).all (fun c =>
      let tp := a15TypeOfCell c
      (List.range (protoDarts tp)).all (fun ld =>
        let d := a15CellOff c + ld
        a15CellTree.getD d 0 == c && a15LocalTree.getD d 0 == ld)) = true := by
  decide

def a15MkDart (x y z : Int) (d : Fin 552) : CellDart a15CellTypeOf :=
  have hc : a15CellTree.getD d.val 0 < 8 := by
    have := all_range_spec a15_cell_lt_bool d.isLt; simpa using this
  have hld : a15LocalTree.getD d.val 0 < protoDarts (a15TypeOfCell (a15CellTree.getD d.val 0)) := by
    have := all_range_spec a15_local_lt_bool d.isLt; simpa using this
  ⟨⟨x, y, z, ⟨a15CellTree.getD d.val 0, hc⟩⟩, ⟨a15LocalTree.getD d.val 0, hld⟩⟩

theorem a15GlobalIdx_mkDart (x y z : Int) (d : Fin 552) :
    let u := a15MkDart x y z d
    (a15GlobalIdx u.1.2.2.2 u.2).val = d.val := by
  have h := all_range_spec a15_idx_eq_bool d.isLt
  simpa [a15MkDart, a15GlobalIdx] using h

theorem a15MkDart_globalIdx (u : CellDart a15CellTypeOf) :
    a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2) = u := by
  rcases u with ⟨⟨x, y, z, c⟩, i⟩
  have hrt := all_range_spec (all_range_spec a15_cell_off_roundtrip c.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hrt
  have hcell : (⟨x, y, z, ⟨a15CellTree.getD (a15GlobalIdx c i).val 0, by
      have := all_range_spec a15_cell_lt_bool (a15GlobalIdx c i).isLt; simpa using this⟩⟩ : A15Cell) =
      ⟨x, y, z, c⟩ :=
    Prod.ext rfl (Prod.ext rfl (Prod.ext rfl (Fin.ext hrt.1)))
  exact cellDart_ext hcell hrt.2

theorem a15MkDart_ext {x1 y1 z1 x2 y2 z2 : Int} {d1 d2 : Fin 552}
    (hx : x1 = x2) (hy : y1 = y2) (hz : z1 = z2) (hd : d1.val = d2.val) :
    a15MkDart x1 y1 z1 d1 = a15MkDart x2 y2 z2 d2 := by
  subst hx hy hz; have : d1 = d2 := Fin.ext hd; subst this; rfl

theorem a15MkDart_inj {x1 y1 z1 x2 y2 z2 : Int} {d1 d2 : Fin 552}
    (h : a15MkDart x1 y1 z1 d1 = a15MkDart x2 y2 z2 d2) :
    x1 = x2 ∧ y1 = y2 ∧ z1 = z2 ∧ d1.val = d2.val := by
  have h1 := congrArg (fun u : CellDart a15CellTypeOf => u.1.1) h
  have h2 := congrArg (fun u : CellDart a15CellTypeOf => u.1.2.1) h
  have h3 := congrArg (fun u : CellDart a15CellTypeOf => u.1.2.2.1) h
  have h4 := congrArg (fun u : CellDart a15CellTypeOf => (a15GlobalIdx u.1.2.2.2 u.2).val) h
  rw [a15GlobalIdx_mkDart, a15GlobalIdx_mkDart] at h4
  exact ⟨h1, h2, h3, h4⟩

def a15SigmaFin (d : Fin 552) : Fin 552 :=
  ⟨a15SigmaTree.getD d.val 0, by have := all_range_spec a15_sigma_lt_bool d.isLt; simpa using this⟩

def a15NextFin (d : Fin 552) : Fin 552 :=
  ⟨a15NextTree.getD d.val 0, by
    have h := all_range_spec a15_npt_eq_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    have hc : a15CellTree.getD d.val 0 < 8 := by have := all_range_spec a15_cell_lt_bool d.isLt; simpa using this
    have hld : a15LocalTree.getD d.val 0 < protoDarts (a15TypeOfCell (a15CellTree.getD d.val 0)) := by
      have := all_range_spec a15_local_lt_bool d.isLt; simpa using this
    have hb := (proto_bounds _ _ hld).1
    rw [h.1.1]
    exact (a15GlobalIdx ⟨a15CellTree.getD d.val 0, hc⟩ ⟨_, hb⟩).isLt⟩

def a15PrevFin (d : Fin 552) : Fin 552 :=
  ⟨a15PrevTree.getD d.val 0, by
    have h := all_range_spec a15_npt_eq_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    have hc : a15CellTree.getD d.val 0 < 8 := by have := all_range_spec a15_cell_lt_bool d.isLt; simpa using this
    have hld : a15LocalTree.getD d.val 0 < protoDarts (a15TypeOfCell (a15CellTree.getD d.val 0)) := by
      have := all_range_spec a15_local_lt_bool d.isLt; simpa using this
    have hb := (proto_bounds _ _ hld).2.1
    rw [h.1.2]
    exact (a15GlobalIdx ⟨a15CellTree.getD d.val 0, hc⟩ ⟨_, hb⟩).isLt⟩

def a15TauFin (d : Fin 552) : Fin 552 :=
  ⟨a15TauTree.getD d.val 0, by
    have h := all_range_spec a15_npt_eq_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    have hc : a15CellTree.getD d.val 0 < 8 := by have := all_range_spec a15_cell_lt_bool d.isLt; simpa using this
    have hld : a15LocalTree.getD d.val 0 < protoDarts (a15TypeOfCell (a15CellTree.getD d.val 0)) := by
      have := all_range_spec a15_local_lt_bool d.isLt; simpa using this
    have hb := (proto_bounds _ _ hld).2.2
    rw [h.2]
    exact (a15GlobalIdx ⟨a15CellTree.getD d.val 0, hc⟩ ⟨_, hb⟩).isLt⟩

theorem a15_next_mkDart (x y z : Int) (d : Fin 552) :
    (⟨(a15MkDart x y z d).1, protoNextFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩ : CellDart a15CellTypeOf) =
    a15MkDart x y z (a15NextFin d) := by
  have h := all_range_spec a15_npt_eq_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  have hrt := a15MkDart_globalIdx ⟨(a15MkDart x y z d).1, protoNextFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩
  rw [← hrt]
  apply a15MkDart_ext rfl rfl rfl
  simpa [a15MkDart, a15GlobalIdx, a15CellTypeOf, protoNextFin, a15NextFin] using h.1.1.symm

theorem a15_prev_mkDart (x y z : Int) (d : Fin 552) :
    (⟨(a15MkDart x y z d).1, protoPrevFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩ : CellDart a15CellTypeOf) =
    a15MkDart x y z (a15PrevFin d) := by
  have h := all_range_spec a15_npt_eq_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  have hrt := a15MkDart_globalIdx ⟨(a15MkDart x y z d).1, protoPrevFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩
  rw [← hrt]
  apply a15MkDart_ext rfl rfl rfl
  simpa [a15MkDart, a15GlobalIdx, a15CellTypeOf, protoPrevFin, a15PrevFin] using h.1.2.symm

theorem a15_tau_mkDart (x y z : Int) (d : Fin 552) :
    (⟨(a15MkDart x y z d).1, protoTauFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩ : CellDart a15CellTypeOf) =
    a15MkDart x y z (a15TauFin d) := by
  have h := all_range_spec a15_npt_eq_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  have hrt := a15MkDart_globalIdx ⟨(a15MkDart x y z d).1, protoTauFin (a15CellTypeOf (a15MkDart x y z d).1) (a15MkDart x y z d).2⟩
  rw [← hrt]
  apply a15MkDart_ext rfl rfl rfl
  simpa [a15MkDart, a15GlobalIdx, a15CellTypeOf, protoTauFin, a15TauFin] using h.2.symm

def a15SigmaDart (u : CellDart a15CellTypeOf) : CellDart a15CellTypeOf :=
  let d := a15GlobalIdx u.1.2.2.2 u.2
  a15MkDart (u.1.1 + a15DxTree.getD d.val 0)
            (u.1.2.1 + a15DyTree.getD d.val 0)
            (u.1.2.2.1 + a15DzTree.getD d.val 0)
            (a15SigmaFin d)

theorem a15SigmaDart_mkDart (x y z : Int) (d : Fin 552) :
    a15SigmaDart (a15MkDart x y z d) =
    a15MkDart (x + a15DxTree.getD d.val 0) (y + a15DyTree.getD d.val 0) (z + a15DzTree.getD d.val 0) (a15SigmaFin d) := by
  unfold a15SigmaDart
  have hidx : a15GlobalIdx (a15MkDart x y z d).1.2.2.2 (a15MkDart x y z d).2 = d :=
    Fin.ext (a15GlobalIdx_mkDart x y z d)
  rw [hidx]; rfl

/-- Explicit infinite Euclidean `A15` universal cover `a15Inf` over `Int × Int × Int × Fin 8`. -/
def a15Inf : CellCompleteFoam A15Cell where
  cellTypeOf := a15CellTypeOf
  sigma := a15SigmaDart
  sigma_invol u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    rw [a15SigmaDart_mkDart, a15SigmaDart_mkDart]
    have hs := all_range_spec a15_sigma_invol_bool d.isLt
    have ha := all_range_spec a15_shift_anti_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hs ha
    exact a15MkDart_ext (by simp only [a15SigmaFin]; omega)
      (by simp only [a15SigmaFin]; omega) (by simp only [a15SigmaFin]; omega) hs
  sigma_ne_self u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    rw [a15SigmaDart_mkDart]
    intro h
    have hne := all_range_spec a15_sigma_ne_bool d.isLt
    simp only [Bool.and_eq_true, bne_iff_ne, ne_eq] at hne
    exact hne.1 (a15MkDart_inj h).2.2.2
  sigma_ne_tau u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    rw [a15SigmaDart_mkDart, a15_tau_mkDart]
    intro h
    have hne := all_range_spec a15_sigma_ne_bool d.isLt
    simp only [Bool.and_eq_true, bne_iff_ne, ne_eq] at hne
    exact hne.2 (a15MkDart_inj h).2.2.2
  sigma_rev_next u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    rw [a15_next_mkDart, a15SigmaDart_mkDart, a15SigmaDart_mkDart, a15_prev_mkDart]
    have hr := all_range_spec a15_sigma_rev_next_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hr
    exact a15MkDart_ext (by simp [a15NextFin, hr.1.1.2]) (by simp [a15NextFin, hr.1.2])
      (by simp [a15NextFin, hr.2]) (by simpa [a15SigmaFin, a15NextFin, a15PrevFin] using hr.1.1.1)
  sigma_deg u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    rw [a15SigmaDart_mkDart]
    have hd := all_range_spec a15_sigma_deg_bool d.isLt
    simp only [beq_iff_eq] at hd
    simpa [a15MkDart, a15CellTypeOf, a15SigmaFin] using hd
  edge_3cycle u := by
    rw [← a15MkDart_globalIdx u]
    generalize a15GlobalIdx u.1.2.2.2 u.2 = d
    dsimp only
    rw [a15SigmaDart_mkDart, a15_tau_mkDart, a15SigmaDart_mkDart, a15_tau_mkDart, a15SigmaDart_mkDart, a15_tau_mkDart]
    have he := all_range_spec a15_edge_3cycle_bool d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at he
    exact a15MkDart_ext (by simp only [a15TauFin, a15SigmaFin]; omega)
      (by simp only [a15TauFin, a15SigmaFin]; omega)
      (by simp only [a15TauFin, a15SigmaFin]; omega)
      (by simpa [a15TauFin, a15SigmaFin] using he.1.1.1)

theorem a15Inf_isolatedZ12 : a15Inf.IsolatedZ12 := by
  intro u hu
  rw [← a15MkDart_globalIdx u] at hu ⊢
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d at hu ⊢
  have him := all_range_spec a15_iso_mer_bool d.isLt
  simp only [Bool.and_eq_true, Bool.not_eq_true', Bool.and_eq_false_iff, beq_eq_false_iff_ne] at him
  change a15CellTypeOf (a15SigmaDart (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 d)).1 = .Z14
  rw [a15SigmaDart_mkDart]
  change a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) = .Z14
  have hu' : a15TypeOfCell (a15CellTree.getD d.val 0) = .Z12 := hu
  cases h : a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) with
  | Z14 => rfl
  | Z12 =>
    rcases him.1 with h1 | h2
    · exact absurd hu' h1
    · exact absurd h h2

theorem a15Inf_meridionalHexWaist : a15Inf.MeridionalHexWaist := by
  intro u hu
  rw [← a15MkDart_globalIdx u] at hu ⊢
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d at hu ⊢
  have him := all_range_spec a15_iso_mer_bool d.isLt
  simp only [Bool.and_eq_true] at him
  have hdeg : protoDeg (a15TypeOfCell (a15CellTree.getD d.val 0)) (a15LocalTree.getD d.val 0) = 6 := hu
  have hmer := him.2
  simp only [hdeg, beq_self_eq_true, ↓reduceIte, bne_iff_ne, ne_eq] at hmer
  change waistClassOf (a15CellTypeOf (a15SigmaDart (a15Inf.tau (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 d))).1)
      (a15SigmaDart (a15Inf.tau (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 d))).2.val ≠ .wEq
  have htau : a15Inf.tau (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 d) = a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15TauFin d) :=
    a15_tau_mkDart u.1.1 u.1.2.1 u.1.2.2.1 d
  rw [htau, a15SigmaDart_mkDart]
  exact hmer

end A15InfSection

end KelvinFoam.A15UC
