module

@[expose] public section

/-!
# Project Kelvin — Universal-Cover Rigidity of Weaire–Phelan (`A15`)

Zero-dependency (`Init` only) Palomar `Challenge.lean` for combinatorial universal-cover rigidity
of Weaire–Phelan (`A15`) among pure Frank–Kasper `{Z12(0,12,0), Z14(0,12,2)}` simple 3-manifold
foam dart complexes (`CellCompleteFoam`). 7 compared theorems: (1) unconditional finite `1:3`
stoichiometry `n14 = 3 * n12 ∧ N = 4 * n12` under `IsolatedZ12` and `MeridionalHexWaist`;
(2) exact hexagonal waist-belt rigidity under both predicates; (3–4) existence and local
predicates of periodic `A15` (`a15SigmaRaw`); (5) from any `CellCompleteFoam A15Cell` realizing
`a15SigmaRaw` to every nonempty dart-connected target `M` satisfying `IsolatedZ12` and
`MeridionalHexWaist`, existence of a bare dart homomorphism `FoamHom A M` (commuting with
`nextD, prevD, tau, sigma`) proved separately to preserve cell types, be dart-surjective, and
restrict to a bijection on each cell chart (not Mathlib `IsCoveringMap` or Euclidean metric
realization); (6) root-determined uniqueness of any two `FoamHom A M` maps agreeing at `a15Root`
(on arbitrary `M`); (7) sharpness via a dart-connected 8-cell pure-`Z14` `CellCompleteFoam (Fin 8)`
(`n12 = 0`, vacuously `IsolatedZ12`, violating `MeridionalHexWaist`, zero self-contacts, 2 shared
face orbits per distinct cell pair; distinct from Löbell's 1931 4-per-edge hyperbolic manifold).
-/

namespace KelvinA15

/-- Cell combinatorial type in `{Z12(0,12,0), Z14(0,12,2)}`. -/
inductive FoamCellType where | Z12 | Z14 deriving DecidableEq, Repr

/-- Exact oriented boundary dart tables for `Z12(0,12,0)` (60 darts) and `Z14(0,12,2)` (72 darts). -/
def z12Next : Array Nat := #[1,2,3,4,0,6,7,8,9,5,11,12,13,14,10,16,17,18,19,15,21,22,23,24,20,26,27,28,29,25,31,32,33,34,30,36,37,38,39,35,41,42,43,44,40,46,47,48,49,45,51,52,53,54,50,56,57,58,59,55]
def z12Prev : Array Nat := #[4,0,1,2,3,9,5,6,7,8,14,10,11,12,13,19,15,16,17,18,24,20,21,22,23,29,25,26,27,28,34,30,31,32,33,39,35,36,37,38,44,40,41,42,43,49,45,46,47,48,54,50,51,52,53,59,55,56,57,58]
def z12Tau  : Array Nat := #[5,10,15,20,25,0,29,54,30,11,1,9,34,35,16,2,14,39,40,21,3,19,44,45,26,4,24,49,50,6,8,53,55,36,12,13,33,59,41,17,18,38,58,46,22,23,43,57,51,27,28,48,56,31,7,32,52,47,42,37]
def z12Deg  : Array Nat := #[5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5]
def z14Next : Array Nat := #[1,2,3,4,5,0,7,8,9,10,6,12,13,14,15,11,17,18,19,20,16,22,23,24,25,21,27,28,29,30,26,32,33,34,35,31,37,38,39,40,36,42,43,44,45,41,47,48,49,50,46,52,53,54,55,51,57,58,59,60,56,62,63,64,65,61,67,68,69,70,71,66]
def z14Prev : Array Nat := #[5,0,1,2,3,4,10,6,7,8,9,15,11,12,13,14,20,16,17,18,19,25,21,22,23,24,30,26,27,28,29,35,31,32,33,34,40,36,37,38,39,45,41,42,43,44,50,46,47,48,49,55,51,52,53,54,60,56,57,58,59,65,61,62,63,64,71,66,67,68,69,70]
def z14Tau  : Array Nat := #[6,11,16,21,26,31,0,35,65,36,12,1,10,40,41,17,2,15,45,46,22,3,20,50,51,27,4,25,55,56,32,5,30,60,61,7,9,64,66,42,13,14,39,71,47,18,19,44,70,52,23,24,49,69,57,28,29,54,68,62,33,34,59,67,37,8,38,63,58,53,48,43]
def z14Deg  : Array Nat := #[6,6,6,6,6,6,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,5,6,6,6,6,6,6]
def protoDarts : FoamCellType → Nat | .Z12 => 60 | .Z14 => 72
def protoNext : FoamCellType → Nat → Nat | .Z12, i => z12Next.getD i 0 | .Z14, i => z14Next.getD i 0
def protoPrev : FoamCellType → Nat → Nat | .Z12, i => z12Prev.getD i 0 | .Z14, i => z14Prev.getD i 0
def protoTau  : FoamCellType → Nat → Nat | .Z12, i => z12Tau.getD i 0  | .Z14, i => z14Tau.getD i 0
def protoDeg  : FoamCellType → Nat → Nat | .Z12, i => z12Deg.getD i 0  | .Z14, i => z14Deg.getD i 0
def protoTwinDeg (tp : FoamCellType) (i : Nat) : Nat := protoDeg tp (protoTau tp i)
def protoHead3 (tp : FoamCellType) (i : Nat) : Nat := protoTwinDeg tp (protoNext tp i)
def protoTail3 (tp : FoamCellType) (i : Nat) : Nat := protoTwinDeg tp (protoPrev tp i)

inductive WaistClass where | wZ12 | wM1 | wM2 | wEq | wOther deriving DecidableEq, Repr

def waistClassOf (tp : FoamCellType) (i : Nat) : WaistClass :=
  match tp with
  | .Z12 => .wZ12
  | .Z14 =>
    if protoDeg .Z14 i == 5 && protoTwinDeg .Z14 i == 5 then
      let h3 := protoHead3 .Z14 i; let t3 := protoTail3 .Z14 i
      if h3 == 6 && t3 == 5 then .wM1 else if h3 == 5 && t3 == 6 then .wM2
      else if h3 == 5 && t3 == 5 then .wEq else .wOther
    else .wOther

theorem z12_tables_valid : (List.range 60).all (fun i =>
    let nx := z12Next.getD i 0; let pv := z12Prev.getD i 0; let t := z12Tau.getD i 0
    nx < 60 && pv < 60 && t < 60 && z12Prev.getD nx 0 == i && z12Next.getD pv 0 == i &&
    z12Tau.getD t 0 == i && t != i && z12Deg.getD i 0 == 5 &&
    z12Tau.getD (z12Next.getD (z12Tau.getD (z12Next.getD (z12Tau.getD nx 0) 0) 0) 0) 0 == i) = true := by decide

theorem z14_tables_valid : (List.range 72).all (fun i =>
    let nx := z14Next.getD i 0; let pv := z14Prev.getD i 0; let t := z14Tau.getD i 0
    nx < 72 && pv < 72 && t < 72 && z14Prev.getD nx 0 == i && z14Next.getD pv 0 == i &&
    z14Tau.getD t 0 == i && t != i && (z14Deg.getD i 0 == 5 || z14Deg.getD i 0 == 6) &&
    z14Tau.getD (z14Next.getD (z14Tau.getD (z14Next.getD (z14Tau.getD nx 0) 0) 0) 0) 0 == i) = true := by decide

theorem all_range_spec {n : Nat} {p : Nat → Bool} (h : (List.range n).all p = true) {i : Nat} (hi : i < n) :
    p i = true := List.all_eq_true.mp h i (List.mem_range.mpr hi)

theorem z12_deg_eq_5 (i : Nat) (hi : i < 60) : protoDeg .Z12 i = 5 :=
  beq_iff_eq.mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1).2

theorem z14_hex_identities_bool : (List.range 72).all (fun i =>
    if protoDeg .Z14 i == 6 then
      let ti := protoTau .Z14 i; let nx := protoNext .Z14 i
      let n6 := protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 nx))))
      protoTwinDeg .Z14 i == 5 && protoTau .Z14 (protoPrev .Z14 ti) == protoNext .Z14 (protoTau .Z14 nx) &&
      n6 == i && waistClassOf .Z14 (protoPrev .Z14 ti) == .wM1
    else true) = true := by decide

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
  hex_vlink : ∀ d, protoDeg (cellType d) (localDart d) = 6 → tau (prevD (tau d)) = nextD (tau (nextD d))
  sigma : D → D
  sigma_invol : ∀ d, sigma (sigma d) = d
  sigma_ne_self : ∀ d, sigma d ≠ d
  sigma_ne_tau : ∀ d, sigma d ≠ tau d
  sigma_rev_next : ∀ d, sigma (nextD d) = prevD (sigma d)
  sigma_deg : ∀ d, protoDeg (cellType (sigma d)) (localDart (sigma d)) = protoDeg (cellType d) (localDart d)
  edge_3cycle : ∀ d, tau (sigma (tau (sigma (tau (sigma d))))) = d

namespace SimpleFoamMap
variable {D : Type} (F : SimpleFoamMap D)
def dartDeg (d : D) : Nat := protoDeg (F.cellType d) (F.localDart d)
def waistDart (d : D) : D := F.sigma (F.tau d)
def waistClass (d : D) : WaistClass := waistClassOf (F.cellType d) (F.localDart d)
def IsolatedZ12 : Prop := ∀ d : D, F.cellType d = .Z12 → F.cellType (F.sigma d) = .Z14
def MeridionalHexWaist : Prop := ∀ a : D, F.dartDeg a = 6 → F.waistClass (F.waistDart a) ≠ .wEq
def isA15BeltTuple (s0 s1 s2 s3 s4 s5 : WaistClass) : Bool :=
  let t := [s0, s1, s2, s3, s4, s5]
  t == [.wZ12, .wM1, .wM2, .wZ12, .wM1, .wM2] || t == [.wM1, .wM2, .wZ12, .wM1, .wM2, .wZ12] ||
  t == [.wM2, .wZ12, .wM1, .wM2, .wZ12, .wM1]
end SimpleFoamMap

namespace A15UC

inductive FoamOp where | N | P | T | S deriving DecidableEq, Repr
def a15CellOff : Nat → Nat | 0 => 0 | 1 => 60 | 2 => 120 | 3 => 192 | 4 => 264 | 5 => 336 | 6 => 408 | 7 => 480 | _ => 0

theorem proto_bounds (tp : FoamCellType) (i : Nat) (hi : i < protoDarts tp) :
    protoNext tp i < protoDarts tp ∧ protoPrev tp i < protoDarts tp ∧ protoTau tp i < protoDarts tp := by
  cases tp with
  | Z12 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1
    have h3 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp h8).1).1).1).1).1
    have h2 := (Bool.and_eq_true _ _).mp h3; have h1 := (Bool.and_eq_true _ _).mp h2.1
    exact ⟨of_decide_eq_true h1.1, of_decide_eq_true h1.2, of_decide_eq_true h2.2⟩
  | Z14 =>
    have h8 := ((Bool.and_eq_true _ _).mp (all_range_spec z14_tables_valid hi)).1
    have h3 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp h8).1).1).1).1).1
    have h2 := (Bool.and_eq_true _ _).mp h3; have h1 := (Bool.and_eq_true _ _).mp h2.1
    exact ⟨of_decide_eq_true h1.1, of_decide_eq_true h1.2, of_decide_eq_true h2.2⟩

theorem proto_invs (tp : FoamCellType) (i : Nat) (hi : i < protoDarts tp) :
    protoPrev tp (protoNext tp i) = i ∧ protoNext tp (protoPrev tp i) = i ∧ protoTau tp (protoTau tp i) = i := by
  cases tp with
  | Z12 =>
    have h6 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp (all_range_spec z12_tables_valid hi)).1).1).1
    have h5 := (Bool.and_eq_true _ _).mp h6; have h4 := (Bool.and_eq_true _ _).mp h5.1; have h3 := (Bool.and_eq_true _ _).mp h4.1
    exact ⟨beq_iff_eq.mp h3.2, beq_iff_eq.mp h4.2, beq_iff_eq.mp h5.2⟩
  | Z14 =>
    have h6 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp (all_range_spec z14_tables_valid hi)).1).1).1
    have h5 := (Bool.and_eq_true _ _).mp h6; have h4 := (Bool.and_eq_true _ _).mp h5.1; have h3 := (Bool.and_eq_true _ _).mp h4.1
    exact ⟨beq_iff_eq.mp h3.2, beq_iff_eq.mp h4.2, beq_iff_eq.mp h5.2⟩

def protoNextFin (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) := ⟨protoNext tp i.val, (proto_bounds tp i.val i.isLt).1⟩
def protoPrevFin (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) := ⟨protoPrev tp i.val, (proto_bounds tp i.val i.isLt).2.1⟩
def protoTauFin  (tp : FoamCellType) (i : Fin (protoDarts tp)) : Fin (protoDarts tp) := ⟨protoTau tp i.val,  (proto_bounds tp i.val i.isLt).2.2⟩
abbrev CellDart {C : Type} (cellTypeOf : C → FoamCellType) : Type := (c : C) × Fin (protoDarts (cellTypeOf c))
theorem cellDart_ext_same {C : Type} {cellTypeOf : C → FoamCellType} {c : C} {i j : Fin (protoDarts (cellTypeOf c))} (h : i.val = j.val) :
    (⟨c, i⟩ : CellDart cellTypeOf) = ⟨c, j⟩ := by have : i = j := Fin.ext h; subst this; rfl

structure CellCompleteFoam (C : Type) where
  cellTypeOf : C → FoamCellType
  sigma : CellDart cellTypeOf → CellDart cellTypeOf
  sigma_invol : ∀ d, sigma (sigma d) = d
  sigma_ne_self : ∀ d, sigma d ≠ d
  sigma_ne_tau : ∀ d, sigma d ≠ ⟨d.1, protoTauFin (cellTypeOf d.1) d.2⟩
  sigma_rev_next : ∀ d, sigma ⟨d.1, protoNextFin (cellTypeOf d.1) d.2⟩ = ⟨(sigma d).1, protoPrevFin (cellTypeOf (sigma d).1) (sigma d).2⟩
  sigma_deg : ∀ d, protoDeg (cellTypeOf (sigma d).1) (sigma d).2.val = protoDeg (cellTypeOf d.1) d.2.val
  edge_3cycle : ∀ d,
    let s1 := sigma d; let t1 : CellDart cellTypeOf := ⟨s1.1, protoTauFin (cellTypeOf s1.1) s1.2⟩
    let s2 := sigma t1; let t2 : CellDart cellTypeOf := ⟨s2.1, protoTauFin (cellTypeOf s2.1) s2.2⟩
    let s3 := sigma t2; (⟨s3.1, protoTauFin (cellTypeOf s3.1) s3.2⟩ : CellDart cellTypeOf) = d

namespace CellCompleteFoam
variable {C : Type} (M : CellCompleteFoam C)
abbrev Dart := CellDart M.cellTypeOf
def nextD (d : M.Dart) : M.Dart := ⟨d.1, protoNextFin (M.cellTypeOf d.1) d.2⟩
def prevD (d : M.Dart) : M.Dart := ⟨d.1, protoPrevFin (M.cellTypeOf d.1) d.2⟩
def tau   (d : M.Dart) : M.Dart := ⟨d.1, protoTauFin  (M.cellTypeOf d.1) d.2⟩

theorem hex_vlink_aux : ∀ d : M.Dart, protoDeg (M.cellTypeOf d.1) d.2.val = 6 →
    M.tau (M.prevD (M.tau d)) = M.nextD (M.tau (M.nextD d)) := by
  rintro ⟨c, i⟩ hd; let iv : Nat := i.val
  cases htp : M.cellTypeOf c with
  | Z12 =>
    have hi : iv < 60 := Eq.mp (congrArg (fun tp => iv < protoDarts tp) htp) i.isLt
    cases ((z12_deg_eq_5 iv hi).symm.trans (Eq.mp (congrArg (fun tp => protoDeg tp iv = 6) htp) hd))
  | Z14 =>
    have hi : iv < 72 := Eq.mp (congrArg (fun tp => iv < protoDarts tp) htp) i.isLt
    have hd' : protoDeg .Z14 iv = 6 := Eq.mp (congrArg (fun tp => protoDeg tp iv = 6) htp) hd
    have hp := all_range_spec z14_hex_identities_bool hi; rw [hd'] at hp
    have hp' : (protoTwinDeg .Z14 iv == 5 &&
        protoTau .Z14 (protoPrev .Z14 (protoTau .Z14 iv)) == protoNext .Z14 (protoTau .Z14 (protoNext .Z14 iv)) &&
        protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 (protoNext .Z14 iv))))) == iv &&
        waistClassOf .Z14 (protoPrev .Z14 (protoTau .Z14 iv)) == .wM1) = true := hp
    have h1 := ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp ((Bool.and_eq_true _ _).mp hp').1).1).2
    apply cellDart_ext_same
    change protoTau (M.cellTypeOf c) (protoPrev (M.cellTypeOf c) (protoTau (M.cellTypeOf c) iv)) =
      protoNext (M.cellTypeOf c) (protoTau (M.cellTypeOf c) (protoNext (M.cellTypeOf c) iv))
    rw [htp]; exact beq_iff_eq.mp h1

def toSimpleFoamMap : SimpleFoamMap M.Dart :=
  ⟨fun d => M.cellTypeOf d.1, fun d => d.2.val, fun d => d.2.isLt, M.nextD, M.prevD, M.tau,
   fun _ => rfl, fun _ => rfl, fun _ => rfl, fun _ => rfl, fun _ => rfl, fun _ => rfl,
   fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).2.1,
   fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).1,
   fun ⟨c, i⟩ => cellDart_ext_same (proto_invs (M.cellTypeOf c) i.val i.isLt).2.2,
   M.hex_vlink_aux, M.sigma, M.sigma_invol, M.sigma_ne_self, M.sigma_ne_tau,
   M.sigma_rev_next, M.sigma_deg, M.edge_3cycle⟩
def IsolatedZ12 : Prop := M.toSimpleFoamMap.IsolatedZ12
def MeridionalHexWaist : Prop := M.toSimpleFoamMap.MeridionalHexWaist
/-- **Theorem 1:** Unconditional finite stoichiometry `n14 = 3 * n12 ∧ N = 4 * n12`. -/
theorem unconditional_finite_a15_stoichiometry {N : Nat} (M : CellCompleteFoam (Fin N))
    (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist) :
    let n12 := ((List.finRange N).filter (fun c => M.cellTypeOf c == .Z12)).length
    let n14 := ((List.finRange N).filter (fun c => M.cellTypeOf c == .Z14)).length
    n14 = 3 * n12 ∧ N = 4 * n12 := by sorry
end CellCompleteFoam

abbrev A15Cell : Type := Int × Int × Int × Fin 8
def a15TypeOfCell : Nat → FoamCellType | 0 => .Z12 | 1 => .Z12 | _ => .Z14
def a15CellTypeOf (c : A15Cell) : FoamCellType := a15TypeOfCell c.2.2.2.val
def evalOp {C : Type} (M : CellCompleteFoam C) : FoamOp → M.Dart → M.Dart | .N, m => M.nextD m | .P, m => M.prevD m | .T, m => M.tau m | .S, m => M.sigma m
def evalWord {C : Type} (M : CellCompleteFoam C) : List FoamOp → M.Dart → M.Dart | [], m => m | op :: rest, m => evalWord M rest (evalOp M op m)
structure FoamHom {C1 C2 : Type} (F1 : CellCompleteFoam C1) (F2 : CellCompleteFoam C2) where
  toFun : F1.Dart → F2.Dart
  map_next : ∀ u, toFun (F1.nextD u) = F2.nextD (toFun u)
  map_prev : ∀ u, toFun (F1.prevD u) = F2.prevD (toFun u)
  map_tau : ∀ u, toFun (F1.tau u) = F2.tau (toFun u)
  map_sigma : ∀ u, toFun (F1.sigma u) = F2.sigma (toFun u)
def DartConnected {C : Type} (M : CellCompleteFoam C) : Prop := ∀ m1 m2 : M.Dart, ∃ w : List FoamOp, evalWord M w m1 = m2
theorem protoDarts_pos (tp : FoamCellType) : 0 < protoDarts tp := by cases tp <;> decide
def castDart {C : Type} {ct1 ct2 : C → FoamCellType} (h : ct1 = ct2) (u : CellDart ct1) : CellDart ct2 := h ▸ u
def a15CellOf (d : Nat) : Nat := if d < 60 then 0 else if d < 120 then 1 else 2 + (d - 120) / 72
def a15LocalOf (d : Nat) : Nat := if d < 60 then d else if d < 120 then d - 60 else (d - 120) % 72

/-- Exact 552-dart gluing involution and periodic shift vectors `(dx, dy, dz)` of geometric `A15`. -/
def a15SigmaArr : Array Nat := #[379,378,377,381,380,285,289,288,287,286,233,237,236,235,234,522,521,525,524,523,467,466,465,464,468,252,251,250,249,248,539,538,537,536,540,141,145,144,143,142,396,395,394,393,392,130,129,128,127,126,449,453,452,451,450,273,272,271,270,274,178,177,176,180,179,213,217,216,215,214,305,309,308,307,306,505,504,503,502,501,430,429,433,432,431,324,323,322,321,320,487,486,490,489,488,342,346,345,344,343,165,164,163,162,161,361,360,359,358,357,417,416,415,414,418,201,200,199,198,202,260,259,258,263,262,261,49,48,47,46,45,438,437,436,435,434,497,496,500,499,498,35,39,38,37,36,510,509,508,507,506,425,424,428,427,426,390,389,388,387,391,104,103,102,101,100,397,401,400,399,398,276,275,279,278,277,62,61,60,64,63,298,297,296,295,299,197,196,195,194,193,192,191,190,189,188,187,186,118,117,116,115,119,373,372,376,375,374,281,280,284,283,282,65,69,68,67,66,294,293,292,291,290,385,384,383,382,386,492,491,495,494,493,10,14,13,12,11,514,513,512,511,515,420,419,423,422,421,29,28,27,26,25,442,441,440,439,443,122,121,120,125,124,123,404,403,402,407,406,405,58,57,56,55,59,172,171,175,174,173,209,208,212,211,210,5,9,8,7,6,222,221,220,219,218,184,183,182,181,185,534,533,532,531,535,70,74,73,72,71,541,545,544,543,542,447,446,445,444,448,89,88,87,86,85,454,458,457,456,455,341,340,339,338,337,336,335,334,333,332,331,330,95,99,98,97,96,517,516,520,519,518,472,471,470,469,473,109,108,107,106,105,460,459,463,462,461,529,528,527,526,530,204,203,207,206,205,2,1,0,4,3,226,225,224,223,227,159,158,157,156,160,44,43,42,41,40,166,170,169,168,167,266,265,264,269,268,267,480,485,484,483,482,481,113,112,111,110,114,244,243,247,246,245,152,151,155,154,153,81,80,84,83,82,135,134,133,132,131,256,255,254,253,257,318,317,316,315,319,50,54,53,52,51,325,329,328,327,326,363,362,366,365,364,23,22,21,20,24,355,354,353,352,356,547,546,551,550,549,548,408,413,412,411,410,409,91,90,94,93,92,229,228,232,231,230,137,136,140,139,138,79,78,77,76,75,150,149,148,147,146,241,240,239,238,242,348,347,351,350,349,16,15,19,18,17,370,369,368,367,371,303,302,301,300,304,33,32,31,30,34,310,314,313,312,311,475,474,479,478,477,476]
def a15DxArr : Array Int := #[-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0]
def a15DyArr : Array Int := #[-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
def a15DzArr : Array Int := #[0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1]

def a15SigmaRaw (u : CellDart a15CellTypeOf) : CellDart a15CellTypeOf :=
  let ⟨(x, y, z, c), i⟩ := u; let g := a15CellOff c.val + i.val; let s := a15SigmaArr.getD g 0
  let c' := a15CellOf s; let loc' := a15LocalOf s
  let cFin : Fin 8 := if h : c' < 8 then ⟨c', h⟩ else ⟨0, by decide⟩
  let locFin : Fin (protoDarts (a15CellTypeOf (x + a15DxArr.getD g 0, y + a15DyArr.getD g 0, z + a15DzArr.getD g 0, cFin))) :=
    if h : loc' < protoDarts (a15TypeOfCell cFin.val) then ⟨loc', h⟩ else ⟨0, protoDarts_pos _⟩
  ⟨(x + a15DxArr.getD g 0, y + a15DyArr.getD g 0, z + a15DzArr.getD g 0, cFin), locFin⟩

def a15Root : CellDart a15CellTypeOf := ⟨(0, 0, 0, ⟨2, by decide⟩), ⟨0, by decide⟩⟩

/-- Canonical representatives of the 14 disjoint face orbits (`nextD`-cycles) of `Z14(0,12,2)`.
    Since `M.sigma_rev_next` preserves face orbits bijectively, `sharedZ14Faces M c1 c2` counts
    the exact number of distinct face orbits of `c1` glued to `c2`. -/
def z14FaceStarts : List Nat := [0, 6, 11, 16, 21, 26, 31, 36, 41, 46, 51, 56, 61, 66]
def sharedZ14Faces {C : Type} [DecidableEq C] (M : CellCompleteFoam C) (c1 c2 : C) : Nat :=
  z14FaceStarts.countP fun f =>
    if hf : f < protoDarts (M.cellTypeOf c1) then (M.cellTypeOf c1 == .Z14) && ((M.sigma ⟨c1, ⟨f, hf⟩⟩).1 == c2)
    else false

/-- **Theorem 2:** Exact hexagonal waist-belt rigidity on every hexagonal face. -/
theorem unique_hex_waist_belt_p2 {C : Type} (M : CellCompleteFoam C) (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist) (a : M.Dart) (ha : protoDeg (M.cellTypeOf a.1) a.2.val = 6) :
    let F := M.toSimpleFoamMap; let a1 := F.nextD a; let a2 := F.nextD a1; let a3 := F.nextD a2; let a4 := F.nextD a3; let a5 := F.nextD a4
    SimpleFoamMap.isA15BeltTuple (F.waistClass (F.waistDart a)) (F.waistClass (F.waistDart a1)) (F.waistClass (F.waistDart a2))
      (F.waistClass (F.waistDart a3)) (F.waistClass (F.waistDart a4)) (F.waistClass (F.waistDart a5)) = true := by sorry
/-- **Theorem 3:** Existence of a `CellCompleteFoam A15Cell` realizing `a15SigmaRaw`. -/
theorem a15Inf_is_valid_model_p2 :
    ∃ A : CellCompleteFoam A15Cell, ∃ hTp : A.cellTypeOf = a15CellTypeOf, ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u) := by sorry
/-- **Theorem 4:** Every `CellCompleteFoam A15Cell` realizing `a15SigmaRaw` satisfies `IsolatedZ12` and `MeridionalHexWaist`. -/
theorem a15Inf_isolated_and_meridional_p2 (A : CellCompleteFoam A15Cell) (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u)) : A.IsolatedZ12 ∧ A.MeridionalHexWaist := by sorry
/-- **Theorem 5 (Universal Covering Rigidity):** Every nonempty dart-connected `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist` receives a cell-type-preserving, dart-surjective, local-cell-bijective `FoamHom` from `A15`. -/
theorem every_nonempty_connected_model_covered_by_a15Inf_p2 {C : Type} (M : CellCompleteFoam C) (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (hConn : DartConnected M) (c0 : C) (A : CellCompleteFoam A15Cell) (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u)) :
    ∃ f : FoamHom A M, (∀ u, M.cellTypeOf (f.toFun u).1 = A.cellTypeOf u.1) ∧ (∀ m : M.Dart, ∃ u : A.Dart, f.toFun u = m) ∧
      (∀ c : A15Cell, let d0 : Fin (protoDarts (A.cellTypeOf c)) := ⟨0, protoDarts_pos _⟩; let cM : C := (f.toFun ⟨c, d0⟩).1
        (∀ i, (f.toFun ⟨c, i⟩).1 = cM) ∧ (∀ i j, f.toFun ⟨c, i⟩ = f.toFun ⟨c, j⟩ → i = j) ∧
        (∀ j : Fin (protoDarts (M.cellTypeOf cM)), ∃ i : Fin (protoDarts (A.cellTypeOf c)), f.toFun ⟨c, i⟩ = ⟨cM, j⟩)) := by sorry
/-- **Theorem 6 (Covering Homomorphism Uniqueness):** Any two `FoamHom` maps agreeing at `a15Root` coincide everywhere. -/
theorem a15Inf_covering_hom_unique_p2 {C : Type} (M : CellCompleteFoam C) (A : CellCompleteFoam A15Cell) (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u))
    (Φ Ψ : FoamHom A M) (hRoot : Φ.toFun (castDart hTp.symm a15Root) = Ψ.toFun (castDart hTp.symm a15Root)) : ∀ u : A.Dart, Φ.toFun u = Ψ.toFun u := by sorry
/-- **Theorem 7 (Sharpness of `MeridionalHexWaist`):** Existence of a dart-connected 8-cell pure-`Z14` `CellCompleteFoam (Fin 8)` (`n12 = 0`, vacuously `IsolatedZ12`, violating `n14 = 3 * n12`) violating `MeridionalHexWaist`, with zero self-contacts and 2 shared face orbits per distinct cell pair. -/
theorem meridional_waist_sharpness_counterexample :
    ∃ M : CellCompleteFoam (Fin 8), (∀ c, M.cellTypeOf c = .Z14) ∧ DartConnected M ∧ M.IsolatedZ12 ∧ ¬ M.MeridionalHexWaist ∧
      (∀ d : M.Dart, (M.sigma d).1 ≠ d.1) ∧ (∀ c1 c2 : Fin 8, c1 ≠ c2 → sharedZ14Faces M c1 c2 = 2) := by sorry

end A15UC
end KelvinA15
