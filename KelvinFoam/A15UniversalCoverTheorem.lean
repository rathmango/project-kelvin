module

public import KelvinFoam.A15UniversalCover

@[expose] public section

/-!
# Global Constructive Universal-Cover Rigidity Theorem (`Φ : a15Inf → M`)

Zero external dependencies, zero `sorry`, zero `native_decide` (pure Lean 4 kernel proofs only).

Proves that for ANY `CellCompleteFoam M` satisfying `IsolatedZ12` and `MeridionalHexWaist`:
1. `A15PhaseOK` (non-circular local `Z12`/`Z14` chart alignment) is preserved by `nextD`, `prevD`,
   `tau`, AND `sigma` across all `552` darts of `a15Inf`.
2. Every verified compact homotopy rewrite certificate (`cellEq`, `cancelFace`, `expandFace3C`) is
   100% sound on `A15PhaseOK`-aligned darts.
3. The constructive global covering map
     `Φ (x, y, z, d) := stepX^x (stepY^y (stepZ^z (evalWord (localWordOf d) m0)))`
   is the **unique** root-preserving dart homomorphism `a15Inf → M`, restricts to a **bijection**
   on every cell's dart star, and is **surjective** onto the connected component of `m0` in `M`.
4. `every_nonempty_connected_model_covered_by_a15Inf`: Every non-empty connected
   `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist` is a covering quotient
   of `a15Inf`.
-/

namespace KelvinFoam.A15UC

open KelvinFoam
open SimpleFoamMap
open CellCompleteFoam

section UniversalCoverSection
set_option maxRecDepth 4096
set_option maxHeartbeats 800000

/-! ### Part 4: `Aut+(Z12)`, `Aut+(Z14)`, `A15PhaseOK`, and Exact Transition Preservation -/

def z12NextFin (i : Fin 60) : Fin 60 := protoNextFin .Z12 i
def z12PrevFin (i : Fin 60) : Fin 60 := protoPrevFin .Z12 i
def z12TauFin (i : Fin 60) : Fin 60 := protoTauFin .Z12 i

theorem z12Aut_valid_bool :
    (List.range 60).all (fun q =>
      (List.range 60).all (fun i =>
        let y := z12AutFn q i
        y < 60 &&
        z12AutFn q (protoNext .Z12 i) == protoNext .Z12 y &&
        z12AutFn q (protoPrev .Z12 i) == protoPrev .Z12 y &&
        z12AutFn q (protoTau .Z12 i) == protoTau .Z12 y)) = true := by
  decide

theorem z14Aut_valid_bool :
    (List.range 12).all (fun a =>
      (List.range 72).all (fun i =>
        let y := z14AutFn a i
        y < 72 &&
        z14AutFn a (protoNext .Z14 i) == protoNext .Z14 y &&
        z14AutFn a (protoPrev .Z14 i) == protoPrev .Z14 y &&
        z14AutFn a (protoTau .Z14 i) == protoTau .Z14 y &&
        protoDeg .Z14 y == protoDeg .Z14 i)) = true := by
  decide

theorem z14Comp_valid_bool :
    (List.range 12).all (fun a =>
      (List.range 12).all (fun b =>
        let c := z14CompFn a b
        c < 12 && (List.range 72).all (fun i => z14AutFn c i == z14AutFn a (z14AutFn b i)))) = true := by
  decide

theorem z12Comp_valid_bool :
    (List.range 60).all (fun a =>
      (List.range 60).all (fun b =>
        let c := z12CompFn a b
        c < 60 && z12AutFn c 0 == z12AutFn a (z12AutFn b 0))) = true := by
  decide

def z12AutFin (q : Fin 60) (i : Fin 60) : Fin 60 :=
  ⟨z12AutFn q.val i.val, by
    have h := all_range_spec (all_range_spec z12Aut_valid_bool q.isLt) i.isLt
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact h.1.1.1⟩

def z14AutFin (a : Fin 12) (i : Fin 72) : Fin 72 :=
  ⟨z14AutFn a.val i.val, by
    have h := all_range_spec (all_range_spec z14Aut_valid_bool a.isLt) i.isLt
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact h.1.1.1.1⟩

def z14CompFin (a b : Fin 12) : Fin 12 :=
  ⟨z14CompFn a.val b.val, by
    have h := all_range_spec (all_range_spec z14Comp_valid_bool a.isLt) b.isLt
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h; exact h.1⟩

def z12CompFin (a b : Fin 60) : Fin 60 :=
  ⟨z12CompFn a.val b.val, by
    have h := all_range_spec (all_range_spec z12Comp_valid_bool a.isLt) b.isLt
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h; exact h.1⟩

theorem z12AutFin_next (q i : Fin 60) : z12AutFin q (z12NextFin i) = z12NextFin (z12AutFin q i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z12Aut_valid_bool q.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.1.2

theorem z12AutFin_prev (q i : Fin 60) : z12AutFin q (z12PrevFin i) = z12PrevFin (z12AutFin q i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z12Aut_valid_bool q.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.2

theorem z12AutFin_tau (q i : Fin 60) : z12AutFin q (z12TauFin i) = z12TauFin (z12AutFin q i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z12Aut_valid_bool q.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.2

def runZ12WordNat : List FoamOp → Nat → Nat
  | [], x => x
  | .N :: r, x => runZ12WordNat r (protoNext .Z12 x)
  | .P :: r, x => runZ12WordNat r (protoPrev .Z12 x)
  | .T :: r, x => runZ12WordNat r (protoTau .Z12 x)
  | .S :: r, x => runZ12WordNat r x

def runZ12WordFin : List FoamOp → Fin 60 → Fin 60
  | [], x => x
  | .N :: r, x => runZ12WordFin r (z12NextFin x)
  | .P :: r, x => runZ12WordFin r (z12PrevFin x)
  | .T :: r, x => runZ12WordFin r (z12TauFin x)
  | .S :: r, x => runZ12WordFin r x

theorem runZ12WordFin_val (w : List FoamOp) (x : Fin 60) :
    (runZ12WordFin w x).val = runZ12WordNat w x.val := by
  induction w generalizing x with
  | nil => rfl
  | cons op r ih => cases op <;> exact ih _

theorem z12_inCellWord_reaches_all :
    (List.range 60).all (fun i => runZ12WordNat (inCellWord 0 i) 0 == i) = true := by
  decide

theorem z12_comm_unique (f g : Fin 60 → Fin 60)
    (hfN : ∀ x, f (z12NextFin x) = z12NextFin (f x))
    (hfP : ∀ x, f (z12PrevFin x) = z12PrevFin (f x))
    (hfT : ∀ x, f (z12TauFin x) = z12TauFin (f x))
    (hgN : ∀ x, g (z12NextFin x) = z12NextFin (g x))
    (hgP : ∀ x, g (z12PrevFin x) = z12PrevFin (g x))
    (hgT : ∀ x, g (z12TauFin x) = z12TauFin (g x))
    (h0 : f ⟨0, by decide⟩ = g ⟨0, by decide⟩) (i : Fin 60) : f i = g i := by
  have hcomm : ∀ (h : Fin 60 → Fin 60),
      (∀ x, h (z12NextFin x) = z12NextFin (h x)) →
      (∀ x, h (z12PrevFin x) = z12PrevFin (h x)) →
      (∀ x, h (z12TauFin x) = z12TauFin (h x)) →
      ∀ w x, h (runZ12WordFin w x) = runZ12WordFin w (h x) := by
    intro h hN hP hT w; induction w with
    | nil => intro _; rfl
    | cons op r ih =>
      intro x; cases op with
      | N => dsimp only [runZ12WordFin]; rw [ih, hN]
      | P => dsimp only [runZ12WordFin]; rw [ih, hP]
      | T => dsimp only [runZ12WordFin]; rw [ih, hT]
      | S => dsimp only [runZ12WordFin]; exact ih x
  have hi : runZ12WordFin (inCellWord 0 i.val) ⟨0, by decide⟩ = i := by
    apply Fin.ext
    rw [runZ12WordFin_val]
    have h := all_range_spec z12_inCellWord_reaches_all i.isLt
    exact beq_iff_eq.mp h
  rw [← hi, hcomm f hfN hfP hfT, hcomm g hgN hgP hgT, h0]

theorem z12AutFin_comp (a b : Fin 60) (i : Fin 60) :
    z12AutFin (z12CompFin a b) i = z12AutFin a (z12AutFin b i) := by
  apply z12_comm_unique (z12AutFin (z12CompFin a b)) (fun x => z12AutFin a (z12AutFin b x))
  · exact z12AutFin_next _
  · exact z12AutFin_prev _
  · exact z12AutFin_tau _
  · intro x; rw [z12AutFin_next, z12AutFin_next]
  · intro x; rw [z12AutFin_prev, z12AutFin_prev]
  · intro x; rw [z12AutFin_tau, z12AutFin_tau]
  · apply Fin.ext
    have h := all_range_spec (all_range_spec z12Comp_valid_bool a.isLt) b.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    exact h.2

theorem z14AutFin_comp (a b : Fin 12) (i : Fin 72) :
    z14AutFin (z14CompFin a b) i = z14AutFin a (z14AutFin b i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z14Comp_valid_bool a.isLt) b.isLt
  simp only [Bool.and_eq_true] at h
  have hi := all_range_spec h.2 i.isLt
  simpa [z14AutFin, z14CompFin] using hi

theorem z14AutFin_next (a : Fin 12) (i : Fin 72) : z14AutFin a (z14NextFin i) = z14NextFin (z14AutFin a i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z14Aut_valid_bool a.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.1.1.2

theorem z14AutFin_prev (a : Fin 12) (i : Fin 72) : z14AutFin a (z14PrevFin i) = z14PrevFin (z14AutFin a i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z14Aut_valid_bool a.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.1.2

theorem z14AutFin_tau (a : Fin 12) (i : Fin 72) : z14AutFin a (z14TauFin i) = z14TauFin (z14AutFin a i) := by
  apply Fin.ext
  have h := all_range_spec (all_range_spec z14Aut_valid_bool a.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.1.2

theorem z14AutFin_deg (a : Fin 12) (i : Fin 72) : protoDeg .Z14 (z14AutFin a i).val = protoDeg .Z14 i.val := by
  have h := all_range_spec (all_range_spec z14Aut_valid_bool a.isLt) i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact h.2

-- Sharp transitivity finders!
theorem z12Find0_valid_bool :
    (List.range 60).all (fun x =>
      let q := z12Find0Tree.getD x 0
      q < 60 && z12AutFn q 0 == x) = true := by decide

theorem z14Find6_valid_bool :
    (List.range 72).all (fun x =>
      if protoTwinDeg .Z14 x == 6 then
        let a := z14Find6Tree.getD x 0
        a < 12 && z14AutFn a 6 == x
      else true) = true := by decide

-- Fast O(60^2) / O(12^2) bijectivity and injectivity via explicit group inverses!
def z12InvNat (q : Nat) : Nat :=
  ((List.range 60).find? (fun p => z12CompFn p q == 0)).getD 0

def z14InvNat (a : Nat) : Nat :=
  ((List.range 12).find? (fun b => z14CompFn b a == 0)).getD 0

theorem z12Inv_valid_bool :
    (List.range 60).all (fun q =>
      let p := z12InvNat q
      p < 60 && z12CompFn p q == 0 && z12CompFn q p == 0) = true := by decide

theorem z14Inv_valid_bool :
    (List.range 12).all (fun a =>
      let b := z14InvNat a
      b < 12 && z14CompFn b a == 0 && z14CompFn a b == 0) = true := by decide

theorem z12Aut0_id_bool : (List.range 60).all (fun i => z12AutFn 0 i == i) = true := by decide
theorem z14Aut0_id_bool : (List.range 72).all (fun i => z14AutFn 0 i == i) = true := by decide

theorem z12AutFn_inj (q : Fin 60) {x y : Nat} (hx : x < 60) (hy : y < 60)
    (heq : z12AutFn q.val x = z12AutFn q.val y) : x = y := by
  have hi := all_range_spec z12Inv_valid_bool q.isLt
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hi
  let p : Fin 60 := ⟨z12InvNat q.val, hi.1.1⟩
  have hL : z12AutFin p (z12AutFin q ⟨x, hx⟩) = ⟨x, hx⟩ := by
    rw [← z12AutFin_comp]
    apply Fin.ext
    have hc : (z12CompFin p q).val = 0 := hi.1.2
    simpa [z12AutFin, hc] using beq_iff_eq.mp (all_range_spec z12Aut0_id_bool hx)
  have hR : z12AutFin p (z12AutFin q ⟨y, hy⟩) = ⟨y, hy⟩ := by
    rw [← z12AutFin_comp]
    apply Fin.ext
    have hc : (z12CompFin p q).val = 0 := hi.1.2
    simpa [z12AutFin, hc] using beq_iff_eq.mp (all_range_spec z12Aut0_id_bool hy)
  have hxy : z12AutFin q ⟨x, hx⟩ = z12AutFin q ⟨y, hy⟩ := Fin.ext heq
  have := congrArg (z12AutFin p) hxy
  rw [hL, hR] at this
  exact congrArg Fin.val this

theorem z12AutFn_surj (q : Fin 60) {y : Nat} (hy : y < 60) :
    ∃ x, x < 60 ∧ z12AutFn q.val x = y := by
  have hi := all_range_spec z12Inv_valid_bool q.isLt
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hi
  let p : Fin 60 := ⟨z12InvNat q.val, hi.1.1⟩
  let x := z12AutFin p ⟨y, hy⟩
  refine ⟨x.val, x.isLt, ?_⟩
  have h1 : z12AutFn q.val x.val = (z12AutFin (z12CompFin q p) ⟨y, hy⟩).val :=
    congrArg Fin.val (z12AutFin_comp q p ⟨y, hy⟩).symm
  have hc : (z12CompFin q p).val = 0 := hi.2
  have h0 : z12AutFn 0 y = y := beq_iff_eq.mp (all_range_spec z12Aut0_id_bool hy)
  calc z12AutFn q.val x.val = z12AutFn (z12CompFin q p).val y := h1
    _ = z12AutFn 0 y := by rw [hc]
    _ = y := h0

theorem z14AutFn_inj (a : Fin 12) {x y : Nat} (hx : x < 72) (hy : y < 72)
    (heq : z14AutFn a.val x = z14AutFn a.val y) : x = y := by
  have hi := all_range_spec z14Inv_valid_bool a.isLt
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hi
  let b : Fin 12 := ⟨z14InvNat a.val, hi.1.1⟩
  have hL : z14AutFin b (z14AutFin a ⟨x, hx⟩) = ⟨x, hx⟩ := by
    rw [← z14AutFin_comp]
    apply Fin.ext
    have hc : (z14CompFin b a).val = 0 := hi.1.2
    simpa [z14AutFin, hc] using beq_iff_eq.mp (all_range_spec z14Aut0_id_bool hx)
  have hR : z14AutFin b (z14AutFin a ⟨y, hy⟩) = ⟨y, hy⟩ := by
    rw [← z14AutFin_comp]
    apply Fin.ext
    have hc : (z14CompFin b a).val = 0 := hi.1.2
    simpa [z14AutFin, hc] using beq_iff_eq.mp (all_range_spec z14Aut0_id_bool hy)
  have hxy : z14AutFin a ⟨x, hx⟩ = z14AutFin a ⟨y, hy⟩ := Fin.ext heq
  have := congrArg (z14AutFin b) hxy
  rw [hL, hR] at this
  exact congrArg Fin.val this

theorem z14AutFn_surj (a : Fin 12) {y : Nat} (hy : y < 72) :
    ∃ x, x < 72 ∧ z14AutFn a.val x = y := by
  have hi := all_range_spec z14Inv_valid_bool a.isLt
  simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at hi
  let b : Fin 12 := ⟨z14InvNat a.val, hi.1.1⟩
  let x := z14AutFin b ⟨y, hy⟩
  refine ⟨x.val, x.isLt, ?_⟩
  have h1 : z14AutFn a.val x.val = (z14AutFin (z14CompFin a b) ⟨y, hy⟩).val :=
    congrArg Fin.val (z14AutFin_comp a b ⟨y, hy⟩).symm
  have hc : (z14CompFin a b).val = 0 := hi.2
  have h0 : z14AutFn 0 y = y := beq_iff_eq.mp (all_range_spec z14Aut0_id_bool hy)
  calc z14AutFn a.val x.val = z14AutFn (z14CompFin a b).val y := h1
    _ = z14AutFn 0 y := by rw [hc]
    _ = y := h0

namespace CellCompleteFoam

variable {C : Type} (M : CellCompleteFoam C)

theorem dart_val_lt (d : M.Dart) {tp : FoamCellType} (htp : M.cellTypeOf d.1 = tp) :
    d.2.val < protoDarts tp := by
  have h := d.2.isLt
  rw [← htp]
  exact h

theorem dart_waistClass_eq (d : M.Dart) {tp : FoamCellType} {wc : WaistClass}
    (htp : M.cellTypeOf d.1 = tp) (hw : M.toSimpleFoamMap.waistClass d = wc) :
    waistClassOf tp d.2.val = wc := by
  have h : waistClassOf (M.cellTypeOf d.1) d.2.val = wc := hw
  generalize d.2.val = n at h ⊢
  rw [htp] at h
  exact h

theorem dart_deg_eq (d : M.Dart) {tp : FoamCellType} {k : Nat}
    (htp : M.cellTypeOf d.1 = tp) (hd : M.toSimpleFoamMap.dartDeg d = k) :
    protoDeg tp d.2.val = k := by
  have h : protoDeg (M.cellTypeOf d.1) d.2.val = k := hd
  generalize d.2.val = n at h ⊢
  rw [htp] at h
  exact h

theorem dart_twinDeg_eq (d : M.Dart) {tp : FoamCellType} {k : Nat}
    (htp : M.cellTypeOf d.1 = tp) (hd : M.toSimpleFoamMap.twinDeg d = k) :
    protoTwinDeg tp d.2.val = k := by
  have h : protoTwinDeg (M.cellTypeOf d.1) d.2.val = k := hd
  generalize d.2.val = n at h ⊢
  rw [htp] at h
  exact h

theorem tau_invol' (d : M.Dart) : M.tau (M.tau d) = d := M.toSimpleFoamMap.tau_invol d
theorem next_prev' (d : M.Dart) : M.nextD (M.prevD d) = d := M.toSimpleFoamMap.next_prev d
theorem prev_next' (d : M.Dart) : M.prevD (M.nextD d) = d := M.toSimpleFoamMap.prev_next d
theorem sigma_next' (d : M.Dart) : M.sigma (M.nextD d) = M.prevD (M.sigma d) := M.sigma_rev_next d
theorem sigma_prev' (d : M.Dart) : M.sigma (M.prevD d) = M.nextD (M.sigma d) := M.toSimpleFoamMap.sigma_rev_prev d
theorem twinDeg_def (d : M.Dart) : M.toSimpleFoamMap.twinDeg d = M.toSimpleFoamMap.dartDeg (M.tau d) :=
  M.toSimpleFoamMap.twinDeg_eq d

def mkZ12 (c : C) (htp : M.cellTypeOf c = .Z12) (i : Fin 60) : M.Dart :=
  ⟨c, ⟨i.val, by rw [htp]; exact i.isLt⟩⟩

theorem mkZ12_next (c : C) (htp : M.cellTypeOf c = .Z12) (i : Fin 60) :
    M.nextD (M.mkZ12 c htp i) = M.mkZ12 c htp (z12NextFin i) :=
  cellDart_ext_same (by simp [mkZ12, z12NextFin, protoNextFin, htp])

theorem mkZ12_prev (c : C) (htp : M.cellTypeOf c = .Z12) (i : Fin 60) :
    M.prevD (M.mkZ12 c htp i) = M.mkZ12 c htp (z12PrevFin i) :=
  cellDart_ext_same (by simp [mkZ12, z12PrevFin, protoPrevFin, htp])

theorem mkZ12_tau (c : C) (htp : M.cellTypeOf c = .Z12) (i : Fin 60) :
    M.tau (M.mkZ12 c htp i) = M.mkZ12 c htp (z12TauFin i) :=
  cellDart_ext_same (by simp [mkZ12, z12TauFin, protoTauFin, htp])

theorem mkZ14_prev (c : C) (htp : M.cellTypeOf c = .Z14) (i : Fin 72) :
    M.prevD (M.mkZ14 c htp i) = M.mkZ14 c htp (z14PrevFin i) :=
  cellDart_ext_same (by simp [mkZ14, z14PrevFin, protoPrevFin, htp])

def prevN : Nat → M.Dart → M.Dart
  | 0, d => d
  | k + 1, d => M.prevD (prevN k d)

theorem prevN_cell (k : Nat) (d : M.Dart) : (M.prevN k d).1 = d.1 := by
  induction k with
  | zero => rfl
  | succ k ih => exact ih

theorem nextN_cell (k : Nat) (d : M.Dart) : (M.nextN k d).1 = d.1 := by
  induction k with
  | zero => rfl
  | succ k ih => exact ih

theorem sigma_nextN (k : Nat) (d : M.Dart) :
    M.sigma (M.nextN k d) = M.prevN k (M.sigma d) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    dsimp only [nextN, prevN]
    rw [M.sigma_next', ih]

theorem sigma_prevN (k : Nat) (d : M.Dart) :
    M.sigma (M.prevN k d) = M.nextN k (M.sigma d) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    dsimp only [nextN, prevN]
    rw [M.sigma_prev', ih]

end CellCompleteFoam

variable {C : Type} (M : CellCompleteFoam C)

/-- Non-circular canonical `A15` alignment of a `Z14` cell `c` at `a : Fin 12`. -/
def Z14Aligned (c : C) (a : Fin 12) : Prop :=
  ∃ htp : M.cellTypeOf c = .Z14,
    M.cellTypeOf (M.sigma (M.mkZ14 c htp (z14AutFin a ⟨6, by decide⟩))).1 = .Z12

/-- Non-circular canonical `A15` alignment of a `Z12` cell `c` at `q : Fin 60`. -/
def Z12Aligned (c : C) (q : Fin 60) : Prop :=
  ∃ htp : M.cellTypeOf c = .Z12,
    M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨0, by decide⟩))) = 6

/-- `Stab_A15(Z14)` = `{0, 3, 8, 11}` preserves `Z14Aligned`! -/
theorem z14Aligned_stab (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {c : C} {a : Fin 12} (hA : Z14Aligned M c a)
    (s : Fin 12) (hs : s.val = 0 ∨ s.val = 3 ∨ s.val = 8 ∨ s.val = 11) :
    Z14Aligned M c (z14CompFin a s) := by
  rcases hA with ⟨htp, h6⟩
  refine ⟨htp, ?_⟩
  rw [z14AutFin_comp]
  let h0 : Fin 72 := z14AutFin a ⟨0, by decide⟩
  have hdeg0 : protoDeg .Z14 h0.val = 6 := by
    have hd := z14AutFin_deg a ⟨0, by decide⟩
    exact hd.trans (by decide)
  have htau0 : M.tau (M.mkZ14 c htp h0) = M.mkZ14 c htp (z14AutFin a ⟨6, by decide⟩) := by
    rw [M.mkZ14_tau]
    apply cellDart_ext_same
    have h : z14AutFin a (z14TauFin ⟨0, by decide⟩) = z14TauFin (z14AutFin a ⟨0, by decide⟩) :=
      z14AutFin_tau a ⟨0, by decide⟩
    have h06 : z14TauFin ⟨0, by decide⟩ = ⟨6, by decide⟩ := rfl
    rw [h06] at h
    exact (congrArg Fin.val h).symm
  have hz0 : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp h0))).1 = .Z12 := by
    rw [htau0]; exact h6
  rcases hs with h0v | h3v | h8v | h11v
  · have : s = ⟨0, by decide⟩ := Fin.ext h0v; subst this
    have : z14AutFin ⟨0, by decide⟩ ⟨6, by decide⟩ = ⟨6, by decide⟩ := by decide
    rw [this]; exact h6
  · have : s = ⟨3, by decide⟩ := Fin.ext h3v; subst this
    have htop := M.z14_hex_waist_3cases hIso hMer c htp h0 hdeg0
    have h3 : M.cellTypeOf (M.sigma (M.tau (M.nextN 3 (M.mkZ14 c htp h0)))).1 = .Z12 := by
      rcases htop with p0 | p1 | p2
      · exact p0.2.2.2.1
      · have p : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp h0))).1 = .Z14 := p1.1
        rw [hz0] at p; cases p
      · have p : M.cellTypeOf (M.sigma (M.tau (M.mkZ14 c htp h0))).1 = .Z14 := p2.1
        rw [hz0] at p; cases p
    have heq : M.tau (M.nextN 3 (M.mkZ14 c htp h0)) = M.mkZ14 c htp (z14AutFin a (z14AutFin ⟨3, by decide⟩ ⟨6, by decide⟩)) := by
      dsimp only [nextN, h0]
      rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau]
      rw [← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_tau]
      exact cellDart_ext_same (by
        have h : z14TauFin (z14NextFin (z14NextFin (z14NextFin ⟨0, by decide⟩))) =
                 z14AutFin ⟨3, by decide⟩ ⟨6, by decide⟩ := by decide
        rw [h])
    rw [← heq]; exact h3
  · have : s = ⟨8, by decide⟩ := Fin.ext h8v; subst this
    have hanti := M.antipodal_hex_screw90_forced hIso hMer c htp h0 hdeg0 hz0
    have h_eq_anti : (⟨z14AntiFreeDart h0.val, z14AntiFreeDart_lt h0.val⟩ : Fin 72) =
        z14AutFin a ⟨68, by decide⟩ ∨
        (⟨z14AntiFreeDart h0.val, z14AntiFreeDart_lt h0.val⟩ : Fin 72) =
        z14AutFin a ⟨71, by decide⟩ := by
      have hb : (List.range 12).all (fun av =>
          let hv := z14AntiFreeDart (z14AutFn av 0)
          hv == z14AutFn av 68 || hv == z14AutFn av 71) = true := by decide
      have h1 := all_range_spec hb a.isLt
      simp only [Bool.or_eq_true, beq_iff_eq] at h1
      rcases h1 with l | r
      · left; exact Fin.ext l
      · right; exact Fin.ext r
    have h_s8 : z14AutFin ⟨8, by decide⟩ ⟨6, by decide⟩ = z14TauFin ⟨68, by decide⟩ := by decide
    have h_s11 : z14TauFin (z14NextFin (z14NextFin (z14NextFin ⟨71, by decide⟩))) = z14TauFin ⟨68, by decide⟩ := by decide
    rw [h_s8, z14AutFin_tau]
    rcases h_eq_anti with hl | hr
    · have := hanti.1; rw [hl, M.mkZ14_tau] at this; exact this
    · have := hanti.2.2.2.1; dsimp only [nextN] at this
      rw [hr, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau] at this
      rw [← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_tau] at this
      rw [h_s11] at this; rw [← z14AutFin_tau]; exact this
  · have : s = ⟨11, by decide⟩ := Fin.ext h11v; subst this
    have hanti := M.antipodal_hex_screw90_forced hIso hMer c htp h0 hdeg0 hz0
    have h_eq_anti : (⟨z14AntiFreeDart h0.val, z14AntiFreeDart_lt h0.val⟩ : Fin 72) =
        z14AutFin a ⟨68, by decide⟩ ∨
        (⟨z14AntiFreeDart h0.val, z14AntiFreeDart_lt h0.val⟩ : Fin 72) =
        z14AutFin a ⟨71, by decide⟩ := by
      have hb : (List.range 12).all (fun av =>
          let hv := z14AntiFreeDart (z14AutFn av 0)
          hv == z14AutFn av 68 || hv == z14AutFn av 71) = true := by decide
      have h1 := all_range_spec hb a.isLt
      simp only [Bool.or_eq_true, beq_iff_eq] at h1
      rcases h1 with l | r
      · left; exact Fin.ext l
      · right; exact Fin.ext r
    have h_s11 : z14AutFin ⟨11, by decide⟩ ⟨6, by decide⟩ = z14TauFin ⟨71, by decide⟩ := by decide
    have h_n3 : z14TauFin (z14NextFin (z14NextFin (z14NextFin ⟨68, by decide⟩))) = z14TauFin ⟨71, by decide⟩ := by decide
    rw [h_s11, z14AutFin_tau]
    rcases h_eq_anti with hl | hr
    · have := hanti.2.2.2.1; dsimp only [nextN] at this
      rw [hl, M.mkZ14_next, M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau] at this
      rw [← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_tau] at this
      rw [h_n3] at this; rw [← z14AutFin_tau]; exact this
    · have := hanti.1; rw [hr, M.mkZ14_tau] at this; exact this

-- Three tiny universal Z12 hex-rim propagation rules!
theorem z14_m1_m2_twin_hex_bool :
    (List.range 72).all (fun c =>
      let ok1 := if waistClassOf .Z14 c == .wM1 then
        protoTwinDeg .Z14 (protoNext .Z14 (protoNext .Z14 (protoTau .Z14 (protoPrev .Z14 c)))) == 6
        else true
      let ok2 := if waistClassOf .Z14 c == .wM2 then
        protoTwinDeg .Z14 (protoPrev .Z14 (protoPrev .Z14 (protoTau .Z14 (protoNext .Z14 c)))) == 6
        else true
      ok1 && ok2) = true := by decide

theorem z12_hr_step_tau (u : M.Dart) (h6 : M.toSimpleFoamMap.twinDeg (M.sigma u) = 6) :
    M.toSimpleFoamMap.twinDeg (M.sigma (M.tau u)) = 6 := by
  have hdeg_h : M.toSimpleFoamMap.dartDeg (M.tau (M.sigma u)) = 6 := by
    rw [← M.twinDeg_def]; exact h6
  rw [M.twinDeg_def]
  have hsw : M.tau (M.sigma (M.tau u)) = M.sigma (M.tau (M.sigma u)) :=
    (M.toSimpleFoamMap.edge_3cycle_swap u).symm
  rw [hsw]
  simpa [SimpleFoamMap.dartDeg, toSimpleFoamMap, M.sigma_deg] using hdeg_h

theorem z12_hr_step_next (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (u : M.Dart) (huZ12 : M.cellTypeOf u.1 = .Z12) (h6 : M.toSimpleFoamMap.twinDeg (M.sigma u) = 6) :
    M.toSimpleFoamMap.twinDeg (M.sigma (M.prevD (M.prevD (M.tau (M.nextD u))))) = 6 := by
  let h := M.tau (M.sigma u)
  have hh6 : M.toSimpleFoamMap.dartDeg h = 6 := by
    rw [← M.twinDeg_def]; exact h6
  have hwu : M.toSimpleFoamMap.waistDart h = u := by
    change M.sigma (M.tau (M.tau (M.sigma u))) = u
    rw [M.tau_invol', M.sigma_invol]
  have hpair := M.toSimpleFoamMap.waist_pair_valid hIso hMer hh6
  have hw0 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart h) = .wZ12 := by
    rw [hwu]; exact (M.waistClass_eq_wZ12_iff u).mpr huZ12
  rw [hw0] at hpair
  have hw1 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.nextD h)) = .wM1 :=
    validPair_next_Z12 hpair
  let c1 := M.toSimpleFoamMap.waistDart (M.nextD h)
  have hgl : M.sigma (M.tau (M.nextD u)) = M.tau (M.prevD c1) := by
    have h0 := M.toSimpleFoamMap.waist_shared_face_gluing hh6
    change M.sigma (M.tau (M.nextD (M.toSimpleFoamMap.waistDart h))) = M.tau (M.prevD c1) at h0
    rw [hwu] at h0; exact h0
  have hs2 : M.sigma (M.prevD (M.prevD (M.tau (M.nextD u)))) = M.nextD (M.nextD (M.tau (M.prevD c1))) := by
    rw [M.sigma_prev', M.sigma_prev', hgl]
  rw [hs2]
  have htp1 : M.cellTypeOf c1.1 = .Z14 := by
    cases ht : M.cellTypeOf c1.1 with
    | Z14 => rfl
    | Z12 =>
      have := (M.waistClass_eq_wZ12_iff c1).mpr ht
      rw [hw1] at this; cases this
  have hlt1 : c1.2.val < 72 := M.dart_val_lt c1 htp1
  have hp := all_range_spec z14_m1_m2_twin_hex_bool hlt1
  have hwc1 : waistClassOf .Z14 c1.2.val = .wM1 := M.dart_waistClass_eq c1 htp1 hw1
  simp only [Bool.and_eq_true, hwc1, beq_self_eq_true, ↓reduceIte, beq_iff_eq] at hp
  have htp_rhs : M.cellTypeOf (M.nextD (M.nextD (M.tau (M.prevD c1)))).1 = .Z14 := htp1
  have hloc_rhs : (M.nextD (M.nextD (M.tau (M.prevD c1)))).2.val =
      protoNext .Z14 (protoNext .Z14 (protoTau .Z14 (protoPrev .Z14 c1.2.val))) := by
    simp [CellCompleteFoam.nextD, CellCompleteFoam.prevD, CellCompleteFoam.tau, protoNextFin, protoPrevFin, protoTauFin, htp1]
  simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, htp_rhs, hloc_rhs] using hp.1

theorem z12_hr_step_prev (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (u : M.Dart) (huZ12 : M.cellTypeOf u.1 = .Z12) (h6 : M.toSimpleFoamMap.twinDeg (M.sigma u) = 6) :
    M.toSimpleFoamMap.twinDeg (M.sigma (M.nextD (M.nextD (M.tau (M.prevD u))))) = 6 := by
  let h := M.tau (M.sigma u)
  have hh6 : M.toSimpleFoamMap.dartDeg h = 6 := by
    rw [← M.twinDeg_def]; exact h6
  let hp := M.prevD h
  have hhp6 : M.toSimpleFoamMap.dartDeg hp = 6 := by
    have hcyc := M.nextD_hex_cyc6 h (by simpa [SimpleFoamMap.dartDeg, toSimpleFoamMap] using hh6)
    have hp_eq : hp = M.nextD (M.nextD (M.nextD (M.nextD (M.nextD h)))) := by
      have := congrArg M.prevD hcyc
      have hpn : M.prevD (M.nextD (M.nextD (M.nextD (M.nextD (M.nextD (M.nextD h)))))) =
          M.nextD (M.nextD (M.nextD (M.nextD (M.nextD h)))) := M.prev_next' _
      rw [hpn] at this; exact this.symm
    rw [hp_eq]
    exact M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6
      (M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6 hh6))))
  have hnhp : M.nextD hp = h := M.next_prev' h
  have hwu : M.toSimpleFoamMap.waistDart h = u := by
    change M.sigma (M.tau (M.tau (M.sigma u))) = u
    rw [M.tau_invol', M.sigma_invol]
  have hpair := M.toSimpleFoamMap.waist_pair_valid hIso hMer hhp6
  have hw_next : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.nextD hp)) = .wZ12 := by
    rw [hnhp, hwu]; exact (M.waistClass_eq_wZ12_iff u).mpr huZ12
  rw [show M.toSimpleFoamMap.nextD hp = M.nextD hp from rfl, hw_next] at hpair
  let c5 := M.toSimpleFoamMap.waistDart hp
  have hw5 : M.toSimpleFoamMap.waistClass c5 = .wM2 := by
    cases hw : M.toSimpleFoamMap.waistClass c5 <;> simp [c5, hw, validPair, wcHead3, wcTail3] at hpair ⊢
  have hgl : M.sigma (M.tau (M.prevD u)) = M.tau (M.nextD c5) := by
    have h0 := M.toSimpleFoamMap.waist_shared_face_gluing hhp6
    change M.sigma (M.tau (M.nextD c5)) = M.tau (M.prevD (M.toSimpleFoamMap.waistDart (M.nextD hp))) at h0
    rw [hnhp, hwu] at h0
    have h2 := congrArg M.sigma h0
    rw [M.sigma_invol] at h2
    exact h2.symm
  have hs2 : M.sigma (M.nextD (M.nextD (M.tau (M.prevD u)))) = M.prevD (M.prevD (M.tau (M.nextD c5))) := by
    rw [M.sigma_next', M.sigma_next', hgl]
  rw [hs2]
  have htp5 : M.cellTypeOf c5.1 = .Z14 := by
    cases ht : M.cellTypeOf c5.1 with
    | Z14 => rfl
    | Z12 =>
      have := (M.waistClass_eq_wZ12_iff c5).mpr ht
      rw [hw5] at this; cases this
  have hlt5 : c5.2.val < 72 := M.dart_val_lt c5 htp5
  have hpb := all_range_spec z14_m1_m2_twin_hex_bool hlt5
  have hwc5 : waistClassOf .Z14 c5.2.val = .wM2 := M.dart_waistClass_eq c5 htp5 hw5
  simp only [Bool.and_eq_true, hwc5, beq_self_eq_true, ↓reduceIte, beq_iff_eq] at hpb
  have htp_rhs : M.cellTypeOf (M.prevD (M.prevD (M.tau (M.nextD c5)))).1 = .Z14 := htp5
  have hloc_rhs : (M.prevD (M.prevD (M.tau (M.nextD c5)))).2.val =
      protoPrev .Z14 (protoPrev .Z14 (protoTau .Z14 (protoNext .Z14 c5.2.val))) := by
    simp [CellCompleteFoam.nextD, CellCompleteFoam.prevD, CellCompleteFoam.tau, protoNextFin, protoPrevFin, protoTauFin, htp5]
  simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, htp_rhs, hloc_rhs] using hpb.2

/-- Propagate `Z12Aligned` across all 12 `Stab_A15(Z12)` elements `[0, 5, 13, 19, 21, 27, 31, 35, 42, 49, 53, 58]`! -/
theorem z12Aligned_stab (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {c : C} {q : Fin 60} (hQ : Z12Aligned M c q)
    (s : Fin 60) (hs : s.val ∈ z12HexRimDarts) :
    Z12Aligned M c (z12CompFin q s) := by
  rcases hQ with ⟨htp, h0⟩
  refine ⟨htp, ?_⟩
  rw [z12AutFin_comp]
  -- Helper: step along T, N, P on Fin 60 inside z12AutFin q!
  have mk_ok : ∀ i : Fin 60,
      M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q i))) = 6 →
      M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q (z12TauFin i)))) = 6 ∧
      M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q (z12PrevFin (z12PrevFin (z12TauFin (z12NextFin i))))))) = 6 ∧
      M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q (z12NextFin (z12NextFin (z12TauFin (z12PrevFin i))))))) = 6 := by
    intro i hi
    refine ⟨?_, ?_, ?_⟩
    · rw [z12AutFin_tau, ← M.mkZ12_tau]; exact z12_hr_step_tau M _ hi
    · rw [z12AutFin_prev, z12AutFin_prev, z12AutFin_tau, z12AutFin_next,
          ← M.mkZ12_prev, ← M.mkZ12_prev, ← M.mkZ12_tau, ← M.mkZ12_next]
      exact z12_hr_step_next M hIso hMer _ htp hi
    · rw [z12AutFin_next, z12AutFin_next, z12AutFin_tau, z12AutFin_prev,
          ← M.mkZ12_next, ← M.mkZ12_next, ← M.mkZ12_tau, ← M.mkZ12_prev]
      exact z12_hr_step_prev M hIso hMer _ htp hi
  -- Derive all 12 darts in BFS order: 0 -> 5, 13, 27 -> 19, 35, 31, 49, 53, 21 -> 42, 58!
  have h5  : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨5, by decide⟩))) = 6 :=
    (mk_ok ⟨0, by decide⟩ h0).1
  have h13 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨13, by decide⟩))) = 6 :=
    (mk_ok ⟨0, by decide⟩ h0).2.1
  have h27 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨27, by decide⟩))) = 6 :=
    (mk_ok ⟨0, by decide⟩ h0).2.2
  have h35 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨35, by decide⟩))) = 6 :=
    (mk_ok ⟨13, by decide⟩ h13).1
  have h19 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨19, by decide⟩))) = 6 :=
    (mk_ok ⟨13, by decide⟩ h13).2.1
  have h31 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨31, by decide⟩))) = 6 :=
    (mk_ok ⟨13, by decide⟩ h13).2.2
  have h49 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨49, by decide⟩))) = 6 :=
    (mk_ok ⟨27, by decide⟩ h27).1
  have h53 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨53, by decide⟩))) = 6 :=
    (mk_ok ⟨27, by decide⟩ h27).2.1
  have h21 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨21, by decide⟩))) = 6 :=
    (mk_ok ⟨27, by decide⟩ h27).2.2
  have h42 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨42, by decide⟩))) = 6 :=
    (mk_ok ⟨19, by decide⟩ h19).2.2
  have h58 : M.toSimpleFoamMap.twinDeg (M.sigma (M.mkZ12 c htp (z12AutFin q ⟨58, by decide⟩))) = 6 :=
    (mk_ok ⟨31, by decide⟩ h31).2.1
  -- Note z12AutFin s 0 = s for all s in z12HexRimDarts!
  have hs0 : z12AutFin s ⟨0, by decide⟩ = s := by
    have hb : z12HexRimDarts.all (fun x => z12AutFn x 0 == x) = true := by decide
    have hx := List.all_eq_true.mp hb s.val hs
    exact Fin.ext (beq_iff_eq.mp hx)
  rw [hs0]
  simp only [z12HexRimDarts, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with h | h | h | h | h | h | h | h | h | h | h | h
  · have : s = ⟨0, by decide⟩ := Fin.ext h; subst this; exact h0
  · have : s = ⟨5, by decide⟩ := Fin.ext h; subst this; exact h5
  · have : s = ⟨13, by decide⟩ := Fin.ext h; subst this; exact h13
  · have : s = ⟨19, by decide⟩ := Fin.ext h; subst this; exact h19
  · have : s = ⟨21, by decide⟩ := Fin.ext h; subst this; exact h21
  · have : s = ⟨27, by decide⟩ := Fin.ext h; subst this; exact h27
  · have : s = ⟨31, by decide⟩ := Fin.ext h; subst this; exact h31
  · have : s = ⟨35, by decide⟩ := Fin.ext h; subst this; exact h35
  · have : s = ⟨42, by decide⟩ := Fin.ext h; subst this; exact h42
  · have : s = ⟨49, by decide⟩ := Fin.ext h; subst this; exact h49
  · have : s = ⟨53, by decide⟩ := Fin.ext h; subst this; exact h53
  · have : s = ⟨58, by decide⟩ := Fin.ext h; subst this; exact h58

/-! #### The 5 Canonical `sigma` Crossing Lemmas! -/

-- Helper: from any `Z14` dart `v` with `twinDeg v = 6` and `sigma v` on `Z12`, get `Z14Aligned v.1 a` with `v = mkZ14 (aut a 6)`!
theorem z14_from_hex_rim_z12 {v : M.Dart} (htp : M.cellTypeOf v.1 = .Z14)
    (htw : protoTwinDeg .Z14 v.2.val = 6) (hsz : M.cellTypeOf (M.sigma v).1 = .Z12) :
    ∃ a : Fin 12, Z14Aligned M v.1 a ∧ v = M.mkZ14 v.1 htp (z14AutFin a ⟨6, by decide⟩) := by
  have hlt : v.2.val < 72 := M.dart_val_lt v htp
  have hf := all_range_spec z14Find6_valid_bool hlt
  simp only [htw, beq_self_eq_true, ↓reduceIte, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hf
  let a : Fin 12 := ⟨z14Find6Tree.getD v.2.val 0, hf.1⟩
  have hveq : v = M.mkZ14 v.1 htp (z14AutFin a ⟨6, by decide⟩) :=
    cellDart_ext_same hf.2.symm
  refine ⟨a, ⟨htp, ?_⟩, hveq⟩
  rw [← hveq]; exact hsz

-- Canonical 1: `(Z14, 0) → (Z14, 0)` (Hexagon crossing!)
theorem canon_sigma_hex (_hIso : M.IsolatedZ12) {c : C} {a : Fin 12} (hA : Z14Aligned M c a) :
    let m := M.mkZ14 c hA.1 (z14AutFin a ⟨0, by decide⟩)
    ∃ (htp' : M.cellTypeOf (M.sigma m).1 = .Z14) (a' : Fin 12),
      Z14Aligned M (M.sigma m).1 a' ∧ M.sigma m = M.mkZ14 (M.sigma m).1 htp' (z14AutFin a' ⟨0, by decide⟩) := by
  rcases hA with ⟨htp, h6⟩
  intro m
  have hm_deg : M.toSimpleFoamMap.dartDeg m = 6 := by
    simp only [SimpleFoamMap.dartDeg, toSimpleFoamMap, m, mkZ14, htp]
    exact (z14AutFin_deg a ⟨0, by decide⟩).trans (by decide)
  have hsm_deg : M.toSimpleFoamMap.dartDeg (M.sigma m) = 6 := by
    simpa [SimpleFoamMap.dartDeg, toSimpleFoamMap, M.sigma_deg] using hm_deg
  have htp' : M.cellTypeOf (M.sigma m).1 = .Z14 := M.toSimpleFoamMap.hex_cell_is_Z14 hsm_deg
  let v := M.tau (M.sigma m)
  have htv_eq : M.cellTypeOf v.1 = .Z14 := htp'
  have htw_v : protoTwinDeg .Z14 v.2.val = 6 := by
    have : M.toSimpleFoamMap.twinDeg v = 6 := by
      rw [M.twinDeg_def]; change M.toSimpleFoamMap.dartDeg (M.tau (M.tau (M.sigma m))) = 6
      rw [M.tau_invol']; exact hsm_deg
    simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, htv_eq] using this
  have hsz_v : M.cellTypeOf (M.sigma v).1 = .Z12 := by
    have hsw : M.sigma (M.tau (M.sigma m)) = M.tau (M.sigma (M.tau m)) := M.toSimpleFoamMap.edge_3cycle_swap m
    change M.cellTypeOf (M.sigma (M.tau (M.sigma m))).1 = .Z12
    rw [hsw]
    have htm : M.tau m = M.mkZ14 c htp (z14AutFin a ⟨6, by decide⟩) := by
      dsimp only [m]; rw [M.mkZ14_tau, ← z14AutFin_tau]; rfl
    change M.cellTypeOf (M.sigma (M.tau m)).1 = .Z12
    rw [htm]; exact h6
  rcases z14_from_hex_rim_z12 M htv_eq htw_v hsz_v with ⟨a', hA', hveq⟩
  refine ⟨htp', a', hA', ?_⟩
  have hsm : M.sigma m = M.tau v := (M.tau_invol' (M.sigma m)).symm
  have htv : M.tau v = M.mkZ14 (M.sigma m).1 htp' (z14AutFin a' ⟨0, by decide⟩) := by
    rw [hveq, M.mkZ14_tau, ← z14AutFin_tau]
    exact cellDart_ext_same (by
      have h60 : z14TauFin ⟨6, by decide⟩ = ⟨0, by decide⟩ := rfl
      rw [h60])
  exact hsm.trans htv

-- Canonical 2: `(Z14, 6) → (Z12, 0)`
theorem canon_sigma_z14_to_z12 {c : C} {a : Fin 12} (hA : Z14Aligned M c a) :
    let m := M.mkZ14 c hA.1 (z14AutFin a ⟨6, by decide⟩)
    ∃ (htp' : M.cellTypeOf (M.sigma m).1 = .Z12) (q' : Fin 60),
      Z12Aligned M (M.sigma m).1 q' ∧ M.sigma m = M.mkZ12 (M.sigma m).1 htp' (z12AutFin q' ⟨0, by decide⟩) := by
  rcases hA with ⟨htp, h6⟩
  intro m
  have hlt : (M.sigma m).2.val < 60 := M.dart_val_lt (M.sigma m) h6
  have hf := all_range_spec z12Find0_valid_bool hlt
  simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hf
  let q' : Fin 60 := ⟨z12Find0Tree.getD (M.sigma m).2.val 0, hf.1⟩
  have hmeq : M.sigma m = M.mkZ12 (M.sigma m).1 h6 (z12AutFin q' ⟨0, by decide⟩) :=
    cellDart_ext_same hf.2.symm
  refine ⟨h6, q', ⟨h6, ?_⟩, hmeq⟩
  rw [← hmeq, M.sigma_invol]
  have htw : protoTwinDeg .Z14 (z14AutFin a ⟨6, by decide⟩).val = 6 := by
    have h := congrArg Fin.val (z14AutFin_tau a ⟨6, by decide⟩)
    have h60 : z14TauFin ⟨6, by decide⟩ = ⟨0, by decide⟩ := rfl
    rw [h60] at h
    have hd : protoDeg .Z14 (z14AutFin a ⟨0, by decide⟩).val = 6 :=
      (z14AutFin_deg a ⟨0, by decide⟩).trans (by decide)
    change protoDeg .Z14 (protoTau .Z14 (z14AutFin a ⟨6, by decide⟩).val) = 6
    have htau_eq : protoTau .Z14 (z14AutFin a ⟨6, by decide⟩).val = (z14AutFin a ⟨0, by decide⟩).val := h.symm
    rw [htau_eq]; exact hd
  simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, m, mkZ14, htp] using htw

-- Canonical 3: `(Z14, 11) → (Z14, 30)` (`wM1` pentagon crossing!)
theorem canon_sigma_m1 (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {c : C} {a : Fin 12} (hA : Z14Aligned M c a) :
    let m := M.mkZ14 c hA.1 (z14AutFin a ⟨11, by decide⟩)
    ∃ (htp' : M.cellTypeOf (M.sigma m).1 = .Z14) (a' : Fin 12),
      Z14Aligned M (M.sigma m).1 a' ∧ M.sigma m = M.mkZ14 (M.sigma m).1 htp' (z14AutFin a' ⟨30, by decide⟩) := by
  rcases hA with ⟨htp, h6⟩
  intro m
  let h0 := M.mkZ14 c htp (z14AutFin a ⟨0, by decide⟩)
  have hh0_deg : M.toSimpleFoamMap.dartDeg h0 = 6 := by
    simp only [SimpleFoamMap.dartDeg, toSimpleFoamMap, h0, mkZ14, htp]
    exact (z14AutFin_deg a ⟨0, by decide⟩).trans (by decide)
  have hw0 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart h0) = .wZ12 := by
    apply (M.waistClass_eq_wZ12_iff _).mpr
    have htm : M.tau h0 = M.mkZ14 c htp (z14AutFin a ⟨6, by decide⟩) := by
      dsimp only [h0]; rw [M.mkZ14_tau, ← z14AutFin_tau]; rfl
    change M.cellTypeOf (M.sigma (M.tau h0)).1 = .Z12; rw [htm]; exact h6
  have hpair := M.toSimpleFoamMap.waist_pair_valid hIso hMer hh0_deg
  rw [hw0] at hpair
  have hm_eq : M.tau (M.nextD h0) = m := by
    dsimp only [h0, m]; rw [M.mkZ14_next, M.mkZ14_tau, ← z14AutFin_next, ← z14AutFin_tau]; rfl
  have hwc1 : M.toSimpleFoamMap.waistClass (M.sigma m) = .wM1 := by
    have := validPair_next_Z12 hpair
    simpa [SimpleFoamMap.waistDart, toSimpleFoamMap, hm_eq] using this
  have hh1_deg : M.toSimpleFoamMap.dartDeg (M.nextD h0) = 6 := M.toSimpleFoamMap.next_deg_eq_6 hh0_deg
  have horth := M.toSimpleFoamMap.orthogonal_hex_starts_M1 hh1_deg (by simpa [SimpleFoamMap.waistDart, toSimpleFoamMap, hm_eq] using hwc1)
  let ho := M.tau (M.nextD (M.sigma m))
  have hho_deg : M.toSimpleFoamMap.dartDeg ho = 6 := by
    simpa [SimpleFoamMap.waistDart, toSimpleFoamMap, hm_eq, ho] using horth.1
  have hho_w0 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart ho) = .wM1 := by
    simpa [SimpleFoamMap.waistDart, toSimpleFoamMap, hm_eq, ho] using horth.2
  have hp1 := M.toSimpleFoamMap.waist_pair_valid hIso hMer hho_deg
  rw [hho_w0] at hp1
  have hho_w1 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.toSimpleFoamMap.nextD ho)) = .wM2 :=
    validPair_next_M1 hp1
  have hp2 := M.toSimpleFoamMap.waist_pair_valid hIso hMer (M.toSimpleFoamMap.next_deg_eq_6 hho_deg)
  rw [hho_w1] at hp2
  have hho_w2 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.nextD (M.nextD ho))) = .wZ12 :=
    validPair_next_M2 hp2
  let v := M.tau (M.nextD (M.nextD ho))
  have htp' : M.cellTypeOf (M.sigma m).1 = .Z14 := by
    cases ht : M.cellTypeOf (M.sigma m).1 with
    | Z14 => rfl
    | Z12 => have := (M.waistClass_eq_wZ12_iff (M.sigma m)).mpr ht; rw [hwc1] at this; cases this
  have hv_htp : M.cellTypeOf v.1 = .Z14 := htp'
  have hv_tw : protoTwinDeg .Z14 v.2.val = 6 := by
    have : M.toSimpleFoamMap.twinDeg v = 6 := by
      rw [M.twinDeg_def]; change M.toSimpleFoamMap.dartDeg (M.tau (M.tau (M.nextD (M.nextD ho)))) = 6
      rw [M.tau_invol']
      exact M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6 hho_deg)
    simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, hv_htp] using this
  have hv_sz : M.cellTypeOf (M.sigma v).1 = .Z12 :=
    (M.waistClass_eq_wZ12_iff (M.sigma v)).mp hho_w2
  rcases z14_from_hex_rim_z12 M hv_htp hv_tw hv_sz with ⟨a', hA', hveq⟩
  refine ⟨htp', a', hA', ?_⟩
  have hcheck : (List.range 12).all (fun av =>
      (List.range 72).all (fun x =>
        if waistClassOf .Z14 x == .wM1 &&
           z14AutFn av 6 == protoTau .Z14 (protoNext .Z14 (protoNext .Z14 (protoTau .Z14 (protoNext .Z14 x)))) then
          x == z14AutFn av 30
        else true)) = true := by decide
  have hlt_sm : (M.sigma m).2.val < 72 := M.dart_val_lt (M.sigma m) htp'
  have h1 := all_range_spec (all_range_spec hcheck a'.isLt) hlt_sm
  have hwc_x : waistClassOf .Z14 (M.sigma m).2.val = .wM1 := M.dart_waistClass_eq (M.sigma m) htp' hwc1
  have hv_val : v.2.val = protoTau .Z14 (protoNext .Z14 (protoNext .Z14 (protoTau .Z14 (protoNext .Z14 (M.sigma m).2.val)))) := by
    simp [v, ho, CellCompleteFoam.tau, CellCompleteFoam.nextD, protoTauFin, protoNextFin, htp']
  have ha6_eq : z14AutFn a'.val 6 = v.2.val := (congrArg (fun d : M.Dart => d.2.val) hveq).symm
  rw [hv_val] at ha6_eq
  simp only [hwc_x, ha6_eq, beq_self_eq_true, Bool.and_self, ↓reduceIte, beq_iff_eq] at h1
  exact cellDart_ext_same h1

-- Canonical 4: `(Z14, 16) → (Z14, 32)` (`wM2` pentagon crossing!)
theorem canon_sigma_m2 (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {c : C} {a : Fin 12} (hA : Z14Aligned M c a) :
    let m := M.mkZ14 c hA.1 (z14AutFin a ⟨16, by decide⟩)
    ∃ (htp' : M.cellTypeOf (M.sigma m).1 = .Z14) (a' : Fin 12),
      Z14Aligned M (M.sigma m).1 a' ∧ M.sigma m = M.mkZ14 (M.sigma m).1 htp' (z14AutFin a' ⟨32, by decide⟩) := by
  rcases hA with ⟨htp, h6⟩
  intro m
  let h0 := M.mkZ14 c htp (z14AutFin a ⟨0, by decide⟩)
  have hh0_deg : M.toSimpleFoamMap.dartDeg h0 = 6 := by
    simp only [SimpleFoamMap.dartDeg, toSimpleFoamMap, h0, mkZ14, htp]
    exact (z14AutFin_deg a ⟨0, by decide⟩).trans (by decide)
  have hw0 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart h0) = .wZ12 := by
    apply (M.waistClass_eq_wZ12_iff _).mpr
    have htm : M.tau h0 = M.mkZ14 c htp (z14AutFin a ⟨6, by decide⟩) := by
      dsimp only [h0]; rw [M.mkZ14_tau, ← z14AutFin_tau]; rfl
    change M.cellTypeOf (M.sigma (M.tau h0)).1 = .Z12; rw [htm]; exact h6
  have hp1 := M.toSimpleFoamMap.waist_pair_valid hIso hMer hh0_deg
  rw [hw0] at hp1
  have hw1 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.toSimpleFoamMap.nextD h0)) = .wM1 :=
    validPair_next_Z12 hp1
  have hp2 := M.toSimpleFoamMap.waist_pair_valid hIso hMer (M.toSimpleFoamMap.next_deg_eq_6 hh0_deg)
  rw [hw1] at hp2
  have hm_eq : M.tau (M.nextD (M.nextD h0)) = m := by
    dsimp only [h0, m]; rw [M.mkZ14_next, M.mkZ14_next, M.mkZ14_tau, ← z14AutFin_next, ← z14AutFin_next, ← z14AutFin_tau]; rfl
  have hwc2 : M.toSimpleFoamMap.waistClass (M.sigma m) = .wM2 := by
    have := validPair_next_M1 hp2
    simpa [SimpleFoamMap.waistDart, toSimpleFoamMap, hm_eq] using this
  have htp' : M.cellTypeOf (M.sigma m).1 = .Z14 := by
    cases ht : M.cellTypeOf (M.sigma m).1 with
    | Z14 => rfl
    | Z12 => have := (M.waistClass_eq_wZ12_iff (M.sigma m)).mpr ht; rw [hwc2] at this; cases this
  have hlt_sm : (M.sigma m).2.val < 72 := M.dart_val_lt (M.sigma m) htp'
  let ho2 := M.tau (M.prevD (M.sigma m))
  have hho2_deg : M.toSimpleFoamMap.dartDeg ho2 = 6 := by
    have hb : (List.range 72).all (fun x => if waistClassOf .Z14 x == .wM2 then protoDeg .Z14 (protoTau .Z14 (protoPrev .Z14 x)) == 6 else true) = true := by decide
    have hx := all_range_spec hb hlt_sm
    have hwc_x : waistClassOf .Z14 (M.sigma m).2.val = .wM2 := M.dart_waistClass_eq (M.sigma m) htp' hwc2
    simp only [hwc_x, beq_self_eq_true, ↓reduceIte, beq_iff_eq] at hx
    simpa [SimpleFoamMap.dartDeg, toSimpleFoamMap, ho2, CellCompleteFoam.tau, CellCompleteFoam.prevD, protoTauFin, protoPrevFin, htp'] using hx
  have hho2_w0 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart ho2) = .wM2 := by
    have hweq : M.toSimpleFoamMap.waistDart ho2 = M.nextD m := by
      change M.sigma (M.tau (M.tau (M.prevD (M.sigma m)))) = M.nextD m
      rw [M.tau_invol', M.sigma_prev', M.sigma_invol]
    rw [hweq]
    have hhex2 : M.toSimpleFoamMap.dartDeg (M.nextD (M.nextD h0)) = 6 :=
      M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6 hh0_deg)
    have hlt_h2 : (M.nextD (M.nextD h0)).2.val < 72 := M.dart_val_lt (M.nextD (M.nextD h0)) htp
    have hb := all_range_spec z14_hex_next_tau_is_M2_bool hlt_h2
    have hd_h2 : protoDeg .Z14 (M.nextD (M.nextD h0)).2.val = 6 := M.dart_deg_eq (M.nextD (M.nextD h0)) htp hhex2
    simp only [hd_h2, beq_self_eq_true, ↓reduceIte, beq_iff_eq] at hb
    rw [← hm_eq]
    have hcell_nm : M.cellTypeOf (M.nextD (M.tau (M.nextD (M.nextD h0)))).1 = .Z14 := htp
    have hval_nm : (M.nextD (M.tau (M.nextD (M.nextD h0)))).2.val =
        protoNext .Z14 (protoTau .Z14 (M.nextD (M.nextD h0)).2.val) := by
      have h2 : M.cellTypeOf (M.tau (M.nextD (M.nextD h0))).1 = .Z14 := htp
      have h3 : M.cellTypeOf (M.nextD (M.nextD h0)).1 = .Z14 := htp
      change protoNext (M.cellTypeOf (M.tau (M.nextD (M.nextD h0))).1)
          (protoTau (M.cellTypeOf (M.nextD (M.nextD h0)).1) (M.nextD (M.nextD h0)).2.val) = _
      generalize (M.nextD (M.nextD h0)).2.val = nv
      rw [h2, h3]
    change waistClassOf (M.cellTypeOf (M.nextD (M.tau (M.nextD (M.nextD h0)))).1)
        (M.nextD (M.tau (M.nextD (M.nextD h0)))).2.val = .wM2
    rw [hval_nm, hcell_nm]
    exact hb
  have hp_o2 := M.toSimpleFoamMap.waist_pair_valid hIso hMer hho2_deg
  rw [hho2_w0] at hp_o2
  have hho2_w1 : M.toSimpleFoamMap.waistClass (M.toSimpleFoamMap.waistDart (M.nextD ho2)) = .wZ12 :=
    validPair_next_M2 hp_o2
  let v := M.tau (M.nextD ho2)
  have hv_htp : M.cellTypeOf v.1 = .Z14 := htp'
  have hv_tw : protoTwinDeg .Z14 v.2.val = 6 := by
    have : M.toSimpleFoamMap.twinDeg v = 6 := by
      rw [M.twinDeg_def]; change M.toSimpleFoamMap.dartDeg (M.tau (M.tau (M.nextD ho2))) = 6
      rw [M.tau_invol']; exact M.toSimpleFoamMap.next_deg_eq_6 hho2_deg
    simpa [SimpleFoamMap.twinDeg, toSimpleFoamMap, hv_htp] using this
  have hv_sz : M.cellTypeOf (M.sigma v).1 = .Z12 := (M.waistClass_eq_wZ12_iff (M.sigma v)).mp hho2_w1
  rcases z14_from_hex_rim_z12 M hv_htp hv_tw hv_sz with ⟨a', hA', hveq⟩
  refine ⟨htp', a', hA', ?_⟩
  have hcheck : (List.range 12).all (fun av =>
      (List.range 72).all (fun x =>
        if waistClassOf .Z14 x == .wM2 &&
           z14AutFn av 6 == protoTau .Z14 (protoNext .Z14 (protoTau .Z14 (protoPrev .Z14 x))) then
          x == z14AutFn av 32
        else true)) = true := by decide
  have h1 := all_range_spec (all_range_spec hcheck a'.isLt) hlt_sm
  have hwc_x : waistClassOf .Z14 (M.sigma m).2.val = .wM2 := M.dart_waistClass_eq (M.sigma m) htp' hwc2
  have hv_val : v.2.val = protoTau .Z14 (protoNext .Z14 (protoTau .Z14 (protoPrev .Z14 (M.sigma m).2.val))) := by
    simp [v, ho2, CellCompleteFoam.tau, CellCompleteFoam.nextD, CellCompleteFoam.prevD, protoTauFin, protoNextFin, protoPrevFin, htp']
  have ha6_eq : z14AutFn a'.val 6 = v.2.val := (congrArg (fun d : M.Dart => d.2.val) hveq).symm
  rw [hv_val] at ha6_eq
  simp only [hwc_x, ha6_eq, beq_self_eq_true, Bool.and_self, ↓reduceIte, beq_iff_eq] at h1
  exact cellDart_ext_same h1

-- Canonical 5: `(Z12, 0) → (Z14, 6)`
theorem canon_sigma_z12_to_z14 (hIso : M.IsolatedZ12) {c : C} {q : Fin 60} (hQ : Z12Aligned M c q) :
    let m := M.mkZ12 c hQ.1 (z12AutFin q ⟨0, by decide⟩)
    ∃ (htp' : M.cellTypeOf (M.sigma m).1 = .Z14) (a' : Fin 12),
      Z14Aligned M (M.sigma m).1 a' ∧ M.sigma m = M.mkZ14 (M.sigma m).1 htp' (z14AutFin a' ⟨6, by decide⟩) := by
  rcases hQ with ⟨htp, h0⟩
  intro m
  have hm_tp : M.cellTypeOf m.1 = .Z12 := htp
  have htp' : M.cellTypeOf (M.sigma m).1 = .Z14 := hIso m hm_tp
  have htw : protoTwinDeg .Z14 (M.sigma m).2.val = 6 := M.dart_twinDeg_eq (M.sigma m) htp' h0
  have hsz : M.cellTypeOf (M.sigma (M.sigma m)).1 = .Z12 := by rw [M.sigma_invol]; exact hm_tp
  rcases z14_from_hex_rim_z12 M htp' htw hsz with ⟨a', hA', hmeq⟩
  exact ⟨htp', a', hA', hmeq⟩

/-- Global non-circular local alignment predicate matching dart `d : Fin 552` of `a15Inf` to `m : M.Dart`. -/
def A15PhaseOK (d : Fin 552) (m : M.Dart) : Prop :=
  let c := a15CellTree.getD d.val 0
  let ld := a15LocalTree.getD d.val 0
  match a15TypeOfCell c with
  | .Z12 =>
    ∃ (htp : M.cellTypeOf m.1 = .Z12) (q : Fin 60) (hld : ld < 60),
      Z12Aligned M m.1 q ∧ m = M.mkZ12 m.1 htp (z12AutFin q ⟨ld, hld⟩)
  | .Z14 =>
    ∃ (htp : M.cellTypeOf m.1 = .Z14) (a : Fin 12) (hld : ld < 72),
      Z14Aligned M m.1 a ∧ m = M.mkZ14 m.1 htp (z14AutFin a ⟨ld, hld⟩)

theorem a15_same_cell_npt_bool :
    (List.range 552).all (fun d =>
      let c := a15CellTree.getD d 0
      let ld := a15LocalTree.getD d 0
      let tp := a15TypeOfCell c
      a15CellTree.getD (a15NextTree.getD d 0) 0 == c &&
      a15LocalTree.getD (a15NextTree.getD d 0) 0 == protoNext tp ld &&
      a15CellTree.getD (a15PrevTree.getD d 0) 0 == c &&
      a15LocalTree.getD (a15PrevTree.getD d 0) 0 == protoPrev tp ld &&
      a15CellTree.getD (a15TauTree.getD d 0) 0 == c &&
      a15LocalTree.getD (a15TauTree.getD d 0) 0 == protoTau tp ld) = true := by decide

theorem phase_preserved_next {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m) :
    A15PhaseOK M (a15NextFin d) (M.nextD m) := by
  have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hsc
  unfold A15PhaseOK at h ⊢
  dsimp only [a15NextFin] at *
  rw [hsc.1.1.1.1.1, hsc.1.1.1.1.2]
  cases htp_d : a15TypeOfCell (a15CellTree.getD d.val 0) with
  | Z12 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, q, hld, hQ, hm⟩
    refine ⟨htp, q, (proto_bounds .Z12 _ hld).1, hQ, ?_⟩
    calc M.nextD m = M.nextD (M.mkZ12 m.1 htp (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.nextD hm
      _ = M.mkZ12 m.1 htp (z12NextFin (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ12_next m.1 htp _
      _ = M.mkZ12 (M.nextD m).1 htp (z12AutFin q ⟨protoNext .Z12 (a15LocalTree.getD d.val 0), (proto_bounds .Z12 _ hld).1⟩) := by
          rw [← z12AutFin_next]; rfl
  | Z14 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, a, hld, hA, hm⟩
    refine ⟨htp, a, (proto_bounds .Z14 _ hld).1, hA, ?_⟩
    calc M.nextD m = M.nextD (M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.nextD hm
      _ = M.mkZ14 m.1 htp (z14NextFin (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ14_next m.1 htp _
      _ = M.mkZ14 (M.nextD m).1 htp (z14AutFin a ⟨protoNext .Z14 (a15LocalTree.getD d.val 0), (proto_bounds .Z14 _ hld).1⟩) := by
          rw [← z14AutFin_next]; rfl

theorem phase_preserved_prev {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m) :
    A15PhaseOK M (a15PrevFin d) (M.prevD m) := by
  have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hsc
  unfold A15PhaseOK at h ⊢
  dsimp only [a15PrevFin] at *
  rw [hsc.1.1.1.2, hsc.1.1.2]
  cases htp_d : a15TypeOfCell (a15CellTree.getD d.val 0) with
  | Z12 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, q, hld, hQ, hm⟩
    refine ⟨htp, q, (proto_bounds .Z12 _ hld).2.1, hQ, ?_⟩
    calc M.prevD m = M.prevD (M.mkZ12 m.1 htp (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.prevD hm
      _ = M.mkZ12 m.1 htp (z12PrevFin (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ12_prev m.1 htp _
      _ = M.mkZ12 (M.prevD m).1 htp (z12AutFin q ⟨protoPrev .Z12 (a15LocalTree.getD d.val 0), (proto_bounds .Z12 _ hld).2.1⟩) := by
          rw [← z12AutFin_prev]; rfl
  | Z14 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, a, hld, hA, hm⟩
    refine ⟨htp, a, (proto_bounds .Z14 _ hld).2.1, hA, ?_⟩
    calc M.prevD m = M.prevD (M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.prevD hm
      _ = M.mkZ14 m.1 htp (z14PrevFin (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ14_prev m.1 htp _
      _ = M.mkZ14 (M.prevD m).1 htp (z14AutFin a ⟨protoPrev .Z14 (a15LocalTree.getD d.val 0), (proto_bounds .Z14 _ hld).2.1⟩) := by
          rw [← z14AutFin_prev]; rfl

theorem phase_preserved_tau {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m) :
    A15PhaseOK M (a15TauFin d) (M.tau m) := by
  have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hsc
  unfold A15PhaseOK at h ⊢
  dsimp only [a15TauFin] at *
  rw [hsc.1.2, hsc.2]
  cases htp_d : a15TypeOfCell (a15CellTree.getD d.val 0) with
  | Z12 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, q, hld, hQ, hm⟩
    refine ⟨htp, q, (proto_bounds .Z12 _ hld).2.2, hQ, ?_⟩
    calc M.tau m = M.tau (M.mkZ12 m.1 htp (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.tau hm
      _ = M.mkZ12 m.1 htp (z12TauFin (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ12_tau m.1 htp _
      _ = M.mkZ12 (M.tau m).1 htp (z12AutFin q ⟨protoTau .Z12 (a15LocalTree.getD d.val 0), (proto_bounds .Z12 _ hld).2.2⟩) := by
          rw [← z12AutFin_tau]; rfl
  | Z14 =>
    simp only [htp_d] at h ⊢
    rcases h with ⟨htp, a, hld, hA, hm⟩
    refine ⟨htp, a, (proto_bounds .Z14 _ hld).2.2, hA, ?_⟩
    calc M.tau m = M.tau (M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := congrArg M.tau hm
      _ = M.mkZ14 m.1 htp (z14TauFin (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩)) := M.mkZ14_tau m.1 htp _
      _ = M.mkZ14 (M.tau m).1 htp (z14AutFin a ⟨protoTau .Z14 (a15LocalTree.getD d.val 0), (proto_bounds .Z14 _ hld).2.2⟩) := by
          rw [← z14AutFin_tau]; rfl

-- Helper: iterate protoNext / protoPrev `r` times
def protoNextN (tp : FoamCellType) : Nat → Nat → Nat
  | 0, x => x
  | r + 1, x => protoNext tp (protoNextN tp r x)

def protoPrevN (tp : FoamCellType) : Nat → Nat → Nat
  | 0, x => x
  | r + 1, x => protoPrev tp (protoPrevN tp r x)

def z12NextNFin : Nat → Fin 60 → Fin 60
  | 0, x => x
  | r + 1, x => z12NextFin (z12NextNFin r x)

def z12PrevNFin : Nat → Fin 60 → Fin 60
  | 0, x => x
  | r + 1, x => z12PrevFin (z12PrevNFin r x)

def z14NextNFin : Nat → Fin 72 → Fin 72
  | 0, x => x
  | r + 1, x => z14NextFin (z14NextNFin r x)

def z14PrevNFin : Nat → Fin 72 → Fin 72
  | 0, x => x
  | r + 1, x => z14PrevFin (z14PrevNFin r x)

theorem z12AutFin_nextN (q : Fin 60) (r : Nat) (x : Fin 60) :
    z12AutFin q (z12NextNFin r x) = z12NextNFin r (z12AutFin q x) := by
  induction r with | zero => rfl | succ r ih => simp [z12NextNFin, z12AutFin_next, ih]

theorem z12AutFin_prevN (q : Fin 60) (r : Nat) (x : Fin 60) :
    z12AutFin q (z12PrevNFin r x) = z12PrevNFin r (z12AutFin q x) := by
  induction r with | zero => rfl | succ r ih => simp [z12PrevNFin, z12AutFin_prev, ih]

theorem z14AutFin_nextN (a : Fin 12) (r : Nat) (x : Fin 72) :
    z14AutFin a (z14NextNFin r x) = z14NextNFin r (z14AutFin a x) := by
  induction r with | zero => rfl | succ r ih => simp [z14NextNFin, z14AutFin_next, ih]

theorem z14AutFin_prevN (a : Fin 12) (r : Nat) (x : Fin 72) :
    z14AutFin a (z14PrevNFin r x) = z14PrevNFin r (z14AutFin a x) := by
  induction r with | zero => rfl | succ r ih => simp [z14PrevNFin, z14AutFin_prev, ih]

theorem mkZ12_nextN (c : C) (htp : M.cellTypeOf c = .Z12) (r : Nat) (x : Fin 60) :
    M.nextN r (M.mkZ12 c htp x) = M.mkZ12 c htp (z12NextNFin r x) := by
  induction r with | zero => rfl | succ r ih => simp [nextN, z12NextNFin, ih, M.mkZ12_next]

theorem mkZ12_prevN (c : C) (htp : M.cellTypeOf c = .Z12) (r : Nat) (x : Fin 60) :
    prevN M r (M.mkZ12 c htp x) = M.mkZ12 c htp (z12PrevNFin r x) := by
  induction r with | zero => rfl | succ r ih => simp [prevN, z12PrevNFin, ih, M.mkZ12_prev]

theorem mkZ14_nextN (c : C) (htp : M.cellTypeOf c = .Z14) (r : Nat) (x : Fin 72) :
    M.nextN r (M.mkZ14 c htp x) = M.mkZ14 c htp (z14NextNFin r x) := by
  induction r with | zero => rfl | succ r ih => simp [nextN, z14NextNFin, ih, M.mkZ14_next]

theorem mkZ14_prevN (c : C) (htp : M.cellTypeOf c = .Z14) (r : Nat) (x : Fin 72) :
    prevN M r (M.mkZ14 c htp x) = M.mkZ14 c htp (z14PrevNFin r x) := by
  induction r with | zero => rfl | succ r ih => simp [prevN, z14PrevNFin, ih, M.mkZ14_prev]

-- Check `sigmaCanonTree` soundness across ALL 552 darts!
-- Note: we store `s2_inv` implicitly by finding the unique `s2i` in Stab_A15 such that `aut(s2i, l2) = prev^r c2`!
def findStab14Inv (s : Nat) : Nat :=
  match s with | 0 => 0 | 3 => 3 | 8 => 8 | 11 => 11 | _ => 0

def findStab12Inv (s : Nat) : Nat :=
  (z12HexRimDarts.find? (fun y => z12CompFn y s == 0)).getD 0

theorem sigmaCanon_valid_bool :
    (List.range 552).all (fun d =>
      let sd := a15SigmaTree.getD d 0
      let t1 := a15TypeOfCell (a15CellTree.getD d 0)
      let t2 := a15TypeOfCell (a15CellTree.getD sd 0)
      let l1 := a15LocalTree.getD d 0
      let l2 := a15LocalTree.getD sd 0
      let sc := sigmaCanonTree.getD d ⟨0, 0, 0, 0⟩
      let r := sc.rot
      match sc.kind with
      | 0 => t1 == .Z14 && t2 == .Z14 && (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
             (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
             l1 == protoNextN .Z14 r (z14AutFn sc.s1 0) &&
             protoPrevN .Z14 r 0 == z14AutFn (findStab14Inv sc.s2) l2
      | 1 => t1 == .Z14 && t2 == .Z12 && (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
             z12HexRimDarts.contains sc.s2 && z12HexRimDarts.contains (findStab12Inv sc.s2) &&
             l1 == protoNextN .Z14 r (z14AutFn sc.s1 6) &&
             protoPrevN .Z12 r 0 == z12AutFn (findStab12Inv sc.s2) l2
      | 2 => t1 == .Z14 && t2 == .Z14 && (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
             (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
             l1 == protoNextN .Z14 r (z14AutFn sc.s1 11) &&
             protoPrevN .Z14 r 30 == z14AutFn (findStab14Inv sc.s2) l2
      | 3 => t1 == .Z14 && t2 == .Z14 && (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
             (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
             l1 == protoNextN .Z14 r (z14AutFn sc.s1 16) &&
             protoPrevN .Z14 r 32 == z14AutFn (findStab14Inv sc.s2) l2
      | 4 => t1 == .Z12 && t2 == .Z14 && z12HexRimDarts.contains sc.s1 &&
             (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
             l1 == protoNextN .Z12 r (z12AutFn sc.s1 0) &&
             protoPrevN .Z14 r 6 == z14AutFn (findStab14Inv sc.s2) l2
      | _ => false) = true := by
  decide

theorem z14NextNFin_val (r : Nat) (x : Fin 72) : (z14NextNFin r x).val = protoNextN .Z14 r x.val := by
  induction r with | zero => rfl | succ r ih => simp [z14NextNFin, protoNextN, z14NextFin, protoNextFin, ih]

theorem z14PrevNFin_val (r : Nat) (x : Fin 72) : (z14PrevNFin r x).val = protoPrevN .Z14 r x.val := by
  induction r with | zero => rfl | succ r ih => simp [z14PrevNFin, protoPrevN, z14PrevFin, protoPrevFin, ih]

theorem z12NextNFin_val (r : Nat) (x : Fin 60) : (z12NextNFin r x).val = protoNextN .Z12 r x.val := by
  induction r with | zero => rfl | succ r ih => simp [z12NextNFin, protoNextN, z12NextFin, protoNextFin, ih]

theorem z12PrevNFin_val (r : Nat) (x : Fin 60) : (z12PrevNFin r x).val = protoPrevN .Z12 r x.val := by
  induction r with | zero => rfl | succ r ih => simp [z12PrevNFin, protoPrevN, z12PrevFin, protoPrevFin, ih]

/-- **KEY THEOREM (`phase_preserved_sigma`):**
    `A15PhaseOK` is preserved across ALL `552` `sigma` transitions of `a15Inf`! -/
theorem phase_preserved_sigma (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m) :
    A15PhaseOK M (a15SigmaFin d) (M.sigma m) := by
  have hsc := all_range_spec sigmaCanon_valid_bool d.isLt
  dsimp only at hsc
  let sc := sigmaCanonTree.getD d.val ⟨0, 0, 0, 0⟩
  change (match sc.kind with
    | 0 => a15TypeOfCell (a15CellTree.getD d.val 0) == .Z14 && a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) == .Z14 &&
           (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
           (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
           a15LocalTree.getD d.val 0 == protoNextN .Z14 sc.rot (z14AutFn sc.s1 0) &&
           protoPrevN .Z14 sc.rot 0 == z14AutFn (findStab14Inv sc.s2) (a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0)
    | 1 => a15TypeOfCell (a15CellTree.getD d.val 0) == .Z14 && a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) == .Z12 &&
           (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
           z12HexRimDarts.contains sc.s2 && z12HexRimDarts.contains (findStab12Inv sc.s2) &&
           a15LocalTree.getD d.val 0 == protoNextN .Z14 sc.rot (z14AutFn sc.s1 6) &&
           protoPrevN .Z12 sc.rot 0 == z12AutFn (findStab12Inv sc.s2) (a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0)
    | 2 => a15TypeOfCell (a15CellTree.getD d.val 0) == .Z14 && a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) == .Z14 &&
           (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
           (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
           a15LocalTree.getD d.val 0 == protoNextN .Z14 sc.rot (z14AutFn sc.s1 11) &&
           protoPrevN .Z14 sc.rot 30 == z14AutFn (findStab14Inv sc.s2) (a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0)
    | 3 => a15TypeOfCell (a15CellTree.getD d.val 0) == .Z14 && a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) == .Z14 &&
           (sc.s1 == 0 || sc.s1 == 3 || sc.s1 == 8 || sc.s1 == 11) &&
           (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
           a15LocalTree.getD d.val 0 == protoNextN .Z14 sc.rot (z14AutFn sc.s1 16) &&
           protoPrevN .Z14 sc.rot 32 == z14AutFn (findStab14Inv sc.s2) (a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0)
    | 4 => a15TypeOfCell (a15CellTree.getD d.val 0) == .Z12 && a15TypeOfCell (a15CellTree.getD (a15SigmaTree.getD d.val 0) 0) == .Z14 &&
           z12HexRimDarts.contains sc.s1 &&
           (sc.s2 == 0 || sc.s2 == 3 || sc.s2 == 8 || sc.s2 == 11) &&
           a15LocalTree.getD d.val 0 == protoNextN .Z12 sc.rot (z12AutFn sc.s1 0) &&
           protoPrevN .Z14 sc.rot 6 == z14AutFn (findStab14Inv sc.s2) (a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0)
    | _ => false) = true at hsc
  have hmem_z12 : ∀ x, z12HexRimDarts.contains x = true → x ∈ z12HexRimDarts ∧ x < 60 := by
    intro x hx
    have hmem : x ∈ z12HexRimDarts := List.contains_iff_mem.mp hx
    have hlt : x < 60 := by
      simp only [z12HexRimDarts, List.mem_cons, List.not_mem_nil, or_false] at hmem
      rcases hmem with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    exact ⟨hmem, hlt⟩
  have hmem_s14 : ∀ x, (x == 0 || x == 3 || x == 8 || x == 11) = true →
      (x = 0 ∨ x = 3 ∨ x = 8 ∨ x = 11) ∧ x < 12 := by
    intro x hx
    simp only [Bool.or_eq_true, beq_iff_eq] at hx
    rcases hx with ((rfl | rfl) | rfl) | rfl <;> exact ⟨by omega, by omega⟩
  have hinv14_ok : ∀ x, (x = 0 ∨ x = 3 ∨ x = 8 ∨ x = 11) →
      (findStab14Inv x = 0 ∨ findStab14Inv x = 3 ∨ findStab14Inv x = 8 ∨ findStab14Inv x = 11) ∧ findStab14Inv x < 12 := by
    intro x hx; rcases hx with rfl | rfl | rfl | rfl <;> exact ⟨by decide, by decide⟩
  cases hkind : sc.kind with
  | zero =>
    rw [hkind] at hsc
    simp only [Bool.and_eq_true, beq_iff_eq] at hsc
    rcases hsc with ⟨⟨⟨⟨⟨ht1, ht2⟩, hs1b⟩, hs2b⟩, hl1⟩, hl2⟩
    have ⟨hs1, hs1_lt⟩ := hmem_s14 sc.s1 hs1b
    have ⟨hs2, _⟩ := hmem_s14 sc.s2 hs2b
    have ⟨hs2i, hs2i_lt⟩ := hinv14_ok sc.s2 hs2
    unfold A15PhaseOK at h ⊢
    dsimp only [a15SigmaFin] at *
    simp only [ht1, ht2] at h ⊢
    rcases h with ⟨htp, a, hld, hA, hm⟩
    let s1f : Fin 12 := ⟨sc.s1, hs1_lt⟩
    let s2if : Fin 12 := ⟨findStab14Inv sc.s2, hs2i_lt⟩
    have hA1 : Z14Aligned M m.1 (z14CompFin a s1f) := z14Aligned_stab M hIso hMer hA s1f hs1
    let m0 := M.mkZ14 m.1 hA1.1 (z14AutFin (z14CompFin a s1f) ⟨0, by decide⟩)
    have hm_eq : m = M.nextN sc.rot m0 := by
      have harg : (⟨a15LocalTree.getD d.val 0, hld⟩ : Fin 72) = z14NextNFin sc.rot (z14AutFin s1f ⟨0, by decide⟩) :=
        Fin.ext (by dsimp only; rw [hl1, z14NextNFin_val]; rfl)
      calc m = M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩) := hm
        _ = M.mkZ14 m.1 hA1.1 (z14NextNFin sc.rot (z14AutFin (z14CompFin a s1f) ⟨0, by decide⟩)) := by
            apply cellDart_ext_same; rw [harg, z14AutFin_nextN, ← z14AutFin_comp]
        _ = M.nextN sc.rot m0 := (mkZ14_nextN M m.1 hA1.1 sc.rot _).symm
    rcases canon_sigma_hex M hIso hA1 with ⟨htp', a', hA', hsm0⟩
    have hsm_eq : M.sigma m = M.prevN sc.rot (M.sigma m0) := (congrArg M.sigma hm_eq).trans (M.sigma_nextN sc.rot m0)
    have hcell_eq : (M.sigma m).1 = (M.sigma m0).1 := (congrArg Sigma.fst hsm_eq).trans (M.prevN_cell sc.rot _)
    have hld2 : a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0 < 72 := by
      have := all_range_spec a15_local_lt_bool (a15SigmaFin d).isLt; simpa [a15SigmaFin, ht2, protoDarts] using this
    have htp_sm : M.cellTypeOf (M.sigma m).1 = .Z14 := by rw [hcell_eq]; exact htp'
    have hA_fin : Z14Aligned M (M.sigma m).1 (z14CompFin a' s2if) := by
      rw [hcell_eq]; exact z14Aligned_stab M hIso hMer hA' s2if hs2i
    refine ⟨htp_sm, z14CompFin a' s2if, hld2, hA_fin, ?_⟩
    have harg2 : z14PrevNFin sc.rot ⟨0, by decide⟩ = z14AutFin s2if ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩ :=
      Fin.ext (by rw [z14PrevNFin_val]; exact hl2)
    calc M.sigma m = M.prevN sc.rot (M.sigma m0) := hsm_eq
      _ = M.prevN sc.rot (M.mkZ14 (M.sigma m0).1 htp' (z14AutFin a' ⟨0, by decide⟩)) := congrArg (M.prevN sc.rot) hsm0
      _ = M.mkZ14 (M.sigma m0).1 htp' (z14PrevNFin sc.rot (z14AutFin a' ⟨0, by decide⟩)) := mkZ14_prevN M _ htp' sc.rot _
      _ = M.mkZ14 (M.sigma m).1 htp_sm (z14AutFin (z14CompFin a' s2if) ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩) := by
          apply cellDart_ext hcell_eq.symm
          rw [← z14AutFin_prevN, harg2, ← z14AutFin_comp]
  | succ k =>
    cases k with
    | zero =>
      rw [hkind] at hsc
      simp only [Bool.and_eq_true, beq_iff_eq] at hsc
      rcases hsc with ⟨⟨⟨⟨⟨⟨ht1, ht2⟩, hs1b⟩, _⟩, hs2ib⟩, hl1⟩, hl2⟩
      have ⟨hs1, hs1_lt⟩ := hmem_s14 sc.s1 hs1b
      have ⟨hs2i_mem, hs2i_lt⟩ := hmem_z12 (findStab12Inv sc.s2) hs2ib
      unfold A15PhaseOK at h ⊢
      dsimp only [a15SigmaFin] at *
      simp only [ht1, ht2] at h ⊢
      rcases h with ⟨htp, a, hld, hA, hm⟩
      let s1f : Fin 12 := ⟨sc.s1, hs1_lt⟩
      let s2if : Fin 60 := ⟨findStab12Inv sc.s2, hs2i_lt⟩
      have hA1 : Z14Aligned M m.1 (z14CompFin a s1f) := z14Aligned_stab M hIso hMer hA s1f hs1
      let m0 := M.mkZ14 m.1 hA1.1 (z14AutFin (z14CompFin a s1f) ⟨6, by decide⟩)
      have hm_eq : m = M.nextN sc.rot m0 := by
        have harg : (⟨a15LocalTree.getD d.val 0, hld⟩ : Fin 72) = z14NextNFin sc.rot (z14AutFin s1f ⟨6, by decide⟩) :=
          Fin.ext (by dsimp only; rw [hl1, z14NextNFin_val]; rfl)
        calc m = M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩) := hm
          _ = M.mkZ14 m.1 hA1.1 (z14NextNFin sc.rot (z14AutFin (z14CompFin a s1f) ⟨6, by decide⟩)) := by
              apply cellDart_ext_same; rw [harg, z14AutFin_nextN, ← z14AutFin_comp]
          _ = M.nextN sc.rot m0 := (mkZ14_nextN M m.1 hA1.1 sc.rot _).symm
      rcases canon_sigma_z14_to_z12 M hA1 with ⟨htp', q', hQ', hsm0⟩
      have hsm_eq : M.sigma m = M.prevN sc.rot (M.sigma m0) := (congrArg M.sigma hm_eq).trans (M.sigma_nextN sc.rot m0)
      have hcell_eq : (M.sigma m).1 = (M.sigma m0).1 := (congrArg Sigma.fst hsm_eq).trans (M.prevN_cell sc.rot _)
      have hld2 : a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0 < 60 := by
        have := all_range_spec a15_local_lt_bool (a15SigmaFin d).isLt; simpa [a15SigmaFin, ht2, protoDarts] using this
      have htp_sm : M.cellTypeOf (M.sigma m).1 = .Z12 := by rw [hcell_eq]; exact htp'
      have hQ_fin : Z12Aligned M (M.sigma m).1 (z12CompFin q' s2if) := by
        rw [hcell_eq]; exact z12Aligned_stab M hIso hMer hQ' s2if hs2i_mem
      refine ⟨htp_sm, z12CompFin q' s2if, hld2, hQ_fin, ?_⟩
      have harg2 : z12PrevNFin sc.rot ⟨0, by decide⟩ = z12AutFin s2if ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩ :=
        Fin.ext (by rw [z12PrevNFin_val]; exact hl2)
      calc M.sigma m = M.prevN sc.rot (M.sigma m0) := hsm_eq
        _ = M.prevN sc.rot (M.mkZ12 (M.sigma m0).1 htp' (z12AutFin q' ⟨0, by decide⟩)) := congrArg (M.prevN sc.rot) hsm0
        _ = M.mkZ12 (M.sigma m0).1 htp' (z12PrevNFin sc.rot (z12AutFin q' ⟨0, by decide⟩)) := mkZ12_prevN M _ htp' sc.rot _
        _ = M.mkZ12 (M.sigma m).1 htp_sm (z12AutFin (z12CompFin q' s2if) ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩) := by
            apply cellDart_ext hcell_eq.symm
            rw [← z12AutFin_prevN, harg2, ← z12AutFin_comp]
    | succ k =>
      cases k with
      | zero =>
        rw [hkind] at hsc
        simp only [Bool.and_eq_true, beq_iff_eq] at hsc
        rcases hsc with ⟨⟨⟨⟨⟨ht1, ht2⟩, hs1b⟩, hs2b⟩, hl1⟩, hl2⟩
        have ⟨hs1, hs1_lt⟩ := hmem_s14 sc.s1 hs1b
        have ⟨hs2, _⟩ := hmem_s14 sc.s2 hs2b
        have ⟨hs2i, hs2i_lt⟩ := hinv14_ok sc.s2 hs2
        unfold A15PhaseOK at h ⊢
        dsimp only [a15SigmaFin] at *
        simp only [ht1, ht2] at h ⊢
        rcases h with ⟨htp, a, hld, hA, hm⟩
        let s1f : Fin 12 := ⟨sc.s1, hs1_lt⟩
        let s2if : Fin 12 := ⟨findStab14Inv sc.s2, hs2i_lt⟩
        have hA1 : Z14Aligned M m.1 (z14CompFin a s1f) := z14Aligned_stab M hIso hMer hA s1f hs1
        let m0 := M.mkZ14 m.1 hA1.1 (z14AutFin (z14CompFin a s1f) ⟨11, by decide⟩)
        have hm_eq : m = M.nextN sc.rot m0 := by
          have harg : (⟨a15LocalTree.getD d.val 0, hld⟩ : Fin 72) = z14NextNFin sc.rot (z14AutFin s1f ⟨11, by decide⟩) :=
            Fin.ext (by dsimp only; rw [hl1, z14NextNFin_val]; rfl)
          calc m = M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩) := hm
            _ = M.mkZ14 m.1 hA1.1 (z14NextNFin sc.rot (z14AutFin (z14CompFin a s1f) ⟨11, by decide⟩)) := by
                apply cellDart_ext_same; rw [harg, z14AutFin_nextN, ← z14AutFin_comp]
            _ = M.nextN sc.rot m0 := (mkZ14_nextN M m.1 hA1.1 sc.rot _).symm
        rcases canon_sigma_m1 M hIso hMer hA1 with ⟨htp', a', hA', hsm0⟩
        have hsm_eq : M.sigma m = M.prevN sc.rot (M.sigma m0) := (congrArg M.sigma hm_eq).trans (M.sigma_nextN sc.rot m0)
        have hcell_eq : (M.sigma m).1 = (M.sigma m0).1 := (congrArg Sigma.fst hsm_eq).trans (M.prevN_cell sc.rot _)
        have hld2 : a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0 < 72 := by
          have := all_range_spec a15_local_lt_bool (a15SigmaFin d).isLt; simpa [a15SigmaFin, ht2, protoDarts] using this
        have htp_sm : M.cellTypeOf (M.sigma m).1 = .Z14 := by rw [hcell_eq]; exact htp'
        have hA_fin : Z14Aligned M (M.sigma m).1 (z14CompFin a' s2if) := by
          rw [hcell_eq]; exact z14Aligned_stab M hIso hMer hA' s2if hs2i
        refine ⟨htp_sm, z14CompFin a' s2if, hld2, hA_fin, ?_⟩
        have harg2 : z14PrevNFin sc.rot ⟨30, by decide⟩ = z14AutFin s2if ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩ :=
          Fin.ext (by rw [z14PrevNFin_val]; exact hl2)
        calc M.sigma m = M.prevN sc.rot (M.sigma m0) := hsm_eq
          _ = M.prevN sc.rot (M.mkZ14 (M.sigma m0).1 htp' (z14AutFin a' ⟨30, by decide⟩)) := congrArg (M.prevN sc.rot) hsm0
          _ = M.mkZ14 (M.sigma m0).1 htp' (z14PrevNFin sc.rot (z14AutFin a' ⟨30, by decide⟩)) := mkZ14_prevN M _ htp' sc.rot _
          _ = M.mkZ14 (M.sigma m).1 htp_sm (z14AutFin (z14CompFin a' s2if) ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩) := by
              apply cellDart_ext hcell_eq.symm
              rw [← z14AutFin_prevN, harg2, ← z14AutFin_comp]
      | succ k =>
        cases k with
        | zero =>
          rw [hkind] at hsc
          simp only [Bool.and_eq_true, beq_iff_eq] at hsc
          rcases hsc with ⟨⟨⟨⟨⟨ht1, ht2⟩, hs1b⟩, hs2b⟩, hl1⟩, hl2⟩
          have ⟨hs1, hs1_lt⟩ := hmem_s14 sc.s1 hs1b
          have ⟨hs2, _⟩ := hmem_s14 sc.s2 hs2b
          have ⟨hs2i, hs2i_lt⟩ := hinv14_ok sc.s2 hs2
          unfold A15PhaseOK at h ⊢
          dsimp only [a15SigmaFin] at *
          simp only [ht1, ht2] at h ⊢
          rcases h with ⟨htp, a, hld, hA, hm⟩
          let s1f : Fin 12 := ⟨sc.s1, hs1_lt⟩
          let s2if : Fin 12 := ⟨findStab14Inv sc.s2, hs2i_lt⟩
          have hA1 : Z14Aligned M m.1 (z14CompFin a s1f) := z14Aligned_stab M hIso hMer hA s1f hs1
          let m0 := M.mkZ14 m.1 hA1.1 (z14AutFin (z14CompFin a s1f) ⟨16, by decide⟩)
          have hm_eq : m = M.nextN sc.rot m0 := by
            have harg : (⟨a15LocalTree.getD d.val 0, hld⟩ : Fin 72) = z14NextNFin sc.rot (z14AutFin s1f ⟨16, by decide⟩) :=
              Fin.ext (by dsimp only; rw [hl1, z14NextNFin_val]; rfl)
            calc m = M.mkZ14 m.1 htp (z14AutFin a ⟨a15LocalTree.getD d.val 0, hld⟩) := hm
              _ = M.mkZ14 m.1 hA1.1 (z14NextNFin sc.rot (z14AutFin (z14CompFin a s1f) ⟨16, by decide⟩)) := by
                  apply cellDart_ext_same; rw [harg, z14AutFin_nextN, ← z14AutFin_comp]
              _ = M.nextN sc.rot m0 := (mkZ14_nextN M m.1 hA1.1 sc.rot _).symm
          rcases canon_sigma_m2 M hIso hMer hA1 with ⟨htp', a', hA', hsm0⟩
          have hsm_eq : M.sigma m = M.prevN sc.rot (M.sigma m0) := (congrArg M.sigma hm_eq).trans (M.sigma_nextN sc.rot m0)
          have hcell_eq : (M.sigma m).1 = (M.sigma m0).1 := (congrArg Sigma.fst hsm_eq).trans (M.prevN_cell sc.rot _)
          have hld2 : a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0 < 72 := by
            have := all_range_spec a15_local_lt_bool (a15SigmaFin d).isLt; simpa [a15SigmaFin, ht2, protoDarts] using this
          have htp_sm : M.cellTypeOf (M.sigma m).1 = .Z14 := by rw [hcell_eq]; exact htp'
          have hA_fin : Z14Aligned M (M.sigma m).1 (z14CompFin a' s2if) := by
            rw [hcell_eq]; exact z14Aligned_stab M hIso hMer hA' s2if hs2i
          refine ⟨htp_sm, z14CompFin a' s2if, hld2, hA_fin, ?_⟩
          have harg2 : z14PrevNFin sc.rot ⟨32, by decide⟩ = z14AutFin s2if ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩ :=
            Fin.ext (by rw [z14PrevNFin_val]; exact hl2)
          calc M.sigma m = M.prevN sc.rot (M.sigma m0) := hsm_eq
            _ = M.prevN sc.rot (M.mkZ14 (M.sigma m0).1 htp' (z14AutFin a' ⟨32, by decide⟩)) := congrArg (M.prevN sc.rot) hsm0
            _ = M.mkZ14 (M.sigma m0).1 htp' (z14PrevNFin sc.rot (z14AutFin a' ⟨32, by decide⟩)) := mkZ14_prevN M _ htp' sc.rot _
            _ = M.mkZ14 (M.sigma m).1 htp_sm (z14AutFin (z14CompFin a' s2if) ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩) := by
                apply cellDart_ext hcell_eq.symm
                rw [← z14AutFin_prevN, harg2, ← z14AutFin_comp]
        | succ k =>
          cases k with
          | zero =>
            rw [hkind] at hsc
            simp only [Bool.and_eq_true, beq_iff_eq] at hsc
            rcases hsc with ⟨⟨⟨⟨⟨ht1, ht2⟩, hs1b⟩, hs2b⟩, hl1⟩, hl2⟩
            have ⟨hs1_mem, hs1_lt⟩ := hmem_z12 sc.s1 hs1b
            have ⟨hs2, _⟩ := hmem_s14 sc.s2 hs2b
            have ⟨hs2i, hs2i_lt⟩ := hinv14_ok sc.s2 hs2
            unfold A15PhaseOK at h ⊢
            dsimp only [a15SigmaFin] at *
            simp only [ht1, ht2] at h ⊢
            rcases h with ⟨htp, q, hld, hQ, hm⟩
            let s1f : Fin 60 := ⟨sc.s1, hs1_lt⟩
            let s2if : Fin 12 := ⟨findStab14Inv sc.s2, hs2i_lt⟩
            have hQ1 : Z12Aligned M m.1 (z12CompFin q s1f) := z12Aligned_stab M hIso hMer hQ s1f hs1_mem
            let m0 := M.mkZ12 m.1 hQ1.1 (z12AutFin (z12CompFin q s1f) ⟨0, by decide⟩)
            have hm_eq : m = M.nextN sc.rot m0 := by
              have harg : (⟨a15LocalTree.getD d.val 0, hld⟩ : Fin 60) = z12NextNFin sc.rot (z12AutFin s1f ⟨0, by decide⟩) :=
                Fin.ext (by dsimp only; rw [hl1, z12NextNFin_val]; rfl)
              calc m = M.mkZ12 m.1 htp (z12AutFin q ⟨a15LocalTree.getD d.val 0, hld⟩) := hm
                _ = M.mkZ12 m.1 hQ1.1 (z12NextNFin sc.rot (z12AutFin (z12CompFin q s1f) ⟨0, by decide⟩)) := by
                    apply cellDart_ext_same; rw [harg, z12AutFin_nextN, ← z12AutFin_comp]
                _ = M.nextN sc.rot m0 := (mkZ12_nextN M m.1 hQ1.1 sc.rot _).symm
            rcases canon_sigma_z12_to_z14 M hIso hQ1 with ⟨htp', a', hA', hsm0⟩
            have hsm_eq : M.sigma m = M.prevN sc.rot (M.sigma m0) := (congrArg M.sigma hm_eq).trans (M.sigma_nextN sc.rot m0)
            have hcell_eq : (M.sigma m).1 = (M.sigma m0).1 := (congrArg Sigma.fst hsm_eq).trans (M.prevN_cell sc.rot _)
            have hld2 : a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0 < 72 := by
              have := all_range_spec a15_local_lt_bool (a15SigmaFin d).isLt; simpa [a15SigmaFin, ht2, protoDarts] using this
            have htp_sm : M.cellTypeOf (M.sigma m).1 = .Z14 := by rw [hcell_eq]; exact htp'
            have hA_fin : Z14Aligned M (M.sigma m).1 (z14CompFin a' s2if) := by
              rw [hcell_eq]; exact z14Aligned_stab M hIso hMer hA' s2if hs2i
            refine ⟨htp_sm, z14CompFin a' s2if, hld2, hA_fin, ?_⟩
            have harg2 : z14PrevNFin sc.rot ⟨6, by decide⟩ = z14AutFin s2if ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩ :=
              Fin.ext (by rw [z14PrevNFin_val]; exact hl2)
            calc M.sigma m = M.prevN sc.rot (M.sigma m0) := hsm_eq
              _ = M.prevN sc.rot (M.mkZ14 (M.sigma m0).1 htp' (z14AutFin a' ⟨6, by decide⟩)) := congrArg (M.prevN sc.rot) hsm0
              _ = M.mkZ14 (M.sigma m0).1 htp' (z14PrevNFin sc.rot (z14AutFin a' ⟨6, by decide⟩)) := mkZ14_prevN M _ htp' sc.rot _
              _ = M.mkZ14 (M.sigma m).1 htp_sm (z14AutFin (z14CompFin a' s2if) ⟨a15LocalTree.getD (a15SigmaTree.getD d.val 0) 0, hld2⟩) := by
                  apply cellDart_ext hcell_eq.symm
                  rw [← z14AutFin_prevN, harg2, ← z14AutFin_comp]
          | succ _ => rw [hkind] at hsc; cases hsc

/-! ### Part 5: Sound Homotopy Rewriter & Global Constructive Universal-Cover Theorem (`Φ : a15Inf → M`) -/

def evalOp (op : FoamOp) (m : M.Dart) : M.Dart :=
  match op with
  | .N => M.nextD m
  | .P => M.prevD m
  | .T => M.tau m
  | .S => M.sigma m

def evalWord : List FoamOp → M.Dart → M.Dart
  | [], m => m
  | op :: rest, m => evalWord rest (evalOp M op m)

theorem evalWord_append (w1 w2 : List FoamOp) (m : M.Dart) :
    evalWord M (w1 ++ w2) m = evalWord M w2 (evalWord M w1 m) := by
  induction w1 generalizing m with
  | nil => rfl
  | cons op rest ih => exact ih (evalOp M op m)

theorem evalOp_inv (op : FoamOp) (m : M.Dart) :
    evalOp M op.inv (evalOp M op m) = m := by
  cases op with
  | N => exact M.toSimpleFoamMap.prev_next m
  | P => exact M.toSimpleFoamMap.next_prev m
  | T => exact M.toSimpleFoamMap.tau_invol m
  | S => exact M.sigma_invol m

theorem evalWord_inv (w : List FoamOp) (m : M.Dart) :
    evalWord M (invWord w) (evalWord M w m) = m := by
  induction w generalizing m with
  | nil => rfl
  | cons op rest ih =>
    have hinv : invWord (op :: rest) = invWord rest ++ [op.inv] := by
      simp [invWord]
    rw [hinv, evalWord_append]
    dsimp only [evalWord]
    rw [ih, evalOp_inv]

theorem evalWord_inv_left (w : List FoamOp) (m : M.Dart) :
    evalWord M w (evalWord M (invWord w) m) = m := by
  have hinv_op : ∀ o : FoamOp, o.inv.inv = o := by intro o; cases o <;> rfl
  have hinv_inv : invWord (invWord w) = w := by
    induction w with
    | nil => rfl
    | cons op rest ih =>
      have h1 : invWord (op :: rest) = invWord rest ++ [op.inv] := by simp [invWord]
      have h2 : invWord (invWord rest ++ [op.inv]) = op.inv.inv :: invWord (invWord rest) := by
        simp [invWord]
      rw [h1, h2, hinv_op, ih]
  have h := evalWord_inv M (invWord w) m
  rwa [hinv_inv] at h

-- Action of FoamOp on Fin 552 (modulo Z^3)
def a15StepFin (op : FoamOp) (d : Fin 552) : Fin 552 :=
  match op with
  | .N => a15NextFin d
  | .P => a15PrevFin d
  | .T => a15TauFin d
  | .S => a15SigmaFin d

def a15RunFin : List FoamOp → Fin 552 → Fin 552
  | [], d => d
  | op :: rest, d => a15RunFin rest (a15StepFin op d)

-- Fast Nat version for kernel `decide` (pure BTree lookup!)
def a15StepNat (op : FoamOp) (d : Nat) : Nat :=
  match op with
  | .N => a15NextTree.getD d 0
  | .P => a15PrevTree.getD d 0
  | .T => a15TauTree.getD d 0
  | .S => a15SigmaTree.getD d 0

def a15RunNat : List FoamOp → Nat → Nat
  | [], d => d
  | op :: rest, d => a15RunNat rest (a15StepNat op d)

theorem a15RunFin_val (w : List FoamOp) (d : Fin 552) :
    (a15RunFin w d).val = a15RunNat w d.val := by
  induction w generalizing d with
  | nil => rfl
  | cons op rest ih =>
    have h1 : (a15StepFin op d).val = a15StepNat op d.val := by cases op <;> rfl
    simpa [a15RunFin, a15RunNat, h1] using ih (a15StepFin op d)

theorem phase_preserved_word (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (w : List FoamOp) {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m) :
    A15PhaseOK M (a15RunFin w d) (evalWord M w m) := by
  induction w generalizing d m with
  | nil => exact h
  | cons op rest ih =>
    apply ih
    cases op with
    | N => exact phase_preserved_next M h
    | P => exact phase_preserved_prev M h
    | T => exact phase_preserved_tau M h
    | S => exact phase_preserved_sigma M hIso hMer h

def isCellWord : List FoamOp → Bool
  | [] => true
  | .S :: _ => false
  | _ :: rest => isCellWord rest

theorem cellWord_same_cell (w : List FoamOp) (hc : isCellWord w = true) (d : Fin 552) (m : M.Dart)
    (h : A15PhaseOK M d m) :
    (evalWord M w m).1 = m.1 ∧
    (∀ (_h1 : a15TypeOfCell (a15CellTree.getD d.val 0) = .Z12) (_htp : M.cellTypeOf m.1 = .Z12) (q : Fin 60),
      m.2.val = z12AutFn q.val (a15LocalTree.getD d.val 0) →
      (evalWord M w m).2.val = z12AutFn q.val (a15LocalTree.getD (a15RunFin w d).val 0)) ∧
    (∀ (_h1 : a15TypeOfCell (a15CellTree.getD d.val 0) = .Z14) (_htp : M.cellTypeOf m.1 = .Z14) (a : Fin 12),
      m.2.val = z14AutFn a.val (a15LocalTree.getD d.val 0) →
      (evalWord M w m).2.val = z14AutFn a.val (a15LocalTree.getD (a15RunFin w d).val 0)) := by
  induction w generalizing d m with
  | nil => exact ⟨rfl, fun _ _ _ heq => heq, fun _ _ _ heq => heq⟩
  | cons op rest ih =>
    cases op with
    | S => simp [isCellWord] at hc
    | N =>
      have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
      simp only [Bool.and_eq_true, beq_iff_eq] at hsc
      have hnext := phase_preserved_next M h
      have hrec := ih hc (a15NextFin d) (M.nextD m) hnext
      refine ⟨hrec.1, ?_, ?_⟩
      · intro h1 htp q heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15NextFin d).val 0) = .Z12 := by
          dsimp only [a15NextFin]; rw [hsc.1.1.1.1.1]; exact h1
        apply hrec.2.1 h1' htp q
        have hld : a15LocalTree.getD d.val 0 < 60 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.nextD m).2.val = protoNext .Z12 m.2.val := by simp [CellCompleteFoam.nextD, protoNextFin, htp]
        have hcomm := congrArg Fin.val (z12AutFin_next q ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15NextFin]; rw [hsc.1.1.1.1.2, h1, hm', heq]; exact hcomm.symm
      · intro h1 htp a heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15NextFin d).val 0) = .Z14 := by
          dsimp only [a15NextFin]; rw [hsc.1.1.1.1.1]; exact h1
        apply hrec.2.2 h1' htp a
        have hld : a15LocalTree.getD d.val 0 < 72 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.nextD m).2.val = protoNext .Z14 m.2.val := by simp [CellCompleteFoam.nextD, protoNextFin, htp]
        have hcomm := congrArg Fin.val (z14AutFin_next a ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15NextFin]; rw [hsc.1.1.1.1.2, h1, hm', heq]; exact hcomm.symm
    | P =>
      have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
      simp only [Bool.and_eq_true, beq_iff_eq] at hsc
      have hprev := phase_preserved_prev M h
      have hrec := ih hc (a15PrevFin d) (M.prevD m) hprev
      refine ⟨hrec.1, ?_, ?_⟩
      · intro h1 htp q heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15PrevFin d).val 0) = .Z12 := by
          dsimp only [a15PrevFin]; rw [hsc.1.1.1.2]; exact h1
        apply hrec.2.1 h1' htp q
        have hld : a15LocalTree.getD d.val 0 < 60 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.prevD m).2.val = protoPrev .Z12 m.2.val := by simp [CellCompleteFoam.prevD, protoPrevFin, htp]
        have hcomm := congrArg Fin.val (z12AutFin_prev q ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15PrevFin]; rw [hsc.1.1.2, h1, hm', heq]; exact hcomm.symm
      · intro h1 htp a heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15PrevFin d).val 0) = .Z14 := by
          dsimp only [a15PrevFin]; rw [hsc.1.1.1.2]; exact h1
        apply hrec.2.2 h1' htp a
        have hld : a15LocalTree.getD d.val 0 < 72 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.prevD m).2.val = protoPrev .Z14 m.2.val := by simp [CellCompleteFoam.prevD, protoPrevFin, htp]
        have hcomm := congrArg Fin.val (z14AutFin_prev a ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15PrevFin]; rw [hsc.1.1.2, h1, hm', heq]; exact hcomm.symm
    | T =>
      have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
      simp only [Bool.and_eq_true, beq_iff_eq] at hsc
      have htau := phase_preserved_tau M h
      have hrec := ih hc (a15TauFin d) (M.tau m) htau
      refine ⟨hrec.1, ?_, ?_⟩
      · intro h1 htp q heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15TauFin d).val 0) = .Z12 := by
          dsimp only [a15TauFin]; rw [hsc.1.2]; exact h1
        apply hrec.2.1 h1' htp q
        have hld : a15LocalTree.getD d.val 0 < 60 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.tau m).2.val = protoTau .Z12 m.2.val := by simp [CellCompleteFoam.tau, protoTauFin, htp]
        have hcomm := congrArg Fin.val (z12AutFin_tau q ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15TauFin]; rw [hsc.2, h1, hm', heq]; exact hcomm.symm
      · intro h1 htp a heq
        have h1' : a15TypeOfCell (a15CellTree.getD (a15TauFin d).val 0) = .Z14 := by
          dsimp only [a15TauFin]; rw [hsc.1.2]; exact h1
        apply hrec.2.2 h1' htp a
        have hld : a15LocalTree.getD d.val 0 < 72 := by
          have := all_range_spec a15_local_lt_bool d.isLt; simpa [h1, protoDarts] using this
        have hm' : (M.tau m).2.val = protoTau .Z14 m.2.val := by simp [CellCompleteFoam.tau, protoTauFin, htp]
        have hcomm := congrArg Fin.val (z14AutFin_tau a ⟨a15LocalTree.getD d.val 0, hld⟩)
        dsimp only [a15TauFin]; rw [hsc.2, h1, hm', heq]; exact hcomm.symm

/-- Soundness of Rule 1 (`cellEq`): two pure `{N, P, T}` words with identical `a15RunNat` action
    from `d` produce IDENTICAL darts on any `A15PhaseOK M d m` dart `m`! -/
theorem sound_cellEq {d : Fin 552} {m : M.Dart} (h : A15PhaseOK M d m)
    {u v : List FoamOp} (hu : isCellWord u = true) (hv : isCellWord v = true)
    (heq : a15RunNat u d.val = a15RunNat v d.val) :
    evalWord M u m = evalWord M v m := by
  have hu_c := cellWord_same_cell M u hu d m h
  have hv_c := cellWord_same_cell M v hv d m h
  have hfin : (a15RunFin u d).val = (a15RunFin v d).val := by rw [a15RunFin_val, a15RunFin_val, heq]
  have hcell : (evalWord M u m).1 = (evalWord M v m).1 := hu_c.1.trans hv_c.1.symm
  apply cellDart_ext hcell
  unfold A15PhaseOK at h
  cases htp_d : a15TypeOfCell (a15CellTree.getD d.val 0) with
  | Z12 =>
    simp only [htp_d] at h
    rcases h with ⟨htp, q, hld, _, hm⟩
    have hm_val : m.2.val = z12AutFn q.val (a15LocalTree.getD d.val 0) := by
      have := congrArg (fun x : M.Dart => x.2.val) hm; simpa [mkZ12, z12AutFin] using this
    rw [hu_c.2.1 htp_d htp q hm_val, hv_c.2.1 htp_d htp q hm_val, hfin]
  | Z14 =>
    simp only [htp_d] at h
    rcases h with ⟨htp, a, hld, _, hm⟩
    have hm_val : m.2.val = z14AutFn a.val (a15LocalTree.getD d.val 0) := by
      have := congrArg (fun x : M.Dart => x.2.val) hm; simpa [mkZ14, z14AutFin] using this
    rw [hu_c.2.2 htp_d htp a hm_val, hv_c.2.2 htp_d htp a hm_val, hfin]

def repOp (op : FoamOp) : Nat → List FoamOp
  | 0 => []
  | k + 1 => op :: repOp op k

theorem evalWord_repN (k : Nat) (m : M.Dart) : evalWord M (repOp .N k) m = M.nextN k m := by
  induction k generalizing m with
  | zero => rfl
  | succ k ih =>
    dsimp only [repOp, evalWord, evalOp]
    rw [ih]
    have hcomm : ∀ n (x : M.Dart), M.nextN n (M.nextD x) = M.nextD (M.nextN n x) := by
      intro n; induction n with | zero => intro _; rfl | succ n ihn => intro x; dsimp only [nextN]; rw [ihn]
    exact hcomm k m

theorem evalWord_repP (k : Nat) (m : M.Dart) : evalWord M (repOp .P k) m = prevN M k m := by
  induction k generalizing m with
  | zero => rfl
  | succ k ih =>
    dsimp only [repOp, evalWord, evalOp]
    rw [ih]
    have hcomm : ∀ n (x : M.Dart), prevN M n (M.prevD x) = M.prevD (prevN M n x) := by
      intro n; induction n with | zero => intro _; rfl | succ n ihn => intro x; dsimp only [prevN]; rw [ihn]
    exact hcomm k m

/-- Soundness of Rule 2 (`cancelFace`): `S ++ N^k ++ S` = `P^k` unconditionally! -/
theorem sound_cancelFace (k : Nat) (m : M.Dart) :
    evalWord M ([.S] ++ repOp .N k ++ [.S]) m = evalWord M (repOp .P k) m := by
  rw [evalWord_append, evalWord_append]
  dsimp only [evalWord, evalOp]
  rw [evalWord_repN, evalWord_repP, M.sigma_nextN, M.sigma_invol]

/-- Soundness of Rule 3 (`expandFace3C`): `S` = `N^k ++ [T, S, T, S, T] ++ N^k` unconditionally! -/
theorem sound_expandFace3C (k : Nat) (m : M.Dart) :
    evalWord M [.S] m = evalWord M (repOp .N k ++ [.T, .S, .T, .S, .T] ++ repOp .N k) m := by
  rw [evalWord_append, evalWord_append, evalWord_repN, evalWord_repN]
  dsimp only [evalWord, evalOp]
  -- By edge_3cycle: T(S(T(S(T(S x))))) = x => T(S(T(S(T y)))) = S y!
  have h5 : ∀ y : M.Dart, M.tau (M.sigma (M.tau (M.sigma (M.tau y)))) = M.sigma y := by
    intro y
    have h := M.edge_3cycle (M.sigma y)
    dsimp only at h
    rw [M.sigma_invol] at h
    exact h
  rw [h5, M.sigma_nextN]
  have hcancel : ∀ n (x : M.Dart), M.nextN n (prevN M n x) = x := by
    intro n; induction n with
    | zero => intro _; rfl
    | succ n ihn =>
      intro x; dsimp only [nextN, prevN]
      have hstep : ∀ k (y : M.Dart), M.nextN k (M.prevD y) = M.prevD (M.nextN k y) := by
        intro k; induction k with
        | zero => intro _; rfl
        | succ k ihk =>
          intro y; dsimp only [nextN]; rw [ihk, M.next_prev', M.prev_next']
      rw [hstep, M.next_prev']; exact ihn x
  exact (hcancel k (M.sigma m)).symm

/-- Executable step verifier on a word `w` starting from local dart `d0 : Nat`! -/
def applyVerifiedStep (d0 : Nat) (w : List FoamOp) (st : RewriteStep) : Option (List FoamOp) :=
  match st with
  | .cellEq pos lenOld newSub =>
    if pos + lenOld <= w.length then
      let pref := w.take pos
      let rest := w.drop pos
      let oldSub := rest.take lenOld
      let suff := rest.drop lenOld
      if isCellWord oldSub && isCellWord newSub then
        let dmid := a15RunNat pref d0
        if a15RunNat oldSub dmid == a15RunNat newSub dmid then
          some (pref ++ newSub ++ suff)
        else none
      else none
    else none
  | .cancelFace pos k =>
    let pat := [.S] ++ repOp .N k ++ [.S]
    let pref := w.take pos
    let rest := w.drop pos
    if rest.take pat.length == pat then
      some (pref ++ repOp .P k ++ rest.drop pat.length)
    else none
  | .expandFace3C pos k =>
    let pref := w.take pos
    let rest := w.drop pos
    if rest.take 1 == [.S] then
      some (pref ++ repOp .N k ++ [.T, .S, .T, .S, .T] ++ repOp .N k ++ rest.drop 1)
    else none

def verifyCertToEmpty (d0 : Nat) : List FoamOp → List RewriteStep → Bool
  | w, [] => w.isEmpty
  | w, st :: rest =>
    match applyVerifiedStep d0 w st with
    | some w' => verifyCertToEmpty d0 w' rest
    | none => false

theorem sound_applyVerifiedStep (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {d0 : Fin 552} {m : M.Dart} (hP : A15PhaseOK M d0 m)
    {w w' : List FoamOp} {st : RewriteStep}
    (hok : applyVerifiedStep d0.val w st = some w') :
    evalWord M w m = evalWord M w' m := by
  cases st with
  | cellEq pos lenOld newSub =>
    unfold applyVerifiedStep at hok
    dsimp only at hok
    split at hok
    · split at hok
      · split at hok
        · rename_i hlen hcw hrun
          simp only [Option.some.injEq] at hok
          subst hok
          simp only [Bool.and_eq_true] at hcw
          simp only [beq_iff_eq] at hrun
          have hw_split : w = w.take pos ++ (w.drop pos).take lenOld ++ (w.drop pos).drop lenOld := by
            rw [List.append_assoc, List.take_append_drop, List.take_append_drop]
          have hlhs : evalWord M w m = evalWord M (w.take pos ++ (w.drop pos).take lenOld ++ (w.drop pos).drop lenOld) m :=
            congrArg (fun u => evalWord M u m) hw_split
          rw [hlhs, evalWord_append, evalWord_append, evalWord_append, evalWord_append]
          have hmid := phase_preserved_word M hIso hMer (w.take pos) hP
          have hceq := sound_cellEq M hmid hcw.1 hcw.2 (by rw [a15RunFin_val]; exact hrun)
          rw [hceq]
        · cases hok
      · cases hok
    · cases hok
  | cancelFace pos k =>
    unfold applyVerifiedStep at hok
    dsimp only at hok
    split at hok
    · rename_i hpat
      simp only [Option.some.injEq] at hok
      simp only [beq_iff_eq] at hpat
      subst hok
      let pat : List FoamOp := [FoamOp.S] ++ repOp .N k ++ [FoamOp.S]
      have hpat' : (w.drop pos).take pat.length = pat := hpat
      have hw_split : w = w.take pos ++ pat ++ (w.drop pos).drop pat.length := by
        calc w = w.take pos ++ w.drop pos := (List.take_append_drop pos w).symm
          _ = w.take pos ++ ((w.drop pos).take pat.length ++ (w.drop pos).drop pat.length) :=
              congrArg (w.take pos ++ ·) (List.take_append_drop pat.length (w.drop pos)).symm
          _ = w.take pos ++ (pat ++ (w.drop pos).drop pat.length) := by rw [hpat']
          _ = w.take pos ++ pat ++ (w.drop pos).drop pat.length := (List.append_assoc _ _ _).symm
      have hlhs : evalWord M w m = evalWord M (w.take pos ++ pat ++ (w.drop pos).drop pat.length) m :=
        congrArg (fun u => evalWord M u m) hw_split
      rw [hlhs, evalWord_append, evalWord_append, sound_cancelFace, ← evalWord_append, ← evalWord_append, List.append_assoc]
    · cases hok
  | expandFace3C pos k =>
    unfold applyVerifiedStep at hok
    dsimp only at hok
    split at hok
    · rename_i hpat
      simp only [Option.some.injEq] at hok
      simp only [beq_iff_eq] at hpat
      subst hok
      have hw_split : w = w.take pos ++ [.S] ++ (w.drop pos).drop 1 := by
        rw [← hpat, List.append_assoc, List.take_append_drop, List.take_append_drop]
      have hlhs : evalWord M w m = evalWord M (w.take pos ++ [.S] ++ (w.drop pos).drop 1) m :=
        congrArg (fun u => evalWord M u m) hw_split
      rw [hlhs]
      simp only [List.append_assoc]
      rw [evalWord_append, evalWord_append, evalWord_append, evalWord_append, evalWord_append, evalWord_append]
      have he := sound_expandFace3C M k (evalWord M (w.take pos) m)
      rw [evalWord_append, evalWord_append] at he
      rw [he]
    · cases hok

/-- **MASTER SOUNDNESS THEOREM (`sound_verifyCertToEmpty`):**
    Any word `w` certified by `verifyCertToEmpty d0 w cert = true` acts as the **IDENTITY**
    on EVERY `A15PhaseOK M d0 m` dart `m` in ANY `CellCompleteFoam M`! -/
theorem sound_verifyCertToEmpty (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {d0 : Fin 552} {m : M.Dart} (hP : A15PhaseOK M d0 m)
    (w : List FoamOp) (cert : List RewriteStep)
    (hok : verifyCertToEmpty d0.val w cert = true) :
    evalWord M w m = m := by
  induction cert generalizing w with
  | nil =>
    unfold verifyCertToEmpty at hok
    cases w with | nil => rfl | cons _ _ => simp at hok
  | cons st rest ih =>
    unfold verifyCertToEmpty at hok
    cases hs : applyVerifiedStep d0.val w st with
    | none => rw [hs] at hok; cases hok
    | some w' =>
      rw [hs] at hok
      exact (sound_applyVerifiedStep M hIso hMer hP hs).trans (ih w' hok)

/-- Pure kernel `decide` verification of the 3 translation commutators! -/
theorem commXY_cert_ok : verifyCertToEmpty a15RootDart commXYWord commXYCert = true := by decide
theorem commYZ_cert_ok : verifyCertToEmpty a15RootDart commYZWord commYZCert = true := by decide
theorem commZX_cert_ok : verifyCertToEmpty a15RootDart commZXWord commZXCert = true := by decide

def powWord (w : List FoamOp) (e : Int) : List FoamOp :=
  if e == 0 then []
  else if e > 0 then w
  else invWord w

def shiftWord (dx dy dz : Int) : List FoamOp :=
  powWord wordX dx ++ powWord wordY dy ++ powWord wordZ dz

def faceCertLoop (e : FaceCertEntry) : List FoamOp :=
  let sd := a15SigmaTree.getD e.d 0
  let lhs := localWordOf e.d ++ [.S]
  let rhs := shiftWord e.dx e.dy e.dz ++ localWordOf sd
  lhs ++ invWord rhs

def verifyFaceGroup (g : List FaceCertEntry) : Bool :=
  g.all (fun e =>
    e.d < 552 &&
    e.dx == a15DxTree.getD e.d 0 &&
    e.dy == a15DyTree.getD e.d 0 &&
    e.dz == a15DzTree.getD e.d 0 &&
    (-1 ≤ e.dx && e.dx ≤ 1) &&
    (-1 ≤ e.dy && e.dy ≤ 1) &&
    (-1 ≤ e.dz && e.dz ≤ 1) &&
    verifyCertToEmpty a15RootDart (faceCertLoop e) e.steps)

/-- Pure kernel `decide` verification of ALL 54 undirected unit-cell face certificates! -/
theorem faceGroup0_ok : verifyFaceGroup faceCertGroup0 = true := by decide
theorem faceGroup1_ok : verifyFaceGroup faceCertGroup1 = true := by decide
theorem faceGroup2_ok : verifyFaceGroup faceCertGroup2 = true := by decide
theorem faceGroup3_ok : verifyFaceGroup faceCertGroup3 = true := by decide
theorem faceGroup4_ok : verifyFaceGroup faceCertGroup4 = true := by decide
theorem faceGroup5_ok : verifyFaceGroup faceCertGroup5 = true := by decide

theorem allFaceCerts54_ok : verifyFaceGroup allFaceCerts54 = true := by
  unfold allFaceCerts54 verifyFaceGroup
  simp only [List.all_append, Bool.and_eq_true]
  exact ⟨⟨⟨⟨⟨faceGroup0_ok, faceGroup1_ok⟩, faceGroup2_ok⟩, faceGroup3_ok⟩, faceGroup4_ok⟩, faceGroup5_ok⟩

-- Check that EVERY dart d in 0..551 has its half-face (or sigma-mate half-face) represented in allFaceCerts54,
-- and `wordX, wordY, wordZ` fix `a15RootDart` mod Z^3, and `localWordOf d` sends `a15RootDart -> d`!
theorem words_endpoint_check :
    a15RunNat wordX a15RootDart == a15RootDart &&
    a15RunNat wordY a15RootDart == a15RootDart &&
    a15RunNat wordZ a15RootDart == a15RootDart &&
    (List.range 552).all (fun d =>
      a15RunNat (localWordOf d) a15RootDart == d &&
      isCellWord (inCellWord (a15TypeTree.getD d 0) (a15LocalTree.getD d 0)) &&
      a15TypeTree.getD d 0 == (match a15TypeOfCell (a15CellTree.getD d 0) with | .Z12 => 0 | .Z14 => 1) &&
      allFaceCerts54.any (fun e =>
        let sd := a15SigmaTree.getD d 0
        (a15HfOfDartTree.getD d 0 == a15HfOfDartTree.getD e.d 0 &&
         a15DxTree.getD d 0 == e.dx && a15DyTree.getD d 0 == e.dy && a15DzTree.getD d 0 == e.dz) ||
        (a15HfOfDartTree.getD sd 0 == a15HfOfDartTree.getD e.d 0 &&
         a15DxTree.getD sd 0 == e.dx && a15DyTree.getD sd 0 == e.dy && a15DzTree.getD sd 0 == e.dz))) = true := by
  decide

theorem same_hf_is_nextN_bool :
    (List.range 552).all (fun d =>
      let rep := a15HfRepTree.getD (a15HfOfDartTree.getD d 0) 0
      (List.range 6).any (fun k => a15RunNat (repOp .N k) rep == d) &&
      a15CellTree.getD rep 0 == a15CellTree.getD d 0 &&
      a15HfOfDartTree.getD rep 0 == a15HfOfDartTree.getD d 0) = true := by
  decide

theorem hf_entry_is_rep_bool :
    allFaceCerts54.all (fun e => e.d == a15HfRepTree.getD (a15HfOfDartTree.getD e.d 0) 0) = true := by
  decide

/-! #### Constructive Global Covering Map `Φ : a15Inf.Dart → M.Dart` -/

def a15RootFin : Fin 552 := ⟨a15RootDart, by decide⟩

def iterWordNat (w : List FoamOp) : Nat → M.Dart → M.Dart
  | 0, m => m
  | k + 1, m => evalWord M w (iterWordNat w k m)

def iterWordInt (w : List FoamOp) (n : Int) (m : M.Dart) : M.Dart :=
  match n with
  | .ofNat k => iterWordNat M w k m
  | .negSucc k => iterWordNat M (invWord w) (k + 1) m

theorem iterWordInt_add (w : List FoamOp) (a b : Int) (m : M.Dart) :
    iterWordInt M w (a + b) m = iterWordInt M w a (iterWordInt M w b m) := by
  have hstep_pos : ∀ (n : Int) (x : M.Dart),
      iterWordInt M w (n + 1) x = evalWord M w (iterWordInt M w n x) := by
    intro n x
    cases n with
    | ofNat k => rfl
    | negSucc k =>
      cases k with
      | zero =>
        change x = evalWord M w (evalWord M (invWord w) x)
        exact (evalWord_inv_left M w x).symm
      | succ k =>
        change iterWordNat M (invWord w) (k + 1) x = evalWord M w (evalWord M (invWord w) (iterWordNat M (invWord w) (k + 1) x))
        exact (evalWord_inv_left M w _).symm
  have hstep_neg : ∀ (n : Int) (x : M.Dart),
      iterWordInt M w (n - 1) x = evalWord M (invWord w) (iterWordInt M w n x) := by
    intro n x
    have h := hstep_pos (n - 1) x
    have h1 : n - 1 + 1 = n := by omega
    rw [h1] at h
    have h2 := congrArg (evalWord M (invWord w)) h
    rw [evalWord_inv] at h2
    exact h2.symm
  -- Induction on `a` (ofNat / negSucc)
  cases a with
  | ofNat k =>
    induction k with
    | zero => simp [iterWordInt, iterWordNat]
    | succ k ih =>
      have heq : (Int.ofNat (k + 1) + b) = (Int.ofNat k + b) + 1 := by
        change (((k + 1 : Nat) : Int) + b) = ((k : Int) + b) + 1; omega
      rw [heq, hstep_pos, ih]; rfl
  | negSucc k =>
    induction k with
    | zero =>
      have heq : (Int.negSucc 0 + b) = b - 1 := by omega
      rw [heq, hstep_neg]; rfl
    | succ k ih =>
      have heq : (Int.negSucc (k + 1) + b) = (Int.negSucc k + b) - 1 := by
        simp only [Int.negSucc_eq]; omega
      rw [heq, hstep_neg, ih]; rfl

theorem iterWordInt_phase (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (w : List FoamOp) (hfix : a15RunNat w a15RootDart = a15RootDart)
    (n : Int) {m : M.Dart} (hP : A15PhaseOK M a15RootFin m) :
    A15PhaseOK M a15RootFin (iterWordInt M w n m) := by
  have hfix_fin : a15RunFin w a15RootFin = a15RootFin := Fin.ext (by rw [a15RunFin_val]; exact hfix)
  have hfix_inv : a15RunFin (invWord w) a15RootFin = a15RootFin := by
    have hinv_a15 : ∀ (u : List FoamOp) (d : Fin 552), a15RunFin (invWord u) (a15RunFin u d) = d := by
      intro u; induction u with
      | nil => intro _; rfl
      | cons op rest ih =>
        intro d
        have hstep_inv : ∀ (o : FoamOp) (x : Fin 552), a15StepFin o.inv (a15StepFin o x) = x := by
          intro o x
          cases o with
          | N =>
            have h := a15_next_mkDart 0 0 0 x; have hp := a15_prev_mkDart 0 0 0 (a15NextFin x)
            have hin := a15Inf.prev_next' (a15MkDart 0 0 0 x)
            change (⟨(a15MkDart 0 0 0 x).1, protoPrevFin _ (protoNextFin _ (a15MkDart 0 0 0 x).2)⟩ : CellDart a15CellTypeOf) = _ at hin
            have he1 : a15MkDart 0 0 0 (a15PrevFin (a15NextFin x)) = a15MkDart 0 0 0 x := by
              rw [← hp, ← h]; exact hin
            exact Fin.ext (a15MkDart_inj he1).2.2.2
          | P =>
            have hp := a15_prev_mkDart 0 0 0 x; have hn := a15_next_mkDart 0 0 0 (a15PrevFin x)
            have hin := a15Inf.next_prev' (a15MkDart 0 0 0 x)
            have he1 : a15MkDart 0 0 0 (a15NextFin (a15PrevFin x)) = a15MkDart 0 0 0 x := by
              rw [← hn, ← hp]; exact hin
            exact Fin.ext (a15MkDart_inj he1).2.2.2
          | T =>
            have ht1 := a15_tau_mkDart 0 0 0 x; have ht2 := a15_tau_mkDart 0 0 0 (a15TauFin x)
            have hin := a15Inf.tau_invol' (a15MkDart 0 0 0 x)
            have he1 : a15MkDart 0 0 0 (a15TauFin (a15TauFin x)) = a15MkDart 0 0 0 x := by
              rw [← ht2, ← ht1]; exact hin
            exact Fin.ext (a15MkDart_inj he1).2.2.2
          | S =>
            have hs := all_range_spec a15_sigma_invol_bool x.isLt
            exact Fin.ext (by simpa [a15StepFin, FoamOp.inv, a15SigmaFin] using hs)
        have happ : ∀ u1 u2 x, a15RunFin (u1 ++ u2) x = a15RunFin u2 (a15RunFin u1 x) := by
          intro u1; induction u1 with | nil => intro _ _; rfl | cons o r ihr => intro u2 x; exact ihr u2 (a15StepFin o x)
        have hinv : invWord (op :: rest) = invWord rest ++ [op.inv] := by simp [invWord]
        rw [hinv, happ]; dsimp only [a15RunFin]; rw [ih, hstep_inv]
    have := hinv_a15 w a15RootFin
    rwa [hfix_fin] at this
  have hnat : ∀ (u : List FoamOp), a15RunFin u a15RootFin = a15RootFin →
      ∀ k x, A15PhaseOK M a15RootFin x → A15PhaseOK M a15RootFin (iterWordNat M u k x) := by
    intro u hu k; induction k with
    | zero => intro x hx; exact hx
    | succ k ih =>
      intro x hx
      have h1 := phase_preserved_word M hIso hMer u (ih x hx)
      rwa [hu] at h1
  cases n with
  | ofNat k => exact hnat w hfix_fin k m hP
  | negSucc k => exact hnat (invWord w) hfix_inv (k + 1) m hP

-- Helper: commuting two words on all A15PhaseOK-root darts lifts to commuting their Int iterates!
theorem iterWordInt_comm (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (w1 w2 : List FoamOp)
    (hf1 : a15RunNat w1 a15RootDart = a15RootDart)
    (hf2 : a15RunNat w2 a15RootDart = a15RootDart)
    (hcomm : ∀ x, A15PhaseOK M a15RootFin x → evalWord M w2 (evalWord M w1 x) = evalWord M w1 (evalWord M w2 x))
    (a b : Int) {m : M.Dart} (hP : A15PhaseOK M a15RootFin m) :
    iterWordInt M w2 b (iterWordInt M w1 a m) = iterWordInt M w1 a (iterWordInt M w2 b m) := by
  have hf1_fin : a15RunFin w1 a15RootFin = a15RootFin := Fin.ext (by rw [a15RunFin_val]; exact hf1)
  have hf2_fin : a15RunFin w2 a15RootFin = a15RootFin := Fin.ext (by rw [a15RunFin_val]; exact hf2)
  have hcomm_1step : ∀ (x : M.Dart), A15PhaseOK M a15RootFin x →
      evalWord M (invWord w1) (evalWord M w2 x) = evalWord M w2 (evalWord M (invWord w1) x) := by
    intro x hx
    have hpx : A15PhaseOK M a15RootFin (evalWord M (invWord w1) x) :=
      iterWordInt_phase M hIso hMer w1 hf1 (Int.negSucc 0) hx
    have h1 := hcomm (evalWord M (invWord w1) x) hpx
    rw [evalWord_inv_left] at h1
    have h2 := congrArg (evalWord M (invWord w1)) h1
    rw [evalWord_inv] at h2
    exact h2
  -- First commute `iterWordInt w1 a` with `evalWord w2`
  have hcomm_a_w2 : ∀ (n : Int) (x : M.Dart), A15PhaseOK M a15RootFin x →
      evalWord M w2 (iterWordInt M w1 n x) = iterWordInt M w1 n (evalWord M w2 x) := by
    intro n; cases n with
    | ofNat k =>
      induction k with
      | zero => intro _ _; rfl
      | succ k ih =>
        intro x hx
        have hpx : A15PhaseOK M a15RootFin (iterWordNat M w1 k x) := iterWordInt_phase M hIso hMer w1 hf1 k hx
        dsimp only [iterWordInt, iterWordNat] at *
        rw [hcomm _ hpx, ih x hx]
    | negSucc k =>
      induction k with
      | zero =>
        intro x hx; exact (hcomm_1step x hx).symm
      | succ k ih =>
        intro x hx
        have hpx : A15PhaseOK M a15RootFin (iterWordNat M (invWord w1) (k + 1) x) :=
          iterWordInt_phase M hIso hMer w1 hf1 (Int.negSucc k) hx
        dsimp only [iterWordInt, iterWordNat] at *
        rw [← hcomm_1step _ hpx, ih x hx]
  have hcomm_a_w2inv : ∀ (n : Int) (x : M.Dart), A15PhaseOK M a15RootFin x →
      evalWord M (invWord w2) (iterWordInt M w1 n x) = iterWordInt M w1 n (evalWord M (invWord w2) x) := by
    intro n x hx
    have hpx : A15PhaseOK M a15RootFin (evalWord M (invWord w2) x) :=
      iterWordInt_phase M hIso hMer w2 hf2 (Int.negSucc 0) hx
    have h1 := hcomm_a_w2 n (evalWord M (invWord w2) x) hpx
    rw [evalWord_inv_left] at h1
    have h2 := congrArg (evalWord M (invWord w2)) h1
    rw [evalWord_inv] at h2
    exact h2.symm
  cases b with
  | ofNat k =>
    induction k with
    | zero => rfl
    | succ k ih =>
      have hpx : A15PhaseOK M a15RootFin (iterWordNat M w2 k m) := iterWordInt_phase M hIso hMer w2 hf2 k hP
      dsimp only [iterWordInt, iterWordNat] at *
      rw [ih, hcomm_a_w2 a _ hpx]
  | negSucc k =>
    induction k with
    | zero => exact hcomm_a_w2inv a m hP
    | succ k ih =>
      have hpx : A15PhaseOK M a15RootFin (iterWordNat M (invWord w2) (k + 1) m) :=
        iterWordInt_phase M hIso hMer w2 hf2 (Int.negSucc k) hP
      dsimp only [iterWordInt, iterWordNat] at *
      rw [ih, hcomm_a_w2inv a _ hpx]

/-- The constructive universal-cover map `Phi : a15Inf.Dart → M.Dart` from a rooted aligned `Z14`
    hex dart `m0` (`A15PhaseOK M a15RootFin m0`)! -/
def Phi (m0 : M.Dart) (u : a15Inf.Dart) : M.Dart :=
  let d := a15GlobalIdx u.1.2.2.2 u.2
  let base := iterWordInt M wordZ u.1.2.2.1 (iterWordInt M wordY u.1.2.1 (iterWordInt M wordX u.1.1 m0))
  evalWord M (localWordOf d.val) base

theorem Phi_mkDart (m0 : M.Dart) (x y z : Int) (d : Fin 552) :
    Phi M m0 (a15MkDart x y z d) =
    evalWord M (localWordOf d.val) (iterWordInt M wordZ z (iterWordInt M wordY y (iterWordInt M wordX x m0))) := by
  unfold Phi
  dsimp only
  have hidx : (a15GlobalIdx (a15MkDart x y z d).1.2.2.2 (a15MkDart x y z d).2).val = d.val :=
    a15GlobalIdx_mkDart x y z d
  rw [hidx]; rfl

theorem Phi_phase (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (x y z : Int) (d : Fin 552) :
    A15PhaseOK M d (Phi M m0 (a15MkDart x y z d)) := by
  have hwe := words_endpoint_check
  simp only [Bool.and_eq_true, beq_iff_eq] at hwe
  have hbX := iterWordInt_phase M hIso hMer wordX hwe.1.1.1 x h0
  have hbY := iterWordInt_phase M hIso hMer wordY hwe.1.1.2 y hbX
  have hbZ := iterWordInt_phase M hIso hMer wordZ hwe.1.2 z hbY
  have hl := all_range_spec hwe.2 d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hl
  have hfin : a15RunFin (localWordOf d.val) a15RootFin = d := Fin.ext (by rw [a15RunFin_val]; exact hl.1.1.1)
  rw [Phi_mkDart]
  have hp := phase_preserved_word M hIso hMer (localWordOf d.val) hbZ
  rwa [hfin] at hp

theorem Phi_root (_hIso : M.IsolatedZ12) (_hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (_h0 : A15PhaseOK M a15RootFin m0) :
    Phi M m0 (a15MkDart 0 0 0 a15RootFin) = m0 := by
  rw [Phi_mkDart]
  change evalWord M (localWordOf a15RootDart) m0 = m0
  have hwe : localWordOf a15RootDart = [] := by decide
  rw [hwe]; rfl

theorem Phi_comm_npt (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (u : a15Inf.Dart) :
    Phi M m0 (a15Inf.nextD u) = M.nextD (Phi M m0 u) ∧
    Phi M m0 (a15Inf.prevD u) = M.prevD (Phi M m0 u) ∧
    Phi M m0 (a15Inf.tau u) = M.tau (Phi M m0 u) := by
  rw [← a15MkDart_globalIdx u]
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d
  let x := u.1.1; let y := u.1.2.1; let z := u.1.2.2.1
  have hwe := words_endpoint_check
  simp only [Bool.and_eq_true, beq_iff_eq] at hwe
  have hbZ : A15PhaseOK M a15RootFin (iterWordInt M wordZ z (iterWordInt M wordY y (iterWordInt M wordX x m0))) :=
    iterWordInt_phase M hIso hMer wordZ hwe.1.2 z
      (iterWordInt_phase M hIso hMer wordY hwe.1.1.2 y
        (iterWordInt_phase M hIso hMer wordX hwe.1.1.1 x h0))
  let base := iterWordInt M wordZ z (iterWordInt M wordY y (iterWordInt M wordX x m0))
  have hsc := all_range_spec a15_same_cell_npt_bool d.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hsc
  have hcell_op : ∀ (op : FoamOp) (d' : Fin 552),
      op ≠ .S → a15CellTree.getD d'.val 0 = a15CellTree.getD d.val 0 →
      a15StepNat op d.val = d'.val →
      evalWord M (localWordOf d'.val) base = evalOp M op (evalWord M (localWordOf d.val) base) := by
    intro op d' hop hcs hstep
    have hc_rep_eq : cellRepWord (a15CellTree.getD d'.val 0) = cellRepWord (a15CellTree.getD d.val 0) := by rw [hcs]
    have hl_d := all_range_spec hwe.2 d.isLt
    have hl_d' := all_range_spec hwe.2 d'.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hl_d hl_d'
    have hrep_p : A15PhaseOK M (a15RunFin (cellRepWord (a15CellTree.getD d.val 0)) a15RootFin)
        (evalWord M (cellRepWord (a15CellTree.getD d.val 0)) base) :=
      phase_preserved_word M hIso hMer _ hbZ
    have hcw1 : isCellWord (inCellWord (a15TypeTree.getD d'.val 0) (a15LocalTree.getD d'.val 0)) = true := hl_d'.1.1.2
    have hcw2 : isCellWord (inCellWord (a15TypeTree.getD d.val 0) (a15LocalTree.getD d.val 0) ++ [op]) = true := by
      have h1 : isCellWord (inCellWord (a15TypeTree.getD d.val 0) (a15LocalTree.getD d.val 0)) = true := hl_d.1.1.2
      have h2 : isCellWord [op] = true := by cases op with | S => exact absurd rfl hop | _ => rfl
      have happ : ∀ a b, isCellWord a = true → isCellWord b = true → isCellWord (a ++ b) = true := by
        intro a; induction a with
        | nil => intro _ _ hb; exact hb
        | cons o r ih =>
          intro b ha hb
          cases o with
          | S => simp [isCellWord] at ha
          | N => exact ih b ha hb
          | P => exact ih b ha hb
          | T => exact ih b ha hb
      exact happ _ _ h1 h2
    have hrun_eq : a15RunNat (inCellWord (a15TypeTree.getD d'.val 0) (a15LocalTree.getD d'.val 0))
        (a15RunFin (cellRepWord (a15CellTree.getD d.val 0)) a15RootFin).val =
        a15RunNat (inCellWord (a15TypeTree.getD d.val 0) (a15LocalTree.getD d.val 0) ++ [op])
        (a15RunFin (cellRepWord (a15CellTree.getD d.val 0)) a15RootFin).val := by
      have happ : ∀ u1 u2 st, a15RunNat (u1 ++ u2) st = a15RunNat u2 (a15RunNat u1 st) := by
        intro u1; induction u1 with | nil => intro _ _; rfl | cons o r ihr => intro u2 st; exact ihr u2 (a15StepNat o st)
      rw [a15RunFin_val, ← happ, ← happ]
      have hL : a15RunNat (cellRepWord (a15CellTree.getD d.val 0) ++ inCellWord (a15TypeTree.getD d'.val 0) (a15LocalTree.getD d'.val 0)) a15RootDart = d'.val := by
        rw [← hc_rep_eq]; exact hl_d'.1.1.1
      have hR : a15RunNat (cellRepWord (a15CellTree.getD d.val 0) ++ (inCellWord (a15TypeTree.getD d.val 0) (a15LocalTree.getD d.val 0) ++ [op])) a15RootDart = d'.val := by
        rw [← List.append_assoc, happ]; change a15StepNat op (a15RunNat (localWordOf d.val) a15RootDart) = d'.val
        rw [hl_d.1.1.1]; exact hstep
      exact hL.trans hR.symm
    have hceq := sound_cellEq M hrep_p hcw1 hcw2 hrun_eq
    unfold localWordOf
    rw [hc_rep_eq, evalWord_append, evalWord_append, hceq, evalWord_append]; rfl
  refine ⟨?_, ?_, ?_⟩
  · have hstep := a15_next_mkDart x y z d
    change Phi M m0 (a15Inf.nextD (a15MkDart x y z d)) = M.nextD (Phi M m0 (a15MkDart x y z d))
    have hnd : a15Inf.nextD (a15MkDart x y z d) = a15MkDart x y z (a15NextFin d) := hstep
    rw [hnd, Phi_mkDart, Phi_mkDart]
    exact hcell_op .N (a15NextFin d) (by decide) hsc.1.1.1.1.1 rfl
  · have hstep := a15_prev_mkDart x y z d
    change Phi M m0 (a15Inf.prevD (a15MkDart x y z d)) = M.prevD (Phi M m0 (a15MkDart x y z d))
    have hpd : a15Inf.prevD (a15MkDart x y z d) = a15MkDart x y z (a15PrevFin d) := hstep
    rw [hpd, Phi_mkDart, Phi_mkDart]
    exact hcell_op .P (a15PrevFin d) (by decide) hsc.1.1.1.2 rfl
  · have hstep := a15_tau_mkDart x y z d
    change Phi M m0 (a15Inf.tau (a15MkDart x y z d)) = M.tau (Phi M m0 (a15MkDart x y z d))
    have htd : a15Inf.tau (a15MkDart x y z d) = a15MkDart x y z (a15TauFin d) := hstep
    rw [htd, Phi_mkDart, Phi_mkDart]
    exact hcell_op .T (a15TauFin d) (by decide) hsc.1.2 rfl

/-- Helper: applying a certified shift word `shiftWord dx dy dz` with `dx, dy, dz ∈ {-1, 0, 1}`
    adds `(dx, dy, dz)` to the `(x, y, z)` coordinates of `iterWordInt`! -/
theorem shiftWord_eval (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (x y z dx dy dz : Int)
    (hdx : -1 ≤ dx ∧ dx ≤ 1) (hdy : -1 ≤ dy ∧ dy ≤ 1) (hdz : -1 ≤ dz ∧ dz ≤ 1) :
    evalWord M (shiftWord dx dy dz) (iterWordInt M wordZ z (iterWordInt M wordY y (iterWordInt M wordX x m0))) =
    iterWordInt M wordZ (z + dz) (iterWordInt M wordY (y + dy) (iterWordInt M wordX (x + dx) m0)) := by
  have hwe := words_endpoint_check
  simp only [Bool.and_eq_true, beq_iff_eq] at hwe
  have hfx := hwe.1.1.1; have hfy := hwe.1.1.2; have hfz := hwe.1.2
  have comm_from_cert : ∀ (w1 w2 : List FoamOp) (c : List RewriteStep),
      verifyCertToEmpty a15RootDart (w1 ++ w2 ++ invWord w1 ++ invWord w2) c = true →
      ∀ s, A15PhaseOK M a15RootFin s → evalWord M w2 (evalWord M w1 s) = evalWord M w1 (evalWord M w2 s) := by
    intro w1 w2 c hc s hs
    have hid := sound_verifyCertToEmpty M hIso hMer hs _ c hc
    rw [evalWord_append, evalWord_append, evalWord_append] at hid
    have h1 := congrArg (evalWord M w2) hid; rw [evalWord_inv_left] at h1
    have h2 := congrArg (evalWord M w1) h1; rw [evalWord_inv_left] at h2
    exact h2
  have hXY : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordY (evalWord M wordX s) = evalWord M wordX (evalWord M wordY s) :=
    comm_from_cert wordX wordY commXYCert commXY_cert_ok
  have hYZ : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordZ (evalWord M wordY s) = evalWord M wordY (evalWord M wordZ s) :=
    comm_from_cert wordY wordZ commYZCert commYZ_cert_ok
  have hZX : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordX (evalWord M wordZ s) = evalWord M wordZ (evalWord M wordX s) :=
    comm_from_cert wordZ wordX commZXCert commZX_cert_ok
  have hXZ : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordZ (evalWord M wordX s) = evalWord M wordX (evalWord M wordZ s) :=
    fun s hs => (hZX s hs).symm
  have hYX : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordX (evalWord M wordY s) = evalWord M wordY (evalWord M wordX s) :=
    fun s hs => (hXY s hs).symm
  have hZY : ∀ s, A15PhaseOK M a15RootFin s → evalWord M wordY (evalWord M wordZ s) = evalWord M wordZ (evalWord M wordY s) :=
    fun s hs => (hYZ s hs).symm
  have hpow : ∀ (w : List FoamOp) (e : Int) (s : M.Dart), -1 ≤ e ∧ e ≤ 1 →
      evalWord M (powWord w e) s = iterWordInt M w e s := by
    intro w e s ⟨he1, he2⟩
    have : e = -1 ∨ e = 0 ∨ e = 1 := by omega
    rcases this with rfl | rfl | rfl <;> rfl
  unfold shiftWord
  rw [evalWord_append, evalWord_append]
  rw [hpow wordX dx _ hdx, hpow wordY dy _ hdy, hpow wordZ dz _ hdz]
  have hxP := iterWordInt_phase M hIso hMer wordX hfx x h0
  have hyP := iterWordInt_phase M hIso hMer wordY hfy y hxP
  -- Commute dx past Z and Y:
  rw [iterWordInt_comm M hIso hMer wordZ wordX hfz hfx hZX z dx hyP]
  rw [iterWordInt_comm M hIso hMer wordY wordX hfy hfx hYX y dx hxP]
  rw [← iterWordInt_add M wordX dx x m0, Int.add_comm dx x]
  have hxP2 := iterWordInt_phase M hIso hMer wordX hfx (x + dx) h0
  have hyP2 := iterWordInt_phase M hIso hMer wordY hfy y hxP2
  -- Commute dy past Z:
  rw [iterWordInt_comm M hIso hMer wordZ wordY hfz hfy hZY z dy hyP2]
  rw [← iterWordInt_add M wordY dy y _, Int.add_comm dy y]
  rw [← iterWordInt_add M wordZ dz z _, Int.add_comm dz z]

/-- **KEY THEOREM (`Phi_sigma`):**
    `Phi M m0` commutes with `sigma` at EVERY dart of `a15Inf`! -/
theorem Phi_sigma (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (u : a15Inf.Dart) :
    Phi M m0 (a15Inf.sigma u) = M.sigma (Phi M m0 u) := by
  -- First prove for every dart `e.d` in `allFaceCerts54` AND its sigma-mate `a15SigmaFin e.d`!
  have hwe := words_endpoint_check
  simp only [Bool.and_eq_true, beq_iff_eq] at hwe
  have hcert_fwd : ∀ (e : FaceCertEntry), e ∈ allFaceCerts54 → ∀ (x y z : Int) (hd : e.d < 552),
      Phi M m0 (a15Inf.sigma (a15MkDart x y z ⟨e.d, hd⟩)) = M.sigma (Phi M m0 (a15MkDart x y z ⟨e.d, hd⟩)) := by
    intro e he x y z hd
    have hok := List.all_eq_true.mp allFaceCerts54_ok e he
    simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hok
    rcases hok with ⟨⟨⟨⟨⟨⟨⟨_, hdx⟩, hdy⟩, hdz⟩, hbx⟩, hby⟩, hbz⟩, hcert⟩
    let base := iterWordInt M wordZ z (iterWordInt M wordY y (iterWordInt M wordX x m0))
    have hbaseP : A15PhaseOK M a15RootFin base :=
      iterWordInt_phase M hIso hMer wordZ hwe.1.2 z
        (iterWordInt_phase M hIso hMer wordY hwe.1.1.2 y
          (iterWordInt_phase M hIso hMer wordX hwe.1.1.1 x h0))
    have hid := sound_verifyCertToEmpty M hIso hMer hbaseP (faceCertLoop e) e.steps hcert
    unfold faceCertLoop at hid
    rw [evalWord_append, evalWord_append] at hid
    have h2 := congrArg (evalWord M (shiftWord e.dx e.dy e.dz ++ localWordOf (a15SigmaTree.getD e.d 0))) hid
    rw [evalWord_inv_left] at h2
    rw [evalWord_append] at h2
    have hsh := shiftWord_eval M hIso hMer h0 x y z e.dx e.dy e.dz hbx hby hbz
    rw [hsh] at h2
    change Phi M m0 (a15SigmaDart (a15MkDart x y z ⟨e.d, hd⟩)) = M.sigma (Phi M m0 (a15MkDart x y z ⟨e.d, hd⟩))
    rw [a15SigmaDart_mkDart, Phi_mkDart, Phi_mkDart, ← hdx, ← hdy, ← hdz]
    exact h2.symm
  -- Step 2: deduce for ANY dart `d` on the SAME half-face as `e.d` (using nextN / sigma_rev_next)!
  have h_same_hf : ∀ (x y z : Int) (d drep : Fin 552),
      a15HfOfDartTree.getD d.val 0 = a15HfOfDartTree.getD drep.val 0 →
      drep.val = a15HfRepTree.getD (a15HfOfDartTree.getD d.val 0) 0 →
      (∀ x' y' z', Phi M m0 (a15Inf.sigma (a15MkDart x' y' z' drep)) = M.sigma (Phi M m0 (a15MkDart x' y' z' drep))) →
      Phi M m0 (a15Inf.sigma (a15MkDart x y z d)) = M.sigma (Phi M m0 (a15MkDart x y z d)) := by
    intro x y z d drep _ hrep hbase
    have hshf := all_range_spec same_hf_is_nextN_bool d.isLt
    simp only [Bool.and_eq_true, List.any_eq_true, List.mem_range, beq_iff_eq] at hshf
    rcases hshf.1.1 with ⟨k, _, hk⟩
    rw [← hrep] at hk
    have hu_eq : a15Inf.nextN k (a15MkDart x y z drep) = a15MkDart x y z d := by
      have hrec : ∀ n (r : Fin 552), a15Inf.nextN n (a15MkDart x y z r) = a15MkDart x y z (a15RunFin (repOp .N n) r) := by
        intro n; induction n with
        | zero => intro _; rfl
        | succ n ihn =>
          intro r
          have hcomm : ∀ k (w : a15Inf.Dart), a15Inf.nextN k (a15Inf.nextD w) = a15Inf.nextD (a15Inf.nextN k w) := by
            intro k; induction k with | zero => intro _; rfl | succ k ihk => intro w; dsimp only [nextN]; rw [ihk]
          dsimp only [repOp, a15RunFin, a15StepFin]
          rw [← ihn (a15NextFin r), ← a15_next_mkDart]; exact (hcomm n _).symm
      rw [hrec k drep]
      apply a15MkDart_ext rfl rfl rfl
      rw [a15RunFin_val]; exact hk
    have hPhi_nextN : ∀ n (w : a15Inf.Dart), Phi M m0 (a15Inf.nextN n w) = M.nextN n (Phi M m0 w) := by
      intro n; induction n with
      | zero => intro _; rfl
      | succ n ihn => intro w; dsimp only [nextN]; rw [(Phi_comm_npt M hIso hMer h0 _).1, ihn]
    have hPhi_prevN : ∀ n (w : a15Inf.Dart), Phi M m0 (prevN a15Inf n w) = prevN M n (Phi M m0 w) := by
      intro n; induction n with
      | zero => intro _; rfl
      | succ n ihn => intro w; dsimp only [prevN]; rw [(Phi_comm_npt M hIso hMer h0 _).2.1, ihn]
    have hsn : a15Inf.sigma (a15Inf.nextN k (a15MkDart x y z drep)) = prevN a15Inf k (a15Inf.sigma (a15MkDart x y z drep)) :=
      a15Inf.sigma_nextN k (a15MkDart x y z drep)
    have hpn : Phi M m0 (a15Inf.nextN k (a15MkDart x y z drep)) = M.nextN k (Phi M m0 (a15MkDart x y z drep)) :=
      hPhi_nextN k (a15MkDart x y z drep)
    rw [← hu_eq, hsn, hPhi_prevN, hbase, hpn, M.sigma_nextN]
  -- Step 3: conclude for arbitrary u = a15MkDart x y z d!
  rw [← a15MkDart_globalIdx u]
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d
  let x := u.1.1; let y := u.1.2.1; let z := u.1.2.2.1
  have hlook := all_range_spec hwe.2 d.isLt
  simp only [Bool.and_eq_true, List.any_eq_true, Bool.or_eq_true, beq_iff_eq] at hlook
  rcases hlook.2 with ⟨e, he, hdir | hrev⟩
  · have hok := List.all_eq_true.mp allFaceCerts54_ok e he
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hok
    have hd_lt : e.d < 552 := hok.1.1.1.1.1.1.1
    have hrep := List.all_eq_true.mp hf_entry_is_rep_bool e he
    simp only [beq_iff_eq] at hrep
    exact h_same_hf x y z d ⟨e.d, hd_lt⟩ hdir.1.1.1 (by rw [hdir.1.1.1]; exact hrep) (hcert_fwd e he · · · hd_lt)
  · -- Reverse half-face: apply h_same_hf to `sigma(u)` and apply `sigma_invol` on both sides!
    have hok := List.all_eq_true.mp allFaceCerts54_ok e he
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hok
    have hd_lt : e.d < 552 := hok.1.1.1.1.1.1.1
    have hrep := List.all_eq_true.mp hf_entry_is_rep_bool e he
    simp only [beq_iff_eq] at hrep
    let u0 := a15MkDart x y z d
    let v0 := a15Inf.sigma u0
    have hv_eq : v0 = a15MkDart (x + a15DxTree.getD d.val 0) (y + a15DyTree.getD d.val 0) (z + a15DzTree.getD d.val 0) (a15SigmaFin d) :=
      a15SigmaDart_mkDart x y z d
    have h_v : Phi M m0 (a15Inf.sigma v0) = M.sigma (Phi M m0 v0) := by
      rw [hv_eq]
      exact h_same_hf _ _ _ (a15SigmaFin d) ⟨e.d, hd_lt⟩ hrev.1.1.1 (by change e.d = a15HfRepTree.getD (a15HfOfDartTree.getD (a15SigmaTree.getD d.val 0) 0) 0; rw [hrev.1.1.1]; exact hrep) (hcert_fwd e he · · · hd_lt)
    have hss : a15Inf.sigma v0 = u0 := a15Inf.sigma_invol u0
    rw [hss] at h_v
    have hfin := congrArg M.sigma h_v
    rw [M.sigma_invol] at hfin
    exact hfin.symm

/-! ### Main Universal-Cover Theorems (`Homomorphism`, `Uniqueness`, `Local Cell Bijection`, `Surjectivity`) -/

/-- A dart-preserving foam homomorphism between two `CellCompleteFoam` complexes. -/
structure FoamHom {C1 C2 : Type} (F1 : CellCompleteFoam C1) (F2 : CellCompleteFoam C2) where
  toFun : F1.Dart → F2.Dart
  map_next : ∀ u, toFun (F1.nextD u) = F2.nextD (toFun u)
  map_prev : ∀ u, toFun (F1.prevD u) = F2.prevD (toFun u)
  map_tau : ∀ u, toFun (F1.tau u) = F2.tau (toFun u)
  map_sigma : ∀ u, toFun (F1.sigma u) = F2.sigma (toFun u)

/-- **MAIN THEOREM 4 (`a15Inf_universal_covering_hom`):**
    For ANY `CellCompleteFoam M` satisfying `IsolatedZ12` and `MeridionalHexWaist`, and ANY
    aligned root dart `m0` (`A15PhaseOK M a15RootFin m0`), `Phi M m0` is a global cell-type-preserving
    `FoamHom a15Inf M` sending `(0, 0, 0, r0) ↦ m0`. -/
def a15Inf_universal_covering_hom (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (m0 : M.Dart) (h0 : A15PhaseOK M a15RootFin m0) : FoamHom a15Inf M where
  toFun := Phi M m0
  map_next u := (Phi_comm_npt M hIso hMer h0 u).1
  map_prev u := (Phi_comm_npt M hIso hMer h0 u).2.1
  map_tau u := (Phi_comm_npt M hIso hMer h0 u).2.2
  map_sigma u := Phi_sigma M hIso hMer h0 u

theorem a15Inf_universal_covering_preserves_type (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (m0 : M.Dart) (h0 : A15PhaseOK M a15RootFin m0) (u : a15Inf.Dart) :
    M.cellTypeOf (Phi M m0 u).1 = a15Inf.cellTypeOf u.1 := by
  rw [← a15MkDart_globalIdx u]
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d
  have hp := Phi_phase M hIso hMer h0 u.1.1 u.1.2.1 u.1.2.2.1 d
  unfold A15PhaseOK at hp
  change M.cellTypeOf (Phi M m0 (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 d)).1 = a15TypeOfCell (a15CellTree.getD d.val 0)
  cases htp : a15TypeOfCell (a15CellTree.getD d.val 0) with
  | Z12 => simp only [htp] at hp; exact hp.1
  | Z14 => simp only [htp] at hp; exact hp.1

theorem foamHom_evalWord {C1 C2 : Type} {F1 : CellCompleteFoam C1} {F2 : CellCompleteFoam C2}
    (f : FoamHom F1 F2) (w : List FoamOp) (u : F1.Dart) :
    f.toFun (evalWord F1 w u) = evalWord F2 w (f.toFun u) := by
  induction w generalizing u with
  | nil => rfl
  | cons op rest ih =>
    dsimp only [evalWord]
    rw [ih]
    cases op with
    | N => dsimp only [evalOp]; rw [f.map_next]
    | P => dsimp only [evalOp]; rw [f.map_prev]
    | T => dsimp only [evalOp]; rw [f.map_tau]
    | S => dsimp only [evalOp]; rw [f.map_sigma]

theorem a15Inf_evalWord_shift_coords :
    evalWord a15Inf wordX (a15MkDart 0 0 0 a15RootFin) = a15MkDart 1 0 0 a15RootFin ∧
    evalWord a15Inf wordY (a15MkDart 0 0 0 a15RootFin) = a15MkDart 0 1 0 a15RootFin ∧
    evalWord a15Inf wordZ (a15MkDart 0 0 0 a15RootFin) = a15MkDart 0 0 1 a15RootFin := by
  -- Helper: track (x,y,z,d) directly via Nat/Int computation on a15MkDart!
  have hrun : ∀ (w : List FoamOp) (x y z : Int) (d : Fin 552),
      let res := w.foldl (fun (st : Int × Int × Int × Fin 552) op =>
        match op with
        | .N => (st.1, st.2.1, st.2.2.1, a15NextFin st.2.2.2)
        | .P => (st.1, st.2.1, st.2.2.1, a15PrevFin st.2.2.2)
        | .T => (st.1, st.2.1, st.2.2.1, a15TauFin st.2.2.2)
        | .S => (st.1 + a15DxTree.getD st.2.2.2.val 0,
                 st.2.1 + a15DyTree.getD st.2.2.2.val 0,
                 st.2.2.1 + a15DzTree.getD st.2.2.2.val 0,
                 a15SigmaFin st.2.2.2)) (x, y, z, d)
      evalWord a15Inf w (a15MkDart x y z d) = a15MkDart res.1 res.2.1 res.2.2.1 res.2.2.2 := by
    intro w; induction w with
    | nil => intro _ _ _ _; rfl
    | cons op rest ih =>
      intro x y z d
      cases op with
      | N =>
        have hnd : a15Inf.nextD (a15MkDart x y z d) = a15MkDart x y z (a15NextFin d) := a15_next_mkDart x y z d
        dsimp only [evalWord, evalOp, List.foldl]; rw [hnd]; exact ih x y z (a15NextFin d)
      | P =>
        have hpd : a15Inf.prevD (a15MkDart x y z d) = a15MkDart x y z (a15PrevFin d) := a15_prev_mkDart x y z d
        dsimp only [evalWord, evalOp, List.foldl]; rw [hpd]; exact ih x y z (a15PrevFin d)
      | T =>
        have htd : a15Inf.tau (a15MkDart x y z d) = a15MkDart x y z (a15TauFin d) := a15_tau_mkDart x y z d
        dsimp only [evalWord, evalOp, List.foldl]; rw [htd]; exact ih x y z (a15TauFin d)
      | S =>
        have hsd : a15Inf.sigma (a15MkDart x y z d) = a15MkDart _ _ _ (a15SigmaFin d) := a15SigmaDart_mkDart x y z d
        dsimp only [evalWord, evalOp, List.foldl]; rw [hsd]; exact ih _ _ _ (a15SigmaFin d)
  refine ⟨?_, ?_, ?_⟩
  · rw [hrun wordX 0 0 0 a15RootFin]; exact a15MkDart_ext (by decide) (by decide) (by decide) (by decide)
  · rw [hrun wordY 0 0 0 a15RootFin]; exact a15MkDart_ext (by decide) (by decide) (by decide) (by decide)
  · rw [hrun wordZ 0 0 0 a15RootFin]; exact a15MkDart_ext (by decide) (by decide) (by decide) (by decide)

theorem a15Inf_translation_equivariant (dx dy dz : Int) (w : List FoamOp) (x y z : Int) (d : Fin 552) :
    let u := evalWord a15Inf w (a15MkDart x y z d)
    evalWord a15Inf w (a15MkDart (x + dx) (y + dy) (z + dz) d) =
    a15MkDart (u.1.1 + dx) (u.1.2.1 + dy) (u.1.2.2.1 + dz) (a15GlobalIdx u.1.2.2.2 u.2) := by
  induction w generalizing x y z d with
  | nil =>
    dsimp only [evalWord]
    exact a15MkDart_ext rfl rfl rfl (a15GlobalIdx_mkDart x y z d).symm
  | cons op rest ih =>
    cases op with
    | N =>
      change evalWord a15Inf rest (a15Inf.nextD (a15MkDart (x + dx) (y + dy) (z + dz) d)) = _
      have h1 : a15Inf.nextD (a15MkDart (x + dx) (y + dy) (z + dz) d) = a15MkDart (x + dx) (y + dy) (z + dz) (a15NextFin d) := a15_next_mkDart _ _ _ d
      have h2 : a15Inf.nextD (a15MkDart x y z d) = a15MkDart x y z (a15NextFin d) := a15_next_mkDart _ _ _ d
      dsimp only [evalWord, evalOp]; rw [h1, h2]; exact ih x y z (a15NextFin d)
    | P =>
      have h1 : a15Inf.prevD (a15MkDart (x + dx) (y + dy) (z + dz) d) = a15MkDart (x + dx) (y + dy) (z + dz) (a15PrevFin d) := a15_prev_mkDart _ _ _ d
      have h2 : a15Inf.prevD (a15MkDart x y z d) = a15MkDart x y z (a15PrevFin d) := a15_prev_mkDart _ _ _ d
      dsimp only [evalWord, evalOp]; rw [h1, h2]; exact ih x y z (a15PrevFin d)
    | T =>
      have h1 : a15Inf.tau (a15MkDart (x + dx) (y + dy) (z + dz) d) = a15MkDart (x + dx) (y + dy) (z + dz) (a15TauFin d) := a15_tau_mkDart _ _ _ d
      have h2 : a15Inf.tau (a15MkDart x y z d) = a15MkDart x y z (a15TauFin d) := a15_tau_mkDart _ _ _ d
      dsimp only [evalWord, evalOp]; rw [h1, h2]; exact ih x y z (a15TauFin d)
    | S =>
      have h1 : a15Inf.sigma (a15MkDart (x + dx) (y + dy) (z + dz) d) =
          a15MkDart (x + a15DxTree.getD d.val 0 + dx) (y + a15DyTree.getD d.val 0 + dy) (z + a15DzTree.getD d.val 0 + dz) (a15SigmaFin d) := by
        change a15SigmaDart _ = _; rw [a15SigmaDart_mkDart]
        exact a15MkDart_ext (by omega) (by omega) (by omega) rfl
      have h2 : a15Inf.sigma (a15MkDart x y z d) =
          a15MkDart (x + a15DxTree.getD d.val 0) (y + a15DyTree.getD d.val 0) (z + a15DzTree.getD d.val 0) (a15SigmaFin d) :=
        a15SigmaDart_mkDart _ _ _ d
      dsimp only [evalWord, evalOp]; rw [h1, h2]; exact ih _ _ _ (a15SigmaFin d)

theorem a15Inf_localWord_reaches_all :
    (List.range 552).all (fun d =>
      let res := (localWordOf d).foldl (fun (st : Int × Int × Int × Nat) op =>
        match op with
        | .N => (st.1, st.2.1, st.2.2.1, a15NextTree.getD st.2.2.2 0)
        | .P => (st.1, st.2.1, st.2.2.1, a15PrevTree.getD st.2.2.2 0)
        | .T => (st.1, st.2.1, st.2.2.1, a15TauTree.getD st.2.2.2 0)
        | .S => (st.1 + a15DxTree.getD st.2.2.2 0,
                 st.2.1 + a15DyTree.getD st.2.2.2 0,
                 st.2.2.1 + a15DzTree.getD st.2.2.2 0,
                 a15SigmaTree.getD st.2.2.2 0)) (0, 0, 0, a15RootDart)
      res.1 == 0 && res.2.1 == 0 && res.2.2.1 == 0 && res.2.2.2 == d) = true := by
  decide

/-- Every dart `(x, y, z, d)` of `a15Inf` equals `localWordOf d` applied to `wordZ^z (wordY^y (wordX^x (0,0,0,r0)))`! -/
theorem a15Inf_canonical_reach (x y z : Int) (d : Fin 552) :
    evalWord a15Inf (localWordOf d.val)
      (iterWordInt a15Inf wordZ z (iterWordInt a15Inf wordY y (iterWordInt a15Inf wordX x (a15MkDart 0 0 0 a15RootFin)))) =
    a15MkDart x y z d := by
  have ⟨hX, hY, hZ⟩ := a15Inf_evalWord_shift_coords
  have hstep : ∀ (w : List FoamOp) (sx sy sz : Int),
      evalWord a15Inf w (a15MkDart 0 0 0 a15RootFin) = a15MkDart sx sy sz a15RootFin →
      ∀ (n a b c : Int), iterWordInt a15Inf w n (a15MkDart a b c a15RootFin) =
        a15MkDart (a + n * sx) (b + n * sy) (c + n * sz) a15RootFin := by
    intro w sx sy sz hw n a b c
    have h1 : ∀ p q r, evalWord a15Inf w (a15MkDart p q r a15RootFin) = a15MkDart (p + sx) (q + sy) (r + sz) a15RootFin := by
      intro p q r
      have heq := a15Inf_translation_equivariant p q r w 0 0 0 a15RootFin
      simp only [Int.zero_add] at heq
      rw [heq, hw]
      exact a15MkDart_ext (Int.add_comm sx p) (Int.add_comm sy q) (Int.add_comm sz r) (a15GlobalIdx_mkDart sx sy sz a15RootFin)
    have h1i : ∀ p q r, evalWord a15Inf (invWord w) (a15MkDart p q r a15RootFin) = a15MkDart (p - sx) (q - sy) (r - sz) a15RootFin := by
      intro p q r
      have h10 := h1 (p - sx) (q - sy) (r - sz)
      have h2 := congrArg (evalWord a15Inf (invWord w)) h10
      have hinv : evalWord a15Inf (invWord w) (evalWord a15Inf w (a15MkDart (p - sx) (q - sy) (r - sz) a15RootFin)) =
          a15MkDart (p - sx) (q - sy) (r - sz) a15RootFin :=
        evalWord_inv a15Inf w (a15MkDart (p - sx) (q - sy) (r - sz) a15RootFin)
      rw [hinv] at h2
      have hsimp : a15MkDart (p - sx + sx) (q - sy + sy) (r - sz + sz) a15RootFin = a15MkDart p q r a15RootFin :=
        a15MkDart_ext (by omega) (by omega) (by omega) rfl
      rw [hsimp] at h2; exact h2.symm
    cases n with
    | ofNat k =>
      induction k with
      | zero => exact a15MkDart_ext (by simp) (by simp) (by simp) rfl
      | succ k ih =>
        dsimp only [iterWordInt, iterWordNat] at *
        rw [ih, h1]
        have hm : ∀ (v : Int), a + (Int.ofNat k * v + v) = a + Int.ofNat (k + 1) * v := by
          intro v; change a + ((k : Int) * v + v) = a + ((k : Int) + 1) * v; rw [Int.add_mul, Int.one_mul]
        exact a15MkDart_ext
          (by rw [Int.add_assoc]; exact hm sx)
          (by rw [Int.add_assoc]; change b + ((k : Int) * sy + sy) = b + ((k : Int) + 1) * sy; rw [Int.add_mul, Int.one_mul])
          (by rw [Int.add_assoc]; change c + ((k : Int) * sz + sz) = c + ((k : Int) + 1) * sz; rw [Int.add_mul, Int.one_mul]) rfl
    | negSucc k =>
      induction k with
      | zero =>
        dsimp only [iterWordInt, iterWordNat]
        rw [h1i]
        exact a15MkDart_ext (by simp [Int.negSucc_eq]; omega) (by simp [Int.negSucc_eq]; omega) (by simp [Int.negSucc_eq]; omega) rfl
      | succ k ih =>
        dsimp only [iterWordInt, iterWordNat] at *
        rw [ih, h1i]
        have hm : ∀ (base v : Int), base + Int.negSucc k * v - v = base + Int.negSucc (k + 1) * v := by
          intro base v
          have hns : Int.negSucc (k + 1) = Int.negSucc k + (-1) := by simp [Int.negSucc_eq]; omega
          rw [hns, Int.add_mul, Int.neg_mul, Int.one_mul]; omega
        exact a15MkDart_ext (hm a sx) (hm b sy) (hm c sz) rfl
  rw [hstep wordX 1 0 0 hX x 0 0 0, hstep wordY 0 1 0 hY y _ _ _, hstep wordZ 0 0 1 hZ z _ _ _]
  have hbase : a15MkDart (0 + x * 1 + y * 0 + z * 0) (0 + x * 0 + y * 1 + z * 0) (0 + x * 0 + y * 0 + z * 1) a15RootFin =
      a15MkDart (0 + x) (0 + y) (0 + z) a15RootFin := a15MkDart_ext (by omega) (by omega) (by omega) rfl
  rw [hbase, a15Inf_translation_equivariant x y z (localWordOf d.val) 0 0 0 a15RootFin]
  -- Evaluate localWordOf d at (0,0,0,r0) = (0,0,0,d)!
  have hloc0 : evalWord a15Inf (localWordOf d.val) (a15MkDart 0 0 0 a15RootFin) = a15MkDart 0 0 0 d := by
    have hfold : ∀ (w : List FoamOp) (a b c : Int) (r : Fin 552),
        let res := w.foldl (fun (st : Int × Int × Int × Nat) op =>
          match op with
          | .N => (st.1, st.2.1, st.2.2.1, a15NextTree.getD st.2.2.2 0)
          | .P => (st.1, st.2.1, st.2.2.1, a15PrevTree.getD st.2.2.2 0)
          | .T => (st.1, st.2.1, st.2.2.1, a15TauTree.getD st.2.2.2 0)
          | .S => (st.1 + a15DxTree.getD st.2.2.2 0,
                   st.2.1 + a15DyTree.getD st.2.2.2 0,
                   st.2.2.1 + a15DzTree.getD st.2.2.2 0,
                   a15SigmaTree.getD st.2.2.2 0)) (a, b, c, r.val)
        (evalWord a15Inf w (a15MkDart a b c r)).1.1 = res.1 ∧
        (evalWord a15Inf w (a15MkDart a b c r)).1.2.1 = res.2.1 ∧
        (evalWord a15Inf w (a15MkDart a b c r)).1.2.2.1 = res.2.2.1 ∧
        (a15GlobalIdx (evalWord a15Inf w (a15MkDart a b c r)).1.2.2.2 (evalWord a15Inf w (a15MkDart a b c r)).2).val = res.2.2.2 := by
      intro w; induction w with
      | nil => intro a b c r; exact ⟨rfl, rfl, rfl, a15GlobalIdx_mkDart a b c r⟩
      | cons op rest ih =>
        intro a b c r
        cases op with
        | N =>
          have h1 : a15Inf.nextD (a15MkDart a b c r) = a15MkDart a b c (a15NextFin r) := a15_next_mkDart _ _ _ r
          dsimp only [evalWord, evalOp, List.foldl]; rw [h1]; exact ih a b c (a15NextFin r)
        | P =>
          have h1 : a15Inf.prevD (a15MkDart a b c r) = a15MkDart a b c (a15PrevFin r) := a15_prev_mkDart _ _ _ r
          dsimp only [evalWord, evalOp, List.foldl]; rw [h1]; exact ih a b c (a15PrevFin r)
        | T =>
          have h1 : a15Inf.tau (a15MkDart a b c r) = a15MkDart a b c (a15TauFin r) := a15_tau_mkDart _ _ _ r
          dsimp only [evalWord, evalOp, List.foldl]; rw [h1]; exact ih a b c (a15TauFin r)
        | S =>
          have h1 : a15Inf.sigma (a15MkDart a b c r) = a15MkDart _ _ _ (a15SigmaFin r) := a15SigmaDart_mkDart _ _ _ r
          dsimp only [evalWord, evalOp, List.foldl]; rw [h1]; exact ih _ _ _ (a15SigmaFin r)
    have hr := hfold (localWordOf d.val) 0 0 0 a15RootFin
    have hc := all_range_spec a15Inf_localWord_reaches_all d.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hc
    rw [← a15MkDart_globalIdx (evalWord a15Inf (localWordOf d.val) (a15MkDart 0 0 0 a15RootFin))]
    exact a15MkDart_ext (hr.1.trans hc.1.1.1) (hr.2.1.trans hc.1.1.2) (hr.2.2.1.trans hc.1.2) (hr.2.2.2.trans hc.2)
  rw [hloc0]
  exact a15MkDart_ext (Int.zero_add x) (Int.zero_add y) (Int.zero_add z) (a15GlobalIdx_mkDart 0 0 0 d)

/-- **MAIN THEOREM 5 (`a15Inf_universal_covering_unique`):**
    Any dart homomorphism `Ψ : FoamHom a15Inf M` sending `(0,0,0,r0)` to `m0` equals `Phi M m0`
    identically across ALL of `a15Inf`! -/
theorem a15Inf_universal_covering_unique (Ψ : FoamHom a15Inf M) (m0 : M.Dart)
    (hroot : Ψ.toFun (a15MkDart 0 0 0 a15RootFin) = m0) (u : a15Inf.Dart) :
    Ψ.toFun u = Phi M m0 u := by
  rw [← a15MkDart_globalIdx u]
  generalize a15GlobalIdx u.1.2.2.2 u.2 = d
  let x := u.1.1; let y := u.1.2.1; let z := u.1.2.2.1
  have hiter : ∀ (w : List FoamOp) (n : Int) (v : a15Inf.Dart),
      Ψ.toFun (iterWordInt a15Inf w n v) = iterWordInt M w n (Ψ.toFun v) := by
    intro w n v
    have hnat : ∀ (u' : List FoamOp) k v', Ψ.toFun (iterWordNat a15Inf u' k v') = iterWordNat M u' k (Ψ.toFun v') := by
      intro u' k; induction k with
      | zero => intro _; rfl
      | succ k ih => intro v'; dsimp only [iterWordNat]; rw [foamHom_evalWord, ih]
    cases n with
    | ofNat k => exact hnat w k v
    | negSucc k => exact hnat (invWord w) (k + 1) v
  let r0 : a15Inf.Dart := a15MkDart 0 0 0 a15RootFin
  have hcan : a15MkDart x y z d = evalWord a15Inf (localWordOf d.val)
      (iterWordInt a15Inf wordZ z (iterWordInt a15Inf wordY y (iterWordInt a15Inf wordX x r0))) :=
    (a15Inf_canonical_reach x y z d).symm
  rw [Phi_mkDart]
  have hstep1 : Ψ.toFun (a15MkDart x y z d) =
      Ψ.toFun (evalWord a15Inf (localWordOf d.val)
        (iterWordInt a15Inf wordZ z (iterWordInt a15Inf wordY y (iterWordInt a15Inf wordX x r0)))) :=
    congrArg Ψ.toFun hcan
  rw [hstep1, foamHom_evalWord, hiter, hiter, hiter, hroot]

/-- **MAIN THEOREM 6 (`a15Inf_universal_covering_local_cell_bij`):**
    For EVERY cell `c : A15Cell`, `Phi M m0` restricts to a **bijection** from the darts of `c`
    onto the darts of cell `(Phi M m0 ⟨c, 0⟩).1` in `M`! -/
theorem a15Inf_universal_covering_local_cell_bij (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (c : A15Cell) :
    let d0 : Fin (protoDarts (a15CellTypeOf c)) := ⟨0, by unfold a15CellTypeOf a15TypeOfCell; split <;> decide⟩
    let cM : C := (Phi M m0 ⟨c, d0⟩).1
    (∀ i, (Phi M m0 ⟨c, i⟩).1 = cM) ∧
    (∀ i j, Phi M m0 ⟨c, i⟩ = Phi M m0 ⟨c, j⟩ → i = j) ∧
    (∀ j : Fin (protoDarts (M.cellTypeOf cM)), ∃ i : Fin (protoDarts (a15CellTypeOf c)),
      Phi M m0 ⟨c, i⟩ = ⟨cM, j⟩) := by
  intro d0 cM
  let hPhi_hom := a15Inf_universal_covering_hom M hIso hMer m0 h0
  -- Using A15PhaseOK on `a15GlobalIdx c.2.2.2 d0`, all darts of cell `c` map via the same Aut+ element!
  have hphase0 := Phi_phase M hIso hMer h0 c.1 c.2.1 c.2.2.1 (a15GlobalIdx c.2.2.2 d0)
  have hmk0 : a15MkDart c.1 c.2.1 c.2.2.1 (a15GlobalIdx c.2.2.2 d0) = ⟨c, d0⟩ := a15MkDart_globalIdx ⟨c, d0⟩
  rw [hmk0] at hphase0
  -- Any dart `⟨c, i⟩` is reached from `⟨c, d0⟩` by `inCellWord (a15TypeOfCell c.2.2.2) i`!
  have hreach_i : ∀ i : Fin (protoDarts (a15CellTypeOf c)),
      let tpNat := match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1
      evalWord a15Inf (inCellWord tpNat i.val) ⟨c, d0⟩ = ⟨c, i⟩ ∧
      isCellWord (inCellWord tpNat i.val) = true := by
    intro i
    have hwe := words_endpoint_check
    simp only [Bool.and_eq_true, beq_iff_eq] at hwe
    let gd := a15GlobalIdx c.2.2.2 i
    let gd0 := a15GlobalIdx c.2.2.2 d0
    have hrt_i := all_range_spec (all_range_spec a15_cell_off_roundtrip c.2.2.2.isLt) i.isLt
    have hrt_0 := all_range_spec (all_range_spec a15_cell_off_roundtrip c.2.2.2.isLt) d0.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hrt_i hrt_0
    have hl := all_range_spec hwe.2 gd.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hl
    have hcw : isCellWord (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) = true := by
      have h1 := hl.1.1.2
      change isCellWord (inCellWord (a15TypeTree.getD (a15CellOff c.2.2.2.val + i.val) 0)
        (a15LocalTree.getD (a15CellOff c.2.2.2.val + i.val) 0)) = true at h1
      have h12 : a15TypeTree.getD (a15CellOff c.2.2.2.val + i.val) 0 =
          (match a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + i.val) 0) with | .Z12 => 0 | .Z14 => 1) := hl.1.2
      rw [h12, hrt_i.1, hrt_i.2] at h1
      exact h1
    refine ⟨?_, hcw⟩
    have hcw_run : ∀ w, isCellWord w = true → ∀ (u : a15Inf.Dart),
        (evalWord a15Inf w u).1 = u.1 ∧
        (a15GlobalIdx (evalWord a15Inf w u).1.2.2.2 (evalWord a15Inf w u).2).val =
          a15RunNat w (a15GlobalIdx u.1.2.2.2 u.2).val := by
      intro w; induction w with
      | nil => intro _ _; exact ⟨rfl, rfl⟩
      | cons op rest ih =>
        intro hc u
        cases op with
        | S => simp [isCellWord] at hc
        | N =>
          have h1 := ih hc (a15Inf.nextD u)
          have h2 : (a15GlobalIdx (a15Inf.nextD u).1.2.2.2 (a15Inf.nextD u).2).val =
              a15NextTree.getD (a15GlobalIdx u.1.2.2.2 u.2).val 0 := by
            have hstep : a15Inf.nextD (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)) =
                a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15NextFin (a15GlobalIdx u.1.2.2.2 u.2)) :=
              a15_next_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)
            rw [a15MkDart_globalIdx u] at hstep
            have h3 := congrArg (fun z : a15Inf.Dart => (a15GlobalIdx z.1.2.2.2 z.2).val) hstep
            exact h3.trans (a15GlobalIdx_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15NextFin (a15GlobalIdx u.1.2.2.2 u.2)))
          exact ⟨h1.1, by dsimp only [evalWord, evalOp, a15RunNat, a15StepNat]; rw [h1.2, h2]⟩
        | P =>
          have h1 := ih hc (a15Inf.prevD u)
          have h2 : (a15GlobalIdx (a15Inf.prevD u).1.2.2.2 (a15Inf.prevD u).2).val =
              a15PrevTree.getD (a15GlobalIdx u.1.2.2.2 u.2).val 0 := by
            have hstep : a15Inf.prevD (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)) =
                a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15PrevFin (a15GlobalIdx u.1.2.2.2 u.2)) :=
              a15_prev_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)
            rw [a15MkDart_globalIdx u] at hstep
            have h3 := congrArg (fun z : a15Inf.Dart => (a15GlobalIdx z.1.2.2.2 z.2).val) hstep
            exact h3.trans (a15GlobalIdx_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15PrevFin (a15GlobalIdx u.1.2.2.2 u.2)))
          exact ⟨h1.1, by dsimp only [evalWord, evalOp, a15RunNat, a15StepNat]; rw [h1.2, h2]⟩
        | T =>
          have h1 := ih hc (a15Inf.tau u)
          have h2 : (a15GlobalIdx (a15Inf.tau u).1.2.2.2 (a15Inf.tau u).2).val =
              a15TauTree.getD (a15GlobalIdx u.1.2.2.2 u.2).val 0 := by
            have hstep : a15Inf.tau (a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)) =
                a15MkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15TauFin (a15GlobalIdx u.1.2.2.2 u.2)) :=
              a15_tau_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15GlobalIdx u.1.2.2.2 u.2)
            rw [a15MkDart_globalIdx u] at hstep
            have h3 := congrArg (fun z : a15Inf.Dart => (a15GlobalIdx z.1.2.2.2 z.2).val) hstep
            exact h3.trans (a15GlobalIdx_mkDart u.1.1 u.1.2.1 u.1.2.2.1 (a15TauFin (a15GlobalIdx u.1.2.2.2 u.2)))
          exact ⟨h1.1, by dsimp only [evalWord, evalOp, a15RunNat, a15StepNat]; rw [h1.2, h2]⟩
    have hcr := hcw_run _ hcw ⟨c, d0⟩
    have hrun_in : a15RunNat (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) gd0.val = gd.val := by
      have hb : (List.range 552).all (fun d =>
          let cc := a15CellTree.getD d 0
          let ld := a15LocalTree.getD d 0
          let tp := a15TypeTree.getD d 0
          a15RunNat (inCellWord tp ld) (a15CellOff cc) == d) = true := by decide
      have h1 := all_range_spec hb gd.isLt
      simp only [beq_iff_eq] at h1
      change a15RunNat (inCellWord (a15TypeTree.getD (a15CellOff c.2.2.2.val + i.val) 0)
        (a15LocalTree.getD (a15CellOff c.2.2.2.val + i.val) 0))
        (a15CellOff (a15CellTree.getD (a15CellOff c.2.2.2.val + i.val) 0)) = gd.val at h1
      have h12 : a15TypeTree.getD (a15CellOff c.2.2.2.val + i.val) 0 =
          (match a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + i.val) 0) with | .Z12 => 0 | .Z14 => 1) := hl.1.2
      rw [h12, hrt_i.1, hrt_i.2] at h1
      have h0eq : gd0.val = a15CellOff c.2.2.2.val := by change a15CellOff c.2.2.2.val + 0 = _; omega
      rw [h0eq]; exact h1
    apply cellDart_ext hcr.1
    have hsub := hcr.2.trans hrun_in
    have hcc : (evalWord a15Inf (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) ⟨c, d0⟩).1.2.2.2 = c.2.2.2 :=
      congrArg (fun x : A15Cell => x.2.2.2) hcr.1
    change a15CellOff (evalWord a15Inf (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) ⟨c, d0⟩).1.2.2.2.val +
        (evalWord a15Inf (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) ⟨c, d0⟩).2.val =
        a15CellOff c.2.2.2.val + i.val at hsub
    rw [hcc] at hsub
    omega
  -- Helper: evaluate Phi on `⟨c, i⟩` via `evalWord M (inCellWord ...) (Phi M m0 ⟨c, d0⟩)`!
  have hPhi_reach : ∀ i : Fin (protoDarts (a15CellTypeOf c)),
      Phi M m0 ⟨c, i⟩ = evalWord M (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) (Phi M m0 ⟨c, d0⟩) := by
    intro i
    have ⟨hr, _⟩ := hreach_i i
    let wi := inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val
    have h1 : Phi M m0 ⟨c, i⟩ = Phi M m0 (evalWord a15Inf wi ⟨c, d0⟩) := congrArg (Phi M m0) hr.symm
    have h2 : Phi M m0 (evalWord a15Inf wi ⟨c, d0⟩) = evalWord M wi (Phi M m0 ⟨c, d0⟩) :=
      foamHom_evalWord hPhi_hom wi ⟨c, d0⟩
    exact h1.trans h2
  -- Helper: `a15RunFin (inCellWord _ x) gd0` has local dart `x.val`!
  have hrun_loc : ∀ (x : Fin (protoDarts (a15CellTypeOf c))),
      a15LocalTree.getD (a15RunFin (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) x.val) (a15GlobalIdx c.2.2.2 d0)).val 0 = x.val := by
    intro x
    rw [a15RunFin_val]
    have hb : (List.range 552).all (fun d =>
        let cc := a15CellTree.getD d 0
        let ld := a15LocalTree.getD d 0
        let tp := a15TypeTree.getD d 0
        a15LocalTree.getD (a15RunNat (inCellWord tp ld) (a15CellOff cc)) 0 == ld) = true := by decide
    have hrt_x := all_range_spec (all_range_spec a15_cell_off_roundtrip c.2.2.2.isLt) x.isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hrt_x
    have hwe := words_endpoint_check; simp only [Bool.and_eq_true, beq_iff_eq] at hwe
    have hl_x := all_range_spec hwe.2 (a15GlobalIdx c.2.2.2 x).isLt
    simp only [Bool.and_eq_true, beq_iff_eq] at hl_x
    have h1 := all_range_spec hb (a15GlobalIdx c.2.2.2 x).isLt
    simp only [beq_iff_eq] at h1
    change a15LocalTree.getD (a15RunNat (inCellWord (a15TypeTree.getD (a15CellOff c.2.2.2.val + x.val) 0)
      (a15LocalTree.getD (a15CellOff c.2.2.2.val + x.val) 0))
      (a15CellOff (a15CellTree.getD (a15CellOff c.2.2.2.val + x.val) 0))) 0 =
      a15LocalTree.getD (a15CellOff c.2.2.2.val + x.val) 0 at h1
    have h12 : a15TypeTree.getD (a15CellOff c.2.2.2.val + x.val) 0 =
        (match a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + x.val) 0) with | .Z12 => 0 | .Z14 => 1) := hl_x.1.2
    rw [h12, hrt_x.1, hrt_x.2] at h1
    have h0eq : (a15GlobalIdx c.2.2.2 d0).val = a15CellOff c.2.2.2.val := by change a15CellOff c.2.2.2.val + 0 = _; omega
    rw [h0eq]; exact h1
  -- Now extract exact Aut+ action on cell `c`!
  have hrt0 := all_range_spec (all_range_spec a15_cell_off_roundtrip c.2.2.2.isLt) d0.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at hrt0
  have hsame : ∀ i, (Phi M m0 ⟨c, i⟩).1 = cM := by
    intro i
    have ⟨_, hcw⟩ := hreach_i i
    rw [hPhi_reach i]
    exact (cellWord_same_cell M _ hcw (a15GlobalIdx c.2.2.2 d0) (Phi M m0 ⟨c, d0⟩) hphase0).1
  refine ⟨hsame, ?_, ?_⟩
  · -- Injectivity via z12AutFn_inj / z14AutFn_inj!
    intro i j hij
    have ⟨_, hcwi⟩ := hreach_i i
    have ⟨_, hcwj⟩ := hreach_i j
    have hci := cellWord_same_cell M _ hcwi (a15GlobalIdx c.2.2.2 d0) (Phi M m0 ⟨c, d0⟩) hphase0
    have hcj := cellWord_same_cell M _ hcwj (a15GlobalIdx c.2.2.2 d0) (Phi M m0 ⟨c, d0⟩) hphase0
    have hval_eq : (Phi M m0 ⟨c, i⟩).2.val = (Phi M m0 ⟨c, j⟩).2.val := congrArg (fun x : M.Dart => x.2.val) hij
    rw [hPhi_reach i, hPhi_reach j] at hval_eq
    have hp0 := hphase0
    unfold A15PhaseOK at hp0
    dsimp only [a15GlobalIdx] at hp0
    rw [hrt0.1, hrt0.2] at hp0
    cases htp : a15TypeOfCell c.2.2.2.val with
    | Z12 =>
      simp only [htp] at hp0
      rcases hp0 with ⟨htpM, q, _, _, hm⟩
      have hm_v : (Phi M m0 ⟨c, d0⟩).2.val = z12AutFn q.val (a15LocalTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) := by
        change (Phi M m0 ⟨c, d0⟩).2.val = z12AutFn q.val (a15LocalTree.getD (a15CellOff c.2.2.2.val + d0.val) 0)
        rw [hrt0.2]; exact congrArg (fun x : M.Dart => x.2.val) hm
      have htp_g : a15TypeOfCell (a15CellTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) = .Z12 := by
        change a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + d0.val) 0) = .Z12; rw [hrt0.1]; exact htp
      rw [hci.2.1 htp_g htpM q hm_v, hcj.2.1 htp_g htpM q hm_v, hrun_loc i, hrun_loc j] at hval_eq
      have hi60 : i.val < 60 := a15Inf.dart_val_lt ⟨c, i⟩ htp
      have hj60 : j.val < 60 := a15Inf.dart_val_lt ⟨c, j⟩ htp
      exact Fin.ext (z12AutFn_inj q hi60 hj60 hval_eq)
    | Z14 =>
      simp only [htp] at hp0
      rcases hp0 with ⟨htpM, a, _, _, hm⟩
      have hm_v : (Phi M m0 ⟨c, d0⟩).2.val = z14AutFn a.val (a15LocalTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) := by
        change (Phi M m0 ⟨c, d0⟩).2.val = z14AutFn a.val (a15LocalTree.getD (a15CellOff c.2.2.2.val + d0.val) 0)
        rw [hrt0.2]; exact congrArg (fun x : M.Dart => x.2.val) hm
      have htp_g : a15TypeOfCell (a15CellTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) = .Z14 := by
        change a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + d0.val) 0) = .Z14; rw [hrt0.1]; exact htp
      rw [hci.2.2 htp_g htpM a hm_v, hcj.2.2 htp_g htpM a hm_v, hrun_loc i, hrun_loc j] at hval_eq
      have hi72 : i.val < 72 := a15Inf.dart_val_lt ⟨c, i⟩ htp
      have hj72 : j.val < 72 := a15Inf.dart_val_lt ⟨c, j⟩ htp
      exact Fin.ext (z14AutFn_inj a hi72 hj72 hval_eq)
  · -- Surjectivity onto cell `cM` via `z12AutFn_surj` / `z14AutFn_surj`!
    intro j
    have hp0 := hphase0
    unfold A15PhaseOK at hp0
    dsimp only [a15GlobalIdx] at hp0
    rw [hrt0.1, hrt0.2] at hp0
    cases htp : a15TypeOfCell c.2.2.2.val with
    | Z12 =>
      simp only [htp] at hp0
      rcases hp0 with ⟨htpM, q, _, _, hm⟩
      have hj60 : j.val < 60 := M.dart_val_lt ⟨cM, j⟩ htpM
      rcases z12AutFn_surj q hj60 with ⟨x, hx60, hxq⟩
      let i : Fin (protoDarts (a15CellTypeOf c)) := ⟨x, by simpa [a15CellTypeOf, htp, protoDarts] using hx60⟩
      refine ⟨i, cellDart_ext (hsame i) ?_⟩
      have ⟨_, hcwi⟩ := hreach_i i
      have hci := cellWord_same_cell M _ hcwi (a15GlobalIdx c.2.2.2 d0) (Phi M m0 ⟨c, d0⟩) hphase0
      have hm_v : (Phi M m0 ⟨c, d0⟩).2.val = z12AutFn q.val (a15LocalTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) := by
        change (Phi M m0 ⟨c, d0⟩).2.val = z12AutFn q.val (a15LocalTree.getD (a15CellOff c.2.2.2.val + d0.val) 0)
        rw [hrt0.2]; exact congrArg (fun z : M.Dart => z.2.val) hm
      have htp_g : a15TypeOfCell (a15CellTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) = .Z12 := by
        change a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + d0.val) 0) = .Z12; rw [hrt0.1]; exact htp
      have hv : (Phi M m0 ⟨c, i⟩).2.val = (evalWord M (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) (Phi M m0 ⟨c, d0⟩)).2.val :=
        congrArg (fun z : M.Dart => z.2.val) (hPhi_reach i)
      exact hv.trans ((hci.2.1 htp_g htpM q hm_v).trans (by rw [hrun_loc i]; exact hxq))
    | Z14 =>
      simp only [htp] at hp0
      rcases hp0 with ⟨htpM, a, _, _, hm⟩
      have hj72 : j.val < 72 := M.dart_val_lt ⟨cM, j⟩ htpM
      rcases z14AutFn_surj a hj72 with ⟨x, hx72, hxa⟩
      let i : Fin (protoDarts (a15CellTypeOf c)) := ⟨x, by simpa [a15CellTypeOf, htp, protoDarts] using hx72⟩
      refine ⟨i, cellDart_ext (hsame i) ?_⟩
      have ⟨_, hcwi⟩ := hreach_i i
      have hci := cellWord_same_cell M _ hcwi (a15GlobalIdx c.2.2.2 d0) (Phi M m0 ⟨c, d0⟩) hphase0
      have hm_v : (Phi M m0 ⟨c, d0⟩).2.val = z14AutFn a.val (a15LocalTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) := by
        change (Phi M m0 ⟨c, d0⟩).2.val = z14AutFn a.val (a15LocalTree.getD (a15CellOff c.2.2.2.val + d0.val) 0)
        rw [hrt0.2]; exact congrArg (fun z : M.Dart => z.2.val) hm
      have htp_g : a15TypeOfCell (a15CellTree.getD (a15GlobalIdx c.2.2.2 d0).val 0) = .Z14 := by
        change a15TypeOfCell (a15CellTree.getD (a15CellOff c.2.2.2.val + d0.val) 0) = .Z14; rw [hrt0.1]; exact htp
      have hv : (Phi M m0 ⟨c, i⟩).2.val = (evalWord M (inCellWord (match a15CellTypeOf c with | .Z12 => 0 | .Z14 => 1) i.val) (Phi M m0 ⟨c, d0⟩)).2.val :=
        congrArg (fun z : M.Dart => z.2.val) (hPhi_reach i)
      exact hv.trans ((hci.2.2 htp_g htpM a hm_v).trans (by rw [hrun_loc i]; exact hxa))

/-- **MAIN THEOREM 7 (`a15Inf_universal_covering_surj`):**
    `Phi M m0` is **surjective** onto the entire connected component of `m0` in `M`! -/
theorem a15Inf_universal_covering_surj (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    {m0 : M.Dart} (h0 : A15PhaseOK M a15RootFin m0) (w : List FoamOp) :
    ∃ u : a15Inf.Dart, Phi M m0 u = evalWord M w m0 := by
  let f := a15Inf_universal_covering_hom M hIso hMer m0 h0
  let r0 : a15Inf.Dart := a15MkDart 0 0 0 a15RootFin
  refine ⟨evalWord a15Inf w r0, ?_⟩
  have h1 : f.toFun (evalWord a15Inf w r0) = evalWord M w (f.toFun r0) := foamHom_evalWord f w r0
  have h2 : f.toFun r0 = m0 := Phi_root M hIso hMer h0
  exact h1.trans (congrArg (evalWord M w) h2)

/-- Connectedness of a `CellCompleteFoam M`: every two darts are connected by a finite word in `{N, P, T, S}`. -/
def DartConnected : Prop :=
  ∀ m1 m2 : M.Dart, ∃ w : List FoamOp, evalWord M w m1 = m2

/-- **COROLLARY (`every_nonempty_connected_model_covered_by_a15Inf`):**
    EVERY non-empty, dart-connected `CellCompleteFoam M` satisfying `IsolatedZ12` and
    `MeridionalHexWaist` receives a surjective covering homomorphism `f : FoamHom a15Inf M`
    that preserves cell types and restricts to a bijection on every cell's dart star! -/
theorem every_nonempty_connected_model_covered_by_a15Inf
    (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (hConn : DartConnected M) (c0 : C) :
    ∃ f : FoamHom a15Inf M,
      (∀ u, M.cellTypeOf (f.toFun u).1 = a15Inf.cellTypeOf u.1) ∧
      (∀ m : M.Dart, ∃ u : a15Inf.Dart, f.toFun u = m) ∧
      (∀ c : A15Cell,
        let d0 : Fin (protoDarts (a15CellTypeOf c)) := ⟨0, by unfold a15CellTypeOf a15TypeOfCell; split <;> decide⟩
        let cM : C := (f.toFun ⟨c, d0⟩).1
        (∀ i, (f.toFun ⟨c, i⟩).1 = cM) ∧
        (∀ i j, f.toFun ⟨c, i⟩ = f.toFun ⟨c, j⟩ → i = j) ∧
        (∀ j : Fin (protoDarts (M.cellTypeOf cM)), ∃ i : Fin (protoDarts (a15CellTypeOf c)),
          f.toFun ⟨c, i⟩ = ⟨cM, j⟩)) := by
  -- Step 1: obtain at least one Z14 cell (if c0 is Z12, step across sigma via IsolatedZ12!).
  have hex_z14 : ∃ c14 : C, M.cellTypeOf c14 = .Z14 := by
    cases htp : M.cellTypeOf c0 with
    | Z14 => exact ⟨c0, htp⟩
    | Z12 =>
      let u : M.Dart := M.mkZ12 c0 htp ⟨0, by decide⟩
      exact ⟨(M.sigma u).1, hIso u htp⟩
  rcases hex_z14 with ⟨c14, htp14⟩
  -- Step 2: on c14's Face 0 (darts 0..5), unique_hex_waist_belt_A15 guarantees slot k ∈ {0,1,2} is Z12!
  have h3 := M.z14_hex_waist_3cases hIso hMer c14 htp14 ⟨0, by decide⟩ (by decide)
  have hex_m0 : ∃ m0 : M.Dart, A15PhaseOK M a15RootFin m0 := by
    have from_slot : ∀ (k : Fin 3),
        M.cellTypeOf (M.sigma (M.tau (M.nextN k.val (M.mkZ14 c14 htp14 ⟨0, by decide⟩)))).1 = .Z12 →
        ∃ m0 : M.Dart, A15PhaseOK M a15RootFin m0 := by
      intro k hk
      let x := M.tau (M.nextN k.val (M.mkZ14 c14 htp14 ⟨0, by decide⟩))
      have hnextN_cell : ∀ n (d : M.Dart), (M.nextN n d).1 = d.1 := by
        intro n; induction n with | zero => intro _; rfl | succ n ihn => intro d; exact ihn d
      have hx_cell : x.1 = c14 := hnextN_cell k.val _
      have hx_tp : M.cellTypeOf x.1 = .Z14 := by rw [hx_cell]; exact htp14
      have hx_tw : protoTwinDeg .Z14 x.2.val = 6 := by
        have h : M.toSimpleFoamMap.twinDeg x = 6 := by
          rw [M.twinDeg_def]
          change M.toSimpleFoamMap.dartDeg (M.tau (M.tau (M.nextN k.val (M.mkZ14 c14 htp14 ⟨0, by decide⟩)))) = 6
          rw [M.tau_invol']
          have hd0 : M.toSimpleFoamMap.dartDeg (M.mkZ14 c14 htp14 ⟨0, by decide⟩) = 6 := by
            simp [SimpleFoamMap.dartDeg, toSimpleFoamMap, mkZ14, htp14]; decide
          rcases k with ⟨kv, klt⟩
          match kv with
          | 0 => exact hd0
          | 1 => exact M.toSimpleFoamMap.next_deg_eq_6 hd0
          | 2 => exact M.toSimpleFoamMap.next_deg_eq_6 (M.toSimpleFoamMap.next_deg_eq_6 hd0)
        exact M.dart_twinDeg_eq x hx_tp h
      rcases z14_from_hex_rim_z12 M hx_tp hx_tw hk with ⟨a, hA, _⟩
      rw [hx_cell] at hA
      refine ⟨M.mkZ14 c14 htp14 (z14AutFin a ⟨0, by decide⟩), ?_⟩
      unfold A15PhaseOK
      have hrc : a15CellTree.getD a15RootFin.val 0 = 2 := by decide
      have hrl : a15LocalTree.getD a15RootFin.val 0 = 0 := by decide
      simp only [hrc, hrl, a15TypeOfCell]
      exact ⟨htp14, a, by decide, hA, rfl⟩
    rcases h3 with p0 | p1 | p2
    · exact from_slot ⟨0, by decide⟩ p0.1
    · exact from_slot ⟨1, by decide⟩ p1.2.1
    · exact from_slot ⟨2, by decide⟩ p2.2.2.1
  rcases hex_m0 with ⟨m0, hm0⟩
  refine ⟨a15Inf_universal_covering_hom M hIso hMer m0 hm0,
          a15Inf_universal_covering_preserves_type M hIso hMer m0 hm0, ?_,
          a15Inf_universal_covering_local_cell_bij M hIso hMer hm0⟩
  intro m
  rcases hConn m0 m with ⟨w, hw⟩
  rcases a15Inf_universal_covering_surj M hIso hMer hm0 w with ⟨u, hu⟩
  exact ⟨u, hu.trans hw⟩

end UniversalCoverSection

end KelvinFoam.A15UC
