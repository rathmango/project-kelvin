module

public import KelvinA15.A15UniversalCoverTheorem

@[expose] public section

/-!
# Proved Solution Bridge (`KelvinA15.A15Bridge`)

Discharges all 7 compared theorems declared in `Challenge.lean` directly from
`KelvinA15.A15UniversalCoverTheorem` and `KelvinA15.A15NoZ12Z12Rigidity` (`0 sorry`,
`0 native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only),
including an explicit dart-connected 8-cell pure-`Z14` `CellCompleteFoam (Fin 8)` witness
(`pureZ14Foam8`) for Theorem 7 (`meridional_waist_sharpness_counterexample`).
-/

namespace KelvinA15.A15UC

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

def z14FaceStarts : List Nat := [0, 6, 11, 16, 21, 26, 31, 36, 41, 46, 51, 56, 61, 66]
def sharedZ14Faces {C : Type} [DecidableEq C] (M : CellCompleteFoam C) (c1 c2 : C) : Nat :=
  z14FaceStarts.countP fun f =>
    if hf : f < protoDarts (M.cellTypeOf c1) then (M.cellTypeOf c1 == .Z14) && ((M.sigma ⟨c1, ⟨f, hf⟩⟩).1 == c2)
    else false

section BridgeHelpers

private def listMatchesTree {α : Type} [BEq α] (defVal : α) :
    List α → BTree α → Nat → Bool
  | [], _, _ => true
  | x :: xs, t, i => (t.getD i defVal == x) && listMatchesTree defVal xs t (i + 1)

private theorem listMatchesTree_getD {α : Type} [BEq α] [LawfulBEq α] (defVal : α) :
    ∀ (l : List α) (t : BTree α) (base k : Nat),
      listMatchesTree defVal l t base = true → k < l.length →
      t.getD (base + k) defVal = l.getD k defVal
  | [], _, _, _, _, hk => by cases hk
  | x :: xs, t, base, 0, h, _ => by
    simp only [listMatchesTree, Bool.and_eq_true, beq_iff_eq] at h
    simpa [List.getD] using h.1
  | x :: xs, t, base, k + 1, h, hk => by
    simp only [listMatchesTree, Bool.and_eq_true] at h
    have hk' : k < xs.length := by simp at hk; omega
    have ih := listMatchesTree_getD defVal xs t (base + 1) k h.2 hk'
    have hadd : base + (k + 1) = (base + 1) + k := by omega
    rw [hadd]
    simpa [List.getD] using ih

private theorem array_getD_eq_toList_getD {α : Type} (a : Array α) (i : Nat) (d : α) :
    a.getD i d = a.toList.getD i d := by
  rcases a with ⟨l⟩
  by_cases h : i < l.length
  · simp [Array.getD, List.getD, h]
  · simp [Array.getD, List.getD, h]

set_option maxRecDepth 8192 in
private theorem a15_cell_local_match :
    (List.range 552).all (fun d =>
      a15CellTree.getD d 0 == a15CellOf d &&
      a15LocalTree.getD d 0 == a15LocalOf d) = true := by decide

set_option maxRecDepth 8192 in
private theorem a15_sigma_arr_len : a15SigmaArr.toList.length = 552 := by decide
set_option maxRecDepth 8192 in
private theorem a15_dx_arr_len : a15DxArr.toList.length = 552 := by decide
set_option maxRecDepth 8192 in
private theorem a15_dy_arr_len : a15DyArr.toList.length = 552 := by decide
set_option maxRecDepth 8192 in
private theorem a15_dz_arr_len : a15DzArr.toList.length = 552 := by decide

set_option maxRecDepth 8192 in
private theorem a15_sigma_matches_tree : listMatchesTree 0 a15SigmaArr.toList a15SigmaTree 0 = true := by decide
set_option maxRecDepth 8192 in
private theorem a15_dx_matches_tree : listMatchesTree (0 : Int) a15DxArr.toList a15DxTree 0 = true := by decide
set_option maxRecDepth 8192 in
private theorem a15_dy_matches_tree : listMatchesTree (0 : Int) a15DyArr.toList a15DyTree 0 = true := by decide
set_option maxRecDepth 8192 in
private theorem a15_dz_matches_tree : listMatchesTree (0 : Int) a15DzArr.toList a15DzTree 0 = true := by decide

private theorem a15_arrs_match_trees_spec {d : Nat} (hd : d < 552) :
    a15CellTree.getD d 0 = a15CellOf d ∧
    a15LocalTree.getD d 0 = a15LocalOf d ∧
    a15SigmaTree.getD d 0 = a15SigmaArr.getD d 0 ∧
    a15DxTree.getD d 0 = a15DxArr.getD d 0 ∧
    a15DyTree.getD d 0 = a15DyArr.getD d 0 ∧
    a15DzTree.getD d 0 = a15DzArr.getD d 0 := by
  have hcl := all_range_spec a15_cell_local_match hd
  simp only [Bool.and_eq_true, beq_iff_eq] at hcl
  refine ⟨hcl.1, hcl.2, ?_, ?_, ?_, ?_⟩
  · rw [array_getD_eq_toList_getD]
    simpa using listMatchesTree_getD 0 a15SigmaArr.toList a15SigmaTree 0 d
      a15_sigma_matches_tree (by rw [a15_sigma_arr_len]; exact hd)
  · rw [array_getD_eq_toList_getD]
    simpa using listMatchesTree_getD (0 : Int) a15DxArr.toList a15DxTree 0 d
      a15_dx_matches_tree (by rw [a15_dx_arr_len]; exact hd)
  · rw [array_getD_eq_toList_getD]
    simpa using listMatchesTree_getD (0 : Int) a15DyArr.toList a15DyTree 0 d
      a15_dy_matches_tree (by rw [a15_dy_arr_len]; exact hd)
  · rw [array_getD_eq_toList_getD]
    simpa using listMatchesTree_getD (0 : Int) a15DzArr.toList a15DzTree 0 d
      a15_dz_matches_tree (by rw [a15_dz_arr_len]; exact hd)

private theorem a15Inf_sigma_eq_raw (u : CellDart a15CellTypeOf) :
    a15Inf.sigma u = a15SigmaRaw u := by
  rcases u with ⟨⟨x, y, z, c⟩, i⟩
  let gFin : Fin 552 := a15GlobalIdx c i
  have hgv : gFin.val = a15CellOff c.val + i.val := by
    unfold gFin a15GlobalIdx a15CellOff
    rcases c with ⟨cv, hcv⟩
    match cv with | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 => rfl
  have hlt : a15CellOff c.val + i.val < 552 := hgv ▸ gFin.isLt
  rcases a15_arrs_match_trees_spec hlt with ⟨_, _, hSig, hDx, hDy, hDz⟩
  have hslt : a15SigmaTree.getD (a15CellOff c.val + i.val) 0 < 552 :=
    of_decide_eq_true (all_range_spec a15_sigma_lt_bool hlt)
  rcases a15_arrs_match_trees_spec hslt with ⟨hSc, hSl, _, _, _, _⟩
  have hc8 : a15CellOf (a15SigmaArr.getD (a15CellOff c.val + i.val) 0) < 8 := by
    rw [← hSig, ← hSc]
    exact of_decide_eq_true (all_range_spec a15_cell_lt_bool hslt)
  have hloc_lt : a15LocalOf (a15SigmaArr.getD (a15CellOff c.val + i.val) 0) <
      protoDarts (a15TypeOfCell (a15CellOf (a15SigmaArr.getD (a15CellOff c.val + i.val) 0))) := by
    rw [← hSig, ← hSl, ← hSc]
    exact of_decide_eq_true (all_range_spec a15_local_lt_bool hslt)
  have h_lhs : a15Inf.sigma (⟨(x, y, z, c), i⟩ : CellDart a15CellTypeOf) =
      a15MkDart (x + a15DxTree.getD gFin.val 0) (y + a15DyTree.getD gFin.val 0)
        (z + a15DzTree.getD gFin.val 0) (a15SigmaFin gFin) := rfl
  refine h_lhs.trans ?_
  apply cellDart_ext
  · refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_))
    · dsimp only; rw [hgv, hDx]
    · dsimp only; rw [hgv, hDy]
    · dsimp only; rw [hgv, hDz]
    · dsimp only
      split
      · apply Fin.ext; dsimp only [a15SigmaFin]; rw [hgv, ← hSig]; exact hSc
      · next hno => exact absurd hc8 hno
  · simp only [a15SigmaFin, hc8, ↓reduceDIte, hloc_lt]
    rw [hgv, ← hSig]; exact hSl

private theorem cellCompleteFoam_ext {C : Type} {A B : CellCompleteFoam C}
    (hTp : A.cellTypeOf = B.cellTypeOf)
    (hSig : ∀ u : CellDart B.cellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (B.sigma u)) :
    A = B := by
  cases A with
  | mk ctA sigA _ _ _ _ _ _ =>
    cases B with
    | mk ctB sigB _ _ _ _ _ _ =>
      dsimp only at hTp; subst hTp
      have hs : sigA = sigB := funext fun u => hSig u
      subst hs; rfl

private theorem a15_eq_a15Inf (A : CellCompleteFoam A15Cell)
    (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u)) :
    A = a15Inf :=
  cellCompleteFoam_ext hTp (fun u => (hSig u).trans (congrArg (castDart hTp.symm) (a15Inf_sigma_eq_raw u).symm))

/-! ### Explicit 8-Cell Pure-`Z14` `CellCompleteFoam (Fin 8)` Witness for Theorem 7 -/

private def lobell8Tree : BTree Nat := (.node 288 (.node 144 (.node 72 (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 72) (.leaf 77)) (.node 1 (.leaf 76) (.leaf 75))) (.node 2 (.node 1 (.leaf 74) (.leaf 73)) (.node 1 (.leaf 151) (.node 1 (.leaf 150) (.leaf 154))))) (.node 4 (.node 2 (.node 1 (.leaf 153) (.leaf 152)) (.node 1 (.leaf 224) (.leaf 223))) (.node 2 (.node 1 (.leaf 222) (.leaf 226)) (.node 1 (.leaf 225) (.node 1 (.leaf 298) (.leaf 297)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 296) (.leaf 295)) (.node 1 (.leaf 294) (.leaf 367))) (.node 2 (.node 1 (.leaf 366) (.leaf 370)) (.node 1 (.leaf 369) (.node 1 (.leaf 368) (.leaf 440))))) (.node 4 (.node 2 (.node 1 (.leaf 439) (.leaf 438)) (.node 1 (.leaf 442) (.leaf 441))) (.node 2 (.node 1 (.leaf 514) (.leaf 513)) (.node 1 (.leaf 512) (.node 1 (.leaf 511) (.leaf 510))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 479) (.leaf 478)) (.node 1 (.leaf 482) (.leaf 481))) (.node 2 (.node 1 (.leaf 480) (.leaf 168)) (.node 1 (.leaf 167) (.node 1 (.leaf 166) (.leaf 165))))) (.node 4 (.node 2 (.node 1 (.leaf 169) (.leaf 526)) (.node 1 (.leaf 525) (.leaf 529))) (.node 2 (.node 1 (.leaf 528) (.leaf 527)) (.node 1 (.leaf 263) (.node 1 (.leaf 262) (.leaf 266)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 265) (.leaf 264)) (.node 1 (.leaf 339) (.leaf 343))) (.node 2 (.node 1 (.leaf 342) (.leaf 341)) (.node 1 (.leaf 340) (.node 1 (.leaf 414) (.leaf 413))))) (.node 4 (.node 2 (.node 1 (.leaf 412) (.leaf 411)) (.node 1 (.leaf 415) (.leaf 140))) (.node 2 (.node 1 (.leaf 139) (.leaf 138)) (.node 1 (.leaf 143) (.node 1 (.leaf 142) (.leaf 141)))))))) (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 0) (.leaf 5)) (.node 1 (.leaf 4) (.leaf 3))) (.node 2 (.node 1 (.leaf 2) (.leaf 1)) (.node 1 (.leaf 179) (.node 1 (.leaf 178) (.leaf 177))))) (.node 4 (.node 2 (.node 1 (.leaf 176) (.leaf 175)) (.node 1 (.leaf 516) (.leaf 515))) (.node 2 (.node 1 (.leaf 519) (.leaf 518)) (.node 1 (.leaf 517) (.node 1 (.leaf 497) (.leaf 496)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 495) (.leaf 494)) (.node 1 (.leaf 493) (.leaf 395))) (.node 2 (.node 1 (.leaf 394) (.leaf 393)) (.node 1 (.leaf 392) (.node 1 (.leaf 391) (.leaf 300))))) (.node 4 (.node 2 (.node 1 (.leaf 299) (.leaf 303)) (.node 1 (.leaf 302) (.leaf 301))) (.node 2 (.node 1 (.leaf 281) (.leaf 280)) (.node 1 (.leaf 279) (.node 1 (.leaf 278) (.leaf 277))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 347) (.leaf 346)) (.node 1 (.leaf 345) (.leaf 344))) (.node 2 (.node 1 (.leaf 348) (.leaf 241)) (.node 1 (.leaf 240) (.node 1 (.leaf 239) (.leaf 238))))) (.node 4 (.node 2 (.node 1 (.leaf 237) (.leaf 533)) (.node 1 (.leaf 532) (.leaf 531))) (.node 2 (.node 1 (.leaf 530) (.leaf 534)) (.node 1 (.leaf 161) (.node 1 (.leaf 160) (.leaf 164)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 163) (.leaf 162)) (.node 1 (.leaf 457) (.leaf 456))) (.node 2 (.node 1 (.leaf 455) (.leaf 454)) (.node 1 (.leaf 453) (.node 1 (.leaf 406) (.leaf 410))))) (.node 4 (.node 2 (.node 1 (.leaf 409) (.leaf 408)) (.node 1 (.leaf 407) (.leaf 68))) (.node 2 (.node 1 (.leaf 67) (.leaf 66)) (.node 1 (.leaf 71) (.node 1 (.leaf 70) (.leaf 69))))))))) (.node 72 (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 504) (.leaf 509)) (.node 1 (.leaf 508) (.leaf 507))) (.node 2 (.node 1 (.leaf 506) (.leaf 505)) (.node 1 (.leaf 7) (.node 1 (.leaf 6) (.leaf 10))))) (.node 4 (.node 2 (.node 1 (.leaf 9) (.leaf 8)) (.node 1 (.leaf 389) (.leaf 388))) (.node 2 (.node 1 (.leaf 387) (.leaf 386)) (.node 1 (.leaf 390) (.node 1 (.leaf 124) (.leaf 123)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 127) (.leaf 126)) (.node 1 (.leaf 125) (.leaf 44))) (.node 2 (.node 1 (.leaf 43) (.leaf 42)) (.node 1 (.leaf 41) (.node 1 (.leaf 45) (.leaf 349))))) (.node 4 (.node 2 (.node 1 (.leaf 353) (.leaf 352)) (.node 1 (.leaf 351) (.leaf 350))) (.node 2 (.node 1 (.leaf 82) (.leaf 81)) (.node 1 (.leaf 80) (.node 1 (.leaf 79) (.leaf 78))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 476) (.leaf 475)) (.node 1 (.leaf 474) (.leaf 473))) (.node 2 (.node 1 (.leaf 477) (.leaf 304)) (.node 1 (.leaf 308) (.node 1 (.leaf 307) (.leaf 306))))) (.node 4 (.node 2 (.node 1 (.leaf 305) (.leaf 483)) (.node 1 (.leaf 487) (.leaf 486))) (.node 2 (.node 1 (.leaf 485) (.leaf 484)) (.node 1 (.leaf 228) (.node 1 (.leaf 227) (.leaf 231)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 230) (.leaf 229)) (.node 1 (.leaf 403) (.leaf 402))) (.node 2 (.node 1 (.leaf 401) (.leaf 405)) (.node 1 (.leaf 404) (.node 1 (.leaf 250) (.leaf 249))))) (.node 4 (.node 2 (.node 1 (.leaf 248) (.leaf 247)) (.node 1 (.leaf 251) (.leaf 570))) (.node 2 (.node 1 (.leaf 575) (.leaf 574)) (.node 1 (.leaf 573) (.node 1 (.leaf 572) (.leaf 571)))))))) (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 502) (.leaf 501)) (.node 1 (.leaf 500) (.leaf 499))) (.node 2 (.node 1 (.leaf 498) (.leaf 503)) (.node 1 (.leaf 13) (.node 1 (.leaf 12) (.leaf 11))))) (.node 4 (.node 2 (.node 1 (.leaf 15) (.leaf 14)) (.node 1 (.leaf 196) (.leaf 195))) (.node 2 (.node 1 (.leaf 199) (.leaf 198)) (.node 1 (.leaf 197) (.node 1 (.leaf 558) (.leaf 557)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 556) (.leaf 555)) (.node 1 (.leaf 559) (.leaf 117))) (.node 2 (.node 1 (.leaf 116) (.leaf 115)) (.node 1 (.leaf 114) (.node 1 (.leaf 113) (.leaf 546))))) (.node 4 (.node 2 (.node 1 (.leaf 545) (.leaf 549)) (.node 1 (.leaf 548) (.leaf 547))) (.node 2 (.node 1 (.leaf 208) (.leaf 207)) (.node 1 (.leaf 206) (.node 1 (.leaf 205) (.leaf 209))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 324) (.leaf 328)) (.node 1 (.leaf 327) (.leaf 326))) (.node 2 (.node 1 (.leaf 325) (.leaf 399)) (.node 1 (.leaf 398) (.node 1 (.leaf 397) (.leaf 396))))) (.node 4 (.node 2 (.node 1 (.leaf 400) (.leaf 52)) (.node 1 (.leaf 51) (.leaf 55))) (.node 2 (.node 1 (.leaf 54) (.leaf 53)) (.node 1 (.leaf 317) (.node 1 (.leaf 316) (.leaf 315)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 314) (.leaf 318)) (.node 1 (.leaf 377) (.leaf 376))) (.node 2 (.node 1 (.leaf 380) (.leaf 379)) (.node 1 (.leaf 378) (.node 1 (.leaf 107) (.leaf 106))))) (.node 4 (.node 2 (.node 1 (.leaf 105) (.leaf 104)) (.node 1 (.leaf 103) (.leaf 436))) (.node 2 (.node 1 (.leaf 435) (.leaf 434)) (.node 1 (.leaf 433) (.node 1 (.leaf 432) (.leaf 437)))))))))) (.node 144 (.node 72 (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 360) (.leaf 365)) (.node 1 (.leaf 364) (.leaf 363))) (.node 2 (.node 1 (.leaf 362) (.leaf 361)) (.node 1 (.leaf 20) (.node 1 (.leaf 19) (.leaf 18))))) (.node 4 (.node 2 (.node 1 (.leaf 17) (.leaf 16)) (.node 1 (.leaf 99) (.leaf 98))) (.node 2 (.node 1 (.leaf 102) (.leaf 101)) (.node 1 (.leaf 100) (.node 1 (.leaf 185) (.leaf 189)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 188) (.leaf 187)) (.node 1 (.leaf 186) (.leaf 447))) (.node 2 (.node 1 (.leaf 446) (.leaf 445)) (.node 1 (.leaf 444) (.node 1 (.leaf 443) (.leaf 270))))) (.node 4 (.node 2 (.node 1 (.leaf 269) (.leaf 268)) (.node 1 (.leaf 267) (.leaf 271))) (.node 2 (.node 1 (.leaf 523) (.leaf 522)) (.node 1 (.leaf 521) (.node 1 (.leaf 520) (.leaf 524))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 252) (.leaf 256)) (.node 1 (.leaf 255) (.leaf 254))) (.node 2 (.node 1 (.leaf 253) (.leaf 459)) (.node 1 (.leaf 458) (.node 1 (.leaf 462) (.leaf 461))))) (.node 4 (.node 2 (.node 1 (.leaf 460) (.leaf 567)) (.node 1 (.leaf 566) (.leaf 565))) (.node 2 (.node 1 (.leaf 569) (.leaf 568)) (.node 1 (.leaf 56) (.node 1 (.leaf 60) (.leaf 59)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 58) (.leaf 57)) (.node 1 (.leaf 111) (.leaf 110))) (.node 2 (.node 1 (.leaf 109) (.leaf 108)) (.node 1 (.leaf 112) (.node 1 (.leaf 170) (.leaf 174))))) (.node 4 (.node 2 (.node 1 (.leaf 173) (.leaf 172)) (.node 1 (.leaf 171) (.leaf 426))) (.node 2 (.node 1 (.leaf 431) (.leaf 430)) (.node 1 (.leaf 429) (.node 1 (.leaf 428) (.leaf 427)))))))) (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 288) (.leaf 293)) (.node 1 (.leaf 292) (.leaf 291))) (.node 2 (.node 1 (.leaf 290) (.leaf 289)) (.node 1 (.leaf 22) (.node 1 (.leaf 21) (.leaf 25))))) (.node 4 (.node 2 (.node 1 (.leaf 24) (.leaf 23)) (.node 1 (.leaf 550) (.leaf 554))) (.node 2 (.node 1 (.leaf 553) (.leaf 552)) (.node 1 (.leaf 551) (.node 1 (.leaf 273) (.leaf 272)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 276) (.leaf 275)) (.node 1 (.leaf 274) (.leaf 449))) (.node 2 (.node 1 (.leaf 448) (.leaf 452)) (.node 1 (.leaf 451) (.node 1 (.leaf 450) (.leaf 158))))) (.node 4 (.node 2 (.node 1 (.leaf 157) (.leaf 156)) (.node 1 (.leaf 155) (.leaf 159))) (.node 2 (.node 1 (.leaf 97) (.leaf 96)) (.node 1 (.leaf 95) (.node 1 (.leaf 94) (.leaf 93))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 260) (.leaf 259)) (.node 1 (.leaf 258) (.leaf 257))) (.node 2 (.node 1 (.leaf 261) (.leaf 202)) (.node 1 (.leaf 201) (.node 1 (.leaf 200) (.leaf 204))))) (.node 4 (.node 2 (.node 1 (.leaf 203) (.leaf 133)) (.node 1 (.leaf 137) (.leaf 136))) (.node 2 (.node 1 (.leaf 135) (.leaf 134)) (.node 1 (.leaf 64) (.node 1 (.leaf 63) (.leaf 62)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 61) (.leaf 65)) (.node 1 (.leaf 535) (.leaf 539))) (.node 2 (.node 1 (.leaf 538) (.leaf 537)) (.node 1 (.leaf 536) (.node 1 (.leaf 466) (.leaf 465))))) (.node 4 (.node 2 (.node 1 (.leaf 464) (.leaf 463)) (.node 1 (.leaf 467) (.leaf 354))) (.node 2 (.node 1 (.leaf 359) (.leaf 358)) (.node 1 (.leaf 357) (.node 1 (.leaf 356) (.leaf 355))))))))) (.node 72 (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 286) (.leaf 285)) (.node 1 (.leaf 284) (.leaf 283))) (.node 2 (.node 1 (.leaf 282) (.leaf 287)) (.node 1 (.leaf 28) (.node 1 (.leaf 27) (.leaf 26))))) (.node 4 (.node 2 (.node 1 (.leaf 30) (.leaf 29)) (.node 1 (.leaf 313) (.leaf 312))) (.node 2 (.node 1 (.leaf 311) (.leaf 310)) (.node 1 (.leaf 309) (.node 1 (.leaf 382) (.leaf 381)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 385) (.leaf 384)) (.node 1 (.leaf 383) (.leaf 132))) (.node 2 (.node 1 (.leaf 131) (.leaf 130)) (.node 1 (.leaf 129) (.node 1 (.leaf 128) (.leaf 330))))) (.node 4 (.node 2 (.node 1 (.leaf 329) (.leaf 333)) (.node 1 (.leaf 332) (.leaf 331))) (.node 2 (.node 1 (.leaf 424) (.leaf 423)) (.node 1 (.leaf 422) (.node 1 (.leaf 421) (.leaf 425))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 540) (.leaf 544)) (.node 1 (.leaf 543) (.leaf 542))) (.node 2 (.node 1 (.leaf 541) (.leaf 183)) (.node 1 (.leaf 182) (.node 1 (.leaf 181) (.leaf 180))))) (.node 4 (.node 2 (.node 1 (.leaf 184) (.leaf 37)) (.node 1 (.leaf 36) (.leaf 40))) (.node 2 (.node 1 (.leaf 39) (.leaf 38)) (.node 1 (.leaf 190) (.node 1 (.leaf 194) (.leaf 193)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 192) (.leaf 191)) (.node 1 (.leaf 563) (.leaf 562))) (.node 2 (.node 1 (.leaf 561) (.leaf 560)) (.node 1 (.leaf 564) (.node 1 (.leaf 92) (.leaf 91))))) (.node 4 (.node 2 (.node 1 (.leaf 90) (.leaf 89)) (.node 1 (.leaf 88) (.leaf 220))) (.node 2 (.node 1 (.leaf 219) (.leaf 218)) (.node 1 (.leaf 217) (.node 1 (.leaf 216) (.leaf 221)))))))) (.node 36 (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 144) (.leaf 149)) (.node 1 (.leaf 148) (.leaf 147))) (.node 2 (.node 1 (.leaf 146) (.leaf 145)) (.node 1 (.leaf 35) (.node 1 (.leaf 34) (.leaf 33))))) (.node 4 (.node 2 (.node 1 (.leaf 32) (.leaf 31)) (.node 1 (.leaf 84) (.leaf 83))) (.node 2 (.node 1 (.leaf 87) (.leaf 86)) (.node 1 (.leaf 85) (.node 1 (.leaf 322) (.leaf 321)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 320) (.leaf 319)) (.node 1 (.leaf 323) (.leaf 47))) (.node 2 (.node 1 (.leaf 46) (.leaf 50)) (.node 1 (.leaf 49) (.node 1 (.leaf 48) (.leaf 121))))) (.node 4 (.node 2 (.node 1 (.leaf 120) (.leaf 119)) (.node 1 (.leaf 118) (.leaf 122))) (.node 2 (.node 1 (.leaf 416) (.leaf 420)) (.node 1 (.leaf 419) (.node 1 (.leaf 418) (.leaf 417))))))) (.node 18 (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 468) (.leaf 472)) (.node 1 (.leaf 471) (.leaf 470))) (.node 2 (.node 1 (.leaf 469) (.leaf 243)) (.node 1 (.leaf 242) (.node 1 (.leaf 246) (.leaf 245))))) (.node 4 (.node 2 (.node 1 (.leaf 244) (.leaf 371)) (.node 1 (.leaf 375) (.leaf 374))) (.node 2 (.node 1 (.leaf 373) (.leaf 372)) (.node 1 (.leaf 235) (.node 1 (.leaf 234) (.leaf 233)))))) (.node 9 (.node 4 (.node 2 (.node 1 (.leaf 232) (.leaf 236)) (.node 1 (.leaf 491) (.leaf 490))) (.node 2 (.node 1 (.leaf 489) (.leaf 488)) (.node 1 (.leaf 492) (.node 1 (.leaf 336) (.leaf 335))))) (.node 4 (.node 2 (.node 1 (.leaf 334) (.leaf 338)) (.node 1 (.leaf 337) (.leaf 210))) (.node 2 (.node 1 (.leaf 215) (.leaf 214)) (.node 1 (.leaf 213) (.node 1 (.leaf 212) (.leaf 211)))))))))))
private def lobell8T (g : Nat) : Nat := lobell8Tree.getD g 0

private def lobell8TNext (d : Nat) : Nat := (d / 72) * 72 + z14NextTree.getD (d % 72) 0
private def lobell8TPrev (d : Nat) : Nat := (d / 72) * 72 + z14PrevTree.getD (d % 72) 0
private def lobell8TTau  (d : Nat) : Nat := (d / 72) * 72 + z14TauTree.getD (d % 72) 0
private def lobell8TDeg  (d : Nat) : Nat := z14DegTree.getD (d % 72) 0

private theorem z14_trees_match_proto :
    (List.range 72).all (fun i =>
      z14NextTree.getD i 0 == protoNext .Z14 i &&
      z14PrevTree.getD i 0 == protoPrev .Z14 i &&
      z14TauTree.getD i 0 == protoTau .Z14 i &&
      z14DegTree.getD i 0 == protoDeg .Z14 i) = true := by decide

private theorem z14_tree_eq_proto {i : Nat} (hi : i < 72) :
    z14NextTree.getD i 0 = protoNext .Z14 i ∧
    z14PrevTree.getD i 0 = protoPrev .Z14 i ∧
    z14TauTree.getD i 0 = protoTau .Z14 i ∧
    z14DegTree.getD i 0 = protoDeg .Z14 i := by
  have h := all_range_spec z14_trees_match_proto hi
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  exact ⟨h.1.1.1, h.1.1.2, h.1.2, h.2⟩

private theorem lobell8_tree_axioms :
    (List.range 8).all (fun c =>
      (List.range 72).all (fun i =>
        let g := c * 72 + i
        let s := lobell8T g
        s < 576 &&
        lobell8T s == g &&
        s != g &&
        s != lobell8TTau g &&
        lobell8T (lobell8TNext g) == lobell8TPrev s &&
        lobell8TDeg s == lobell8TDeg g &&
        lobell8TTau (lobell8T (lobell8TTau (lobell8T (lobell8TTau s)))) == g &&
        (g / 72) != (s / 72))) = true := by decide

private theorem div72_mod72_inj {a1 a2 b1 b2 : Nat} (hb1 : b1 < 72) (hb2 : b2 < 72)
    (h : a1 * 72 + b1 = a2 * 72 + b2) : a1 = a2 ∧ b1 = b2 := by omega

private theorem lobell8T_spec {g : Nat} (hg : g < 576) :
    lobell8T g < 576 ∧
    lobell8T (lobell8T g) = g ∧
    lobell8T g ≠ g ∧
    lobell8T g ≠ lobell8TTau g ∧
    lobell8T (lobell8TNext g) = lobell8TPrev (lobell8T g) ∧
    lobell8TDeg (lobell8T g) = lobell8TDeg g ∧
    lobell8TTau (lobell8T (lobell8TTau (lobell8T (lobell8TTau (lobell8T g))))) = g ∧
    g / 72 ≠ (lobell8T g) / 72 := by
  have hc : g / 72 < 8 := by omega
  have hi : g % 72 < 72 := by omega
  have hraw := all_range_spec (all_range_spec lobell8_tree_axioms hc) hi
  have hge : g / 72 * 72 + g % 72 = g := by omega
  simp only [hge] at hraw
  have h8 := (Bool.and_eq_true _ _).mp hraw
  have h7 := (Bool.and_eq_true _ _).mp h8.1
  have h6 := (Bool.and_eq_true _ _).mp h7.1
  have h5 := (Bool.and_eq_true _ _).mp h6.1
  have h4 := (Bool.and_eq_true _ _).mp h5.1
  have h3 := (Bool.and_eq_true _ _).mp h4.1
  have h2 := (Bool.and_eq_true _ _).mp h3.1
  exact ⟨of_decide_eq_true h2.1, beq_iff_eq.mp h2.2, bne_iff_ne.mp h3.2, bne_iff_ne.mp h4.2,
         beq_iff_eq.mp h5.2, beq_iff_eq.mp h6.2, beq_iff_eq.mp h7.2, bne_iff_ne.mp h8.2⟩

private def pureZ14CT : Fin 8 → FoamCellType := fun _ => .Z14

private def pureZ14Sigma (d : CellDart pureZ14CT) : CellDart pureZ14CT :=
  let g := d.1.val * 72 + d.2.val
  have hg : g < 576 := by have h1 := d.1.isLt; have h2 : d.2.val < 72 := d.2.isLt; omega
  let s := lobell8T g
  have hs : s < 576 := (lobell8T_spec hg).1
  ⟨⟨s / 72, by omega⟩, ⟨s % 72, show s % 72 < 72 by omega⟩⟩

private theorem pureZ14Sigma_idx (d : CellDart pureZ14CT) :
    (pureZ14Sigma d).1.val * 72 + (pureZ14Sigma d).2.val = lobell8T (d.1.val * 72 + d.2.val) := by
  dsimp only [pureZ14Sigma]; omega

private def pureZ14Foam8 : CellCompleteFoam (Fin 8) where
  cellTypeOf := pureZ14CT
  sigma := pureZ14Sigma
  sigma_invol := fun d => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hidx : (pureZ14Sigma (pureZ14Sigma d)).1.val * 72 + (pureZ14Sigma (pureZ14Sigma d)).2.val =
        d.1.val * 72 + d.2.val := by
      rw [pureZ14Sigma_idx, pureZ14Sigma_idx]; exact (lobell8T_spec hg).2.1
    have h2 : (pureZ14Sigma (pureZ14Sigma d)).2.val < 72 := (pureZ14Sigma (pureZ14Sigma d)).2.isLt
    rcases div72_mod72_inj h2 h2d hidx with ⟨hc, hl⟩
    exact cellDart_ext (Fin.ext hc) hl
  sigma_ne_self := fun d hEq => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hne := (lobell8T_spec hg).2.2.1
    have h1 : (pureZ14Sigma d).1.val = d.1.val := congrArg (fun x => x.1.val) hEq
    have h2 : (pureZ14Sigma d).2.val = d.2.val := congrArg (fun x => x.2.val) hEq
    have hidx := pureZ14Sigma_idx d
    rw [h1, h2] at hidx
    exact hne hidx.symm
  sigma_ne_tau := fun d hEq => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hne := (lobell8T_spec hg).2.2.2.1
    have h1 : (pureZ14Sigma d).1.val = d.1.val := congrArg (fun x => x.1.val) hEq
    have h2 : (pureZ14Sigma d).2.val = protoTau .Z14 d.2.val := congrArg (fun x => x.2.val) hEq
    have hidx := pureZ14Sigma_idx d
    rw [h1, h2] at hidx
    have htau : lobell8TTau (d.1.val * 72 + d.2.val) = d.1.val * 72 + protoTau .Z14 d.2.val := by
      unfold lobell8TTau
      have hdiv : (d.1.val * 72 + d.2.val) / 72 = d.1.val := by omega
      have hmod : (d.1.val * 72 + d.2.val) % 72 = d.2.val := by omega
      rw [hdiv, hmod, (z14_tree_eq_proto h2d).2.2.1]
    exact hne (hidx.symm.trans htau.symm)
  sigma_rev_next := fun d => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hrev := (lobell8T_spec hg).2.2.2.2.1
    have hnx : lobell8TNext (d.1.val * 72 + d.2.val) = d.1.val * 72 + protoNext .Z14 d.2.val := by
      unfold lobell8TNext
      have hdiv : (d.1.val * 72 + d.2.val) / 72 = d.1.val := by omega
      have hmod : (d.1.val * 72 + d.2.val) % 72 = d.2.val := by omega
      rw [hdiv, hmod, (z14_tree_eq_proto h2d).1]
    have hs2lt : (pureZ14Sigma d).2.val < 72 := (pureZ14Sigma d).2.isLt
    have hpv : lobell8TPrev (lobell8T (d.1.val * 72 + d.2.val)) =
        (pureZ14Sigma d).1.val * 72 + protoPrev .Z14 (pureZ14Sigma d).2.val := by
      unfold lobell8TPrev
      have h1 : lobell8T (d.1.val * 72 + d.2.val) / 72 = (pureZ14Sigma d).1.val := rfl
      have h2 : lobell8T (d.1.val * 72 + d.2.val) % 72 = (pureZ14Sigma d).2.val := rfl
      rw [h1, h2, (z14_tree_eq_proto hs2lt).2.1]
    have hidxL : (pureZ14Sigma ⟨d.1, protoNextFin .Z14 d.2⟩).1.val * 72 +
        (pureZ14Sigma ⟨d.1, protoNextFin .Z14 d.2⟩).2.val =
        (pureZ14Sigma d).1.val * 72 + protoPrev .Z14 (pureZ14Sigma d).2.val := by
      rw [pureZ14Sigma_idx]; dsimp only [protoNextFin]; rw [← hnx, hrev, hpv]
    have hLtL : (pureZ14Sigma ⟨d.1, protoNextFin .Z14 d.2⟩).2.val < 72 :=
      (pureZ14Sigma ⟨d.1, protoNextFin .Z14 d.2⟩).2.isLt
    have hLtR : protoPrev .Z14 (pureZ14Sigma d).2.val < 72 := (proto_bounds .Z14 _ hs2lt).2.1
    rcases div72_mod72_inj hLtL hLtR hidxL with ⟨hc, hl⟩
    exact cellDart_ext (Fin.ext hc) hl
  sigma_deg := fun d => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hs2lt : (pureZ14Sigma d).2.val < 72 := (pureZ14Sigma d).2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hdeg := (lobell8T_spec hg).2.2.2.2.2.1
    unfold lobell8TDeg at hdeg
    have hmod : (d.1.val * 72 + d.2.val) % 72 = d.2.val := by omega
    have hmods : lobell8T (d.1.val * 72 + d.2.val) % 72 = (pureZ14Sigma d).2.val := rfl
    rw [hmod, hmods, (z14_tree_eq_proto hs2lt).2.2.2, (z14_tree_eq_proto h2d).2.2.2] at hdeg
    exact hdeg
  edge_3cycle := fun d => by
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have h3 := (lobell8T_spec hg).2.2.2.2.2.2.1
    have htau_step : ∀ u : CellDart pureZ14CT,
        u.1.val * 72 + (protoTauFin .Z14 u.2).val = lobell8TTau (u.1.val * 72 + u.2.val) := fun u => by
      unfold lobell8TTau protoTauFin
      have hu2 : u.2.val < 72 := u.2.isLt
      have hd1 : (u.1.val * 72 + u.2.val) / 72 = u.1.val := by omega
      have hm1 : (u.1.val * 72 + u.2.val) % 72 = u.2.val := by omega
      rw [hd1, hm1, (z14_tree_eq_proto hu2).2.2.1]
    dsimp only
    let s1 := pureZ14Sigma d
    let t1 : CellDart pureZ14CT := ⟨s1.1, protoTauFin .Z14 s1.2⟩
    let s2 := pureZ14Sigma t1
    let t2 : CellDart pureZ14CT := ⟨s2.1, protoTauFin .Z14 s2.2⟩
    let s3 := pureZ14Sigma t2
    let t3 : CellDart pureZ14CT := ⟨s3.1, protoTauFin .Z14 s3.2⟩
    have ht3 : t3.1.val * 72 + t3.2.val = d.1.val * 72 + d.2.val := by
      calc t3.1.val * 72 + t3.2.val
          = lobell8TTau (s3.1.val * 72 + s3.2.val) := htau_step s3
        _ = lobell8TTau (lobell8T (t2.1.val * 72 + t2.2.val)) := by rw [pureZ14Sigma_idx]
        _ = lobell8TTau (lobell8T (lobell8TTau (s2.1.val * 72 + s2.2.val))) := by rw [htau_step s2]
        _ = lobell8TTau (lobell8T (lobell8TTau (lobell8T (t1.1.val * 72 + t1.2.val)))) := by rw [pureZ14Sigma_idx]
        _ = lobell8TTau (lobell8T (lobell8TTau (lobell8T (lobell8TTau (s1.1.val * 72 + s1.2.val))))) := by rw [htau_step s1]
        _ = lobell8TTau (lobell8T (lobell8TTau (lobell8T (lobell8TTau (lobell8T (d.1.val * 72 + d.2.val)))))) := by rw [pureZ14Sigma_idx]
        _ = d.1.val * 72 + d.2.val := h3
    have ht3_lt : t3.2.val < 72 := t3.2.isLt
    rcases div72_mod72_inj ht3_lt h2d ht3 with ⟨hc, hl⟩
    exact cellDart_ext (Fin.ext hc) hl

private def p14InvOp : FoamOp → FoamOp | .N => .P | .P => .N | .T => .T | .S => .S
private def p14InvWord (w : List FoamOp) : List FoamOp := (w.reverse).map p14InvOp

private theorem p14EvalWord_append {C : Type} (M : CellCompleteFoam C) (w1 w2 : List FoamOp) (d : M.Dart) :
    evalWord M (w1 ++ w2) d = evalWord M w2 (evalWord M w1 d) := by
  induction w1 generalizing d with
  | nil => rfl
  | cons op rest ih => exact ih (evalOp M op d)

private theorem p14EvalOp_inv {C : Type} (M : CellCompleteFoam C) (op : FoamOp) (d : M.Dart) :
    evalOp M (p14InvOp op) (evalOp M op d) = d := by
  cases op with
  | N => exact M.toSimpleFoamMap.prev_next d
  | P => exact M.toSimpleFoamMap.next_prev d
  | T => exact M.toSimpleFoamMap.tau_invol d
  | S => exact M.sigma_invol d

private theorem p14EvalWord_inv {C : Type} (M : CellCompleteFoam C) (w : List FoamOp) (d : M.Dart) :
    evalWord M (p14InvWord w) (evalWord M w d) = d := by
  induction w generalizing d with
  | nil => rfl
  | cons op rest ih =>
    have hmap : p14InvWord (op :: rest) = p14InvWord rest ++ [p14InvOp op] := by simp [p14InvWord]
    rw [hmap, p14EvalWord_append]
    change evalOp M (p14InvOp op) (evalWord M (p14InvWord rest) (evalWord M rest (evalOp M op d))) = d
    rw [ih (evalOp M op d), p14EvalOp_inv]

private def evalZ14WordNat : List FoamOp → Nat → Nat
  | [], x => x
  | .N :: r, x => evalZ14WordNat r (protoNext .Z14 x)
  | .P :: r, x => evalZ14WordNat r (protoPrev .Z14 x)
  | .T :: r, x => evalZ14WordNat r (protoTau .Z14 x)
  | .S :: r, x => evalZ14WordNat r x

private def p14IsCellWord : List FoamOp → Bool
  | [] => true
  | .S :: _ => false
  | _ :: r => p14IsCellWord r

private def z14From0Arr : Array (List FoamOp) := #[
  [], [.N], [.N,.N], [.N,.N,.N], [.P,.P], [.P],
  [.T], [.T,.N], [.T,.N,.N], [.T,.P,.P], [.T,.P], [.N,.T],
  [.N,.T,.N], [.N,.T,.N,.N], [.N,.T,.P,.P], [.N,.T,.P], [.N,.N,.T], [.N,.N,.T,.N],
  [.N,.N,.T,.N,.N], [.N,.N,.T,.P,.P], [.N,.N,.T,.P], [.N,.N,.N,.T], [.N,.N,.N,.T,.N], [.N,.N,.N,.T,.N,.N],
  [.N,.N,.N,.T,.P,.P], [.N,.N,.N,.T,.P], [.P,.P,.T], [.P,.P,.T,.N], [.P,.P,.T,.N,.N], [.P,.P,.T,.P,.P],
  [.P,.P,.T,.P], [.P,.T], [.P,.T,.N], [.P,.T,.N,.N], [.P,.T,.P,.P], [.P,.T,.P],
  [.T,.P,.P,.T], [.T,.P,.P,.T,.N], [.T,.P,.P,.T,.N,.N], [.N,.T,.N,.N,.T,.P], [.N,.T,.N,.N,.T], [.N,.T,.P,.P,.T],
  [.N,.T,.P,.P,.T,.N], [.N,.T,.P,.P,.T,.N,.N], [.N,.N,.T,.N,.N,.T,.P], [.N,.N,.T,.N,.N,.T], [.N,.N,.T,.P,.P,.T], [.N,.N,.T,.P,.P,.T,.N],
  [.N,.N,.T,.P,.P,.T,.N,.N], [.N,.N,.N,.T,.N,.N,.T,.P], [.N,.N,.N,.T,.N,.N,.T], [.N,.N,.N,.T,.P,.P,.T], [.N,.N,.N,.T,.P,.P,.T,.N], [.P,.P,.T,.N,.N,.T,.P,.P],
  [.P,.P,.T,.N,.N,.T,.P], [.P,.P,.T,.N,.N,.T], [.P,.P,.T,.P,.P,.T], [.P,.P,.T,.P,.P,.T,.N], [.P,.T,.N,.N,.T,.P,.P], [.P,.T,.N,.N,.T,.P],
  [.P,.T,.N,.N,.T], [.P,.T,.P,.P,.T], [.P,.T,.P,.P,.T,.N], [.T,.N,.N,.T,.P,.P], [.T,.N,.N,.T,.P], [.T,.N,.N,.T],
  [.T,.P,.P,.T,.N,.N,.T], [.T,.N,.N,.T,.P,.P,.T], [.P,.T,.N,.N,.T,.P,.P,.T], [.P,.P,.T,.N,.N,.T,.P,.P,.T], [.N,.N,.T,.P,.P,.T,.N,.N,.T], [.N,.T,.P,.P,.T,.N,.N,.T]
]

private theorem z14From0_valid :
    (List.range 72).all (fun i =>
      let w := z14From0Arr.getD i []
      p14IsCellWord w && (evalZ14WordNat w 0 == i)) = true := by decide

private theorem evalWord_cell_pureZ14 (c : Fin 8) (w : List FoamOp) (hw : p14IsCellWord w = true) (i : Fin 72) :
    (evalWord pureZ14Foam8 w ⟨c, i⟩).1 = c ∧ (evalWord pureZ14Foam8 w ⟨c, i⟩).2.val = evalZ14WordNat w i.val := by
  induction w generalizing i with
  | nil => exact ⟨rfl, rfl⟩
  | cons op rest ih =>
    cases op with
    | N => exact ih hw (protoNextFin .Z14 i)
    | P => exact ih hw (protoPrevFin .Z14 i)
    | T => exact ih hw (protoTauFin .Z14 i)
    | S => cases hw

private def p14Dart0 (c : Fin 8) : pureZ14Foam8.Dart := ⟨c, ⟨0, Nat.zero_lt_succ 71⟩⟩

private theorem pureZ14_within_cell (c : Fin 8) (i : Fin 72) :
    evalWord pureZ14Foam8 (z14From0Arr.getD i.val []) (p14Dart0 c) = ⟨c, i⟩ := by
  have h := all_range_spec z14From0_valid i.isLt
  simp only [Bool.and_eq_true, beq_iff_eq] at h
  rcases evalWord_cell_pureZ14 c (z14From0Arr.getD i.val []) h.1 ⟨0, Nat.zero_lt_succ 71⟩ with ⟨hc, hi⟩
  exact cellDart_ext hc (hi.trans h.2)

private def pureZ14Jump : Fin 8 → List FoamOp
  | ⟨0, _⟩ => []
  | ⟨1, _⟩ => z14From0Arr.getD 0 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 0 [])
  | ⟨2, _⟩ => z14From0Arr.getD 6 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 7 [])
  | ⟨3, _⟩ => z14From0Arr.getD 11 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 8 [])
  | ⟨4, _⟩ => z14From0Arr.getD 16 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 10 [])
  | ⟨5, _⟩ => z14From0Arr.getD 21 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 7 [])
  | ⟨6, _⟩ => z14From0Arr.getD 26 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 8 [])
  | ⟨7, _⟩ => z14From0Arr.getD 31 [] ++ [.S] ++ p14InvWord (z14From0Arr.getD 10 [])

private theorem pureZ14_sigma_val (c : Fin 8) (i : Fin 72) (c' : Fin 8) (j : Fin 72)
    (h : lobell8T (c.val * 72 + i.val) = c'.val * 72 + j.val) :
    evalWord pureZ14Foam8 [.S] ⟨c, i⟩ = ⟨c', j⟩ := by
  have hidx : (pureZ14Sigma ⟨c, i⟩).1.val * 72 + (pureZ14Sigma ⟨c, i⟩).2.val = c'.val * 72 + j.val :=
    (pureZ14Sigma_idx ⟨c, i⟩).trans h
  have hlt1 : (pureZ14Sigma ⟨c, i⟩).2.val < 72 := (pureZ14Sigma ⟨c, i⟩).2.isLt
  rcases div72_mod72_inj hlt1 j.isLt hidx with ⟨hc, hl⟩
  exact cellDart_ext (Fin.ext hc) hl

private theorem pureZ14_reach_cell0 (c : Fin 8) :
    evalWord pureZ14Foam8 (pureZ14Jump c) (p14Dart0 ⟨0, by decide⟩) = p14Dart0 c := by
  rcases c with ⟨cv, hcv⟩
  match cv with
  | 0 => rfl
  | 1 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨0, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨0, by decide⟩ ⟨1, by decide⟩ ⟨0, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨1, by decide⟩ ⟨0, by decide⟩, p14EvalWord_inv]
  | 2 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨6, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨6, by decide⟩ ⟨2, by decide⟩ ⟨7, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨2, by decide⟩ ⟨7, by decide⟩, p14EvalWord_inv]
  | 3 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨11, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨11, by decide⟩ ⟨3, by decide⟩ ⟨8, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨3, by decide⟩ ⟨8, by decide⟩, p14EvalWord_inv]
  | 4 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨16, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨16, by decide⟩ ⟨4, by decide⟩ ⟨10, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨4, by decide⟩ ⟨10, by decide⟩, p14EvalWord_inv]
  | 5 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨21, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨21, by decide⟩ ⟨5, by decide⟩ ⟨7, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨5, by decide⟩ ⟨7, by decide⟩, p14EvalWord_inv]
  | 6 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨26, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨26, by decide⟩ ⟨6, by decide⟩ ⟨8, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨6, by decide⟩ ⟨8, by decide⟩, p14EvalWord_inv]
  | 7 =>
    rw [pureZ14Jump, p14EvalWord_append, p14EvalWord_append, pureZ14_within_cell ⟨0, by decide⟩ ⟨31, by decide⟩]
    rw [pureZ14_sigma_val ⟨0, by decide⟩ ⟨31, by decide⟩ ⟨7, by decide⟩ ⟨10, by decide⟩ (by decide)]
    rw [← pureZ14_within_cell ⟨7, by decide⟩ ⟨10, by decide⟩, p14EvalWord_inv]

private theorem pureZ14Foam8_connected : DartConnected pureZ14Foam8 := by
  intro m1 m2
  have hreach : ∀ d : pureZ14Foam8.Dart,
      ∃ w, evalWord pureZ14Foam8 w (p14Dart0 ⟨0, by decide⟩) = d := fun ⟨c, i⟩ => by
    refine ⟨pureZ14Jump c ++ z14From0Arr.getD i.val [], ?_⟩
    rw [p14EvalWord_append, pureZ14_reach_cell0 c, pureZ14_within_cell c i]
  rcases hreach m1 with ⟨w1, hw1⟩
  rcases hreach m2 with ⟨w2, hw2⟩
  refine ⟨p14InvWord w1 ++ w2, ?_⟩
  rw [p14EvalWord_append, ← hw1, p14EvalWord_inv, hw2]

private theorem countP_congr_mem {α : Type} (p q : α → Bool) :
    ∀ l : List α, (∀ x ∈ l, p x = q x) → l.countP p = l.countP q
  | [], _ => rfl
  | x :: xs, h => by
    have hx := h x (List.mem_cons_self ..)
    have ih := countP_congr_mem p q xs (fun y hy => h y (List.mem_cons_of_mem _ hy))
    simp only [List.countP_cons, hx, ih]

private theorem lobell8_pairs_eq_2 :
    ((List.range 8).all (fun c1 =>
      (List.range 8).all (fun c2 =>
        if c1 == c2 then true
        else
          z14FaceStarts.countP
            (fun fs => (lobell8T (c1 * 72 + fs)) / 72 == c2) == 2))) = true := by
  decide

private theorem pureZ14Foam8_shared_eq_2 (c1 c2 : Fin 8) (hne : c1 ≠ c2) :
    sharedZ14Faces pureZ14Foam8 c1 c2 = 2 := by
  have h := all_range_spec (all_range_spec lobell8_pairs_eq_2 c1.isLt) c2.isLt
  have hneVal : (c1.val == c2.val) = false := by
    cases hb : (c1.val == c2.val) with
    | false => rfl
    | true => exact absurd (Fin.ext (beq_iff_eq.mp hb)) hne
  rw [hneVal] at h
  have hcnt : z14FaceStarts.countP (fun fs => (lobell8T (c1.val * 72 + fs)) / 72 == c2.val) = 2 :=
    beq_iff_eq.mp h
  have hfn : ∀ fs ∈ z14FaceStarts,
      (if hf : fs < protoDarts (pureZ14Foam8.cellTypeOf c1) then
        (pureZ14Foam8.cellTypeOf c1 == .Z14) && ((pureZ14Foam8.sigma ⟨c1, ⟨fs, hf⟩⟩).1 == c2)
      else false) = ((lobell8T (c1.val * 72 + fs)) / 72 == c2.val) := by
    intro fs hmem
    have hlt : fs < 72 := by
      simp only [z14FaceStarts, List.mem_cons, List.not_mem_nil, or_false] at hmem
      rcases hmem with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> decide
    have hf : fs < protoDarts (pureZ14Foam8.cellTypeOf c1) := hlt
    simp only [hf, ↓reduceDIte]
    change (true && ((pureZ14Foam8.sigma ⟨c1, ⟨fs, hf⟩⟩).1 == c2)) =
      ((lobell8T (c1.val * 72 + fs)) / 72 == c2.val)
    simp only [Bool.true_and]
    have hval : (pureZ14Foam8.sigma ⟨c1, ⟨fs, hf⟩⟩).1.val = (lobell8T (c1.val * 72 + fs)) / 72 := rfl
    cases hb : ((lobell8T (c1.val * 72 + fs)) / 72 == c2.val) with
    | true =>
      exact beq_iff_eq.mpr (Fin.ext (hval.trans (beq_iff_eq.mp hb)))
    | false =>
      cases hb2 : ((pureZ14Foam8.sigma ⟨c1, ⟨fs, hf⟩⟩).1 == c2) with
      | false => rfl
      | true =>
        have heq : (lobell8T (c1.val * 72 + fs)) / 72 = c2.val :=
          hval.symm.trans (congrArg Fin.val (beq_iff_eq.mp hb2))
        rw [beq_iff_eq.mpr heq] at hb; cases hb
  unfold sharedZ14Faces
  rw [countP_congr_mem _ _ z14FaceStarts hfn]
  exact hcnt

end BridgeHelpers

/-- **Theorem 2:** Exact hexagonal waist-belt rigidity. -/
theorem unique_hex_waist_belt_p2 {C : Type} (M : CellCompleteFoam C)
    (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist)
    (a : M.Dart) (ha : protoDeg (M.cellTypeOf a.1) a.2.val = 6) :
    let F := M.toSimpleFoamMap
    let a1 := F.nextD a; let a2 := F.nextD a1; let a3 := F.nextD a2; let a4 := F.nextD a3; let a5 := F.nextD a4
    SimpleFoamMap.isA15BeltTuple (F.waistClass (F.waistDart a)) (F.waistClass (F.waistDart a1))
      (F.waistClass (F.waistDart a2)) (F.waistClass (F.waistDart a3))
      (F.waistClass (F.waistDart a4)) (F.waistClass (F.waistDart a5)) = true :=
  M.toSimpleFoamMap.unique_hex_waist_belt_A15 hIso hMer (a := a) ha (M.nextD_hex_cyc6 a ha)

/-- **Theorem 3:** Existence of a `CellCompleteFoam A15Cell` realizing `a15SigmaRaw`. -/
theorem a15Inf_is_valid_model_p2 :
    ∃ A : CellCompleteFoam A15Cell, ∃ hTp : A.cellTypeOf = a15CellTypeOf,
      ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u) :=
  ⟨a15Inf, rfl, a15Inf_sigma_eq_raw⟩

/-- **Theorem 4:** Every `CellCompleteFoam A15Cell` realizing `a15SigmaRaw` satisfies `IsolatedZ12` and `MeridionalHexWaist`. -/
theorem a15Inf_isolated_and_meridional_p2 (A : CellCompleteFoam A15Cell) (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u)) :
    A.IsolatedZ12 ∧ A.MeridionalHexWaist := by
  have hA := a15_eq_a15Inf A hTp hSig; subst hA
  exact ⟨a15Inf_isolatedZ12, a15Inf_meridionalHexWaist⟩

/-- **Theorem 5 (Unpointed Universal Covering Rigidity).** -/
theorem every_nonempty_connected_model_covered_by_a15Inf_p2 {C : Type} (M : CellCompleteFoam C)
    (hIso : M.IsolatedZ12) (hMer : M.MeridionalHexWaist) (hConn : DartConnected M) (c0 : C)
    (A : CellCompleteFoam A15Cell) (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u)) :
    ∃ f : FoamHom A M,
      (∀ u, M.cellTypeOf (f.toFun u).1 = A.cellTypeOf u.1) ∧ (∀ m : M.Dart, ∃ u : A.Dart, f.toFun u = m) ∧
      (∀ c : A15Cell, let d0 : Fin (protoDarts (A.cellTypeOf c)) := ⟨0, protoDarts_pos _⟩; let cM : C := (f.toFun ⟨c, d0⟩).1
        (∀ i, (f.toFun ⟨c, i⟩).1 = cM) ∧ (∀ i j, f.toFun ⟨c, i⟩ = f.toFun ⟨c, j⟩ → i = j) ∧
        (∀ j : Fin (protoDarts (M.cellTypeOf cM)), ∃ i : Fin (protoDarts (A.cellTypeOf c)), f.toFun ⟨c, i⟩ = ⟨cM, j⟩)) := by
  have hA := a15_eq_a15Inf A hTp hSig; subst hA
  exact every_nonempty_connected_model_covered_by_a15Inf M hIso hMer hConn c0

/-- **Theorem 6 (Covering Homomorphism Uniqueness).** -/
theorem a15Inf_covering_hom_unique_p2 {C : Type} (M : CellCompleteFoam C) (A : CellCompleteFoam A15Cell)
    (hTp : A.cellTypeOf = a15CellTypeOf)
    (hSig : ∀ u : CellDart a15CellTypeOf, A.sigma (castDart hTp.symm u) = castDart hTp.symm (a15SigmaRaw u))
    (Φ Ψ : FoamHom A M) (hRoot : Φ.toFun (castDart hTp.symm a15Root) = Ψ.toFun (castDart hTp.symm a15Root)) :
    ∀ u : A.Dart, Φ.toFun u = Ψ.toFun u := by
  have hA := a15_eq_a15Inf A hTp hSig; subst hA
  have hRoot' : Φ.toFun (a15MkDart 0 0 0 a15RootFin) = Ψ.toFun (a15MkDart 0 0 0 a15RootFin) := by
    have heq : a15MkDart 0 0 0 a15RootFin = a15Root := by apply cellDart_ext <;> decide
    simpa [castDart, heq] using hRoot
  intro u
  exact (a15Inf_universal_covering_unique M Φ (Φ.toFun (a15MkDart 0 0 0 a15RootFin)) rfl u).trans
    (a15Inf_universal_covering_unique M Ψ (Φ.toFun (a15MkDart 0 0 0 a15RootFin)) hRoot'.symm u).symm

/-- **Theorem 7 (Sharpness of `MeridionalHexWaist`).** -/
theorem meridional_waist_sharpness_counterexample :
    ∃ M : CellCompleteFoam (Fin 8),
      (∀ c, M.cellTypeOf c = .Z14) ∧ DartConnected M ∧ M.IsolatedZ12 ∧ ¬ M.MeridionalHexWaist ∧
      (∀ d : M.Dart, (M.sigma d).1 ≠ d.1) ∧ (∀ c1 c2 : Fin 8, c1 ≠ c2 → sharedZ14Faces M c1 c2 = 2) := by
  refine ⟨pureZ14Foam8, fun _ => rfl, pureZ14Foam8_connected, ?_, ?_, ?_, pureZ14Foam8_shared_eq_2⟩
  · intro d h; cases h
  · intro hMer
    have hdeg1 : pureZ14Foam8.toSimpleFoamMap.dartDeg ⟨⟨0, by decide⟩, ⟨1, by decide⟩⟩ = 6 := by decide
    have hw := hMer ⟨⟨0, by decide⟩, ⟨1, by decide⟩⟩ hdeg1
    have hsig11 : lobell8T 11 = 224 := by decide
    have hmod : (pureZ14Foam8.sigma (pureZ14Foam8.tau ⟨⟨0, by decide⟩, ⟨1, by decide⟩⟩)).2.val = 8 := by
      change (lobell8T (0 * 72 + protoTau .Z14 1)) % 72 = 8
      have htau1 : protoTau .Z14 1 = 11 := by decide
      rw [htau1]; change lobell8T 11 % 72 = 8; rw [hsig11]
    have hweq : pureZ14Foam8.toSimpleFoamMap.waistClass (pureZ14Foam8.toSimpleFoamMap.waistDart ⟨⟨0, by decide⟩, ⟨1, by decide⟩⟩) = .wEq := by
      change waistClassOf .Z14 (pureZ14Foam8.sigma (pureZ14Foam8.tau ⟨⟨0, by decide⟩, ⟨1, by decide⟩⟩)).2.val = .wEq
      rw [hmod]; decide
    exact hw hweq
  · intro d hEq
    have h2d : d.2.val < 72 := d.2.isLt
    have hg : d.1.val * 72 + d.2.val < 576 := by have := d.1.isLt; omega
    have hne := (lobell8T_spec hg).2.2.2.2.2.2.2
    have hdiv : (d.1.val * 72 + d.2.val) / 72 = d.1.val := by omega
    rw [hdiv] at hne
    exact hne (congrArg Fin.val hEq).symm

end KelvinA15.A15UC
