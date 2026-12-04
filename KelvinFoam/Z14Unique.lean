module

public import KelvinFoam.Z13Unique

@[expose] public section

/-!
# Kernel-Checked Fullerene Uniqueness for `Z12(0,12,0)`, `(0,12,1)` Non-Existence, and `Z14(0,12,2)`

Zero external dependencies, zero `sorry`, zero `native_decide` (pure Lean 4 kernel `decide` only).
Reuses the planar rotation system, Weinberg canonicalizer, and triangulation validity predicates
from `KelvinFoam.Z13Unique`.
-/

namespace KelvinFoam

/-- Canonical Weinberg isomorphism code across ALL oriented darts of degree-`targetDeg` vertices
    (under both CCW and CW orientations). Two simple 3-connected planar triangulations with at least
    one vertex of degree `targetDeg` are isomorphic iff their `canonCodeAtDeg` codes coincide. -/
def canonCodeAtDeg (r : RotSys) (targetDeg : Nat) : List (List Nat) :=
  let n := r.size
  let cands :=
    (List.range n).foldl (fun acc u =>
      let nb := r.getD u []
      if nb.length == targetDeg then
        acc ++ (nb.map fun v => weinbergFrom r false u v) ++ (nb.map fun v => weinbergFrom r true u v)
      else acc) []
  match cands with
  | [] => []
  | c0 :: cs => cs.foldl (fun best c => if codeLt c best then c else best) c0

/-- Exact full automorphism group order (orientation-preserving + reversing) counted over all
    oriented darts leaving vertices of degree `targetDeg`. -/
def autCountAtDeg (r : RotSys) (targetDeg : Nat) : Nat :=
  let n := r.size
  let cands :=
    (List.range n).foldl (fun acc u =>
      let nb := r.getD u []
      if nb.length == targetDeg then
        acc ++ (nb.map fun v => weinbergFrom r false u v) ++ (nb.map fun v => weinbergFrom r true u v)
      else acc) []
  match cands with
  | [] => 0
  | refCode :: _ => cands.countP (fun c => c == refCode)

/-- Exact orientation-preserving automorphism group order counted over CCW darts leaving vertices
    of degree `targetDeg`. -/
def posAutCountAtDeg (r : RotSys) (targetDeg : Nat) : Nat :=
  let n := r.size
  let cands :=
    (List.range n).foldl (fun acc u =>
      let nb := r.getD u []
      if nb.length == targetDeg then
        acc ++ (nb.map fun v => weinbergFrom r false u v)
      else acc) []
  match cands with
  | [] => 0
  | refCode :: _ => cands.countP (fun c => c == refCode)

set_option maxRecDepth 8192 in
theorem z12_full_aut_order : autCountAtDeg Z12_dual 5 = 120 := by decide

set_option maxRecDepth 8192 in
theorem z12_pos_aut_order : posAutCountAtDeg Z12_dual 5 = 60 := by decide

set_option maxRecDepth 4096 in
theorem z14_full_aut_order : autCountAtDeg Z14_dual 6 = 24 := by decide

set_option maxRecDepth 4096 in
theorem z14_pos_aut_order : posAutCountAtDeg Z14_dual 6 = 12 := by decide

/-- Exhaustive disk-peeling enumerator for simple 3-connected fullerene dual triangulations
    (all vertex degrees in `{5, 6}`, zero degree-4 vertices) on `nVerts = 12 + nDeg6` vertices:
      - When `nDeg6 = 0` (`Z12`), roots at a 5-wheel (`0` of degree 5 with rim `[1..5]`).
      - When `nDeg6 ≥ 1` (`(0,12,1)` or `Z14`), roots at a 6-wheel (`0` of degree 6 with rim `[1..6]`).
    Returns `none` if any branch exhausts fuel, so `some [...]` certifies zero fuel exhaustion. -/
def enumerateFullereneCodes (nVerts nDeg6 : Nat) : Option (List (List (List Nat))) :=
  let rootDeg := if nDeg6 == 0 then 5 else 6
  let initRem6 := if nDeg6 == 0 then 0 else nDeg6 - 1
  let rec solve (fuel : Nat) (disks : List (List Nat)) (nextV : Nat)
      (curDeg maxDeg : List Nat) (rem6 : Nat)
      (edges : List (Nat × Nat)) (tris : List (Nat × Nat × Nat)) : Option (List (List (List Nat))) :=
    match fuel with
    | 0 => none
    | fuel' + 1 =>
      match disks with
      | [] =>
        if nextV != nVerts then some []
        else
          let checkRes := (List.range nVerts).foldl
            (fun (st : Bool × Nat) u =>
              let (ok, need6) := st
              if !ok then (false, need6)
              else
                let cd := curDeg.getD u 0
                let md := maxDeg.getD u 0
                if md > 0 then (cd == md, need6)
                else if cd == 5 then (true, need6)
                else if cd == 6 && need6 > 0 then (true, need6 - 1)
                else (false, need6))
            (true, rem6)
          if !checkRes.1 || checkRes.2 != 0 then some []
          else
            match buildRotFromTris nVerts tris with
            | none => some []
            | some r =>
              if validSimpleTriangulation r nVerts 0 (nVerts - nDeg6) nDeg6 then
                some [canonCodeAtDeg r rootDeg]
              else some []
      | B :: restDisks =>
        let m := B.length
        if m == 3 then
          match B with
          | [a, b, c] => solve fuel' restDisks nextV curDeg maxDeg rem6 edges ((a, b, c) :: tris)
          | _ => some []
        else if m < 3 then some []
        else
          let pickBest : Nat :=
            let rec scan (i bestI bestPri bestNeed : Nat) : List Nat → Nat
              | [] => bestI
              | u :: us =>
                let md := maxDeg.getD u 0
                let cd := curDeg.getD u 0
                let (pri, nd) := if md > 0 then (0, md - cd) else (1, 10 - cd)
                if pri < bestPri || (pri == bestPri && nd < bestNeed) then
                  scan (i + 1) i pri nd us
                else
                  scan (i + 1) bestI bestPri bestNeed us
            scan 0 0 2 999 B
          let u := B.getD pickBest 0
          let mdU := maxDeg.getD u 0
          let cdU := curDeg.getD u 0
          if mdU == 0 then
            let res5 :=
              if cdU <= 5 then
                solve fuel' disks nextV curDeg (listSet maxDeg u 5) rem6 edges tris
              else some []
            let res6 :=
              if rem6 > 0 && cdU <= 6 then
                solve fuel' disks nextV curDeg (listSet maxDeg u 6) (rem6 - 1) edges tris
              else some []
            optAppend res5 res6
          else if cdU > mdU then some []
          else
            let need := mdU - cdU
            let bRot := B.drop pickBest ++ B.take pickBest
            let vr := bRot.getD 1 0
            let vl := bRot.getD (m - 1) 0
            if need == 0 then
              let e := mkEdge vr vl
              let cdVr := curDeg.getD vr 0
              let mdVr := maxDeg.getD vr 0
              let cdVl := curDeg.getD vl 0
              let mdVl := maxDeg.getD vl 0
              if edges.contains e || (mdVr > 0 && cdVr + 1 > mdVr) || (mdVl > 0 && cdVl + 1 > mdVl) then some []
              else
                let cd' := listSet (listSet curDeg vr (cdVr + 1)) vl (cdVl + 1)
                let newB := bRot.drop 1
                solve fuel' (newB :: restDisks) nextV cd' maxDeg rem6 (e :: edges) ((u, vr, vl) :: tris)
            else
              let resNew :=
                if nextV < nVerts then
                  let w := nextV
                  let cdVr := curDeg.getD vr 0
                  let mdVr := maxDeg.getD vr 0
                  if (mdVr == 0 || cdVr + 1 <= mdVr) && (cdU + 1 <= mdU) then
                    let e1 := mkEdge u w
                    let e2 := mkEdge vr w
                    let cd' := listSet (listSet (listSet curDeg u (cdU + 1)) vr (cdVr + 1)) w 2
                    let newB := u :: w :: (bRot.drop 1)
                    solve fuel' (newB :: restDisks) (nextV + 1) cd' maxDeg rem6 (e1 :: e2 :: edges) ((u, vr, w) :: tris)
                  else some []
                else some []
              let resChord :=
                (List.range (m - 3)).foldl
                  (fun acc idx =>
                    let k := idx + 2
                    let w := bRot.getD k 0
                    let eu := mkEdge u w
                    let addVrw := k > 2
                    let evr := mkEdge vr w
                    if edges.contains eu || (addVrw && edges.contains evr) then acc
                    else
                      let cdVr := curDeg.getD vr 0
                      let mdVr := maxDeg.getD vr 0
                      let cdW := curDeg.getD w 0
                      let mdW := maxDeg.getD w 0
                      let dVr := if addVrw then 1 else 0
                      let dW := if addVrw then 2 else 1
                      if cdU + 1 > mdU
                          || (mdVr > 0 && cdVr + dVr > mdVr)
                          || (mdW > 0 && cdW + dW > mdW)
                          || (mdW == 0 && cdW + dW > 6) then acc
                      else
                        let cd' := listSet (listSet (listSet curDeg u (cdU + 1)) vr (cdVr + dVr)) w (cdW + dW)
                        let edges' := if addVrw then eu :: evr :: edges else eu :: edges
                        let d2 := u :: (bRot.drop k)
                        let newDisks :=
                          if addVrw then
                            let d1 := (bRot.drop 1).take k
                            d1 :: d2 :: restDisks
                          else
                            d2 :: restDisks
                        optAppend acc (solve fuel' newDisks nextV cd' maxDeg rem6 edges' ((u, vr, w) :: tris)))
                  (some [])
              optAppend resNew resChord
  if nDeg6 == 0 then
    let initTris := [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 1)]
    let initEdges := [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (2, 3), (3, 4), (4, 5), (1, 5)]
    let initCur := [5, 3, 3, 3, 3, 3] ++ List.replicate (nVerts - 6) 0
    let initMax := 5 :: List.replicate (nVerts - 1) 0
    match solve 40 [[1, 5, 4, 3, 2]] 6 initCur initMax 0 initEdges initTris with
    | none => none
    | some allCodes =>
      some (allCodes.foldl (fun acc c => if acc.contains c then acc else c :: acc) [])
  else
    let initTris := [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 5), (0, 5, 6), (0, 6, 1)]
    let initEdges :=
      [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (0, 6),
       (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (1, 6)]
    let initCur := [6, 3, 3, 3, 3, 3, 3] ++ List.replicate (nVerts - 7) 0
    let initMax := 6 :: List.replicate (nVerts - 1) 0
    match solve 48 [[1, 6, 5, 4, 3, 2]] 7 initCur initMax initRem6 initEdges initTris with
    | none => none
    | some allCodes =>
      some (allCodes.foldl (fun acc c => if acc.contains c then acc else c :: acc) [])

set_option maxRecDepth 8192 in
/-- Exhaustive 5-wheel disk-peeling for `(12v: 5^12)` terminates with zero fuel exhaustion
    and yields uniquely the canonical code of `Z12_dual` (icosahedron / dodecahedron). -/
theorem z12_disk_peeling_unique :
    enumerateFullereneCodes 12 0 = some [canonCodeAtDeg Z12_dual 5] := by
  decide

set_option maxRecDepth 8192 in
/-- Exhaustive 6-wheel disk-peeling for `(13v: 5^12, 6^1)` terminates with zero solutions
    (no `(0,12,1)` fullerene / 13-faced Frank-Kasper cell exists). -/
theorem no_fullerene_13v_512_61 :
    enumerateFullereneCodes 13 1 = some [] := by
  decide

set_option maxRecDepth 16384 in
/-- Exhaustive 6-wheel disk-peeling for `(14v: 5^12, 6^2)` terminates with zero fuel exhaustion
    and yields uniquely the canonical code of `Z14_dual` (Frank-Kasper hexagonal barrel / Lobell R(6)). -/
theorem z14_disk_peeling_unique :
    enumerateFullereneCodes 14 2 = some [canonCodeAtDeg Z14_dual 6] := by
  decide

end KelvinFoam
