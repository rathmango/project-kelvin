/-
  Spec S8-A (G8-A) — Module 1: Pure-Lean-4 Certification of the Pure Cell Alphabet
  {Z12(0,12,0), Z13_iso_0(1,10,2), Z14(0,12,2)} & Internal Exhaustive Uniqueness of Z13_iso_0.

  Zero external dependencies, zero `sorry`, zero `native_decide` (pure kernel `decide` only!).
-/

namespace KelvinFoam

/-- A planar rotation system on `n` vertices `0 .. n-1`: cyclic neighbor lists `rot[u]`. -/
abbrev RotSys := Array (List Nat)

/-- Check that `xs` has no duplicate entries. -/
def noDup (xs : List Nat) : Bool :=
  match xs with
  | [] => true
  | x :: rest => !rest.contains x && noDup rest

/-- Degree of vertex `u` in `r`. -/
def vDeg (r : RotSys) (u : Nat) : Nat :=
  (r.getD u []).length

/-- Undirected adjacency check in `r`. -/
def isAdj (r : RotSys) (u v : Nat) : Bool :=
  (r.getD u []).contains v

/-- Index of `x` in `xs`, if present. -/
def indexOf? (xs : List Nat) (x : Nat) : Option Nat :=
  let rec go (i : Nat) : List Nat → Option Nat
    | [] => none
    | y :: rest => if y == x then some i else go (i + 1) rest
  go 0 xs

/-- In a CCW planar embedding, the dart following `(u -> v)` around the left face is `(v -> w)`
    where `w` immediately precedes `u` in `rot[v]`. -/
def nextDart (r : RotSys) (u v : Nat) : Option (Nat × Nat) :=
  let nb := r.getD v []
  let len := nb.length
  if len == 0 then none
  else
    match indexOf? nb u with
    | none => none
    | some idx =>
      let prevIdx := (idx + len - 1) % len
      match nb[prevIdx]? with
      | none => none
      | some w => some (v, w)

/-- Check that every directed edge `(u -> v)` closes a CCW triangle `(u -> v -> w -> u)` in 3 steps!
    For a simple connected graph on `n` vertices with `3n - 6` edges, having every dart lie on a
    3-cycle implies `F = 2E/3 = 2n - 4` and Euler characteristic `n - E + F = 2` (exact planar triangulation!). -/
def allDartsInTriangles (r : RotSys) : Bool :=
  let n := r.size
  (List.range n).all fun u =>
    (r.getD u []).all fun v =>
      match nextDart r u v with
      | none => false
      | some (v1, w) =>
        if v1 != v || w == u || w == v then false
        else
          match nextDart r v w with
          | none => false
          | some (w1, u2) =>
            if w1 != w || u2 != u then false
            else
              match nextDart r w u with
              | none => false
              | some (u3, v3) => u3 == u && v3 == v

/-- Check that removing vertices `a` and `b` leaves the remaining `n - 2` vertices connected (3-connectivity). -/
def connectedWithout2 (r : RotSys) (a b : Nat) : Bool :=
  let n := r.size
  let rem := (List.range n).filter fun x => x != a && x != b
  match rem with
  | [] => true
  | start :: _ =>
    let rec bfs (fuel : Nat) (visited : List Nat) (queue : List Nat) : List Nat :=
      match fuel, queue with
      | 0, _ => visited
      | _, [] => visited
      | fuel' + 1, cur :: qs =>
        let nbrs := (r.getD cur []).filter fun nxt =>
          nxt != a && nxt != b && !visited.contains nxt
        bfs fuel' (visited ++ nbrs) (qs ++ nbrs)
    (bfs (n * n) [start] [start]).length == n - 2

def is3Connected (r : RotSys) : Bool :=
  let n := r.size
  (List.range n).all fun a =>
    (List.range n).all fun b =>
      if a < b then connectedWithout2 r a b else true

/-- Full certification of a simple 3-connected planar triangulation on `n` vertices
    with exact counts `(n4, n5, n6)` of vertices of degree 4, 5, 6 (all other degrees 0). -/
def validSimpleTriangulation (r : RotSys) (n n4 n5 n6 : Nat) : Bool :=
  if r.size != n then false
  else
    let allSimple := (List.range n).all fun u =>
      let nb := r.getD u []
      noDup nb && !nb.contains u && nb.all fun v => v < n && isAdj r v u
    let totalDeg := (List.range n).foldl (fun acc u => acc + vDeg r u) 0
    let c4 := (List.range n).countP (fun u => vDeg r u == 4)
    let c5 := (List.range n).countP (fun u => vDeg r u == 5)
    let c6 := (List.range n).countP (fun u => vDeg r u == 6)
    let cOther := (List.range n).countP (fun u => let d := vDeg r u; d != 4 && d != 5 && d != 6)
    allSimple
      && totalDeg == 6 * n - 12
      && c4 == n4 && c5 == n5 && c6 == n6 && cOther == 0
      && allDartsInTriangles r
      && is3Connected r

/-- Check whether ANY two degree-6 vertices (hexagons in dual polyhedron) are adjacent. -/
def hasAdjacentHexagons (r : RotSys) : Bool :=
  let n := r.size
  (List.range n).any fun u =>
    vDeg r u == 6 && (r.getD u []).any fun v => vDeg r v == 6

/-- Cyclic degree sequence of the neighbors of the unique degree-4 vertex `q`. -/
def quadRingDegrees (r : RotSys) (q : Nat) : List Nat :=
  (r.getD q []).map (vDeg r)

/-- Exact planar triangulation duals of the three pure cell-alphabet polyhedra:
    1. `Z12_dual` (icosahedron, 12v, degrees 5^12)
    2. `Z13_iso_0` (unique (1,10,2) tridecahedron dual, 13v, degrees 4^1 5^10 6^2)
    3. `Z14_dual` (hexagonal barrel dual, 14v, degrees 5^12 6^2) -/
def Z12_dual : RotSys := #[
  [1,2,3,4,5],
  [0,5,10,6,2],
  [0,1,6,7,3],
  [0,2,7,8,4],
  [0,3,8,9,5],
  [0,4,9,10,1],
  [1,10,11,7,2],
  [2,6,11,8,3],
  [3,7,11,9,4],
  [4,8,11,10,5],
  [5,9,11,6,1],
  [6,10,9,8,7]
]

def Z13_iso_0 : RotSys := #[
  [1,2,3,4],
  [2,0,4,5,6],
  [0,1,6,10,9,3],
  [0,2,9,7,4],
  [0,3,7,8,5,1],
  [1,4,8,11,6],
  [1,5,11,10,2],
  [4,3,9,12,8],
  [4,7,12,11,5],
  [3,2,10,12,7],
  [2,6,11,12,9],
  [6,5,8,12,10],
  [8,7,9,10,11]
]

def Z14_dual : RotSys := #[
  [1,2,3,4,5,6],
  [0,6,12,7,2],
  [0,1,7,8,3],
  [0,2,8,9,4],
  [0,3,9,10,5],
  [0,4,10,11,6],
  [0,5,11,12,1],
  [1,12,13,8,2],
  [2,7,13,9,3],
  [3,8,13,10,4],
  [4,9,13,11,5],
  [5,10,13,12,6],
  [6,11,13,7,1],
  [7,12,11,10,9,8]
]

theorem z12_dual_valid : validSimpleTriangulation Z12_dual 12 0 12 0 = true := by decide
theorem z13_iso_0_valid : validSimpleTriangulation Z13_iso_0 13 1 10 2 = true := by decide
theorem z14_dual_valid : validSimpleTriangulation Z14_dual 14 0 12 2 = true := by decide

theorem z12_no_adj_hex : hasAdjacentHexagons Z12_dual = false := by decide
theorem z13_no_adj_hex : hasAdjacentHexagons Z13_iso_0 = false := by decide
theorem z14_no_adj_hex : hasAdjacentHexagons Z14_dual = false := by decide

theorem z13_iso_0_quad_ring : quadRingDegrees Z13_iso_0 0 = [5, 6, 5, 6] := by decide

/-- Pure structurally-recursive list lookup & update (reduces cleanly in the Lean 4 kernel!). -/
def listSet {α : Type} : List α → Nat → α → List α
  | [], _, _ => []
  | _ :: xs, 0, v => v :: xs
  | x :: xs, i + 1, v => x :: listSet xs i v

/-- Exact planar-map BFS Weinberg code starting from directed edge `(u0 -> v0)`
    under orientation `rev` (`false` = CCW, `true` = CW). Pure List-based for kernel `decide`! -/
def weinbergFrom (r : RotSys) (rev : Bool) (u0 v0 : Nat) : List (List Nat) :=
  let n := r.size
  let cyc (u : Nat) : List Nat :=
    let nb := r.getD u []
    if rev then nb.reverse else nb
  let rec go (fuel : Nat) (lbl : List Nat) (nextLbl : Nat) (queue : List (Nat × Nat))
      (acc : List (List Nat)) : List (List Nat) :=
    match fuel, queue with
    | 0, _ => acc.reverse
    | _, [] => acc.reverse
    | fuel' + 1, (u, ref) :: qs =>
      let nb := cyc u
      let idx := (indexOf? nb ref).getD 0
      let ordered := nb.drop idx ++ nb.take idx
      let (lbl', nextLbl', qs', rowRev) := ordered.foldl
        (fun (st : List Nat × Nat × List (Nat × Nat) × List Nat) w =>
          let (l, nl, q, rrow) := st
          let cur := l.getD w 0
          if cur == 0 then
            (listSet l w (nl + 1), nl + 1, q ++ [(w, u)], nl :: rrow)
          else
            (l, nl, q, (cur - 1) :: rrow))
        (lbl, nextLbl, qs, [])
      go fuel' lbl' nextLbl' qs' (rowRev.reverse :: acc)
  -- Store `label + 1` so `0` means unlabeled (avoids `Int` inside kernel reduction!)
  let initLbl := listSet (listSet (List.replicate n 0) u0 1) v0 2
  go (n + 2) initLbl 2 [(u0, v0)] []

/-- Lexicographic comparison on `List (List Nat)`. -/
def codeLt (a b : List (List Nat)) : Bool :=
  let rec listLt : List Nat → List Nat → Bool
    | [], _ :: _ => true
    | _ :: _, [] => false
    | [], [] => false
    | x :: xs, y :: ys => if x == y then listLt xs ys else x < y
  let rec go : List (List Nat) → List (List Nat) → Bool
    | [], _ :: _ => true
    | _ :: _, [] => false
    | [], [] => false
    | x :: xs, y :: ys => if x == y then go xs ys else listLt x y
  go a b

/-- Canonical isomorphism code over all directed edges incident to the unique degree-4 vertex `q`
    (since any isomorphism between `(4^1, ...)` triangulations MUST fix the unique degree-4 vertex `q`,
    minimizing over the 8 oriented darts at `q` is a complete isomorphism invariant!). -/
def canonCodeAtQuad (r : RotSys) (q : Nat) : List (List Nat) :=
  let nbrs := r.getD q []
  let cands :=
    (nbrs.map fun v => weinbergFrom r false q v) ++
    (nbrs.map fun v => weinbergFrom r true q v)
  match cands with
  | [] => []
  | c0 :: cs => cs.foldl (fun best c => if codeLt c best then c else best) c0

/-- Exact automorphism group order of `Z13_iso_0`: count oriented darts at unique quad vertex `0`
    yielding the identical Weinberg code as `(false, 0 -> 1)`. -/
def autCountAtQuad (r : RotSys) (q : Nat) : Nat :=
  let nbrs := r.getD q []
  match nbrs with
  | [] => 0
  | v0 :: _ =>
    let refCode := weinbergFrom r false q v0
    let cands :=
      (nbrs.map fun v => weinbergFrom r false q v) ++
      (nbrs.map fun v => weinbergFrom r true q v)
    cands.countP (fun c => c == refCode)

theorem z13_iso_0_aut_order : autCountAtQuad Z13_iso_0 0 = 4 := by decide

-- ---------------------------------------------------------------------------
-- Internal Pure-Lean-4 Exhaustive Disk-Peeling Enumeration (S8-L2, Zero `plantri` Trust!)
-- ---------------------------------------------------------------------------

/-- Canonical undirected edge pair `(min u v, max u v)`. -/
def mkEdge (u v : Nat) : Nat × Nat :=
  if u < v then (u, v) else (v, u)

/-- Build cyclic CCW neighbor lists from an explicit list of oriented triangles `(a, b, c)`
    on `n` vertices. Pure structurally recursive for kernel `decide`! -/
def buildRotFromTris (n : Nat) (tris : List (Nat × Nat × Nat)) : Option RotSys :=
  let buildVertex (u : Nat) : Option (List Nat) :=
    let pairs := tris.filterMap fun (a, b, c) =>
      if a == u then some (b, c)
      else if b == u then some (c, a)
      else if c == u then some (a, b)
      else none
    match pairs with
    | [] => none
    | (start, nxt0) :: _ =>
      let rec trace (fuel : Nat) (cur : Nat) (acc : List Nat) : Option (List Nat) :=
        match fuel with
        | 0 => none
        | fuel' + 1 =>
          if cur == start then
            if acc.length == pairs.length then some acc.reverse else none
          else
            match pairs.find? (fun p => p.1 == cur) with
            | none => none
            | some (_, nx) => trace fuel' nx (cur :: acc)
      trace (pairs.length + 1) nxt0 [start]
  let rec go : List Nat → List (List Nat) → Option (List (List Nat))
    | [], acc => some acc.reverse
    | u :: us, acc =>
      match buildVertex u with
      | none => none
      | some cyc => go us (cyc :: acc)
  match go (List.range n) [] with
  | none => none
  | some rows => some rows.toArray

/-- Helper: combine two `Option (List α)` results, propagating `none` (fuel exhaustion) strictly! -/
def optAppend {α : Type} : Option (List α) → Option (List α) → Option (List α)
  | some a, some b => some (a ++ b)
  | _, _ => none

/-- Exhaustive disk-peeling enumerator for ALL simple 3-connected planar triangulations on `nVerts`
    vertices with exact degree multiset `{4:1, 5:(nVerts - 1 - nDeg6), 6:nDeg6}` rooted at the
    unique degree-4 vertex `0` with 4-wheel `[1, 2, 3, 4]` (exterior disk boundary `[1, 4, 3, 2]`).
    Returns `none` if ANY branch ever exhausts `fuel`, so `some [...]` proves complete exploration! -/
def enumerateDeg4Codes (nVerts nDeg6 : Nat) : Option (List (List (List Nat))) :=
  let rec solve (fuel : Nat) (disks : List (List Nat)) (nextV : Nat)
      (curDeg maxDeg : List Nat) (rem6 : Nat)
      (edges : List (Nat × Nat)) (tris : List (Nat × Nat × Nat)) : Option (List (List (List Nat))) :=
    match fuel with
    | 0 => none  -- Explicit fuel-exhaustion sentinel!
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
              if validSimpleTriangulation r nVerts 1 (nVerts - 1 - nDeg6) nDeg6 then
                some [canonCodeAtQuad r 0]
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
  let initTris := [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1)]
  let initEdges := [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (1, 4)]
  let initCur := listSet (listSet (listSet (listSet (listSet (List.replicate nVerts 0) 0 4) 1 3) 2 3) 3 3) 4 3
  let initMax := listSet (List.replicate nVerts 0) 0 4
  match solve 40 [[1, 4, 3, 2]] 5 initCur initMax nDeg6 initEdges initTris with
  | none => none
  | some allCodes =>
    some (allCodes.foldl (fun acc c => if acc.contains c then acc else c :: acc) [])

/-- Pure-kernel Lean 4 theorems (NO `plantri` trust, NO `native_decide`, NO `sorry`, ZERO fuel exhaustion!):
    1. Exhaustive 4-wheel disk-peeling for `(13v: 4^1, 5^10, 6^2)` terminates with ZERO fuel exhaustion
       and finds ONLY `Z13_iso_0`!
    2. Zero `(12v: 4^1, 5^10, 6^1)` triangulations exist!
    3. Zero `(11v: 4^1, 5^10)` triangulations exist! -/
theorem z13_disk_peeling_unique :
    enumerateDeg4Codes 13 2 = some [canonCodeAtQuad Z13_iso_0 0] := by
  decide

theorem no_12v_41_510_61 :
    enumerateDeg4Codes 12 1 = some [] := by
  decide

theorem no_11v_41_510 :
    enumerateDeg4Codes 11 0 = some [] := by
  decide

end KelvinFoam
