module

public import KelvinFoam

@[expose] public section

/-!
# Proved Solution (`KelvinFoam` — Pure-Alphabet `Z13` Uniqueness Run & Halo Discharging)

This module re-exports the complete `sorry`-free, `native_decide`-free Lean 4 (`v4.36.0`)
proofs from `KelvinFoam.Z13Unique` and `KelvinFoam.Z13Halo` (constructive standard axioms
`[propext, Quot.sound]` only), discharging all 15 statements declared in `Challenge.lean`.
-/
