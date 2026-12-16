import Lean
import RankTwoBSD
import RankTwoBSD.Examples

open Lean

#eval show MetaM Unit from do
  let env ← getEnv
  let allowed : List Name := [`propext, `Classical.choice, `Quot.sound]
  let mut checked : Nat := 0
  let mut bad : Array (Name × List Name) := #[]
  for (n, info) in env.constants.map₁.toList do
    let s := n.toString
    if (s.startsWith "RankTwoBSD.TameWitness." || s.startsWith "RankTwoBSD.SplitHeight.") &&
        !n.isInternal && !s.endsWith ".mk" && !s.endsWith ".rec" &&
        !s.endsWith ".recOn" && !s.endsWith ".casesOn" && !s.endsWith ".noConfusion" &&
        !s.endsWith ".noConfusionType" && !s.endsWith ".inj" && !s.endsWith ".injEq" &&
        !s.endsWith ".sizeOf_spec" && !s.endsWith ".below" && !s.endsWith ".brecOn" then
      match info with
      | .thmInfo _ | .defnInfo _ =>
        let axs ← Lean.collectAxioms n
        checked := checked + 1
        let extras := axs.toList.filter (fun a => !(a ∈ allowed))
        if !extras.isEmpty then
          bad := bad.push (n, extras)
      | _ => pure ()
  IO.println s!"COLLECT_AXIOMS_CHECKED={checked}"
  IO.println s!"COLLECT_AXIOMS_BAD={bad.size}"
  for (n, ex) in bad do
    IO.println s!"BAD: {n} -> {ex}"
  if !bad.isEmpty then
    throwError "Found disallowed axioms!"
