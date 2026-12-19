import AnomalousE2Invariance
import Lean

open Lean in
run_cmd do
  let env ← getEnv
  let owned := env.constants.fold (fun acc n ci =>
    match env.getModuleIdxFor? n with
    | some idx =>
      let m := env.allImportedModuleNames[idx.toNat]!
      if (`AnomalousE2Invariance).isPrefixOf m then
        acc.push (m, n, ci)
      else acc
    | none => acc) (#[] : Array (Name × Name × ConstantInfo))
  if owned.isEmpty then throwError "no project declarations"
  for (m, n, ci) in owned.qsort (fun x y => Name.lt x.2.1 y.2.1) do
    if let .axiomInfo _ := ci then throwError "project axiom {n}"
    let deps ← collectAxioms n
    for a in deps do
      unless #[`propext, `Classical.choice, `Quot.sound].contains a do
        throwError "{n} uses {a}"
    if let .thmInfo _ := ci then
      IO.println s!"THM {m} {n} {deps}"
  IO.println s!"CHECKED {owned.size} project declarations"
