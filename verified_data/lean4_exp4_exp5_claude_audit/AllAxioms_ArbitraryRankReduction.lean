import ArbitraryRankReduction
open Lean Elab Command in
#eval show CommandElabM Unit from do
  let env ← getEnv
  let std : List Name := [`propext, `Classical.choice, `Quot.sound]
  let mut nThm : Nat := 0
  let mut bad : Array (Name × Array Name) := #[]
  for (n, ci) in env.constants.toList do
    if (`ArbitraryRankReduction).isPrefixOf n then
      if let .thmInfo _ := ci then
        nThm := nThm + 1
        let axs ← liftCoreM <| Lean.collectAxioms n
        let extra := axs.filter (fun a => !std.contains a)
        unless extra.isEmpty do bad := bad.push (n, extra)
  logInfo m!"ArbitraryRankReduction: {nThm} theorems in namespace (helpers included); nonstandard-axiom theorems: {bad.size} {bad.toList}"
