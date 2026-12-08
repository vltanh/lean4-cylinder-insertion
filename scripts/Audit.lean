module

public meta import Lean.Elab.Command
import all CylinderPacking
import all CylinderPacking.Asymptotic
import all CylinderPacking.CubeDigits
import all CylinderPacking.Defs
import all CylinderPacking.EightWitness
import all CylinderPacking.Endpoint
import all CylinderPacking.Iteration
import all CylinderPacking.Multiscale
import all Palomar.Solution

/-! Check the axiom dependencies of the library and the Solution. -/

open Lean Elab Command

elab "#audit" : command => do
  let env ← getEnv
  let allowed := [``propext, ``Classical.choice, ``Quot.sound]
  for name in env.header.moduleNames, data in env.header.moduleData do
    if (`CylinderPacking).isPrefixOf name || name == `Palomar.Solution then
      for decl in data.constNames do
        let axioms ← liftCoreM <| collectAxioms decl
        for axiomName in axioms do
          unless allowed.contains axiomName do
            logError m!"{decl} depends on {axiomName}"

#audit
