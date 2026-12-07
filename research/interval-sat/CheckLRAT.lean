import Std.Tactic.BVDecide.LRAT

open Std.Sat Std.Tactic.BVDecide.LRAT

private def parseClause (variables : Nat) (line : String) : Except String (CNF.Clause Nat) := do
  let tokens := (line.splitOn " ").filter (· != "")
  if tokens.getLast? != some "0" then
    throw "Missing clause terminator"
  let literals ← tokens.dropLast.mapM fun token => do
    let some literal := token.toInt? | throw "Invalid DIMACS literal"
    if literal == 0 || literal.natAbs > variables then
      throw "DIMACS literal out of range"
    return (literal.natAbs - 1, literal > 0)
  return CNF.Clause.ofLiterals literals

private def parseDimacs (input : String) : Except String (CNF Nat) := do
  let lines := (input.splitOn "\n").filter (· != "")
  let header :: rest := lines | throw "Missing DIMACS header"
  let ["p", "cnf", variables, clauses] := header.splitOn " " | throw "Invalid DIMACS header"
  let some variables := variables.toNat? | throw "Invalid variable count"
  let some clauses := clauses.toNat? | throw "Invalid clause count"
  if rest.length != clauses then
    throw "DIMACS clause count mismatch"
  return ⟨(← rest.mapM (parseClause variables)).toArray⟩

def main (args : List String) : IO Unit := do
  let [cnfFile, lratFile] := args | throw (IO.userError "Expected a canonical DIMACS file and an LRAT proof")
  let text ← IO.FS.readFile cnfFile
  let cnf ← IO.ofExcept (parseDimacs text)
  let proof ← loadLRATProof lratFile
  if !check proof cnf then
    throw (IO.userError "The Lean LRAT checker rejected the proof")
  IO.println "The Lean LRAT checker verified unsatisfiability."
