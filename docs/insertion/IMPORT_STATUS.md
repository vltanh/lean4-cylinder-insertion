# Cylinder insertion research checkpoint

**Status: Partial — the unrestricted n=8 decision is open.**

The complete local repository was recovered at commit `ce912f9109da7e102ef6c5e5450994ab5226ca81` (33 commits, 3,987 tracked files). Its Git bundle is `lean4-cylinder-insertion.bundle` in the author's ChatGPT Library. SHA-256: `bfc842a2b88038f997f8f465af135a1899d2cdc76e22ebdf9cc26ea3e3065c13`.

This GitHub checkpoint is **not** a full import of that bundle. It records the case decisions and the exact finite reduction; the full historical proofs, certificate data and replay programs remain in the bundle until it is imported. The local ledger assembly and archived-file checks have been rerun, but this is not a fresh independent verification of every geometric certificate or a Lean kernel check.

## Target

For the eight-cylinder ring, determine whether nine lines tangent to the unit sphere can have all pairwise distances at least `sqrt(2 - sqrt(2))`. Equality qualifies. The associated cylinder radius is `sin(pi/8)/(1-sin(pi/8))`. See Matić, Radoičić and Spomer, [Insertion and expansion of cylinders around the unit ball](https://arxiv.org/abs/2610.13972).

| Parallel pairs | Remaining sign classes |
|---:|---:|
| 3 | 953 |
| 2 | 1,008 |
| 1 | 1,018 |
| 0 | 1,018 |
| **Total** | **3,997** |

The exhaustive reduction has 30 direction partitions and 1,024 chirality labels, or 30,720 ledger entries. The local ledger reports 26,723 exclusions. A rigorous contradiction for every remaining entry, combined with the existing valid exclusions and coverage proof, would prove impossibility at n=8 and complete the insertion yes/no classification for n>=3. A valid packing in any entry would instead disprove the n=8 impossibility conjecture.

The count of exclusions is not a measure of computational or mathematical difficulty remaining.

## Import the full local history

Download the bundle from the author's Library, and use the following commands on a machine with authenticated GitHub access. The checkpoint uses separate paths to preserve the original tree during import.

```sh
git clone -b main lean4-cylinder-insertion.bundle lean4-cylinder-insertion
cd lean4-cylinder-insertion
git remote set-url origin https://github.com/vltanh/lean4-cylinder-insertion.git
git fetch origin main
git merge --allow-unrelated-histories --no-edit origin/main
git push -u origin main
git push origin refs/tags/baseline
```

After import, run `python3 scripts/verify.py` and `python3 scripts/current_ledger.py --check`. Individual geometric replay instructions are in the imported proofs. Lean formalization remains pending.
