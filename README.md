# Cylinder insertion around a sphere

**The eight-ring insertion problem is open.** The question is whether nine lines tangent to the unit sphere can have all 36 pairwise distances at least \(d=2\sin(\pi/8)=\sqrt{2-\sqrt2}\). Equality counts. The regular octagon gives eight axes. The unrestricted certificate in this repository rules out ten, even at the smaller separation \(153/200\). At \(d\), the maximum is therefore either eight or nine. Matić, Radoičić and Spomer settled insertion for the other ring sizes. [Paper](https://arxiv.org/abs/2610.13972) · [Cardinality proof](research/rotation-kernel/proof.md)

## Case ledger

The new certificates exclude 57 sign classes with three parallel pairs and 6 with two parallel pairs. Each exclusion covers every assignment of the pairs and every compatible direction order. The live ledger combines the certificates with the original checkpoint. [Initial three-pair proof](research/three-doublet-hemispheres/README.md) · [Further three-pair exclusions](research/three-doublet-transfer/README.md) · [Two-pair proof](research/two-doublet-coverage/README.md) · [Original checkpoint](IMPORT_STATUS.md)

| Parallel pairs | Originally open | Newly excluded | Still open |
|---:|---:|---:|---:|
| 3 | 953 | 57 | 896 |
| 2 | 1,008 | 6 | 1,002 |
| 1 | 1,018 | 0 | 1,018 |
| 0 | 1,018 | 0 | 1,018 |
| **Total** | **3,997** | **63** | **3,934** |

A uniform random hemisphere gives a joint distribution on all common-normal signs. This forces the six transverse angle orders to agree on their shared probabilities. A separate consequence of the ten-axis bound is that any hypothetical nine-axis configuration has a perfect matching to its centrally inverted copy using pairs closer than \(153/200\). Coupling adjacent spherical triangles through their common side lengths supplies additional restrictions. Together with the joint projection bounds for split pairs, tests on shared subsets of directions exclude complete sign classes. [Shared side-length proof](research/direction-area/sine_metric.md) · [Certificate data](research/three-doublet-hemispheres/certificates.json)

## Further restrictions on a counterexample

* Among any four axes of distinct directions, one is less than 3/4 from the central inversion of another. Four antipodal pairs in distinct directions would otherwise form a packing at clearance 3/4, which the four-direction theorem excludes. This restriction applies in every remaining principal row. [Four-direction proof](research/four-antipodal/proof.md)

* Some pair of the nine directions has unoriented angle strictly below \(45^\circ\). In the three-doublet row, the two tangency feet of at least one doublet satisfy \(\lVert p+p'\rVert>1/100\). [Direction bound](research/rotation-kernel/proof.md) · [Doublet bound](research/rotation-kernel/wide.md)
* For every orientation of the nine directions into a common open hemisphere, their spherical convex hull has area greater than \(\pi/16\). A stronger inequality uses the hull areas of subsets with six through nine labels. [Area proof](research/direction-area/proof.md)
* Two anchors cannot share two neighbors whose contacts with both anchors occur at their tangency feet. A single anchor can have at most three such neighbors. In the all-distinct maximizer reduction, one can select a representative with at least **twelve contacts**. This eliminates all three previous eleven-contact possibilities. The regenerated cover has 732 spanning graphs with twelve through fifteen mandatory contacts. [Proof and replay](research/shared-contacts/proof.md)

In all-skew class 874, one rational angular assignment clears all 36 signed sine tests at separation 0.766, but three of its triangles force the impossible side ordering \(s_{01}<s_{12}<s_{15}<s_{01}\). Two parallel replacements also clear six retained outsiders by more than 0.805, which would produce a forbidden parallel triple if the assignment were realizable. [Replacement proof](research/direction-area/parallel_replacement.md) Class 874 is open. [Witness and check](research/direction-area/proof.md)

The unrestricted question requires either a packing of nine at \(d\) or an exhaustive exclusion of the remaining configurations. The contact-graph and direction restrictions have their own coverage statements. Their counts are separate from the 3,934 open cells in the principal ledger.

## Checking the results

From the repository root, with Python 3, NumPy, SymPy, a C++17 compiler and the Z3 shared library installed, run

```sh
python3 research/rotation-kernel/verify.py
python3 research/rotation-kernel/verify_wide.py
python3 research/four-antipodal/check_circuits.py
python3 research/four-antipodal/check_kernels.py
python3 research/direction-area/verify874.py
python3 research/three-doublet-hemispheres/replay.py --workers 4
python3 research/three-doublet-transfer/replay.py --workers 4
python3 research/two-doublet-coverage/replay.py --workers 4
python3 research/shared-contacts/replay.py
python3 checkpoint/live_ledger.py
```

The new proofs use integer or rational arithmetic, outward interval bounds, and exact rational-linear decisions by Z3. The historical exclusions are retained on the trust basis documented in the checkpoint. Lean kernel verification remains open. [Original roadmap](ROADMAP.md)
