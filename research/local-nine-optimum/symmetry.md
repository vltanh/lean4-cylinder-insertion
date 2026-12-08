# The local maximum has exactly one nonidentity symmetry

The [isolated nine-axis packing](README.md) has a half-turn interchanging the pairs $(0,2),(1,7),(3,4),(5,6)$. The rotation axis passes through the tangency foot of line 8 and reverses that line's direction. This half-turn generates the full group of orthogonal transformations preserving the packing, including the test for orientation-reversing symmetries.

Let $\pi=(0\ 2)(1\ 7)(3\ 4)(5\ 6)$, and use the same quaternion frames, contact set $E$, squared clearance $s$, and weights $\lambda$ as in the [local maximum proof](README.md). Write $J=(0,0,1,0)$ for the quaternion representing a half-turn about $e_y$. Right multiplication by $J$ preserves a frame's foot and reverses its direction. Relabel the frames by $q_i\mapsto q_{\pi(i)}$ and multiply on the right by $J$ precisely for $i\in\{0,2,5,6,8\}$. Denote the resulting frames by $r_i$. Reanchor all frames by left multiplication by $Q=q_0\overline{r_0}$. This puts frame zero back at its designated rotation. Divide each other quaternion by its designated chart component. All quaternions here are homogeneous, and all divisions on the root enclosure are checked.

This change of coordinates is locally invertible. Relabeling is an involution, the reversal choices agree at both ends of each exchanged pair, and reanchoring chooses a representative modulo global rotation. Consequently the composition with itself recovers the original charts. Under the transformation the contact functions are permuted, and the weights transform by $\lambda'_e=\lambda_{\pi(e)}$. The contact equations and weight sum persist. Stationarity persists by the chain rule for the locally invertible chart change applied to the weighted sum of the contact functions.

The [replay](symmetry.py) first checks the original root and then encloses it in a ball of radius $2^{-96}$ by the same contraction argument. It evaluates the full relabeling and reanchoring map on this enclosure and checks that the resulting 46 coordinates lie in the original ball of radius $2^{-76}$ about the exact center. The transformed root must equal the original root by uniqueness. Thus the proper rotation represented by $Q$ realizes $\pi$ exactly.

Every orthogonal symmetry induces an automorphism of the graph of the 21 contacts, since the other distances strictly exceed the minimum. Exhausting the permutations gives four graph automorphisms. The squared distance of pair $(5,6)$ has a certified interval disjoint from the image interval under two of them. Only the identity and $\pi$ remain. The foot of line zero is $e_y$, and a nonzero $xz$ minor for feet 1 and 2 certifies that these three feet span space. A symmetry fixing every label fixes all three feet and is the identity. The action on labels is therefore faithful. In particular $Q$ has order two. Its fixed foot on line 8 determines the asserted rotation axis.

Run from the repository root with assertions enabled.

```sh
python3 research/local-nine-optimum/symmetry.py
```
