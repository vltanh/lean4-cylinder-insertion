# A closest-foot pose excluded at clearance 0.7653

Suppose nine tangent lines have minimum distance at least \(a=7653/10000\). Normalize a closest pair of feet as in the [PR #4 anchor proof](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/foot-distance-kernel/README.md). The first frame is the identity and the second quaternion is proportional to \((1,b,c,e)\). Its pose cannot belong to the closed box
\[
 (b,c,e)\in [19,20]/64\ \times\ [5,6]/64\ \times\ [29,30]/64 .
\]
This is one of the eight children of \((9,2,14)/32\), a surviving width-\(1/32\) box of original cube 3. This exclusion applies to every sign pattern and allows parallel outsider axes.

**Proof.** The anchor foot dot is \((1+c^2-b^2-e^2)/(1+c^2+b^2+e^2)\). Its maximum on the box is \(1465/2667<287/500\). Since this is a closest pair, every other pair also has foot dot at most \(287/500\). The squared anchor distance \(4b^2e^2/((b^2+c^2)(1+e^2))\) increases with \(b,e\) and decreases with \(c\). Its minimum on the box is \(1214404/1959989>0.61\), again at that corner. Hence the native verifier’s anchor clearance threshold \(0.76536\) holds throughout this box. All outsider checks use \(a\).

Use PR #4's positive-type rotation kernel and reference measure from [the source certificate](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/foot-distance-kernel/anchored-moment/subcell-09-03-14.json). Write \(\Phi(g)\) for a unit feature vector of the kernel, \(\mu\) for the weighted mean of the reference features, \(P(g)=\langle\Phi(g),\mu\rangle\), and \(V=\|\mu\|^2\). Seven outside frames would obey
\[
0\le\left\|\sum_{i=1}^{7}\Phi(g_i)-7\mu\right\|^2
 =7+2\sum_{i<j}\langle\Phi(g_i),\Phi(g_j)\rangle-14\sum_iP(g_i)+49V .
\]
The pair-domain certificate bounds all 21 inner products above by \(C=-3106/25000\). On the displayed anchor box the two-chart certificate bounds all seven potentials below by \(f=3649/100000\). The reference norm check gives \(7+42C-98f+49V\le-88229/500000000\). This contradicts the squared-norm inequality.

For the new anchor box the pair-domain checks took 60,981 and 3,965 Bernstein boxes. The two outsider charts took 30,929 and 11,491 Bernstein boxes, respectively. These checks used the published lower bound \(109/200\) on the maximum foot dot. They cover the entire box, including its boundary. Only the lower corner and depth of the source certificate need to change.

The box has interior points satisfying the two-line constraints. At
\[
(b,c,e)=(19/64+10^{-6},\ 6/64-10^{-6},\ 29/64+10^{-6})
\]
the foot dot exceeds \(2197/4000\), and the squared skew distance \(4b^2e^2/((b^2+c^2)(1+e^2))\) exceeds \(61/100>2-\sqrt2\).

## Two uniform closest-foot bounds

At clearance \(7653/10000\), some two feet have dot product strictly greater than \(0.54926\). At clearance \(76536/100000\), some two feet have dot product strictly greater than \(0.54931\). The earlier bound at the first clearance was \(0.54925\). Use the unchanged positive Fourier blocks of the [global closest-foot certificate](https://github.com/vltanh/lean4-cylinder-insertion/blob/08197a02ce7462d86fb8f9ef2cba13d53373a5cc/research/foot-distance-kernel/close-54925.json). For each clearance the checker verifies \(K<-1/8\) whenever the foot dot is at most the indicated cutoff. If every pair obeyed that cutoff, the squared norm of the sum of all nine unit features would be less than \(9-72/8=0\). The three angular partitions take 3,827, 7,683 and 3,555 boxes for the first assertion, and 3,255, 4,151 and 2,081 for the second.

The second bound independently excludes the width-\(1/64\) box above at the octagonal clearance. It also excludes two disjoint closest-foot boxes, the width-\(1/128\) box with lower corner \((36,5,59)/128\) and the width-\(1/256\) box with lower corner \((75,6,116)/256\). On each of the three boxes the maximum possible foot dot is at the corner with the smallest \(b,e\) and the largest \(c\), and is strictly between the two new cutoffs. The width-\(1/32\) parents remain unresolved.

## Reproduction

Use Python with NumPy and SymPy, and a C++17 compiler. Supply a source checkout or extracted source archive of PR #4 at commit `08197a02ce7462d86fb8f9ef2cba13d53373a5cc`.

```sh
python3 research/generic-nine/check_closest_pose.py /path/to/pinned-pr4
```

The [replay](check_closest_pose.py) verifies the Git blob IDs of each dependency, both global closest-foot bounds (the first implies the lower bound used by the cover), the rational interior example and the seven-outsider certificate.
