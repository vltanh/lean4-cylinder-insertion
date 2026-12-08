# The common interval of six lines outside a parallel triple

Scale so that the nine axes touch the unit ball, and let δ = 2 sin(π/8). Take the direction of the three parallel axes as vertical. The split-triple certificate permits a representative triple with equatorial feet at 0°, 45°, 90°, with each external line segregating the three feet. For a nonvertical external line let its horizontal projected line be n·x=y, with n=(cos a,sin a) and y=cos g ≥0. The distance to a vertical axis with foot at angle θ is |y−cos(θ−a)|.

All three projections must be at most y−δ. The alternative would require both endpoints' projections to exceed or equal y+δ, although their smaller value is at most cos 45° < δ. For each outsider the permitted cap C is the closed circular arc cos(θ−a)≤y−δ. Its open complement has length at least 2 arccos(1−δ)>90°. Because both endpoints lie in C, this complementary arc cannot cut the open 90° interval between them: otherwise it would be confined to that interval. Hence the entire compact arc belongs to every C.

Let I be the connected component of the intersection of six such caps containing this compact arc. Rotating the entire configuration, give I the endpoints 0,W. Then 90°≤W<135°. If W≥135°, replacement by four vertical axes at 0°,45°,90°,135° and retention of any five outside axes contradict the certified exclusion of a parallel class of size at least four. Each endpoint of I belongs to the boundary of some cap. After translation to these normalized angular coordinates the fixed vertical triple can again be placed at 0°,45°,90°.

Choose an outsider U attaining the left endpoint. If another outsider V attains the right endpoint, designate the ordered pair (U,V). Interchanging left and right by reflection in the vertical bisector of I permits |g(U)|≤|g(V)|. Horizontal reflection permits b(U)≤π/2. For a single outsider furnishing both endpoints, choose it as U. At least two outsiders have separation strictly less than δ from the prospective fourth vertical foot at −45°. Otherwise remove the single blocking outsider (or any outsider if there are none) and add that vertical foot alongside the compact triple. The other five outsiders and four verticals contradict the same certified exclusion. Thus a second outsider V can always be chosen as a blocker at −45°. The vertical-bisector reflection preserves g and interchanges b with π−b; horizontal reflection interchanges both b with π−b and g with −g. These two symmetries leave the both-endpoint role invariant, so b(U)≤π/2 and g(U)≥0 can be imposed simultaneously while reselecting V after reflection.

The verifier partitions W into three 15° charts, each in 64 closed equal bins. A pose grid with N azimuth cells, N/2 phase cells and N/4 inclination cells covers every outsider. Every azimuth cell is subdivided into eight pieces only for the cap tests. In each piece an outward interval for cos g and for all projections is used. All outsiders must allow 0°,45°,90°,W on the same lower-projection side. Contact at 0° or W imposes equality with δ. A blocker at −45° has absolute difference at most the upper bound for δ. Lower/upper δ rational bounds 76536/100000 and 76537/100000 suffice for these tests; they follow by squaring against δ²=2−sqrt(2). At a left contact sin a≤0 (the projection decreases as θ enters the arc). Pair-distance conflicts between external axes use the conservative strict threshold 153/200. The strong verifier additionally uses the normalized sine-ratio interval test for outside directions near vertical, as in the original splitter analysis. Every true six-tuple induces, for some single W bin, a designated pair and a four-clique of cells compatible with that pair. Stored cores retain the ordered pair and all distinct cells participating in at least one such four-clique. Refinement inspects only their direct children, checking all six-axis pair inequalities anew.

## Completed charts

For W between 120° and 135°, the coarser inclusive program retained 375 pairs when the two endpoint contacts came from the same line, and 457 pairs when they came from different lines. At doubled resolution both cases had zero survivors.

~~~sh
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp contact.cpp -lgmpxx -lgmp -o contact
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp strongcontact.cpp -lgmpxx -lgmp -o strongcontact
for role in same different; do
  OMP_NUM_THREADS=1 ./contact 64 2 ct64_2_$role.dat $role
  OMP_NUM_THREADS=1 ./strongcontact 128 2 st128_2_$role.dat $role ct64_2_$role.dat
done
~~~

For W between 105° and 120°, the case in which one outsider attains both endpoints is also eliminated. The inclusive level-64 run retained 29,099 possible ordered pairs and 2,463,135 associated single cells. The level-128 run tested 203,993 nontrivial pair groups and retained none. In markcontact.cpp, each as-yet-unmarked potential singleton cell is held fixed while a compatible triple is sought among its neighbors. Finding one triangle marks all four vertices. This detects exactly the cells participating in the four-cliques.

~~~sh
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp markcontact.cpp -lgmpxx -lgmp -o markcontact
OMP_NUM_THREADS=1 ./contact 64 1 ct64_1_same.dat same
OMP_NUM_THREADS=2 ./markcontact 128 1 mk128_1_same.dat same ct64_1_same.dat
~~~

The different-observer case between 105° and 120° has zero survivors at level 128. quickcontact.cpp retains a putative right/left pair together with the lowest index among its jointly possible width bins. Any true observer must allow the arc all the way to the true width, so it allows every smaller width in the same chart, including the retained lower bin. Each additional vertex is tested against that bin before the unweighted four-clique search. At level 64, 43,239 ordered pairs retained 3,776,058 associated singleton cells. At level 128, 533,557 pair groups had at least four candidate singleton cells; none contained a four-clique. Together with the other checks, this leaves only W between 90° and 105°.

~~~sh
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp quickcontact.cpp -lgmpxx -lgmp -o quickcontact
OMP_NUM_THREADS=1 ./quickcontact 64 1 qc64_1_different.dat different
OMP_NUM_THREADS=4 ./quickcontact 128 1 qc128_1_different.dat different qc64_1_different.dat
~~~
