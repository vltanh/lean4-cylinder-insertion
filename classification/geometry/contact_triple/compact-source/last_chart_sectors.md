# An exhaustive three-observer sector

Choose two left observers U,V and a separate right observer X for the common equatorial interval of width W, 90°≤W≤105°. Order U and V so |g_U|≤|g_V|, and reflect in the horizontal plane to take b_U≤π/2. With the left endpoint at angle zero, the azimuth a_U of U's horizontal projection normal has the following complete exclusion.

| Farther left-observer normal sector | N=64 retained ordered pairs | N=128 retained ordered pairs | N=256 retained pairs |
|---|---:|---:|---:|
| 236.25°≤a_U≤247.5° | 3,878 | 436 | 0 |

There are 2,647,090 retained additional-cell assignments at N=64 and 4,921 at N=128. At N=256, 7,074 ordered child pairs are eligible, of which 4,771 have a pool of at least four mutually candidate exterior cells. Every one fails. The final result was obtained independently with and without a maximum-width gradient test. The plain check uses only the neutral pose-distance inequalities, the two left incidences and the third right incidence. It thus applies to any common width in this chart, including exactly 90°.

The N=128 implementation processes up to 64 children of an ordered root-cell pair together. Each pair is represented by one bit in a machine word. The fourth-clique test designates a right observer T, then tests every triangle among T's allowed neighbors, intersecting their masks of compatible root pairs. If the right-observer mask has lowest possible width bin j, every true left observer must permit j (left contact is fixed and the actual cap contains the whole smaller arc), as must all three remaining lines. The bitset optimization which skips a previously marked completion applies only when all three other vertices are already marked for every currently possible root pair and the completion itself is marked for all its root-pair bits. Grouped outputs are ordered by the parent pair key. Groups do not depend on any other key. The last level is repeated by sparse_plain.cpp, which computes the original geometric quantities on demand.

~~~sh
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp extreme.cpp -lgmpxx -lgmp -o extreme
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp group3.cpp -lgmpxx -lgmp -o group3
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp sparse_plain.cpp -lgmpxx -lgmp -o sparse_plain
OMP_NUM_THREADS=3 ./extreme 64 0 ex64_0_third.dat third
python az_slice.py ex64_0_third.dat sector64_42_43.dat 42 43
OMP_NUM_THREADS=3 ./group3 128 0 sector128_42_43.dat third sector64_42_43.dat
OMP_NUM_THREADS=2 ./sparse_plain 256 0 spsec256_42_43.dat third sector128_42_43.dat
~~~

The azimuth endpoint values use closed grid cells at all refinements. A point on the upper boundary can always be represented by a descendant cell on its lower side.
