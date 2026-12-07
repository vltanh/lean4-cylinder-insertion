# Four antipodal pairs at clearance 147/200

Four pairs of antipodal sphere-tangent lines in four distinct directions have minimum clearance strictly below $147/200=0.735$. Three antipodal doublets at this clearance therefore admit no seventh line of a fourth direction. Indeed, adjoining the negative of such a seventh line supplies four antipodal pairs at the same clearance.

Apply the [four-tournament reduction](proof.md) with $r=147/200$. A dependent direction triple would give three absolute common-normal projections in $[0,1]$, any two differing by at least $r$, impossible because $2r>1$. Thus the positive circuit weights exist. For tournaments 2 and 4 replace the quarter-circle tessellation by three and four equal rational parameter intervals, respectively, and impose winner minus loser at least $r$ times the corresponding circuit weight. Both rational linear-arithmetic checks return unsatisfiable.

For tournaments 0 and 5 use the same positive block matrices as in the original argument. Each edge now has the larger domain where the winner's absolute projection exceeds the loser's by at least $r$. Increase each of its six ordered-block polynomial caps by $42/1000$ in tournament 0 or by $35/1000$ in tournament 5. The exact Bernstein checks certify the new caps on their closed domains. The respective traces plus all six increased caps are $-306741/8750000$ and $-185323/35000000$. This contradicts positivity for both tournaments.

For nine original lines this implies that every four original axes of distinct directions contain a pair whose inverted separation is strictly less than $147/200$. For three doublets with feet $p_i,p_i'$ and an outsider in a fourth direction, at clearance $d$, at least one satisfies $\|p_i+p_i'\|>d-147/200$. Otherwise each of the six inverted pair distances for one line of each doublet and the outsider would meet $147/200$, by replacing the negative of one chosen doublet line by its parallel mate at that translation cost.

Run from this directory.

```sh
python3 separation_735.py
```
