# A signed clearance identity for each direction circuit

Fix four distinct generic directed groups with unit directions $u_i$. Choose one tangency foot $p_i$ in each group, let $m_i=p_i\times u_i$, and write $W_{ij}=m_i\cdot u_j+m_j\cdot u_i$. The Plücker sign of $W_{ij}$ is the grouped crossing sign, and $|W_{ij}|/\|u_i\times u_j\|$ is the axis distance. If $c_i$ is the alternating complementary direction determinant, the four directions satisfy $\sum_i c_i u_i=0$. Dot this equality with $\sum_i c_i m_i$. The diagonal terms vanish and the remaining six unordered terms give
\[
\sum_{i<j}c_ic_j W_{ij}=0 .
\]
Each choice of endpoints uses the same direction determinants, and choices agreeing at two groups share that pair's $W_{ij}$.

In the positive-margin generic reduction the normalized clearance exceeds $7653/10000$, so all signed edge terms are nonzero. Put $L_{ij}=-16\log_2\|u_i\times u_j\|$ and introduce $H_{ij}^{pq}=-16\log_2|W_{ij}^{pq}|$ for each pair of selected feet. The distance is at most two. Hence
\[
L_{ij}-16\le H_{ij}^{pq}\le L_{ij}+7,
\]
using $2^7(7653/10000)^{16}>1$. The signed distance equals the sum of sines of the two favorable angular heights. When both heights are at most $30^\circ$, the distance is at most one, which implies $H_{ij}^{pq}\ge L_{ij}$. When both are at least $30^\circ$ the reverse inequality holds.

The negative logarithm of each unsigned term in the circuit identity is the sum of the two complementary determinant logs and the corresponding pair log. The side sign is the product of their signs. If $x$ is a term with $k$ opposite-sign terms, at least one of those terms has magnitude at least $|x|/k$. In the log variables this yields a finite disjunction using only addition, order, and the integer upper bound $\lceil16\log_2 k\rceil$. When the opposite side contains a single term and the side of $x$ contains more than one, the opposite term is strictly larger than $|x|$. The determinant magnitudes are coupled to star angles by the existing [spherical sine rule](../direction-area/sine_metric.md). Generic rigid perturbations available after width normalization preserve the group widths and give precisely the determinant words checked by the catalogue.
