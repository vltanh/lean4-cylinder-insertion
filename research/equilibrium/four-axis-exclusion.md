# A positive complete four-axis support is impossible at the insertion level

Let four mutually nonparallel tangent lines to the unit sphere have equal pairwise clearance R in the insertion interval. Suppose positive weights on all six pairs alone form an equilibrium. We derive a contradiction. The argument includes every equality pattern among the reactions, speeds and signed density levels.

We use the affine force and tetrahedral reduction in the four-axis equilibrium supplement. Write p_i for the unit foot, u_i for a cooriented unit direction, f_i>0 for the radial reaction and W_i=v_i u_i, where v_i>0 and sum_i W_i=0. Every triple of W is independent. Choose the common direction reversal to arrange det(W_0,W_1,W_2)>0. On edge e=ij let n_ij be the unit normal directed toward line i and lambda_e>0 the weight. The signed density x_e satisfies lambda_e n_ij=x_e (W_i×W_j), and

    f_i p_i = W_i × sum_{j!=i} x_ij W_j,       sum_i f_i p_i=0.

By the previously proved density order and sign exclusions, it suffices to take the edges in increasing x order as 01,02,13,03,12,23. The first three are negative and the last three are positive. Ties are possible only between opposite edges 02 and 13 or between opposite edges 03 and 12. In particular each vertex has three distinct incident values.

## The six normals meet one line

Write q_ij=p_i+t_ij u_i for the closest point to j. The torque equation sum_j lambda_ij t_ij n_ij=0 and the unique dependence among the three W_i×W_j show that x_ij t_ij=k_i is independent of j. Each k_i is nonzero. Otherwise p_i is its closest point on all three edges. Then R²=2−2p_i·p_j−(p_i·u_j)² implies p_i·p_j>0 for all j!=i, contrary to sum_j f_j p_j=0.

Set w_i=k_i u_i and s_e=1/x_e, so q_ij=p_i+s_e w_i. Orthogonality of q_ij−q_ji to w_j gives

    x_ij p_i·w_j = |w_j|²−w_i·w_j.

Sum this identity for fixed i over j!=i with coefficients v_j/k_j. The left side vanishes because p_i is perpendicular to sum_j x_ij W_j. The diagonal on the right is zero and sum_j (v_j/k_j) w_j=0. Thus sum_j v_j k_j=0. Since the W give the unique dependence of the u_i, there exists a single z satisfying z·u_i=k_i for every i.

Now |w_j|²=z·w_j, so x_e p_i−(z−w_i) is perpendicular to both u_i and u_j. Thus q_ij−s_e z=b_ie n_ij for a real number b_ie. At the other endpoint b_je is defined using n_ji=−n_ij, so b_ie+b_je=R. All six common perpendiculars meet the line Z through the origin with direction z.

## The intersections on the two opposite edges are internal

Put c=(−1,−1,1,1). For all i!=j one has sign(sign(x_ij) p_i·u_j)=c_j. Indeed for distinct i,j,k,l,

    f_i p_i·W_j = (x_ik−x_il) det(W_i,W_k,W_j).

The determinant sign is the parity of (i,k,j,l). This evaluates all twelve entries directly from the stated order. Write beta_i=(p_i×u_i)·z. Dotting x_e b_ie n_ij=x_e p_i−(z−w_i) with p_i×u_i gives sign(b_ie)=sign(beta_i)c_j sign(x_e). None of the beta_i can vanish, since then all three q_ij on line i would be points s_e z for distinct s_e, making line i pass through the origin.

The condition b_ie+b_je=R>0 eliminates all assignments of the four beta signs except (+,+,+,+). The six endpoint sign pairs (in each case the smaller numbered endpoint first) are

| Edge | 01 | 02 | 03 | 12 | 13 | 23 |
|---|---|---|---|---|---|---|
| Signs of b | (+,+) | (−,+) | (+,−) | (+,−) | (−,+) | (+,+) |

The 16 sign checks are given in transversal_checks.py. They require no numerical estimates.

## The four remaining contacts force a cycle of strict inequalities

For each i put alpha_i=p_i·z, B_i=|z−w_i|², and

    F_i(s)=dist(s z,line_i)=sqrt(1−2 alpha_i s+B_i s²).

Since B_i=alpha_i²+beta_i², all B_i are positive and every F_i is positive and differentiable. At encounter s_e its value is |b_ie|. Because b_ie and b_je are strictly positive on 01 and 23, each endpoint there has F_i(s_e)<R<1. It follows that

    alpha_0,alpha_1<0<alpha_2,alpha_3,        rho_i=min_s F_i(s)<R.

The sign of alpha follows by expanding F_i(s_e)²<1, since s_01<0<s_23.

On each of the four cross edges denote by n the vertex whose alpha has the same sign as s_e and by f the other vertex. These are vertex labels in what follows. The sign table gives b_ne<0<b_fe, hence F_f(s_e)=F_n(s_e)+R. Their derivatives at s_e are equal. Indeed the gradient of distance from s z to line i is −sign(b_ie)n_ij at this point. The opposite endpoint has the opposite normal, and the two b have opposite signs.

Use the outward coordinate t=sign(s_e)s, so this encounter is at t=|s_e|>0. In this coordinate put A_i=1/sqrt(B_i) and C_i=sqrt(1−rho_i²)=|alpha_i|/sqrt(B_i). Each F_i is of the form

    F_i=sqrt(rho_i²+B_i(t−t_i)²),

and its center is t_n=C_n A_n>0 at the near vertex and t_f=−C_f A_f<0 at the far vertex. At the encounter their common derivative d is positive because t>t_f. It is strictly smaller than sqrt(B_f)=1/A_f because rho_f>0. The derivative formula gives t=t_i+d F_i/B_i, so

    C_n A_n+C_f A_f
      = d( F_f/B_f − F_n/B_n )
      = d [ (A_f²−A_n²)F_n + A_f² R ].

If B_f>=B_n, then A_f<=A_n and the right side is strictly less than A_f R. This forces C_n+C_f<R. But rho_n,rho_f<R implies C_n+C_f>2 sqrt(1−R²)>=R for R<=2/sqrt(5). The entire insertion interval has R<87/100<2/sqrt(5). Therefore B_f<B_n on every cross edge.

On 02,12,13,03, respectively, these strict inequalities are

    B_2 < B_0,     B_1 < B_2,     B_3 < B_1,     B_0 < B_3.

They are incompatible. This excludes the entire six-edge positive complete four-axis support for the nine-axis insertion problem. It does not exclude a contact graph merely for containing a copy of K4, since other positive weights can enter its four vertices.
