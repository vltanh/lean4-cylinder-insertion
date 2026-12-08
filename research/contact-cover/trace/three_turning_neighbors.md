# Three turning degree-two neighbors of a trivalent vertex are impossible

Let 153/200<=R<=87/100. Suppose a positive torque support in a packing of distinct sphere-tangent lines has a trivalent vertex A, with all three neighbors C_i of degree two and turning. Turning means the three directions associated with that degree-two vertex and its two neighbors are independent, so its closest point to either neighbor is its unit foot p_i. The three nonzero edge torques at A are parallel to the three directions u_i: an edge torque, up to sign, is p_i×n_i, with p_i and n_i both perpendicular to u_i. The torque is nonzero since R is strictly between 0 and 2. Torque balance at A puts these three directions in a plane. Write a for its unit normal.

Each p_i lies on the curve cut out on the unit sphere by the radius-R tube around A. The normal space of that curve at p_i is spanned by p_i and its tube normal n_i, which are independent because their cross product is nonzero. Its tangent direction is therefore u_i. Thus every p_i is a critical point of the function p -> a·p on the curve. Since all three directions u_i belong to a-perp and are pairwise nonparallel, the pairwise line distances among those three neighbors equal the absolute differences of their heights a·p_i. Three critical values must have consecutive gaps at least R.

Use coordinates along the foot of A, its binormal and its direction, in that order. Put K=sqrt(R(2−R)) and b=sqrt(2R+R²+K² cos²(theta)). The full tube trace has the regular parametrization

    P(theta) = (1−(R²+K² cos²(theta))/2, K sin(theta) b/2, K cos(theta)).

Indeed the sphere equation and tube equation give the first coordinate as 1−(R²+z²)/2 and y²=R²−(R²+z²)²/4. This proves coverage and the formulas. The derivative is

    P'=(K² cos(theta) sin(theta),
        K cos(theta)(b−K² sin²(theta)/b)/2,
        −K sin(theta)).

The following exhaustive check proves that no height function has three critical values with these gaps. The curve is invariant under independent reflections of its last two coordinates. Reversing the height function preserves the condition as well. These symmetries reduce to a nonnegative normal vector. Scale its largest component to one, splitting into three choices, and place the two remaining components in the closed unit square. Unnormalized heights must then differ by at least R times the norm of this vector.

The checker divides the radius interval into eight parts and each component of that unit square into sixteen. For each of these 6,144 boxes it subdivides the quarter-circle using v in [0,1] into 64 equal intervals. The monotone rational functions cos(theta)=(1−v²)/(1+v²) and sin(theta)=2v/(1+v²), with both independent signs, cover the full circle. Every arithmetic operation on P, P', and the normal has outward integer interval bounds with scale 1,000,000. Square roots use integer bisection. Every box with derivative dot product of fixed strict sign is discarded. On the others, record the full projection interval. Let l,h be the outermost endpoints among these, and g the lower bound for R times the norm of the unnormalized normal. A triple requires h−l>=2g and some surviving potential middle height interval to meet [l+g,h−g]. These are necessary conditions even if multiple roots share a parameter cell. No pose box passes.

Run with a C++17 compiler. The default resolution suffices.

~~~sh
g++ -O2 -std=c++17 -Wall -Wextra check_trace_heights.cpp -o check_trace_heights
./check_trace_heights
~~~

The output is `tested 6144 unresolved 0`. The same check applies to any sphere-and-tube trace with three critical values required to have these gaps, regardless of how the candidate trace arises.
