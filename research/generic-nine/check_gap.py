"""Check the rational comparisons in the explicit nine-axis clearance gap."""

from fractions import Fraction as Q

# For 0 < x < 1, x < sqrt(2-sqrt(2)) iff (2-x^2)^2 > 2.
def compare_to_ring(x):
    assert 0 < x < 1
    difference = (2 - x*x)**2 - 2
    return (difference < 0) - (difference > 0)


def check():
    scale = 10**24
    gap = Q(1, scale)
    common = Q(765366864730179543456919, scale)
    geometric_threshold = Q(7653, 10000)
    ring_upper = Q(76537, 100000)
    relaxed = Q(153, 200)
    assert compare_to_ring(common) == -1 and compare_to_ring(common + gap) == 1
    assert geometric_threshold + gap < common and compare_to_ring(ring_upper) == 1
    assert relaxed < geometric_threshold

    # cos(pi/8) > 9/10, using cos(pi/8)^2=(2+sqrt(2))/4.
    assert (4 * Q(9, 10)**2 - 2)**2 < 2
    assert 8 * gap / Q(9, 10) < 9 * gap
    eight_band = Q(5, 10**12)
    assert 18 * gap / eight_band < eight_band
    assert Q(3, 2)**2 > 2
    eight_cluster = Q(1, 10**7)
    frame_error = Q(8, 10**7)
    assert Q(3, 2)*eight_band + 7*eight_cluster < frame_error
    eight_loss = 3*eight_band + max(14*eight_cluster, 8*eight_band/eight_cluster)
    octagon_error = Q(1, 2000)
    assert eight_loss < Q(401, 10**6)
    assert ring_upper - geometric_threshold + eight_loss < octagon_error

    midpoint_angle = Q(3, 20)
    assert midpoint_angle**2/2 - midpoint_angle**4/24 > 20*octagon_error
    assert 2*midpoint_angle + 98*octagon_error < Q(3, 4)
    assert Q(22, 7)/8 + midpoint_angle + 105*octagon_error < Q(3, 5)
    assert ring_upper + 14*octagon_error < Q(8, 10)

    nine_band = Q(3, 10**5)
    nine_cluster = Q(4, 1000)
    nine_loss = 3*nine_band + max(16*nine_cluster, 8*nine_band/nine_cluster)
    assert nine_loss == Q(6409, 100000)
    assert geometric_threshold - nine_loss > Q(44, 63)
    outsider_loss = frame_error + 4*frame_error/nine_band
    assert outsider_loss < Q(107, 1000)
    assert relaxed - outsider_loss > Q(658, 1000) > Q(3, 5)
    assert Q(8, 10) < 2*Q(658, 1000)


if __name__ == "__main__":
    check()
    print("Verified the common rational threshold and every numerical clearance margin.")
