"""Replay the numerical comparisons for the strengthened clearance gap."""

from fractions import Fraction as Q


def sine_upper(x):
    """Alternating-series upper bound on [0,1]."""
    assert 0 <= x <= 1
    return x - x**3 / 6 + x**5 / 120


def check_near_parallel():
    clearance = Q(153, 200)
    cap_sine = Q("0.081")
    radial_loss = Q(1, 300)
    assert (1 - radial_loss)**2 < 1 - cap_sine**2

    min_gap = Q("0.766")
    max_gap = Q("0.924")
    min_chord_squared = clearance**2 - 4 * cap_sine**2 - radial_loss**2
    assert (2 * sine_upper(min_gap / 2))**2 < min_chord_squared
    assert Q(44, 7) - 7 * min_gap < max_gap
    assert 2 * sine_upper(max_gap / 2) < Q("0.9")
    assert 1 - (max_gap / 2)**2 / 2 > Q("0.893")

    outsider_sine = Q(8, 15)
    assert 1 - outsider_sine**2 > Q("0.845")**2
    min_dot = (1 - radial_loss) * Q("0.845") * Q("0.893") - cap_sine * outsider_sine
    assert min_dot > 1 - clearance**2 / 2
    direction_chord = Q("0.082")
    assert 2 * cap_sine**2 / (2 - radial_loss) < direction_chord**2
    assert direction_chord / outsider_sine < Q("0.154")
    assert 1 - Q("0.154")**2 > Q("0.98")**2
    assert (1 + Q("0.98")) / 2 > Q("0.99")**2
    min_line_distance = clearance - radial_loss - 2 * direction_chord / (outsider_sine * Q("0.99"))
    assert min_line_distance > Q("0.45")
    assert 1 - Q("0.893") < Q("0.45")

    separated_pair = Q("0.139")
    pair_chord = Q("0.14")
    assert separated_pair**2 < Q(1, 2)
    assert 1 - separated_pair**2 > (1 - pair_chord**2 / 2)**2
    assert pair_chord**2 / 3 < cap_sine**2


def cosine_upper(x):
    """Alternating-series upper bound on [0,1]."""
    assert 0 <= x <= 1
    return 1 - x**2 / 2 + x**4 / 24


def check_band():
    clearance = Q("0.7653")
    for n, width, step, chord in [
        (9, Q(1, 5000), Q("0.032"), Q("0.7")),
        (8, Q(1, 10**8), Q("0.0003"), Q("0.765")),
    ]:
        assert (n - 1) * step < Q(1, 2)
        assert (clearance - 3*width)**2 - ((n - 1)*step)**2 > chord**2
        assert clearance - 8*width/step - 3*width > chord
    assert Q(44, 63) < Q("0.7")
    width = Q(1, 10**8)
    # d_* < .76537 by its quartic and monotonicity on [0,1].
    assert octagon_polynomial(Q("0.76537")) < 0
    assert Q("0.765") > Q("0.76537") - Q(1, 2000)
    gap_error = Q("0.007")
    max_chord = Q("0.773")
    assert Q("0.76537") + gap_error < max_chord
    marked_height = Q("0.76")
    assert marked_height / max_chord > cosine_upper(Q("0.2"))
    # Use 3.14 < pi < 22/7 throughout the midpoint comparisons.
    assert Q("0.4") + 7*gap_error < Q("3.14")/4
    assert Q("3.14")/4 - Q("0.2") - 7*gap_error > Q("0.53")
    assert max_chord * cosine_upper(Q("0.53")) + 3*width < Q("0.68")
    short_step = Q("1.6e-5")
    assert 8*width / (clearance - marked_height - 3*width) < short_step
    assert 7*short_step + Q(3, 2)*width < Q(1, 5000)
    assert 8*width / (clearance - Q("0.68")) < Q("1e-6")
    angle_error = Q("0.253")
    assert Q("0.2") + gap_error/2 + 7*gap_error < angle_error
    assert Q(22, 7)/8 + angle_error < Q("0.65")
    rounding = Q("3.1e-6")
    assert 3*Q("1e-6") + Q(3, 2)*width < rounding
    assert rounding * (1 + 4*5000) < Q("0.063")
    assert clearance - Q("0.063") > Q("0.70") > Q("0.65")
    assert max_chord < 2 * Q("0.70")


def octagon_polynomial(x):
    return x**4 - 4 * x**2 + 2


def check_combined_gap():
    gap = Q(8, 10**11)
    band_width = Q(1, 10**8)
    cosine_lower = Q("0.922")
    separated_pair = Q("0.139")
    # cos(pi/8) = sqrt(2 + sqrt(2)) / 2.
    assert 0 < 4 * cosine_lower**2 - 2
    assert (4 * cosine_lower**2 - 2)**2 < 2
    assert 16 * gap / (separated_pair * cosine_lower) < band_width

    threshold = Q(127031, 165974)
    band_clearance = Q("0.7653")
    assert 0 < band_clearance < band_clearance + gap < threshold < threshold + gap < 1
    assert octagon_polynomial(threshold) > 0 > octagon_polynomial(threshold + gap)
    # The exact decision window lies strictly above this six-class threshold.
    assert octagon_polynomial(threshold) > Q(1, 2**100)
    assert 2*25 + 2*123 < 2**14
    assert 96**2 + 16**2 + 48**2 <= 2**14
    assert 2**4 * 2**14 * 10**25 < 2**128
    assert 25 * 20**25 * 128 < 2**122


if __name__ == "__main__":
    check_near_parallel()
    check_band()
    check_combined_gap()
    print("Verified near-parallel, band, and combined-gap comparisons.")
