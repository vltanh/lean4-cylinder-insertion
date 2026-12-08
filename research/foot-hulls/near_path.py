"""Rational comparisons used in the proof that very short chords form a linear forest."""
from fractions import Fraction as Q


def check():
    a, r = Q(7653, 10000), Q(383, 500)
    target_complement = 2 - a*a
    assert target_complement > 0 and target_complement**2 > 2
    assert 2 - r*r > 0 and (2-r*r)**2 < 2
    sine_sq_min = a*a * (1-a*a/4)
    assert sine_sq_min > Q(7, 10)**2
    assert r*r-a*a < sine_sq_min / 400
    assert (r*r-a*a)/2 < Q(1,1000)
    assert Q(1,1000) + Q(2,1000) + Q(1,10) < a
    assert Q(2,5) - Q(2,5)**3/6 > r/2
    assert 1-Q(2,9)**2 > Q(97,100)**2
    assert 7*Q(4,5)/Q(97,100) < 6
    assert 9*a*Q(97,100) > Q(44,7)
    assert 9*Q(4,5)/Q(97,100) < 12
    # For C8, arcsin(1/5)+arcsin(1/20) bounds the tilt of each line.
    # Its sine is <= 1/4, and its cosine is > (979/1000)*(998/1000)-1/100.
    assert Q(979,1000)**2 < 1-Q(1,5)**2
    assert Q(998,1000)**2 < 1-Q(1,20)**2
    cos_lower = Q(979,1000)*Q(998,1000) - Q(1,100)
    assert Q(1,4)/cos_lower < Q(13,50)
    assert Q(4,5)/(2*Q(97,100)) + Q(21,1000) + Q(6,5)*Q(13,50) < a
    print('Verified the path-cover bounds at clearance 7653/10000 and chord cutoff 383/500.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for replay.')
    check()
