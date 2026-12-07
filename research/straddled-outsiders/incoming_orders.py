"""All equivalent direction words for the two-incoming interval certificates."""
from functools import lru_cache


@lru_cache(None)
def covered_words(mixed=False):
    from check_two_incoming import MIXED_ORDERS, ORDERS
    from restrictions import transforms

    covered = set()
    orders = MIXED_ORDERS if mixed else ORDERS
    for shape, words in orders.items():
        for positions, signs in transforms(shape, shape):
            reverse = (1 << len(positions)) - 1
            for word in words:
                result = signs ^ sum(((word >> source) & 1) << target
                                     for target, source in enumerate(positions))
                covered.add((shape, result))
                covered.add((shape, result ^ reverse))
    return covered
