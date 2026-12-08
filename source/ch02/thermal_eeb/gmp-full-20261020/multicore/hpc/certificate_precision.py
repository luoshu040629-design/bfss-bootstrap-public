"""Precision and round-trip formatting for large, cancelling certificate values."""
from decimal import Decimal
from pathlib import Path
import math


def decimal_digits(texts):
    exponent = significant = 0
    for text in texts:
        value = Decimal(str(text).replace('D', 'e').replace('d', 'e'))
        if not value.is_finite():
            raise ValueError('Nonfinite certificate entry')
        if value:
            exponent = max(exponent, value.adjusted())
            significant = max(significant, len(value.as_tuple().digits))
    return max(160, exponent+120, significant+20)


def bits_for_texts(texts):
    return math.ceil(decimal_digits(texts)*math.log2(10))


def precision_for_files(paths):
    def tokens():
        for path in paths:
            path = Path(path)
            if path.is_file():
                with path.open() as stream:
                    for line in stream:
                        yield from line.split()
    return decimal_digits(tokens())


def format_mpfr(value, bits):
    return format(value, '.'+str(math.ceil(bits*math.log10(2))+3)+'g')


def format_mpf(value):
    import mpmath as mp
    return mp.nstr(value, mp.mp.dps+8)
