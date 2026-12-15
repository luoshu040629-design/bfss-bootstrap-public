"""Float scouts only; converting flint 0.8 fmpq requires its exact numerator pair."""
def rational_float(value):
    if hasattr(value, 'p'):
        return int(value.p)/int(value.q)
    return value.numerator/value.denominator
