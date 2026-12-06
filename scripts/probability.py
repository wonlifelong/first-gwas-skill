"""Shared association P parsing and multiple-test adjustment."""
from decimal import Decimal, InvalidOperation, localcontext


def parse_p(token):
    if str(token).strip().upper() in {"", ".", "NA", "NAN", "N/A"}:
        return None
    try:
        value = Decimal(str(token).strip())
    except InvalidOperation as error:
        raise ValueError(f"Invalid P value: {token!r}") from error
    if not value.is_finite() or not 0 <= value <= 1:
        raise ValueError(f"Invalid P value: {token!r}")
    return value


def threshold_p(token):
    value = parse_p(token)
    if value is None or value <= 0:
        raise ValueError("Threshold must be in (0, 1]")
    return value


def json_p(value):
    number = float(value)
    return number if number or not value else str(value)


def adjusted_p(values):
    """Return (Bonferroni, BH) pairs, in original order."""
    count = len(values)
    adjusted = [None] * count
    tail = Decimal(1)
    with localcontext() as context:
        context.prec = 40
        context.Emin = -999999999999999999
        for rank, index in enumerate(sorted(range(count), key=values.__getitem__, reverse=True), 1):
            product = values[index] * count
            tail = min(tail, product / (count - rank + 1))
            adjusted[index] = min(Decimal(1), product), tail
    return adjusted
