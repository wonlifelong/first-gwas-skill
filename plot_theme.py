"""Shared publication colors and typography, scoped to individual axes."""
from colorsys import hsv_to_rgb
import math

from matplotlib.colors import to_hex

THEME_VERSION = "1.0"
DEFAULT_DPI = 300
PRIMARY_TEAL = "#11766e"
PRIMARY_STEEL = "#35698f"
THRESHOLD_RED = "#9b3b39"
NEUTRAL_GRAY = "#666666"
MISSING_GRAY = "#CFCFCF"
FONT = "DejaVu Sans"
TITLE_SIZE = 13
LABEL_SIZE = 11
TICK_SIZE = 9
GENE_SIZE = 8

OKABE_ITO = ("#0072B2", "#E69F00", "#009E73", "#CC79A7",
             "#56B4E9", "#D55E00", "#C99700", "#000000")
# Mix light and dark hues from Tol-style qualitative schemes.
EXTENDED = ("#332288", "#CC6677", "#117733", "#88CCEE", "#882255",
            "#DDCC77", "#44AA99", "#AA4499", "#999933", "#6699CC",
            "#EE7733", "#AA3377", "#228833", "#BBBBBB", "#000000")


def p_heights(values, threshold=None):
    """Map Decimal P values to heights. A reported zero has no finite log."""
    heights = [-float(p.log10()) if p else None for p in values]
    top = max((y for y in heights if y is not None), default=0.)
    if threshold is not None:
        top = max(top, -math.log10(threshold))
    overflow = top + max(1., top * .05)
    return [overflow if y is None else y for y in heights]


def discrete_palette(count: int) -> tuple[str, ...]:
    """Return distinct colors, including for explicit larger sector limits."""
    if count < 0:
        raise ValueError("Group count must be nonnegative")
    if count <= 8:
        return OKABE_ITO[:count]
    if count <= 15:
        return EXTENDED[:count]
    # Keep larger plots usable without cycling the first fifteen colors.
    return tuple(to_hex(hsv_to_rgb((i * .61803398875) % 1, .73, .76))
                 for i in range(count))


def apply_publication_style(ax, *, grid=False):
    """Style a Cartesian axis without changing global Matplotlib defaults."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(.8)
    ax.tick_params(width=.8, labelsize=TICK_SIZE)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontfamily(FONT)
    for label in (ax.xaxis.label, ax.yaxis.label):
        label.set(fontfamily=FONT, fontsize=LABEL_SIZE)
    ax.title.set(fontfamily=FONT, fontsize=TITLE_SIZE, fontweight="semibold")
    ax.set_axisbelow(True)
    ax.grid(False)
    if grid:
        ax.grid(axis="y", linestyle="--", color=NEUTRAL_GRAY, linewidth=.6, alpha=.22)
