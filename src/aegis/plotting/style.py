"""Shared axis styling."""


def _style_noir_axis(ax, major_length, major_width, minor_length, minor_width):
    ax.grid(False)
    ax.tick_params(direction="in", which="major", length=major_length, right=True, top=True, width=major_width)
    ax.tick_params(direction="in", which="minor", length=minor_length, right=True, top=True, width=minor_width)
    for side in ("top", "bottom", "left", "right"):
        ax.spines[side].set_linewidth(major_width)


def retro_noir(ax):
    """Inward ticks on all sides with heavier spines."""
    _style_noir_axis(ax, major_length=7, major_width=1.25, minor_length=4, minor_width=1.25)


def hist_noir(ax):
    _style_noir_axis(ax, major_length=5, major_width=1.5, minor_length=2, minor_width=1.1)


def minor_tick_format(x, pos):
    """Label minor log ticks at 2, 4, 6, 8 times powers of ten from 0.1 to 100."""
    if x in [i * 10 ** j for j in range(-1, 3) for i in range(2, 10, 2)]:
        return f"{x:g}"
    return ""
