# %%
"""The 4x4 basis-correlation page: one figure specification, three callers.

``FIG0@corrmat.py`` draws one method's ``C_ij(t)`` grid, and the two convergence
pages (``FIG2@pade_conv.py``, ``FIG6@bary_conv.py``) draw the *same* grid with one
curve per order or per moment depth.  The layout is therefore defined once, here,
and every caller imports it -- a copy would let them drift apart at the first
style change.

The page is the ``mkct.py`` basis grid, ``C_ij(t)`` for the four Liouville basis
elements, with the real part blue and the imaginary part red (the SI convention),
the reference matrix dashed black, and the element tag in the south-east corner of
every panel.

:func:`page` takes a **list** of ``(t, C, color, dash, label)`` series, so one
method is a one-element list and four depths is a four-element one.  A caller that
draws only the real part passes ``parts = ("re",)``.
"""
# %%
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from pltools import GridPlt

#: The Liouville basis of ``corrmat``: |0><0|, |0><1|, |1><0|, |1><1|.
BASIS = ("00", "01", "10", "11")
#: The SI draws Re blue and Im red, both solid; the reference is dashed black.
RE_COLOR, IM_COLOR = "C0", "C3"
REF_COLOR = "k"
#: Full-window ticks: five ticks (four intervals) from 0 to the output time.
NTICKS = 5
#: Common panel y-range (ticks at -1/0/1, limits a hair beyond).
YLIM = [-1, 1, 2]
#: Opacity of the imaginary part when both parts share one page.
IM_ALPHA = 0.45
#: Vertical clearance of a side panel's colour bar from its x-tick row, inches:
#: the 12 pt row itself (which also carries an inline ``m``) plus white space.
PANEL_TICK_ROW_IN = 0.22
PANEL_BAR_PAD_IN = 0.08


def _panels(axs, series, parts, ref, fade_imag, tf, xticks = None):
    """Draw ``C[:, i, j]`` into a 4x4 array of axes; returns the corner badges.

    The one place the panel style lives: ``page`` (a whole page) and
    ``convergence`` (the same grid beside an error panel) both call it, so the two
    cannot drift apart at a style change.

    ``xticks`` overrides the default five evenly spaced ticks, so a page can use
    the tick spacing of the dynamics figures (``GridPlt._xticks``).
    """
    n = len(BASIS)
    for item in series:
        C = item[1]
        if C.ndim != 3 or C.shape[1] != n or C.shape[2] != n:
            raise ValueError(
                "the correlation-matrix archive must hold (Nt, %d, %d) arrays; "
                "got %s." % (n, n, C.shape))
    xticks = (np.linspace(0.0, tf, NTICKS) if xticks is None
              else np.asarray(xticks, dtype = float))
    badges = []
    for i in range(n):
        for j in range(n):
            ax = axs[i, j]
            ax.set_box_aspect(1)
            si = len(series) == 1 and len(parts) == 2
            im_alpha = IM_ALPHA if fade_imag else 1.0
            for (t_s, C_s, color, ls, _label) in series:
                if "re" in parts:
                    ax.plot(t_s, C_s[:, i, j].real, ls = ls, lw = 1.2,
                            color = RE_COLOR if si else color)
                if "im" in parts:
                    ax.plot(t_s, C_s[:, i, j].imag, ls = ls, lw = 1.2,
                            alpha = im_alpha,
                            color = IM_COLOR if si else color)
            if ref is not None:
                t_ref, C_ref = ref
                if "re" in parts:
                    ax.plot(t_ref, C_ref[:, i, j].real, color = REF_COLOR,
                            ls = "--", lw = 1.2)
                if "im" in parts:
                    ax.plot(t_ref, C_ref[:, i, j].imag, color = REF_COLOR,
                            ls = "--", lw = 1.2,
                            alpha = IM_ALPHA if fade_imag else 1.0)
            # Same y-formatting as GridPlt._style_axes, but without its y=0
            # guide line (the matrix elements already oscillate about zero).
            ax.ticklabel_format(style = "sci", scilimits = (-2, 2),
                                axis = "y", useMathText = True)
            GridPlt._normalize(ax, YLIM)
            ax.set_xlim(0.0, tf)
            ax.set_xticks(xticks)
            GridPlt._anchor_end_xticks(ax, 0.0, tf)
            # Element tag in the south-east corner, in the Re/Im rounded box.
            txt = ax.text(0.96, 0.04, rf"$\mathcal{{C}}_{{{i},{j}}}(t)$",
                          transform = ax.transAxes, ha = "right", va = "bottom",
                          fontsize = 8, bbox = GridPlt.TAG_BBOX)
            badges.append((txt, ax, "SE"))
            ax.tick_params(labelsize = 8)
            if j > 0:
                # Only the left column carries y ticks (the scale is shared).
                ax.tick_params(axis = "y", left = False, labelleft = False)
            if i < n - 1:
                ax.tick_params(labelbottom = False, bottom = False)
    return badges


def page(case: str, series: list, tf: float, parts = ("re", "im"),
         ref = None, ref_label: str = "", tag: str = None, note: str = "",
         legend: bool = True, fade_imag: bool = False, xticks = None):
    """One 4x4 page of ``C[:, i, j]`` over any number of series.

    ``series`` is a list of ``(t, C, color, linestyle, label)``; ``C`` is
    ``(nt, 4, 4)`` on the basis grid and ``t`` its own axis (the caller passes one
    grid per pair of axes).  ``parts`` selects which of the real and imaginary
    parts are drawn -- the per-depth figure passes ``("re",)`` and ``("im",)`` on
    two pages, because four series of both parts is eight lines per panel.

    ``ref = (t_ref, C_ref)`` overlays the reference matrix in dashed black.
    ``tag`` replaces the page's case label (default: the upper-cased case).
    ``note`` is prepended to the key as a handle-less entry: it is where the
    *fixed* variable of a controlled comparison is stated, inside the figure.
    ``legend = False`` draws no key at all, for a figure whose key is its own
    legend-bar page (``pltools.GridPlt._legend_bar``), and then ``tag`` is the only
    thing the page carries on that line.

    ``fade_imag`` draws both parts on one page: the real part solid and the
    imaginary part in the same colour at ``IM_ALPHA``, so a controlled comparison
    needs one body page instead of two.  The convention (solid Re, faded Im) is not
    a label on the page -- it belongs in the caption.
    """
    n = len(BASIS)
    left, right, top, bottom, gap = 0.09, 0.93, 0.93, 0.10, 0.1
    cell = GridPlt.W * (right - left) / (n + (n - 1) * gap)
    height = cell * (n + (n - 1) * gap) / (top - bottom)
    fig, axs = plt.subplots(
        n, n, sharex = True, sharey = True,
        figsize = (GridPlt.W, height),
        gridspec_kw = {"left": left, "right": right, "top": top,
                       "bottom": bottom, "wspace": gap, "hspace": gap})
    axs = np.atleast_2d(axs)
    badges = _panels(axs, series, parts, ref, fade_imag, tf, xticks)
    GridPlt._align_corner_badges(fig, badges)
    # Page tag (case) on the left, the key centred on the same line.  When the
    # caller states a control in ``note``, the two would collide at this width, so
    # the tag joins the key as its first entry instead.
    if tag is not None or not legend:
        fig.text(0.09, 0.965, r"\ttfamily " + (tag or case.upper()),
                 fontsize = 12, ha = "left", va = "center")
    if not legend:
        fig.supxlabel("Time", y = 0.01, fontsize = 12)
        return fig
    handles, labels = [], []
    if len(series) == 1 and len(parts) == 2 and "re" in parts and "im" in parts:
        # One method: keep the SI identity (blue Re, red Im) rather than a key
        # per series, exactly as the single-method page has always read.
        handles += [Line2D([], [], color = RE_COLOR, lw = 1.2),
                    Line2D([], [], color = IM_COLOR, lw = 1.2)]
        labels += [r"$\Re$", r"$\Im$"]
    else:
        for (_t, _C, color, ls, label) in series:
            handles.append(Line2D([], [], color = color, ls = ls, lw = 1.2))
            labels.append(label)

    if ref is not None:
        handles.append(Line2D([], [], color = REF_COLOR, ls = "--", lw = 1.2))
        labels.append(ref_label)
    if note:
        handles.insert(0, Line2D([], [], color = "none", lw = 0))
        labels.insert(0, (tag + " \u00b7 " if tag else "") + note)
    fig.legend(handles, labels, loc = "center",
               bbox_to_anchor = (0.5, 0.965), ncol = len(labels),
               frameon = False, fontsize = 9, handlelength = 1.4,
               columnspacing = 1.2)
    fig.supxlabel("Time", y = 0.01, fontsize = 12)
    return fig

# %%


def convergence(case: str, series: list, tf: float, right, ref = None,
                ref_label: str = "", tag: str = None,
                parts = ("re", "im"), fade_imag: bool = False,
                panel_aspect: float | None = None, bar: bool = True,
                xticks = None):
    """The convergence page: the 4x4 grid on the left, an error panel on the right.

    The same grid as :func:`page` -- the same ``_panels`` -- squeezed into the left
    two thirds of a 16:9 body, with ``right(ax, cax)`` drawing the error panel in
    the remaining third.  The figure carries no key: the caller writes the 16:1
    legend bar as page 1 (``GridPlt._legend_bar``) and this as page 2, exactly as
    the per-method comparison figures do, so one bar serves both pages of the family.

    ``panel_aspect`` is the panel's data ``dy / dx``.  When given, the column is
    sized to it instead of to a flat share: the panel's **top** edge lands on the
    grid's top spine, its colour bar (thickness ``GridPlt.panel_bar_height``)
    sits flush with the grid's bottom spine, and the cells stay square, so the
    column has no dead space above or below.  ``cax`` is that bar's axes (``None``
    when ``bar`` is off), and the grid gives up whatever width the square needs.

    Returns ``(fig, handles, labels)``: the key for the bar, built in series order
    and with the reference last.
    """
    n = len(BASIS)
    fig = plt.figure(figsize = (GridPlt.W, GridPlt.H_BODY))
    left, rightm, top, bot = 0.055, 0.955, 0.92, 0.13
    if panel_aspect is None:
        outer = fig.add_gridspec(1, 2, width_ratios = [2.05, 1.0], wspace = 0.24,
                                 left = left, right = rightm, top = top,
                                 bottom = bot)
        sub = outer[0].subgridspec(n, n, wspace = 0.1, hspace = 0.1)
    else:
        # Reserve the column from the data aspect, then hand the grid the rest.
        cb_in = GridPlt.panel_bar_height(panel_aspect) if bar else 0.0
        # The gap clears the 12 pt x-tick row (and the inline ``m`` in it), then
        # keeps the bar that far again in white space.
        gap_in = PANEL_TICK_ROW_IN + PANEL_BAR_PAD_IN if bar else 0.0
        h_in = (top - bot) * fig.get_figheight() - cb_in - gap_in
        w_frac = h_in / panel_aspect / fig.get_figwidth()
        w_frac = min(w_frac, 0.50)
        sub = fig.add_gridspec(n, n, left = left,
                               right = rightm - w_frac - 0.035,
                               top = top, bottom = bot,
                               wspace = 0.1, hspace = 0.1)
    axs = np.empty((n, n), dtype = object)
    for i in range(n):
        for j in range(n):
            kw = {}
            if j > 0:
                kw["sharey"] = axs[i, 0]
            if i > 0:
                kw["sharex"] = axs[0, j]
            axs[i, j] = fig.add_subplot(sub[i, j], **kw)
    badges = _panels(axs, series, parts, ref, fade_imag, tf, xticks)
    GridPlt._align_corner_badges(fig, badges)
    if panel_aspect is None:
        right(fig.add_subplot(outer[1]), None)
    else:
        px0 = rightm - w_frac
        fh = fig.get_figheight()
        ax_panel = fig.add_axes([px0, bot + (cb_in + gap_in) / fh,
                                 w_frac, h_in / fh])
        cax = fig.add_axes([px0, bot, w_frac, cb_in / fh]) if bar else None
        right(ax_panel, cax)
    if tag is not None:
        fig.text(0.012, 0.962, r"\ttfamily " + (tag or case.upper()), fontsize = 11,
                 ha = "left", va = "center")
    fig.canvas.draw()
    x0 = axs[0, 0].get_position().x0
    x1 = axs[0, n - 1].get_position().x1
    fig.supxlabel("Time", x = 0.5 * (x0 + x1), y = 0.012, fontsize = 12)
    handles = [Line2D([], [], color = c, ls = ls, lw = 1.3)
               for (_t, _C, c, ls, _label) in series]
    labels = [label for (_t, _C, _c, _ls, label) in series]
    if ref is not None:
        handles.append(Line2D([], [], color = REF_COLOR, ls = "--", lw = 1.3))
        labels.append(ref_label)
    return fig, handles, labels

# %%
