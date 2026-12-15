import numpy as np
from fsutils import parse_xlims, parse_xlims_plot  # re-exported: the figure scripts import them here
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FuncFormatter, ScalarFormatter
from typing import TypeAlias
matplotlib.rcParams.update({
    "font.size": 15, "text.usetex": True,
    "text.latex.preamble": r'''\usepackage{physics3}
                               \usephxmodu{ab.braket, operator}
                               \usepackage[mono = false]{libertine}
                               \usepackage{libertinust1math}''',
    "lines.solid_capstyle":  "round",
    "lines.dash_capstyle":   "round",
    # A round dash cap protrudes lw/2 at each dash end, shortening every
    # visible gap by one linewidth.  The dash patterns are linewidth-scaled
    # (``lines.scale_dashes``), so widen each gap by one unit: the visible gap
    # then equals the butt-cap one while the round caps are kept.
    "lines.dashed_pattern":  [3.7, 2.6],
    "lines.dotted_pattern":  [1.0, 2.65],
    "lines.dashdot_pattern": [6.4, 2.6, 1.0, 2.6],
    "axes.formatter.use_mathtext": True,
    # every legend: transparent interior, a visible frame line.  Set here so
    # that hand-rolled legends in the drivers inherit the same look as the
    # ``_legend_bar`` pages instead of each one choosing its own.
    "legend.frameon": True,
    "legend.facecolor": "none",
    "legend.edgecolor": "0.5",
    "savefig.transparent": True,
})
PlotLine: TypeAlias = (
    tuple[np.ndarray, np.ndarray, str, str, float, float, str]
  | tuple[np.ndarray, np.ndarray, str, str, float, float, list[float], str]
)
LogLine: TypeAlias = (
    tuple[np.ndarray, np.ndarray, str, str, float, str, float, str]
)


class GridPlt:
    # Side labels are pinned by their baseline this many points from the spine.
    # Baseline pinning is glyph-independent, so a descender (e.g. the tail of a
    # subscript ``y``) cannot shift the label the way extent-based alignment
    # does; matplotlib's automatic label placement is bypassed entirely.
    LABEL_BASE_PT = 10.3

    #: Colour-bar thickness (inches) of a side matrix panel: a square matrix
    #: (data aspect 1) takes the thickest bar, an elongated one the thinnest.
    BAR_IN_MIN = 0.1
    BAR_IN_MAX = 0.2
    # The 2-column page grid: margins and gaps every body page uses.
    # The 2-column page grid: the margins and gaps the majority of the pages
    # already used (11 pt above, 35 below on the 291.6 pt body), so a page that
    # needs a special grid overrides this dict rather than inventing four new
    # numbers.
    #: One gap everywhere, half of matplotlib's own default, so a page never
    #: writes its own: the panels of a 2-, 3- or 4-column grid are separated by
    #: the same *fraction* of a panel.
    GAP = 0.5 * matplotlib.rcParamsDefault["figure.subplot.wspace"]
    #: Four equal margins: the grid keeps its 0.84 x 0.84 span on the 16:9 page,
    #: so the frame's distance to the paper edge is the same above and below.
    #: The label-free body page: the grid keeps its 0.84 x 0.84 span and the
    #: leftover vertical 0.16 is split 1 : 4, so the top margin is a quarter of
    #: the bottom (9.3 against 37.3 pt on the 291.6 pt page).
    #: (``top`` is the coordinate of the frame's top edge, so the top *margin*
    #: is 1 - top = 0.032, a quarter of the bottom margin 0.064.  The horizontal
    #: margins stay at 0.08, the value every page has always used.)
    GRID_KW = dict(left = 0.08, right = 0.92, top = 0.968, bottom = 0.064,
                   wspace = GAP, hspace = GAP)
    #: A page that keeps a bottom label needs the label's room: the tick numbers
    #: reach 15.8 pt below the frame and the label sits under them, so this keeps
    #: the margins those pages have always had.
    GRID_KW_LABEL = dict(left = 0.08, right = 0.92, top = 0.92, bottom = 0.12,
                         wspace = GAP, hspace = GAP)
    #: The square matrix page: equal margins on all four sides, so with the
    #: height derived from the cell size the page and every cell come out square.
    GRID_KW_SQUARE = dict(left = 0.032, right = 0.968, top = 0.968,
                          bottom = 0.032, wspace = GAP, hspace = GAP)
    # Every bottom label: one size, and a baseline a fixed distance above the
    # page edge (not a fraction of the page, and not an offset from the ticks),
    # so the label sits at the same height on every page and two labels on one
    # page share a baseline.
    BOTTOM_LABEL_SIZE = 12
    BOTTOM_LABEL_EDGE = 6.9
    #: Gap between the paper edge and the lowest tick ink, and the tick row's
    #: depth as a multiple of the tick font: ``bottom_pt = 1.44 * fs + gap``
    #: reproduces 18.7 pt at 12 pt and gives 24.4 pt at 16 pt, so the visible
    #: gap is the same whatever the page's font size or height.
    BOTTOM_GAP_PT = 1.4
    # Figure width/heights (in): the 16:1 legend bar and the 16:9 bodies.
    # H_LEGEND (16:10) is kept for any caller that still asks for it; the
    # kernel page used to, until its legend had to fit inside the sheet.
    W        = 7.2
    H_BAR    = W / 16
    H_BODY   = 9  * W / 16
    H_LEGEND = 10 * W / 16
    # Shared style for the small rounded tags (Re/Im and table frames).
    TAG_BBOX = dict(boxstyle = "round, pad = .20",
                    facecolor = "gray", alpha = .25)
    # Colour-bar span of the error matrix, in decades of the mean error (%).
    ERROR_DECADES = 3.0

    @staticmethod
    def _error_matrix(rows):
        """Dense ``[n, m]`` error array (%) and its ``m``/``n`` maxima.

        ``rows`` are the scan records (``m``, ``n``, ``E`` in percent).
        """
        mmax = max(r["m"] for r in rows)
        nmax = max(r["n"] for r in rows)
        Er = np.full((nmax + 1, mmax + 1), np.nan)
        for r in rows:
            if np.isfinite(r["E"]):
                Er[r["n"], r["m"]] = r["E"]
        return Er, mmax, nmax

    @staticmethod
    def log_range(rows) -> tuple[float, float]:
        """Colour limits ``(vmin, vmax)`` for the ``log10`` error (%).

        The window starts at the smallest finite error and spans
        ``ERROR_DECADES`` decades; larger (divergent) errors saturate at the
        top of the scale.
        """
        vals = [np.log10(r["E"]) for r in rows
                if np.isfinite(r["E"]) and r["E"] > 0]
        vmin = float(min(vals))
        return vmin, vmin + GridPlt.ERROR_DECADES

    @staticmethod
    def panel_bar_height(aspect: float) -> float:
        """Colour-bar thickness (inches) for a side matrix of data ``aspect``.

        ``aspect`` is the matrix's ``dy / dx``; thickness follows the
        *squareness* ``min(aspect, 1 / aspect)``, so a 1:1 matrix takes the
        thickest bar (``BAR_IN_MAX``) and an elongated one the thinnest
        (``BAR_IN_MIN``), spending the panel's slack where it is free.
        """
        squareness = min(aspect, 1.0 / aspect)
        return GridPlt.BAR_IN_MIN + (GridPlt.BAR_IN_MAX - GridPlt.BAR_IN_MIN) * squareness

    @staticmethod
    def matrix_panel(ax, rows, vmin: float, vmax: float,
                     marks = (), xmax: float | None = None):
        """Draw the ``E(m, n)`` matrix on ``ax`` (the axes are the two orders).

        The best pair is starred (sized to the grid cell) and each pair in
        ``marks`` (other than the best) is ringed; returns the mappable for a
        shared colour bar.  ``xmax`` overrides the right x-limit (to crop
        saturated columns).
        """
        Er, mmax, nmax = GridPlt._error_matrix(rows)
        Z = np.clip(np.log10(Er), vmin, vmax)
        pcm = ax.pcolormesh(np.arange(mmax + 2) - 0.5, np.arange(nmax + 2) - 0.5,
                            Z, cmap = "viridis", vmin = vmin, vmax = vmax,
                            shading = "flat")
        # Admissible orders have m, n >= 2; crop the empty 0/1 columns and mark
        # only the end orders (2 and the maximum).
        xhi = xmax if xmax is not None else mmax + 0.5
        ax.set_xlim(1.5, xhi)
        ax.set_ylim(1.5, nmax + 0.5)
        ax.set_xticks([2, xhi - 0.5])
        ax.set_yticks([2, nmax])
        best = min((r for r in rows if np.isfinite(r["E"])), key = lambda r: r["E"])
        # Star sized to the grid cell (one data unit in x/y, in points); with a
        # fixed aspect this is the smaller dimension of the cell.
        p0 = ax.transData.transform((0.5, 0.5))
        ux = abs(ax.transData.transform((1.5, 0.5))[0] - p0[0])
        uy = abs(ax.transData.transform((0.5, 1.5))[1] - p0[1])
        ms = 0.9 * min(ux, uy) * 72.0 / ax.figure.dpi
        ax.plot(best["m"], best["n"], marker = "*", ms = ms,
                mfc = plt.cm.viridis(1.0), mec = "none")
        for (m, n) in marks:
            if (m, n) != (best["m"], best["n"]):
                ax.plot(m, n, marker = "o", ms = 9, mfc = "none", mec = "white",
                        mew = 1.6)
        return pcm

    @staticmethod
    def round_box(ax, xy, width, height, rounding_size: float = 0.015,
                  transform = None, **kwargs):
        """Rounded box whose corners are circles, not ellipses.

        ``rounding_size`` is measured in x-units of ``transform`` (the axes
        fractions by default); ``mutation_aspect`` corrects the y corners for
        the display aspect ratio, so the radius is the same in both directions
        at any position of the axes (data or axes coordinates).
        """
        t = transform if transform is not None else ax.transAxes
        o = t.transform((0.0, 0.0))
        sx = float(np.hypot(*(t.transform((1.0, 0.0)) - o)))
        sy = float(np.hypot(*(t.transform((0.0, 1.0)) - o)))
        patch = FancyBboxPatch(
            xy, width, height,
            boxstyle = f"round,pad=0,rounding_size={rounding_size}",
            mutation_aspect = sx / sy,
            transform = t, **kwargs)
        ax.add_patch(patch)
        return patch

    @staticmethod
    def _bottom_frac(fig, fontsize: float | None = None) -> float:
        """The bottom margin as a page fraction: the tick row plus the fixed gap."""
        fs = plt.rcParams["font.size"] if fontsize is None else fontsize
        # Measured: the tick row is 17.3 pt deep at 12 pt and 17.8 pt at 16 pt --
        # tick length and pad dominate, the digits add only a fraction of the
        # size -- so the depth grows by 0.13 pt per point of font, not linearly.
        depth = 17.3 + 0.13 * (fs - 12)
        return (depth + GridPlt.BOTTOM_GAP_PT) / \
            (fig.get_size_inches()[1] * 72)

    @staticmethod
    def _grid_kw(fig, ncol: int, nrow: int, labelled: bool = False,
                 **overrides) -> dict:
        """gridspec_kw whose gaps are the same *width in points* on every page.

        ``GAP`` is a fraction of a reference panel -- a third of the usable
        width for a column, a half of the usable height for a row -- so a
        2-, 3- or 4-column page is separated by the same distance instead of
        the same fraction of a differently sized panel.
        """
        d = GridPlt.GRID_KW_LABEL if labelled else GridPlt.GRID_KW
        w_pt = fig.get_size_inches()[0] * 72
        h_pt = fig.get_size_inches()[1] * 72
        usable_w = (d["right"] - d["left"]) * w_pt
        usable_h = (d["top"] - d["bottom"]) * h_pt
        gap_w = GridPlt.GAP * usable_w / 3.0
        gap_h = GridPlt.GAP * usable_h / 2.0
        wspace = gap_w * ncol / (usable_w - (ncol - 1) * gap_w)
        hspace = gap_h * nrow / (usable_h - (nrow - 1) * gap_h)
        return {**d, "wspace": wspace, "hspace": hspace, **overrides}

    @staticmethod
    def _new_grid(gridspec_kw: dict | None = None, figsize = None, nrow: int = 2,
                  share_x = "col", share_y = "row", labelled: bool = False):
        """The family's 2-column grid: ``GRID_KW`` unless a page overrides it.
        Rows share y and columns share x by default, which suits a Re/Im
        quantity grid; a grid of *cases* wants no sharing
        (``share_x = share_y = False``) so each panel can hide its own interior
        labels, and sets identical limits explicitly."""
        fig = plt.figure(figsize = figsize) if figsize else plt.figure()
        kw = GridPlt._grid_kw(fig, 2, nrow, labelled = labelled,
                             **(gridspec_kw or {}))
        return fig, fig.subplots(nrow, 2, sharey = share_y, sharex = share_x,
                                 gridspec_kw = kw)


    @staticmethod
    def _unit_signed(v, _) -> str:
        """Tick label: the ``1``/``-1`` pair is signed, everything else is not.

        ``0.5`` stays ``0.5`` (so a coherence axis reads ``-0.5, 0, 0.5``) while a
        ``+-1`` axis reads ``+1`` and ``-1``."""
        return f"{v:+g}" if abs(abs(v) - 1.0) < 1e-9 else f"{v:g}"

    @staticmethod
    def _style_axes(ax) -> None:
        # ``ticklabel_format`` only accepts a ScalarFormatter, and a shared row
        # hands the same axis to several panels: configure it only while it is
        # still scalar, then install the label rule (idempotent).
        if isinstance(ax.yaxis.get_major_formatter(), ScalarFormatter):
            ax.ticklabel_format(style = 'sci', scilimits   = (-2, 2),
                                axis  = 'y',   useMathText = True)
        ax.yaxis.set_major_formatter(FuncFormatter(GridPlt._unit_signed))
        ax.axhline(0, color = 'k', ls = '--', lw = 1)

    @staticmethod
    def _plot_lines(ax, lines: list[PlotLine], take_real: bool) -> None:
        for line in lines:
            x, y, color, ls, lw, alpha = line[:6]
            label = line[7] if len(line) > 7 else line[6]
            data_part = y.real if take_real else y.imag
            ax.plot(x,  data_part, ls = ls, label = label,
                    color = color, lw = lw, alpha = alpha)

    @staticmethod
    def _group_ylim(lines: list[PlotLine]) -> list[float] | None:
        for line in lines:
            if len(line) > 7:
                return line[6]
        return None

    @staticmethod
    def _xticks(xlim) -> np.ndarray:
        """The tick positions of one single window ``[[lo, hi], n_pieces]``."""
        (lo, hi), n = xlim
        step = (hi - lo) / n
        return np.arange(lo, hi + step, step)

    @staticmethod
    def _cut_windows(xlims) -> tuple:
        """The two display windows (earlier left, later right) and their
        combined xticks, from a 4-entry calculation-order ``xlims``."""
        x_lo, s_lo, x_hi, s_hi = xlims[2], xlims[3], xlims[0], xlims[1]
        windows = [x_lo, x_hi]
        xticks = np.concatenate((
            np.arange( x_lo[0],  int(x_lo[1] + 1),
                      (x_lo[1] - x_lo[0]) / s_lo),
           -np.arange(-x_hi[1], -int(x_hi[0] - 1),
                      (x_hi[1] - x_hi[0]) / s_hi)))
        return windows, xticks

    @staticmethod
    def _normalize(ax, ylim: list[float] | None = None) -> None:
        if ylim is None:
            return
        lo, hi, n = ylim
        step = (hi - lo) / n
        pad  = 0.025 * (hi - lo)
        ax.set_yticks(np.arange(lo, hi + step, step))
        ax.set_ylim(lo - pad, hi + pad)

    @staticmethod
    def _align_corner_badges(fig, badges) -> None:
        if not badges:
            return
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for txt, ax, corner in badges:
            patch = txt.get_bbox_patch()
            if patch is not None:
                p_ext = patch.get_window_extent(renderer)
                a_ext = ax.get_window_extent()
                mx, my = 0.025 * a_ext.width, 0.025 * a_ext.height
                if   corner == 'SE':
                    dx, dy = (a_ext.x1 - mx) - p_ext.x1, (a_ext.y0 + my) - p_ext.y0
                elif corner == 'SW':
                    dx, dy = (a_ext.x0 + mx) - p_ext.x0, (a_ext.y0 + my) - p_ext.y0
                elif corner == 'NE':
                    dx, dy = (a_ext.x1 - mx) - p_ext.x1, (a_ext.y1 - my) - p_ext.y1
                else:  # NW
                    dx, dy = (a_ext.x0 + mx) - p_ext.x0, (a_ext.y1 - my) - p_ext.y1
                x, y = txt.get_position()
                txt.set_position((x + dx / a_ext.width, y + dy / a_ext.height))

    @staticmethod
    def _anchor_end_xticks(ax, x_min: float, x_max: float) -> None:
        """Anchor the first x-label's west edge and the last x-label's east
        edge to their tick markers (interior labels stay centred), so a
        trailing '8' and the next column's leading '0' do not merge."""
        for v, tl in zip(ax.get_xticks(), ax.get_xticklabels()):
            if np.isclose(v, x_min):
                tl.set_horizontalalignment("left")
            elif np.isclose(v, x_max):
                tl.set_horizontalalignment("right")

    @staticmethod
    def _reimgrid_panels(axs, biylabel: list[str],
                         plot_data: list[list[PlotLine]],
                         x_min: float, x_max: float,
                         xticks: np.ndarray) -> list:
        """Draw the Re/Im grid (one quantity per row) onto ``axs`` and return
        the badge list; ``axs`` has shape ``(len(plot_data), 2)``."""
        badges = []
        for row in range(len(plot_data)):
            for col in range(2):
                ax = axs[row, col]
                # Parametric Title Positioning
                title_text = r'$\Re$'        if col == 0 else r'$\Im$'
                x_pos, ha = (0.96, 'right')  if col == 0 else (0.04, 'left')
                y_pos, va = (0.00, 'bottom') if row == 0 else (0.88, 'top')
                corner = ('SE' if col == 0 else 'SW') if row == 0 \
                    else ('NE' if col == 0 else 'NW')
                ax.set_title(title_text, x = x_pos, ha = ha,
                                         y = y_pos, va = va,
                             bbox = GridPlt.TAG_BBOX)
                badges.append((ax.title, ax, corner))
                # Axis Limits & Formatting
                ax.set_xlim(x_min, x_max)
                ax.set_xticks(xticks)
                ax.xaxis.set_tick_params(labelbottom = True)
                GridPlt._anchor_end_xticks(ax, x_min, x_max)
                GridPlt._style_axes(ax)
                # Plot lines for the current row
                GridPlt._plot_lines(ax, plot_data[row], col == 0)
                # Left vs Right column formatting
                if col != 0:
                    ax.set_ylabel(biylabel[row],
                                  rotation = 270, labelpad = 15)
                    ax.yaxis.set_label_position("right")
                    ax.tick_params(left = False, labelleft = False)
            # Normalize
            GridPlt._normalize(ax, GridPlt._group_ylim(plot_data[row]))
        return badges

    @staticmethod
    def _baseline_frac(ax, side: str, offset_pt: float) -> float:
        """Axes-fraction x for a baseline pinned ``offset_pt`` points from the
        ``side`` spine of ``ax``."""
        fig = ax.figure
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        ext = ax.get_window_extent(r)
        sp = ext.x0 if side == "left" else ext.x1
        dx = offset_pt * fig.dpi / 72
        x_disp = sp - dx if side == "left" else sp + dx
        return ax.transAxes.inverted().transform((x_disp, 0))[0]

    @staticmethod
    def _pin_ylabel(ax, side: str | None = None,
                    offset_pt: float | None = None) -> None:
        """Pin ``ax``'s y-label baseline ``offset_pt`` points from its spine."""
        lbl = ax.yaxis.get_label()
        lbl.set_rotation_mode("anchor")
        lbl.set_va("baseline")
        lbl.set_ha("center")
        side = side or ax.yaxis.get_label_position()
        ax.yaxis.set_label_coords(
            GridPlt._baseline_frac(ax, side,
                                   offset_pt or GridPlt.LABEL_BASE_PT), 0.5)
        ax.figure.canvas.draw()

    @staticmethod
    def _pin_xlabel(ax, side: str | None = None,
                    offset_pt: float | None = None,
                    inline: bool = False) -> None:
        """Pin ``ax``'s x-label ``offset_pt`` points below (or above) the
        bounding box of its tick labels.

        An x-label has no spine to hug: the tick numbers occupy that region, so
        the reference edge is the tick labels' outer bounding box, not the axis.
        ``inline`` instead centres the label vertically **in** that row, the x
        counterpart of :meth:`_pin_ylabel`, so it rides between the end tick
        numbers and costs no extra height; ``offset_pt`` is then ignored.
        """
        lbl = ax.xaxis.get_label()
        lbl.set_rotation_mode("anchor")
        lbl.set_ha("center")
        side = side or ax.xaxis.get_label_position()
        fig = ax.figure
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        boxes = [t.get_window_extent(r) for t in ax.get_xticklabels()
                 if t.get_text()]
        if boxes:
            edge = (min(b.y0 for b in boxes) if side == "bottom"
                    else max(b.y1 for b in boxes))
        else:
            ext = ax.get_window_extent(r)
            edge = ext.y0 if side == "bottom" else ext.y1
        if inline and boxes:
            lbl.set_va("center")
            y_disp = 0.5 * (min(b.y0 for b in boxes) + max(b.y1 for b in boxes))
        else:
            lbl.set_va("baseline")
            dy = (offset_pt or GridPlt.LABEL_BASE_PT) * fig.dpi / 72
            y_disp = edge - dy if side == "bottom" else edge + dy
        ax.xaxis.set_label_coords(
            0.5, ax.transAxes.inverted().transform((0, y_disp))[1])
        fig.canvas.draw()

    @staticmethod
    def _pin_text(ax, txt, side: str = "right",
                  offset_pt: float | None = None) -> None:
        """Pin a side ``ax.text`` baseline ``offset_pt`` points from the spine."""
        txt.set_rotation_mode("anchor")
        txt.set_va("baseline")
        txt.set_ha("center")
        x = GridPlt._baseline_frac(ax, side,
                                   offset_pt or GridPlt.LABEL_BASE_PT)
        txt.set_position((x, txt.get_position()[1]))
        ax.figure.canvas.draw()

    @staticmethod
    def _symmetric_side_labels(fig, ax_pop, right_axs,
                               offset_pt: float | None = None) -> None:
        """Pin the population label (left) and the right y-labels by their
        baselines at ``GridPlt.LABEL_BASE_PT`` points from their spines."""
        GridPlt._pin_ylabel(ax_pop, "left", offset_pt)
        for ax in right_axs:
            GridPlt._pin_ylabel(ax, "right", offset_pt)

    @staticmethod
    def _pop_panel(ax, lines: list[PlotLine], xlim, xticks,
                   anchor: bool = True) -> None:
        """Draw a population panel: 0..1 y-range with the given x-range/ticks."""
        GridPlt._plot_lines(ax, lines, take_real = True)
        ax.set_xticks(xticks)
        ax.set_xlim(*xlim)
        if anchor:
            GridPlt._anchor_end_xticks(ax, *xlim)
        ax.set_ylim(-.05, 1.05)
        ax.set_yticks(np.arange(0.0, 1.5, .5))

    @staticmethod
    def _pop_split_labels(ax, side: str = "left", rotation: int = 90) -> None:
        """Two population part-labels, each centred between ticks (proj1 in the
        1.0-0.5 gap, proj0 in the 0.5-0.0 gap), baseline-pinned on ``side``."""
        lo, hi = ax.get_ylim()
        yf = lambda v: (v - lo) / (hi - lo)
        for v, lbl in ((0.75, r"$\rho_{11}(t)$"),
                       (0.25, r"$\rho_{00}(t)$")):
            txt = ax.text(0.0, yf(v), lbl, transform = ax.transAxes,
                          rotation = rotation, va = "baseline", ha = "center")
            GridPlt._pin_text(ax, txt, side)

    @staticmethod
    def _supxlabel(fig, text: str, axs = None, x: float | None = None,
                   size: float | None = None,
                   edge_pt: float | None = None) -> None:
        """The page's bottom label: one size, one height above the paper edge.

        Anchoring to the page edge rather than to the tick labels is what makes
        the clearance identical on every page: a fraction of the page (or an
        offset from the ticks) moves with the page height, and an axes label
        (``ax.set_xlabel``) cannot share a baseline with a figure label at all.
        ``axs`` is accepted and ignored, kept so the call sites read as before.
        """
        h_pt = fig.get_size_inches()[1] * 72
        fig.text(x if x is not None else 0.5,
                 (edge_pt if edge_pt is not None
                  else GridPlt.BOTTOM_LABEL_EDGE) / h_pt,
                 text, ha = "center", va = "baseline",
                 fontsize = size if size is not None else GridPlt.BOTTOM_LABEL_SIZE)

    @staticmethod
    def _save_bar_and_body(fig, span_axs, handle_ax, pdf,
                           supxlabel: str, close_fig: bool = True,
                           emit_bar: bool = True) -> None:
        """Save the legend bar (from ``handle_ax``'s handles and the ``span_axs``
        x-span) as the first page, then the legend-free body.

        ``emit_bar`` can be turned off for a body whose legend is emitted
        separately."""
        if supxlabel:
            GridPlt._supxlabel(fig, supxlabel, span_axs)
        if emit_bar:
            handles, labels = handle_ax.get_legend_handles_labels()
            x0, x1 = GridPlt._legend_xy(span_axs)
            GridPlt._legend_bar(handles, labels, x0, x1, pdf)
        if pdf is not None:
            pdf.savefig(fig)
        if close_fig:
            plt.close(fig)

    @staticmethod
    def _legend_xy(span_axs) -> tuple:
        """Figure-fraction x-span of the axes the top legend should cover."""
        xs0 = [a.get_position().x0 for a in span_axs]
        xs1 = [a.get_position().x1 for a in span_axs]
        return min(xs0), max(xs1)

    @staticmethod
    def _legend_bar(handles, labels, x0: float, x1: float,
                    pdf: PdfPages | None = None, close_fig: bool = True,
                    legend_kwargs: dict | None = None) -> None:
        """Save a 7.2x0.45 (16:1) legend-only page spanning ``x0..x1`` (figure
        fraction), so it lines up with the 7.2-in-wide body when included.

        The span is the body's own frame (``_legend_xy``), so the bar page lines
        up with page 2's grid.  The doubled ``compare@*`` page spans 0.04 .. 0.96
        of its 14.4 in sheet, which is the same 41.5 pt inset but 92 % of that
        page against this one's 84 %; the two cannot coincide while the pages
        differ in width.
        """
        fig = plt.figure(figsize = (GridPlt.W, GridPlt.H_BAR))
        kw = dict(frameon = True, facecolor = "none")
        kw.update(legend_kwargs or {})
        fig.legend(handles, labels, loc = 'center', mode = 'expand',
                   borderaxespad = 0, ncol = len(labels),
                   bbox_to_anchor = (x0, 0.0, x1 - x0, 1.0), **kw)
        if pdf is not None:
            pdf.savefig(fig)
        if close_fig:
            plt.close(fig)

    @staticmethod
    def legend_column(handles, labels, pad_in: float = 0.10,
                      pdf: PdfPages | None = None,
                      close_fig: bool = True):
        """A legend-only column page, the vertical counterpart of the bar.

        The frame is drawn at the body's panel band (``GRID_KW``'s top and
        bottom) rather than grown to it, and the column is as wide as the widest
        entry plus ``pad_in`` on each side, so no label can reach the page edge
        whatever its text is.
        """
        from matplotlib.patches import FancyBboxPatch

        band = GridPlt.GRID_KW["top"] - GridPlt.GRID_KW["bottom"]
        height = GridPlt.H_BODY

        def draw(fig, frame: bool):
            # the frame is inset by ``pad_in`` from the page edges, so a column
            # attached to the right of a body keeps the same gap on both sides
            bx = pad_in / fig.get_size_inches()[0]
            ax = fig.add_axes([bx, GridPlt.GRID_KW["bottom"], 1.0 - 2 * bx, band])
            ax.axis("off")
            if frame:
                # Drawn in inches (``dpi_scale_trans``), not axes fractions: the
                # column is tall and narrow, so a radius given in axes units
                # would come out elliptical.  ``rounding_size`` is omitted by
                # default and then falls back to ``pad``, which is 0 -- that is
                # why this frame used to have square corners.
                fig.canvas.draw()
                bb = ax.get_window_extent().transformed(
                    fig.dpi_scale_trans.inverted())
                ax.add_patch(FancyBboxPatch(
                    (bb.x0, bb.y0), bb.width, bb.height,
                    transform = fig.dpi_scale_trans,
                    boxstyle = "round,pad=0,rounding_size=%.5f" % (3.0 / 72.0),
                    linewidth = 1.0,
                    edgecolor = plt.rcParams["legend.edgecolor"],
                    facecolor = "none", clip_on = False, zorder = 1))
            lg = ax.legend(handles, labels, loc = "center", ncol = 1,
                           frameon = False, handlelength = 2.6,
                           borderaxespad = 0.0)
            lg.set_zorder(2)
            fig.canvas.draw()
            return ax, lg

        # 1. measure the entries on a scratch page, frame off
        probe = plt.figure(figsize = (2.0, height))
        ax, lg = draw(probe, frame = False)
        w_pt = lg.get_window_extent(probe.canvas.get_renderer()).width * 72 / probe.dpi
        plt.close(probe)

        # 2. the real page: the frame at the band, the entries centred in it
        width_in = w_pt / 72 + 2 * pad_in
        fig = plt.figure(figsize = (width_in, height))
        ax, lg = draw(fig, frame = True)
        # spread the entries over the band: the frame is drawn, so the legend
        # inside it is grown to the band by its labelspacing alone
        target = band * height * 72
        spacing = 2.2
        for _ in range(6):
            lg = ax.legend(handles, labels, loc = "center", ncol = 1,
                           frameon = False, handlelength = 2.6,
                           borderaxespad = 0.0, labelspacing = spacing)
            lg.set_zorder(2)
            fig.canvas.draw()
            h_pt = lg.get_window_extent(fig.canvas.get_renderer()).height * 72 / fig.dpi
            if abs(h_pt - target) < 0.5:
                break
            spacing += (target - h_pt) / ((len(handles) - 1)
                                          * plt.rcParams["font.size"])
        if pdf is not None:
            pdf.savefig(fig)
        if close_fig:
            plt.close(fig)
        return fig

    @staticmethod
    def semilog_page(pdf, lines: list[LogLine], xlabel: str, ylabel: str,
                     x_ticks = None, legend_kwargs: dict | None = None,
                     decorate = None, close_fig: bool = True) -> None:
        """One-page semilog (log y) figure on the 16:10 canvas.

        The page is 32.4 pt taller than a body so its own legend has a band of
        its own; the axes keep the body's frame size, so the plot is the same
        size as ``cpu@``'s and only the legend band is extra.

        ``lines`` is a list of ``(x, y, color, ls, lw, marker, ms, label)``
        specs; the x-limits follow the first line's x-range and ``x_ticks``
        optionally overrides the ticks.  ``legend_kwargs`` configures the top
        legend (``None`` omits it).  ``decorate(ax)`` is invoked just before
        saving for caller-specific annotations."""
        fig = plt.figure(figsize = (GridPlt.W, GridPlt.H_LEGEND))
        ax = fig.add_subplot(111)
        # Label-free: the x quantity joins the vertical label, so the bottom
        # margin is the tick row plus the gap.  The frame keeps the *body's*
        # size -- (top - bottom) of a 16:9 page -- and the 32.4 pt of the 16:10
        # canvas becomes the band above it, where this page's own legend sits.
        body_band = (GridPlt.GRID_KW['top'] - GridPlt.GRID_KW['bottom']) \
            * GridPlt.H_BODY * 72
        bottom = GridPlt._bottom_frac(fig)
        top = bottom + body_band / (GridPlt.H_LEGEND * 72)
        fig.subplots_adjust(left = GridPlt.GRID_KW['left'],
                            right = GridPlt.GRID_KW['right'],
                            top = top, bottom = bottom)
        for x, y, color, ls, lw, marker, ms, label in lines:
            ax.semilogy(x, y, color = color, ls = ls, lw = lw,
                        marker = marker, ms = ms, label = label)
        xs = lines[0][0]
        ax.set_xlim(xs[0], xs[-1])
        if x_ticks is not None:
            ax.set_xticks(x_ticks)
        ax.yaxis.set_major_formatter(
            FuncFormatter(lambda v, _: f"{np.log10(v):.0f}"))
        ax.set_ylabel(ylabel + " vs " + xlabel, rotation = 270, labelpad = 15)
        ax.yaxis.set_label_position("right")
        if legend_kwargs is not None:
            # anchored a few points above the frame, in axes fraction, so the
            # key stays inside the 16:10 page's band instead of overhanging it
            band_pt = (top - bottom) * GridPlt.H_LEGEND * 72
            plt.legend(mode = "expand",
                       bbox_to_anchor = (0, 1 + 3.0 / band_pt, 1, 0.2),
                       loc = "lower left", borderaxespad = 0,
                       **legend_kwargs)
        if decorate is not None:
            decorate(ax)
        GridPlt._pin_ylabel(ax, "right")
        if pdf is not None:
            pdf.savefig(fig)
        if close_fig:
            plt.close(fig)

    @staticmethod
    def _legend(fig, span_axs, handle_ax, supxlabel: str | None) -> tuple:
        """Add a full-width top legend spanning ``span_axs``; returns the
        legend's handles/labels and its x-span (for building the legend bar)."""
        if supxlabel:
            GridPlt._supxlabel(fig, supxlabel, span_axs)
        handles, labels = handle_ax.get_legend_handles_labels()
        x0, x1 = GridPlt._legend_xy(span_axs)
        y1 = max(a.get_position().y1 for a in span_axs)
        y_off = 0.02 * (plt.rcParams["figure.subplot.top"] -
                        plt.rcParams["figure.subplot.bottom"])
        fig.legend(handles, labels, loc = 'lower left',
                    mode = 'expand', borderaxespad = 0,
                    ncol = len(labels),
                    bbox_to_anchor = (x0, y1 + y_off, x1 - x0, 0.2))
        return handles, labels, x0, x1

    @staticmethod
    def _finalize(fig, axs, supxlabel: str | None,
                  pdf: PdfPages | None, close_fig: bool,
                  legend: bool = True, pin_axes = None) -> None:
        if legend:
            GridPlt._legend(fig, [axs[0, 0], axs[0, 1]], axs[0, 0], supxlabel)
        else:
            if supxlabel:
                GridPlt._supxlabel(fig, supxlabel, axs.ravel())
        # Pin the right labels by their baseline (no extent-based auto-adjust)
        for ax in (pin_axes or []):
            GridPlt._pin_ylabel(ax, "right")
        if pdf is not None:
            pdf.savefig(fig)
        if close_fig:
            plt.close(fig)

    @staticmethod
    def reim4gridplt(
        biylabel: list[str],
        supxlabel: str | None,
        xlims: list[tuple[float, float] | float],
        plot_data: list[list[PlotLine]],
        pop_lines: list[PlotLine] | None = None,
        pop_xlims: list | None = None,
        pdf: PdfPages | None = None,
        close_fig: bool = True,
        emit_bar: bool = True,
    ) -> tuple:
        """Plot the real/imaginary parts for one or more quantities.

        The figure layout is selected by the shape of ``xlims``:
          - 2 entries ``[[x_min, x_max], x_step]``: one single-window figure
            with a 2x2 grid (rows = Re/Im) for all quantities; returns
            ``(fig, axs)``. When ``pop_lines`` is given, the page instead holds
            a population panel on the left and the 2x2 grid on the right,
            sharing one figure-level legend; the three columns are then sized in
            proportion to their spans (the population's ``pop_xlims``, default
            ``xlims``, and the grid's ``xlims``), so one time scale runs across
            the page.
          - 4 entries ``[[x_lo, x_hi], step_lo, [x_lo2, x_hi2], step_hi2]``,
            given in calculation order (larger window first): one two-window
            figure per quantity in ``plot_data`` (rows = Re/Im, cols = the two
            time windows, displayed earlier-left/later-right); returns
            ``(figs, axss)``.
        """
        if len(xlims) not in (2, 4):
            raise ValueError(
                f"xlims must have 2 (single-window) or 4 (two-window) entries, "
                f"got {len(xlims)}")
        two_windows = (len(xlims) == 4)
        if not two_windows:
            # 1. Unpack xlims cleanly
            (x_min, x_max), _ = xlims
            xticks = GridPlt._xticks(xlims)
            if pop_lines is None:
                nrow = len(plot_data)
                fig, axs = GridPlt._new_grid(
                    {'width_ratios': [1, 1]},
                    figsize = (GridPlt.W, GridPlt.H_BODY),
                    nrow = nrow
                )
                axs = np.atleast_2d(axs)
                badges = GridPlt._reimgrid_panels(
                    axs, biylabel, plot_data, x_min, x_max, xticks)
                if nrow > 1:
                    for col in range(2):
                        axs[0, col].xaxis.set_tick_params(labelbottom = False,
                                                          bottom = False)
                GridPlt._align_corner_badges(fig, badges)
                GridPlt._finalize(fig, axs, supxlabel, pdf, close_fig,
                                  legend = False,
                                  pin_axes = [axs[0, 1], axs[-1, 1]])
                return fig, axs
            # Combined page: population (left) | 2x2 Re/Im grid (right).  The
            # population panel may show another window than the grid; the three
            # columns are then sized in proportion to their spans, so the time
            # axis keeps one scale across the page.
            pop_window = xlims if pop_xlims is None else pop_xlims
            if len(pop_window) != 2:
                raise ValueError(
                    "pop_xlims must be a single window (2 entries) on the "
                    "combined page; a cut population needs a cut xlims")
            (p_min, p_max), _ = pop_window
            p_ticks = GridPlt._xticks(pop_window)
            span_pop, span_cor = p_max - p_min, x_max - x_min
            if min(span_pop, span_cor) <= 0:
                raise ValueError(
                    "the xlims/pop_xlims windows must have a positive span")
            fig = plt.figure(figsize = (GridPlt.W, GridPlt.H_BODY))
            gs = fig.add_gridspec(
                2, 3, width_ratios = [span_pop, span_cor, span_cor],
                **GridPlt._grid_kw(fig, 3, 2, labelled = bool(supxlabel)))
            ax_pop = fig.add_subplot(gs[:, 0])
            axs = np.empty((2, 2), dtype = object)
            for row in range(2):
                for col in range(2):
                    kw = {}
                    if col > 0:
                        kw['sharey'] = axs[row, 0]
                    if row > 0:
                        kw['sharex'] = axs[0, col]
                    axs[row, col] = fig.add_subplot(gs[row, 1 + col], **kw)
            badges = GridPlt._reimgrid_panels(
                axs, biylabel, plot_data, x_min, x_max, xticks)
            for col in range(2):
                axs[0, col].xaxis.set_tick_params(labelbottom = False,
                                                  bottom = False)
            # Population panel (left)
            GridPlt._pop_panel(ax_pop, pop_lines, (p_min, p_max), p_ticks)
            GridPlt._pop_split_labels(ax_pop, "left", 90)
            for ax in (axs[0, 1], axs[1, 1]):
                GridPlt._pin_ylabel(ax, "right")
            # Move the grid y-ticks from the 2nd column's left to the 3rd
            # column's right (-1 and 1 only), at the default pad so the numbers
            # hug the y-label as on the 1st column.
            for row in range(2):
                axs[row, 0].tick_params(left = False, labelleft = False)
                axl = axs[row, 1]
                axl.set_yticks([-1, 1])
                axl.yaxis.set_major_formatter(
                    FuncFormatter(GridPlt._unit_signed))
                axl.tick_params(left = False, labelleft = False,
                                right = True, labelright = True)
            GridPlt._align_corner_badges(fig, badges)
            GridPlt._save_bar_and_body(fig, [ax_pop, axs[0, 1]], axs[0, 0],
                                       pdf, supxlabel, close_fig,
                                       emit_bar = emit_bar)
            return fig, axs
        # ``xlims`` arrives in calculation order (larger window first); swap
        # the two windows back so the earlier one is displayed on the left.
        windows, xticks = GridPlt._cut_windows(xlims)
        # Optional population page (1x2, one panel per window), saved with its
        # legend bar before the correlation figures.
        if pop_lines is not None:
            figp, axsp = plt.subplots(
                1, 2, sharey = True, figsize = (GridPlt.W, GridPlt.H_BODY),
                gridspec_kw = {**GridPlt.GRID_KW, 'wspace': 0.05,
                               'width_ratios': [3, 2]})
            for col in range(2):
                GridPlt._pop_panel(axsp[col], pop_lines, windows[col], xticks,
                                   anchor = False)
            axsp[1].tick_params(left = False)
            GridPlt._pop_split_labels(axsp[1], "right", 270)
            GridPlt._save_bar_and_body(figp, list(axsp), axsp[0], pdf, supxlabel,
                                       emit_bar = emit_bar)
        figs = []
        axss = []
        # Create one two-window 2x2 figure per quantity (one pdf page each)
        for q, lines in enumerate(plot_data):
            ylim = GridPlt._group_ylim(lines)
            fig, axs = GridPlt._new_grid(
                {'hspace': 0, 'width_ratios': [3, 2]},
                figsize = (GridPlt.W, GridPlt.H_BODY))
            # Strip the outer "$...$" wrapper to rebuild Re/Im labels
            body = biylabel[q][1:-1] \
                if biylabel[q].startswith('$') else biylabel[q]
            # 2. Iterate directly over rows and columns
            for row in range(2):
                for col in range(2):
                    ax = axs[row, col]
                    # Axis Limits & Formatting
                    GridPlt._style_axes(ax)
                    # Plot lines for the current row
                    GridPlt._plot_lines(ax, lines, row == 0)
                    ax.set_xticks(xticks)
                    ax.set_xlim(windows[col])
                    # Left vs Right column formatting
                    if col == 0:
                        sign = r'\Re' if row == 0 else r'\Im'
                    else:
                        ax.set_ylabel('$' + sign + '[' + body + ']$',
                                      rotation = 270, labelpad = 18)
                        ax.yaxis.set_label_position("right")
                        ax.tick_params(left = False)
                if ylim is not None:
                    GridPlt._normalize(ax, ylim)
            # Normalize
            if ylim is None:
                GridPlt._normalize(ax)
            # Hide the top row's x-ticks (shared with the lower row)
            for col in range(2):
                axs[0, col].xaxis.set_tick_params(labelbottom = False,
                                                  bottom = False)
            # 3. Figure-level adjustments, legend, save, and close
            GridPlt._finalize(fig, axs, supxlabel, pdf, close_fig,
                              legend = False,
                              pin_axes = [axs[0, 1], axs[1, 1]])
            figs.append(fig)
            axss.append(axs)
        return figs, axss
