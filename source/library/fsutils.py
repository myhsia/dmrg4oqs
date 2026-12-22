"""Filesystem and IO helpers: config loading, output writers and loaders."""
import copy, glob, os, warnings, yaml
import numpy as np
from pathlib import Path
import paths


def _apply_relative(value, base):
    if not isinstance(value, str) or base is None:
        return value
    s = value.strip()
    if len(s) < 2 or s[0] not in "*/+-":
        return value
    try:
        factor = float(s[1:])
    except ValueError:
        return value
    if s[0] == "*":
        return base * factor
    if s[0] == "/":
        return base / factor
    if s[0] == "+":
        return base + factor
    return base - factor


def _merge(base, override):
    merged = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _merge(merged[key], value)
        else:
            merged[key] = _apply_relative(value, merged.get(key))
    return merged


def parse_xlims(raw_xlims, reorder: bool = True):
    """Normalize one YAML window block into ``[[x_lo, x_hi], x_step, ...]``.

    ``raw_xlims`` is the value of ``xlims_calc`` or of one ``xlims_plot``
    group.  When ``reorder`` is true and two windows are given, the two groups
    are swapped so that ``xlims[0]`` is the larger (later) window, i.e.
    ``xlims[0][1]`` is the maximum time (used for the calculation range).
    """
    xlims = [tuple(x) if isinstance(x, list) else x for x in raw_xlims]
    if reorder and len(xlims) == 4:
        xlims = [xlims[2], xlims[3], xlims[0], xlims[1]]
    return xlims


def parse_xlims_plot(params, reorder: bool = True):
    """The two plotting windows of a config: ``(population, correlation)``.

    ``xlims_calc`` is the calculation range and the plotting default.  The
    optional ``xlims_plot`` block re-assigns the windows per page family:

        xlims_plot:
          - [[0, 32], 8]      # group 1: the population
          - [[0, 24], 4]      # group 2: correlation and coherence

    Both groups take the ``xlims_calc`` syntax (a window and its number of
    tick pieces).  Without the block both families share ``xlims_calc``.

    ``xlims_plot`` is display only: ``xlims_calc[0][1]`` stays the calculation
    time, so a plotting window that reaches past it warns here --- the far part
    of that panel would be blank.  A cut ``xlims_calc`` (4 entries) carries its
    own two windows per page and rejects ``xlims_plot``, whose groups are
    single windows.
    """
    calc = parse_xlims(params["xlims_calc"], reorder = reorder)
    raw = params.get("xlims_plot")
    if raw is None:
        return calc, calc
    if len(calc) != 2:
        raise ValueError(
            "xlims_plot needs a single-window xlims_calc (2 entries); a cut "
            "config already assigns two windows per page")
    if not isinstance(raw, (list, tuple)) or len(raw) != 2:
        raise ValueError(
            "xlims_plot must hold exactly two groups, "
            "[[population window], [correlation window]]")
    pop, cor = (parse_xlims(g, reorder = reorder) for g in raw)
    for name, w in (("population", pop), ("correlation", cor)):
        if len(w) != 2:
            raise ValueError(
                f"the {name} group of xlims_plot must be a single window "
                f"(2 entries), got {len(w)}")
        if w[0][1] > calc[0][1]:
            warnings.warn(
                f"xlims_plot's {name} window reaches t = {w[0][1]:g}, past "
                f"xlims_calc's {calc[0][1]:g}; that panel is blank beyond "
                f"{calc[0][1]:g}")
    return pop, cor


def _config_path(source, config_dir: str = None) -> str:
    """Resolve one spec: a path (or ``.yaml`` name) stays, a bare name gains one."""
    text = str(source)
    if (text.endswith((".yaml", ".yml")) or os.sep in text
            or (os.altsep is not None and os.altsep in text)):
        return text
    return os.path.join(paths.config_dir(config_dir), text + ".yaml")


def load_config(source: str, config_dir: str = None):
    """Load one YAML config and resolve its ``base:`` chain.

    ``source`` is a bare name (looked up in ``config_dir``, which defaults to
    :func:`paths.config_dir`) or a path to a ``.yaml`` file.  A ``base:`` entry
    resolves **next to the file that names it**, so a config outside the
    default directory keeps its chain intact.

    Nothing is ever loaded from a bundle: a frozen driver reads the YAMLs the
    user points it at, and a missing file raises ``FileNotFoundError`` naming
    the path it tried.
    """
    path = _config_path(source, config_dir)
    with open(path, "r") as f:
        override = yaml.safe_load(f)
    base = override.pop("base", None)
    if base is None:
        return override
    directory = os.path.dirname(path) or "."
    base_name = os.path.splitext(str(base))[0] + ".yaml"
    base_path = (base_name if os.path.isabs(base_name)
                 else os.path.join(directory, base_name))
    with open(base_path, "r") as f:
        params = yaml.safe_load(f)
    return _merge(params, override)


def resolve_configs(specs, config_dir: str = None):
    """Expand config names, paths and glob patterns into ``[(name, path), ...]``.

    The driver expands the pattern itself, so ``'config/*.yaml'`` works in any
    shell and on a batch node that would not expand it.  A run is named by its
    file stem, which is what names ``output/data/<name>/``; the given order is
    kept and each glob's matches are sorted.  A pattern that matches nothing,
    or a name that resolves to no file, raises ``FileNotFoundError`` here
    rather than failing later inside a worker.
    """
    resolved, seen = [], set()
    for spec in specs:
        text = str(spec)
        if glob.has_magic(text):
            matched = sorted(glob.glob(text))
            if not matched:
                raise FileNotFoundError(f"no config matches {text!r}")
        else:
            matched = [_config_path(text, config_dir)]
        for path in matched:
            if not os.path.isfile(path):
                raise FileNotFoundError(f"no config file at {path!r}")
            key = os.path.abspath(path)
            if key in seen:
                continue
            seen.add(key)
            resolved.append((os.path.splitext(os.path.basename(path))[0], path))
    if not resolved:
        raise FileNotFoundError("no config given")
    return resolved


def ensure_dir(directory) -> None:
    """Create ``directory`` (and any missing parents) if it does not exist."""
    Path(directory).mkdir(parents = True, exist_ok = True)


def save_time(t, Y, directory, filename, identifier = "",
              compress: bool = False) -> None:
    filepath = Path(directory) / filename
    ensure_dir(filepath.parent)
    if compress:
        np.savez(filepath, t = np.asarray(t), y = np.asarray(Y),
                 identifier = np.array(identifier))
        return
    if np.iscomplexobj(Y):
        datout = np.column_stack((t, Y.real, Y.imag))
        header_list = (["t", "Re", "Im"] if identifier == "" else
                       ["t", f"Re[{identifier}]", f"Im[{identifier}]"])
    else:
        Y = np.asarray(Y)
        Y = Y[:, None] if Y.ndim == 1 else Y
        datout = np.column_stack((t, Y))
        prefix = identifier if identifier else "Y"
        header_list = ["t"] + [f"{prefix}{i}" for i in range(Y.shape[1])]
    fmt = "%15.6e" * datout.shape[1]
    header = f"{header_list[0]:>13}" + "".join(f"{h:>15}" for h in header_list[1:])
    np.savetxt(filepath, datout, fmt = fmt, header = header)


def load_npz(path):
    data = np.load(path)
    return data["t"], data["y"]


# Metadata keys of a ``save_group`` archive (not per-case series).
GROUP_META = ("identifier", "component", "branch")


def save_group(series, directory, filename, identifier = "",
               component = None, branch = None, compress: bool = True) -> None:
    """Save per-case series with their own time axes in a single ``.npz``.

    ``series`` maps a case name (or any key, e.g. the Padé order ``"2/3"``) to
    its ``(t, y)`` pair; each pair is stored as ``t_<key>`` and ``<key>``, so
    the archive reads as ``np.load(path)["qhm"]`` with ``["t_qhm"]``.
    ``identifier`` records the observable, ``component`` labels the inner axis
    of a two-component series (e.g. ``("P0", "P1")`` for populations) and
    ``branch`` the first axis of stacked branches (e.g. ``("+", "-")`` for the
    two coherences).
    """
    filepath = Path(directory) / filename
    ensure_dir(filepath.parent)
    payload = {}
    for key, (t, y) in series.items():
        payload["t_" + str(key)] = np.asarray(t)
        payload[str(key)]        = np.asarray(y)
    if identifier:
        payload["identifier"] = np.array(identifier)
    if component is not None:
        payload["component"] = np.asarray(component)
    if branch is not None:
        payload["branch"] = np.asarray(branch)
    (np.savez_compressed if compress else np.savez)(filepath, **payload)


def load_group(path):
    """Load a ``save_group`` archive as ``(series, meta)``.

    ``series`` maps each case (or order) key to its ``(t, y)`` pair; ``meta``
    holds the ``identifier``/``component``/``branch`` labels that are present.
    """
    with np.load(path) as f:
        series = {k: (f["t_" + k], f[k]) for k in f.files
                  if k not in GROUP_META and "t_" + k in f.files}
        meta   = {k: f[k] for k in GROUP_META if k in f.files}
    return series, meta


def moments_filename(method: str, projection: str = "matrix") -> str:
    """Canonical moments archive ``moments.<method>.{mat,scl}.npz``.

    ``method`` is ``"block_sp"`` or ``"symbolic"`` and ``projection`` is
    ``"matrix"`` (``mat``) or ``"scalar"`` (``scl``); both methods' archives
    live in the same ``output/data/<prefix>/`` directory, one array per case.
    """
    return f"moments.{method}.{'scl' if projection == 'scalar' else 'mat'}.npz"


TIMING_META = ("timing_host", "timing_start")


def save_moments(path, series, timing: dict,
                 host: str, start: str) -> list:
    """Save one moments array per case, each under its case name.

    ``series`` maps a case (``qhm``/``qah``/``qah*``/``chm``/``cah``/``cah*``)
    to its array; a scalar ``(n_moments,)`` or matrix ``(n_moments, d, d)``
    complex array keeps its native shape (no flattening).  ``timing`` **must**
    cover every case in ``series`` with its ``(n_orders + 1, 3)`` array of
    ``[order, cpu_s, wall_s]`` (order 0 is the setup, ``cpu_s`` is the aggregate
    CPU of the case process and its inner workers), stored as ``timing_<case>``;
    ``host`` and ``start`` are required and name the machine and the instant the
    run began, stored as ``timing_host`` and ``timing_start`` so a figure can
    label the run rather than the machine that draws it.  It is the start and
    not the end because the cases run in parallel and do not stop together --
    minutes to hours apart, across midnight for a long config -- while they all
    begin at the same moment.

    The archive contract is enforced: missing/extra timing keys, a wrong row
    count, non-sequential orders, or non-finite/negative times raise
    ``ValueError``; nothing is silently inherited from an older file.
    Returns the sorted case names written.
    """
    filepath = Path(path)
    ensure_dir(filepath.parent)
    data = {str(k): np.asarray(v) for k, v in series.items()}
    cases = set(data)
    timed = set(timing)
    if cases != timed:
        missing = sorted(cases - timed)
        extra = sorted(timed - cases)
        raise ValueError(
            f"save_moments: timing must cover exactly the serialized cases "
            f"(missing {missing}, extra {extra})")
    if not host or not start:
        raise ValueError("save_moments: host and start are required")
    for case in sorted(cases):
        arr = np.asarray(timing[case], dtype = float)
        n = len(data[case])
        if arr.shape != (n + 1, 3):
            raise ValueError(
                f"save_moments: timing_{case} has shape {arr.shape}, "
                f"expected {(n + 1, 3)}")
        if not np.array_equal(arr[:, 0], np.arange(n + 1)):
            raise ValueError(
                f"save_moments: timing_{case} orders are not 0..{n}")
        if not np.all(np.isfinite(arr[:, 1:])) or np.any(arr[:, 1:] < 0):
            raise ValueError(
                f"save_moments: timing_{case} has non-finite or negative times")
        if np.any(np.diff(arr[:, 1]) < -1e-9) or np.any(np.diff(arr[:, 2]) < -1e-9):
            raise ValueError(
                f"save_moments: timing_{case} times decrease")
        data[f"timing_{case}"] = arr
    data["timing_host"] = np.asarray(str(host))
    data["timing_start"] = np.asarray(str(start))
    np.savez(filepath, **data)
    return sorted(cases)


def load_moments(path) -> dict:
    """Load a moments archive as ``{case: array}`` (the ``timing_*`` keys are
    skipped; use :func:`load_timing` for those).

    Each array keeps its native shape: ``(n_moments, d, d)`` for the matrix
    projection or ``(n_moments,)`` for the scalar projection.
    """
    with np.load(path) as f:
        return {k: f[k] for k in f.files if not k.startswith("timing_")}


def load_timing(path) -> dict:
    """Load the per-case timing arrays ``{case: (n_orders + 1, 3)}`` from a
    moments archive (columns ``order, cpu_s, wall_s``; row 0 is the setup).

    The ``timing_host``/``timing_start`` metadata is not a case and is left to
    :func:`load_bench`."""
    with np.load(path) as f:
        return {k[len("timing_"):]: f[k] for k in f.files
                if k.startswith("timing_") and k not in TIMING_META}


def load_bench(path) -> tuple:
    """``(host, start)`` recorded with a benchmark, ``("", "")`` when absent.

    ``host`` is the CPU model string and ``start`` the ISO instant the run that
    measured these timings began (the cases run in parallel and do not stop
    together, so the start is their common time)."""
    host = start = ""
    with np.load(path) as f:
        for key in TIMING_META:
            if key in f.files:
                value = str(np.asarray(f[key]).item())
                if key == "timing_host":
                    host = value
                else:
                    start = value
    return host, start


def tab_str(s, N = 80, char = '=', border = '!'):
    """Pad ``s`` to a border line of constant width ``N`` for console logging."""
    n = len(s)
    n_left = (N - n - 4) // 2
    n_right = N - n - 4 - n_left
    return border + char * n_left + ' ' + s + ' ' + char * n_right + border
