"""Local discovery and shared checks for Schrödinger."""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

TARGET = "Schrödinger"
WINDOWS = os.name == "nt"


def executable(path):
    return path.is_file() and os.access(path, os.X_OK)


def program(root, name):
    stem = name.removesuffix(".exe")
    return Path(root) / (stem + ".exe" if WINDOWS else stem)


def _setting(*keys):
    for key in keys:
        if os.environ.get(key, "").strip():
            return Path(os.path.expandvars(os.environ[key].strip().strip('"'))).expanduser().resolve()


def suite_version(root):
    version = Path(root) / "version.txt"
    try:
        value = version.read_text(errors="replace")[:512]
    except OSError:
        value = ""
    m = re.search(r"20\d\d[-.]\d+", value + " " + Path(root).name)
    return m[0].replace(".", "-") if m else "unknown"


def _priority(root):
    version = suite_version(root)
    return tuple(map(int, re.findall(r"\d+", version)))


def _matches(folder, pattern):
    try:
        yield from sorted(folder.glob(pattern))
    except OSError:
        return


def find_schrodinger_root():
    override = _setting("SCHRODINGER", "SCHRODINGER_HOME")
    if override:
        if executable(program(override, "run")):
            return override
        raise FileNotFoundError("Check SCHRODINGER or SCHRODINGER_HOME (missing executable run).")
    bases = [Path.home(), Path("/opt"), Path("/usr/local")]
    if WINDOWS:
        bases = [Path(os.environ.get("ProgramFiles", "C:/Program Files")),
                 *(Path(d + ":/Program Files") for d in "CDE")]
    elif sys.platform == "darwin":
        bases += [Path("/Applications"), Path.home() / "Applications"]
    roots = []
    for base in dict.fromkeys(bases):
        for folder in _matches(base, "[Ss]chrodinger*"):
            for candidate in (folder, *(_matches(folder, "20*")), folder / "Contents/MacOS"):
                if executable(program(candidate, "run")):
                    roots.append(candidate)
    return max(roots, key=_priority, default=None)


def require_root():
    root = find_schrodinger_root()
    if not root:
        raise FileNotFoundError("Set SCHRODINGER to the directory containing run.")
    return root


def find_pymol_exe():
    override = _setting("CNS_PYMOL", "PYMOL_BIN")
    if override:
        if executable(override):
            return override
        raise FileNotFoundError("Check CNS_PYMOL or PYMOL_BIN (expected an executable).")
    found = shutil.which("pymol")
    if found:
        return Path(found).absolute()
    home = Path.home()
    bases = [home / d for d in ("miniconda3", "anaconda3", "miniforge3", ".conda")]
    if os.getenv("CONDA_PREFIX"):
        bases.insert(0, Path(os.environ["CONDA_PREFIX"]))
    folders = list(bases)
    for base in bases:
        folders.extend(_matches(base, "envs/*"))
    if WINDOWS:
        import ctypes
        for disk in "CDEFGHIJKLMNOPQRSTUVWXYZ":
            if ctypes.windll.kernel32.GetDriveTypeW(disk + ":\\") != 3:
                continue
            root = Path(disk + ":/")
            if not root.is_dir():
                continue
            for pattern in ("py*env", "pymol*", "Program Files/PyMOL*"):
                folders.extend(_matches(root, pattern))
    else:
        folders.extend([home / ".local", Path("/opt/homebrew"), Path("/usr/local"),
                        Path("/Applications/PyMOL.app/Contents/MacOS")])
    for folder in folders:
        for loc in (folder / "Scripts", folder / "bin", folder):
            candidate = program(loc, "pymol")
            if executable(candidate):
                return candidate
    return None


def require_pymol():
    exe = find_pymol_exe()
    if not exe:
        raise FileNotFoundError("Install PyMOL or set CNS_PYMOL to its executable.")
    return exe


def work_root():
    override = _setting("CNS_SCRATCH")
    choices = [override] if override else [Path.home() / "sch_jobs"]
    if not override:
        for env in ("TMPDIR", "TEMP", "TMP"):
            if os.getenv(env):
                choices.append(Path(os.environ[env]) / "sch_jobs")
        if not WINDOWS:
            choices.append(Path("/tmp") / ("sch_jobs_" + str(os.getuid())))
    for path in choices:
        path = path.resolve()
        if not str(path).isascii() or any(c.isspace() for c in str(path)):
            continue
        try:
            path.mkdir(mode=0o700, parents=True, exist_ok=True)
            if not WINDOWS and path.stat().st_uid != os.getuid():
                continue
            with tempfile.TemporaryFile(dir=path):
                return path
        except OSError:
            continue
    raise OSError("Set CNS_SCRATCH to a writable ASCII directory without spaces.")


def component(root, family, script):
    platform = "windows" if WINDOWS else ("darwin" if sys.platform == "darwin" else "linux")
    versions = sorted(_matches(root, family + "-v*"),
                      key=lambda p: tuple(map(int, re.findall(r"\d+", p.name))), reverse=True)
    for folder in versions + [root / family]:
        for path in _matches(folder, "bin/*/" + script):
            if path.parent.name.lower().startswith((platform, "mac" if platform == "darwin" else platform)):
                return path
        if (folder / "bin" / script).is_file():
            return folder / "bin" / script
    raise FileNotFoundError(f"Check {family} installation for {script}.")


def plot_font():
    from matplotlib import font_manager as fm
    for family in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC", "SimHei",
                   "Source Han Sans SC", "WenQuanYi Zen Hei", "Arial Unicode MS"):
        try:
            return fm.FontProperties(fname=fm.findfont(family, fallback_to_default=False))
        except ValueError:
            continue
    raise RuntimeError("Install a Chinese font such as Noto Sans CJK SC for this chart.")


def qt_font(name):
    font = Path(os.getenv("WINDIR", "")) / "Fonts" / (name + ".ttf")
    if WINDOWS and font.is_file():
        from schrodinger.Qt.QtGui import QFontDatabase
        return QFontDatabase.addApplicationFont(str(font))


def require_matplotlib_panel_alignment(fig, *, axes, panel_ids, row_groups=None,
                                       column_groups=None, json_out):
    """Audit normalized panel edges after layout, including unequal-width rows."""
    fig.canvas.draw()
    if len(axes) != len(panel_ids) or len(set(panel_ids)) != len(axes):
        raise ValueError("Each panel needs a distinct ID.")
    boxes = {k: list(map(float, ax.get_position().extents)) for k, ax in zip(panel_ids, axes)}
    errors = []
    for k, (x0, y0, x1, y1) in boxes.items():
        if not (0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1):
            errors.append(k)
    for groups, edges in ((row_groups, (1, 3)), (column_groups, (0, 2))):
        for group in groups or []:
            for edge in edges:
                values = [boxes[key][edge] for key in group]
                if max(values) - min(values) > 1e-5:
                    errors.append([group, edge])
    Path(json_out).write_text(json.dumps(dict(boxes=boxes, errors=errors), indent=2), encoding="utf8")
    if errors:
        raise ValueError(f"Misaligned panels: {errors}")
