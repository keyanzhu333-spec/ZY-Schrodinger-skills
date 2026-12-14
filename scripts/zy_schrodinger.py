"""Dispatch local Schrödinger workflows without importing the suite."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

sys.dont_write_bytecode = True
from common_env import TARGET, program, require_pymol, require_root, suite_version, work_root

MODULES = {
    "pocket-sitemap": ("run_sitemap_pocket", "受体口袋定位", "SiteScore、Dscore、体积与中心"),
    "glide-dock": ("run_glide_dock", "Glide SP/XP 小分子对接", "构象、LID、口袋图与能量分项"),
    "induced-fit": ("run_ifd", "诱导契合对接", "IFDScore、侧链位移与结构叠合"),
    "covalent-dock": ("run_covdock", "CovDock 共价对接", "跨界键、键长与三维成键图"),
    "piper-ppdock": ("run_piper_ppdock", "蛋白对接与抗原–VHH 回对接", "团簇、接触矩阵与可选 Prime 精修"),
    "mmgbsa": ("run_mmgbsa", "Prime MM-GBSA 重打分", "能量分项表与拆解图"),
    "desmond-md": ("run_desmond_md", "显式水与分子动力学", "CMS、Linux 脚本与轨迹统计"),
    "watermap": ("run_watermap", "口袋水合分析", "截断口袋、作业与水合位点表"),
    "enzyme-mutation": ("run_enzyme_mutation", "单点与双 Cys 结构评估", "模型评分、几何与敏感性表"),
    "antibody-design": ("run_antibody_design", "抗体 Fv / VHH 表征", "CDR、AggScore 与可选 Fv 斑块图"),
    "virtual-screening": ("run_virtual_screening", "Glide 与 Phase 虚拟筛选", "共识表、可选五级漏斗与药效团叠合"),
    "qikprop-admet": ("run_qikprop_admet", "QikProp 理化与 ADMET 预测", "描述符表与四宫格预警图"),
}
BASE = Path(__file__).resolve().parent / "modules"


def catalog():
    print(TARGET)
    for i, (name, (_, task, output)) in enumerate(MODULES.items(), 1):
        print(f"{i:02}  {name:19} {task} → {output}")


def check(show):
    def label(path):
        return str(path) if show else "OK (hidden)"

    print(f"Target: {TARGET}")
    errors = 0
    for key, finder in (("SCHRODINGER", require_root), ("PyMOL", require_pymol),
                        ("ASCII scratch", work_root)):
        try:
            p = finder()
            print(f"{key}: {label(p)}")
            if key == "SCHRODINGER":
                print("Detected version:", suite_version(p))
                print("run:", label(program(p, "run")))
        except OSError as exc:
            reason = str(exc) if show or not exc.filename else "Unavailable (use --show-paths)"
            print(f"{key}: {reason}")
            errors += 1
    return int(bool(errors))


def render(exe, script, cwd, expected):
    if not cwd.is_dir():
        raise FileNotFoundError("Missing result directory")
    start = time.time_ns()
    render_env = os.environ.copy()
    render_env.setdefault("RAY_H", "2350")
    subprocess.run([str(exe), "-cq", str(script)], cwd=cwd, check=True, env=render_env)
    for name in expected:
        st = (cwd / name).stat()
        if not st.st_size or st.st_mtime_ns < start - 1_000_000_000:
            raise RuntimeError(f"Missing or stale PyMOL output: {name}")


def dispatch(name, args):
    index = list(MODULES).index(name) + 1
    folder = BASE / f"s{index:02}_{name.replace('-', '_')}"
    entry, task, output = MODULES[name]
    mode = args[0] if args else ""
    help_only = any(a in ("-h", "--help") for a in args)
    if help_only:
        print(f"{TARGET} | {name} | {task} → {output}", flush=True)
        extras = {2: "--report-only DIR --output-dir OUT | --cns-only OUT",
                  3: "--report-only DIR --output-dir OUT | --cns-only OUT",
                  4: "--cns-only OUT", 5: "prepare-vhh | validate-vhh | cns-only OUT",
                  9: "compare --help (two archived disulfide rounds)",
                  10: "cns-only OUT", 11: "cns --help (five-stage screen + 3D)"}
        if index in extras:
            print("Additional modes:", extras[index], flush=True)
    root = require_root()
    launcher = str(program(root, "run"))
    env = dict(os.environ, SCHRODINGER=str(root), PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1")
    env.setdefault("CNS_SCRATCH", str(work_root()))

    def run(stem, arguments, cwd=None):
        script = folder / (stem + ".py")
        if not script.is_file():
            raise FileNotFoundError(script)
        subprocess.run([launcher, str(script), *arguments], cwd=cwd, env=env, check=True)

    if index == 9 and mode == "compare":
        run("compare_rounds", args[1:])
    elif index == 5 and mode in ("prepare-vhh", "validate-vhh"):
        run(mode.replace("-", "_"), args[1:])
    elif index in (5, 10) and mode == "cns-only":
        p = argparse.ArgumentParser(description=TARGET + " · render a validated result directory")
        p.add_argument("output", type=Path)
        dest = p.parse_args(args[1:]).output.resolve()
        if not (dest / "summary.json").is_file():
            raise FileNotFoundError("Missing summary.json in the result directory")
        expected = (["selected_prime.pdb", "reference/reference.pdb", "refined_interactions.csv"]
                    if index == 5 else ["antibody_fv_model.pdb", "01_cdr_annotations.csv",
                                        "02_surface_patches_aggscore.csv", "04_residue_contributions.csv",
                                        "03_protein_developability_descriptors.csv", "结果汇总.md"])
        for file in expected:
            if not (dest / file).is_file():
                raise FileNotFoundError(f"Missing {file} in the archived result")
        if index == 10 and (dest / "selected_prime.pdb").exists():
            raise RuntimeError("Use separate Fv and PIPER result directories.")
        views = ["projection.json", "overall.png", "detail.png", "pocket.png"]
        if index == 10:
            views.append("charge.png")
        render(require_pymol(), folder / "cns_ray.py", dest, views)
        run("cns_plate", [], dest)
        run("cns_notes", [], dest)
    elif index == 11 and mode == "cns":
        if help_only:
            run("run_cns", args[1:])
            return
        p = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
        p.add_argument("--work", type=Path, required=True)
        p.add_argument("--out", type=Path, required=True)
        opts, _ = p.parse_known_args(args[1:])
        work, out = opts.work.resolve(), opts.out.resolve()
        exe = require_pymol()
        run("run_cns", args[1:])
        render(exe, folder / "render_cns.py", work, ["virtual_screening_cns.pse",
               "projection.json", "pharmacophore.png", "whole.png", "contacts.png", "cavity.png"])
        run("plates", [str(work), str(out)])
        run("report_cns", [str(work), str(out)])
    else:
        if index in (2, 3, 4) and not help_only:
            env["CNS_PYMOL"] = str(require_pymol())
        if help_only and index in (2, 3, 4) and mode in ("--cns-only", "--report-only"):
            # argparse otherwise treats the help switch as a missing directory.
            args = ["--help", *args]
        run(entry, args)


def main(argv):
    parser = argparse.ArgumentParser(description=TARGET + " · ZY-Schrodinger skills")
    parser.add_argument("command", choices=["list", "check-env", *MODULES])
    parser.add_argument("args", nargs=argparse.REMAINDER, help="Module options, including --help")
    opts = parser.parse_args(argv)
    if opts.command in ("list", "check-env"):
        p = argparse.ArgumentParser(prog=parser.prog + " " + opts.command, description=TARGET)
        if opts.command == "check-env":
            p.add_argument("--show-paths", action="store_true", help="Print absolute local paths")
            return check(p.parse_args(opts.args).show_paths)
        p.parse_args(opts.args)
        catalog()
    else:
        dispatch(opts.command, opts.args)
    return 0


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", newline="\n")
    try:
        sys.exit(main(sys.argv[1:]))
    except subprocess.CalledProcessError as exc:
        sys.exit(exc.returncode)
    except (OSError, RuntimeError) as exc:
        sys.exit(str(exc))
