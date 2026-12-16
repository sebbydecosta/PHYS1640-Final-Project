"""Regenerate every data file and figure for the PHYS 1640 CR3BP project, in dependency order.

Usage (from the repository root):
    python run_all.py                 full run (about 6 hours on a GitHub Codespace)
    python run_all.py --list          list the steps, their estimated times and what they produce
    python run_all.py --dry-run       show what would run, without running anything
    python run_all.py --only lyap_maps,long_runs      run only these steps
    python run_all.py --skip threshold_mu3            run everything except these steps
    python run_all.py --from classify                 start at this step and run the rest
    python run_all.py --resume        continue an interrupted run: skip steps already completed
                                      in this environment and keep partial data files

What it does for each step:
  * Before running (unless --resume), moves that step's existing data files into
    previous_runs/<timestamp>/ so stale files from an earlier run or environment are never
    reused. (Several scripts resume from or merge existing files; a fresh run must not.)
  * Checks that the data files the step needs exist, and says which step makes them if not.
  * Runs each command with this Python interpreter; output goes to logs/<step>.log.
  * Writes <datafile>.meta.json next to every data file the step produced, recording the
    Python/NumPy/SciPy/Matplotlib versions, platform, git commit (if any), command and time.
  * Records the step in run_manifest.json (environment, timing, outputs, status).
Stops at the first failing command and prints the end of its log.
"""
import argparse, datetime as dt, fnmatch, glob, json, os, platform, shutil, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))
LOGS, ARCHIVE, MANIFEST, STATE = "logs", "previous_runs", "run_manifest.json", "run_all_state.json"
HEARTBEAT = 300          # seconds between "still running" lines during long commands

def py(*args):
    return [sys.executable, *map(str, args)]

# Each step: name, minutes (as measured in the final run on a GitHub Codespace), commands, data-file patterns it produces, figures it produces,
# and data files it needs from earlier steps.
STEPS = [
    dict(name="trajectories", minutes=1, cmds=[py("make_figures.py")],
         outputs=[], figures=["fig_trajectories.png", "fig_divergence.png"], needs=[]),
    dict(name="error_scaling", minutes=1,
         cmds=[py("error_scaling_run.py", "tadpole"), py("error_scaling_run.py", "chaotic"), py("fig_error_scaling.py")],
         outputs=["errscale_*.npz"], figures=["fig_error_scaling.png"], needs=[]),
    dict(name="horseshoe_long", minutes=8, cmds=[py("horseshoe_long.py")],
         outputs=["hslong_*.npz"], figures=["fig_horseshoe_long.png"], needs=[]),
    dict(name="libration", minutes=1, cmds=[py("libration_plot.py")],
         outputs=[], figures=["fig_libration.png"], needs=[]),
    dict(name="lambda_runs", minutes=2,
         cmds=[py("lambda_run.py", c) for c in ("tadpole", "bigtadpole", "horseshoe")],
         outputs=["lam_*.npz"], figures=[], needs=[]),
    dict(name="chaotic_run", minutes=3, cmds=[py("chaotic_run.py")],
         outputs=["chaotic_1.07.npz"], figures=[], needs=[]),
    dict(name="divergence", minutes=6,
         cmds=[py("divergence_run.py", c) for c in ("tadpole", "bigtadpole", "horseshoe", "chaotic")] + [py("fig_divergence_long.py")],
         outputs=["div_*.npz"], figures=["fig_divergence_long.png"],
         needs=["lam_horseshoe.npz", "chaotic_1.07.npz"]),
    dict(name="dro", minutes=19,
         cmds=[py("dro_run.py", c) for c in ("3.00262", "2.9998", "2.992")] + [py("fig_dro.py")],
         outputs=["dro_[0-9]*.npz"], figures=["fig_dro.png"], needs=["chaotic_1.07.npz"]),
    dict(name="dro_lambda", minutes=7, cmds=[py("dro_lambda.py")],
         outputs=["dro_lam_*.npz"], figures=[], needs=[]),
    dict(name="hill", minutes=1, cmds=[py("hill_check.py"), py("hill_scaling.py")],
         outputs=[], figures=["fig_hill_check.png", "fig_hill_scaling.png"], needs=[]),
    dict(name="bigtadpole_long", minutes=10,
         cmds=[py("bigtadpole_long.py", k) for k in range(8)] + [py("fig_bigtadpole_long.py")],
         outputs=["bt_seg*.npz"], figures=["fig_bigtadpole_long.png"], needs=[]),
    dict(name="bigtadpole_benettin", minutes=9, cmds=[py("bigtadpole_benettin.py")],
         outputs=["bt_benettin.npz"], figures=[], needs=[]),
    dict(name="bt_variants", minutes=29,
         cmds=[py("bt_benettin_variant.py", "1e-13", "1e-6", "tol13"),
               py("bt_benettin_variant.py", "1e-12", "1e-8", "d0e-8"),
               py("bt_benettin_variant.py", "1e-12", "1e-5", "d0e-5"),
               py("fig_bt_robustness.py")],
         outputs=["bt_benettin_*.npz"], figures=["fig_bt_robustness.png"], needs=["bt_benettin.npz"]),
    dict(name="bt_diagnose", minutes=4, cmds=[py("bt_diagnose.py")],
         outputs=["bt_libration.npy"], figures=[], needs=[f"bt_seg{k}.npz" for k in range(8)]),
    dict(name="lambda_vs_t", minutes=1, cmds=[py("fig_lambda_vs_t.py")],
         outputs=[], figures=["fig_lambda_vs_t.png"],
         needs=["lam_tadpole.npz", "lam_bigtadpole.npz", "lam_horseshoe.npz", "chaotic_1.07.npz", "bt_benettin.npz"]),
    dict(name="lyap_maps", minutes=33,
         cmds=[py("lyap_map_run.py", a, b) for a in "+-" for b in "+-"]
              + [py("lyap_map_run.py", a, b, "2.992") for a in "+-" for b in "+-"]
              + [py("fig_lyap_map.py"), py("fig_lyap_compare.py")],
         outputs=["lyapmap_*.npz"], figures=["fig_lyap_map.png", "fig_lyap_compare.png"], needs=[]),
    dict(name="long_runs", minutes=26,
         cmds=[py("long_runs.py", 0, 28), py("merge_longruns.py"), py("fig_long_runs.py")],
         outputs=["longruns_*.npy"], figures=["fig_long_runs.png"], needs=["lyapmap_+_-.npz", "lyapmap_2.992_+_-.npz"]),
    dict(name="spot_check", minutes=4, cmds=[py("spot_check.py")],
         outputs=["spot_check.npy"], figures=[], needs=[]),
    dict(name="classify", minutes=1, cmds=[py("classify.py")],
         outputs=["lyapunov_classification.csv"], figures=["fig_lyapunov_classification.png"],
         needs=["lam_tadpole.npz", "lam_bigtadpole.npz", "lam_horseshoe.npz", "bt_benettin.npz", "chaotic_1.07.npz",
                "dro_lam_3.00262.npz", "hslong_B.npz", "hslong_D.npz", "lyapmap_+_-.npz", "lyapmap_2.992_+_-.npz",
                "longruns_all.npy", "spot_check.npy"]),
    dict(name="paper_fig_regular_chaotic", minutes=1, cmds=[py("fig_regular_chaotic.py")],
         outputs=[], figures=["fig_regular_chaotic.png", "fig_regular_chaotic.pdf"],
         needs=["div_tadpole.npz", "div_horseshoe.npz", "div_chaotic.npz", "lam_tadpole.npz", "lam_horseshoe.npz",
                "chaotic_1.07.npz", "dro_lam_3.00262.npz", "lyapmap_+_-.npz", "lyapmap_+_+.npz"]),
    dict(name="threshold_mu1", minutes=79,
         cmds=[py("threshold_scan.py", "coarse", "0.94", "1.10", "0.002", "3000"),
               py("threshold_scan.py", "fine_out", "1.042", "1.062", "0.0005", "10000"),
               py("threshold_scan.py", "fine_in", "0.936", "0.956", "0.0005", "10000"),
               py("fig_threshold.py")],
         outputs=["scan_coarse.npz", "scan_fine_in.npz", "scan_fine_out.npz"], figures=["fig_threshold.png"], needs=[]),
    dict(name="threshold_mu3", minutes=117,
         cmds=[py("threshold_scan.py", "mu3_coarse", "0.95", "1.05", "0.002", "6000", "3e-4"),
               py("threshold_scan.py", "mu3_fine_out", "1.022", "1.034", "0.0005", "18000", "3e-4"),
               py("threshold_scan.py", "mu3_fine_in", "0.966", "0.978", "0.0005", "18000", "3e-4"),
               py("threshold_scan.py", "mu3_onset_out", "1.042", "1.050", "0.0005", "18000", "3e-4"),
               py("threshold_scan.py", "mu3_onset_in", "0.954", "0.962", "0.0005", "18000", "3e-4"),
               py("fig_threshold_scaling.py")],
         outputs=["scan_mu3_*.npz"], figures=["fig_threshold_scaling.png"],
         needs=["scan_coarse.npz", "scan_fine_in.npz", "scan_fine_out.npz"]),
    dict(name="paper_fig_chaos_threshold", minutes=1, cmds=[py("fig_chaos_threshold.py")],
         outputs=[], figures=["fig_chaos_threshold.png", "fig_chaos_threshold.pdf"],
         needs=["scan_coarse.npz", "scan_fine_in.npz", "scan_fine_out.npz", "scan_mu3_coarse.npz", "scan_mu3_fine_in.npz",
                "scan_mu3_fine_out.npz", "scan_mu3_onset_in.npz", "scan_mu3_onset_out.npz"]),
]
BY_NAME = {s["name"]: s for s in STEPS}

def environment():
    env = {"python": platform.python_version(), "implementation": platform.python_implementation(),
           "platform": platform.platform(), "machine": platform.machine()}
    for mod in ("numpy", "scipy", "matplotlib"):
        try: env[mod] = __import__(mod).__version__
        except Exception: env[mod] = None
    try:
        env["git_commit"] = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                                           timeout=10).stdout.strip() or None
        # "dirty" = uncommitted changes to code or pins only (regenerated figures and data don't count)
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True, timeout=10).stdout
        changed = [l[3:].strip() for l in dirty.splitlines() if l.strip()]
        env["git_dirty"] = any(f.endswith(".py") or f == "requirements.txt" for f in changed) if env["git_commit"] else None
    except Exception:
        env["git_commit"] = env["git_dirty"] = None
    return env

def check_pins(env):
    """Warn (do not fail) if installed versions differ from requirements.txt."""
    if not os.path.exists("requirements.txt"): return []
    warn = []
    for line in open("requirements.txt"):
        line = line.split("#")[0].strip()
        if "==" in line:
            pkg, ver = [x.strip() for x in line.split("==", 1)]
            if env.get(pkg) and env[pkg] != ver: warn.append(f"{pkg} {env[pkg]} installed, requirements.txt pins {ver}")
    return warn

def files_for(patterns):
    return sorted({f for p in patterns for f in glob.glob(p) if not f.endswith(".meta.json")})

def producer_of(fname):
    for s in STEPS:
        if any(fnmatch.fnmatch(fname, p) for p in s["outputs"]): return s["name"]
    return "?"

def load_json(path, default):
    try:
        with open(path) as fh: return json.load(fh)
    except Exception: return default

def save_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh: json.dump(obj, fh, indent=2)
    os.replace(tmp, path)

def select(args):
    names = [s["name"] for s in STEPS]
    sel = names
    if args.only: sel = [n.strip() for n in args.only.split(",")]
    if args.from_step: sel = names[names.index(args.from_step):] if args.from_step in names else None
    if sel is None or any(n not in BY_NAME for n in sel):
        bad = args.from_step if sel is None else [n for n in sel if n not in BY_NAME]
        sys.exit(f"Unknown step(s): {bad}. Use --list to see step names.")
    if args.skip:
        skip = [n.strip() for n in args.skip.split(",")]
        unknown = [n for n in skip if n not in BY_NAME]
        if unknown: sys.exit(f"Unknown step(s) in --skip: {unknown}")
        sel = [n for n in sel if n not in skip]
    return [n for n in names if n in sel]          # keep dependency order

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--list", action="store_true", help="list steps and exit")
    ap.add_argument("--dry-run", action="store_true", help="show what would run")
    ap.add_argument("--only", help="comma-separated step names to run")
    ap.add_argument("--skip", help="comma-separated step names to skip")
    ap.add_argument("--from", dest="from_step", help="start at this step")
    ap.add_argument("--resume", action="store_true", help="skip completed steps; keep existing data files")
    args = ap.parse_args()
    os.chdir(ROOT)

    if args.list:
        total = 0
        for s in STEPS:
            total += s["minutes"]
            outs = ", ".join(s["outputs"] + s["figures"]) or "-"
            print(f"{s['name']:<20} ~{s['minutes']:>3} min   {outs}")
        print(f"{'total':<20} ~{total:>3} min (~{total/60:.1f} h)")
        return

    steps = select(args)
    env = environment()
    state = load_json(STATE, {}) if args.resume else {}
    if args.resume and state.get("environment", {}).get("numpy") not in (None, env["numpy"]):
        print("Note: the saved state is from a different environment; completed steps will still be skipped.")
    todo = [n for n in steps if not (args.resume and n in state.get("completed", []))]
    est = sum(BY_NAME[n]["minutes"] for n in todo)
    print(f"Python {env['python']}, NumPy {env['numpy']}, SciPy {env['scipy']}, Matplotlib {env['matplotlib']}"
          + (f", git {env['git_commit'][:10]}{' (uncommitted changes)' if env['git_dirty'] else ''}" if env["git_commit"] else ""))
    for w in check_pins(env): print(f"WARNING: {w}")
    print(f"{len(todo)} step(s) to run, estimated ~{est} min:", ", ".join(todo) or "none")
    if args.dry_run:
        for n in todo:
            s = BY_NAME[n]
            print(f"\n[{n}]")
            if not args.resume and files_for(s["outputs"]): print(f"  would archive: {', '.join(files_for(s['outputs']))}")
            for c in s["cmds"]: print("  $ " + " ".join(os.path.basename(c[0]) if i == 0 else c[i] for i in range(len(c))))
        return
    if not todo: return
    scripts = sorted({c[1] for n in todo for c in BY_NAME[n]["cmds"]})
    absent = [f for f in scripts if not os.path.exists(f)]
    if absent:
        sys.exit("These scripts are missing from this folder, so the run would fail partway:\n   "
                 + "\n   ".join(absent) + "\nAdd them (latest versions) and try again.")

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    os.makedirs(LOGS, exist_ok=True)
    manifest = load_json(MANIFEST, {"runs": []})
    run = {"started": dt.datetime.now().isoformat(timespec="seconds"), "environment": env, "args": vars(args), "steps": []}
    manifest["runs"].append(run)
    if not args.resume: state = {"environment": env, "completed": []}
    state["environment"] = env

    for i, name in enumerate(todo, 1):
        s = BY_NAME[name]
        missing = [f for f in s["needs"] if not glob.glob(f)]
        if missing:
            print(f"\n[{i}/{len(todo)}] {name}: missing input data:")
            for f in missing: print(f"   {f}  (made by step '{producer_of(f)}')")
            run["steps"].append({"name": name, "status": "missing inputs", "missing": missing}); save_json(MANIFEST, manifest)
            sys.exit(1)
        if not args.resume:
            old = files_for(s["outputs"])
            if old:
                dest = os.path.join(ARCHIVE, stamp); os.makedirs(dest, exist_ok=True)
                for f in old:
                    shutil.move(f, os.path.join(dest, f))
                    if os.path.exists(f + ".meta.json"): shutil.move(f + ".meta.json", os.path.join(dest, f + ".meta.json"))
        print(f"\n[{i}/{len(todo)}] {name}  (~{s['minutes']} min)", flush=True)
        t_start = time.time(); log = os.path.join(LOGS, f"{name}.log")
        rec = {"name": name, "started": dt.datetime.now().isoformat(timespec="seconds"),
               "commands": [" ".join(c[1:]) for c in s["cmds"]]}
        with open(log, "w") as fh:
            for c in s["cmds"]:
                label = " ".join(c[1:]); print(f"   $ python {label}", flush=True)
                fh.write(f"$ python {label}\n"); fh.flush()
                t0 = time.time(); next_beat = t0 + HEARTBEAT
                p = subprocess.Popen(c, cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT)
                while p.poll() is None:          # periodic terminal output keeps cloud IDEs (e.g. Codespaces) from idling out
                    time.sleep(1)
                    if time.time() >= next_beat:
                        print(f"     ... still running ({(time.time()-t0)/60:.0f} min so far)", flush=True)
                        next_beat += HEARTBEAT
                fh.write(f"[exit {p.returncode}, {time.time()-t0:.0f}s]\n\n"); fh.flush()
                if p.returncode != 0:
                    print(f"\nFAILED: python {label} (exit {p.returncode}). Last lines of {log}:")
                    fh.flush()
                    with open(log) as rh: print("".join(rh.readlines()[-20:]))
                    rec.update(status="failed", failed_command=label, seconds=round(time.time()-t_start))
                    run["steps"].append(rec); save_json(MANIFEST, manifest); save_json(STATE, state)
                    print("Fix the problem, then rerun with --resume to continue from this step.")
                    sys.exit(1)
        made = [f for f in files_for(s["outputs"]) if os.path.getmtime(f) >= t_start - 1]
        if s["outputs"] and not made:
            print(f"\nFAILED: step '{name}' finished but wrote none of its expected data files ({', '.join(s['outputs'])}).\n"
                  f"Later steps need them. The script may be an older version; check it against the latest copy.")
            rec.update(status="no data written", seconds=round(time.time()-t_start))
            run["steps"].append(rec); save_json(MANIFEST, manifest); save_json(STATE, state)
            sys.exit(1)
        for f in made:
            save_json(f + ".meta.json", {"file": f, "step": name, "commands": rec["commands"],
                                         "created": dt.datetime.fromtimestamp(os.path.getmtime(f)).isoformat(timespec="seconds"),
                                         **{k: env[k] for k in ("python", "numpy", "scipy", "matplotlib", "platform", "git_commit", "git_dirty")}})
        figs_missing = [f for f in s["figures"] if not (os.path.exists(f) and os.path.getmtime(f) >= t_start - 1)]
        for f in figs_missing: print(f"   WARNING: expected figure {f} was not (re)created")
        rec.update(status="ok", seconds=round(time.time()-t_start), data_files=made,
                   figures=[f for f in s["figures"] if f not in figs_missing])
        run["steps"].append(rec); state["completed"].append(name)
        save_json(MANIFEST, manifest); save_json(STATE, state)
        print(f"   done in {rec['seconds']/60:.1f} min; {len(made)} data file(s), {len(rec['figures'])} figure(s)", flush=True)
    run["finished"] = dt.datetime.now().isoformat(timespec="seconds"); save_json(MANIFEST, manifest)
    print(f"\nAll {len(todo)} step(s) finished. Provenance: {MANIFEST} and *.meta.json next to each data file.")

if __name__ == "__main__":
    main()
