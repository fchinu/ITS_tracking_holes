import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

# Cores this script may use: the runner's CPU limit, the transport workers, the LUT build.
N_CORES = 72

# GTRK's ITS pp settings (f3sch/gtrk keys/its-pp.keys, trial 1173).
GTRK_ITS_KEYS = ";".join([
    "GTRKRecoITS.sliceWidthPS=0",
    "GTRKRecoITS.iterationMinPtGeV=[0.201976,0.0883848,0.39164,0.172078,0.0846937]",
    "GTRKRecoITS.iterationMinClusters=[7,7,4,4,4]",
    "GTRKRecoITS.iterationMaxKinks=[2,1,0,0,1]",
    "GTRKRecoITS.iterationSkipLinks=[0,0,0,0,0]",
    "GTRKRecoITS.iterationRoadEndLayers=[72,120,72,120,72]",
    "GTRKRecoITS.iterationClusterMinPtGeV=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,"
    "0,0,0,0,0,0,0,0,0,0,0.0982537,0.775533,0.404082,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.0309306,0.0599951,"
    "0.720594,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.0846708,1.73527,0.0223762,0,0,0,0,0,0,0,0,0,0,0]",
    "GTRKRecoITS.iterationFollow=[0,0,0,0,0]",
    "GTRKRecoITS.iterationSharedInnermost=[0,0,0,0,0]",
])

# For the passes with the track follow: GTRK_ITS_KEYS' five iterations unchanged, without the
# follow, then a sixth that follows every earlier iteration's tracks (iterationFollowEarlier).
# The sixth has no pT floors by cluster count: a floor applies after the follow, so a track the
# follow lengthens would meet the longer tracks' floor and be dropped. Its own seeding is the
# strictest of the earlier ones at their lowest pT (7 clusters at 0.0847 GeV): it adds few roads.
GTRK_ITS_KEYS_FOLLOW_LAST = ";".join([
    "GTRKRecoITS.sliceWidthPS=0",
    "GTRKRecoITS.iterationMinPtGeV=[0.201976,0.0883848,0.39164,0.172078,0.0846937,0.0846937]",
    "GTRKRecoITS.iterationMinClusters=[7,7,4,4,4,7]",
    "GTRKRecoITS.iterationMaxKinks=[2,1,0,0,1,0]",
    "GTRKRecoITS.iterationSkipLinks=[0,0,0,0,0,0]",
    "GTRKRecoITS.iterationRoadEndLayers=[72,120,72,120,72,0]",
    "GTRKRecoITS.iterationClusterMinPtGeV=[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,"
    "0,0,0,0,0,0,0,0,0,0,0.0982537,0.775533,0.404082,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.0309306,0.0599951,"
    "0.720594,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.0846708,1.73527,0.0223762,0,0,0,0,0,0,0,0,0,0,0,"
    "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]",
    "GTRKRecoITS.iterationFollow=[0,0,0,0,0,1]",
    "GTRKRecoITS.iterationFollowEarlier=[0,0,0,0,0,1]",
    "GTRKRecoITS.iterationSharedInnermost=[0,0,0,0,0,0]",
])

# GTRK's material LUT: built from the sample's aligned geometry (the CCDB has none) and served
# from the local CCDB cache as ITS/Param/MatLUT.
GTRK_LUT_STAGE = "gtrkmatlut"
GTRK_LUT_PATH = "ITS/Param/MatLUT"
GTRK_LUT_THREADS = N_CORES

# The dead run's ITS dead chips (dead_map_builder/build_deadmap.cxx), an ITS/Calib/TimeDeadMap
# served from a CCDB snapshot directory of its own to the digitiser and to GTRK.
DEAD_MAP_FILE = Path(__file__).resolve().parent.parent / "dead_map_builder" / "deadmap.root"
DEAD_MAP_PATH = "ITS/Calib/TimeDeadMap"

# O2DPG's configuration overrides, next to this script.
USER_CONFIG = Path(__file__).resolve().parent / "user_config.json"


def add_condition_remap(cmd: str, stage_name: str, remap: str) -> str:
    """Append --condition-remap `remap` inside a stage's taskwrapper '...' command."""
    if not cmd.endswith("'"):
        raise RuntimeError(f"stage '{stage_name}': command is not a quoted taskwrapper call")
    return cmd[:-1] + f' --condition-remap "{remap}"' + "'"


def use_dead_map_in_digitisation(data: dict, dead_map_ccdb: str):
    """Every itsdigi stage reads ITS/Calib/TimeDeadMap from `dead_map_ccdb`."""
    n = 0
    for stage in data["stages"]:
        if re.fullmatch(r"itsdigi_\d+", stage["name"]):
            stage["cmd"] = add_condition_remap(stage["cmd"], stage["name"], f"file://{dead_map_ccdb}={DEAD_MAP_PATH}")
            n += 1
            print(f"Stage '{stage['name']}': dead map from {dead_map_ccdb}")
    if n == 0:
        raise RuntimeError("no itsdigi stage found for the dead map")


def use_gtrk_its_reco(data: dict, gtrk_keys: str, lut_ccdb: str | None = None, dead_map_ccdb: str | None = None):
    """Replace O2's ITS tracking by GenericTracking's in every itsreco stage.

    O2's o2-its-reco-workflow keeps only the clustering (--disable-tracking, o2clus_its.root with
    MC labels), then o2-gtrk-its-reco-workflow tracks those clusters and writes O2's formats
    (o2trac_its.root).

    lut_ccdb: a CCDB snapshot directory that already holds GTRK's ITS material LUT. If None, a
    one-off stage builds the LUT into this workflow's own CCDB cache before any itsreco runs.
    dead_map_ccdb: if given, GTRK takes the dead chips (GTRKRecoITS.useDeadChips) from the
    ITS/Calib/TimeDeadMap in that directory.
    """
    stages = data["stages"]
    init = next(s for s in stages if s["name"] == "__global_init_task__")
    ccdb_cache = init["env"]["ALICEO2_CCDB_LOCALCACHE"]

    if lut_ccdb is None:
        lut_ccdb = ccdb_cache
        geom_stage = next(s for s in stages if s["name"].startswith("geomprefetch"))
        lut_dir = f"{ccdb_cache}/{GTRK_LUT_PATH}"
        lut_cmd = (
            f"mkdir -p {lut_dir} && "
            f"${{O2_ROOT}}/bin/o2-gtrk-build-matlut -d ITS --geometry o2sim_geometry-aligned.root "
            f"-o {lut_dir}/snapshot.root -j {GTRK_LUT_THREADS}"
        )
        stages.append({
            "name": GTRK_LUT_STAGE,
            "cmd": f". ${{O2_ROOT}}/share/scripts/jobutils2.sh; taskwrapper {GTRK_LUT_STAGE}.log '{lut_cmd}'",
            "needs": [geom_stage["name"]],
            "resources": {"cpu": GTRK_LUT_THREADS, "relative_cpu": None, "mem": 4000},
            "timeframe": -1,
            "labels": [],
            "cwd": geom_stage.get("cwd", "./"),
        })
        lut_needs = [GTRK_LUT_STAGE]
    else:
        lut_needs = []

    remap = f"file://{lut_ccdb}={GTRK_LUT_PATH}"
    if dead_map_ccdb is not None:
        gtrk_keys += ";GTRKRecoITS.useDeadChips=true"
        remap += f";file://{dead_map_ccdb}={DEAD_MAP_PATH}"

    n_replaced = 0
    for stage in stages:
        if not re.fullmatch(r"itsreco_\d+", stage["name"]):
            continue
        cmd = stage["cmd"]

        # The timeframe's HBFUtils, as the digitiser had them; GTRK must see the same TF timing.
        hbf = ";".join(re.findall(r"HBFUtils\.\w+=[^;\"]*", cmd))
        not_after = re.search(r"--condition-not-after\s+(\S+)", cmd)

        cmd, n = re.subn(r"--tracking-mode\s+\S+", "--disable-tracking", cmd)
        if n != 1:
            raise RuntimeError(f"stage '{stage['name']}': no --tracking-mode to replace; O2DPG changed?")

        gtrk_cmd = (
            "${O2_ROOT}/bin/o2-gtrk-its-reco-workflow -b --run"
            + (f" --condition-not-after {not_after.group(1)}" if not_after else "")
            + f' --configKeyValues "{hbf};{gtrk_keys}"'
            + f' --condition-remap "{remap}"'
        )
        # The command is a taskwrapper '...' string: chain GTRK inside the quotes.
        if not cmd.endswith("'"):
            raise RuntimeError(f"stage '{stage['name']}': command is not a quoted taskwrapper call")
        stage["cmd"] = cmd[:-1] + " && " + gtrk_cmd + "'"
        stage["needs"] = stage.get("needs", []) + lut_needs
        n_replaced += 1
        print(f"Stage '{stage['name']}': ITS tracking replaced by GTRK")

    if n_replaced == 0:
        raise RuntimeError("no itsreco stage found to replace")


def filter_config(input_file: str, output_file: str, gtrk_keys: str | None = None,
                  lut_ccdb: str | None = None, digi_dead_map_ccdb: str | None = None,
                  reco_dead_map_ccdb: str | None = None):
    """digi_dead_map_ccdb: the digitiser's dead chips (the detector); reco_dead_map_ccdb: GTRK's
    (dead-chip aware reconstruction). Each a CCDB snapshot directory holding ITS/Calib/TimeDeadMap."""
    # Keep stages whose name includes one of these substrings
    accepted_names = [
        "__global_init_task__",
        "grpcreate",
        "precollcontext",
        "sim_alignment",
        "qedsim",
        "linkGRP",
        "geomprefetch",
        "gensgnconf",
        "sgngen",
        "sgnsim",
        "digicontext",
        "itsdigi",
        "itsrec"
    ]

    # Append rules: stage_name_substring -> text to append to 'cmd'
    append_map = {
        "sim_alignment": " --onlyDet ITS",
        "sgnsim": " -m ITS",
    }

    # Replace rules: stage_name_substring -> (pattern, replacement)
    replace_map = {
        "qedsim": (r"-m\s+ITS\s+MFT\s+FT0\s+FV0\s+FDD", "-m ITS"),
        "sgnsim": (r"--skipModules ZDC", ""),
    }

    # --- Load JSON ---
    with open(input_file, "r", encoding="utf-8") as f:
        data = json.load(f)

    # --- Helper: substring match ---
    def matches_any(name: str, accepted):
        """True if any of the accepted substrings appears in the name."""
        if not name:
            return False
        name_lower = name.lower()
        return any(acc.lower() in name_lower for acc in accepted)

    # --- Filter and modify 'stages' ---
    if "stages" in data and isinstance(data["stages"], list):
        filtered_stages = []
        for stage in data["stages"]:
            name = stage.get("name", "")
            if matches_any(name, accepted_names):
                cmd = stage.get("cmd", "")

                # Apply replacement rule if stage name *contains* any key
                for key, (pattern, repl) in replace_map.items():
                    if key.lower() in name.lower():
                        new_cmd = re.sub(pattern, repl, cmd)
                        if new_cmd != cmd:
                            print(f"Replaced pattern for stage '{name}' (rule: '{key}')")
                        cmd = new_cmd

                # Apply append rule if stage name *contains* any key
                for key, append_text in append_map.items():
                    if key.lower() in name.lower():
                        if append_text.strip() not in cmd:
                            if cmd.endswith("'"):
                                cmd = cmd[:-1] + append_text + "'"
                            else:
                                cmd = cmd + append_text
                            print(f"Appended text for stage '{name}' (rule: '{key}')")

                stage["cmd"] = cmd
                filtered_stages.append(stage)

        data["stages"] = filtered_stages

    if digi_dead_map_ccdb is not None:
        use_dead_map_in_digitisation(data, digi_dead_map_ccdb)
    if gtrk_keys is not None:
        use_gtrk_its_reco(data, gtrk_keys, lut_ccdb, reco_dead_map_ccdb)
    elif reco_dead_map_ccdb is not None:
        raise RuntimeError("dead-chip aware reconstruction needs GTRK (--its-reco gtrk)")

    # --- Save filtered JSON ---
    with open(output_file, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)

    print(f"Filtered and modified JSON saved to {output_file}")


# run_qa.py's outputs: of the run they were made from, not of its copy (which is reconstructed again).
QA_OUTPUTS = ("gtrk_qa.root", "gtrk_qa.log")


def copy_run(src: Path, dst: Path, top: bool = True):
    """dst as a copy of the run in src (symlinks kept as symlinks), except its simulation.log and
    the QA outputs (an earlier copy's are removed).
    Over an earlier copy: files and symlinks are replaced; a symlink is never written through."""
    dst.mkdir(parents=True, exist_ok=True)
    for entry in os.scandir(src):
        if top and entry.name == "simulation.log":
            continue
        target = dst / entry.name
        if entry.name in QA_OUTPUTS:
            if target.is_file() and not target.is_symlink():
                target.unlink()
            continue
        if entry.is_symlink():
            if target.is_symlink() or target.is_file():
                target.unlink()
            os.symlink(os.readlink(entry.path), target)
        elif entry.is_dir():
            copy_run(Path(entry.path), target, top=False)
        else:
            if target.is_symlink():
                target.unlink()
            shutil.copy2(entry.path, target)


def dead_map_snapshot(run_dir: Path, dead_map_file: Path = DEAD_MAP_FILE) -> Path:
    """The dead map as a CCDB snapshot directory of the run's own (a copy: the run keeps the map it used)."""
    if not dead_map_file.is_file():
        raise FileNotFoundError(f"no dead map at {dead_map_file}; run dead_map_builder/build_deadmap.cxx")
    ccdb = (run_dir / "deadmap_ccdb").resolve()
    (ccdb / DEAD_MAP_PATH).mkdir(parents=True, exist_ok=True)
    shutil.copy2(dead_map_file, ccdb / DEAD_MAP_PATH / "snapshot.root")
    return ccdb


def main(n_timeframes: int, n_workers: int, n_sigevents: int, its_reco: str, from_pass: int = 1,
         out_dir: str = "simulations/outputs/sim", lut: str | None = None, dead_map: str | None = None):
    o2dpg_root = os.environ.get("O2DPG_ROOT")
    o2_root = os.environ.get("O2_ROOT")

    if not o2dpg_root or not o2_root:
        print("Error: O2DPG_ROOT and O2_ROOT must be set in the environment.")
        exit(1)

    if not USER_CONFIG.is_file():
        raise FileNotFoundError(f"no O2DPG configuration overrides at {USER_CONFIG}")

    sim_options = [
        "-col", "pp",
        "-gen", "pythia8pp",
        "-e", "TGeant4",
        "-eCM", "13600",
        "-seed", "42",
        "-tf", str(n_timeframes),
        "-ns", str(n_sigevents),
        "-interactionRate", "500000",
        "-run", "300000",
        "-j", str(n_workers),
        "-confKey", "Diamond.width[2]=6.",
        "--overwrite-config", str(USER_CONFIG),
        "--orbits-early", "0",
        "--first-orbit", "0",
        "--no-combine-smaller-digi",
        "--readoutDets", "ITS",
    ]

    dead_map_file = Path(dead_map).resolve() if dead_map else DEAD_MAP_FILE

    workflow_gen_cmd = [f"{o2dpg_root}/MC/bin/o2dpg_sim_workflow.py"] + sim_options
    gtrk_keys = GTRK_ITS_KEYS if its_reco == "gtrk" else None

    base_dir = Path(out_dir)
    base_dir.mkdir(parents=True, exist_ok=True)

    # An existing GTRK LUT (same O2, same geometry): copied into the sample as a CCDB snapshot
    # directory of its own, and no LUT stage. Without it, pass 1 builds the LUT.
    # A sample that already holds a given LUT (an earlier run with --lut) keeps it.
    given_lut_ccdb = None
    sample_lut_ccdb = (base_dir / "gtrk_lut").resolve()
    if lut is not None and its_reco == "gtrk":
        if not Path(lut).is_file():
            raise FileNotFoundError(f"no LUT at {lut}")
        given_lut_ccdb = sample_lut_ccdb
        (given_lut_ccdb / GTRK_LUT_PATH).mkdir(parents=True, exist_ok=True)
        snapshot = given_lut_ccdb / GTRK_LUT_PATH / "snapshot.root"
        if not (snapshot.is_file() and os.path.samefile(lut, snapshot)):
            shutil.copy2(lut, snapshot)
    elif (sample_lut_ccdb / GTRK_LUT_PATH / "snapshot.root").is_file():
        given_lut_ccdb = sample_lut_ccdb

    def generate_workflow(run_dir: Path, keys: str | None = gtrk_keys, **filter_opts):
        """O2DPG's workflow in run_dir (its CCDB cache run_dir/ccdb), then filtered."""
        with open(run_dir / "simulation.log", "w") as log_file:
            subprocess.run(workflow_gen_cmd, cwd=run_dir, check=True, stdout=log_file, stderr=log_file)
        filter_config(str(run_dir / "workflow.json"), str(run_dir / "filtered_workflow.json"), keys,
                      **filter_opts)

    def run_workflow(run_dir: Path, cpu_limit: int, rerun_from: str | None = None):
        """The filtered workflow up to itsreco. A run copied from another has every stage's
        <task>.log_done: rerun_from reruns that stage and everything depending on it."""
        with open(run_dir / "simulation.log", "a") as log_file:
            subprocess.run([
                "nice", "-n", "19",
                f"{o2dpg_root}/MC/bin/o2_dpg_workflow_runner.py",
                "-f", "filtered_workflow.json",
                "-tt", "itsreco",
                *(["--rerun-from", rerun_from] if rerun_from else []),
                "--cpu-limit", str(cpu_limit),
                "--optimistic-resources",
                "-k"
                ], cwd=run_dir, check=True, stdout=log_file, stderr=log_file)

    # from_pass: start at that pass, the earlier passes' outputs taken as they are on disk.
    dir_ideal = base_dir / "ideal"
    dir_dead = base_dir / "dead"

    # --- Pass 1: ideal detector, reconstruction unaware of dead chips ---
    # Generation, transport, digitisation, reconstruction; builds GTRK's material LUT.
    if from_pass <= 1:
        dir_ideal.mkdir(parents=True, exist_ok=True)
        generate_workflow(dir_ideal, lut_ccdb=str(given_lut_ccdb) if given_lut_ccdb else None)
        run_workflow(dir_ideal, cpu_limit=N_CORES)

    # GTRK's LUT for the other passes: the given one, or the ideal run's (same geometry).
    lut_ccdb = given_lut_ccdb if given_lut_ccdb else (dir_ideal / "ccdb").resolve()
    if its_reco == "gtrk" and not (lut_ccdb / GTRK_LUT_PATH / "snapshot.root").is_file():
        raise FileNotFoundError(f"no GTRK LUT in {lut_ccdb}; the ideal run should have built it")

    # --- Pass 2: dead chips in the digitiser, reconstruction unaware of them ---
    # The ideal run's hits (same seed), digitisation and reconstruction again.
    if from_pass <= 2:
        copy_run(dir_ideal, dir_dead)
        dead_map_ccdb = dead_map_snapshot(dir_dead, dead_map_file)
        generate_workflow(dir_dead, lut_ccdb=str(lut_ccdb), digi_dead_map_ccdb=str(dead_map_ccdb))
        run_workflow(dir_dead, cpu_limit=N_CORES, rerun_from="itsdigi")

    if its_reco != "gtrk":
        print("Passes 3 and 4 (GTRK's follow) need GTRK: skipped")
        return
    if not (dir_dead / "filtered_workflow.json").is_file():
        raise FileNotFoundError(f"no pass 2 in {dir_dead}: passes 3 and 4 take its digits")
    follow_keys = GTRK_ITS_KEYS_FOLLOW_LAST

    # --- Pass 3: dead chips in the digitiser, reconstruction unaware of them, with the follow ---
    # Pass 2's digits, the reconstruction again with a last iteration following every track.
    if from_pass <= 3:
        dir_follow = base_dir / "dead_followlast"
        copy_run(dir_dead, dir_follow)
        dead_map_ccdb = dead_map_snapshot(dir_follow, dead_map_file)
        generate_workflow(dir_follow, keys=follow_keys, lut_ccdb=str(lut_ccdb),
                          digi_dead_map_ccdb=str(dead_map_ccdb))
        run_workflow(dir_follow, cpu_limit=N_CORES, rerun_from="itsreco")

    # --- Pass 4: dead chips in the digitiser, dead-chip aware reconstruction with the follow ---
    # Pass 2's digits, the reconstruction again with a last iteration following every track, and
    # GTRKRecoITS.useDeadChips with the same map.
    if from_pass <= 4:
        dir_aware = base_dir / "dead_aware_followlast"
        copy_run(dir_dead, dir_aware)
        dead_map_ccdb = dead_map_snapshot(dir_aware, dead_map_file)
        generate_workflow(dir_aware, keys=follow_keys, lut_ccdb=str(lut_ccdb),
                          digi_dead_map_ccdb=str(dead_map_ccdb), reco_dead_map_ccdb=str(dead_map_ccdb))
        run_workflow(dir_aware, cpu_limit=N_CORES, rerun_from="itsreco")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run ITS simulations.")
    parser.add_argument("--tf", "-tf", type=int, default=1, help="Number of timeframes to simulate")
    parser.add_argument("--nw", "-w", type=int, default=N_CORES, help="Number of workers")
    parser.add_argument("--ns", "-s", type=int, default=500, help="Number of signal events")
    parser.add_argument("--its-reco", choices=["gtrk", "o2"], default="gtrk",
                        help="ITS tracking in the itsreco stage: GenericTracking (default) or O2's")
    parser.add_argument("--from-pass", type=int, choices=[1, 2, 3, 4], default=1,
                        help="start at this pass; the earlier passes' outputs are taken from disk")
    parser.add_argument("--out-dir", default="simulations/outputs/sim",
                        help="the passes' parent directory (a fresh one for a new sample)")
    parser.add_argument("--lut", help="an existing GTRK ITS LUT (snapshot.root) for the same O2 and geometry: "
                                      "no LUT build")
    parser.add_argument("--dead-map", help=f"the dead chips' TimeDeadMap (ccdb_object) for passes 2-4 "
                                           f"(default {DEAD_MAP_FILE.relative_to(DEAD_MAP_FILE.parent.parent)})")
    args = parser.parse_args()

    main(args.tf, args.nw, args.ns, args.its_reco, args.from_pass, args.out_dir, args.lut, args.dead_map)
