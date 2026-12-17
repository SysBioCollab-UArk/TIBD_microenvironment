"""Joint Canon + Bennett driver. Install alongside param_calibration.py."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from merge_canon_bennett import MERGED, IDS, read_table, validate


def options():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=["check-data", "preflight", "run", "resume"])
    ap.add_argument("--output", type=Path, help="Separate checkpoint directory for run/resume")
    ap.add_argument("--canon", type=float, default=2.0, help="External model amount in every Canon arm")
    ap.add_argument("--bennett", type=float, default=1.0, help="Direct intratibial model amount")
    args = ap.parse_args()
    if not (0 < args.canon < float("inf") and 0 < args.bennett < float("inf")):
        ap.error("Use finite positive tumor amounts")
    if args.mode in ("run","resume") and args.output is None:
        ap.error("--output is required for run/resume")
    return args


def setup(args):
    import numpy as np
    import pandas as pd
    import sympy
    from MODELS.TIBD_PopD_v1 import model
    from MODULES.perturbations import (add_RANKLi_components, add_tumor_RANK_components,
                                      add_tumor_migration_components)
    from param_calibration import ParameterCalibration
    from pysb import Expression
    from pysb.simulator import ScipyOdeSimulator
    from SIM_PROTOCOLS.sim_protocols import SequentialInjections, ScaleBkProtocol, Canon2008Protocol

    add_RANKLi_components()
    add_tumor_RANK_components(tumorK_migration=True)
    add_tumor_migration_components()
    Expression('Tumor_BLI', sympy.log(model.observables['Tumor_tot'], 10))
    Expression('OC_score', model.observables['C_obs'])
    solver = ScipyOdeSimulator(model)
    names = {str(s) for s in model.species}
    outside, inside = "TumorK_out()", "TumorK(state='u')"
    if not {outside, inside, "RANKLi()"}.issubset(names):
        raise RuntimeError(f"Verify PySB species: {sorted(s for s in names if 'Tumor' in s or 'RANKLi' in s)}")
    df = pd.read_csv(MERGED)
    def canon_events(day=None, dose=None):
        source = (outside, args.canon)
        if day is None:
            return {0: source}
        drug = ("RANKLi()", dose)
        return {0: [source, drug]} if day == 0 else {0: source, day: drug}

    protocols = []
    raw_arms = []
    for name, events in zip(IDS[:4], [canon_events(), canon_events(0,10),
                                      canon_events(7,1), canon_events(7,10)]):
        raw = SequentialInjections(solver, t_equil=5000, time_perturb_value=events)
        raw_arms.append(raw)
        subset = df.loc[df.expt_id == name, ["observable", "time", "average"]]
        protocols.append(ScaleBkProtocol(raw, ["Tumor_BLI"], subset))
    protocols.append(Canon2008Protocol(solver, t_equil=5000, time_perturb_value=[
        canon_events(), canon_events(0,1), canon_events(0,10)]))
    # Direct, initially ligand-unbound RANK-positive tumor in bone. No BLI scaling.
    protocols.append(SequentialInjections(solver, t_equil=5000,
                                          time_perturb_value={0: (inside, args.bennett)}))
    custom_priors = {'N': ('uniform', 0.3)}
    no_sample = ['R_0', 'B_0', 'C_0', 'f0', 'IL', 'IO', 'IP_const', 'Bone_0', 'Tumor_0', 'CC_ON', 'nB', 'nC', 'ALLEE_ON',
                 'A', 'Bisphos_0', 'RANKLi_0', 'TumorK_0', 'k_T_adapt', 'TumorK_out_0', 'Tumor_out_0']
    obs_labels = {'Bone_tot': 'bone density', 'C_obs': 'osteoclasts', 'OB_tot': 'osteoblasts', 'Tumor_tot': 'tumor cells'}
    cal = ParameterCalibration(model, str(MERGED), protocols, priors=custom_priors,
                               no_sample=no_sample, param_expts_map=None)
    if list(cal.experiments) != IDS:
        raise RuntimeError(f"Check experiment order before sampling: {cal.experiments}")
    expected = {"OB_tot","C_obs","Bone_tot","Tumor_tot"}
    if set(cal.like_data[5]) != expected:
        raise RuntimeError("Missing Bennett likelihood terms")
    print("Sampled dimensions:", len(cal.sampled_params_list), flush=True)
    if args.mode == "preflight":
        nominal = np.array([par.value for par in model.parameters])
        # Shared parameters only, ordered as the calibration object's sample vector.
        point = np.full(len(cal.sampled_params_list), np.nan)
        point[cal.samples_idxs[0]] = np.log10(nominal[cal.parameter_idxs])
        if not np.isfinite(point).all():
            raise ValueError("Check sampled parameter centers")
        # SequentialInjections runs earlier perturbations before the first requested output.
        # Compare its observed-only grid against an explicit day-zero grid.
        for i, raw in enumerate(raw_arms):
            times = np.asarray(cal.tdata[i], dtype=float)
            observed = raw.run(times, nominal.copy())
            full = raw.run(np.unique(np.r_[0., times]), nominal.copy())
            for obs in ("Tumor_tot", "Bone_tot"):
                y = np.asarray(observed[obs])
                ref = np.asarray(full[obs])[int(times[0] > 0):]
                if not np.all(np.isfinite(y)) or not np.allclose(y, ref, rtol=1e-4, atol=1e-7):
                    raise RuntimeError(f"{IDS[i]}: check day-zero timing for {obs}")
            print(IDS[i], "day-zero timing check passed")
        ll = cal.likelihood(point)
        for i, name in enumerate(IDS):
            print(name, "nominal log likelihood", cal.logp_data[i])
        if not np.isfinite(ll):
            raise RuntimeError("Nonfinite nominal likelihood. Inspect the six protocols before sampling.")
        result = protocols[5].run(np.array([0.,7.,14.,21.]), nominal.copy())
        for key in sorted(expected):
            y = np.asarray(result[key]).ravel()
            print("Bennett", key, y)
            if y.size != 4 or not np.isfinite(y).all() or np.any(y < -1e-7):
                raise RuntimeError(f"Check Bennett {key}")
        if not np.isclose(result["Tumor_tot"][0], args.bennett):
            raise RuntimeError("Unexpected Bennett day-zero tumor amount. Check injection timing.")
        print("Preflight passed. No chains written.")
    return cal, obs_labels


def main():
    args = options()
    rows = read_table(MERGED)
    validate(rows)
    print("Protocols:", IDS, "CSV rows:", len(rows), "likelihood terms:",
          len(rows))
    print("Canon external:", args.canon, "Bennett in bone:", args.bennett,
          "fit assumed Canon baselines:", False, flush=True)
    if args.mode == "check-data":
        return
    cal, labels = setup(args)
    if args.mode == "preflight":
        return
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    manifest = out / "joint_settings.json"
    settings = dict(canon=args.canon, bennett=args.bennett, fit_baselines=False,
                    data_sha256=hashlib.sha256(MERGED.read_bytes()).hexdigest(),
                    driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    dimensions=len(cal.sampled_params_list), chains=5)
    if args.mode == "run":
        if any(out.iterdir()):
            sys.exit("New run requires an empty output directory.")
        with manifest.open("x") as f:
            json.dump(settings, f, indent=2)
    elif (not manifest.is_file() or json.loads(manifest.read_text()) != settings or
          not any(out.glob("dreamzs*sampled_params*"))):
        sys.exit("Resume requires matching joint settings and joint chain files.")
    if (out / "joint_completed.txt").exists():
        sys.exit("This joint calibration already finished.")
    os.chdir(out)
    cal.run(niterations=50000, nchains=5, obs_labels=labels, plot_results=True,
            plot_tc_args={"separate_plots":False, "save_sim_data":True}, restart=args.mode=="resume")
    (out / "joint_completed.txt").write_text("Calibration returned successfully.\n")


if __name__ == "__main__":
    main()
