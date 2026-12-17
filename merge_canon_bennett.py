"""Build the six-protocol input. Uses only the Python standard library."""
import argparse
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "DATA"
MERGED = DATA / "Canon2008_Bennett2024.csv"
IDS = ["Canon2008_" + s for s in ("A", "B", "C", "D", "OCScore")] + ["F_Bennett2024"]
COLUMNS = "observable time time_units average stderr amount_units expt_id alt_expt_id".split()


def read_table(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        return list(reader)


def validate(rows):
    if list(dict.fromkeys(r["expt_id"] for r in rows)) != IDS:
        raise ValueError("Expected Canon A-D, OCScore, then F_Bennett2024")
    for r in rows:
        if (r["time_units"] != "day" or float(r["stderr"]) <= 0 or
                not all(math.isfinite(float(r[k])) for k in ("time", "average", "stderr"))):
            raise ValueError(f"Invalid measurement {r}")
    for i, name in enumerate(IDS):
        subset = [r for r in rows if r["expt_id"] == name]
        if i < 4:
            target = {"Tumor_BLI": ([1] if i < 2 else []) + [5,8,11,14,18,22,25]}
        elif i == 4:
            target = {"OC_score": [25,25,25]}
            if [r["alt_expt_id"] for r in subset] != [
                    "PBS-Tumor Control", "OPG-Fc 0.3 mg/kg Preventative", "OPG-Fc 3.0 mg/kg Preventative"]:
                raise ValueError("OC score groups must match the three protocol E branches")
        else:
            target = {obs: [0,7,14,21] for obs in ("OB_tot","C_obs","Bone_tot","Tumor_tot")}
        actual = {}
        for r in subset:
            actual.setdefault(r["observable"], []).append(float(r["time"]))
        if actual != target:
            raise ValueError(f"{name}: unexpected observables or times {actual}")


def merge(canon, bennett, output):
    rows = read_table(canon)
    # Omit only the four assumed day-zero Canon bone entries.
    rows = [r for r in rows if not (r["expt_id"] in IDS[:4] and
            r["observable"] == "Bone_tot" and float(r["time"]) == 0)]
    extra = read_table(bennett)
    for row in extra:
        if row["expt_id"] != "A" or row["alt_expt_id"] != "Bennett2024":
            raise ValueError("Unexpected Bennett experiment")
        row["expt_id"] = IDS[-1]
    rows.extend(extra)
    validate(rows)
    if output.resolve() in (canon.resolve(), bennett.resolve()):
        raise ValueError("Use a separate output file")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{output}: {len(rows)} rows including {len(extra)} Bennett observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canon", type=Path, default=DATA / "Canon_OPGFc_2008.csv")
    parser.add_argument("--bennett", type=Path, default=DATA / "TIBD_Bennett2024.csv")
    parser.add_argument("--output", type=Path, default=MERGED)
    merge(**vars(parser.parse_args()))
