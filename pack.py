"""Optional. Rebuild the portable data snapshot from a populated Wonder directory."""
import argparse
import gzip
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from alcor.calibration import calibrate
from alcor.common import ROOT, DATA, digest, write_json


def pack(source):
    raw = source / "data"
    saved = source / "out"
    DATA.mkdir(exist_ok=True)
    hashes = {}

    def read(path):
        hashes[str(path.relative_to(source))] = digest(path)
        return path

    def table(input_name, dest, cols):
        frame = pd.read_csv(read(raw / input_name), usecols=cols.split(), dtype=str)
        compressed(dest, frame.to_csv(index=False).encode())

    def compressed(dest, content):
        (DATA / dest).write_bytes(gzip.compress(content, compresslevel=6, mtime=0))

    # Keep every source ID, distance cut, S/N and flag. Drop unused columns
    # from rows that cannot enter the original false-flag sample.
    cols = "source_id parallax parallax_over_error unreliable_astrometry"
    extra = "ra dec pmra pmdec parallax_error phot_g_mean_mag ruwe visibility_periods_used"
    census = pd.read_csv(read(raw / "nearby_dr4.csv"), dtype=str,
                         usecols=(cols + " " + extra).split())
    census.loc[census.unreliable_astrometry.fillna("") != "False", extra.split()] = ""
    compressed("dr4.csv.gz", census.to_csv(index=False).encode())
    table("nearby_dr3_neighbourhood.csv", "links.csv.gz", "source_id dr3_source_id")
    table("nearby_dr3_sources.csv", "dr3.csv.gz", "source_id parallax")
    table("nearby_new_simbad.csv", "simbad.csv.gz", "source_id main_id sep_arcsec")
    table("bright_g7.csv", "bright.csv.gz",
          "source_id ra dec pmra pmdec parallax parallax_error phot_g_mean_mag")
    table("ref/ucs/ucs_Main.csv", "photometric_sequence.csv.gz",
          "sptnum_formula plx_formula plxerr_formula J_MKO H_MKO K_MKO multiplesystem_unresolved_in_this_table")
    for product in ("astrometry", "photometry"):
        shutil.copyfile(read(raw / "alcor/gaia" / f"EPOCH_{product.upper()}.bin"),
                        DATA / f"{product}.ecsv")
    for filename in ("ps1_detections", "uhs_detections", "2mass_reject_table"):
        shutil.copyfile(read(saved / f"alcor_c_{filename}.csv"), DATA / f"{filename}.csv")
    for name in ["ps1_y"] + [f"2mass_{b}_990403_0410220" for b in "jhk"]:
        compressed(name + ".fits.gz", read(raw / "alcor/img" / (name + ".fits")).read_bytes())
    for model in ("bhac15/BHAC15_iso.2mass.txt", "dusty00/DUSTY00_models.txt",
                  "dusty00/COND03_models.txt"):
        shutil.copyfile(read(raw / "ref" / model), DATA / Path(model).name)

    # Only inputs needed from archived measurements, no prior fitted results.
    tm = json.loads(read(saved / "alcor_c_2mass.json").read_text())
    gaia = json.loads(read(saved / "alcor_c_gaia_dr4_rows.json").read_text())
    ap = gaia["ap_xp"][0]
    ap["source_id"] = str(ap["source_id"])
    write_json(DATA / "ancillary.json", {
        "2mass_epoch": tm["epoch"],
        "2mass": {b: {k: row[k] for k in ("ra", "dec", "zp_fit")}
                  for b, row in tm["bands"].items()},
        "sdss": {"id": "1237659133814767646", "mjd": 52402, "ra": 201.30712355204,
                 "dec": 54.9969596057432},
        "ap_xp": ap, "host_pm": {"Tycho-2": [119., -18.3],
            "Hipparcos": [120.21, -16.04], "Hipparcos to DR4": [117.2, -22.9]},
        "wonder_mirror_seed_deg": [201.30640764, 54.98795966],
        "host_id": str(min(gaia["gaia_source"], key=lambda r: r["phot_g_mean_mag"])["source_id"]),
        "gbms_pairs": [[r["source_id1"], r["source_id2"]] for r in gaia["gbms_multiples"]],
        "group_age_myr": 414, "group_age_error_myr": 23,
        "system_mass_msun": 2.16, "wonder_field_count_10deg": 9})
    for name, file in (("target", "alcor_c_xp_continuous"),
                       ("templates", "template_rows_light")):
        shutil.copyfile(read(raw / "alcor/xp" / (file + ".parquet")), DATA / (name + ".parquet"))
    spectra = calibrate(DATA)
    np.savez_compressed(DATA / "spectra.npz", **spectra)
    ucs = pd.read_csv(raw / "ref/ucs/ucs_Main.csv", dtype=str)
    # The sheet has rounded Gaia IDs. Match integers within Wonder's tolerance.
    ids = [int(x) if pd.notna(x) else -1 for x in ucs.sourceID_Gaia_DR3]
    rows = []
    for sid in spectra["templates_id"].tolist():
        j, = [i for i, other in enumerate(ids) if abs(other - sid) <= 700]
        row = ucs.iloc[j]
        rows.append((sid, row["name"], row.sptnum_opt_formula, row.spt_opt))
    pd.DataFrame(rows, columns=["source_id", "name", "subtype", "optical"]).to_csv(
        DATA / "types.csv", index=False)
    write_json(ROOT / "sources.json", dict(sorted(hashes.items())))
    write_json(ROOT / "inputs.json", {p.name: digest(p) for p in sorted(DATA.iterdir()) if p.is_file()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wonder_folder", type=Path)
    pack(parser.parse_args().wonder_folder)
