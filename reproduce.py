"""Run the Alcor C search and measurement pipeline from the local snapshot."""
import argparse
import json
from pathlib import Path

from alcor.common import DATA, ROOT, verify, write_json
from alcor.search import search
from alcor.astrometry import fit
from alcor.infrared import measure
from alcor.ground import ground
from alcor.spectra import classify
from alcor.models import masses
from alcor.dynamics import dynamics


def run(out, recalibrate=False):
    verify()
    out.mkdir(exist_ok=True, parents=True)
    obj, host, pair = search(out)
    print("Selection", pair["counts"])
    print("Closest pair", obj.name, host.name, round(obj.sep_arcsec, 3), "arcsec")
    meta = json.loads((DATA / "ancillary.json").read_text())
    if obj.name != meta["ap_xp"]["source_id"] or host.name != meta["host_id"]:
        raise ValueError("The follow-up files do not correspond to the selected pair.")
    pair["also_in_gbms"] = [obj.name, host.name] in meta["gbms_pairs"]
    ast = fit(obj, out)
    positions = ground(obj, ast, meta, out)
    phot = measure(obj, meta)
    print(f"Parallax {ast['parallax_mas']:.3f} +/- {ast['formal_error_mas']:.3f} mas")
    spec = classify(obj.name, out, recalibrate)
    mass = masses(obj, meta, phot, positions, out)
    print("Best match", spec["best_name"], spec["best_type"])
    print("Mass range at adopted age", [round(float(v), 2) for v in mass["nominal_mjup"]], "M_Jup")
    dyn = dynamics(obj, host, pair, meta)
    result = dict(search=pair, astrometry=ast, ground=positions, infrared=phot,
                  spectrum=spec, models=mass, dynamics=dyn)
    write_json(out / "summary.json", result)
    from alcor.figures import draw
    draw(out, result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    parser.add_argument("--recalibrate", action="store_true",
                        help="Also recalibrate all XP rows and check the flux cache")
    args = parser.parse_args()
    run(args.out, args.recalibrate)
