"""Run the Alcor C follow-up using the frozen local extracts."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from alcor.astrometry import fit
from alcor.common import DATA, ROOT, digest, verify, write_json
from alcor.crosschecks import age_test, epoch_spectra, neighborhood, template_tests
from alcor.ground import ground
from alcor.infrared import measure
from alcor.paired import paired_scans, primary_rv
from alcor.registration import frames, ground_solution
from alcor.search import read
from orbit_check import offsets, run as orbit_run

BASE = ROOT/"confirmation"
INPUT = BASE/"inputs"


def run(out):
    verify()
    for file, checksum in json.loads((BASE/"inputs.json").read_text()).items():
        if digest(INPUT/file) != checksum:
            raise ValueError("Checksum mismatch in "+file)
    out.mkdir(exist_ok=True, parents=True)
    meta = json.loads((DATA/"ancillary.json").read_text())
    stars = read("dr4").set_index("source_id")
    a, c = stars.loc[meta["host_id"]], stars.loc[meta["ap_xp"]["source_id"]]
    with TemporaryDirectory() as tmp:
        ast = fit(c,Path(tmp))
        uk = ground(c,ast,meta,Path(tmp))["mko"]
        models = orbit_run(Path(tmp))["models"]
    tm = measure(c,meta)["magnitudes"]
    d = frames(c,a,ast,INPUT,out)
    delta = offsets([a.ra,a.dec],[c.ra,c.dec])
    result = dict(ground=ground_solution(d,out), paired=paired_scans(a,c,out),
                  field=neighborhood(a,c,INPUT,out), rp=epoch_spectra(c,INPUT,out),
                  classification=template_tests(c,out), masses_mjup=age_test(c,meta,tm,uk,out),
                  primary_rv=primary_rv(a,c,delta,models,INPUT,out,d[d.survey=="UKIRT"]))
    write_json(out/"checks.json", result)
    from alcor.confirmation_plot import comparison
    comparison(out,d,result)
    print(d[d.survey=="UKIRT"][["year","n","raw_mas","corrected_mas"]].round(3).to_string(index=False))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=BASE/"results")
    run(parser.parse_args().out)
