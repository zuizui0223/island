"""Reproduce the public animal-side named-locality support roster, without exposing species-level inputs."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from afrotropical_hawkmoth_measured_bridge import readzip, load_afro, load_trait, DRYAD_SHA, AFRO_SHA

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dryad"); p.add_argument("afromoths"); p.add_argument("output")
    a=p.parse_args()
    g,sub,syn,inc,loc=load_afro(readzip(a.afromoths,AFRO_SHA))
    t,_=load_trait(readzip(a.dryad,DRYAD_SHA),g,syn)
    names=[]
    for (country, locality), species in sorted(loc.items()):
        if not locality.strip(): continue
        measured=[(s,v) for s,(f,v) in t.items() if s in species and f=="feeding" and v is not None]
        if len(measured)>=5:
            names.append({"source_country":country,"locality":locality,"recorded_species":len(species),
                          "measured_feeders":len(measured),"measured_genera":len({g[s] for s,v in measured}),
                          "mean_mm":float(np.mean([v for s,v in measured]))})
    assert sum(bool(n.strip()) for c,n in loc)==42
    assert len(names)==10
    Path(a.output).write_text(json.dumps({"source_hashes":{"dryad":DRYAD_SHA,"afromoths":AFRO_SHA},
        "scope":"exact accepted binomials, explicitly named distribution localities, adult feeders with measured length",
        "all_named_labels":42,"eligible_named_labels":names},ensure_ascii=False,indent=2)+"\n")
if __name__=="__main__": main()
