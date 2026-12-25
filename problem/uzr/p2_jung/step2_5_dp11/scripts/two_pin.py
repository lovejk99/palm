"""Summarize saved profiles from both pins and the Part 1 calculations."""
import csv
import json
import os

import numpy as np

from comparison import inventory, metrics, regions, sample
from heat import DP81, OUT, ROOT, RADIUS, digest, directory, read, table, write_json

P1 = ROOT.parents[1]/"p1_hirschhorn"
PINS = ("dp81","dp11")
CONTROLS = ("baseline","dry","half_time","inventory")
FIELDS = ("c","T_K","phi","eta_alpha","eta_beta")
THERMAL = ("k_W_m_K","P","P_c")
LABELS = {"dp81":"step1_8_dp81","dp11":"step1_9_dp11"}


def location(pin, case):
    if pin not in PINS:
        raise ValueError(pin)
    if case=="part1":
        return P1/LABELS[pin]/"results"
    if case not in CONTROLS:
        raise ValueError(case)
    if pin=="dp11":
        return directory(case)
    if case=="baseline":
        return DP81/"results"
    return DP81/"results/sensitivity"/("zero" if case=="dry" else case)


def profile(pin,case):
    folder = location(pin,case)
    source = folder/"final_profile.csv"
    a = read(source)
    u = a["r_um"]/(1e6*RADIUS)
    if u[0] != 0 or abs(u[-1]-1)>1e-12 or not np.all(np.diff(u)>0):
        raise ValueError(f"Unexpected radial grid in {source}")
    u[-1]=1.
    fields = {k:a[k] for k in FIELDS}
    if case=="part1":
        # Part 1 reports the adopted pin times and burnup values.
        c0 = .22
        burnup,duration = (.036,24537600.) if pin=="dp81" else (.077,50383872.)
    else:
        record = json.loads((folder/"case.json").read_text())
        info = json.loads((folder/"summary.json").read_text())
        c0 = record["c0"]
        burnup,duration = record["final_burnup"],record["end_time_s"]
        if (info["solver"]["end_time_s"] != duration or len(u)!=record["nx"]+1
                or info["sodium"] != record["sodium"]):
            raise ValueError(f"Inconsistent history {source}")
        fields.update({k:a[k] for k in THERMAL})
    t = a["T_K"]
    geo = regions(u,a["c"],u,t,u,a["phi"],c0)
    low,ab = geo["interior_minimum"],geo["alpha_beta_equality"]
    row = dict(pin=pin,case=case,initial_c=c0,final_c_mean=inventory(u,a["c"]),
        duration_s=duration,final_burnup=burnup,surface_T_K=t[-1],center_T_K=t[0],
        rise_K=t[0]-t[-1],center_c=a["c"][0],surface_c=a["c"][-1],
        gamma_edge_u=geo["central_gamma_u"],alpha_beta_u=ab[0]["u"] if ab else None,
        interior_min=low["c"] if low else None,min_left_u=low["u_span"][0] if low else None,
        min_right_u=low["u_span"][1] if low else None,
        depleted_width_u=geo["depleted_width_u"],
        **{"center_"+k:fields[k][0] if k in fields else None for k in THERMAL})
    return u,fields,row,dict(path=os.path.relpath(source,ROOT),sha256=digest(source),markers=geo)


def main():
    data,rows,provenance = {},[],{}
    for name in ("kinetics.i","parameters.i","heat_materials.i"):
        if digest(ROOT/"inputs"/name) != digest(DP81/"inputs"/name):
            raise ValueError("The Baselines no longer use the same materials")
    for pin in PINS:
        for case in ("part1",*CONTROLS):
            u,fields,row,record = profile(pin,case)
            data[pin,case] = (u,fields)
            rows.append(row)
            provenance[f"{pin}_{case}"]=record
    u = np.unique(np.concatenate([x for x,f in data.values()]))
    columns = {f"{pin}_{case}_{k}":sample(x,y,u)
               for (pin,case),(x,fields) in data.items() for k,y in fields.items()}
    table(OUT/"two_pin_profiles.csv",u=u,r_m=u*RADIUS,**columns)
    comparisons = {}
    for pin in PINS:
        for case in ("part1","dry","half_time","inventory"):
            key = f"{pin}_baseline_minus_{case}"
            changes = {}
            for k in data[pin,case][1]:
                d = columns[f"{pin}_baseline_{k}"]-columns[f"{pin}_{case}_{k}"]
                changes[k] = dict(center=d[0],**metrics(u,d))
            comparisons[key]=changes
    write_json(OUT/"two_pin_comparison.json",dict(records=provenance,changes=comparisons))
    with (OUT/"two_pin_response.csv").open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r["pin"], r["case"], "center Zr",r["center_c"], "temperature rise",r["rise_K"])


if __name__=="__main__":
    main()
