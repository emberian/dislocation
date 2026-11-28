"""Reduce measured LAMMPS frames and shear scans to compact numerical tables."""
import argparse
import csv
import json
import math
from pathlib import Path


def write_table(path, rows):
    if not rows:
        return
    with path.open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def records(path):
    if path.exists():
        with path.open() as f:
            for line in f:
                if line.strip():
                    yield json.loads(line)


def collect(root, destination):
    with (root/"calibration/elastic.csv").open() as f:
        elastic=next(row for row in csv.DictReader(f) if row["case"]=="carbon-mesh")
    b11,c44,mu=[float(elastic[k]) for k in ("b11","c44","mu_eff")]
    frames=[]
    scans=[]
    for case in sorted(root.iterdir()):
        if not (case/"protocol.json").is_file():
            continue
        p=json.loads((case/"protocol.json").read_text())
        g=json.loads((case/"geometry.json").read_text())
        thermal=p["ensemble"]=="thermal"
        meta=dict(case=case.name,kind=g["kind"],ions=g["atoms"],eta=p["eta"],
                  target_gamma_ratio=p["ratio"] if thermal else "",seed=p["seed"] if thermal else "")
        for obs in records(case/"observations.jsonl"):
            lines=obs["families"].get("1,1,1",[])
            loops=[line for line in lines if line["area_vector_b2"] is not None]
            verified=[j for j in obs["junctions"] if j["nodes_with_both_parents"]==2 and j["end_to_end_b"]>=2]
            frame=obs["frame"]
            dynamic=thermal and frame!="quenched"
            T=obs["temperature"]
            frames.append(dict(**meta,frame=frame,time_wp=(obs["step"]*.09*math.sqrt(3) if dynamic else ""),
                temperature=T,stress0_over_mu=obs["stress"][0]/mu,
                instant_gamma_ratio=1/(T*p["gamma_m"]) if dynamic and T>0 else "",
                energy_per_ion=obs["energy_per_ion"],max_force_component=obs["max_force_component"],
                primary_components=len(lines),primary_length_b=sum(l["length_b"] for l in lines),
                largest_primary_loop_area_b2=max((math.hypot(*l["area_vector_b2"]) for l in loops),default=0),
                verified_junctions=len(verified),longest_junction_b=max((j["length_b"] for j in verified),default=0),
                vacancy_sites=obs["unoccupied"],excess_occupancies=obs["excess"],
                min_bragg_amplitude=min(obs["crystal_order"]),unbalanced_nodes=obs["unbalanced_nodes"]))
        for row in records(case/"scan.jsonl"):
            r=row["relaxed_stress"][0]
            planes=row.get("nearest_glide_planes",[])
            scans.append(dict(**meta,strain=row["strain"],trial_tau_over_mu=row["trial_stress"][0]/mu,
                relaxed_tau_over_mu=r/mu,relaxed_tau_over_b11=r/b11,relaxed_tau_over_c44=r/c44,
                max_force_component=row["max_force_component"],median_core_shift_b=row.get("median_b",""),
                line_status=row.get("status",""),plane_families=" ".join(v["family"] for v in planes if v),
                plane_error_degrees=" ".join(f'{v["angular_error_deg"]:.4g}' for v in planes if v),
                two_ended=row.get("two_ended",""),junction_length_b=row.get("junction_length_b",""),
                junction_center_shift_b=row.get("center_shift_b","")))
    destination.mkdir(parents=True,exist_ok=True)
    write_table(destination/"defect_frames.csv",frames)
    write_table(destination/"shear_scans.csv",scans)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",type=Path)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    collect(args.runs,args.destination)
