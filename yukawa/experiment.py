"""Athermal shear scans or a finite-temperature MD trajectory in a new directory."""
import argparse
import csv
import itertools
import json
import math
import os
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from model import B, CARBON, N_ION, gamma_m, potential, run_lmp, start
from seed import make, unit, TRANSLATIONS
from track import measure

DUMP = "id xs ys zs"
STATS = "step temp pe pxx pyy pzz pxy pxz pyz fmax fnorm"


def snapshot(name):
    return (f'print "STATE {name} $(step) $(temp:%.14g) $(pe:%.14g) '
            '$(pxx:%.14g) $(pyy:%.14g) $(pzz:%.14g) $(pxy:%.14g) '
            '$(pxz:%.14g) $(pyz:%.14g) $(fmax:%.14g) $(fnorm:%.14g)"\n'
            f"write_dump all custom {name}.dump {DUMP} modify sort id format float %.14g")


def minimize(iterations):
    return f"""min_style fire
min_modify norm max tmax 6.0 dmax 0.14
minimize 0.0 2e-6 {iterations} {iterations+1}"""


def shear_command(kind,delta,lengths):
    if kind=="junction":
        return (f"change_box all xy delta {delta*lengths[1]/math.sqrt(2):.15g} "
                f"xz delta {delta*lengths[2]/math.sqrt(2):.15g} remap units box")
    return f"change_box all xy delta {delta*lengths[1]:.15g} remap units box"


def stress(record,kind):
    xx,yy,zz,xy,xz,yz=record[3:9]
    sig=-np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])/N_ION
    if kind=="junction":
        return [float(b@sig@n) for b,n in [
            (unit([1,0,0]),unit([0,1,1])),(unit([1,1,1]),unit([1,-1,0])),
            (unit([1,-1,-1]),unit([1,0,1]))]]
    return [float(sig[0,1])]


def save_observations(log, kind, reference, path="observations.jsonl"):
    out=[]
    for line in log.splitlines():
        if not line.startswith("STATE "):
            continue
        _,name,*values=line.split()
        v=list(map(float,values))
        result=measure(name+".dump",reference,kind)
        result.update(frame=name,temperature=v[1],energy_per_ion=v[2],
                      stress=stress(v,kind),max_force_component=v[9],force_norm=v[10])
        Path(name+".json").write_text(json.dumps(result,indent=2)+"\n")
        with open(path,"a") as f:
            f.write(json.dumps(result)+"\n")
        out.append(result)
    return out


def resolved_junction(j):
    return j["nodes_with_both_parents"]==2 and j["end_to_end_b"]>=2


def line_motion(before, after, kind, lengths):
    """Pair long 111 components on a transverse torus, in units of b."""
    line = 0 if kind=="screw" else 2
    trans = [i for i in range(3) if i!=line]
    def cores(row):
        return np.array([f["center_b"] for f in row["families"].get("1,1,1",[])
                         if f["length_b"]>.8*lengths[line]/B])
    a,b=cores(before),cores(after)
    if len(a)!=4:
        return {"status":"unresolved initial quadrupole","cores":len(a)}
    if len(b)!=4:
        return {"status":"changed number of long lines","cores":len(b)}
    d=b[None,:,:]-a[:,None,:]
    d=d[:,:,trans]
    box=lengths[trans]/B
    d-=box*np.rint(d/box)
    src,dst=linear_sum_assignment(np.linalg.norm(d,axis=2))
    moves=d[src,dst]
    planes=[]
    axes=np.array([unit(t) for t in TRANSLATIONS])
    for displacement in moves:
        if np.linalg.norm(displacement)<.75:
            planes.append(None)
            continue
        normal=unit(np.cross(axes[line],displacement@axes[trans]))
        alternatives=[]
        for family,indices in [("110",(0,1,1)),("112",(1,1,2))]:
            normals={tuple(a*b for a,b in zip(perm,signs))
                     for perm in itertools.permutations(indices)
                     for signs in itertools.product((-1,1),repeat=3)}
            for hkl in normals:
                if sum(hkl)==0:
                    angle=math.degrees(math.acos(min(1,abs(unit(hkl)@normal))))
                    alternatives.append((angle,family,hkl))
        angle,family,hkl=min(alternatives)
        planes.append(dict(family=family,normal=hkl,angular_error_deg=angle))
    return dict(status="four lines",transverse_axes=trans,displacement_b=moves.tolist(),
                nearest_glide_planes=planes,median_b=float(np.median(np.linalg.norm(moves,axis=1))))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=["screw","edge","shear","prismatic","junction","perfect"])
    p.add_argument("--calibration",required=True,type=Path)
    p.add_argument("--ensemble",choices=["athermal","thermal"],default="athermal")
    p.add_argument("--repeats",nargs=3,type=int)
    p.add_argument("--radius",type=float,default=8)
    p.add_argument("--junction",choices=["loops","lines"],default="loops")
    p.add_argument("--ratio",type=float,default=1.1)
    p.add_argument("--eta",type=float,default=0)
    p.add_argument("--seed",type=int,default=372881)
    p.add_argument("--equilibrate",type=int,default=800)
    p.add_argument("--steps",type=int,default=1600)
    p.add_argument("--strain-step",type=float,default=.002)
    p.add_argument("--loads",type=int,default=40)
    p.add_argument("--iterations",type=int,default=1200)
    p.add_argument("--spacing",type=float,default=.86)
    args=p.parse_args()
    if not (args.calibration/"calibrated.ok").is_file():
        p.error("complete calibrate.py before seeding")
    if Path("geometry.json").exists():
        p.error("use a fresh output directory")
    if args.steps<4 or args.equilibrate<1 or args.iterations<1:
        p.error("at least four production steps and positive equilibration/minimization lengths required")
    constants=list(csv.DictReader((args.calibration/"elastic.csv").open()))
    mod=next(r for r in constants if r["case"]=="carbon-mesh")
    kind=args.kind
    lengths=make(kind,tuple(args.repeats) if args.repeats else None,args.radius,args.junction)
    ref=np.load("reference.npz")
    base=start()+"\nread_data seed.data\nmass 1 1\n"+potential(CARBON,lengths,spacing=args.spacing)
    base+=f"\nthermo 100\nthermo_style custom {STATS}\nthermo_modify norm yes flush yes\ntimestep 0.09\n"
    if args.eta:
        factor=1+args.eta
        base+=f"change_box all x scale {factor} y scale {factor} z scale {1/factor**2} remap units box\n"
    base+="run 0\n"
    Path("protocol.json").write_text(json.dumps(dict(vars(args),calibration="elastic.csv",
        gamma_m=gamma_m(CARBON),mu_eff=float(mod["mu_eff"]),
        engine=os.environ.get("YUKAWA_ENGINE","source build"),
        omp_threads=int(os.environ.get("YUKAWA_THREADS",6))),indent=2)+"\n")
    if args.ensemble=="thermal":
        temp=1/(args.ratio*gamma_m(CARBON))
        # Use the freshly inserted defect, since a zero-T minimum can already
        # have annihilated the object. Equilibration is part of the observation.
        cmds=[base,snapshot("seeded"),f"velocity all create {temp} {args.seed} mom yes dist gaussian",
              "fix motion all nve",f"fix bath all langevin {temp} {temp} 3.0 {args.seed+17} zero yes",
              f"run {args.equilibrate//4}",snapshot("early"),
              f"run {args.equilibrate-args.equilibrate//4}",snapshot("equilibrated"),
              "unfix bath"]
        for i in range(1,5):
            n=args.steps*i//4-args.steps*(i-1)//4
            cmds.extend([f"run {n}",snapshot(f"nve-{i}")])
        cmds.extend(["unfix motion",minimize(args.iterations),snapshot("quenched")])
        save_observations(run_lmp("trajectory","\n".join(cmds)),kind,ref)
        return
    cmds=[base,snapshot("seeded"),f"dump path all custom 100 relax-*.dump {DUMP}",
          "dump_modify path sort id format float %.14g",minimize(args.iterations),"undump path",
          snapshot("relaxed"),"write_data relaxed.data nocoeff"]
    relaxed=save_observations(run_lmp("relax","\n".join(cmds)),kind,ref)[-1]
    if kind not in ("edge","screw","junction"):
        return
    if relaxed["unbalanced_nodes"]:
        raise RuntimeError("Periodic Burgers flux failed to close")
    if relaxed["max_force_component"]>2e-6:
        print("Zero-load force tolerance unresolved",flush=True)
        return
    if kind=="junction" and not any(resolved_junction(j) for j in relaxed["junctions"]):
        print("No two-ended [100] junction after relaxation",flush=True)
        return
    if kind in ("edge","screw") and line_motion(relaxed,relaxed,kind,lengths)["status"]!="four lines":
        print("Initial quadrupole unresolved",flush=True)
        return
    path=Path("scan.jsonl")
    previous="relaxed"
    for i in range(1,args.loads+1):
        name=f"strain-{i:03d}"
        # read_data retains the prior tilt. The imposed strain is incremental.
        deck=base.split("run 0")[0].replace("read_data seed.data",f"read_data {previous}.data")
        if args.eta:
            raise ValueError("Shear scan expects zero biaxial prestrain")
        cmd=[deck,shear_command(kind,args.strain_step,lengths),"run 0",snapshot(name+"-affine"),
             minimize(args.iterations),snapshot(name),f"write_data {name}.data nocoeff"]
        obs=save_observations(run_lmp(name,"\n".join(cmd)),kind,ref)
        if obs[1]["unbalanced_nodes"]:
            raise RuntimeError("Periodic Burgers flux failed to close")
        res=dict(strain=i*args.strain_step,trial_stress=obs[0]["stress"],
                 relaxed_stress=obs[1]["stress"],max_force_component=obs[1]["max_force_component"])
        if kind=="junction":
            res["two_ended"]=any(resolved_junction(j) for j in obs[1]["junctions"])
            intact=[j for j in obs[1]["junctions"] if resolved_junction(j)]
            if intact:
                initial=max((j for j in relaxed["junctions"] if resolved_junction(j)),
                            key=lambda j:j["length_b"])
                current=max(intact,key=lambda j:j["length_b"])
                move=np.array(current["center_b"])-initial["center_b"]
                move-=lengths/B*np.rint(move*B/lengths)
                res.update(junction_length_b=current["length_b"],center_shift_b=float(np.linalg.norm(move)))
            happened=not res["two_ended"]
        else:
            res.update(line_motion(relaxed,obs[1],kind,lengths))
            happened=res["status"]!="four lines" or res["median_b"]>=1.
        with path.open("a") as f:
            f.write(json.dumps(res)+"\n")
        if happened or res["max_force_component"]>2e-6:
            break
        previous=name


if __name__=="__main__":
    main()
