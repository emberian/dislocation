"""Measure zero-temperature elastic constants and check the accelerated force."""
import csv
import math
import json
from pathlib import Path
import numpy as np
from model import A0, CARBON, HH, N_ION, perfect, potential, run_lmp, start


def neighbors(cut):
    # A single rank includes all periodic images inside the cutoff.
    one = max(2500, int((cut + 1)**3 * 1.25)) if cut else 2500
    return f"neigh_modify one {one} page {10*one}"


def elastic(label, kappa, cut, eps=1e-5):
    cells = 10
    length = A0*cells
    common = "\n".join([start(), perfect(cells), neighbors(cut),
                        potential(kappa, [length]*3, cut)])
    rows = []
    for sign in (-1, 1):
        e = sign*eps
        # Independent traceless normal strain and xy shear are uncoupled to
        # first order by cubic symmetry. Exactly isochoric in both cases.
        rows.append(common + f"""
change_box all x scale {math.exp(e):.16g} y scale {math.exp(-e):.16g} xy delta {e*length:.16g} remap units box
thermo_style custom step atoms pxx pyy pxy
run 0
print "ELASTIC $(atoms) $(pxx:%.16g) $(pyy:%.16g) $(pxy:%.16g)"
""")
    log = run_lmp("elastic-"+label, "\nclear\n".join(rows))
    samples = np.array([list(map(float,line.split()[1:])) for line in log.splitlines()
                        if line.startswith("ELASTIC ")])
    assert samples.shape == (2,4) and np.all(samples[:,0] == 2000)
    _, dx, dy, shear = samples[1] - samples[0]
    b11 = -(dx-dy)/(8*eps*N_ION)
    c44 = -shear/(2*eps*N_ION)
    return [label, kappa, (cut*kappa if cut else ""), eps, b11, c44,
            c44/b11 if b11 else None, (2*b11+3*c44)/5]


def force_check(kappa):
    cells = 5
    length = cells*A0
    comparisons = {}
    for label, cut in [("direct", 20/kappa), ("mesh", None)]:
        common = "\n".join([start(), perfect(cells), neighbors(cut),
                            potential(kappa, [length]*3, cut)])
        if cut:
            common += "\npair_modify shift no"
        log = run_lmp("displaced-"+label, common + """
displace_atoms all random 0.17 0.17 0.17 839269 units box
change_box all xy delta 0.31 remap units box
thermo_style custom step pe pxx pyy pzz pxy pxz pyz
thermo_modify norm yes
run 0
print "VIRIAL $(pe:%.16g) $(pxx:%.16g) $(pyy:%.16g) $(pzz:%.16g) $(pxy:%.16g) $(pxz:%.16g) $(pyz:%.16g)"
write_dump all custom forces.""" + label + ".dump id fx fy fz modify sort id format float %.15g")
        f = np.loadtxt("forces."+label+".dump",skiprows=9)[:,1:]
        therm = [float(x) for x in next(s for s in log.splitlines() if s.startswith("VIRIAL ")).split()[1:]]
        comparisons[label] = (f, np.array(therm))
    f, t = comparisons["direct"]
    df, dt = comparisons["mesh"][0]-f, comparisons["mesh"][1]-t
    result = dict(relative_rms_force=float(np.linalg.norm(df)/np.linalg.norm(f)),
                  max_force_error=float(np.linalg.norm(df,axis=1).max()),
                  delta_energy_per_ion=float(dt[0]), max_pressure_error=float(abs(dt[1:]).max()))
    Path("force_check.json").write_text(json.dumps(result, indent=2)+"\n")
    if result["relative_rms_force"] > .001 or max(abs(dt)) > 1e-5:
        raise RuntimeError(result)


def longitudinal_mode(kappa, direct=False):
    """Compare an actual NVE oscillation with the infinite BCC harmonic sum."""
    length=10*A0
    q=2*math.pi/length
    cutoff=24/kappa
    M=math.ceil(cutoff/A0)
    axis=np.arange(-M,M+1)
    j,k=np.meshgrid(axis,axis,indexing="ij")
    omega2=0.
    for offset in (0,.5):
        transverse=((j+offset)**2+(k+offset)**2)*A0**2
        for i in axis:
            x=(i+offset)*A0
            rr=x*x+transverse
            r=np.sqrt(rr[(rr>0)&(rr<cutoff**2)])
            v=np.exp(-kappa*r)/r
            vp=-(kappa+1/r)*v
            vpp=((kappa+1/r)**2+1/r**2)*v
            hessian=(vpp-vp/r)*(x/r)**2+vp/r
            omega2+=np.sum(hessian)*(1-math.cos(q*x))
    # A longitudinal [100] mode is exactly uniform in the two transverse
    # directions. Use two periods there for the expensive direct control.
    transverse_cells=2 if direct else 10
    cells=(10,transverse_cells,transverse_cells)
    cut=18/kappa if direct else None
    deck="\n".join([start(),perfect(cells),neighbors(cut),potential(kappa,A0*np.array(cells),cut),"run 0"])
    def dump(tag):
        return f"write_dump all custom wave-{tag}.dump id x fx modify sort id format float %.15g"
    run_lmp("phonon",deck+"\n"+"\n".join([dump("ideal"),
        f'variable mode atom "0.002*sin({q:.16g}*x)"',
        "displace_atoms all move v_mode 0 0 units box","run 0",dump("initial"),
        "timestep 0.08","fix motion all nve","run 8",dump("final")]))
    initial,moved,final=[np.loadtxt(f"wave-{tag}.dump",skiprows=9) for tag in ("ideal","initial","final")]
    wave=np.sin(q*initial[:,1])
    def amplitude(frame):
        dx=frame[:,1]-initial[:,1]
        dx-=length*np.rint(dx/length)
        return np.dot(wave,dx)
    projected=-np.dot(wave,moved[:,2])/amplitude(moved)
    angle=math.acos(amplitude(final)/amplitude(moved))/8
    dynamic=2*math.sin(angle/2)/.08
    result=dict(q_ai=q,atoms=2*math.prod(cells),method="direct" if direct else "mesh",
                analytic_omega_over_wp=float(math.sqrt(omega2/3)),
                projected_force_omega_over_wp=float(math.sqrt(projected/3)),
                nve_omega_over_wp=dynamic/math.sqrt(3),nve_steps=8,dt=.08)
    Path("phonon.json").write_text(json.dumps(result,indent=2)+"\n")
    if max(abs(projected/omega2-1),abs(dynamic**2/omega2-1))>.01:
        raise RuntimeError(result)


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct-only",action="store_true",help="run native Yukawa controls on a stock release")
    parser.add_argument("--reuse-direct",type=Path,help="reuse recorded native elastic rows from this binary")
    args=parser.parse_args()
    prior={}
    if args.reuse_direct:
        with args.reuse_direct.open() as source:
            prior={r["case"]:r for r in csv.DictReader(source) if r["cutoff_lambda"]}
    with open("elastic.csv", "w") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["case","kappa_ai","cutoff_lambda","strain","b11","c44","A","mu_eff"])
        for name,k in [("hh",HH),("carbon",CARBON)]:
            cases = [("5.95a0",5.95*A0), ("10lambda",10/k), ("13.9lambda",13.9/k),
                     ("18lambda",18/k), ("mesh",None)]
            for suffix,cut in cases:
                if suffix=="mesh" and args.direct_only:
                    continue
                label=name+"-"+suffix
                if label in prior:
                    r=prior[label]
                    assert float(r["kappa_ai"])==k and abs(float(r["cutoff_lambda"])-cut*k)<1e-9
                    row=[label]+[float(r[field]) for field in ("kappa_ai","cutoff_lambda","strain","b11","c44","A","mu_eff")]
                else:
                    row = elastic(label,k,cut)
                writer.writerow(row)
                output.flush()
                print(row,flush=True)
                if suffix == "18lambda":
                    reference = np.array(row[4:6])
                if suffix == "mesh":
                    if np.max(abs(np.array(row[4:6])/reference-1)) > .0065:
                        raise RuntimeError("Mesh and long-cutoff direct elasticity disagree")
                    if name == "hh" and np.max(abs(reference/[.0220,.1699]-1))>.04:
                        raise RuntimeError("Reference moduli outside literature tolerance")
    if args.direct_only:
        longitudinal_mode(CARBON,direct=True)
        raise SystemExit(0)
    force_check(CARBON)
    longitudinal_mode(CARBON)
    Path("calibrated.ok").write_text("Elastic and displaced-crystal checks passed.\n")
