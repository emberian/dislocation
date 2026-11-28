"""Measure zero-temperature elastic constants and check the accelerated force."""
import csv
import math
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
    import json
    Path("force_check.json").write_text(json.dumps(result, indent=2)+"\n")
    if result["relative_rms_force"] > .001 or max(abs(dt)) > 1e-5:
        raise RuntimeError(result)


if __name__ == "__main__":
    with open("elastic.csv", "w") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["case","kappa_ai","cutoff_lambda","strain","b11","c44","A","mu_eff"])
        for name,k in [("hh",HH),("carbon",CARBON)]:
            cases = [("5.95a0",5.95*A0), ("10lambda",10/k), ("13.9lambda",13.9/k),
                     ("18lambda",18/k), ("mesh",None)]
            for suffix,cut in cases:
                row = elastic(name+"-"+suffix,k,cut)
                writer.writerow(row)
                output.flush()
                print(row,flush=True)
                if suffix == "18lambda":
                    reference = np.array(row[4:6])
                if suffix == "mesh":
                    if np.max(abs(np.array(row[4:6])/reference-1)) > .025:
                        raise RuntimeError("Mesh and long-cutoff direct elasticity disagree")
                    if name == "hh" and np.max(abs(reference/[.0220,.1699]-1))>.04:
                        raise RuntimeError("Reference moduli outside literature tolerance")
    force_check(CARBON)
    Path("calibrated.ok").write_text("Elastic and displaced-crystal checks passed.\n")
