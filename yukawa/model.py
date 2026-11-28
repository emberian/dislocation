"""Reduced units: a_i = m = Z^2 e^2 = k_B = 1. All files use the working directory."""
import math
import subprocess
import os
from pathlib import Path
import numpy as np
from scipy.special import erfc

N_ION = 3 / (4 * math.pi)
A0 = (2 / N_ION)**(1/3)
B = math.sqrt(3) * A0 / 2
WP = math.sqrt(3)
CARBON = 6**(1/3) / 5.41
HH = 29.4**(1/3) / 5.41
ALPHA = .48
REAL_CUT = 8.4


def gamma_m(kappa):
    k = kappa / N_ION**(1/3)
    return 175.7 * math.exp(k) / (1 + k + k*k/2)


def potential(kappa, lengths, cutoff=None, spacing=0.86):
    if cutoff is not None:
        return f"""pair_style yukawa/omp {kappa:.15g} {cutoff:.15g}
pair_coeff * * 1
pair_modify shift yes"""
    # Helmholtz Ewald split, the first term of the periodic sum. Derive the
    # force analytically. RSQ entries match the internal LAMMPS lookup grid.
    points = 32768
    r = np.sqrt(np.linspace(.2**2, REAL_CUT**2, points))
    t = kappa / (2*ALPHA)
    plus = np.exp(kappa*r) * erfc(ALPHA*r+t)
    minus = np.exp(-kappa*r) * erfc(ALPHA*r-t)
    energy = (plus+minus)/(2*r)
    force = (energy - .5*kappa*(plus-minus)
             + 2*ALPHA/np.sqrt(np.pi)*np.exp(-(ALPHA*r)**2-t*t)) / r
    table = Path(f"ewald-{kappa:.10f}.table")
    if not table.exists():
        with table.open("w") as f:
            f.write(f"# Screened Ewald real space\n\nREAL\nN {points} RSQ 0.2 {REAL_CUT}\n\n")
            np.savetxt(f, np.c_[np.arange(1,points+1), r, energy, force],
                       fmt=["%d", "%.16g", "%.16g", "%.16g"])
    def smooth_size(length):
        m = max(8, math.ceil(length/spacing))
        while True:
            n = m
            for divisor in (2, 3, 5):
                while n % divisor == 0:
                    n //= divisor
            if n == 1:
                return m
            m += 1
    mesh = " ".join(str(smooth_size(length)) for length in lengths)
    return f"""pair_style table/omp spline {points} pppm
pair_coeff * * {table} REAL
kspace_style pppm/yukawa 1e-6 {kappa:.15g}
kspace_modify gewald {ALPHA} mesh {mesh} order 6 diff ik"""


def run_lmp(name, commands):
    """Persist the exact deck, log and child PID for each invocation."""
    Path(name + ".in").write_text(commands+"\n")
    env = os.environ.copy()
    env.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    with open(name + ".log", "w") as output:
        with subprocess.Popen([os.environ.get("LMP", "lmp"), "-log", "none", "-in",
                               name + ".in"], stdout=output, stderr=subprocess.STDOUT, env=env) as p:
            Path(name + ".pid").write_text(f"{p.pid}\n")
            status = p.wait()
    if status:
        raise RuntimeError(f"{name} failed ({status})\n" + Path(name+".log").read_text()[-1800:])
    return Path(name + ".log").read_text()


def start():
    threads=int(os.environ.get("YUKAWA_THREADS",6))
    if not 1<=threads<=6:
        raise ValueError("Choose one to six OpenMP threads")
    return f"""units lj
atom_style charge
boundary p p p
box tilt large
package omp {threads}
neighbor 0.35 bin
neigh_modify every 1 delay 0 check yes"""


def perfect(cells):
    x,y,z=(cells,)*3 if isinstance(cells,int) else cells
    return f"""lattice bcc {N_ION:.16g}
region cell block 0 {x} 0 {y} 0 {z} units lattice
create_box 1 cell
create_atoms 1 box
mass 1 1
set type 1 charge 1
change_box all triclinic"""
