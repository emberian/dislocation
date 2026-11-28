"""Install a named periodic Yukawa PPPM style in a LAMMPS KSPACE source tree.

The two ik Green-function routines are taken from the specified LAMMPS checkout,
so charge assignment, mesh aliases, triclinic geometry and FFTs remain native.
The usual Coulomb PPPM style is untouched. Run before configuring CMake.
"""
import argparse
from pathlib import Path

REVISION = "30020142e47377840fdf72d83053f1c01926c12f"


RELEASE_REVISION = "611ca3b7f8525ba802373b04f9e3d632d515f7e3"


def install(root, plugin=False):
    src = root / "src/KSPACE"
    original = (src / "pppm.cpp").read_text()
    header = """#ifdef KSPACE_CLASS
KSpaceStyle(pppm/yukawa,PPPMYukawa);
#else
#ifndef LMP_PPPM_YUKAWA_H
#define LMP_PPPM_YUKAWA_H
#include "pppm.h"
namespace LAMMPS_NS {
class PPPMYukawa : public PPPM {
 public:
  using PPPM::PPPM;
  void settings(int, char **) override;
  void setup() override;
  void compute(int, int) override;
 protected:
  void compute_gf_ik() override;
  void compute_gf_ik_triclinic() override;
  double screening;
};
}
#endif
#endif
"""
    code = original[:original.index('#include "pppm.h"')].replace(
        "pppm.cpp", "pppm_yukawa.cpp")
    code += r'''
#include "pppm_yukawa.h"
#include "error.h"
#include "domain.h"
#include "atom.h"
#include "math_const.h"
#include "math_special.h"
#include <cmath>
using namespace LAMMPS_NS;
using namespace MathConst;
using namespace MathSpecial;

void PPPMYukawa::settings(int narg, char **arg) {
  if (narg != 2) error->all(FLERR, "Expected accuracy and inverse screening length");
  PPPM::settings(1,arg);
  screening = utils::numeric(FLERR,arg[1],false,lmp);
  if (screening <= 0) error->all(FLERR,"Expected positive screening");
  group_group_enable = 0;
}

void PPPMYukawa::setup() {
  if (slabflag || differentiation_flag || domain->nonperiodic)
    error->all(FLERR,"Screened solver requires periodic 3D ik differentiation");
  PPPM::setup();
  // Coulomb virial factor -2/k^2 becomes -2/(k^2+kappa^2).
  int n = 0;
  for (int k=nzlo_fft; k<=nzhi_fft; ++k)
    for (int j=nylo_fft; j<=nyhi_fft; ++j)
      for (int i=nxlo_fft; i<=nxhi_fft; ++i, ++n) {
        const double x=fkx[triclinic?n:i], y=fky[triclinic?n:j], z=fkz[triclinic?n:k];
        const double s=x*x+y*y+z*z;
        if (!s) continue;
        const double d=2*(1/s-1/(s+screening*screening));
        const double kk[]={x*x,y*y,z*z,x*y,x*z,y*z};
        for (int m=0; m<6; ++m) vg[n][m]+=d*kk[m];
      }
}

void PPPMYukawa::compute(int eflag, int vflag) {
  PPPM::compute(eflag,vflag);
  const double t=screening/(2*g_ewald), a=std::exp(-t*t);
  const double unit=qqrd2e*scale;
  const double self=g_ewald*(1-a)/MY_PIS+0.5*screening*std::erfc(t);
  const double zero=MY_2PI*a*qsum/(volume*screening*screening);
  const double bg=MY_PI2*qsum/(volume*g_ewald*g_ewald);
  if (eflag_global) energy+=unit*(self*qsqsum+(zero+bg)*qsum);
  if (vflag_global) for (int m=0; m<3; ++m) virial[m]+=unit*zero*qsum;
  for (int i=0; (eflag_atom || vflag_atom) && i<atom->nlocal; ++i) {
    const double q=atom->q[i];
    if (eflag_atom) eatom[i]+=unit*q*(self*q+zero+bg);
    if (vflag_atom) for (int m=0; m<3; ++m) vatom[i][m]+=unit*zero*q;
  }
}
'''
    # These routines sum exp(-q^2/4g^2)/q^2 over mesh aliases q.
    for name in ("compute_gf_ik", "compute_gf_ik_triclinic"):
        start = original.index(f"void PPPM::{name}()")
        function = original[start:original.index("\n}", start) + 2]
        assert function.count("(dot1/dot2)")==1
        code += "\n" + function.replace("PPPM::", "PPPMYukawa::").replace(
            "(dot1/dot2)", "(dot1/(dot2+screening*screening))*std::exp(-0.25*square(screening/g_ewald))")
    # Use exactly the same small-alias criterion as upstream.
    constant = next(line for line in original.splitlines() if "constexpr double EPS_HOC" in line)
    code = code.replace("using namespace MathSpecial;", "using namespace MathSpecial;\n"+constant)
    if "virtual void compute_gf_ik_triclinic()" not in (src/"pppm.h").read_text():
        header=header.replace("void compute_gf_ik_triclinic() override;", "void compute_gf_ik_triclinic();")
        code=code.replace("  PPPM::setup();","  PPPM::setup();\n  if (triclinic) compute_gf_ik_triclinic();")
    if plugin:
        code += r'''
#include "lammpsplugin.h"
#include "version.h"
static KSpace *make_screened_solver(LAMMPS *lmp) { return new PPPMYukawa(lmp); }
extern "C" void lammpsplugin_init(void *lmp, void *handle, void *regfunc) {
  lammpsplugin_t p{};
  p.version=LAMMPS_VERSION;
  p.style="kspace";
  p.name="pppm/yukawa";
  p.info="Periodic screened Ewald ik kernel";
  p.author="dislocation contributors";
  p.creator.v1=(lammpsplugin_factory1 *) &make_screened_solver;
  p.handle=handle;
  ((lammpsplugin_regfunc) regfunc)(&p,lmp);
}
'''
    (src / "pppm_yukawa.h").write_text(header)
    (src / "pppm_yukawa.cpp").write_text(code + "\n")


if __name__ == "__main__":
    import subprocess
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("--plugin", action="store_true", help="include the loadable LAMMPS plugin entry point")
    args=parser.parse_args()
    root = args.checkout
    rev = subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip()
    if rev not in (REVISION, RELEASE_REVISION):
        parser.error(f"use LAMMPS commit {REVISION} or {RELEASE_REVISION}")
    install(root, args.plugin)
