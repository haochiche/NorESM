"""Check CAM wiring and compile only the isolated diagnostics, never the model driver."""
from pathlib import Path
import re
import subprocess
import tempfile

here = Path(__file__).resolve().parent
src = here.parent / "components/cam/src"
mg = src / "NorESM"
cam = (mg / "micro_mg_cam.F90").read_text()
cosp = (src / "physics/cam/cospsimulator_intr.F90").read_text()
assert "'K', isotherms_mpc_midpoints" in cam and "within 1.0C)', 'K'" in cosp
assert "sadliq(i,k) = liquid_surface_density(dumnc(i,k), pgam(i,k), lamc(i,k), rho(i,k))" in (mg / "micro_mg2_0.F90").read_text()
# Only two SLF numerator families are allowed on the four samples.
fields = re.findall(r"call addfld\s*\('((?:CT(?:STOP)?_)?SLF\w*XCLD_ISOTM(?:_NONSIM)?)'", cam)
assert len(fields) == 8, fields
for method, template in {"all": "{}_NONSIM", "screen": "{}", "top": "CT_{}", "stop": "CTSTOP_{}"}.items():
    for index, field in {"area":"SLFXCLD", "mass":"SLFMASSXCLD", "weight":"CLD"}.items():
        name = template.format(field + "_ISOTM")
        assert len(name) <= 24
        assert cam.count("call addfld ('%s'," % name) == 1
        assert cam.count("call add_default ('%s', 1, ' ')" % name) == 1
        assert cam.count("call outfld('%s', slf_sum(:,:,slf_%s,slf_%s)," % (name,index,method)) == 1
for name in "NNUCCCO NNUCCTO MNUCCCO MNUCCTO NSACWIO".split():
    for method in ["addfld", "outfld"]:
        assert re.search(r"call "+method+r"\s*\(\s*'"+name+r"\s*'", cam), (method, name)
print("PASS 8 monthly ratios, four weights, five process fields and shared coordinate units", flush=True)
coord = """
  integer, parameter :: nisotherms_mpc=9
  real(r8) :: isotherms_mpc_midpoints(9),isotherms_mpc_bounds(2,9)
  real(r8) :: slfbins_midpoints(11),slfbins_bounds(2,11)
"""
coord += cam[cam.index("   do t=1,nisotherms_mpc"):cam.index("   call add_hist_coord('isotherms_mpc'")]
coord += cam[cam.index("   slfbins_midpoints   ="):cam.index("   call add_hist_coord('slfbins'")]
with tempfile.TemporaryDirectory(dir=str(here)) as tmp:
    (Path(tmp) / "cam_bins.inc").write_text(coord)
    subprocess.run(["gfortran","-std=f2008","-O0","-fcheck=all","-ffpe-trap=zero,invalid,overflow",
                    "-I.",str(mg / "slf_diagnostics.F90"),str(here / "test_slf.F90"),"-o","test_slf"],
                   cwd=tmp,check=True)
    subprocess.run(["./test_slf"],cwd=tmp,check=True)
