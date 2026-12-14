"""Compile the old and new accumulation loops in isolation on identical columns."""
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
cam = here.parent / "components/cam"
src = "src/NorESM/micro_mg_cam.F90"
old = subprocess.check_output(["git","show","d400bad84214704deb6b1b31ef482835c99d3292:"+src],
                              cwd=str(cam), universal_newlines=True)
new = (cam / src).read_text()

def section(s, start, end):
    return s[s.index(start):s.index(end, s.index(start))]

program = """
program check_columns
  use slf_diagnostics
  use iso_fortran_env, only: r8=>real64
  implicit none
  integer, parameter :: pcols=512, ncol=pcols, pver=32, top_lev=1, ixcldliq=1, ixcldice=2
  integer, parameter :: nisotherms_mpc=9, nslfbins=11
  type :: physics
     real(r8) :: q(pcols,pver,2), t(pcols,pver)
  end type
  type(physics) :: state_loc
  real(r8) :: isotherms_mpc_midpoints(9),isotherms_mpc_bounds(2,9),slfbins_midpoints(11),slfbins_bounds(2,11)
  real(r8), dimension(pcols,pver) :: cld, icimrst, icwmrst, cldtau, sadliq_old, sadliq_grid, sadice_grid
  real(r8), dimension(pcols,pver) :: bergo_grid, bergso_grid, rho
  integer :: i,k,t,s
  type(slf_column) :: column_mask
  real(r8) :: slf_sample(4,4), slf_sum(pcols,nisotherms_mpc,4,4)
  logical :: calioptest(pcols), cloudtoptest
""" + section(old,'   real(r8) :: slfxcld_isotm(', '   real(r8) :: precipbinocc_cc(') + """
""" + section(old,'   do t=1,nisotherms_mpc', "   call add_hist_coord('isotherms_mpc'") + """
""" + section(old,'   slfbins_midpoints   =', "   call add_hist_coord('slfbins'") + """
  bergo_grid=0._r8
  bergso_grid=0._r8
  do i=1,ncol
    do k=1,pver
       t=1+mod(31*i+5*k,9)
       state_loc%t(i,k)=isotherms_mpc_midpoints(t)+0.25_r8*(mod(i+3*k,13)-6)
       cld(i,k)=mod(73*i+17*k,101)/100._r8
       cldtau(i,k)=mod(11*i+7*k,41)/10._r8
       rho(i,k)=0.3_r8+0.03_r8*k
       sadliq_grid(i,k)=mod(17*i+11*k,23)*1.e-3_r8
       sadice_grid(i,k)=mod(7*i+13*k,19)*1.e-4_r8
       icimrst(i,k)=sadice_grid(i,k)*0.1_r8
       icwmrst(i,k)=sadliq_grid(i,k)*0.01_r8
       state_loc%q(i,k,1)=cld(i,k)*icwmrst(i,k)
       state_loc%q(i,k,2)=cld(i,k)*icimrst(i,k)
    end do
  end do
""" + section(old,'   slfxcld_isotm                     = 0._r8','   precipbinocc_cl ') + """
""" + section(old, '   ! Calculate variables without accounting', '   do i=1,ncol\n      do pr=1,nprecipbins') + """
  sadliq_old=sadliq_grid
  sadliq_grid=4._r8*rho*1.e-2_r8*sadliq_old
""" + section(new,'   slf_sum = 0._r8','   precipbinocc_cl ') + """
""" + section(new,'   ! Evaluate once per post-MG2 layer', '   do i=1,ncol\n      do pr=1,nprecipbins') + """
  if (any(slf_sum(:,:,slf_old,slf_all)/=slfxcld_isotm_nonsim)) error stop 'legacy all'
  if (any(slf_sum(:,:,slf_old,slf_screen)/=slfxcld_isotm)) error stop 'legacy screened'
  if (any(slf_sum(:,:,slf_old,slf_top)/=ct_slfxcld_isotm)) error stop 'legacy top'
  if (any(slf_sum(:,:,slf_weight,slf_all)/=cld_isotm_nonsim)) error stop 'legacy all weight'
  if (any(slf_sum(:,:,slf_weight,slf_screen)/=cld_isotm)) error stop 'legacy screened weight'
  if (any(slf_sum(:,:,slf_weight,slf_top)/=ct_cld_isotm)) error stop 'legacy top weight'
  if (maxval(abs(sum(cld_isotm_slf,dim=3)-cld_isotm))>1.e-12_r8) error stop 'screened histogram'
  if (maxval(abs(sum(cld_isotm_slf_nonsim,dim=3)-cld_isotm_nonsim))>1.e-12_r8) error stop 'all histogram'
  if (sum(slf_sum(:,:,slf_weight,slf_stop))>=sum(ct_cld_isotm)) error stop 'no opaque differences'
  if (any(slf_sum(:,:,:,slf_stop)>slf_sum(:,:,:,slf_top))) error stop 'top subset'
  if (any(slf_sum(:,:,slf_area,:)>slf_sum(:,:,slf_old,:))) error stop 'correction direction'
  print *, 'PASS 512 x 32 levels, legacy numerators and weights agree exactly, both histograms close'
end program
"""
with tempfile.TemporaryDirectory(dir=str(here)) as tmp:
    path = Path(tmp) / 'columns.F90'
    path.write_text(program)
    subprocess.run(["gfortran","-std=f2008","-O0","-fcheck=all","-ffpe-trap=zero,invalid,overflow",
                    "-ffree-line-length-none", str(cam / "src/NorESM/slf_diagnostics.F90"),
                    str(path),"-o","columns"],cwd=tmp,check=True)
    subprocess.run(["./columns"],cwd=tmp,check=True)
