"""Check both fractions against independent full-column masks on synthetic data."""
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
cam = here.parent / "components/cam"
src = "src/NorESM/micro_mg_cam.F90"
source = (cam / src).read_text()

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
  real(r8), dimension(pcols,pver) :: cld, icimrst, icwmrst, cldtau, sadliq_grid, sadice_grid
  real(r8), dimension(pcols,pver) :: bergo_grid, bergso_grid
  integer :: i,k,t,s,j
  type(slf_column) :: column_mask
  real(r8) :: slf_sample(3,4), slf_sum(pcols,nisotherms_mpc,3,4), reference(pcols,9,3,4)
  real(r8) :: totals(3)
  logical :: eligible(pver), candidates(pver), include_layer(4)
""" + section(source,'   real(r8) :: sadliqxcld_isotm(', '   real(r8) :: precipbinocc_cc(') + """
""" + section(source,'   do t=1,nisotherms_mpc', "   call add_hist_coord('isotherms_mpc'") + """
""" + section(source,'   slfbins_midpoints   =', "   call add_hist_coord('slfbins'") + """
  bergo_grid=0._r8
  bergso_grid=0._r8
  do i=1,ncol
    do k=1,pver
       t=1+mod(31*i+5*k,9)
       state_loc%t(i,k)=isotherms_mpc_midpoints(t)+0.25_r8*(mod(i+3*k,13)-6)
       cld(i,k)=mod(73*i+17*k,101)/100._r8
       cldtau(i,k)=mod(11*i+7*k,41)/10._r8
       sadliq_grid(i,k)=mod(17*i+11*k,23)*4.e-5_r8
       sadice_grid(i,k)=mod(7*i+13*k,19)*1.e-4_r8
       icimrst(i,k)=sadice_grid(i,k)*0.1_r8
       icwmrst(i,k)=sadliq_grid(i,k)*0.01_r8
       state_loc%q(i,k,1)=cld(i,k)*icwmrst(i,k)
       state_loc%q(i,k,2)=cld(i,k)*icimrst(i,k)
    end do
  end do
  reference=0._r8
  do i=1,ncol
    eligible = cld(i,:)>0.01 .and. icimrst(i,:)+icwmrst(i,:)>1.e-7_r8
    candidates = eligible .and. cldtau(i,:)>0.3 .and. cldtau(i,:)<3._r8
    do k=1,pver
       if (.not.eligible(k)) cycle
       include_layer(slf_all)=.true.
       include_layer(slf_screen)=.not.any(eligible(:k-1).and.cldtau(i,:k-1)>3._r8)
       include_layer(slf_top)=candidates(k).and..not.any(candidates(:k-1))
       include_layer(slf_stop)=include_layer(slf_top).and..not.any(eligible(:k-1).and.cldtau(i,:k-1)>=3._r8)
       totals=cld(i,k)*[sadliq_grid(i,k)/(sadliq_grid(i,k)+sadice_grid(i,k)), &
                         state_loc%q(i,k,1)/sum(state_loc%q(i,k,:)), 1._r8]
       do t=1,9
          if (state_loc%t(i,k)<=isotherms_mpc_midpoints(t)-1 .or. state_loc%t(i,k)>isotherms_mpc_midpoints(t)+1) cycle
          do j=1,4
             if (include_layer(j)) reference(i,t,:,j)=reference(i,t,:,j)+totals
          end do
       end do
    end do
  end do
""" + section(source,'   slf_sum = 0._r8','   precipbinocc_cl ') + """
""" + section(source,'   ! Evaluate once per post-MG2 layer', '   do i=1,ncol\n      do pr=1,nprecipbins') + """
  if (maxval(abs(slf_sum-reference))>1.e-12_r8) error stop 'paired numerators or weights'
  if (maxval(abs(sum(cld_isotm_slf,dim=3)-reference(:,:,slf_weight,slf_screen)))>1.e-12_r8) error stop 'screened histogram'
  if (maxval(abs(sum(cld_isotm_slf_nonsim,dim=3)-reference(:,:,slf_weight,slf_all)))>1.e-12_r8) error stop 'all histogram'
  if (sum(slf_sum(:,:,slf_weight,slf_stop))>=sum(slf_sum(:,:,slf_weight,slf_top))) error stop 'no opaque differences'
  if (any(slf_sum(:,:,:,slf_stop)>slf_sum(:,:,:,slf_top))) error stop 'top subset'
  print *, 'PASS 512 x 32 layers, eight numerators and four weights agree with independent masks, both histograms close'
end program
"""
with tempfile.TemporaryDirectory(dir=str(here)) as tmp:
    path = Path(tmp) / 'columns.F90'
    path.write_text(program)
    subprocess.run(["gfortran","-std=f2008","-O0","-fcheck=all","-ffpe-trap=zero,invalid,overflow",
                    "-ffree-line-length-none", str(cam / "src/NorESM/slf_diagnostics.F90"),
                    str(path),"-o","columns"],cwd=tmp,check=True)
    subprocess.run(["./columns"],cwd=tmp,check=True)
