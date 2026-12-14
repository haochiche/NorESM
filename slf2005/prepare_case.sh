#!/usr/bin/env bash
# Betzy only. Refuses to reuse a case, scratch directory or archive.
# Requires the independent checkout with the SLF changes already applied.
set -e
root=/cluster/home/cheh/NorESM_SLF_compare
name=NFHIST_RaFSIP_SLF_2005_f09_f09_mtn14
cc=/cluster/projects/nn9600k/haochi/cases/$name
w=/cluster/work/users/cheh
bld=$w/noresm/$name/bld
run=$w/noresm/$name/run
arc=$w/archive/$name
old=NFHIST_Meyer_duat_2005_f09_f09_mtn14
base=$w/archive/$old/case/$old
ref=NFHIST_Meyer_duat_f09_f09_mtn14
rst=/cluster/projects/nn9600k/haochi/NorESM_data/restarts/$ref/2005-01-01
for path in "$cc" "$w/noresm/$name" "$arc"; do if test -e "$path" || test -L "$path"; then echo "$path exists"; exit 1; fi; done
"$root/slf2005/apply_cam.sh" --check
cd "$root/cime/scripts"
./create_newcase --case "$cc" --compset NFHIST --res f09_f09_mtn14 --machine betzy --project nn9600k --run-unsupported
cd "$cc"
for spec in EXEROOT="$bld" RUNDIR="$run" DOUT_S_ROOT="$arc"; do
  test "$(./xmlquery --value "${spec%%=*}")" = "${spec#*=}" || { echo "Unexpected ${spec%%=*}"; exit 1; }
done
mkdir "$arc"
./xmlchange 'CAM_CONFIG_OPTS=-phys cam6 -chem trop_mam_oslo -camnor -cosp -offline_dyn,CAM_AEROCOM=TRUE,CALENDAR=GREGORIAN'
./xmlchange "RUN_TYPE=branch,RUN_REFCASE=$ref,RUN_REFDIR=$rst,RUN_REFDATE=2005-01-01,RUN_REFTOD=00000,RUN_STARTDATE=2005-01-01,GET_REFCASE=TRUE,CONTINUE_RUN=FALSE"
./xmlchange 'STOP_OPTION=nmonths,STOP_N=12,REST_OPTION=end,REST_N=1,RESUBMIT=0,DOUT_S=TRUE,DOUT_S_SAVE_INTERIM_RESTART_FILES=FALSE'
./xmlchange SSTICE_DATA_FILENAME=/cluster/shared/noresm/inputdata/atm/cam/sst/sst_HadOIBl_bc_0.9x1.25_1850_2020_c210521.nc
./xmlchange JOB_WALLCLOCK_TIME=12:00:00
./case.setup
test ! -e SourceMods/src.cam/check_energy.F90
cp -n "$base/SourceMods/src.cam/check_energy.F90" SourceMods/src.cam/
test ! -e SourceMods/src.cam/micro_mg2_0.F90
if grep -qvE '^[[:space:]]*(!.*)?$' user_nl_cam; then echo 'Found existing namelist settings'; exit 1; fi
cat >> user_nl_cam <<'END_CAM'

! NFHIST 2005, ERA5 winds and surface pressure, matched SLF diagnostics.
nhtfrq = 0
fincl1 = 'MNUCCTO','NNUCCTO','MNUCCCO','NNUCCCO','NSACWIO'

&phys_ctl_nl
  history_aerosol = .true.
  use_hetfrz_classnuc = .true.
/

&hetfrz_classnuc_nl
  hetfrz_aer_scalfac = 0.001D0
/

&sec_ice_nl
  rafsip_on = .true.
/

&clubb_noresm_nl
  clubb_meltpt_temp = 268.15D0
  clubb_dt_low = 238.15D0
/

&cospsimulator_nl
  docosp = .true.
  cosp_amwg = .true.
/

&slfsimulator_nl
  slf_isotherms = .true.
/

END_CAM
sed -n '/^&metdata_nl/,/^\/$/p' "$base/user_nl_cam" | sed 's/[[:blank:]]*$//' >> user_nl_cam
grep -q 'met_nudge_only_uvps = .true.' user_nl_cam
./preview_namelists
./check_input_data
