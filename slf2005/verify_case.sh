#!/usr/bin/env bash
# Read-only audit of a newly prepared case, before simulation.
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
cd "$cc"
for spec in SRCROOT="$root" EXEROOT="$bld" RUNDIR="$run" DOUT_S_ROOT="$arc" NTASKS_ATM=512 NTHRDS_ATM=1; do
    test "$(./xmlquery --value "${spec%%=*}")" = "${spec#*=}" || { echo "Unexpected ${spec%%=*}"; exit 1; }
done
git -C "$root" merge-base --is-ancestor 21678b0a0257bd7f87aafdfe1db2ac0ba994bc7d HEAD
"$root/slf2005/apply_cam.sh" --check
test "$(git -C "$root/components/cam/src/chemistry/oslo_aero" rev-parse HEAD)" = 9202d8038a4f9d63abf289f5c4be769aad39d8c4
cmp "$base/SourceMods/src.cam/check_energy.F90" SourceMods/src.cam/check_energy.F90
test ! -e SourceMods/src.cam/micro_mg2_0.F90
python3 - "$base" "$run" "$bld" "$arc" "$rst" "$ref" <<'VALIDATE_PY'
import os
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

base, run, bld, arc, rst = map(Path, sys.argv[1:6])
reference = sys.argv[6]

def check(condition, message):
    if not condition:
        raise SystemExit(message)

def require(path):
    check(path.is_file() and path.stat().st_size > 0 and os.access(str(path), os.R_OK),
          "Missing, empty or unreadable file: " + str(path))

for p in (run, bld, arc):
    check(p.is_dir(), "Missing directory " + str(p))
    check(p.resolve() == p, "Unexpected symlink in " + str(p))
params = {e.attrib['id']: e.attrib['value'] for path in Path().glob('env_*.xml')
          for e in ET.parse(str(path)).iter('entry') if 'value' in e.attrib}
expect = dict(TOTALPES='512', RUN_TYPE='branch', RUN_STARTDATE='2005-01-01',
              RUN_REFDATE='2005-01-01', RUN_REFTOD='00000', RUN_REFCASE=reference,
              RUN_REFDIR=str(rst), GET_REFCASE='TRUE', CONTINUE_RUN='FALSE',
              STOP_OPTION='nmonths', STOP_N='12', REST_OPTION='end', RESUBMIT='0',
              DOUT_S='TRUE', CALENDAR='GREGORIAN', CAM_AEROCOM='TRUE')
for key, value in expect.items():
    check(params.get(key) == value, 'Invalid case parameter ' + key)
opts = params['CAM_CONFIG_OPTS'].split()
check(opts.count('-cosp') == opts.count('-offline_dyn') == 1, 'Check CAM_CONFIG_OPTS')
atm = (run / 'atm_in').read_text()
check(atm == Path('CaseDocs/atm_in').read_text(), 'Inconsistent CAM namelists')
old = (base / 'CaseDocs/atm_in').read_text()
keys = ('fincl1', 'use_hetfrz_classnuc')
def without_changes(content):
    return [s for s in content.splitlines() if not s.strip().startswith(keys)]
check(without_changes(atm) == without_changes(old), 'Unexpected change from archived CAM namelist')
def value(key):
    found = re.findall(r'^\s*' + key + r'\s*=\s*(.*?)\s*$', atm, flags=re.M)
    check(len(found) == 1, 'Check CAM namelist key ' + key)
    return found[0].strip("'")
for key in ('use_hetfrz_classnuc', 'rafsip_on', 'docosp', 'cosp_amwg', 'slf_isotherms',
            'met_nudge_only_uvps', 'micro_mg_do_cldice','micro_mg_do_cldliq'):
    check(value(key) == '.true.', 'Expected true for ' + key)
for key in ('met_nudge_temp', 'use_subcol_microp'):
    check(value(key) == '.false.', 'Expected false for ' + key)
for key, expected in [('hetfrz_aer_scalfac', 0.001), ('clubb_dt_low', 238.15),
                      ('clubb_meltpt_temp', 268.15), ('nhtfrq', 0), ('met_rlx_time', 6),
                      ('micro_mg_num_steps', 1), ('micro_mg_version', 2), ('micro_mg_sub_version', 0)]:
    check(float(value(key).upper().replace('D','E')) == expected, 'Unexpected ' + key)
check(set(re.findall('[A-Z]+', value('fincl1'))) ==
      set('MNUCCTO NNUCCTO MNUCCCO NNUCCCO NSACWIO'.split()), 'Check monthly tendency fields')
print('Case settings and matched CAM namelists verified')
for suffix in ('all','br','brds','brhm','brwarm'):
    require(Path(value('forestfile' + suffix)))
print('All five archived RaFSIP forest paths present')
filelist = Path(value('met_filenames_list'))
require(filelist)
metpaths = filelist.read_text().splitlines()
first = Path(value('met_data_file'))
for month in ['200412'] + ['2005%02d' % i for i in range(1,13)] + ['200601']:
    path = first.with_name(first.name.replace('200501', month))
    check(str(path) in metpaths, 'ERA5 file missing from list ' + str(path))
    require(path)
print('ERA5 forcing found from December 2004 through January 2006')
sst = Path(params['SSTICE_DATA_FILENAME'])
require(sst)
ice = (run / 'ice_in').read_text()
docn = (run / 'docn.streams.txt.prescribed').read_text()
check(str(sst) in ice and 'prescribed_ice = .true.' in ice and
      str(sst.parent) in docn and sst.name in docn, 'Check historical SST and sea ice')
check('datamode = "SSTDATA"' in (run / 'docn_in').read_text(), 'Unexpected DOCN mode')
for comp in ('atm', 'drv', 'ice', 'lnd', 'rof', 'ocn'):
    pointer = 'rpointer.' + comp
    check((run / pointer).read_bytes() == (rst / pointer).read_bytes(), 'Changed ' + pointer)
    # SSTDATA consumes only the second pointer. First file applies to slab oceans.
    filename = (run / pointer).read_text().splitlines()[int(comp == 'ocn')].strip()
    require(run / filename)
    check((run / filename).resolve() == (rst / filename).resolve(), 'Unexpected ' + pointer)
print('Historical SST/ice and all required staged restart targets verified')
VALIDATE_PY
