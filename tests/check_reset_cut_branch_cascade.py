"""Characterize the main-branch reset cascade in ResetCutBranch (PlantDisturbsMod.F90).

ResetCutBranch restarts a branch's phenology after cutting, harvest or a
defoliating disturbance. It applies only when its guard passes for the branch
it is called with: an evergreen branch that has emerged, or a non-evergreen
branch whose leaf-off count is at most FracHour4LeafoffRemob of the
requirement. When that branch is the main branch, every other branch up to
NumOfBranches_pft is reset as well, whatever its own defoliation or leaf-off
state (the cascade). Cascaded branches get the same stage and counter reset
but their leaf-out initialization flag is cleared, while the called branch's
flag is set. Resetting a secondary branch touches only that branch.

This is a characterization test of current behavior, documented as a known
limitation; a deliberate change to the cascade must update it. The production
statements of ResetCutBranch are compiled unchanged with isolated state.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantDisturbsMod.F90').read_text()
    sub = text[text.index('  subroutine ResetCutBranch('):text.index('  end subroutine ResetCutBranch')]
    first = sub.index("call PrintInfo('beg '//subname)") + len("call PrintInfo('beg '//subname)")
    body = sub[first:sub.index("call PrintInfo('end '//subname)")]
    pars = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    frac = re.search(r'^\s*FracHour4LeafoffRemob\s*=\s*real\(\(/([^/]*)/\),r8\)', pars, re.M)[1]
    fixture = r'''
module fixture
  ! Description:
  ! Isolated per-branch phenology state for the production ResetCutBranch statements.
  use iso_fortran_env, only: r8 => real64
  use ElmIDMod
  implicit none
  integer, parameter :: NZ=1, NBRANCH=3, NumGrowthStages=10
  real(r8), parameter :: FracHour4LeafoffRemob(0:5)=real((/''' + frac + r'''/),r8)
  integer :: iPlantPhenolType_pft(1),NumOfBranches_pft(1),MainBranchNum_pft(1)
  integer :: iPlantCalendar_brch(NumGrowthStages,NBRANCH,1),doInitLeafOut_brch(NBRANCH,1)
  real(r8) :: MatureGroup_pft(1),HourReq4LeafOff_brch(NBRANCH,1),Hours4LeafOff_brch(NBRANCH,1)
  real(r8) :: ShootNodeNum_brch(NBRANCH,1),MatureGroup_brch(NBRANCH,1),ShootNodeNumAtAnthesis_brch(NBRANCH,1)
  real(r8) :: TotalNodeNumNormByMatgrp_brch(NBRANCH,1),ShootNodeNumAtInitFloral_brch(NBRANCH,1)
  real(r8) :: TotReproNodeNumNormByMatrgrp_brch(NBRANCH,1),dReproNodeNumNormByMatG_brch(NBRANCH,1)
  real(r8) :: HourFailGrainFill_brch(NBRANCH,1),LeafNumberAtFloralInit_brch(NBRANCH,1)
contains
  subroutine reset_cut_branch(I,J,NB)
    ! Description:
    ! Run the unmodified production statements of ResetCutBranch.
    integer,intent(in) :: I,J ! day of year and hour, [-]
    integer,intent(in) :: NB  ! branch being reset, [-]
    logical :: nonEvergreenChk
    integer :: NBX,M
''' + body + r'''
  end subroutine reset_cut_branch
end module fixture

program reset_cut_branch_cascade_test
  ! Description:
  ! Check which branches ResetCutBranch resets and with what state.
  use fixture
  implicit none
  integer, parameter :: TODAY=226
  integer :: n=0

  ! Evergreen, emerged main branch reset: main and both secondaries reset (cascade).
  call midseason(iphenotyp_evgreen); call reset_cut_branch(TODAY,12,1)
  call reset_state(1,'main'); call check(doInitLeafOut_brch(1,1)==itrue,'main: leaf-out initialization set')
  call reset_state(2,'cascaded secondary 2'); call check(doInitLeafOut_brch(2,1)==0,'cascaded secondary 2: leaf-out initialization cleared')
  call reset_state(3,'cascaded secondary 3'); call check(doInitLeafOut_brch(3,1)==0,'cascaded secondary 3: leaf-out initialization cleared')

  ! Resetting a secondary branch touches only that branch.
  call midseason(iphenotyp_evgreen); call reset_cut_branch(TODAY,12,2)
  call reset_state(2,'secondary reset directly'); call check(doInitLeafOut_brch(2,1)==itrue,'secondary reset directly: initialization set')
  call untouched(1,'main when a secondary is reset'); call untouched(3,'other secondary when a secondary is reset')

  ! Branch slots beyond NumOfBranches_pft are not part of the cascade.
  call midseason(iphenotyp_evgreen); NumOfBranches_pft=2; call reset_cut_branch(TODAY,12,1)
  call reset_state(2,'secondary within NumOfBranches'); call untouched(3,'slot beyond NumOfBranches')

  ! Evergreen main branch that has not emerged: nothing is reset.
  call midseason(iphenotyp_evgreen); iPlantCalendar_brch(ipltcal_Emerge,1,1)=0; call reset_cut_branch(TODAY,12,1)
  call check(iPlantCalendar_brch(ipltcal_Emerge,1,1)==0,'unemerged evergreen main: emergence date unchanged')
  call untouched(2,'secondary when evergreen main has not emerged')

  ! Cold-deciduous main past the leaf-off threshold: nothing is reset, even a secondary whose own count is low.
  call midseason(iphenotyp_coldecid)
  Hours4LeafOff_brch(1,1)=0.6_r8*HourReq4LeafOff_brch(1,1); Hours4LeafOff_brch(2,1)=0._r8
  call reset_cut_branch(TODAY,12,1)
  call untouched(1,'deciduous main past its leaf-off threshold'); call untouched(2,'secondary of a blocked main')

  ! Cold-deciduous main below the threshold: cascade regardless of a secondary's own leaf-off count.
  call midseason(iphenotyp_coldecid)
  Hours4LeafOff_brch(1,1)=0.4_r8*HourReq4LeafOff_brch(1,1); Hours4LeafOff_brch(2,1)=0.9_r8*HourReq4LeafOff_brch(2,1)
  call reset_cut_branch(TODAY,12,1)
  call reset_state(1,'deciduous main below threshold'); call reset_state(2,'secondary past its own leaf-off threshold (no per-branch guard)')

  ! Threshold boundary: a leaf-off count exactly at the threshold still resets.
  call midseason(iphenotyp_coldecid)
  Hours4LeafOff_brch(1,1)=FracHour4LeafoffRemob(iphenotyp_coldecid)*HourReq4LeafOff_brch(1,1)
  call reset_cut_branch(TODAY,12,1)
  call reset_state(1,'deciduous main exactly at threshold')

  print '(a,i0,a)', ' PASS: ',n,' ResetCutBranch cascade checks'
contains
  subroutine midseason(phenotype)
    ! Description:
    ! Three branches, main = 1, mid-season: emerged on day 120, floral initiation day 180, counters advanced.
    integer,intent(in) :: phenotype ! seasonal phenology type, [-]
    integer :: ib
    iPlantPhenolType_pft=phenotype; NumOfBranches_pft=3; MainBranchNum_pft=1; MatureGroup_pft=8._r8
    iPlantCalendar_brch=0; iPlantCalendar_brch(ipltcal_Emerge,:,1)=120; iPlantCalendar_brch(2,:,1)=180
    iPlantCalendar_brch(5,:,1)=200; doInitLeafOut_brch=7
    HourReq4LeafOff_brch=500._r8; Hours4LeafOff_brch=0._r8
    do ib=1,NBRANCH
      ShootNodeNum_brch(ib,1)=10._r8+ib; MatureGroup_brch(ib,1)=3._r8
      ShootNodeNumAtAnthesis_brch(ib,1)=9._r8; TotalNodeNumNormByMatgrp_brch(ib,1)=1.5_r8
      ShootNodeNumAtInitFloral_brch(ib,1)=6._r8; TotReproNodeNumNormByMatrgrp_brch(ib,1)=0.7_r8
      dReproNodeNumNormByMatG_brch(ib,1)=0.01_r8; HourFailGrainFill_brch(ib,1)=24._r8
      LeafNumberAtFloralInit_brch(ib,1)=5._r8
    enddo
  end subroutine midseason
  subroutine reset_state(ib,label)
    ! Description:
    ! Expect the reset phenology of branch ib: emerged today, later stages cleared, counters restarted.
    integer,intent(in) :: ib             ! branch index
    character(len=*),intent(in) :: label ! branch being checked
    call check(iPlantCalendar_brch(ipltcal_Emerge,ib,1)==TODAY,label//': emergence date set to today')
    call check(all(iPlantCalendar_brch(2:NumGrowthStages,ib,1)==0),label//': later stage dates cleared')
    call check(MatureGroup_brch(ib,1)==MatureGroup_pft(1),label//': maturity group restored')
    call check(ShootNodeNumAtInitFloral_brch(ib,1)==ShootNodeNum_brch(ib,1),label//': node baseline set to current nodes')
    call check(ShootNodeNumAtAnthesis_brch(ib,1)==0._r8 .and. TotalNodeNumNormByMatgrp_brch(ib,1)==0._r8 &
      .and. TotReproNodeNumNormByMatrgrp_brch(ib,1)==0._r8 .and. dReproNodeNumNormByMatG_brch(ib,1)==0._r8 &
      .and. HourFailGrainFill_brch(ib,1)==0._r8 .and. LeafNumberAtFloralInit_brch(ib,1)==0._r8,label//': development counters zeroed')
  end subroutine reset_state
  subroutine untouched(ib,label)
    ! Description:
    ! Expect branch ib to keep its mid-season state.
    integer,intent(in) :: ib             ! branch index
    character(len=*),intent(in) :: label ! branch being checked
    call check(iPlantCalendar_brch(ipltcal_Emerge,ib,1)==120 .and. iPlantCalendar_brch(2,ib,1)==180 &
      .and. iPlantCalendar_brch(5,ib,1)==200,label//': stage dates unchanged')
    call check(doInitLeafOut_brch(ib,1)==7 .and. MatureGroup_brch(ib,1)==3._r8 .and. TotalNodeNumNormByMatgrp_brch(ib,1)==1.5_r8, &
      label//': flags and counters unchanged')
  end subroutine untouched
  subroutine check(ok,label)
    ! Description:
    ! Stop with a message when a logical expectation fails.
    logical,intent(in) :: ok             ! expectation
    character(len=*),intent(in) :: label ! behavior being checked
    n=n+1
    if(.not.ok)then
      print *, 'FAIL: ',label
      error stop 1
    endif
  end subroutine check
end program reset_cut_branch_cascade_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_reset_cascade_') as tmp:
        path = Path(tmp)
        source = path / 'test.F90'
        source.write_text(fixture)
        exe = path / 'test.x'
        subprocess.run(shlex.split(args.fc) + ['-O0', '-g', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                        '-ffree-line-length-none', str(ROOT / 'f90src/Modelconfig/ElmIDMod.F90'), str(source),
                        '-o', str(exe)], check=True, cwd=path)
        subprocess.run([str(exe)], check=True, cwd=path)


if __name__ == '__main__':
    main()
