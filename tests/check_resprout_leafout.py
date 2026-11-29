"""Exercise regrowth after total shoot loss: SetDeadPlant followed by branch initiation.

A perennial with live roots whose branches have all died is not reseeded
(SetDeadPlant), so it is not re-initialized by InitPlantPhenoMorphoBio.
Dead-branch cleanup (LiterFallDeadBranches) leaves the dead branch with
leaf-out disabled. When root_shoot_branching starts the first branch of the
new shoot, that branch must start with the leaf-out state of a newly
initialized plant (leaf-out and leaf-off enabled, leaf-out initialization
pending, zero leaf-out hours), so the seasonal heat requirement, not a stale
flag, decides when it flushes. A secondary branch added to a live shoot keeps
its own leaf-out state.

The production statements of SetDeadPlant (LitterFallMod.F90) and of the
branch-initiation loop D120 in root_shoot_branching (PlantPhenolMod.F90) are
compiled unchanged with isolated state; expectations are specified here.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def between(text, start_marker, stop_marker):
    """Return the text after start_marker up to (not including) stop_marker."""
    first = text.index(start_marker) + len(start_marker)
    return text[first:text.index(stop_marker, first)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    litter = (ROOT / 'f90src/Plant_bgc/LitterFallMod.F90').read_text()
    phenol = (ROOT / 'f90src/Plant_bgc/PlantPhenolMod.F90').read_text()
    dead = litter[litter.index('  subroutine SetDeadPlant('):litter.index('  end subroutine SetDeadPlant')]
    dead = between(dead, "call PrintInfo('beg '//subname)", "call PrintInfo('end '//subname)")
    branching = phenol[phenol.index('  subroutine root_shoot_branching('):]
    start = branching.index('D120: DO NB=1,MaxNumBranches')
    stop = branching.index('ENDDO D120', start) + len('ENDDO D120')
    loop = branching[start:stop]
    maxbranch = re.search(r'^\s*integer\s*,\s*parameter\s*::\s*BranchNumMax\(0:3\)=[^\n!]*', phenol, re.M)[0]
    fixture = r'''
module fixture
  ! Description:
  ! Isolated per-PFT and per-branch state for SetDeadPlant and branch initiation.
  use iso_fortran_env, only: r8 => real64
  use ElmIDMod
  implicit none
  integer, parameter :: NZ=1, MaxNumBranches=5
''' + maxbranch + r'''
  integer :: NumDeadBranches,NB,BranchNumber_new
  logical :: FirstBranch
  integer :: NumOfBranches_pft(1),BranchNumber_pft(1),doInitPlant_pft(1),iPlantPhenolPattern_pft(1)
  integer :: iPlantTurnoverPattern_pft(1),MainBranchNum_pft(1),jHarvstType_pft(1)
  integer :: isPlantRootAlive_pft(1),isPlantShootAlive_pft(1)
  integer :: isPlantBranchAlive_brch(MaxNumBranches,1),BranchNumerID_brch(MaxNumBranches,1)
  integer :: doInitLeafOut_brch(MaxNumBranches,1),EnablePlantLeafOut_brch(MaxNumBranches,1),doPlantLeaveOff_brch(MaxNumBranches,1)
  logical :: doReSeed_pft(1)
  real(r8) :: HoursTooLowPsiCan_pft(1),CanopyBiomWater_pft(1),SeasonalNonstElms_pft(3,1),RootElms_pft(3,1)
  real(r8) :: PlantPopuLive_pft(1),HypocotHeight_pft(1),MatureGroup_pft(1),NumCogrowthNode_pft(1)
  real(r8) :: FracGroth2Node_pft(1),ShootNodeNumAtPlanting_pft(1)
  real(r8) :: ShootNodeNum_brch(MaxNumBranches,1),Hours4Leafout_brch(MaxNumBranches,1)
  real(r8) :: FloralDevNodes_brch(MaxNumBranches,1),MatureGroup_brch(MaxNumBranches,1)
  real(r8) :: QH2OLoss_lnds,H2OLoss_CumYr_col,QCanopyWatLoss2Dist_col
contains
  subroutine dead_plant()
    ! Description:
    ! Run the unmodified production statements of SetDeadPlant.
''' + dead + r'''
  end subroutine dead_plant
  subroutine initiate_branch()
    ! Description:
    ! Run the unmodified production branch-initiation loop of root_shoot_branching.
''' + loop + r'''
  end subroutine initiate_branch
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! scalar to bound below by zero
    AZMAX1=max(0._r8,value)
  end function AZMAX1
end module fixture

program resprout_leafout_test
  ! Description:
  ! Check the leaf-out state of the first branch of a resprouting shoot.
  use fixture
  implicit none
  integer :: n=0

  ! Established perennial, single branch died; dead-branch cleanup state; live roots.
  call established(); call dead_cleanup(1)
  NumDeadBranches=1
  call dead_plant()
  call check(.not.doReSeed_pft(1),'live-root perennial is not reseeded')
  call check(NumOfBranches_pft(1)==0,'no branches left before regrowth')
  call initiate_branch()
  call check(NumOfBranches_pft(1)==1 .and. isPlantBranchAlive_brch(1,1)==itrue,'main branch restarted')
  call check(isPlantShootAlive_pft(1)==itrue,'shoot alive again')
  call check(EnablePlantLeafOut_brch(1,1)==itrue,'resprout: leaf-out hour accumulation enabled')
  call check(doInitLeafOut_brch(1,1)==itrue,'resprout: leaf-out initialization pending')
  call check(doPlantLeaveOff_brch(1,1)==itrue,'resprout: leaf-off accumulation enabled')
  call near(Hours4Leafout_brch(1,1),0._r8,'resprout: leaf-out hours start from zero')
  call near(HypocotHeight_pft(1),0.06_r8,'resprout keeps its hypocotyl height')
  call near(MatureGroup_brch(1,1),MatureGroup_pft(1),'perennial branch uses the PFT maturity group')

  ! Secondary branch on a live shoot keeps its own leaf-out state.
  call established()
  EnablePlantLeafOut_brch(2,1)=0; doInitLeafOut_brch(2,1)=0; doPlantLeaveOff_brch(2,1)=0
  call initiate_branch()
  call check(NumOfBranches_pft(1)==2 .and. isPlantBranchAlive_brch(2,1)==itrue,'secondary branch initiated')
  call check(EnablePlantLeafOut_brch(2,1)==0 .and. doInitLeafOut_brch(2,1)==0 .and. doPlantLeaveOff_brch(2,1)==0, &
    'secondary branch keeps its leaf-out state')
  call check(EnablePlantLeafOut_brch(1,1)==itrue,'existing main branch untouched')

  ! Seedling first branch: leaf-out state as set by plant initialization (unchanged).
  call established(); NumOfBranches_pft=0; BranchNumber_pft=0; isPlantBranchAlive_brch=0
  doInitLeafOut_brch=itrue; EnablePlantLeafOut_brch=itrue; doPlantLeaveOff_brch=itrue
  call initiate_branch()
  call check(EnablePlantLeafOut_brch(1,1)==itrue .and. doInitLeafOut_brch(1,1)==itrue .and. doPlantLeaveOff_brch(1,1)==itrue, &
    'seedling first branch keeps the initialized leaf-out state')

  print '(a,i0,a)', ' PASS: ',n,' resprout leaf-out checks'
contains
  subroutine established()
    ! Description:
    ! Cold-deciduous perennial with one live main branch, hypocotyl 6 cm (seed 4 cm), ample storage.
    NumOfBranches_pft=1; BranchNumber_pft=1; doInitPlant_pft=0; iPlantPhenolPattern_pft=iplt_perennial
    iPlantTurnoverPattern_pft=0; MainBranchNum_pft=1; jHarvstType_pft=jharvtyp_noaction
    isPlantRootAlive_pft=itrue; isPlantShootAlive_pft=itrue; doReSeed_pft=.false.
    isPlantBranchAlive_brch=0; isPlantBranchAlive_brch(1,1)=itrue; BranchNumerID_brch=0
    doInitLeafOut_brch=0; EnablePlantLeafOut_brch=0; doPlantLeaveOff_brch=itrue
    EnablePlantLeafOut_brch(1,1)=itrue
    HoursTooLowPsiCan_pft=0._r8; CanopyBiomWater_pft=0.1_r8
    SeasonalNonstElms_pft=0._r8; SeasonalNonstElms_pft(ielmc,1)=2.2_r8
    RootElms_pft=0._r8; RootElms_pft(ielmc,1)=0.3_r8
    PlantPopuLive_pft=0.4_r8; HypocotHeight_pft=0.06_r8; MatureGroup_pft=8._r8
    NumCogrowthNode_pft=2._r8; FracGroth2Node_pft=1._r8; ShootNodeNumAtPlanting_pft=4._r8
    ShootNodeNum_brch=0._r8; ShootNodeNum_brch(1,1)=20._r8
    Hours4Leafout_brch=7._r8; FloralDevNodes_brch=3._r8; MatureGroup_brch=0._r8
    QH2OLoss_lnds=0._r8; H2OLoss_CumYr_col=0._r8; QCanopyWatLoss2Dist_col=0._r8
  end subroutine established
  subroutine dead_cleanup(ib)
    ! Description:
    ! Branch state as left by LiterFallDeadBranches for a dead branch:
    ! not alive, leaf-out initialization pending, leaf-out disabled, leaf-off enabled.
    integer,intent(in) :: ib ! dead branch index
    isPlantBranchAlive_brch(ib,1)=0; doInitLeafOut_brch(ib,1)=itrue
    EnablePlantLeafOut_brch(ib,1)=0; doPlantLeaveOff_brch(ib,1)=itrue
    ShootNodeNum_brch(ib,1)=0._r8; Hours4Leafout_brch(ib,1)=0._r8
  end subroutine dead_cleanup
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
  subroutine near(actual,expected,label)
    ! Description:
    ! Compare a production result against an independently specified value.
    real(r8),intent(in) :: actual,expected ! value from the production statements and its expectation
    character(len=*),intent(in) :: label   ! behavior being checked
    call check(abs(actual-expected)<=1.e-12_r8,label)
  end subroutine near
end program resprout_leafout_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_resprout_leafout_') as tmp:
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
