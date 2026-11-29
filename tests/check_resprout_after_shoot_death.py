"""Exercise the resprout rule in SetDeadPlant (LitterFallMod.F90).

When every branch of a PFT has died, a plant whose root system is still alive
must resprout: it is not reseeded and keeps its established hypocotyl height,
so root_shoot_branching can start a new main branch and TestPlantEmergence
passes as soon as that shoot has leaf area. Only a plant whose root system has
died (perennial storage below 1e-4 of root C, an annual, a stand-replacing
harvest or no live population) is reseeded and has its hypocotyl height
zeroed. Nothing changes while some branches are still alive.

The production statements of SetDeadPlant are compiled unchanged with
isolated state; the expectations are specified independently here.
"""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def body(text):
    """Return the executable statements of SetDeadPlant, without the PrintInfo calls."""
    start = text.index('  subroutine SetDeadPlant(')
    stop = text.index('  end subroutine SetDeadPlant', start)
    sub = text[start:stop]
    first = sub.index("call PrintInfo('beg '//subname)") + len("call PrintInfo('beg '//subname)")
    last = sub.index("call PrintInfo('end '//subname)")
    return sub[first:last]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    block = body((ROOT / 'f90src/Plant_bgc/LitterFallMod.F90').read_text())
    fixture = r'''
module fixture
  ! Description:
  ! Isolated per-PFT state read and written by the production SetDeadPlant statements.
  use iso_fortran_env, only: r8 => real64
  use ElmIDMod
  implicit none
  integer, parameter :: NZ=1
  integer :: NumDeadBranches                       ! dead branches this step, [-]
  integer :: NumOfBranches_pft(1),BranchNumber_pft(1),doInitPlant_pft(1),iPlantPhenolPattern_pft(1)
  integer :: jHarvstType_pft(1),isPlantRootAlive_pft(1),isPlantShootAlive_pft(1)
  logical :: doReSeed_pft(1)                       ! reseed request, [-]
  real(r8) :: HoursTooLowPsiCan_pft(1),CanopyBiomWater_pft(1),SeasonalNonstElms_pft(3,1),RootElms_pft(3,1)
  real(r8) :: PlantPopuLive_pft(1),HypocotHeight_pft(1)
  real(r8) :: QH2OLoss_lnds,H2OLoss_CumYr_col,QCanopyWatLoss2Dist_col
contains
  subroutine dead_plant()
    ! Description:
    ! Run the unmodified production statements of SetDeadPlant.
''' + block + r'''
  end subroutine dead_plant
end module fixture

program resprout_after_shoot_death_test
  ! Description:
  ! Check reseeding and hypocotyl height after total and partial branch death.
  use fixture
  implicit none
  integer :: n=0

  ! Established perennial, all branches dead, ample storage: resprout.
  call reset(); call dead_plant()
  call check(.not.doReSeed_pft(1),'perennial with live roots is not reseeded')
  call near(HypocotHeight_pft(1),0.06_r8,'perennial with live roots keeps its hypocotyl height')
  call check(isPlantRootAlive_pft(1)==itrue,'root system stays alive')
  call check(isPlantShootAlive_pft(1)/=itrue,'shoot is flagged dead until a new branch starts')
  call check(NumOfBranches_pft(1)==0 .and. BranchNumber_pft(1)==0,'branch count cleared for root_shoot_branching')
  call near(CanopyBiomWater_pft(1),0._r8,'canopy water removed with the dead shoot')
  call near(QH2OLoss_lnds,0.3_r8,'canopy water counted as landscape loss')
  call near(QCanopyWatLoss2Dist_col,0.3_r8,'canopy water counted in the timestep disturbance balance')

  ! Storage exactly at the threshold still counts as alive (strict inequality).
  call reset(); SeasonalNonstElms_pft(ielmc,1)=1.e-4_r8*RootElms_pft(ielmc,1); call dead_plant()
  call check(.not.doReSeed_pft(1),'storage at the 1e-4 threshold keeps the roots alive')

  ! Root death paths: each one reseeds and zeroes the hypocotyl.
  call reset(); SeasonalNonstElms_pft(ielmc,1)=0.5e-4_r8*RootElms_pft(ielmc,1); call dead_plant()
  call reseeded('perennial with exhausted storage')
  call reset(); iPlantPhenolPattern_pft(1)=iplt_annual; call dead_plant()
  call reseeded('annual')
  call reset(); jHarvstType_pft(1)=jharvtyp_noaction+1; call dead_plant()
  call reseeded('stand-replacing harvest')
  call reset(); PlantPopuLive_pft(1)=0._r8; call dead_plant()
  call reseeded('no live population')
  call reset(); isPlantRootAlive_pft(1)=0; call dead_plant()
  call reseeded('roots already dead')

  ! Initialization flag keeps one branch slot, as before.
  call reset(); doInitPlant_pft(1)=itrue; call dead_plant()
  call check(NumOfBranches_pft(1)==1 .and. .not.doReSeed_pft(1),'initializing plant keeps one branch slot and is not reseeded')

  ! Some branches still alive: nothing changes.
  call reset(); NumDeadBranches=1; call dead_plant()
  call check(.not.doReSeed_pft(1),'partial branch death does not reseed')
  call near(HypocotHeight_pft(1),0.06_r8,'partial branch death keeps the hypocotyl')
  call check(NumOfBranches_pft(1)==2 .and. isPlantShootAlive_pft(1)==itrue,'partial branch death keeps branches and shoot')
  call near(CanopyBiomWater_pft(1),0.3_r8,'partial branch death keeps canopy water')

  print '(a,i0,a)', ' PASS: ',n,' resprout and reseeding checks'
contains
  subroutine reset()
    ! Description:
    ! Established perennial (hypocotyl 6 cm above a 4 cm seed depth) whose two branches have both died.
    NumDeadBranches=2; NumOfBranches_pft=2; BranchNumber_pft=2; doInitPlant_pft=0
    iPlantPhenolPattern_pft=iplt_perennial; jHarvstType_pft=jharvtyp_noaction
    isPlantRootAlive_pft=itrue; isPlantShootAlive_pft=itrue; doReSeed_pft=.false.
    HoursTooLowPsiCan_pft=5._r8; CanopyBiomWater_pft=0.3_r8
    SeasonalNonstElms_pft=0._r8; SeasonalNonstElms_pft(ielmc,1)=10.4_r8
    RootElms_pft=0._r8; RootElms_pft(ielmc,1)=389._r8
    PlantPopuLive_pft=0.4_r8; HypocotHeight_pft=0.06_r8
    QH2OLoss_lnds=0._r8; H2OLoss_CumYr_col=0._r8; QCanopyWatLoss2Dist_col=0._r8
  end subroutine reset
  subroutine reseeded(label)
    ! Description:
    ! Expect the seed path: reseed requested, hypocotyl zeroed, roots and shoot dead.
    character(len=*),intent(in) :: label ! root-death case being checked
    call check(doReSeed_pft(1),label//': reseeded')
    call near(HypocotHeight_pft(1),0._r8,label//': hypocotyl height zeroed')
    call check(isPlantRootAlive_pft(1)/=itrue .and. isPlantShootAlive_pft(1)/=itrue,label//': roots and shoot dead')
  end subroutine reseeded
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
end program resprout_after_shoot_death_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_resprout_') as tmp:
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
