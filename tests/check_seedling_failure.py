"""Exercise the failed-emergence test of a buried seedling.

Compile the production UpdateSeedlingStarvation (PlantBranchMod) and
SeedlingEmergenceFailed (LitterFallMod) with isolated state.
UpdateSeedlingStarvation counts consecutive hours in which the seed zone allows
axis elongation but realized growth is below SeedlingStarveFrac of the demand.
A supplied demand hour resets the count, and an hour without demand leaves it
unchanged. SeedlingEmergenceFailed kills a started, still-buried seedling at
HoursSeedlingStarve2Die starved hours, or when its main branch has already died.
It never kills a plant that has not germinated, a dormant seed awaiting
re-initialization, an emerged plant, or a resprout keeping its established
height.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def extract(text, begin, end):
    """Return the procedure source from its header line through its end statement."""
    start = text.index(begin)
    stop = text.index(end, start)
    return text[start:stop] + end + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    branch = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    litter = (ROOT / 'f90src/Plant_bgc/LitterFallMod.F90').read_text()
    counter = extract(branch, '  subroutine UpdateSeedlingStarvation(', '  end subroutine UpdateSeedlingStarvation')
    failed = extract(litter, '  logical function SeedlingEmergenceFailed(', '  end function SeedlingEmergenceFailed')
    pars = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    consts = [l for l in pars.splitlines() if 'SeedlingStarveFrac =' in l or 'HoursSeedlingStarve2Die =' in l]
    assert len(consts) == 2, consts
    fixture = r'''
module failure_fixture
  ! Description:
  ! Constants and helpers needed by the extracted production procedures.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: iTrue=1, iFalse=0   !Fortran names are case-insensitive: these also serve itrue, ifalse
CONSTS
contains
  subroutine PrintInfo(msg)
  ! Description:
  ! Stand-in for the model logger.
  character(len=*), intent(in) :: msg
  end subroutine PrintInfo
COUNTER
FAILED
end module failure_fixture

program seedling_failure_test
  ! Description:
  ! Starvation counter boundaries and the failed-emergence decision.
  use failure_fixture
  implicit none
  real(r8), parameter :: Dm=1.e-3_r8, SD=0.04_r8, Hb=0.01_r8
  real(r8) :: h
  integer :: n

  h=5._r8
  call UpdateSeedlingStarvation(Dm,(SeedlingStarveFrac-1.e-6_r8)*Dm,h)
  call near(h,6._r8,'growth just below the starvation fraction counts')
  call UpdateSeedlingStarvation(Dm,SeedlingStarveFrac*Dm,h)
  call near(h,0._r8,'growth at the starvation fraction resets')
  h=5._r8
  call UpdateSeedlingStarvation(0._r8,0._r8,h)
  call near(h,5._r8,'an hour without demand neither counts nor resets')
  call UpdateSeedlingStarvation(Dm,Dm,h)
  call near(h,0._r8,'a fully supplied hour resets')
  h=0._r8
  do n=1,nint(HoursSeedlingStarve2Die)
    call UpdateSeedlingStarvation(Dm,0._r8,h)
    if(mod(n,7)==0)call UpdateSeedlingStarvation(0._r8,0._r8,h)
  enddo
  call near(h,HoursSeedlingStarve2Die,'starved hours accumulate across cold hours')

  call check(.not.SeedlingEmergenceFailed(0,iTrue,1,ifalse,Hb,SD,HoursSeedlingStarve2Die-1._r8), &
    'alive one hour before the starvation limit')
  call check(SeedlingEmergenceFailed(0,iTrue,1,ifalse,Hb,SD,HoursSeedlingStarve2Die), &
    'dies at the starvation limit')
  call check(SeedlingEmergenceFailed(0,iFalse,1,ifalse,Hb,SD,0._r8), &
    'dies when the buried main branch is already dead')
  call check(.not.SeedlingEmergenceFailed(0,iFalse,0,ifalse,0._r8,SD,0._r8), &
    'not before germination (no branch yet)')
  call check(.not.SeedlingEmergenceFailed(0,iFalse,1,itrue,0._r8,SD,0._r8), &
    'not for a dormant seed awaiting re-initialization')
  call check(.not.SeedlingEmergenceFailed(130,iTrue,1,ifalse,Hb,SD,2._r8*HoursSeedlingStarve2Die), &
    'not after emergence')
  call check(.not.SeedlingEmergenceFailed(0,iFalse,1,ifalse,0.05_r8,SD,2._r8*HoursSeedlingStarve2Die), &
    'not for a resprout keeping its established height')
  print '(a)','PASS seedling failure'
contains
  subroutine near(a,b,msg)
  ! Description:
  ! Fail unless a and b agree to 1e-12.
  real(r8), intent(in) :: a,b
  character(len=*), intent(in) :: msg
  if(abs(a-b)>1.e-12_r8*max(1._r8,abs(a),abs(b)))then
    print *, 'FAIL ', msg, a, b; error stop 1
  endif
  print '(a)', 'ok  '//msg
  end subroutine near
  subroutine check(ok,msg)
  ! Description:
  ! Fail unless ok.
  logical, intent(in) :: ok
  character(len=*), intent(in) :: msg
  if(.not.ok)then
    print *, 'FAIL ', msg; error stop 1
  endif
  print '(a)', 'ok  '//msg
  end subroutine check
end program seedling_failure_test
'''
    fixture = fixture.replace('CONSTS', '\n'.join(consts)).replace('COUNTER', counter).replace('FAILED', failed)
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / 'failure_test.F90'
        src.write_text(fixture)
        exe = Path(tmp) / 'failure_test'
        subprocess.run([args.fc, '-ffree-line-length-none', '-o', str(exe), str(src)], check=True, cwd=tmp)
        subprocess.run([str(exe)], check=True, cwd=tmp)


if __name__ == '__main__':
    main()
