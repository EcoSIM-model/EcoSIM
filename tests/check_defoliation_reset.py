"""Exercise the defoliation test that restarts a branch's phenology in CutPlant.

A perennial branch is treated as defoliated by a non-grazing disturbance when
its surviving plants keep no more than FracLeafLeft4Defoliated of their
pre-disturbance leaf area. Branch leaf area is per ground area, so plants
removed by thinning (THIN_pft) are discounted: thinning alone, with intact
surviving crowns, must not trigger a reset, while survivors stripped of their
leaves must. Annuals, branches without leaves before the disturbance, and
stands with no survivors are never flagged.

The production defoliation statement and its threshold parameter are compiled
unchanged with isolated state; expectations are specified here.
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
    cut = text[text.index('  subroutine CutPlant('):text.index('  end subroutine CutPlant')]
    threshold = re.search(r'^\s*real\(r8\), parameter :: FracLeafLeft4Defoliated[^\n!]*', cut, re.M)[0]
    start = cut.index('    DefoliatedChk = ')
    lines, rest = [], cut[start:].splitlines()
    for line in rest:
        lines.append(line)
        if not line.rstrip().endswith('&'):
            break
    statement = '\n'.join(lines)
    fixture = r'''
module fixture
  ! Description:
  ! Isolated branch and PFT state for the production defoliation test.
  use iso_fortran_env, only: r8 => real64
  use ElmIDMod
  implicit none
  integer, parameter :: NZ=1, NB=1
''' + threshold + r'''
  integer :: iPlantPhenolPattern_pft(1)
  real(r8) :: LeafAreaB4Cut_brch,PlantPopuLive_pft(1),THIN_pft(1),LeafAreaLive_brch(1,1)
  logical :: DefoliatedChk
contains
  logical function defoliated(habit,before,after,thin,population)
    ! Description:
    ! Evaluate the unmodified production defoliation statement for one branch.
    integer,intent(in) :: habit                 ! annual or perennial, [-]
    real(r8),intent(in) :: before,after         ! branch leaf area before and after the disturbance, [m2 d-2]
    real(r8),intent(in) :: thin,population      ! population fraction removed [-], surviving population [d-2]
    iPlantPhenolPattern_pft=habit; LeafAreaB4Cut_brch=before; LeafAreaLive_brch=after
    THIN_pft=thin; PlantPopuLive_pft=population
''' + statement + r'''
    defoliated=DefoliatedChk
  end function defoliated
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! scalar to bound below by zero
    AZMAX1=max(0._r8,value)
  end function AZMAX1
end module fixture

program defoliation_reset_test
  ! Description:
  ! Check which disturbances flag a branch as defoliated.
  use fixture
  implicit none
  integer :: n=0
  call check(abs(FracLeafLeft4Defoliated-0.05_r8)<1.e-12_r8,'threshold is 5 % of leaf area per surviving plant')
  ! No thinning: crown fire or full canopy harvest.
  call check(defoliated(iplt_perennial,1._r8,0._r8,0._r8,0.4_r8),'leafless perennial branch is defoliated')
  call check(defoliated(iplt_perennial,1._r8,0.05_r8,0._r8,0.4_r8),'5 % left counts as defoliated')
  call check(.not.defoliated(iplt_perennial,1._r8,0.06_r8,0._r8,0.4_r8),'6 % left is not defoliated')
  ! Thinning: removed plants take their leaf area with them.
  call check(.not.defoliated(iplt_perennial,1._r8,0.02_r8,0.98_r8,0.008_r8), &
    '98 % thinning with intact surviving crowns is not defoliation')
  call check(.not.defoliated(iplt_perennial,1._r8,0.5_r8,0.5_r8,0.2_r8),'50 % thinning with intact survivors is not defoliation')
  call check(defoliated(iplt_perennial,1._r8,0.02_r8,0.5_r8,0.2_r8), &
    '50 % thinning with survivors keeping 4 % of their leaf area is defoliation')
  call check(.not.defoliated(iplt_perennial,1._r8,0.03_r8,0.5_r8,0.2_r8), &
    '50 % thinning with survivors keeping 6 % of their leaf area is not defoliation')
  ! Never flagged.
  call check(.not.defoliated(iplt_perennial,1._r8,0._r8,1._r8,0._r8),'stand with no survivors is not reset')
  call check(.not.defoliated(iplt_perennial,1._r8,0._r8,0.3_r8,0._r8),'no live population is not reset')
  call check(.not.defoliated(iplt_annual,1._r8,0._r8,0._r8,200._r8),'stripped annual is not reset')
  call check(.not.defoliated(iplt_perennial,0._r8,0._r8,0._r8,0.4_r8),'branch without leaves before the disturbance is not reset')
  print '(a,i0,a)', ' PASS: ',n,' defoliation reset checks'
contains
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
end program defoliation_reset_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_defoliation_') as tmp:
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
