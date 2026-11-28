"""Exercise the pre-emergence leaf area limit in GrowLeavesOnBranch.

With explicit hypocotyl elongation (HYP_RATE > 0) and the plant not yet emerged,
leaf area may grow only up to the seed (cotyledon) surface area per plant; leaf
carbon is unaffected. After emergence, or with the HYPA allometry, leaf area growth
is unlimited. The production statements that set and apply the limit are compiled
unchanged.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def block(text, start_marker, end_marker):
    """Return production text from start_marker through the first end_marker after it."""
    start = text.index(start_marker)
    stop = text.index(end_marker, start) + len(end_marker)
    return text[start:stop]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    setup = block(text, '    IF(HypocotElongRate_pft(NZ).GT.0.0_r8 .AND. iPlantCalendar_brch(ipltcal_Emerge', '    ENDIF\n')
    apply = block(text, '      IF(PreEmergAreaLeft.GE.0.0_r8)THEN', '      ENDIF\n')
    fixture = r'''
program preemergence_leaf_area_test
  ! Description:
  ! Check the cotyledon-area limit on leaf area before emergence.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: ipltcal_Emerge=1
  integer :: NB=1,NZ=1,MainBranchNum_pft(1)=1,iPlantCalendar_brch(10,1,1),k
  real(r8) :: HypocotElongRate_pft(1),SeedAreaMean_pft(1),PlantPopuLive_pft(1),LeafAreaLive_brch(1,1)
  real(r8) :: PreEmergAreaLeft,LeafAreaGrowth,total

  call reset()
  total=grow(3,2.e-3_r8)
  call near(total,20._r8*2.6e-4_r8,'growth before emergence stops at seed area times population')

  call reset(); LeafAreaLive_brch=20._r8*2.e-4_r8
  total=grow(2,1.e-3_r8)
  call near(total,20._r8*.6e-4_r8,'only the remaining cotyledon area can be added')

  call reset(); LeafAreaLive_brch=1._r8
  total=grow(2,1.e-3_r8)
  call near(total,0._r8,'no growth once leaf area already exceeds the limit')

  call reset(); total=grow(3,1.e-4_r8)
  call near(total,3.e-4_r8,'growth below the limit is unchanged')

  call reset(); iPlantCalendar_brch(ipltcal_Emerge,1,1)=140
  total=grow(3,2.e-3_r8)
  call near(total,6.e-3_r8,'no limit after emergence')

  call reset(); HypocotElongRate_pft=-1._r8
  total=grow(3,2.e-3_r8)
  call near(total,6.e-3_r8,'no limit with the HYPA allometry')
  print *, 'PASS: 6 pre-emergence leaf area scenarios'
contains
  subroutine reset()
    ! Description:
    ! Unemerged soybean-like seedling: seed area 2.6 cm2, 20 plants, explicit elongation on.
    iPlantCalendar_brch=0; HypocotElongRate_pft=3.e-4_r8; SeedAreaMean_pft=2.6e-4_r8
    PlantPopuLive_pft=20._r8; LeafAreaLive_brch=0._r8
  end subroutine reset
  real(r8) function grow(nnodes,increment)
    ! Description:
    ! Apply the production limit to equal leaf area increments on nnodes growing nodes.
    integer,intent(in) :: nnodes      ! number of growing nodes, [-]
    real(r8),intent(in) :: increment  ! unlimited leaf area increment per node, [m2 d-2]
''' + setup + r'''
    grow=0._r8
    do k=1,nnodes
      LeafAreaGrowth=increment
''' + apply + r'''
      grow=grow+LeafAreaGrowth
    enddo
  end function grow
  subroutine near(actual,expected,label)
    ! Description:
    ! Compare a production result against an independently specified expectation.
    real(r8),intent(in) :: actual,expected ! leaf area, [m2 d-2]
    character(len=*),intent(in) :: label   ! behavior being checked
    if(abs(actual-expected)>1.e-12_r8)then
      print *, 'FAIL: ',label,actual,expected
      error stop 1
    endif
  end subroutine near
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! scalar to bound below by zero
    AZMAX1=max(0._r8,value)
  end function AZMAX1
end program preemergence_leaf_area_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_preemerg_') as tmp:
        path = Path(tmp)
        source = path / 'test.F90'
        source.write_text(fixture)
        exe = path / 'test.x'
        subprocess.run([args.fc, '-O0', '-g', '-fdefault-real-8', '-fdefault-double-8',
                        '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                        '-ffree-line-length-none', str(source), '-o', str(exe)], check=True, cwd=path)
        subprocess.run([str(exe)], check=True, cwd=path)


if __name__ == '__main__':
    main()
