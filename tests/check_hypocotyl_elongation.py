"""Exercise mass-supported hypocotyl elongation and the emergence test.

Compile the production ElongateHypocotyl statements (PlantBranchMod) and the
TestPlantEmergence statements (PlantPhenolMod) with isolated state. Before
emergence the hypocotyl height is the length supported by the basal-axis C at
node 0, HYP_SLM*C_axis/PP, never decreasing and capped at HYP_MAX. Emergence
needs height above the seed depth (needed to place leaves in the canopy) plus
shoot area and a root below the seed; so emergence follows axis growth and
seeding depth, an unfunded axis never emerges, and a seed deeper than HYP_MAX
or than the axis C can support never emerges.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    sub = text.index('  subroutine ElongateHypocotyl(NZ)')
    start = text.index('  NB=MainBranchNum_pft(NZ)\n', sub)
    stop = text.index('  end associate', start)
    elongate = text[start:stop]
    text = (ROOT / 'f90src/Plant_bgc/PlantPhenolMod.F90').read_text()
    sub = text.index('  subroutine TestPlantEmergence(I,J,NZ)')
    start = text.index('  IF(iPlantCalendar_brch(ipltcal_Emerge,MainBranchNum_pft(NZ),NZ).EQ.0)THEN', sub)
    stop = text.index('  call PrintInfo(\'end \'//subname)', start)
    emerge = text[start:stop]
    fixture = r'''
program hypocotyl_elongation_test
  ! Description:
  ! Hourly emergence test with mass-supported hypocotyl elongation.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: ielmc=1,ipltcal_Emerge=1
  real(r8), parameter :: cpw=4.19_r8
  integer :: I,NZ=1,NB,MainBranchNum_pft(1)=1,iPlantCalendar_brch(10,1,1),h,h2
  real(r8) :: CanopyLeafArea_pft(1),CanopyStemSurfArea_pft(1),ShootElms_pft(3,1),HypocotHeight_pft(1)
  real(r8) :: Root1stDepz_raxes(1,1),ZERO4LeafVar_pft(1),WatHeldOnCanopy_pft(1),SeedDepth_pft(1)
  real(r8) :: HypocotLenMax_pft(1),VHeatCapCanopy_pft(1),HypocotLen2Mass_pft(1)
  real(r8) :: PetolShethElmntNode_brch(3,0:4,1,1),PlantPopuLive_pft(1),AxisGrowth
  real(r8) :: ShootArea,HeightSupported
  logical :: CanopyChk,RootChk

  call reset(); PetolShethElmntNode_brch(1,0,1,1)=2.e-3_r8*PlantPopuLive_pft(1)
  call calculate()
  call near(HypocotHeight_pft(1),.016_r8,'height is HYP_SLM times axis C per plant')
  call calculate()
  call near(HypocotHeight_pft(1),.016_r8,'no further elongation without new axis C')
  PetolShethElmntNode_brch(1,0,1,1)=1.e-3_r8*PlantPopuLive_pft(1)
  call calculate()
  call near(HypocotHeight_pft(1),.016_r8,'height never decreases when axis C is withdrawn')

  call reset(); PlantPopuLive_pft=0._r8; PetolShethElmntNode_brch(1,0,1,1)=1._r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'no population gives no supported length')

  call reset(); AxisGrowth=0._r8
  if(hours_to_emerge(.04_r8)/=-1)call fail('an unfunded axis never emerges')
  call near(HypocotHeight_pft(1),0._r8,'an unfunded axis does not elongate')

  call reset(); h=hours_to_emerge(.02_r8)
  call reset(); h2=hours_to_emerge(.04_r8)
  if(h<50 .or. h>51 .or. h2<100 .or. h2>101)call fail('with steady axis growth time to emergence scales with depth (50, 100 h)')
  if(.not.(HypocotHeight_pft(1)>SeedDepth_pft(1)))call fail('at emergence the hypocotyl is above the seed depth')

  call reset(); HypocotLen2Mass_pft=4._r8
  h=hours_to_emerge(.04_r8)
  if(h<200 .or. h>201)call fail('half the length per axis C doubles the time to emergence (200 h)')

  call reset(); HypocotLenMax_pft=.06_r8
  if(hours_to_emerge(.08_r8)/=-1)call fail('seed deeper than HYP_MAX never emerges')
  call near(HypocotHeight_pft(1),.06_r8,'height stops at HYP_MAX')

  call reset(); Root1stDepz_raxes=.01_r8
  if(hours_to_emerge(.04_r8)/=-1)call fail('no emergence while the primary root is above the seed')

  call reset(); CanopyLeafArea_pft=0._r8
  if(hours_to_emerge(.04_r8)/=-1)call fail('no emergence without shoot area')

  call reset(); h=hours_to_emerge(.04_r8)
  HypocotHeight_pft=0._r8; PetolShethElmntNode_brch(1,0,1,1)=1._r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'an emerged plant no longer elongates the hypocotyl')

  call reset(); HypocotHeight_pft=.05_r8
  call calculate()
  call near(HypocotHeight_pft(1),.05_r8,'an established (resprouting) hypocotyl above the seed is kept')
  if(iPlantCalendar_brch(ipltcal_Emerge,1,1)/=I)call fail('a resprout with leaf area and roots emerges at once')
  print *, 'PASS: 15 hypocotyl elongation and emergence scenarios'
contains
  subroutine reset()
    ! Description:
    ! Seedling at 4 cm with roots below the seed and shoot area; HYP_SLM 8 m/gC,
    ! 5 plants, axis growth 0.05 mgC per plant per hour (0.4 mm/h).
    iPlantCalendar_brch=0; I=150
    CanopyLeafArea_pft=1.e-4_r8; CanopyStemSurfArea_pft=0._r8; ShootElms_pft=0._r8; HypocotHeight_pft=0._r8
    Root1stDepz_raxes=.10_r8; ZERO4LeafVar_pft=1.e-8_r8; WatHeldOnCanopy_pft=0._r8; SeedDepth_pft=.04_r8
    HypocotLenMax_pft=-1._r8; HypocotLen2Mass_pft=8._r8; PetolShethElmntNode_brch=0._r8; PlantPopuLive_pft=5._r8
    AxisGrowth=5.e-5_r8*PlantPopuLive_pft(1)
  end subroutine reset
  integer function hours_to_emerge(depth)
    ! Description:
    ! Hours of hourly axis growth plus calls until the emergence date is set, or -1 within 2000 h.
    real(r8),intent(in) :: depth ! seeding depth, [m]
    integer :: k
    SeedDepth_pft=depth; hours_to_emerge=-1
    do k=1,2000
      PetolShethElmntNode_brch(1,0,1,1)=PetolShethElmntNode_brch(1,0,1,1)+AxisGrowth
      call calculate()
      if(iPlantCalendar_brch(ipltcal_Emerge,1,1)/=0)then
        hours_to_emerge=k; return
      endif
    enddo
  end function hours_to_emerge
  subroutine near(actual,expected,label)
    ! Description:
    ! Compare a production result against an independently specified expectation.
    real(r8),intent(in) :: actual,expected ! lengths, [m]
    character(len=*),intent(in) :: label   ! behavior being checked
    if(abs(actual-expected)>1.e-12_r8)then
      print *, 'FAIL: ',label,actual,expected
      error stop 1
    endif
  end subroutine near
  subroutine fail(label)
    ! Description:
    ! Stop with a failure message.
    character(len=*),intent(in) :: label ! behavior being checked
    print *, 'FAIL: ',label,h,h2
    error stop 1
  end subroutine fail
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! scalar to bound below by zero
    AZMAX1=max(0._r8,value)
  end function AZMAX1
  subroutine calculate()
    ! Description:
    ! Run the unmodified production ElongateHypocotyl, then TestPlantEmergence, statements.
''' + elongate + emerge + '''
  end subroutine calculate
end program hypocotyl_elongation_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_hypocotyl_') as tmp:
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
