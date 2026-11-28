"""Exercise explicit hypocotyl elongation and the emergence test.

Compile the production TestPlantEmergence statements (pre-emergence branch) with
isolated state. With HYP_RATE > 0 the hypocotyl grows each hour by HYP_RATE times
the seed-layer growth temperature function (computed from the seed-layer soil
temperature), capped at HYP_MAX, and emergence needs
height above the seed depth (needed to place leaves in the canopy) plus shoot area and a root below the seed; the
time to emergence therefore scales with seeding depth and a seed deeper than
HYP_MAX never emerges. Without HYP_RATE the height is left to the HYPA allometry.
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
    text = (ROOT / 'f90src/Plant_bgc/PlantPhenolMod.F90').read_text()
    start = text.index('  IF(iPlantCalendar_brch(ipltcal_Emerge,MainBranchNum_pft(NZ),NZ).EQ.0)THEN\n    !\n    ! EXPLICIT HYPOCOTYL ELONGATION')
    stop = text.index('  call PrintInfo(\'end \'//subname)', start)
    block = text[start:stop]
    fixture = r'''
program hypocotyl_elongation_test
  ! Description:
  ! Hourly emergence test with explicit hypocotyl elongation.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: ielmc=1,ipltcal_Emerge=1
  real(r8), parameter :: cpw=4.19_r8
  integer :: I,NZ=1,MainBranchNum_pft(1)=1,iPlantCalendar_brch(10,1,1),NGTopRootLayer_pft(1)=2,h
  real(r8) :: CanopyLeafArea_pft(1),CanopyStemSurfArea_pft(1),ShootElms_pft(3,1),HypocotHeight_pft(1)
  real(r8) :: Root1stDepz_raxes(1,1),ZERO4LeafVar_pft(1),WatHeldOnCanopy_pft(1),SeedDepth_pft(1)
  real(r8) :: HypocotElongRate_pft(1),HypocotLenMax_pft(1),VHeatCapCanopy_pft(1)
  real(r8) :: TKS_vr(5),TempOffset_pft(1),RootGrowEnergyLow_pft(1),RootGrowEnergyHigh_pft(1)
  real(r8) :: ShootArea,TKSeed,fTSeed,fT_given
  logical :: CanopyChk,RootChk

  call reset(); HypocotElongRate_pft=-1._r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'without HYP_RATE the height is not advanced here')

  call reset()
  call calculate()
  call near(HypocotHeight_pft(1),1.e-3_r8*.5_r8,'one hour advances HYP_RATE times seed-layer fT')

  call reset(); fT_given=-.3_r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'a negative temperature function does not shorten the hypocotyl')

  call reset(); TKS_vr(2)=-1._r8; TempOffset_pft=0._r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'non-positive seed-layer temperature stops elongation')

  call reset(); h=hours_to_emerge(.04_r8)
  if(h<80 .or. h>81)call fail('4 cm seed at 0.5 mm/h emerges once the hypocotyl clears the depth (80-81 h)')
  call reset(); h=hours_to_emerge(.08_r8)
  if(h<160 .or. h>161)call fail('8 cm seed takes twice as long (160-161 h)')

  call reset(); HypocotLenMax_pft=.06_r8
  if(hours_to_emerge(.08_r8)/=-1)call fail('seed deeper than HYP_MAX never emerges')
  call near(HypocotHeight_pft(1),.06_r8,'height stops at HYP_MAX')

  call reset(); Root1stDepz_raxes=.01_r8
  if(hours_to_emerge(.04_r8)/=-1)call fail('no emergence while the primary root is above the seed')

  call reset(); CanopyLeafArea_pft=0._r8
  if(hours_to_emerge(.04_r8)/=-1)call fail('no emergence without shoot area')

  call reset(); h=hours_to_emerge(.04_r8)
  HypocotHeight_pft=0._r8
  call calculate()
  call near(HypocotHeight_pft(1),0._r8,'an emerged plant no longer elongates the hypocotyl')

  call reset(); h=hours_to_emerge(.04_r8)
  if(.not.(HypocotHeight_pft(1)>SeedDepth_pft(1)))call fail('at emergence the hypocotyl is above the seed depth')
  print *, 'PASS: 11 hypocotyl elongation and emergence scenarios'
contains
  subroutine reset()
    ! Description:
    ! Seedling at 4 cm with roots below the seed, shoot area present, HYP_RATE 1 mm/h, fT 0.5.
    iPlantCalendar_brch=0; I=150
    CanopyLeafArea_pft=1.e-4_r8; CanopyStemSurfArea_pft=0._r8; ShootElms_pft=0._r8; HypocotHeight_pft=0._r8
    Root1stDepz_raxes=.10_r8; ZERO4LeafVar_pft=1.e-8_r8; WatHeldOnCanopy_pft=0._r8; SeedDepth_pft=.04_r8
    HypocotElongRate_pft=1.e-3_r8; HypocotLenMax_pft=-1._r8
    TKS_vr=290._r8; TempOffset_pft=1._r8; RootGrowEnergyLow_pft=1._r8; RootGrowEnergyHigh_pft=1._r8; fT_given=.5_r8
  end subroutine reset
  integer function hours_to_emerge(depth)
    ! Description:
    ! Hours of hourly calls until the emergence date is set, or -1 within 2000 h.
    real(r8),intent(in) :: depth ! seeding depth, [m]
    integer :: k
    SeedDepth_pft=depth; hours_to_emerge=-1
    do k=1,2000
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
    print *, 'FAIL: ',label,h
    error stop 1
  end subroutine fail
  real(r8) function calc_root_grow_tempf(TKSO,EnergyLow,EnergyHigh)
    ! Description:
    ! Stand-in for the production temperature function: returns the prescribed value
    ! and checks that the seed-layer temperature with offset is passed in.
    real(r8),intent(in) :: TKSO,EnergyLow,EnergyHigh ! temperature [K], inactivation energies [J mol-1]
    if(abs(TKSO-291._r8)>1.e-9_r8)then
      print *, 'FAIL: seed-layer temperature plus offset expected, got',TKSO
      error stop 1
    endif
    calc_root_grow_tempf=fT_given
  end function calc_root_grow_tempf
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! scalar to bound below by zero
    AZMAX1=max(0._r8,value)
  end function AZMAX1
  subroutine calculate()
    ! Description:
    ! Run the unmodified pre-emergence statements from production TestPlantEmergence.
''' + block + '''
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
