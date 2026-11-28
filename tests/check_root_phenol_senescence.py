"""Exercise phenologically driven secondary-root senescence in annual crops.

Compile the production DiagSenes2ndRootAxes statements that set the O2-limited
maintenance deficit, including the ecosys grosub.f SNCZ term restored for annual
crops: it starts when final seed number is set on the main branch, ramps up with
hours of remobilization, adds to any carbon-driven deficit and is capped by the
remobilizable structural C. Rate constants are read from PlantBGCPars.F90.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def parameter(text, name):
    """Return the right-hand side of a production parameter assignment."""
    match = re.search(r'^\s*' + name + r'\s*=\s*(.+)$', text, re.M)
    if match is None:
        raise ValueError(name)
    return match[1].strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/RootMod.F90').read_text()
    start = text.index('  remobilC=AZMAX1(RootMyco2ndStrutElms_rpvr(ielmc,N,L,NR,NZ)*RCCC)')
    stop = text.index('  !Maintenance deficit leads to remobilization/degradation', start)
    block = text[start:stop]
    pars = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    rate = parameter(pars, 'RateK4RootPhenolSenes')
    hours = parameter(pars, 'Hours4FullRootSenes')
    fixture = r'''
program root_phenol_senescence_test
  ! Description:
  ! Check the O2-limited secondary-root maintenance deficit with the annual-crop
  ! phenological senescence term, using the unmodified production statements.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: ielmc=1,iplt_annual=0,iplt_perennial=1,ipltcal_SetSeedNumber=8
  integer :: N=1,L=1,NR=1,NZ=1
  integer :: MainBranchNum_pft(1)=1,iPlantPhenolPattern_pft(1),iPlantTurnoverPattern_pft(1)
  integer :: iPlantCalendar_brch(10,1,1)
  real(r8) :: RootMyco2ndStrutElms_rpvr(3,2,1,1,1),RAutoRootO2Limter_rpvr(2,1,1)
  real(r8) :: HoursDoingRemob_brch(1,1),RateK4RootPhenolSenes(0:5),Hours4FullRootSenes
  real(r8) :: RCCC,remobilC,RespPhenolSenes2nd
  real(r8) :: RPotCO2Groth2nd_OUltd,RPotCO2Groth2nd_Oltd
  real(r8) :: RCO2MaintDef2ndStruct_OUltd,RCO2MaintDef2ndStruct_Oltd
  RateK4RootPhenolSenes=''' + rate + r'''
  Hours4FullRootSenes=''' + hours + r'''

  call reset()
  iPlantCalendar_brch(ipltcal_SetSeedNumber,1,1)=0
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,0._r8,'no senescence before final seed number is set')

  call reset()
  HoursDoingRemob_brch=0._r8
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,0._r8,'senescence starts at zero rate')

  call reset()
  HoursDoingRemob_brch=.5_r8*Hours4FullRootSenes
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,.5_r8*RateK4RootPhenolSenes(0)*100._r8,'senescence ramps up with remobilization hours')

  call reset()
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,RateK4RootPhenolSenes(0)*100._r8,'full rate after the ramp, scaled by structural root C')

  call reset()
  RPotCO2Groth2nd_Oltd=-.005_r8;RPotCO2Groth2nd_OUltd=-.005_r8
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,.005_r8+RateK4RootPhenolSenes(0)*100._r8,'adds to the carbon-driven deficit')
  call near(RCO2MaintDef2ndStruct_OUltd,.005_r8,'O2-unlimited diagnostic deficit is unchanged')

  call reset()
  RCCC=1.e-4_r8
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,100._r8*1.e-4_r8,'total deficit is capped by remobilizable root C')

  call reset()
  iPlantTurnoverPattern_pft=2
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,RateK4RootPhenolSenes(2)*100._r8,'rate follows the turnover class')

  call reset()
  iPlantPhenolPattern_pft=iplt_perennial
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,0._r8,'perennials are not affected')

  call reset()
  N=2
  call calculate()
  call near(RCO2MaintDef2ndStruct_Oltd,RateK4RootPhenolSenes(0)*50._r8,'mycorrhizal axes use their own structural C')
  print *, 'PASS: 9 annual-crop phenological root senescence scenarios (10 checks)'
contains
  subroutine reset()
    ! Description:
    ! Annual crop after final seed number, fully ramped, without a carbon deficit.
    N=1;iPlantPhenolPattern_pft=iplt_annual;iPlantTurnoverPattern_pft=0
    iPlantCalendar_brch=0;iPlantCalendar_brch(ipltcal_SetSeedNumber,1,1)=200
    HoursDoingRemob_brch=2._r8*Hours4FullRootSenes
    RootMyco2ndStrutElms_rpvr=0._r8
    RootMyco2ndStrutElms_rpvr(ielmc,1,1,1,1)=100._r8;RootMyco2ndStrutElms_rpvr(ielmc,2,1,1,1)=50._r8
    RAutoRootO2Limter_rpvr=1._r8;RCCC=.5_r8
    RPotCO2Groth2nd_OUltd=.01_r8;RPotCO2Groth2nd_Oltd=.01_r8
  end subroutine reset
  subroutine near(actual,expected,label)
    ! Description:
    ! Compare a production result against an independently specified expectation.
    real(r8),intent(in) :: actual,expected ! Carbon amounts for the one-hour step, g C.
    character(len=*),intent(in) :: label   ! Scientific behavior being checked.
    if(abs(actual-expected)>1.e-12_r8)then
      print *, 'FAIL: ',label,actual,expected
      error stop 1
    endif
  end subroutine near
  real(r8) function AZMAX1(value)
    ! Description:
    ! Supply the production nonnegative scalar operation for the isolated fixture.
    real(r8),intent(in) :: value ! Scalar to bound below by zero.
    AZMAX1=max(0._r8,value)
  end function AZMAX1
  subroutine calculate()
    ! Description:
    ! Run the unmodified statements extracted from production DiagSenes2ndRootAxes.
''' + block + '''
  end subroutine calculate
end program root_phenol_senescence_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_root_senes_') as tmp:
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
