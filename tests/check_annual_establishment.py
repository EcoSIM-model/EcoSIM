"""Compile production annual eligibility, reserve gate, and daily dry-failure controller."""
from pathlib import Path
import argparse
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def procedure(text, name, kind):
    return re.search(r'  '+kind+r' '+name+r'\(.*?  end (?:subroutine|function) '+name, text, re.S).group()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    math = (ROOT/'f90src/Plant_bgc/PlantMathFuncMod.F90').read_text()
    disturb = (ROOT/'f90src/Plant_bgc/PlantDisturbsMod.F90').read_text()
    litter = (ROOT/'f90src/Plant_bgc/LitterFallMod.F90').read_text()
    routing = re.search(r'  IF\(seedfail_check \.AND\. AnnualCohortRecoveryAllowed.*?  ENDIF', litter, re.S).group()
    code = '\n'.join([procedure(math, 'IsNaturalAnnual', 'logical function'),
                      procedure(math, 'AnnualCohortRecoveryAllowed', 'logical function'),
                      procedure(math, 'SeedReserveMobilizationAllowed', 'logical function'),
                      procedure(disturb, 'RemoveDeadAnnual', 'subroutine')])
    fixture = '''module fixture
 implicit none
 integer, parameter :: r8=kind(1.d0),iplt_annual=0,iphenotyp_evgreen=0,ipltcal_InitFloral=2
 integer, parameter :: jharvtyp_noaction=0,jharvtyp_terminate=1,jharvtyp_tmareseed=2,iTrue=1
 real(r8),parameter :: HourReq2InitSStor4LeafOut(0:1)=[68.96_r8,276.9_r8],TC2K=273.15_r8
 real(r8),parameter :: mGravAccelerat=9.81e-6_r8,SeedlingPSIBase=-1.5_r8
 integer,parameter :: Days2CallFalseBreak=10
 type yearIJ_type
  integer :: I=1,J=1
 end type
 type phenology
  integer :: iPlantPhenolPattern_pft(1)=0,iPlantPhenolType_pft(1)=2
  integer :: iPlantStateLive_pft(1)=1
  integer :: SeedlingDryHours_pft(1)=0,Days4FalseBreak_pft(1)=0
  integer :: iPlantCalendar_brch(10,1,1)=0
 end type
 type morphology
  integer :: NGTopRootLayer_pft(1)=1,NumOfBranches_pft(1)=1
  integer :: MainBranchNum_pft(1)=1
  real(r8) :: HypocotHeight_pft(1)=.004_r8,HypocotTBase_pft(1)=0,CanopyHeightLive_pft(1)=0
 end type
 type biomass
  real(r8) :: ZERO4Groth_pft(1)=1.e-12_r8
 end type
 type energy
  real(r8) :: TKS_vr(1)=293.15_r8,ElvAdjstedSoilH2OPSIMPa_vr(1)=-.1_r8
 end type
 type site
  real(r8) :: ALT=0
  real(r8) :: PlantPopuLive_pft(1)=1
 end type
 type disturbance
  integer :: jHarvstType_pft(1)=0
 end type
 type(phenology) :: plt_pheno
 type(morphology) :: plt_morph
 type(biomass) :: plt_biom
 type(energy) :: plt_ew
 type(site) :: plt_site
 type(disturbance) :: plt_distb
 integer :: resets=0,kills=0
 contains
 subroutine PrintInfo(msg)
 character(len=*),intent(in) :: msg
 end subroutine
 logical function isclose(a,b)
 real(r8),intent(in) :: a,b
 isclose=abs(a-b)<1.e-12_r8
 end function
 subroutine ResetFailedNaturalAnnual(clock,nz,reason)
 type(yearIJ_type),intent(in) :: clock
 integer,intent(in) :: nz
 character(len=*),intent(in) :: reason
 resets=resets+1
 plt_pheno%Days4FalseBreak_pft=0
 plt_pheno%SeedlingDryHours_pft=0
 plt_morph%HypocotHeight_pft=0
 end subroutine
''' + code + '''
 subroutine KillFailedSeedling(clock,nz)
 type(yearIJ_type),intent(in) :: clock
 integer,intent(in) :: nz
 kills=kills+1
 end subroutine
 subroutine route_failure(seedfail_check,harvst_check)
 logical,intent(inout) :: seedfail_check
 logical,intent(in) :: harvst_check
 type(yearIJ_type) :: yearIJ
 integer,parameter :: NZ=1
 associate(iPlantPhenolPattern_pft=>plt_pheno%iPlantPhenolPattern_pft, &
           iPlantPhenolType_pft=>plt_pheno%iPlantPhenolType_pft, &
           jHarvstType_pft=>plt_distb%jHarvstType_pft, &
           iPlantStateLive_pft=>plt_pheno%iPlantStateLive_pft, &
           PlantPopuLive_pft=>plt_site%PlantPopuLive_pft)
''' + routing + '''
 end associate
 end subroutine
end module
program test
 use fixture
 implicit none
 type(yearIJ_type) :: clock
 integer :: day,hour,phen
 logical :: failed
 ! The same late clock is permitted for all annuals; perennials keep their window.
 do phen=0,3
  if(.not.SeedReserveMobilizationAllowed(0,phen,1.e5_r8))stop 1
  if(.not.SeedReserveMobilizationAllowed(1,phen,276.9_r8))stop 2
  if(SeedReserveMobilizationAllowed(1,phen,277._r8))stop 3
  if(IsNaturalAnnual(1,phen))stop 4
 enddo
 if(IsNaturalAnnual(0,0))stop 5
 ! A stationary seed reserve or expired clock is irrelevant in a wet seed zone.
 do day=1,12
  call run_day(.false.)
 enddo
 if(resets/=0.or.any(plt_pheno%Days4FalseBreak_pft/=0))stop 6
 plt_ew%ElvAdjstedSoilH2OPSIMPa_vr=-2._r8
 do day=1,9
  call run_day(.false.)
 enddo
 if(resets/=0.or.any(plt_pheno%Days4FalseBreak_pft/=9))stop 7
 call run_day(.false.)
 if(resets/=1)stop 8
 ! No growth before germination: a dry dormant seed must not be reset.
 do day=1,12
  call run_day(.false.)
 enddo
 if(resets/=1)stop 9
 plt_morph%HypocotHeight_pft=.004_r8
 ! A wet growth opportunity interrupts the run of complete dry days.
 call run_day(.false.)
 call run_day(.true.)
 if(any(plt_pheno%Days4FalseBreak_pft/=0))stop 10
 ! Cold is not a warm-dry failure day, even for an already germinated seedling.
 plt_ew%TKS_vr=273.15_r8
 do day=1,12
  call run_day(.false.)
 enddo
 if(resets/=1)stop 11
 plt_ew%TKS_vr=293.15_r8
 ! Reproductive plants senesce; a leafless dry adult is not a false break.
 plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=1
 do day=1,12
  call run_day(.false.)
 enddo
 if(resets/=1.or.any(plt_pheno%Days4FalseBreak_pft/=0))stop 23
 plt_pheno%iPlantCalendar_brch=0
 ! Perennial and crop counters are untouched by the new controller.
 plt_pheno%iPlantPhenolPattern_pft=1
 call run_day(.false.)
 if(any(plt_pheno%SeedlingDryHours_pft/=0))stop 12
 plt_pheno%iPlantPhenolPattern_pft=0
 plt_pheno%iPlantPhenolType_pft=0
 call run_day(.false.)
 if(any(plt_pheno%SeedlingDryHours_pft/=0))stop 13
 ! Legacy reserve-clock evidence is discarded for natural annuals only.
 plt_pheno%iPlantPhenolType_pft=2
 plt_pheno%SeedlingDryHours_pft=-1
 plt_pheno%Days4FalseBreak_pft=9
 plt_ew%ElvAdjstedSoilH2OPSIMPa_vr=-.1_r8
 call run_day(.false.)
 if(resets/=1.or.any(plt_pheno%Days4FalseBreak_pft/=0))stop 14
 ! Execute the production dispatch at the starvation-death call site.
 failed=.true.
 call route_failure(failed,.false.)
 if(failed.or.resets/=2.or.kills/=0)stop 15
 plt_pheno%iPlantPhenolPattern_pft=1
 failed=.true.
 call route_failure(failed,.false.)
 if(.not.failed.or.resets/=2.or.kills/=1)stop 16
 plt_pheno%iPlantPhenolPattern_pft=0
 plt_pheno%iPlantPhenolType_pft=0
 failed=.true.
 call route_failure(failed,.false.)
 if(.not.failed.or.resets/=2.or.kills/=2)stop 17
 plt_pheno%iPlantPhenolType_pft=2
 ! A previous natural cohort's harvest date cannot suppress recovery.
 failed=.true.
 call route_failure(failed,.true.)
 if(failed.or.resets/=3.or.kills/=2)stop 18
 ! Today's explicit termination/reseed event still takes precedence.
 plt_distb%jHarvstType_pft=jharvtyp_terminate
 failed=.true.
 call route_failure(failed,.true.)
 if(.not.failed.or.resets/=3.or.kills/=3)stop 19
 plt_distb%jHarvstType_pft=jharvtyp_tmareseed
 failed=.true.
 call route_failure(failed,.true.)
 if(.not.failed.or.resets/=3.or.kills/=4)stop 20
 ! Do not resurrect an already terminated or depopulated species.
 plt_distb%jHarvstType_pft=jharvtyp_noaction
 plt_pheno%iPlantStateLive_pft=0
 failed=.true.
 call route_failure(failed,.false.)
 if(.not.failed.or.resets/=3.or.kills/=5)stop 21
 plt_pheno%iPlantStateLive_pft=1
 plt_site%PlantPopuLive_pft=0
 failed=.true.
 call route_failure(failed,.false.)
 if(.not.failed.or.resets/=3.or.kills/=6)stop 22
 print *, 'PASS annual recovery despite stale dates; current disturbance/dead species exclusions; reserve/dry-day controls'
contains
 subroutine run_day(wet_hour)
 logical,intent(in) :: wet_hour
 real(r8) :: saved
 saved=plt_ew%ElvAdjstedSoilH2OPSIMPa_vr(1)
 do hour=1,24
  clock%J=hour
  if(wet_hour.and.hour==12)plt_ew%ElvAdjstedSoilH2OPSIMPa_vr=-.1_r8
  call RemoveDeadAnnual(clock,1)
  plt_ew%ElvAdjstedSoilH2OPSIMPa_vr=saved
 enddo
 end subroutine
end program
'''
    with tempfile.TemporaryDirectory(prefix='annual-establishment-') as tmp:
        work = Path(tmp)
        (work/'test.F90').write_text(fixture)
        subprocess.run([args.fc, '-ffree-line-length-none', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                        'test.F90', '-o', 'test.x'], cwd=work, check=True)
        subprocess.run([str(work/'test.x')], cwd=work, check=True)


if __name__ == '__main__':
    main()
