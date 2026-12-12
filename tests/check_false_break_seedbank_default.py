"""Compile the production reserve-replenishment routine and check eligibility/budgets."""
from pathlib import Path
import argparse
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantDisturbsMod.F90').read_text()
    routine = re.search(r'  subroutine ReplenishFalseBreakSeedReserve\(.*?  end subroutine ReplenishFalseBreakSeedReserve', text, re.S).group()
    assert 'FalseBreakSeedReserveFrac' not in (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    harness = '''module test_context
 implicit none
 integer,parameter :: r8=kind(1.d0),NumPlantChemElms=3,ielmc=1,ielmn=2,ielmp=3,iplt_annual=0,iphenotyp_evgreen=0,iulog=6
 type yearIJ_type
  integer :: I=1,J=24
 end type
 type biomass
  real(r8) :: SeasonalNonstElms_pft(3,1),SeedPlantedElm_pft(3,1)
 end type
 type morphology
  real(r8) :: SeedCMass_pft(1)
 end type
 type site
  real(r8) :: PlantPopuLive_pft(1)
  integer :: iYearCurrent=1965
 end type
 type phenology
  integer :: iPlantPhenolPattern_pft(1),iPlantPhenolType_pft(1)
 end type
 type allometry
  real(r8) :: rNCGrain_pft(1),rPCGrain_pft(1)
 end type
 type rates
  real(r8) :: Eco_NBP_CumYr_col
 end type
 type(biomass) :: plt_biom
 type(morphology) :: plt_morph
 type(site) :: plt_site
 type(phenology) :: plt_pheno
 type(allometry) :: plt_allom
 type(rates) :: plt_bgcr
 contains
 subroutine PrintInfo(message)
  character(len=*),intent(in) :: message
 end subroutine
'''+routine+'''
end module
program test
 use test_context
 implicit none
 type(yearIJ_type) :: clock
 plt_morph%SeedCMass_pft=.002_r8
 plt_site%PlantPopuLive_pft=250._r8
 plt_pheno%iPlantPhenolPattern_pft=iplt_annual
 plt_pheno%iPlantPhenolType_pft=2
 plt_allom%rNCGrain_pft=.06_r8
 plt_allom%rPCGrain_pft=.006_r8
 plt_biom%SeedPlantedElm_pft=.1_r8
 plt_bgcr%Eco_NBP_CumYr_col=12._r8
 ! The default feature does nothing at exactly half the initial allocation.
 plt_biom%SeasonalNonstElms_pft(:,1)=[.25_r8,.04_r8,.0001_r8]
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(plt_biom%SeasonalNonstElms_pft(1,1)/=.25_r8)stop 1
 ! Below half: full C, sufficient P, retained excess N, additive C/N/P flux.
 plt_biom%SeasonalNonstElms_pft(1,1)=.249_r8
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(maxval(abs(plt_biom%SeasonalNonstElms_pft(:,1)-[.5_r8,.04_r8,.003_r8]))>1.e-12_r8)stop 2
 if(maxval(abs(plt_biom%SeedPlantedElm_pft(:,1)-[.351_r8,.1_r8,.1029_r8]))>1.e-12_r8)stop 3
 if(abs(plt_bgcr%Eco_NBP_CumYr_col-12.251_r8)>1.e-12_r8)stop 4
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(abs(plt_bgcr%Eco_NBP_CumYr_col-12.251_r8)>1.e-12_r8)stop 5
 ! Model crop convention: annual evergreen, even with a very small reserve.
 plt_biom%SeasonalNonstElms_pft(1,1)=.01_r8
 plt_pheno%iPlantPhenolType_pft=iphenotyp_evgreen
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(plt_biom%SeasonalNonstElms_pft(1,1)/=.01_r8)stop 6
 ! Deciduous perennials are also excluded.
 plt_pheno%iPlantPhenolPattern_pft=1
 plt_pheno%iPlantPhenolType_pft=2
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(plt_biom%SeasonalNonstElms_pft(1,1)/=.01_r8)stop 7
 ! Zero population cannot generate seed material.
 plt_pheno%iPlantPhenolPattern_pft=iplt_annual
 plt_site%PlantPopuLive_pft=0._r8
 call ReplenishFalseBreakSeedReserve(clock,1)
 if(plt_biom%SeasonalNonstElms_pft(1,1)/=.01_r8)stop 8
 print *, 'PASS: default non-crop annual refill; exact threshold; C/N/P and NBP accounting; crop/perennial/zero-population exclusions'
end program
'''
    with tempfile.TemporaryDirectory(prefix='ecosim-seedbank-default-') as directory:
        work = Path(directory)
        (work / 'test.F90').write_text(harness)
        subprocess.run([args.fc, '-ffree-line-length-none', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                        'test.F90', '-o', 'test.x'], cwd=work, check=True)
        subprocess.run([str(work / 'test.x')], cwd=work, check=True)

if __name__ == '__main__':
    main()
