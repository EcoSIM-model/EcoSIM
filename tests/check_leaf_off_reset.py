"""Check seasonal leaf-off timing, single resets and bounded litterfall.

Compile the complete production clock and reset procedures against isolated API
state. Exercise phenology types 0--5, two turnover classes, C/N/P transfers,
threshold completion, a new spring/autumn cycle and the cold short-day rearm.
For combined phenology, check winter cold suppression, pre-floral drought,
growing-phase/armed/window gates and cold/drought threshold boundaries.
Check that wet hours preserve accumulated drought stress in annual grass and clover.
No site run or restart file is used.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def procedure(text, name):
    """Extract a complete production subroutine for the isolated fixture."""
    match = re.search(r'^  subroutine ' + name +
                      r'\(.*?^  end subroutine ' + name + r'\b[^\n]*',
                      text, re.M | re.S | re.I)
    if match is None:
        raise ValueError('Production procedure not found: ' + name)
    return match.group()


def api_fields(source):
    """Build isolated API declarations using production field types and ranks.

    Small fixture bounds cover node zero, three elements and one active branch.
    Special bounds also cover calendar stages and litter/harvest group enums.
    This copies state schemas, not the clock or turnover calculations.
    """
    modules = {
        'plt_site': 'PlantSiteAPIData',
        'plt_morph': 'PlantMorphologyAPIData',
        'plt_pheno': 'PlantPhenologyAPIData',
        'plt_biom': 'PlantBiomassAPIData',
        'plt_bgcr': 'PlantBGCRatesAPIData',
        'plt_allom': 'PlantAllometryAPIData',
        'plt_soilchem': 'PlantSoilChemistryAPIData',
        'plt_distb': 'PlantDisturbanceAPIData',
        'plt_ew': 'PlantEnergyWaterAPIData',
    }
    special_bounds = {
        'plantelmallocmat4litr': '(0:3,0:6,0:3,0:3)',
        'iplantcalendar_brch': '(0:15,0:3,0:3)',
        'fracbiomharvsted': '(0:3,0:8,0:3)',
    }
    fields = {}
    for obj, module in modules.items():
        text = (ROOT / f'f90src/APIData/{module}.F90').read_text()
        names = set(re.findall(r'\b' + obj + r'%\s*(\w+)', source, re.I))
        if not names:
            continue
        declarations = []
        for name in sorted(names):
            match = re.search(
                r'^\s*(real\s*\(r8\)|integer|logical)[^\n]*?::\s*' +
                name + r'\b(\([^\n]*?\))?', text, re.M | re.I)
            if match is None:
                raise ValueError(f'API field declaration not found: {obj}%{name}')
            datatype = match[1].replace(' ', '')
            rank = match[2].count(':') if match[2] else 0
            bounds = '(' + ','.join(['0:3'] * rank) + ')' if rank else ''
            bounds = special_bounds.get(name.lower(), bounds)
            initial = {'real(r8)': '0._r8', 'logical': '.false.',
                       'integer': '0'}[datatype.lower()]
            declarations.append(f'{datatype} :: {name}{bounds} = {initial}')
        fields[obj] = declarations
    return fields


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    parser.add_argument('--phenology-source', type=Path,
                        default=ROOT / 'f90src/Plant_bgc/PlantPhenolMod.F90',
                        help='Optional older source snapshot for checking regression detection.')
    args = parser.parse_args()
    phenology = args.phenology_source.read_text()
    branches = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    base = '\n'.join(
        [procedure(phenology, name) for name in
         ['DroughtDeciduousPhenology', 'ColdDroughtDeciduPhenology', 'ColdDeciduousBranchPhenology',
          'CropEvergreenPhenology', 'branch_specific_phenology']] +
        [procedure(branches, name) for name in
         ['ResetNonAnnualBranch', 'ResetBranchPhenology']])
    fields = api_fields(base)
    prefix='''module fixture
    ! Description:
    ! Isolated state for complete production phenology and turnover procedures.
    use iso_fortran_env,only:r8=>real64
    use ElmIDMod
    implicit none
    integer,parameter::NumGrowthStages=15,MaxNodesPerBranch1=1,jsken=1
    integer,parameter::HoursReq4LiterfalAftMature=HOURS_VALUE
    real(r8),parameter::RSpecLiterFall=R_SPEC_VALUE,MaxPhotoHour4LeafOutOff=3600._r8
    real(r8),parameter::PSIMin4LeafExpansion=.1_r8,PSIMin4LeafOut(2:4)=[-.5_r8,-1.5_r8,-.5_r8]
    real(r8),parameter::PSIMin4LeafOff(0:4)=[-200._r8,-2._r8,-2._r8,-2._r8,-2._r8]
    integer::reset_calls=0
    type params
    integer::NumGrowthStages=15,icwood=5,ifoliar=1,inonfoliar=2,istalk=3,k_fine_comp=1,k_woody_comp=2
    end type
    type(params)::pltpar
    '''
    for obj, declarations in fields.items():
        prefix += (f'type {obj}_type\n' + '\n'.join(declarations) +
                   f'\nend type\ntype({obj}_type) :: {obj}\n')
    prefix+='''contains
    subroutine PrintInfo(s)
    ! Description:
    ! Suppress model logging in the fixture.
    character(len=*),intent(in)::s
    end subroutine
    subroutine DebugPrint(s,value)
    ! Description:
    ! Suppress optional numeric debug output.
    character(len=*),intent(in)::s
    integer,intent(in),optional::value
    end subroutine
    real(r8) function AZMAX1(x)
    ! Description:
    ! Provide the nonnegative-part helper used by production procedures.
    real(r8),intent(in)::x
    AZMAX1=max(0._r8,x)
    end function
    logical function is_plant_woody_vascular(a,b)
    ! Description:
    ! Select the woody turnover fixture using the model's class convention.
    integer,intent(in)::a,b
    is_plant_woody_vascular=a>1.and.b==1
    end function
    logical function is_drought_deciduos(a)
    ! Description:
    ! Select supported drought/combined seasonal-reset classes.
    integer,intent(in)::a
    is_drought_deciduos=a>iphenotyp_coldecid
    end function
    '''
    suffix = r"""
end module
program leaf_off_reset_test
  ! Description:
  ! Verify seasonal transitions, bounded litterfall and element conservation.
  use fixture
  implicit none
  integer :: typ, woody, h, ne, life, group, checks=0
  real(r8) :: expected, original(3), remaining(3), litter(3), at_deadline(3)

  do typ=0,5
    do woody=0,1
      call reset(typ,woody)
      original=[10._r8,1._r8,.1_r8]
      do h=1,2880
        call branch_specific_phenology(300,12,1,1)
        call ResetBranchPhenology(300,12,1,1)
        if(h==1)then
          call check(reset_calls==1,'leaf-off threshold triggers its first reset')
          call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iTrue,'leaf-off enables spring leaf-out')
          call check(plt_pheno%doPlantLeaveOff_brch(1,1)==iFalse,'completed leaf-off is disarmed')
        endif
        if(h==959)call check(plt_pheno%Prep4Literfall_brch(1,1)==iTrue,'litterfall remains active through hour 959')
        if(h==960)then
          call check(plt_pheno%Prep4Literfall_brch(1,1)==iFalse,'litterfall ends at hour 960')
          at_deadline=plt_biom%HuskStrutElms_brch(1:3,1,1)
        endif
        if(h==961)call near(maxval(abs(plt_biom%HuskStrutElms_brch(1:3,1,1)-at_deadline)), &
          0._r8,'no additional reproductive loss after the deadline')
      enddo
      call check(reset_calls==1,'one leaf-off reset throughout 120 dormant days')
      expected=(1._r8-RSpecLiterFall)**960
      call near(plt_biom%HuskStrutElms_brch(1,1,1),2._r8*expected,'husk retains the finite-duration fraction')
      call near(plt_biom%EarStrutElms_brch(1,1,1),3._r8*expected,'ear retains the finite-duration fraction')
      call near(plt_biom%GrainStrutElms_brch(1,1,1),4._r8*expected,'grain retains the finite-duration fraction')
      if(woody==0)then
        call near(plt_biom%StalkStrutElms_brch(1,1,1),expected,'turnover-class-0 stalk litterfall stops')
      else
        call near(plt_biom%StalkStrutElms_brch(1,1,1),1._r8,'woody class retains its stalk')
      endif
      remaining=plt_biom%StalkStrutElms_brch(1:3,1,1)+plt_biom%HuskStrutElms_brch(1:3,1,1) &
        +plt_biom%EarStrutElms_brch(1:3,1,1)+plt_biom%GrainStrutElms_brch(1:3,1,1)
      do ne=1,3
        litter(ne)=sum(plt_bgcr%LitrfallElms_pvr(ne,:,:,:,1))
        call near(remaining(ne)+litter(ne),original(ne),'tissue plus litter conserves each C/N/P element')
      enddo

      ! A new spring transition must rearm leaf-off for the following season.
      if(typ/=0)then
        plt_site%DayLenthCurrent=14._r8;plt_site%DayLenthPrev=13.99_r8
        plt_ew%PSICanopy_pft=-.1_r8;plt_pheno%TCGroth_pft=15._r8
        plt_pheno%Hours4Leafout_brch(1,1)=239._r8
        call branch_specific_phenology(100,12,1,1)
        call ResetBranchPhenology(100,12,1,1)
        call check(reset_calls==2,'spring completes one new leaf-out reset')
        call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iFalse,'spring enters the growing phase')
        call check(plt_pheno%doPlantLeaveOff_brch(1,1)==iTrue,'spring rearms the next leaf-off')
        call near(plt_pheno%Hours4LeafOff_brch(1,1),0._r8,'spring clears the previous leaf-off clock')
        plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=150
        plt_pheno%Hours4LeafOff_brch(1,1)=479._r8
        plt_site%DayLenthCurrent=10._r8;plt_site%DayLenthPrev=10.01_r8
        plt_pheno%TCGroth_pft=5._r8
        if(typ==2.or.typ==4.or.typ==5)plt_ew%PSICanopy_pft=-3._r8
        call branch_specific_phenology(300,12,1,1)
        call ResetBranchPhenology(300,12,1,1)
        call check(reset_calls==3,'the next autumn can complete leaf-off normally')
      endif
    enddo
  enddo

  ! The type-1 short-day route must not independently rearm dormancy.
  call reset(1,0)
  plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=0
  plt_pheno%EnablePlantLeafOut_brch(1,1)=iTrue
  plt_pheno%doPlantLeaveOff_brch(1,1)=iFalse
  plt_pheno%Hours4LeafOff_brch(1,1)=480._r8
  plt_pheno%Hours4Leafout_brch(1,1)=0._r8
  plt_pheno%Prep4Literfall_brch(1,1)=iTrue
  plt_pheno%Hours4LiterfalAftMature_brch(1,1)=100
  call branch_specific_phenology(300,12,1,1)
  call ResetBranchPhenology(300,12,1,1)
  call check(reset_calls==0,'shortening days below 12 h do not rearm a dormant cold type')
  call check(plt_pheno%Hours4LiterfalAftMature_brch(1,1)==101,'short-day dormancy preserves the litterfall clock')

  ! Wet hours between dry spells leave the leaf-off clock unchanged.
  do group=iembroytyp_Monocots,iembroytyp_Eudicots
    call reset(iphenotyp_drouhtdecidu,0)
    plt_pheno%iPlantPhenolPattern_pft=iplt_annual
    plt_pheno%iEmbryophyteType_pft=group
    plt_pheno%HourReq4LeafOff_brch=220._r8
    plt_pheno%Hours4LeafOff_brch(1,1)=218._r8
    plt_ew%PSICanopy_pft=-2.01_r8
    call branch_specific_phenology(80,12,1,1)
    call near(plt_pheno%Hours4LeafOff_brch(1,1),219._r8,'a dry hour adds to the leaf-off clock')
    plt_ew%PSICanopy_pft=-.1_r8
    do h=13,23
      call branch_specific_phenology(80,h,1,1)
    enddo
    call near(plt_pheno%Hours4LeafOff_brch(1,1),219._r8,'wet hours preserve accumulated drought stress')
    plt_ew%PSICanopy_pft=-2._r8
    call branch_specific_phenology(80,24,1,1)
    call near(plt_pheno%Hours4LeafOff_brch(1,1),219._r8,'no increment exactly at the threshold')
    plt_ew%PSICanopy_pft=-2.01_r8
    call branch_specific_phenology(81,1,1,1)
    call near(plt_pheno%Hours4LeafOff_brch(1,1),220._r8,'drought accumulation resumes after wet hours')
    call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iTrue,'the next dry hour completes leaf-off')
  enddo

  ! Unfinished autumn leaf-off must still finish during lengthening winter days.
  call reset(3,0)
  plt_site%DayLenthCurrent=10.5_r8;plt_site%DayLenthPrev=10.49_r8
  plt_pheno%Hours4Leafout_brch(1,1)=0._r8
  call branch_specific_phenology(25,12,1,1)
  call ResetBranchPhenology(25,12,1,1)
  call check(reset_calls==1,'unfinished type-3 autumn leaf-off completes in winter')
  call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iTrue,'winter completion enables spring normally')

  ! A winter leaf-out must not count cold leaf-off on its completion hour,
  ! even with the previous floral date retained until the perennial reset.
  do woody=0,1
    call reset(3,woody)
    plt_site%DayLenthCurrent=10.5_r8;plt_site%DayLenthPrev=10.49_r8
    plt_pheno%EnablePlantLeafOut_brch(1,1)=iTrue
    plt_pheno%doPlantLeaveOff_brch(1,1)=iFalse
    plt_pheno%Hours4Leafout_brch(1,1)=239._r8
    call branch_specific_phenology(25,12,1,1)
    call near(plt_pheno%Hours4Leafout_brch(1,1),240._r8,'winter warmth completes leaf-out')
    call near(plt_pheno%Hours4LeafOff_brch(1,1),0._r8,'leaf-out completion cannot count cold leaf-off')
    call ResetBranchPhenology(25,12,1,1)
    call check(reset_calls==1,'winter leaf-out resets once')
    call check(plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)==0,'winter leaf-out clears the old floral date')
    do h=1,300
      call branch_specific_phenology(25,12,1,1)
      call ResetBranchPhenology(25,12,1,1)
    enddo
    call near(plt_pheno%Hours4LeafOff_brch(1,1),0._r8,'300 wet cool winter hours do not autumnize the new canopy')
    call check(reset_calls==1,'wet pre-floral winter has no extra seasonal reset')
    call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iFalse,'winter canopy remains in its growing phase')
  enddo

  ! Both annual and perennial type 3 retain the drought response before floral
  ! initiation. A neighboring branch's floral date cannot enable cold counting.
  do life=iplt_annual,iplt_perennial
    call reset(3,0)
    plt_pheno%iPlantPhenolPattern_pft=life
    plt_site%DayLenthCurrent=10.5_r8;plt_site%DayLenthPrev=10.49_r8
    plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=0
    plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,2,1)=150
    plt_pheno%Hours4LeafOff_brch(1,1)=0._r8
    plt_pheno%Hours4LeafOff_brch(2,1)=73._r8
    do h=1,300
      call branch_specific_phenology(25,12,1,1)
    enddo
    call near(plt_pheno%Hours4LeafOff_brch(1,1),0._r8,'pre-floral cold is blocked for either life span')
    call near(plt_pheno%Hours4LeafOff_brch(2,1),73._r8,'the neighboring branch clock is unchanged')
    plt_ew%PSICanopy_pft(1)=-3._r8
    do h=1,300
      call branch_specific_phenology(25,12,1,1)
    enddo
    call near(plt_pheno%Hours4LeafOff_brch(1,1),300._r8,'pre-floral drought still counts beyond half the requirement')
    plt_pheno%Hours4LeafOff_brch(1,1)=479._r8
    call branch_specific_phenology(25,12,1,1)
    call ResetBranchPhenology(25,12,1,1)
    call check(reset_calls==1,'pre-floral drought can complete leaf-off')
    call check(plt_pheno%EnablePlantLeafOut_brch(1,1)==iTrue,'drought completion enables renewal')
    call check(plt_pheno%doPlantLeaveOff_brch(1,1)==iFalse,'drought completion disarms leaf-off')
  enddo

  ! Growing-phase protection also covers an incomplete new shoot with both
  ! flags armed and an inherited floral date (initialization/resprout state).
  call reset(3,0)
  plt_pheno%EnablePlantLeafOut_brch(1,1)=iTrue
  plt_pheno%Hours4Leafout_brch(1,1)=0._r8
  plt_pheno%Hours4LeafOff_brch(1,1)=17._r8
  plt_ew%PSICanopyTurg_pft=.0_r8;plt_ew%PSICanopy_pft=-3._r8
  call branch_specific_phenology(300,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),17._r8,'incomplete leaf-out blocks both cold and drought leaf-off')

  call reset(3,0)
  plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=0
  plt_pheno%doPlantLeaveOff_brch(1,1)=iFalse
  plt_ew%PSICanopy_pft=-3._r8
  call branch_specific_phenology(300,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),479._r8,'disarmed pre-floral drought holds the clock')

  ! Retain the window and strict drought / inclusive cold inequalities.
  call reset(3,0)
  plt_site%DayLenthCurrent=13._r8;plt_site%DayLenthPrev=12.99_r8
  plt_ew%PSICanopy_pft=-3._r8
  call branch_specific_phenology(100,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),479._r8,'cold and drought do not bypass the daylength window')
  plt_site%DayLenthCurrent=24._r8-plt_site%DayLenthMax_col+2._r8
  plt_site%DayLenthPrev=plt_site%DayLenthCurrent-.01_r8
  call branch_specific_phenology(30,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),479._r8,'the winter window upper boundary remains strict')
  plt_site%DayLenthCurrent=10.5_r8;plt_site%DayLenthPrev=10.49_r8
  plt_pheno%TCGroth_pft=15._r8;plt_ew%PSICanopy_pft=-2._r8
  call branch_specific_phenology(25,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),479._r8,'warm wet hours hold accumulated leaf-off')
  plt_pheno%TCGroth_pft=plt_pheno%TC4LeafOff_pft
  call branch_specific_phenology(25,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),480._r8,'post-floral cold counts at the temperature threshold')

  call reset(3,0)
  plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=0
  plt_pheno%TCGroth_pft=15._r8;plt_ew%PSICanopy_pft=-2._r8
  call branch_specific_phenology(300,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),479._r8,'drought does not count at exactly the water-potential threshold')
  plt_ew%PSICanopy_pft=-2.001_r8
  call branch_specific_phenology(300,12,1,1)
  call near(plt_pheno%Hours4LeafOff_brch(1,1),480._r8,'pre-floral drought counts below the water-potential threshold')
  print '(a,i0,a)','PASS: ',checks,' seasonal leaf-off checks across types 0--5'
contains
  subroutine reset(typ,woody)
    ! Description:
    ! Set an established perennial one hour before leaf-off completion.
    integer,intent(in)::typ,woody !phenology type and woody-turnover case, [-]
RESET_OBJECTS
    reset_calls=0
    plt_site%DayLenthCurrent=10._r8;plt_site%DayLenthPrev=10.01_r8
    plt_site%DayLenthMax_col=15.12_r8;plt_site%ALAT=37._r8
    plt_morph%MainBranchNum_pft=1
    plt_pheno%iPlantPhenolPattern_pft=iplt_perennial;plt_pheno%iPlantPhenolType_pft=typ
    plt_pheno%iPlantRootProfile_pft=1;plt_pheno%iEmbryophyteType_pft=3
    plt_pheno%iPlantTurnoverPattern_pft=0
    if(woody==1)then
      plt_pheno%iPlantTurnoverPattern_pft=1
      plt_pheno%iPlantRootProfile_pft=2;plt_pheno%iPlant2ndGrothPattern_pft=1
    endif
    plt_pheno%HourReq4LeafOut_brch=240._r8;plt_pheno%HourReq4LeafOff_brch=480._r8
    plt_pheno%TC4LeafOut_pft=2.333_r8;plt_pheno%TC4LeafOff_pft=9.333_r8
    plt_pheno%TCChill4Seed_pft=0._r8;plt_pheno%TCGroth_pft=5._r8
    plt_pheno%EnablePlantLeafOut_brch=iFalse;plt_pheno%doPlantLeaveOff_brch=iTrue
    plt_pheno%isPlantBranchAlive_brch=iTrue
    plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,1,1)=150
    plt_pheno%iPlantCalendar_brch(ipltcal_Emerge,1,1)=100
    plt_pheno%Hours4LeafOff_brch=479._r8;plt_pheno%Hours4ShortenPhotoPeriod_brch=479._r8
    plt_pheno%Hours4Leafout_brch=240._r8
    plt_ew%PSICanopyTurg_pft=.5_r8;plt_ew%PSICanopy_pft=-.1_r8
    if(typ==2.or.typ==4.or.typ==5)plt_ew%PSICanopy_pft=-3._r8
    plt_soilchem%PlantElmAllocMat4Litr(:,:,1,:)=1._r8
    plt_biom%StalkStrutElms_brch(1:3,1,1)=[1._r8,.1_r8,.01_r8]
    plt_biom%HuskStrutElms_brch(1:3,1,1)=[2._r8,.2_r8,.02_r8]
    plt_biom%EarStrutElms_brch(1:3,1,1)=[3._r8,.3_r8,.03_r8]
    plt_biom%GrainStrutElms_brch(1:3,1,1)=[4._r8,.4_r8,.04_r8]
  end subroutine reset
  subroutine check(ok,label)
    ! Description:
    ! Check an independently specified transition or accounting property.
    logical,intent(in)::ok !expected condition
    character(len=*),intent(in)::label !scientific property checked
    checks=checks+1
    if(.not.ok)then
      print *, 'FAIL type, hour:',plt_pheno%iPlantPhenolType_pft(1),h,trim(label)
      error stop 1
    endif
  end subroutine check
  subroutine near(actual,expected,label)
    ! Description:
    ! Compare accounting or retention with a rounding-scale tolerance.
    real(r8),intent(in)::actual,expected !quantities on the same basis
    character(len=*),intent(in)::label !scientific property checked
    call check(abs(actual-expected)<=1.e-11_r8*max(1._r8,abs(expected)),label)
  end subroutine near
end program
"""
    suffix = suffix.replace('RESET_OBJECTS', '\n'.join(
        '    ' + obj + '=' + obj + '_type()' for obj in fields))
    parameters = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    for key, name in [('R_SPEC_VALUE', 'RSpecLiterFall'),
                      ('HOURS_VALUE', 'HoursReq4LiterfalAftMature')]:
        value = re.search(r'^\s*' + name + r'\s*=\s*([^!\n]+)',
                          parameters, re.M).group(1).strip()
        prefix = prefix.replace(key, value)
    # Count calls in the fixture only; all production reset statements remain.
    start = base.index('  subroutine ResetNonAnnualBranch(')
    marker = "  call DebugPrint('beg '//subname//' NZ',NZ)"
    pos = base.index(marker, start) + len(marker)
    base = base[:pos] + '\n  reset_calls=reset_calls+1' + base[pos:]
    fixture = prefix + base + suffix
    with tempfile.TemporaryDirectory(prefix='ecosim_leaf_off_') as tmp:
        tmp = Path(tmp)
        src = tmp / 'test.F90'
        src.write_text(fixture)
        exe = tmp / 'test.x'
        subprocess.run([args.fc, '-cpp', '-O0', '-g', '-fdefault-real-8',
                        '-fdefault-double-8', '-fcheck=all',
                        '-ffpe-trap=invalid,zero,overflow', '-ffree-line-length-none',
                        str(ROOT / 'f90src/Modelconfig/ElmIDMod.F90'),
                        str(src), '-o', str(exe)], check=True, cwd=tmp)
        subprocess.run([str(exe)], check=True, cwd=tmp)


if __name__ == '__main__':
    main()
