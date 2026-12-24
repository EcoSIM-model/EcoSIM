program AnnualMortalityTest
  ! Description:
  ! Check failed-annual C/N/P transfers, emerged/buried routing, C4 donor
  ! clearing, idempotence, reproductive exclusion and neighboring-PFT isolation.
  use data_kind_mod, only: r8 => DAT_KIND_R8,yearIJ_type
  use EcoSiMParDataMod, only: micpar,pltpar
  use InitAllocMod, only: InitPlantMorphSize
  use PlantAPIData
  use TracerIDMod, only: InitTracerIDs
  use InitPlantMod, only: InitPlantPhenoMorphoBio
  use LitterFallMod, only: ResetFailedNaturalAnnual,ResetDeadPlant
  use PlantBalMod, only: SumPlantBranchBiome
  use PlantBGCPars, only: ReadSharedPlantParameters
  use ElmIDMod
  use DebugToolMod, only: PrintInfo
  use abortutils, only: iulog
  implicit none
  type(yearIJ_type) :: Clock
  real(r8) :: Before(3),Added(3),Dead(3),Expected(3),Seed(3)
  integer :: State

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=2;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  pltpar%inonstruct=0;pltpar%ifoliar=1;pltpar%inonfoliar=2
  pltpar%istalk=3;pltpar%iroot=4;pltpar%icwood=5
  call InitTracerIDs(.false.)
  call InitPlantAPIData()
  call ReadSharedPlantParameters('')
  Clock%year=1997;Clock%I=126;Clock%J=8
  plt_site%iYearCurrent=1997;plt_site%NU=1;plt_site%NL=2
  plt_site%ZERO=1.e-12_r8;plt_site%SolarNoonHour_col=12._r8;plt_site%ATCA=15._r8
  plt_site%PlantPopuLive_pft=1._r8
  plt_biom%StandDeadCompKElms_pft(:,:,1)=7._r8
  plt_rbgc%RootNH4Uptake_pft(2)=.123_r8

  do State=0,1
    call fixture(State==1)
    call SumPlantBranchBiome(1,2)
    Before=plt_biom%ShootElms_brch(:,1,2)
    Seed=plt_biom%SeasonalNonstElms_pft(:,2)
    if(State==1)then
      ! Exercise the production completion dispatcher, not only the reset helper.
      plt_pheno%Prep4Literfall_brch(1,2)=itrue
      call ResetDeadPlant(Clock,2)
      Dead=sum(plt_biom%StandDeadCompKElms_pft(:,:,2),dim=2)
      call check('emerged failed shoots retained once above ground',maxval(abs(Dead-Before))<1.e-12_r8)
      call check('emerged shoot not buried in seed layer',sum(abs(plt_bgcr%LitrfallElms_pvr(:,:,:,1,2)))==0._r8)
      call check('C4 aggregate donors cleared',sum(abs(plt_photo%CPOOL3_node(:,:,2)))==0._r8 .and. &
        sum(abs(plt_photo%CPOOL4_node(:,:,2)))==0._r8 .and. &
        sum(abs(plt_photo%CMassCO2BundleSheath_node(:,:,2)))==0._r8 .and. &
        sum(abs(plt_photo%CMassHCO3BundleSheath_node(:,:,2)))==0._r8)
    else
      call ResetFailedNaturalAnnual(Clock,2,'test buried failure')
      call check('buried shoot stays out of standing dead',sum(abs(plt_biom%StandDeadCompKElms_pft(:,:,2)))==0._r8)
      Dead=sum(plt_bgcr%LitrfallElms_pvr(:,:,pltpar%k_fine_comp,1,2),dim=2)
      call check('buried shoot enters seed layer once',maxval(abs(Dead-Before))<1.e-12_r8)
    endif
    Added=plt_biom%SeedPlantedElm_pft(:,2)
    Expected=[.01_r8,.0004_r8,.00003_r8]
    call check('seed C/N/P restored to target',maxval(abs(plt_biom%SeasonalNonstElms_pft(:,2)-Expected))<1.e-12_r8)
    call check('transfers plus accounted external seed conserve C/N/P', &
      maxval(abs(Dead+plt_biom%SeasonalNonstElms_pft(:,2)-Before-Seed-Added))<1.e-12_r8)
    call check('canopy water loss accounted once',abs(plt_ew%QCanopyWatLoss2Dist_col-1.e-6_r8)<1.e-16_r8)
    call check('completed root uptake retained',plt_rbgc%RootNH4Uptake_pft(2)==.123_r8)
    call check('neighbor residue unchanged',all(plt_biom%StandDeadCompKElms_pft(:,:,1)==7._r8))
    call ResetFailedNaturalAnnual(Clock,2,'repeat must do nothing')
    call ResetDeadPlant(Clock,2)
    call check('repeated reset adds no seed',all(plt_biom%SeedPlantedElm_pft(:,2)==Added))
    call check('cohort event dates cleared',all(plt_pheno%iPlantCalendar_brch(:,:,2)==0))
  enddo

  do State=1,3
    call fixture(.true.)
    select case(State)
    case(1)
      plt_pheno%iPlantPhenolPattern_pft(2)=iplt_perennial
    case(2)
      plt_pheno%iPlantPhenolType_pft(2)=iphenotyp_evgreen
    case(3)
      plt_morph%NumOfBranches_pft(2)=2
      plt_pheno%iPlantCalendar_brch(ipltcal_InitFloral,2,2)=120
    end select
    Before=plt_biom%LeafStrutElms_brch(:,1,2)
    call ResetFailedNaturalAnnual(Clock,2,'excluded cohort')
    call check('perennial crop or reproductive side branch excluded',all(plt_biom%LeafStrutElms_brch(:,1,2)==Before))
    call check('excluded cohort receives no seed subsidy',all(plt_biom%SeedPlantedElm_pft(:,2)==0._r8))
    if(State==3)then
      call SumPlantBranchBiome(1,2)
      plt_pheno%Prep4Literfall_brch(1,2)=itrue
      call ResetDeadPlant(Clock,2)
      call check('reproductive cohort follows standing-dead retirement', &
        sum(plt_biom%StandDeadCompKElms_pft(ielmc,:,2))>1._r8)
      call check('reproductive retirement adds no false-break seed',all(plt_biom%SeedPlantedElm_pft(:,2)==0._r8))
    endif
  enddo
  write(iulog,*)'Annual mortality transfer tests passed'
contains
!------------------------------------------------------------------------------------------
  subroutine fixture(Emerged)
    ! Description:
    ! Construct one prefloral C4 cohort with an incomplete leaf-out clock.
    logical, intent(in) :: Emerged ! true for an emerged canopy; false for a buried axis [-]
    character(len=*), parameter :: subname='fixture'
    call PrintInfo('beg '//subname)
    call InitPlantPhenoMorphoBio(2)
    plt_pheno%iPlantPhenolPattern_pft(2)=iplt_annual
    plt_pheno%iPlantPhenolType_pft(2)=iphenotyp_drouhtdecidu
    plt_pheno%iPlantStateLive_pft(2)=itrue;plt_pheno%IsPlantActive_pft(2)=itrue
    plt_pheno%isPlantBranchAlive_brch(:,2)=ifalse;plt_pheno%isPlantBranchAlive_brch(1,2)=itrue
    plt_pheno%isPlantRootAlive_pft(2)=itrue;plt_pheno%doInitPlant_pft(2)=ifalse
    plt_pheno%iPlantRootProfile_pft(2)=1;plt_pheno%iPlantTurnoverPattern_pft(2)=0
    plt_pheno%Prep4Literfall_brch(:,2)=ifalse
    if(Emerged)plt_pheno%iPlantCalendar_brch(ipltcal_Emerge,1,2)=114
    plt_morph%NumOfBranches_pft(2)=1;plt_morph%MainBranchNum_pft(2)=1
    plt_morph%NGTopRootLayer_pft(2)=1;plt_morph%Myco_pft(2)=1
    plt_morph%CanopyHeightLive_pft(2)=.03_r8;plt_morph%CanPBranchHeight(:,2)=.03_r8
    plt_morph%SeedCMass_pft(2)=.01_r8
    plt_allom%rNCGrain_pft(2)=.04_r8;plt_allom%rPCGrain_pft(2)=.003_r8
    plt_soilchem%PlantElmAllocMat4Litr(:,:,:,2)=0._r8
    plt_soilchem%PlantElmAllocMat4Litr(:,:,1,2)=1._r8
    plt_biom%LeafStrutElms_brch(:,1,2)=[1._r8,.04_r8,.003_r8]
    plt_biom%PetolShethStrutElms_brch(:,1,2)=[.2_r8,.008_r8,.0006_r8]
    plt_biom%SeasonalNonstElms_pft(:,2)=[.005_r8,0._r8,0._r8]
    plt_biom%StandDeadCompKElms_pft(:,:,2)=0._r8;plt_biom%SeedPlantedElm_pft(:,2)=0._r8
    plt_photo%iPlantPhotosynsType_pft(2)=ic4_photo
    plt_photo%CPOOL3_node(1,1,2)=.2_r8;plt_photo%CPOOL4_node(1,1,2)=.1_r8
    plt_photo%CMassCO2BundleSheath_node(1,1,2)=.06_r8
    plt_photo%CMassHCO3BundleSheath_node(1,1,2)=.04_r8
    plt_bgcr%LitrfallElms_pvr(:,:,:,:,2)=0._r8
    plt_distb%jHarvstType_pft(2)=jharvtyp_noaction;plt_distb%iHarvstType_pft(2)=iharvtyp_none
    plt_distb%iYearPlantHarvest_pft(2)=1000000;plt_distb%iDayPlantHarvest_pft(2)=1000000
    plt_ew%CanopyBiomWater_pft(2)=1.e-6_r8;plt_ew%QCanopyWatLoss2Dist_col=0._r8
    call PrintInfo('end '//subname)
  end subroutine fixture
!------------------------------------------------------------------------------------------
  subroutine check(Label,Condition)
    ! Description:
    ! Fail if a transfer, eligibility or cohort-reset invariant is violated.
    character(len=*), intent(in) :: Label ! checked invariant [-]
    logical, intent(in) :: Condition ! passing result [-]
    character(len=*), parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.Condition)then
      write(iulog,*)Label
      error stop 1
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program AnnualMortalityTest
