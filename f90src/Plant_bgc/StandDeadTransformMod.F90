module StandDeadTransformMod
  ! Description:
  ! Advance hourly standing-residue turnover and its coupled plant bookkeeping.
  ! Keep plant-class lodging, litter C/N/P transfers, dormant-seed activation,
  ! litterfall totals and NPP updates together at the end of the growth step.
  use data_kind_mod, only: r8 => DAT_KIND_R8, yearIJ_type
  use DebugToolMod, only: PrintInfo
  use minimathmod, only: real_truncate
  use ElmIDMod, only: NumPlantChemElms, ielmc, itrue, ifalse
  use ElmIDMod, only: iplt_annual, iplt_bryophyte, iphenotyp_evgreen
  use ElmIDMod, only: iharvtyp_grain, jharvtyp_terminate
  use EcoSimConst, only: PICON, cpo
  use MiniFuncMod, only: gOC_to_m3_OM
  use EcoSiMParDataMod, only: pltpar
  use PlantAPICommonData, only: jsken
  use PlantSiteAPIData, only: plt_site
  use PlantMorphologyAPIData, only: plt_morph
  use PlantPhenologyAPIData, only: plt_pheno
  use PlantBiomassAPIData, only: plt_biom
  use PlantEnergyWaterAPIData, only: plt_ew
  use PlantDisturbanceAPIData, only: plt_distb
  use PlantBGCRatesAPIData, only: plt_bgcr
  use PlantRootBGCAPIData, only: plt_rbgc
  use PlantSoilChemistryAPIData, only: plt_soilchem
  use PlantMathFuncMod, only: UsesAnnualLodging, is_plant_woody_vascular, calc_canopy_grow_tempf, CanopyStemThermalCarbon
  implicit none
  private

  character(len=*), private, parameter :: mod_filename = &
  __FILE__

  public :: Live2DeadTransformation, IsHerbaceousCrop, RetainCropStubble, UsesCropStubbleHarvest
  public :: ApplyCropStubbleTillage, HasCropStubble

contains
!------------------------------------------------------------------------------------------
  subroutine Live2DeadTransformation(yearIJ)
  ! Description:
  ! Transfer standing residue to litter once per hour and update plant element budgets.
  implicit none
  type(yearIJ_type), intent(in) :: yearIJ ! current model day of year and hour, [-]
  character(len=*), parameter :: subname='Live2DeadTransformation'
  integer :: L,K,NZ,M,NE,NB
  real(r8) :: XFRE
  real(r8), parameter :: StandingDeadKd_annual=1.0E-03_r8    !physical lodging of natural annual herbs [h-1]
  real(r8), parameter :: StandingDeadKd_decid=1.5814E-04_r8  !first-order decay rate of deciduous standing dead biomass to litter
  real(r8), parameter :: StandingDeadKd_other=1.5814E-05_r8  !first-order decay rate of non-deciduous standing dead biomass to litter
  real(r8) :: FallFraction !fraction of standing residue transferred this hour [-]
!     begin_execution

  call PrintInfo('beg '//subname)
  associate(                                                                    &
    DeadHeight                     => plt_morph%CanopyHeightDead_pft           ,& !inout: standing residue height [m, PFT]
    GrowthHabit                    => plt_pheno%iPlantPhenolPattern_pft        ,& !input: annual/perennial class [-, PFT]
    PhenologyType                  => plt_pheno%iPlantPhenolType_pft           ,& !input: evergreen/deciduous class [-, PFT]
    CropStandingDeadKd             => plt_pheno%StandingDeadKdCrop_pft         ,& !input: crop-specific stubble turnover coefficient [h-1, PFT]
    ResidueKd                      => plt_morph%StubbleTurnoverKd_pft          ,& !inout: retained crop's turnover coefficient, -1 unset [h-1, PFT]
    CanopyGrowEnergyLow_pft        => plt_pheno%CanopyGrowEnergyLow_pft        ,& !input: low-temperature inactivation, [J mol-1], PFT
    CanopyGrowEnergyHigh_pft       => plt_pheno%CanopyGrowEnergyHigh_pft       ,& !input: high-temperature inactivation, [J mol-1], PFT
    CH4ByFire_CumYr_pft            => plt_distb%CH4ByFire_CumYr_pft            ,& !input  :plant CH4 emission from fire, [g d-2 ]
    CO2ByFire_CumYr_pft            => plt_distb%CO2ByFire_CumYr_pft            ,& !input  :plant CO2 emission from fire, [g d-2 ]
    CumSoilThickness_vr            => plt_site%CumSoilThickness_vr             ,& !input  :depth to bottom of soil layer from surface of grid cell, [m]
    EcoHavstElmntCum_pft           => plt_distb%EcoHavstElmntCum_pft           ,& !input  :total plant element harvest, [gC d-2 ]
    GrossCO2Fix_pft                => plt_bgcr%GrossCO2Fix_pft                 ,& !input  :total gross CO2 fixation, [gC d-2 ]
    GrossResp_pft                  => plt_bgcr%GrossResp_pft                   ,& !input  :total plant respiration, [gC d-2 ]
    HourReq4LeafOut_brch           => plt_pheno%HourReq4LeafOut_brch           ,& !input  :hours above threshold temperature required for spring leafout/dehardening, [-]
    Hours4Leafout_brch             => plt_pheno%Hours4Leafout_brch             ,& !input  :heat requirement for spring leafout/dehardening, [h]
    IsPlantActive_pft              => plt_pheno%IsPlantActive_pft              ,& !input  :flag for living pft, [-]
    MaxNumRootLays                 => plt_site%MaxNumRootLays                  ,& !input  :maximum root layer number,[-]
    N2ObyFire_CumYr_pft            => plt_distb%N2ObyFire_CumYr_pft            ,& !input  :plant N2O emission from fire, [g d-2 ]
    NH3Emis_CumYr_pft              => plt_bgcr%NH3Emis_CumYr_pft               ,& !input  :total canopy NH3 flux, [gN d-2 ]
    NH3byFire_CumYr_pft            => plt_distb%NH3byFire_CumYr_pft            ,& !input  :plant NH3 emission from fire, [g d-2 ]
    NP0                            => plt_site%NP0                             ,& !input  :intitial number of plant species,[-]
    NP                             => plt_site%NP                              ,& !input  :current number of plant species,[-]
    NU                             => plt_site%NU                              ,& !input  :current soil surface layer number, [-]
    TKS_vr                         => plt_ew%TKS_vr                            ,& !input  :mean annual soil temperature, [K]
    TempOffset_pft                 => plt_pheno%TempOffset_pft                 ,& !input  :adjustment of Arhhenius curves for plant thermal acclimation, [oC]
    NetCumElmntFlx2Plant_pft       => plt_pheno%NetCumElmntFlx2Plant_pft       ,& !input  :effect of canopy element status on seed set, [-]
    NumOfBranches_pft              => plt_morph%NumOfBranches_pft              ,& !input  :number of branches,[-]
    PO4byFire_CumYr_pft            => plt_distb%PO4byFire_CumYr_pft            ,& !input  :plant PO4 emission from fire, [g d-2 ]
    PlantExudElm_CumYr_pft         => plt_rbgc%PlantExudElm_CumYr_pft          ,& !input  :total net root element uptake (+ve) - exudation (-ve), [gC d-2 ]
    PlantN2Fix_CumYr_pft           => plt_bgcr%PlantN2Fix_CumYr_pft            ,& !input  :total plant N2 fixation, [g d-2 ]
    RootElms_pft                   => plt_biom%RootElms_pft                    ,& !input  :plant root element mass, [g d-2]
    SeasonalNonstElms_pft          => plt_biom%SeasonalNonstElms_pft           ,& !input  :plant stored nonstructural element at current step, [g d-2]
    ShootElms_pft                  => plt_biom%ShootElms_pft                   ,& !input  :canopy shoot structural chemical element mass, [g d-2]
    EnablePlantLeafOut_brch        => plt_pheno%EnablePlantLeafOut_brch        ,& !input  :branch phenology flag, [-]
    iPlant2ndGrothPattern_pft      => plt_pheno%iPlant2ndGrothPattern_pft      ,& !input  :plant expression of secondary growth, [-]
    fTCanopyGroth_pft              => plt_pheno%fTCanopyGroth_pft              ,& !inoput :canopy temperature growth function, [-]
    iPlantRootProfile_pft          => plt_pheno%iPlantRootProfile_pft          ,& !input  :plant growth type (vascular, non-vascular),[-]
    iPlantTurnoverPattern_pft      => plt_pheno%iPlantTurnoverPattern_pft      ,& !input  :phenologically-driven above-ground turnover: all, foliar only, none,[-]
    iYearCurrent                   => plt_site%iYearCurrent                    ,& !input  :current year,[-]
    k_fine_comp                    => pltpar%k_fine_comp                       ,& !input  :fine litter complex id
    k_woody_comp                   => pltpar%k_woody_comp                      ,& !input  :woody litter complex id
    SurfLitrfallElms_pft           => plt_bgcr%SurfLitrfallElms_pft            ,& !output :surface litterfall
    LitrfalStrutElms_CumYr_pft     => plt_bgcr%LitrfalStrutElms_CumYr_pft      ,& !inoput :total plant element LitrFall, [g d-2 ]
    LitrfallElms_pft               => plt_bgcr%LitrfallElms_pft                ,& !inoput :plant element LitrFall, [g d-2 h-1]
    LitrfallElms_pvr               => plt_bgcr%LitrfallElms_pvr                ,& !inoput :plant LitrFall element, [g d-2 h-1]
    StandDeadCompKElms_pft         => plt_biom%StandDeadCompKElms_pft          ,& !inoput :standing dead element fraction, [g d-2]
    SurfLitrfalStrutElms_CumYr_pft => plt_bgcr%SurfLitrfalStrutElms_CumYr_pft  ,& !inoput :total surface LitrFall element, [g d-2]
    doInitPlant_pft                => plt_pheno%doInitPlant_pft                ,& !inoput :PFT initialization flag:0=no,1=yes,[-]
    NetPrimProduct_pft             => plt_bgcr%NetPrimProduct_pft              ,& !output :total net primary productivity, [gC d-2]
    PlantinDepz_pft                => plt_morph%PlantinDepz_pft                ,& !output :planting depth, [m]
    iDayPlanting_pft               => plt_distb%iDayPlanting_pft               ,& !output :day of planting,[-]
    iYearPlanting_pft              => plt_distb%iYearPlanting_pft               & !output :year of planting,[-]
  )
  D9975: DO NZ=1,NP0
    if(NZ.GT.NP)then
      !fallow slot: residue only, so the canopy temperature function is not
      !updated by the uptake model; use the soil surface temperature instead
      fTCanopyGroth_pft(NZ)=calc_canopy_grow_tempf(real_truncate(TKS_vr(NU)+TempOffset_pft(NZ),1.e-3_r8), &
        CanopyGrowEnergyLow_pft(NZ),CanopyGrowEnergyHigh_pft(NZ))
    endif

    if(sum(StandDeadCompKElms_pft(ielmc,:,NZ))<=0._r8)ResidueKd(NZ)=-1._r8
    if(ResidueKd(NZ)>=0._r8)then
      ! Preserve the residue's crop-specific coefficient through rotations.
      FallFraction=min(1._r8,max(0._r8,ResidueKd(NZ)*fTCanopyGroth_pft(NZ)))
    else if(UsesAnnualLodging(GrowthHabit(NZ),PhenologyType(NZ),iPlantRootProfile_pft(NZ), &
      iPlant2ndGrothPattern_pft(NZ)))then
      ! Lodging moves intact material to surface litter independently of temperature.
      ! Reducing height and mass together keeps stem radius constant at fixed density.
      FallFraction=StandingDeadKd_annual
      if(sum(StandDeadCompKElms_pft(ielmc,:,NZ))>0._r8)then
        DeadHeight(NZ)=DeadHeight(NZ)*(1._r8-FallFraction)
      else
        DeadHeight(NZ)=0._r8
      endif
    else if(IsHerbaceousCrop(GrowthHabit(NZ),PhenologyType(NZ),iPlantRootProfile_pft(NZ)) &
      .and.sum(StandDeadCompKElms_pft(ielmc,:,NZ))>0._r8)then
      ! Retained maize/soybean stubble has its own turnover treatment. Keep the
      ! existing height while C/N/P fall to fine surface litter; canopy geometry
      ! diagnoses the smaller standing area from the remaining mass and height.
      ! This transfers existing residue only; harvest decides how much is left.
      ResidueKd(NZ)=CropStandingDeadKd(NZ)
      FallFraction=min(1._r8,max(0._r8,ResidueKd(NZ)*fTCanopyGroth_pft(NZ)))
    else if(iPlantTurnoverPattern_pft(NZ).EQ.0 .OR. .NOT.is_plant_woody_vascular(iPlantRootProfile_pft(NZ),iPlant2ndGrothPattern_pft(NZ)))then
      FallFraction=StandingDeadKd_decid*fTCanopyGroth_pft(NZ)
    else
      FallFraction=StandingDeadKd_other*fTCanopyGroth_pft(NZ)
    endif
    !
    !     ACTIVATE DORMANT SEEDS
    !
    IF(doInitPlant_pft(NZ).EQ.itrue)THEN
      D205: DO NB=1,NumOfBranches_pft(NZ)
        IF(EnablePlantLeafOut_brch(NB,NZ).EQ.iTrue .AND. Hours4Leafout_brch(NB,NZ).GE.HourReq4LeafOut_brch(NB,NZ))THEN
          iDayPlanting_pft(NZ)  = yearIJ%I
          iYearPlanting_pft(NZ) = iYearCurrent
          PlantinDepz_pft(NZ)   = 0.005_r8+CumSoilThickness_vr(0)
          doInitPlant_pft(NZ)   = ifalse   !mark plant as initialized
          exit
        ENDIF
      ENDDO D205
    ENDIF
    !
    !     LitrFall FROM STANDING DEAD (i.e. loss of standing dead)
    !
    !     XFRE=transfer of one element in one residue fraction
    !
    D6235: DO M=1,jsken
      DO NE=1,NumPlantChemElms
        XFRE=FallFraction*StandDeadCompKElms_pft(NE,M,NZ)

        IF(iPlantTurnoverPattern_pft(NZ).EQ.0 .OR. .not.is_plant_woody_vascular(iPlantRootProfile_pft(NZ),iPlant2ndGrothPattern_pft(NZ)))THEN
          !grass/bryophyte
          LitrfallElms_pvr(NE,M,k_fine_comp,0,NZ)=LitrfallElms_pvr(NE,M,k_fine_comp,0,NZ)+XFRE
        ELSE
          !trees
          LitrfallElms_pvr(NE,M,k_woody_comp,0,NZ)=LitrfallElms_pvr(NE,M,k_woody_comp,0,NZ)+XFRE
        ENDIF
        StandDeadCompKElms_pft(NE,M,NZ)=StandDeadCompKElms_pft(NE,M,NZ)-XFRE
      ENDDO
    ENDDO D6235
    !
    !     ACCUMULATE TOTAL SURFACE, SUBSURFACE LitrFall
    !
    !   diagnose surface literfall
    !
    SurfLitrfallElms_pft(:,NZ)=0._r8
    DO K=1,pltpar%NumOfPlantLitrCmplxs
      D6431: DO M=1,jsken
        DO NE=1,NumPlantChemElms
          SurfLitrfallElms_pft(NE,NZ)           = SurfLitrfallElms_pft(NE,NZ)+LitrfallElms_pvr(NE,M,K,0,NZ)
          SurfLitrfalStrutElms_CumYr_pft(NE,NZ) = SurfLitrfalStrutElms_CumYr_pft(NE,NZ)+LitrfallElms_pvr(NE,M,K,0,NZ)
        ENDDO
      ENDDO D6431
    ENDDO
    !
    !   the following purposely starts from layer 0.
    !
    LitrfallElms_pft(1:NumPlantChemElms,NZ)=0._r8
    D8955: DO L=0,MaxNumRootLays
      DO K=1,pltpar%NumOfPlantLitrCmplxs
        D6430: DO M=1,jsken
          DO NE=1,NumPlantChemElms
            LitrfallElms_pft(NE,NZ)=LitrfallElms_pft(NE,NZ)+LitrfallElms_pvr(NE,M,K,L,NZ)
          enddo
        ENDDO D6430
      ENDDO
    ENDDO D8955

    DO NE=1,NumPlantChemElms
      LitrfalStrutElms_CumYr_pft(NE,NZ)=LitrfalStrutElms_CumYr_pft(NE,NZ)+LitrfallElms_pft(NE,NZ)
    ENDDO

    !   GrossResp_pft < 0 respired into atmosphere
    NetPrimProduct_pft(NZ) = GrossCO2Fix_pft(NZ)+GrossResp_pft(NZ)

  ENDDO D9975
  end associate
  call PrintInfo('end '//subname)
  end subroutine Live2DeadTransformation
!------------------------------------------------------------------------------------------
  logical function HasCropStubble(NZ)
    ! Description:
    ! Identify retained crop residue, including an originating crop's stubble
    ! carried into a different or fallow PFT slot after rotation.
    integer, intent(in) :: NZ ! retained PFT slot, [-]
    character(len=*), parameter :: subname='HasCropStubble'

    call PrintInfo('beg '//subname)
    HasCropStubble=sum(plt_biom%StandDeadCompKElms_pft(ielmc,:,NZ))>0._r8 .and. &
      (plt_morph%StubbleTurnoverKd_pft(NZ)>=0._r8 .or. &
       IsHerbaceousCrop(plt_pheno%iPlantPhenolPattern_pft(NZ),plt_pheno%iPlantPhenolType_pft(NZ), &
         plt_pheno%iPlantRootProfile_pft(NZ)))
    call PrintInfo('end '//subname)
  end function HasCropStubble
!------------------------------------------------------------------------------------------
  subroutine ApplyCropStubbleTillage(yearIJ)
    ! Description:
    ! Knock down crop stubble once at the scheduled tillage hour, independently
    ! of live plants, planting date and PFT slot. Preserve kinetic-fraction C/N/P
    ! in surface litter before soil incorporation; transfer represented dry heat
    ! internally without inventing tissue water or exporting residue.
    type(yearIJ_type), intent(in) :: yearIJ ! current model day and hour, [-]
    character(len=*), parameter :: subname='ApplyCropStubbleTillage'
    integer :: NZ,M,NE
    real(r8) :: Fraction,Remaining,Removed,OldDryCapacity,NewDryCapacity,ReleasedCapacity,Radius

    call PrintInfo('beg '//subname)
    associate( &
      Disturbance    => plt_distb%iSoilDisturbType_col,     & !input: current day's soil disturbance code, [-]
      Depth          => plt_distb%DCORP,                    & !input: tillage depth, [m]
      FractionLeft   => plt_distb%XCORP,                    & !input: fraction not affected by tillage, [-]
      SolarNoon      => plt_site%SolarNoonHour_col,         & !input: scheduled daily disturbance hour, [h]
      SlotCount      => plt_site%NP0,                      & !input: retained PFT slots, including fallow slots, [-]
      Standing       => plt_biom%StandDeadCompKElms_pft,   & !inout: standing C/N/P by element/fraction/PFT, [g/cell]
      TotalStanding  => plt_biom%StandDeadStrutElms_pft,   & !output: standing C/N/P totals by PFT, [g/cell]
      Litter         => plt_bgcr%LitrfallElms_pvr,         & !inout: element/fraction/complex/layer/PFT litter transfer, [g/cell/hour]
      FineLitter     => pltpar%k_fine_comp,                & !input: crop fine-litter complex index, [-]
      Height         => plt_morph%CanopyHeightDead_pft,    & !inout: surviving standing height by PFT, [m]
      Area           => plt_morph%StandDeadSurfArea_pft,   & !inout: standing surface area by PFT, [m2/cell]
      Population     => plt_site%PlantPopuDead_pft,        & !inout: population supporting standing stems, [plants/cell]
      SpecificVolume => plt_morph%StemSpecVolume_pft,      & !input: stem specific volume by PFT, [m3/gC]
      ResidueKd      => plt_morph%StubbleTurnoverKd_pft,    & !inout: originating residue coefficient, -1 unset, [h-1]
      Capacity       => plt_ew%VHeatCapCanopy_pft,          & !inout: canopy heat capacity by PFT, [MJ/cell/K]
      Temperature    => plt_ew%TKC_pft,                    & !input: accepted canopy temperature by PFT, [K]
      DryLitterC     => plt_ew%TilledStubbleLitterC_col,    & !output: dry tillage litter C, suppresses legacy tissue water, [gC/cell/hour]
      LitterHeat     => plt_ew%TilledStubbleHeat_col         & !output: represented dry heat moved internally to litter, [MJ/cell/hour]
    )
    DryLitterC=0._r8
    LitterHeat=0._r8
    if(yearIJ%J==int(SolarNoon).and.Disturbance>=1.and.Disturbance<=20.and.Depth>0._r8)then
      Fraction=min(1._r8,max(0._r8,1._r8-FractionLeft))
      Remaining=1._r8-Fraction
      if(Fraction>0._r8)then
        do NZ=1,SlotCount
          if(.not.HasCropStubble(NZ))cycle
          OldDryCapacity=cpo*gOC_to_m3_OM(CanopyStemThermalCarbon( &
            sum(Standing(ielmc,:,NZ)),Area(NZ),SpecificVolume(NZ)))
          do M=1,jsken
            do NE=1,NumPlantChemElms
              Removed=Fraction*Standing(NE,M,NZ)
              Standing(NE,M,NZ)=Standing(NE,M,NZ)-Removed
              Litter(NE,M,FineLitter,0,NZ)=Litter(NE,M,FineLitter,0,NZ)+Removed
              if(NE==ielmc)DryLitterC=DryLitterC+Removed
            enddo
          enddo
          TotalStanding(:,NZ)=sum(Standing(:,:,NZ),dim=2)
          Population(NZ)=Population(NZ)*Remaining
          if(TotalStanding(ielmc,NZ)<=0._r8)then
            Height(NZ)=0._r8
            Area(NZ)=0._r8
            Population(NZ)=0._r8
            ResidueKd(NZ)=-1._r8
          else if(Height(NZ)>0._r8.and.Population(NZ)>0._r8)then
            ! Entire stems fall; surviving stems keep their height and radius.
            Radius=sqrt(SpecificVolume(NZ)*TotalStanding(ielmc,NZ)/(PICON*Height(NZ)*Population(NZ)))
            Area(NZ)=2._r8*PICON*Radius*Height(NZ)*Population(NZ)
          else
            Area(NZ)=0._r8
          endif
          NewDryCapacity=cpo*gOC_to_m3_OM(CanopyStemThermalCarbon( &
            TotalStanding(ielmc,NZ),Area(NZ),SpecificVolume(NZ)))
          ReleasedCapacity=min(max(0._r8,Capacity(NZ)),max(0._r8,OldDryCapacity-NewDryCapacity))
          Capacity(NZ)=Capacity(NZ)-ReleasedCapacity
          LitterHeat=LitterHeat+ReleasedCapacity*Temperature(NZ)
          ! Intercepted liquid and snow retain their water and heat here. The
          ! existing canopy interception/unloading step handles changed area.
        enddo
      endif
    endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine ApplyCropStubbleTillage
!------------------------------------------------------------------------------------------
  logical function UsesCropStubbleHarvest(NZ)
    ! Description:
    ! Retain below-cut stalk material only for a fully terminating grain harvest
    ! of an herbaceous crop with a positive cutting-height input (HCUT).
    integer, intent(in) :: NZ ! current PFT slot, [-]
    character(len=*), parameter :: subname='UsesCropStubbleHarvest'

    call PrintInfo('beg '//subname)
    UsesCropStubbleHarvest=IsHerbaceousCrop(plt_pheno%iPlantPhenolPattern_pft(NZ), &
      plt_pheno%iPlantPhenolType_pft(NZ),plt_pheno%iPlantRootProfile_pft(NZ)) &
      .and. plt_distb%iHarvstType_pft(NZ)==iharvtyp_grain &
      .and. plt_distb%jHarvstType_pft(NZ)==jharvtyp_terminate &
      .and. plt_distb%THIN_pft(NZ)>=1._r8 .and. plt_distb%CanopyCutProxy_pft(NZ)>0._r8
    call PrintInfo('end '//subname)
  end function UsesCropStubbleHarvest
!------------------------------------------------------------------------------------------
  subroutine RetainCropStubble(NZ,StemElms,Fraction,InitialHeight,Population)
    ! Description:
    ! Move the below-cut fraction of removed crop stalk C/N/P into standing
    ! residue. HCUT supplies the initial height, capped by the parent stalk.
    ! Refresh standing area for the same-step canopy thermal inventory.
    integer, intent(in) :: NZ ! current PFT slot, [-]
    real(r8), intent(inout) :: StemElms(NumPlantChemElms) ! donor stalk or stalk-reserve C/N/P, [g/cell]
    real(r8), intent(in) :: Fraction ! below-cut fraction of donor mass, [-]
    real(r8), intent(in) :: InitialHeight ! min(HCUT,parent stalk height), [m]
    real(r8), intent(in) :: Population ! crop population before termination, [plants/cell]
    character(len=*), parameter :: subname='RetainCropStubble'
    real(r8) :: Retained(NumPlantChemElms),Radius
    integer :: M,NE

    call PrintInfo('beg '//subname)
    associate(                                               &
      Standing       => plt_biom%StandDeadCompKElms_pft    , & !inout: standing C/N/P by element/kinetic fraction/PFT, [g/cell]
      TotalStanding  => plt_biom%StandDeadStrutElms_pft    , & !output: standing C/N/P by element/PFT, [g/cell]
      Height         => plt_morph%CanopyHeightDead_pft     , & !inout: standing residue height by PFT, [m]
      Area           => plt_morph%StandDeadSurfArea_pft    , & !output: standing residue area by PFT, [m2/cell]
      DeadPopulation => plt_site%PlantPopuDead_pft         , & !inout: standing stem population by PFT, [plants/cell]
      SpecificVolume => plt_morph%StemSpecVolume_pft       , & !input: stalk specific volume by PFT, [m3/gC]
      ResidueKd      => plt_morph%StubbleTurnoverKd_pft    , & !inout: residue-origin turnover coefficient by PFT, [h-1]
      CropKd         => plt_pheno%StandingDeadKdCrop_pft   , & !input: current crop turnover coefficient by PFT, [h-1]
      Chemistry      => plt_soilchem%PlantElmAllocMat4Litr   & !input: element/organ/kinetic fraction/PFT mass partitions, [-]
    )
      if(Fraction>0._r8.and.InitialHeight>0._r8.and.Population>0._r8.and.StemElms(ielmc)>0._r8)then
        if(sum(Standing(ielmc,:,NZ))<=0._r8)then
          Height(NZ)=InitialHeight
          ResidueKd(NZ)=CropKd(NZ)
        else
          Height(NZ)=max(Height(NZ),InitialHeight)
        endif
        Retained=min(1._r8,Fraction)*StemElms
        StemElms=StemElms-Retained
        do M=1,jsken
          do NE=1,NumPlantChemElms
            Standing(NE,M,NZ)=Standing(NE,M,NZ)+Chemistry(NE,pltpar%istalk,M,NZ)*Retained(NE)
          enddo
        enddo
        TotalStanding(:,NZ)=sum(Standing(:,:,NZ),dim=2)
        DeadPopulation(NZ)=Population
        Radius=sqrt(SpecificVolume(NZ)*TotalStanding(ielmc,NZ)/(PICON*Height(NZ)*Population))
        Area(NZ)=2._r8*PICON*Radius*Height(NZ)*Population
      endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine RetainCropStubble
!------------------------------------------------------------------------------------------
  logical function IsHerbaceousCrop(GrowthHabit,PhenologyType,RootProfile)
    ! Description:
    ! Identify annual herbaceous crops using the existing annual/evergreen crop
    ! convention. Soybean uses the deep root profile and secondary stem growth,
    ! so secondary growth must not exclude an otherwise annual vascular crop.
    ! Exclude deciduous natural annuals, perennials and bryophytes.
    integer, intent(in) :: GrowthHabit ! annual/perennial enum, [-]
    integer, intent(in) :: PhenologyType ! evergreen/deciduous enum, [-]
    integer, intent(in) :: RootProfile ! bryophyte, grasslike or treelike enum, [-]
    character(len=*), parameter :: subname='IsHerbaceousCrop'

    call PrintInfo('beg '//subname)
    IsHerbaceousCrop=GrowthHabit==iplt_annual .and. PhenologyType==iphenotyp_evgreen &
      .and. RootProfile>iplt_bryophyte
    call PrintInfo('end '//subname)
  end function IsHerbaceousCrop
!------------------------------------------------------------------------------------------
end module StandDeadTransformMod
