module SoilPlantChemMod
  ! Description:
  ! Soil inorganic pools of plant chemicals other than C, N and P. Each soil
  ! layer, and the surface litter water (layer 0), holds a dissolved pool in
  ! micropore water and a precipitated pool, partitioned instantaneously by
  ! the chemical's solubility. The dissolved pool moves with water during
  ! solute transport (TranspPlantChemMod); geochemical reactions are not yet
  ! represented. The module also removes plant root uptake from the dissolved
  ! pools, adds plant litterfall chemical to the solid organic pools, and
  ! checks that soil plus plant inventories are conserved across the plant
  ! chemistry step apart from off-site removal. An hourly column check covers
  ! the whole model step: the change of each column's inventory must equal
  ! its gains minus its losses (off-site removal, net erosion, dissolved
  ! organic and inorganic chemical leaving the domain or exchanged with
  ! neighbour columns).
  use data_kind_mod,        only: r8 => DAT_KIND_R8
  use abortutils,           only: endrun, iulog
  use DebugToolMod,         only: PrintInfo
  use GridConsts,           only: JZ, JP
  use GridDataType,         only: NU_col, NL_col
  use SoilWaterDataType,    only: VLWatMicP_vr
  use SoilPropertyDataType, only: VLSoilMicP_vr
  use PlantChemConfigMod,   only: NumPlantChems, PlantChemName, PlantChemSolubility, PlantChemSoilInit
  use PlantChemDataType,    only: SoilChemDisol_vr, SoilChemPrecip_vr, RootChemUptk_vr, &
                                  RootChemNonst_rpvr, RootChemStrut_rpvr, RootChemNodul_pvr, ShootChem_pft, ShootChemOrg_pft, &
                                  SolidOMChem_vr, DOMChem_vr, &
                                  LitrfallChem_vr, ChemRemov_col, ChemRemovCum_col, &
                                  SoilChemErosCum_col, DOMChemLossCum_col, DisolChemLossCum_col, ChemLatGain_col, &
                                  ChemInvHourBeg_col, ChemLossCumHourBeg_col
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  real(r8), parameter :: RelTolChemBal = 1.e-10_r8   !relative tolerance of the plant chemical balance, [-]

  public :: InitSoilPlantChem
  public :: InitSoilChemProfile
  public :: EquilibrateSoilPlantChem
  public :: ApplySoilPlantChemUptake
  public :: ApplyPlantChemLitterfall
  public :: PlantChemInventory
  public :: CheckPlantChemBalance
  public :: BeginColumnChemBalance
  public :: CheckColumnChemBalance
contains
!------------------------------------------------------------------------------------------
  subroutine InitSoilPlantChem(NY,NX)
  ! Description:
  ! Cold-start initialization: place the configured content of each chemical
  ! in every soil layer and partition it between dissolved and precipitated.
  implicit none
  integer, intent(in) :: NY,NX   !grid row and column indices, [-]

  character(len=*), parameter :: subname='InitSoilPlantChem'
  integer :: ic

  call PrintInfo('beg '//subname)
  DO ic=1,NumPlantChems
    call InitSoilChemProfile(ic,NY,NX)
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine InitSoilPlantChem
!------------------------------------------------------------------------------------------
  subroutine InitSoilChemProfile(ic,NY,NX)
  ! Description:
  ! Set the soil pools of one chemical in one column from its configured
  ! content per soil volume, then partition each layer between dissolved and
  ! precipitated by solubility. Used at cold start and when a restart file
  ! lacks the chemical's soil pools.
  implicit none
  integer, intent(in) :: ic      !plant chemical index, [-]
  integer, intent(in) :: NY,NX   !grid row and column indices, [-]

  character(len=*), parameter :: subname='InitSoilChemProfile'
  integer  :: L
  real(r8) :: ChemDisolMax     !dissolved chemical at saturation, [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                     &
    NU                => NU_col(NY,NX)         , & !input  :top soil layer index, [-]
    NL                => NL_col(NY,NX)         , & !input  :bottom soil layer index, [-]
    SoilVolume_vr     => VLSoilMicP_vr         , & !input  :soil volume with micropores, (layer,row,column), [m3 d-2]
    VLWatMicP         => VLWatMicP_vr          , & !input  :soil micropore water, (layer,row,column), [m3 d-2]
    SoilChemDisol     => SoilChemDisol_vr      , & !output :dissolved chemical, (chem,layer 0:JZ,row,column), [g d-2]
    SoilChemPrecip    => SoilChemPrecip_vr       & !output :precipitated chemical, (chem,layer 0:JZ,row,column), [g d-2]
  )
  SoilChemDisol(ic,:,NY,NX)  = 0._r8
  SoilChemPrecip(ic,:,NY,NX) = 0._r8
  DO L=NU,NL
    SoilChemPrecip(ic,L,NY,NX) = PlantChemSoilInit(ic)*max(0._r8,SoilVolume_vr(L,NY,NX))
    ChemDisolMax               = PlantChemSolubility(ic)*max(0._r8,VLWatMicP(L,NY,NX))
    SoilChemDisol(ic,L,NY,NX)  = min(SoilChemPrecip(ic,L,NY,NX),ChemDisolMax)
    SoilChemPrecip(ic,L,NY,NX) = SoilChemPrecip(ic,L,NY,NX)-SoilChemDisol(ic,L,NY,NX)
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine InitSoilChemProfile
!------------------------------------------------------------------------------------------
  subroutine EquilibrateSoilPlantChem(NY,NX)
  ! Description:
  ! Partition the chemical of the surface litter water and of each soil
  ! layer between solution and precipitate: the dissolved mass is the total,
  ! capped at solubility times micropore (or litter) water. The partitioning
  ! conserves the layer total.
  implicit none
  integer, intent(in) :: NY,NX   !grid row and column indices, [-]

  character(len=*), parameter :: subname='EquilibrateSoilPlantChem'
  integer  :: ic,L
  real(r8) :: ChemTot          !dissolved plus precipitated chemical, [g d-2]
  real(r8) :: ChemDisolMax     !dissolved chemical at saturation, [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                     &
    NU                => NU_col(NY,NX)         , & !input  :top soil layer index, [-]
    NL                => NL_col(NY,NX)         , & !input  :bottom soil layer index, [-]
    VLWatMicP         => VLWatMicP_vr          , & !input  :micropore water, litter water in layer 0, (layer 0:JZ,row,column), [m3 d-2]
    SoilChemDisol     => SoilChemDisol_vr      , & !inoput :dissolved chemical, (chem,layer 0:JZ,row,column), [g d-2]
    SoilChemPrecip    => SoilChemPrecip_vr       & !inoput :precipitated chemical, (chem,layer 0:JZ,row,column), [g d-2]
  )
  DO L=0,NL
    IF(L.GT.0 .AND. L.LT.NU)CYCLE
    DO ic=1,NumPlantChems
      ChemTot                    = SoilChemDisol(ic,L,NY,NX)+SoilChemPrecip(ic,L,NY,NX)
      ChemDisolMax               = PlantChemSolubility(ic)*max(0._r8,VLWatMicP(L,NY,NX))
      SoilChemDisol(ic,L,NY,NX)  = min(ChemTot,ChemDisolMax)
      SoilChemPrecip(ic,L,NY,NX) = ChemTot-SoilChemDisol(ic,L,NY,NX)
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine EquilibrateSoilPlantChem
!------------------------------------------------------------------------------------------
  subroutine ApplySoilPlantChemUptake(NY,NX)
  ! Description:
  ! Remove this hour's root uptake, summed over plants, from the soil
  ! dissolved pools. Uptake was limited by the same dissolved mass, so any
  ! negative remainder beyond round-off is an error.
  implicit none
  integer, intent(in) :: NY,NX   !grid row and column indices, [-]

  character(len=*), parameter :: subname='ApplySoilPlantChemUptake'
  integer  :: ic,L
  real(r8) :: ChemLeft         !dissolved chemical after uptake, [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                     &
    RootChemUptk      => RootChemUptk_vr       , & !input  :root uptake summed over plants, (chem,layer,row,column), [g d-2 h-1]
    SoilChemDisol     => SoilChemDisol_vr        & !inoput :dissolved chemical, (chem,layer,row,column), [g d-2]
  )
  DO L=1,JZ
    DO ic=1,NumPlantChems
      ChemLeft=SoilChemDisol(ic,L,NY,NX)-RootChemUptk(ic,L,NY,NX)
      IF(ChemLeft.LT.-RelTolChemBal*max(RootChemUptk(ic,L,NY,NX),tiny(1._r8)))THEN
        write(iulog,*)'plant chemical uptake exceeds dissolved mass: ',trim(PlantChemName(ic)), &
          ' layer ',L,' dissolved ',SoilChemDisol(ic,L,NY,NX),' uptake ',RootChemUptk(ic,L,NY,NX)
        call endrun('stopped in '//trim(mod_filename), __LINE__)
      ENDIF
      SoilChemDisol(ic,L,NY,NX)=max(0._r8,ChemLeft)
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine ApplySoilPlantChemUptake
!------------------------------------------------------------------------------------------
  subroutine ApplyPlantChemLitterfall(NY,NX)
  ! Description:
  ! Add this hour's plant litterfall chemical to the solid organic pools of
  ! the same components, complexes and layers that receive the litter C, and
  ! accumulate the chemical removed off site.
  implicit none
  integer, intent(in) :: NY,NX   !grid row and column indices, [-]

  character(len=*), parameter :: subname='ApplyPlantChemLitterfall'

  call PrintInfo('beg '//subname)
  associate(                                     &
    LitrfallChem      => LitrfallChem_vr       , & !input  :plant chemical in litterfall, (chem,component,complex,layer 0:JZ,row,column), [g d-2 h-1]
    ChemRemov         => ChemRemov_col         , & !input  :chemical removed off site this step, (chem,row,column), [g d-2 h-1]
    SolidOMChem       => SolidOMChem_vr        , & !inoput :chemical bound in solid organic matter, (chem,component,complex,layer 0:JZ,row,column), [g d-2]
    ChemRemovCum      => ChemRemovCum_col        & !inoput :cumulative chemical removed off site, (chem,row,column), [g d-2]
  )
  SolidOMChem(:,:,:,0:JZ,NY,NX) = SolidOMChem(:,:,:,0:JZ,NY,NX)+LitrfallChem(:,:,:,0:JZ,NY,NX)
  ChemRemovCum(:,NY,NX)         = ChemRemovCum(:,NY,NX)+ChemRemov(:,NY,NX)
  end associate
  call PrintInfo('end '//subname)
  end subroutine ApplyPlantChemLitterfall
!------------------------------------------------------------------------------------------
  subroutine PlantChemInventory(NY,NX,ChemInv)
  ! Description:
  ! Sum each chemical over dissolved and precipitated pools (soil layers and
  ! surface litter water), organic
  ! pools (solid and dissolved, including the surface litter layer), root
  ! nonstructural and structural pools, and shoot nonstructural and organ
  ! pools of all plant slots in a grid cell.
  implicit none
  integer, intent(in)   :: NY,NX         !grid row and column indices, [-]
  real(r8), intent(out) :: ChemInv(:)    !chemical inventory, (chem), [g d-2]

  character(len=*), parameter :: subname='PlantChemInventory'
  integer :: ic

  call PrintInfo('beg '//subname)
  associate(                                     &
    SoilChemDisol     => SoilChemDisol_vr      , & !input  :dissolved chemical, (chem,layer 0:JZ,row,column), [g d-2]
    SoilChemPrecip    => SoilChemPrecip_vr     , & !input  :precipitated chemical, (chem,layer 0:JZ,row,column), [g d-2]
    RootChemNonst     => RootChemNonst_rpvr    , & !input  :root nonstructural chemical, (chem,root type,layer,PFT,row,column), [g d-2]
    RootChemStrut     => RootChemStrut_rpvr    , & !input  :root structural chemical, (chem,root type,layer,PFT,row,column), [g d-2]
    RootChemNodul     => RootChemNodul_pvr     , & !input  :root nodule structural chemical, (chem,layer,PFT,row,column), [g d-2]
    ShootChem         => ShootChem_pft         , & !input  :shoot nonstructural chemical, (chem,PFT,row,column), [g d-2]
    ShootChemOrg      => ShootChemOrg_pft      , & !input  :shoot organ chemical, (chem,organ class,PFT,row,column), [g d-2]
    SolidOMChem       => SolidOMChem_vr        , & !input  :chemical bound in solid organic matter, (chem,component,complex,layer 0:JZ,row,column), [g d-2]
    DOMChem           => DOMChem_vr              & !input  :chemical in dissolved and sorbed organic matter, (chem,layer 0:JZ,row,column), [g d-2]
  )
  DO ic=1,NumPlantChems
    ChemInv(ic)=sum(SoilChemDisol(ic,0:JZ,NY,NX))+sum(SoilChemPrecip(ic,0:JZ,NY,NX)) &
      +sum(SolidOMChem(ic,:,:,0:JZ,NY,NX))+sum(DOMChem(ic,0:JZ,NY,NX)) &
      +sum(RootChemNonst(ic,:,1:JZ,1:JP,NY,NX))+sum(RootChemStrut(ic,:,1:JZ,1:JP,NY,NX)) &
      +sum(RootChemNodul(ic,1:JZ,1:JP,NY,NX)) &
      +sum(ShootChem(ic,1:JP,NY,NX))+sum(ShootChemOrg(ic,:,1:JP,NY,NX))
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine PlantChemInventory
!------------------------------------------------------------------------------------------
  subroutine CheckPlantChemBalance(NY,NX,ChemInvBeg)
  ! Description:
  ! Stop if a chemical's soil plus plant inventory changed across the plant
  ! chemistry step by more than its off-site removal, the step's only sink.
  implicit none
  integer, intent(in)  :: NY,NX          !grid row and column indices, [-]
  real(r8), intent(in) :: ChemInvBeg(:)  !inventory before the step, (chem), [g d-2]

  character(len=*), parameter :: subname='CheckPlantChemBalance'
  real(r8) :: ChemInvEnd(NumPlantChems)  !inventory after the step, (chem), [g d-2]
  integer  :: ic

  call PrintInfo('beg '//subname)
  call PlantChemInventory(NY,NX,ChemInvEnd)
  DO ic=1,NumPlantChems
    IF(abs(ChemInvEnd(ic)+ChemRemov_col(ic,NY,NX)-ChemInvBeg(ic)).GT.RelTolChemBal*max(abs(ChemInvBeg(ic)),tiny(1._r8)))THEN
      write(iulog,*)'plant chemical balance error: ',trim(PlantChemName(ic)),' NY,NX ',NY,NX, &
        ' begin ',ChemInvBeg(ic),' end ',ChemInvEnd(ic),' removed ',ChemRemov_col(ic,NY,NX)
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    ENDIF
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine CheckPlantChemBalance
!------------------------------------------------------------------------------------------
  subroutine ColumnChemLossCum(NY,NX,ChemLossCum)
  ! Description:
  ! Cumulative chemical lost from a column since the run began: off-site
  ! removal plus dissolved organic and inorganic chemical leaving the domain,
  ! minus the net gain by erosion (which is negative when the column loses
  ! sediment).
  implicit none
  integer, intent(in)   :: NY,NX            !grid row and column indices, [-]
  real(r8), intent(out) :: ChemLossCum(:)   !cumulative chemical lost, (chem), [g d-2]

  character(len=*), parameter :: subname='ColumnChemLossCum'

  call PrintInfo('beg '//subname)
  associate(                                     &
    ChemRemovCum      => ChemRemovCum_col      , & !input  :cumulative chemical removed off site, (chem,row,column), [g d-2]
    DOMChemLossCum    => DOMChemLossCum_col    , & !input  :cumulative dissolved organic chemical carried out of the domain, (chem,row,column), [g d-2]
    DisolChemLossCum  => DisolChemLossCum_col  , & !input  :cumulative dissolved inorganic chemical carried out of the domain, (chem,row,column), [g d-2]
    SoilChemErosCum   => SoilChemErosCum_col     & !input  :cumulative net chemical gained by erosion (<0 loss), (chem,row,column), [g d-2]
  )
  ChemLossCum(1:NumPlantChems)=ChemRemovCum(:,NY,NX)+DOMChemLossCum(:,NY,NX)+DisolChemLossCum(:,NY,NX) &
    -SoilChemErosCum(:,NY,NX)
  end associate
  call PrintInfo('end '//subname)
  end subroutine ColumnChemLossCum
!------------------------------------------------------------------------------------------
  subroutine BeginColumnChemBalance(NHW,NHE,NVN,NVS)
  ! Description:
  ! Record each column's chemical inventory and cumulative losses at the
  ! start of the hourly model step.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='BeginColumnChemBalance'
  integer :: NY,NX

  call PrintInfo('beg '//subname)
  associate(                                       &
    ChemInvHourBeg    => ChemInvHourBeg_col      , & !output :chemical inventory at the start of the hour, (chem,row,column), [g d-2]
    ChemLossCumHourBeg=> ChemLossCumHourBeg_col    & !output :cumulative chemical lost at the start of the hour, (chem,row,column), [g d-2]
  )
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      call PlantChemInventory(NY,NX,ChemInvHourBeg(:,NY,NX))
      call ColumnChemLossCum(NY,NX,ChemLossCumHourBeg(:,NY,NX))
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine BeginColumnChemBalance
!------------------------------------------------------------------------------------------
  subroutine CheckColumnChemBalance(I,J,NHW,NHE,NVN,NVS)
  ! Description:
  ! Stop if, over the hourly model step, a column's chemical inventory
  ! changed by other than its net lateral gain of dissolved chemical minus
  ! the increase of its cumulative losses. The tolerance is relative
  ! to the largest of the inventories and the cumulative losses.
  implicit none
  integer, intent(in) :: I,J               !day of year and hour of day, [-]
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='CheckColumnChemBalance'
  integer  :: NY,NX,ic
  real(r8) :: ChemInvEnd(NumPlantChems)    !chemical inventory at the end of the hour, (chem), [g d-2]
  real(r8) :: ChemLossCum(NumPlantChems)   !cumulative chemical lost at the end of the hour, (chem), [g d-2]
  real(r8) :: ChemErr                      !inventory change not explained by gains and losses, [g d-2]
  real(r8) :: ChemScale                    !magnitude for the relative tolerance, [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                       &
    ChemInvHourBeg    => ChemInvHourBeg_col      , & !input  :chemical inventory at the start of the hour, (chem,row,column), [g d-2]
    ChemLossCumHourBeg=> ChemLossCumHourBeg_col  , & !input  :cumulative chemical lost at the start of the hour, (chem,row,column), [g d-2]
    ChemLatGain       => ChemLatGain_col           & !input  :net dissolved chemical gained from neighbour columns this hour, (chem,row,column), [g d-2 h-1]
  )
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      call PlantChemInventory(NY,NX,ChemInvEnd)
      call ColumnChemLossCum(NY,NX,ChemLossCum)
      DO ic=1,NumPlantChems
        ChemErr=ChemInvEnd(ic)-ChemInvHourBeg(ic,NY,NX)-ChemLatGain(ic,NY,NX) &
          +(ChemLossCum(ic)-ChemLossCumHourBeg(ic,NY,NX))
        ChemScale=max(abs(ChemInvHourBeg(ic,NY,NX)),abs(ChemInvEnd(ic)),abs(ChemLossCum(ic)),tiny(1._r8))
        IF(abs(ChemErr).GT.RelTolChemBal*ChemScale)THEN
          write(iulog,*)'hourly column plant chemical balance error: ',trim(PlantChemName(ic)), &
            ' NY,NX ',NY,NX,' day ',I,' hour ',J
          write(iulog,*)'  inventory begin ',ChemInvHourBeg(ic,NY,NX),' end ',ChemInvEnd(ic)
          write(iulog,*)'  lateral gain ',ChemLatGain(ic,NY,NX), &
            ' loss increase ',ChemLossCum(ic)-ChemLossCumHourBeg(ic,NY,NX),' error ',ChemErr
          call endrun('stopped in '//trim(mod_filename), __LINE__)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine CheckColumnChemBalance
end module SoilPlantChemMod
