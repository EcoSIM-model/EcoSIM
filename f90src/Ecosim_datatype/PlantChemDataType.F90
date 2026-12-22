module PlantChemDataType
  ! Description:
  ! Grid-cell state and hourly fluxes of passively absorbed plant chemicals
  ! (other than C, N and P): dissolved and precipitated pools in soil layers
  ! and in the surface litter water (layer 0),
  ! root nonstructural and structural pools, the shoot nonstructural pool
  ! and shoot organ pools (leaf, sheath, stalk, reserve, husk and ear, grain,
  ! standing dead), the root uptake and xylem fluxes
  ! of the current hour, and the erosion fluxes of sediment-bound chemical
  ! with their cumulative net per column. Organic pools hold chemical that
  ! entered soil in plant litter: bound in solid organic matter (by component,
  ! complex and layer, including the surface litter layer 0) or dissolved
  ! with DOM (per layer). Chemical removed off site by harvest, grazing, fire
  ! and residue removal is accumulated per column. The start-of-hour inventory
  ! and cumulative losses of each column are kept for the hourly column
  ! balance check. The leading dimension indexes the chemicals
  ! defined in PlantChemConfigMod; it has zero extent when none are simulated.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use GridConsts,         only: JZ, JP, JY, JX, JV, JH
  use PlantChemConfigMod, only: NumPlantChems, NumShootChemOrgs
  use EcoSIMConfig,       only: jcplx => jcplxc, jsken => jskenc
  implicit none
  public
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  real(r8), target, allocatable :: SoilChemDisol_vr(:,:,:,:)        !dissolved chemical in soil micropore water and litter water, (chem,layer 0:JZ,row,column), [g d-2]
  real(r8), target, allocatable :: SoilChemPrecip_vr(:,:,:,:)       !precipitated chemical in soil and surface litter, (chem,layer 0:JZ,row,column), [g d-2]
  real(r8), target, allocatable :: RootChemUptk_vr(:,:,:,:)         !root uptake summed over plants, (chem,layer,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: RootChemNonst_rpvr(:,:,:,:,:,:)  !root/mycorrhizal nonstructural chemical, (chem,root type,layer,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: RootChemStrut_rpvr(:,:,:,:,:,:)  !root/mycorrhizal structural chemical, (chem,root type,layer,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: RootChemNodul_pvr(:,:,:,:,:)     !root nodule structural chemical, (chem,layer,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: ShootChem_pft(:,:,:,:)           !shoot nonstructural chemical, (chem,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: ShootChemOrg_pft(:,:,:,:,:)      !shoot organ chemical, (chem,organ class,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: ShootChemXylem_pft(:,:,:,:)      !root-to-shoot xylem transport, (chem,PFT,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemPrecip_Eros_2D(:,:,:,:,:) !precipitated chemical carried by eroded sediment, (chem,direction,face,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemPrecip_TER_col(:,:,:)    !net precipitated chemical gained by erosion in the surface layer (<0 loss), (chem,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemErosCum_col(:,:,:)       !cumulative net chemical gained by erosion since the run began (<0 loss), (chem,row,column), [g d-2]
  real(r8), target, allocatable :: SolidOMChem_vr(:,:,:,:,:,:)      !chemical bound in solid organic matter, (chem,component,complex,layer 0:JZ,row,column), [g d-2]
  real(r8), target, allocatable :: DOMChem_vr(:,:,:,:)              !chemical in dissolved and sorbed organic matter, (chem,layer 0:JZ,row,column), [g d-2]
  real(r8), target, allocatable :: SolidOMChem_Eros_2D(:,:,:,:,:,:,:) !chemical in eroded solid organic matter, (chem,component,complex,direction,face,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: DOMChem_Eros_2D(:,:,:,:,:)      !chemical in sorbed DOC carried by eroded sediment, (chem,direction,face,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: DOMChem_TER_col(:,:,:)          !net chemical in sorbed DOC gained by erosion in the surface layer (<0 loss), (chem,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SolidOMChem_TER_col(:,:,:,:,:)   !net chemical in solid organic matter gained by erosion in the surface layer (<0 loss), (chem,component,complex,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: LitrfallChem_vr(:,:,:,:,:,:)     !plant chemical in litterfall summed over plants, (chem,component,complex,layer 0:JZ,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: ChemRemov_col(:,:,:)             !chemical removed off site during the current plant step, (chem,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: ChemRemovCum_col(:,:,:)          !cumulative chemical removed off site by harvest, grazing, fire and residue removal, (chem,row,column), [g d-2]
  real(r8), target, allocatable :: DOMChemLossCum_col(:,:,:)        !cumulative dissolved organic chemical carried out of the domain by water, (chem,row,column), [g d-2]
  real(r8), target, allocatable :: DisolChemLossCum_col(:,:,:)      !cumulative dissolved inorganic chemical carried out of the domain by water, (chem,row,column), [g d-2]
  real(r8), target, allocatable :: ChemLatGain_col(:,:,:)           !net dissolved (organic and inorganic) chemical gained from neighbouring columns by water this hour (<0 loss), (chem,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: ChemLatGainCum_col(:,:,:)        !cumulative net dissolved chemical gained from neighbouring columns by water since the run began (<0 loss), (chem,row,column), [g d-2]
  real(r8), target, allocatable :: ChemInvHourBeg_col(:,:,:)        !soil plus plant chemical inventory at the start of the hour, (chem,row,column), [g d-2]
  real(r8), target, allocatable :: ChemLossCumHourBeg_col(:,:,:)    !cumulative chemical lost from the column at the start of the hour, (chem,row,column), [g d-2]

  public :: InitPlantChemData, DestructPlantChemData
contains
!------------------------------------------------------------------------------------------
  subroutine InitPlantChemData(jroots)
  ! Description:
  ! Allocate and zero plant chemical state and flux arrays.
  implicit none
  integer, intent(in) :: jroots   !number of root/mycorrhizal types, [-]

  allocate(SoilChemDisol_vr(NumPlantChems,0:JZ,JY,JX)); SoilChemDisol_vr=0._r8
  allocate(SoilChemPrecip_vr(NumPlantChems,0:JZ,JY,JX)); SoilChemPrecip_vr=0._r8
  allocate(RootChemUptk_vr(NumPlantChems,JZ,JY,JX));    RootChemUptk_vr=0._r8
  allocate(RootChemNonst_rpvr(NumPlantChems,jroots,JZ,JP,JY,JX)); RootChemNonst_rpvr=0._r8
  allocate(RootChemStrut_rpvr(NumPlantChems,jroots,JZ,JP,JY,JX)); RootChemStrut_rpvr=0._r8
  allocate(RootChemNodul_pvr(NumPlantChems,JZ,JP,JY,JX)); RootChemNodul_pvr=0._r8
  allocate(ShootChem_pft(NumPlantChems,JP,JY,JX));      ShootChem_pft=0._r8
  allocate(ShootChemOrg_pft(NumPlantChems,NumShootChemOrgs,JP,JY,JX)); ShootChemOrg_pft=0._r8
  allocate(ShootChemXylem_pft(NumPlantChems,JP,JY,JX)); ShootChemXylem_pft=0._r8
  allocate(SoilChemPrecip_Eros_2D(NumPlantChems,2,2,JV,JH)); SoilChemPrecip_Eros_2D=0._r8
  allocate(SoilChemPrecip_TER_col(NumPlantChems,JY,JX)); SoilChemPrecip_TER_col=0._r8
  allocate(SoilChemErosCum_col(NumPlantChems,JY,JX));    SoilChemErosCum_col=0._r8
  allocate(SolidOMChem_vr(NumPlantChems,jsken,jcplx,0:JZ,JY,JX)); SolidOMChem_vr=0._r8
  allocate(DOMChem_vr(NumPlantChems,0:JZ,JY,JX));        DOMChem_vr=0._r8
  allocate(SolidOMChem_Eros_2D(NumPlantChems,jsken,jcplx,2,2,JV,JH)); SolidOMChem_Eros_2D=0._r8
  allocate(SolidOMChem_TER_col(NumPlantChems,jsken,jcplx,JY,JX)); SolidOMChem_TER_col=0._r8
  allocate(DOMChem_Eros_2D(NumPlantChems,2,2,JV,JH));    DOMChem_Eros_2D=0._r8
  allocate(DOMChem_TER_col(NumPlantChems,JY,JX));        DOMChem_TER_col=0._r8
  allocate(LitrfallChem_vr(NumPlantChems,jsken,jcplx,0:JZ,JY,JX)); LitrfallChem_vr=0._r8
  allocate(ChemRemov_col(NumPlantChems,JY,JX));          ChemRemov_col=0._r8
  allocate(ChemRemovCum_col(NumPlantChems,JY,JX));       ChemRemovCum_col=0._r8
  allocate(DOMChemLossCum_col(NumPlantChems,JY,JX));     DOMChemLossCum_col=0._r8
  allocate(DisolChemLossCum_col(NumPlantChems,JY,JX));   DisolChemLossCum_col=0._r8
  allocate(ChemLatGain_col(NumPlantChems,JY,JX));        ChemLatGain_col=0._r8
  allocate(ChemLatGainCum_col(NumPlantChems,JY,JX));     ChemLatGainCum_col=0._r8
  allocate(ChemInvHourBeg_col(NumPlantChems,JY,JX));     ChemInvHourBeg_col=0._r8
  allocate(ChemLossCumHourBeg_col(NumPlantChems,JY,JX)); ChemLossCumHourBeg_col=0._r8
  end subroutine InitPlantChemData
!------------------------------------------------------------------------------------------
  subroutine DestructPlantChemData
  ! Description:
  ! Release plant chemical state and flux arrays.
  implicit none

  if(allocated(SoilChemDisol_vr))deallocate(SoilChemDisol_vr)
  if(allocated(SoilChemPrecip_vr))deallocate(SoilChemPrecip_vr)
  if(allocated(RootChemUptk_vr))deallocate(RootChemUptk_vr)
  if(allocated(RootChemNonst_rpvr))deallocate(RootChemNonst_rpvr)
  if(allocated(RootChemStrut_rpvr))deallocate(RootChemStrut_rpvr)
  if(allocated(RootChemNodul_pvr))deallocate(RootChemNodul_pvr)
  if(allocated(ShootChem_pft))deallocate(ShootChem_pft)
  if(allocated(ShootChemOrg_pft))deallocate(ShootChemOrg_pft)
  if(allocated(ShootChemXylem_pft))deallocate(ShootChemXylem_pft)
  if(allocated(SoilChemPrecip_Eros_2D))deallocate(SoilChemPrecip_Eros_2D)
  if(allocated(SoilChemPrecip_TER_col))deallocate(SoilChemPrecip_TER_col)
  if(allocated(SoilChemErosCum_col))deallocate(SoilChemErosCum_col)
  if(allocated(SolidOMChem_vr))deallocate(SolidOMChem_vr)
  if(allocated(DOMChem_vr))deallocate(DOMChem_vr)
  if(allocated(SolidOMChem_Eros_2D))deallocate(SolidOMChem_Eros_2D)
  if(allocated(SolidOMChem_TER_col))deallocate(SolidOMChem_TER_col)
  if(allocated(DOMChem_Eros_2D))deallocate(DOMChem_Eros_2D)
  if(allocated(DOMChem_TER_col))deallocate(DOMChem_TER_col)
  if(allocated(LitrfallChem_vr))deallocate(LitrfallChem_vr)
  if(allocated(ChemRemov_col))deallocate(ChemRemov_col)
  if(allocated(ChemRemovCum_col))deallocate(ChemRemovCum_col)
  if(allocated(DOMChemLossCum_col))deallocate(DOMChemLossCum_col)
  if(allocated(DisolChemLossCum_col))deallocate(DisolChemLossCum_col)
  if(allocated(ChemLatGain_col))deallocate(ChemLatGain_col)
  if(allocated(ChemLatGainCum_col))deallocate(ChemLatGainCum_col)
  if(allocated(ChemInvHourBeg_col))deallocate(ChemInvHourBeg_col)
  if(allocated(ChemLossCumHourBeg_col))deallocate(ChemLossCumHourBeg_col)
  end subroutine DestructPlantChemData
end module PlantChemDataType
