module PlantChemDataType
  ! Description:
  ! Grid-cell state and hourly fluxes of passively absorbed plant chemicals
  ! (other than C, N and P): dissolved and precipitated pools in soil layers,
  ! root nonstructural pools, shoot pools, the root uptake and xylem fluxes
  ! of the current hour, and the erosion fluxes of sediment-bound chemical
  ! with their cumulative net per column. The leading dimension indexes the chemicals
  ! defined in PlantChemConfigMod; it has zero extent when none are simulated.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use GridConsts,         only: JZ, JP, JY, JX, JV, JH
  use PlantChemConfigMod, only: NumPlantChems
  implicit none
  public
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  real(r8), target, allocatable :: SoilChemDisol_vr(:,:,:,:)        !dissolved chemical in soil micropore water, (chem,layer,row,column), [g d-2]
  real(r8), target, allocatable :: SoilChemPrecip_vr(:,:,:,:)       !precipitated chemical in soil, (chem,layer,row,column), [g d-2]
  real(r8), target, allocatable :: RootChemUptk_vr(:,:,:,:)         !root uptake summed over plants, (chem,layer,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: RootChemNonst_rpvr(:,:,:,:,:,:)  !root/mycorrhizal nonstructural chemical, (chem,root type,layer,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: ShootChem_pft(:,:,:,:)           !shoot chemical, (chem,PFT,row,column), [g d-2]
  real(r8), target, allocatable :: ShootChemXylem_pft(:,:,:,:)      !root-to-shoot xylem transport, (chem,PFT,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemPrecip_Eros_2D(:,:,:,:,:) !precipitated chemical carried by eroded sediment, (chem,direction,face,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemPrecip_TER_col(:,:,:)    !net precipitated chemical gained by erosion in the surface layer (<0 loss), (chem,row,column), [g d-2 h-1]
  real(r8), target, allocatable :: SoilChemErosCum_col(:,:,:)       !cumulative net chemical gained by erosion since the run began (<0 loss), (chem,row,column), [g d-2]

  public :: InitPlantChemData, DestructPlantChemData
contains
!------------------------------------------------------------------------------------------
  subroutine InitPlantChemData(jroots)
  ! Description:
  ! Allocate and zero plant chemical state and flux arrays.
  implicit none
  integer, intent(in) :: jroots   !number of root/mycorrhizal types, [-]

  allocate(SoilChemDisol_vr(NumPlantChems,JZ,JY,JX));   SoilChemDisol_vr=0._r8
  allocate(SoilChemPrecip_vr(NumPlantChems,JZ,JY,JX));  SoilChemPrecip_vr=0._r8
  allocate(RootChemUptk_vr(NumPlantChems,JZ,JY,JX));    RootChemUptk_vr=0._r8
  allocate(RootChemNonst_rpvr(NumPlantChems,jroots,JZ,JP,JY,JX)); RootChemNonst_rpvr=0._r8
  allocate(ShootChem_pft(NumPlantChems,JP,JY,JX));      ShootChem_pft=0._r8
  allocate(ShootChemXylem_pft(NumPlantChems,JP,JY,JX)); ShootChemXylem_pft=0._r8
  allocate(SoilChemPrecip_Eros_2D(NumPlantChems,2,2,JV,JH)); SoilChemPrecip_Eros_2D=0._r8
  allocate(SoilChemPrecip_TER_col(NumPlantChems,JY,JX)); SoilChemPrecip_TER_col=0._r8
  allocate(SoilChemErosCum_col(NumPlantChems,JY,JX));    SoilChemErosCum_col=0._r8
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
  if(allocated(ShootChem_pft))deallocate(ShootChem_pft)
  if(allocated(ShootChemXylem_pft))deallocate(ShootChemXylem_pft)
  if(allocated(SoilChemPrecip_Eros_2D))deallocate(SoilChemPrecip_Eros_2D)
  if(allocated(SoilChemPrecip_TER_col))deallocate(SoilChemPrecip_TER_col)
  if(allocated(SoilChemErosCum_col))deallocate(SoilChemErosCum_col)
  end subroutine DestructPlantChemData
end module PlantChemDataType
