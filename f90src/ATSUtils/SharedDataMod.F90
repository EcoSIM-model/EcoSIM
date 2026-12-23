Module SharedDataMod
  ! Description:
  ! Hold the ATS environment, coupled fluxes, and EcoSIM surface exchange state.

  use data_kind_mod, only : r8 => DAT_KIND_R8
  use abortutils, only : destroy
  implicit none
  character(len=*), private, parameter :: mod_filename= &
  __FILE__
!figure out the grid for ATS
!  integer, intent(in) :: jzsoi            !number of soil layers
!  integer, intent(in) :: js               !number of snow layers
!  integer, intent(in) :: jzsoi            !number of soil layers
!  integer, intent(in) :: js               !number of snow layers

! temporary data holder in ecosim
  real(r8) :: atm_n2, atm_o2,atm_co2,atm_ch4,atm_N2o,atm_H2,atm_NH3
  real(r8) :: heat_capacity, pressure_at_field_capacity, pressure_at_wilting_point
  real(r8) :: wind_speed_ref_height = 3.0_r8
  real(r8) :: soil_surface_roughness = 0.001_r8
  real(r8), allocatable :: a_MFrac(:,:,:)   !molecular fraction
  real(r8), allocatable :: a_pH(:,:)        !pH of each cell from ATS (the engine's, or the PK's default) [-]
  real(r8), allocatable :: a_csand(:,:)   !sand mass fraction
  real(r8), allocatable :: a_CSILT(:,:)   !silt mass fraction
  real(r8), allocatable :: a_BKDSI(:,:)   !bulk density
  real(r8), allocatable :: a_LDENS(:,:)   !ATS liquid density (mols)
  real(r8), allocatable :: a_RDENS(:,:)   !Rock density (kg m^3)
  real(r8), allocatable :: a_CumDepz2LayBottom_vr(:,:)   !dpeth (from surfce to bottom)
  real(r8), allocatable :: a_Volume(:,:)   !volume
  real(r8), allocatable :: a_dz(:,:)      !distance between layers
  real(r8), allocatable :: a_AreaZ(:,:)   !Area normal to z axis
  real(r8), allocatable :: a_FC(:,:)      !field capacity
  real(r8), allocatable :: a_WP(:,:)      !wilting point
  real(r8), allocatable :: a_FHOL(:,:)    !macropore fraction
  real(r8), allocatable :: a_ROCK(:,:)    !mass fraction as rock
  real(r8), allocatable :: a_CORGC(:,:)   !organic carbon content, g C Mg-1 soil
  real(r8), allocatable :: a_CORGN(:,:)   !organic nitrogen content, g N Mg-1 soil
  real(r8), allocatable :: a_CORGP(:,:)   !organic phosphorus content, g P Mg-1 soil
  real(r8), allocatable :: a_PORO(:,:)    !Porosity
  ! volumetric water contents [m3 m-3] at the field capacity, wilting point and air-dry potentials, per layer: porosity times the
  ! liquid saturation of the ATS retention curve (a_FC and a_WP are other, older arrays)
  real(r8), allocatable :: a_FIELDCAP(:,:), a_WILTPT(:,:), a_AIRDRY(:,:)
  real(r8), allocatable :: a_MATP(:,:)    !Matric Pressure
  
!  real(r8), allocatable ::a_CORGR(:,:)   !organic nitrogen  content
  real(r8), allocatable :: a_ASP(:)       !Aspect, [rad] clockwise from north to the direction the ground faces (ATS convention)
  real(r8), allocatable :: a_SLOPE(:)     !Ground slope, tangent of the slope angle [-] (ATS slope magnitude)
  real(r8), allocatable :: a_ALT(:)       !Altitude
  real(r8), allocatable :: a_LAI(:,:)       !Leaf Area Index
  real(r8), allocatable :: a_SAI(:,:)       !Stem Area Index
  real(r8), allocatable :: a_VEG(:)       !Vegetation type
  real(r8), allocatable :: a_SALB(:)      !Snow Albedo
  real(r8), allocatable :: a_POND0(:) ! ATS ponded depth [m], read-only for EcoSIM
  real(r8), allocatable :: a_TSURF(:)     !ATS surface temperature [K]
  real(r8), allocatable :: a_TCOND(:,:)   !ATS thermal conductivity [MW m-1 K-1]
  real(r8), allocatable :: a_ATKA(:)
  real(r8), allocatable :: a_WC(:,:)      !Soil water content
  real(r8), allocatable :: a_WC_rev(:,:)  !Soil water content testing
  real(r8), allocatable :: a_LSAT(:,:)    !liquid saturation
  real(r8), allocatable :: a_RELPERM(:,:) !relative_permeability
  real(r8), allocatable :: a_HCOND(:,:)   !hydraulic conductivity
  real(r8), allocatable :: a_TEMP(:,:)    !temperature
  real(r8), allocatable :: a_TEMP_pad(:,:)    !temperature
  real(r8), allocatable :: a_SSES(:,:)    !subsurface energy source
  real(r8), allocatable :: a_SSWS(:,:)    !subsurface water source
  real(r8), allocatable :: a_MFrac_ss_source(:,:,:)  !subsurface mole fraction source (ncells x ncols x components)
  real(r8), allocatable :: a_AREA3(:,:)
  real(r8), allocatable :: a_AREA3_pad(:,:)
  real(r8), allocatable :: a_ET(:)           !canopy evapotranspiration
  ! outputs sent to ATS through ATSStateRegistryMod (hence target)
  real(r8), allocatable, target :: a_Transpiration(:)!canopy transpiration
  real(r8), allocatable, target :: a_EvapCan(:)      !canopy evaporation
  real(r8), allocatable, target :: a_EvapGrnd(:)     !bare ground evaporation
  real(r8), allocatable, target :: a_EvapLitr(:)     !litter evaporation
  real(r8), allocatable, target :: a_EvapSnow(:)     !water evaporation from snow
  real(r8), allocatable, target :: a_Sublim(:)       !water sublimation from snow
  real(r8), allocatable, target :: a_PlantInit(:,:)  !prescribed phenology: 1 once the plant state of the column is initialized, else 0
  ! surface litter layer outputs and ledger (per grid cell area d-2; see ATSLitterMod)
  real(r8), allocatable, target :: a_LitterC(:)         !litter carbon, all litter complexes of layer 0 [g C d-2]
  real(r8), allocatable, target :: a_LitterWaterStore(:)!litter water as liquid + ice (ice as its water) [m3 d-2]
  real(r8), allocatable, target :: a_LitterRain(:)      !precipitation (rain, melt) reaching the litter this hour [m3 d-2 h-1]
  real(r8), allocatable, target :: a_LitterDrain(:)     !litter water drained to the ATS surface this hour [m3 d-2 h-1]
  real(r8), allocatable, target :: a_LitterNetFlux(:)   !net water transfer to the litter this hour, all pathways [m3 d-2 h-1]
  real(r8), allocatable, target :: a_LitterInputC(:)    !litterfall carbon added this hour [g C d-2 h-1]
  real(r8), allocatable, target :: a_LitterRespC(:)     !litter carbon respired to CO2 this hour [g C d-2 h-1]
  real(r8), allocatable, target :: a_LitterLeachC(:)    !dissolved organic carbon leached to the top soil layer this hour [g C d-2 h-1]
  real(r8), allocatable, target :: a_LitterToSoilC(:)   !litter carbon handed to the top soil layer this hour (residue, mixing) [g C d-2 h-1]
  ! state of the litter layer carried between hours, ATS keeps it for EcoSIM (see ATSLitterMod)
  integer, parameter, public :: nLitterDOMSpecies = 4  !dissolved organic matter species (DOC, DON, DOP, acetate); checked against TracerIDMod when the registry binds
  real(r8), allocatable, target :: a_LAIPrev(:,:,:)     !prescribed leaf area index of the previous hour (num_pfts,ncol,1) [m2 m-2]; <0 before the first hour
  real(r8), allocatable, target :: a_SAIPrev(:,:,:)     !prescribed stem area index of the previous hour (num_pfts,ncol,1) [m2 m-2]; <0 before the first hour
  real(r8), allocatable, target :: a_LitterOM(:,:,:)    !organic matter of the litter layer (C,N,P x kinetic fraction x complex, ncol, 1) [g d-2]
  real(r8), allocatable, target :: a_LitterOMAct(:,:,:) !colonized (active) organic matter of the litter layer (kinetic fraction x complex, ncol, 1) [g d-2]
  real(r8), allocatable, target :: a_LitterResdu(:,:,:) !microbial residue of the litter layer (element x residue fraction x complex, ncol, 1) [g d-2]
  real(r8), allocatable, target :: a_LitterDOM(:,:,:)   !dissolved (micropore, then macropore) and sorbed organic matter of the litter layer (phase x DOM species x complex, ncol, 1) [g d-2]
  real(r8), allocatable :: a_TS(:,:)         !snow temperature (LS,L dimensions)
  real(r8), allocatable :: tairc(:)       !air temperature oC
  real(r8), allocatable :: uwind(:)       !wind speed, m/s
  real(r8), allocatable :: p_rain(:)      !precipitation, m H2O/s
  real(r8), allocatable :: p_snow(:)      !precipitation snow, m (SWE) /s
  real(r8), allocatable :: p_total(:)     !total precipitation m H20/s
  real(r8), allocatable :: sunrad(:)      !solar radiation,
  real(r8), allocatable :: swrad(:)       !shortwave radiation,
  real(r8), allocatable :: column_area(:)       !column area
  real(r8), allocatable :: vpair(:)       !vapor pressure deficit
  real(r8), allocatable :: surf_e_source(:) !surface energy source [MJ m-2 per hour]
  real(r8), allocatable :: surf_e_source_dtemperature(:) !radiation+sensible slope [MJ m-2 K-1 per hour]
  real(r8), allocatable :: surf_e_source_temperature_ref(:) !surface temperature used for the source [K]
  real(r8), allocatable :: surf_w_source(:) !surface water source
  real(r8), allocatable :: surf_snow_depth(:) !snow depth source
  real(r8), allocatable :: a_CanSnow(:,:)    !canopy snow per PFT (num_pfts x num_columns)
  !real(r8), allocatable :: a_AREA3(:)
  integer, allocatable :: a_NU(:)        !upper soil layer index
  integer, allocatable :: a_NL(:)        !lower soil layer index
  integer, allocatable :: a_NJ(:)
  integer, allocatable :: a_MaxNumRootLays_col(:)
  integer, allocatable :: a_VEG_test(:)
  integer, allocatable :: a_PFT(:,:)
  integer :: NYS, I !total number of columns
  integer :: current_day, current_year
  integer :: current_hour = 0              !hour of the day [0-23] starting at the call (from ATS)
  real(r8) :: site_latitude = 40._r8       !site latitude [degrees] (from ATS)
  real(r8) :: site_solar_noon = 12._r8     !hour of solar noon [h] (from ATS)
  ! exchange capacities of the soil, the same in every layer, in the units of EcoSIM's grid file (readimod converts them);
  ! fixed here, not PK parameters
  real(r8), parameter :: soil_aec = 2.5_r8  !anion exchange capacity [meq 100g-1]: sets the sorption of dissolved organic matter
  real(r8), parameter :: soil_cec = -1._r8  !cation exchange capacity [meq 100g-1]; <0: estimated from the organic carbon and texture, as readimod
  ! soil properties that ATS does not carry (PK parameters), in the units of EcoSIM's grid file (readimod converts them)
  real(r8) :: soil_sand = 400._r8           !sand of the mineral soil [g kg-1]
  real(r8) :: soil_silt = 400._r8           !silt of the mineral soil [g kg-1]
  real(r8) :: mean_annual_soil_T = -1._r8   !mean annual soil temperature [K]; <=0: the initial temperature of the top soil layer
  ! surface litter layer (EcoSIM layer 0), from the PK parameters (see ATSLitterMod)
  integer  :: litter_mode = 0               !0 none, 1 static litter, 2 litterfall + first-order decay, 3 litterfall + microbial decomposition
  real(r8) :: litter_carbon = 0._r8         !initial litter carbon [g C m-2]
  real(r8) :: litter_background_rate = 0.2_r8 !background foliar litterfall, fraction of the leaf carbon [yr-1]
  real(r8) :: litter_decay_rate = 0.5_r8    !first-order litter decay at 15 C without the microbial model [yr-1]
  integer :: num_pfts, num_components
  logical :: p_bool, a_bool, pheno_bool, microbe_bool
  character(len=512), public :: ecosim_pft_file_path = ""
  contains

  subroutine InitSharedData(ncells_per_col_,ncol,npft)
    use GridConsts, only : JX,JY,JZ
    use ElmIDMod,   only : NumPlantChemElms
    use EcoSIMConfig, only : jcplxc, jskenc, NumDeadMicrbCompts
    implicit none
    integer, intent(in) :: ncells_per_col_   !number of vertical layers
    integer, intent(in) :: ncol  !NUMBER of cols
    integer, intent(in) :: npft  !number of plant functional types per column
    !set # of soil layers
    !JZSOI=JZs

    JX=1;JY=ncol
    JZ = ncells_per_col_

    allocate(a_csand(ncells_per_col_,ncol))
    allocate(a_CSILT(ncells_per_col_,ncol))   !silt mass fraction
    !allocate(a_AreaZ(ncells_per_col_,ncol))   !actually need to allocate area
    !allocate(a_BKDSI(ncells_per_col_,ncol))   !bulk density
    !allocate(a_CumDepz2LayBottom_vr(ncells_per_col_,ncol))   !dpeth (from surfce to bottom)
    !allocate(a_FC(ncells_per_col_,ncol))      !field capacity
    !allocate(a_WP(ncells_per_col_,ncol))      !wilting point
    allocate(a_FHOL(ncells_per_col_,ncol))    !macropore fraction
    allocate(a_ROCK(ncells_per_col_,ncol))    !mass fraction as rock
    allocate(a_CORGC(ncells_per_col_,ncol))   !organic carbon content
    a_CORGC = 0.0_r8   !the coupler never fills it: zero means 'use the default profile' (ATSEcoSIMInitMod)
    allocate(a_CORGN(ncells_per_col_,ncol))   !organic nitrogen content
    a_CORGN = 0.0_r8   !the coupler never fills it: zero means 'use the default profile' (ATSEcoSIMInitMod)
    allocate(a_CORGP(ncells_per_col_,ncol))   !organic phosphorus content
    a_CORGP = 0.0_r8   !the coupler never fills it: zero means 'use the default profile' (ATSEcoSIMInitMod)
    !allocate(a_PORO(ncells_per_col_,ncol))
    !allocate(a_AREA3(ncells_per_col_))

    allocate(a_ET(ncol))
    allocate(a_EvapCan(ncol))
    allocate(a_Transpiration(ncol))
    allocate(a_EvapGrnd(ncol))
    allocate(a_EvapLitr(ncol))
    allocate(a_EvapSnow(ncol))
    allocate(a_Sublim(ncol))
    allocate(a_PlantInit(ncol,1)); a_PlantInit=0._r8
    a_Transpiration=0._r8; a_EvapCan=0._r8; a_EvapGrnd=0._r8
    a_EvapLitr=0._r8; a_EvapSnow=0._r8; a_Sublim=0._r8
    allocate(a_LitterC(ncol));          a_LitterC=0._r8
    allocate(a_LitterWaterStore(ncol)); a_LitterWaterStore=0._r8
    allocate(a_LitterRain(ncol));       a_LitterRain=0._r8
    allocate(a_LitterDrain(ncol));      a_LitterDrain=0._r8
    allocate(a_LitterNetFlux(ncol));    a_LitterNetFlux=0._r8
    allocate(a_LitterInputC(ncol));     a_LitterInputC=0._r8
    allocate(a_LitterRespC(ncol));      a_LitterRespC=0._r8
    allocate(a_LitterLeachC(ncol));     a_LitterLeachC=0._r8
    allocate(a_LitterToSoilC(ncol));    a_LitterToSoilC=0._r8
    allocate(a_LAIPrev(npft,ncol,1));   a_LAIPrev=-1._r8
    allocate(a_SAIPrev(npft,ncol,1));   a_SAIPrev=-1._r8
    allocate(a_LitterOM(NumPlantChemElms*jskenc*jcplxc,ncol,1)); a_LitterOM=0._r8
    allocate(a_LitterOMAct(jskenc*jcplxc,ncol,1));               a_LitterOMAct=0._r8
    allocate(a_LitterResdu(NumPlantChemElms*NumDeadMicrbCompts*jcplxc,ncol,1)); a_LitterResdu=0._r8
    allocate(a_LitterDOM(3*nLitterDOMSpecies*jcplxc,ncol,1));                  a_LitterDOM=0._r8
    allocate(a_NU(ncol))
    allocate(a_NL(ncol))
    !allocate(a_ASP(ncells_per_col_))
    allocate(a_ALT(ncells_per_col_))
    !allocate(tairc(1:ncells_per_col_))
    !allocate(uwind(1:ncells_per_col_))
    !allocate(prec(1:ncells_per_col_))
    !allocate(sunrad(1:ncells_per_col_))
    !allocate(vpair(1:ncells_per_col_))
    allocate(a_ATKA(1:ncells_per_col_))

    !allocate(a_BKDSI(ncells_per_col_, ncol))        ! bulk density
    !allocate(a_CumDepth2LayerBottom(ncells_per_col_, ncol))  ! depth (from surface to bottom)
    !allocate(a_Volume(ncells_per_col_, ncol))       ! volume
    !allocate(a_dz(ncells_per_col_, ncol))           ! distance between layers
    !allocate(a_AreaZ(ncells_per_col_, ncol))        ! area normal to z-axis
    !allocate(a_FC(ncells_per_col_, ncol))           ! field capacity
    !allocate(a_WP(ncells_per_col_, ncol))           ! wilting point
    !allocate(a_PORO(ncells_per_col_, ncol))         ! porosity
    !allocate(a_MATP(ncells_per_col_, ncol))         ! matric pressure
    !allocate(a_WC(ncells_per_col_, ncol))           ! soil water content
    !allocate(a_LSAT(ncells_per_col_, ncol))         ! liquid saturation
    !allocate(a_RELPERM(ncells_per_col_, ncol))      ! relative permeability
    !allocate(a_HCOND(ncells_per_col_, ncol))        ! hydraulic conductivity
    !allocate(a_TEMP(ncells_per_col_, ncol))         ! temperature
    !allocate(a_SSES(ncells_per_col_, ncol))         ! subsurface energy source
    !allocate(a_SSWS(ncells_per_col_, ncol))         ! subsurface water source
    !allocate(a_AREA3(ncells_per_col_, ncol))
    !allocate(a_AREA3_pad(ncells_per_col_, ncol))
    !allocate(a_TEMP_pad(ncells_per_col_, ncol))

    !allocate(a_ASP(ncells_per_col_))                ! aspect
    !allocate(tairc(ncells_per_col_))                ! air temperature
    !allocate(uwind(ncells_per_col_))                ! wind speed
    !allocate(p_rain(ncells_per_col_))               ! precipitation (rain)
    !allocate(p_snow(ncells_per_col_))               ! precipitation (snow)
    !allocate(sunrad(ncells_per_col_))               ! solar radiation
    !allocate(swrad(ncells_per_col_))                ! shortwave radiation
    !allocate(vpair(ncells_per_col_))                ! vapor pressure deficit
    !allocate(surf_e_source(ncells_per_col_))        ! surface energy source
    !allocate(surf_w_source(ncells_per_col_))        ! surface water source
    !allocate(surf_snow_depth(ncells_per_col_))        ! surface snow depth

    a_NU=1
    a_NL=ncells_per_col_
    !Set these to zero to prevent truncation errors in the summations later
    a_Transpiration=0.0
    a_EvapCan=0.0
    num_pfts=5

  end subroutine InitSharedData

!------------------------------------------------------------------------------------------

  subroutine SetGroundSlopeAspect(slope_tan, aspect_rad, slope_deg, aspect_geom_deg)
  ! Description:
  ! Convert the ground geometry ATS provides into the form EcoSIM uses for the
  ! solar geometry of the ground and the canopy. ATS gives the slope as the
  ! tangent of the slope angle and the aspect in radians clockwise from north
  ! toward the direction the ground faces. EcoSIM keeps the slope angle in degrees
  ! and the aspect as a geometric angle in degrees, counter-clockwise from east
  ! (the grid-file convention 450 - geographic aspect, wrapped to [0,360)).
  implicit none
  real(r8), intent(in)  :: slope_tan       !tangent of the slope angle, [-]
  real(r8), intent(in)  :: aspect_rad      !aspect, clockwise from north, [rad]
  real(r8), intent(out) :: slope_deg       !slope angle, [degree]
  real(r8), intent(out) :: aspect_geom_deg !geometric aspect, counter-clockwise from east, [degree]
  real(r8), parameter :: pi=3.14159265358979323846_r8
  character(len=*), parameter :: subname='SetGroundSlopeAspect'

  slope_deg       = atan(abs(slope_tan))*180._r8/pi
  aspect_geom_deg = 450._r8-aspect_rad*180._r8/pi
  aspect_geom_deg = aspect_geom_deg-360._r8*floor(aspect_geom_deg/360._r8)
  end subroutine SetGroundSlopeAspect

!------------------------------------------------------------------------------------------

  pure function ATSSurfaceArea(NY) result(area)
  ! Description:
  ! Area of the ATS surface cell of column NY, over which ATS applies the water and energy
  ! sources EcoSIM returns per unit area. EcoSIM's own column area (column_area) is the horizontal
  ! projection of that cell, so the surface area is that divided by the cosine of the slope.
  implicit none
  integer, intent(in) :: NY       !column index
  real(r8) :: area                !surface area of the ATS cell, [m2]

  area = column_area(NY)*sqrt(1._r8+a_SLOPE(NY)**2)
  end function ATSSurfaceArea

!------------------------------------------------------------------------------------------

  subroutine DestroySharedData()
  implicit none

  call destroy(a_csand)
  call destroy(a_CSILT)
  call destroy(a_BKDSI)
  call destroy(a_LDENS)
  call destroy(a_pH)
  call destroy(a_MATP)
  call destroy(a_AreaZ)
  call destroy(a_CumDepz2LayBottom_vr)
  call destroy(a_FC)
  call destroy(a_WP)
  call destroy(a_WC)
  call destroy(a_WC_rev)
  call destroy(a_FHOL)
  call destroy(a_ROCK)
  call destroy(a_CORGC)
  call destroy(a_CORGN)
  call destroy(a_CORGP)
  call destroy(a_PORO)
  call destroy(a_FIELDCAP)
  call destroy(a_WILTPT)
  call destroy(a_AIRDRY)
  call destroy(a_AREA3)
  call destroy(a_ASP)
  call destroy(a_SLOPE)
  call destroy(a_ALT)
  call destroy(tairc)
  call destroy(uwind)
  call destroy(p_rain)
  call destroy(p_snow)
  call destroy(sunrad)
  call destroy(swrad)
  call destroy(vpair)
  call destroy(a_ATKA)
  call destroy(a_AREA3_pad)
  call destroy(a_TEMP_pad)
  end subroutine DestroySharedData

end module SharedDataMod
