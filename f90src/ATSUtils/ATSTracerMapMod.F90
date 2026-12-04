module ATSTracerMapMod
!
! Maps ATS transport component indices to EcoSIM TracerIDMod species
! indices. The canonical order defined here MUST match the
! "component names" array in the ATS transport XML.
!
! Also provides bidirectional conversion subroutines:
!   UnpackMoleFracToEcoSIM  — ATS mole fractions  -> EcoSIM concentrations
!   PackSourceFromEcoSIM    — EcoSIM source/sinks  -> ATS source terms
!   SetPHFromATS            — pH of the ATS cells     -> PH_vr
!
  use data_kind_mod, only : r8 => DAT_KIND_R8
  use TracerIDMod
  implicit none
  private

  character(len=*), parameter :: mod_filename = __FILE__

  integer, parameter, public :: PHASE_GAS = 1, PHASE_SOLUTE = 2, PHASE_DOM = 3

  type, public :: tracer_map_entry
    integer  :: ats_index       ! 0-based index in a_MFrac
    integer  :: ecosim_index    ! TracerIDMod index (idg_* or ids_*)
    integer  :: phase           ! PHASE_GAS, PHASE_SOLUTE, or PHASE_DOM
    real(r8) :: mol_weight      ! g/mol
    character(len=16) :: name
  end type

  integer, public :: n_mapped_species = 0
  type(tracer_map_entry), allocatable, public :: species_map(:)

  public :: InitSpeciesMap
  public :: UnpackMoleFracToEcoSIM
  public :: PackSourceFromEcoSIM
  public :: SetPHFromATS
  public :: SetGasPhaseFromDissolved

contains

  subroutine InitSpeciesMap(num_components)
    implicit none
    integer, intent(in) :: num_components
    integer :: k

    if (allocated(species_map)) deallocate(species_map)
    allocate(species_map(num_components))
    k = 0

    ! Canonical order — must match XML "component names"
    ! Gases first (8 species)
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_CO2, PHASE_GAS, 44.01_r8,  'CO2')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_CH4, PHASE_GAS, 16.04_r8,  'CH4')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_O2,  PHASE_GAS, 32.00_r8,  'O2')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_N2,  PHASE_GAS, 28.01_r8,  'N2')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_N2O, PHASE_GAS, 44.01_r8,  'N2O')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_H2,  PHASE_GAS,  2.016_r8, 'H2')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_AR,  PHASE_GAS, 39.95_r8,  'Ar')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idg_NH3, PHASE_GAS, 17.03_r8,  'NH3')
    endif

    ! Nutrients (if num_components > 8)
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, ids_NH4,  PHASE_SOLUTE, 18.04_r8, 'NH4')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, ids_NO3,  PHASE_SOLUTE, 62.00_r8, 'NO3')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, ids_NO2,  PHASE_SOLUTE, 46.01_r8, 'NO2')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, ids_H1PO4, PHASE_SOLUTE, 96.99_r8, 'H1PO4')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, ids_H2PO4, PHASE_SOLUTE, 97.99_r8, 'H2PO4')
    endif

    ! DOM pools (if num_components > 13)
    ! ecosim_index here is an idom_* index (separate namespace from ids_*)
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idom_DOC,     PHASE_DOM, 12.011_r8, 'DOC')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idom_DON,     PHASE_DOM, 14.007_r8, 'DON')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idom_DOP,     PHASE_DOM, 30.974_r8, 'DOP')
    endif
    if (num_components > k) then; k=k+1
      species_map(k) = tracer_map_entry(k-1, idom_acetate, PHASE_DOM, 59.044_r8, 'acetate')
    endif

    n_mapped_species = k

    write(*,*) '(ATSTracerMapMod) Initialized species map with ', n_mapped_species, ' species'
    do k = 1, n_mapped_species
      write(*,'(A,I3,A,A,A,I3,A,I2)') '  k=', k, ' ', trim(species_map(k)%name), &
        ' ecosim_id=', species_map(k)%ecosim_index, ' phase=', species_map(k)%phase
    enddo
  end subroutine InitSpeciesMap


  subroutine UnpackMoleFracToEcoSIM(NYS)
  !
  ! Convert ATS mole fractions [mol/mol] in a_MFrac to EcoSIM
  ! concentration arrays [g m⁻³] and mass arrays [g d⁻²].
  !
  ! a_MFrac(L,NY,k) * a_LDENS(L,NY) gives mol/m³ of liquid;
  ! multiply by mol_weight to get g/m³.
  !
    use SharedDataMod,        only : a_MFrac, a_LDENS, a_NU, a_NL
    use SoilBGCDataType,      only : trcg_gascl_vr, trcg_gasml_vr, &
                                     trc_solcl_vr, trcs_solml_vr
    use SoilWaterDataType,    only : VLWatMicP_vr
    use SoilPropertyDataType, only : VGeomLayer_vr
    use SOMDataType,          only : DOM_MicP_vr, CDOM_vr
    implicit none
    integer, intent(in) :: NYS

    integer  :: NY, L, k, eid, NX
    real(r8) :: conc_g_m3

    NX = 1
    do NY = 1, NYS
      do L = a_NU(NY), a_NL(NY)
        do k = 1, n_mapped_species
          eid = species_map(k)%ecosim_index
          ! mol/mol * mol/m³ * g/mol = g/m³
          conc_g_m3 = a_MFrac(L,NY,species_map(k)%ats_index+1) &
                    * a_LDENS(L,NY) * species_map(k)%mol_weight
          
          if (species_map(k)%phase == PHASE_GAS) then
            ! the gas phase follows from the dissolved concentration (SetGasPhaseFromDissolved, once the solubility is known)
            ! ATS passes dissolved concentrations; populate solml so GetChemicalConcsInSoil
            ! can compute trc_solcl_vr correctly (gas mass alone is zeroed in saturated soil)
            trcs_solml_vr(eid, L, NY, NX) = conc_g_m3 * VLWatMicP_vr(L, NY, NX)
          else if (species_map(k)%phase == PHASE_SOLUTE) then
            trc_solcl_vr(eid, L, NY, NX)  = conc_g_m3
            trcs_solml_vr(eid, L, NY, NX) = conc_g_m3 * VLWatMicP_vr(L,NY,NX)
          else  ! PHASE_DOM: eid is an idom_* index, routes to separate DOM arrays
            ! ATS carries one pool per element: the total over the complexity classes, as PackSourceFromEcoSIM sends the sum of
            ! their net production. The classes are rescaled to that total.
            call SetDOMFromATS(eid, L, NY, NX, conc_g_m3 * VLWatMicP_vr(L, NY, NX), VLWatMicP_vr(L, NY, NX))
          endif
        enddo
      enddo
    enddo
  end subroutine UnpackMoleFracToEcoSIM


  subroutine SetDOMFromATS(eid, L, NY, NX, total_new, vol)
  !
  ! The dissolved organic pool `eid` (an idom_* index: DOC, DON, DOP, acetate) of layer L as ATS transports it is the total over the
  ! complexity classes of EcoSIM (the standalone's DOC_vr is that total as well). Overwriting one class with the total (as was done
  ! with class 1) while PackSourceFromEcoSIM returns the net production of all classes added the other classes' consumption to
  ! class 1, drove it negative (the transport solver floors it at zero and creates the mass) and left the other classes untouched.
  ! Here every class is scaled by the same factor so that their sum is the amount ATS holds, keeping the shares of the classes;
  ! where EcoSIM holds none, the amount goes to the class with the most solid organic carbon, the class that will produce it.
  !   total_new  amount ATS holds in the layer [g]; vol  water volume of the layer [m3]
  !
    use SOMDataType,   only : DOM_MicP_vr, CDOM_vr, SolidOM_vr
    use ElmIDMod,      only : ielmc
    implicit none
    integer,  intent(in) :: eid, L, NY, NX
    real(r8), intent(in) :: total_new, vol

    integer  :: K, nK, Kbest
    real(r8) :: tot_old, fac, best, som

    nK      = size(DOM_MicP_vr, 2)
    tot_old = 0._r8
    do K = 1, nK
      tot_old = tot_old + max(DOM_MicP_vr(eid, K, L, NY, NX), 0._r8)
    enddo
    if (tot_old > 1.0e-10_r8) then
      fac = max(total_new, 0._r8) / tot_old
      do K = 1, nK
        DOM_MicP_vr(eid, K, L, NY, NX) = max(DOM_MicP_vr(eid, K, L, NY, NX), 0._r8) * fac
      enddo
    else
      Kbest = 1
      best  = -1._r8
      do K = 1, nK
        som = sum(SolidOM_vr(ielmc, :, K, L, NY, NX))
        if (som > best) then
          best  = som
          Kbest = K
        endif
        DOM_MicP_vr(eid, K, L, NY, NX) = 0._r8
      enddo
      DOM_MicP_vr(eid, Kbest, L, NY, NX) = max(total_new, 0._r8)
    endif
    if (vol > 0._r8) then
      do K = 1, nK
        CDOM_vr(eid, K, L, NY, NX) = DOM_MicP_vr(eid, K, L, NY, NX) / vol
      enddo
    endif
  end subroutine SetDOMFromATS


  subroutine SetGasPhaseFromDissolved(NY)
  !
  ! The gas phase of the soil layers, in equilibrium with the dissolved gas ATS transports. ATS carries gases only dissolved
  ! (there is no gas phase in its transport), so the gas concentration is the dissolved concentration over the solubility
  ! (aqueous/gas, as EcoSIM's GasSolbility_vr) and the gas mass is that over the air-filled pore volume, which is zero in a
  ! saturated layer, as in the standalone. It was the dissolved concentration itself as a gas concentration, with the mass taken
  ! over the layer volume.
  !
    use SharedDataMod,        only : a_NU, a_NL
    use SoilBGCDataType,      only : trcg_gascl_vr, trcg_gasml_vr, trc_solcl_vr
    use SoilWaterDataType,    only : VLsoiAirP_vr
    use ChemTranspDataType,   only : GasSolbility_vr
    use SoilPropertyDataType, only : VGeomLayer_vr
    use EcoSimConst,          only : AirFillPore_Min
    implicit none
    integer, intent(in) :: NY

    integer  :: L, k, eid
    real(r8) :: cgas

    do L = a_NU(NY), a_NL(NY)
      do k = 1, n_mapped_species
        if (species_map(k)%phase /= PHASE_GAS) cycle
        eid = species_map(k)%ecosim_index
        cgas = 0._r8
        if (GasSolbility_vr(eid,L,NY,1) > 1.0E-12_r8 .and. VLsoiAirP_vr(L,NY,1) > AirFillPore_Min*VGeomLayer_vr(L,NY,1)) then
          cgas = trc_solcl_vr(eid,L,NY,1)/GasSolbility_vr(eid,L,NY,1)
        endif
        trcg_gascl_vr(eid,L,NY,1) = cgas
        trcg_gasml_vr(eid,L,NY,1) = cgas*VLsoiAirP_vr(L,NY,1)
      enddo
    enddo
  end subroutine SetGasPhaseFromDissolved


  subroutine SetPHFromATS(NYS)
  !
  ! The pH of every active layer from ATS (the geochemistry engine's, or the PK's default where the engine has
  ! none) into PH_vr, which the microbial model reads (maintenance respiration factor, nitrous acid) and
  ! StarteMod uses for the start-up solute chemistry. EcoSIM's array is 0 unless a grid file fills it (the
  ! standalone does), which in the coupled model means pH 0. The litter layer (0) takes the pH of the top cell.
  !
    use SharedDataMod,   only : a_pH, a_NU, a_NL
    use SoilBGCDataType, only : PH_vr
    implicit none
    integer, intent(in) :: NYS

    integer :: NY, L, NX

    NX = 1
    do NY = 1, NYS
      do L = a_NU(NY), a_NL(NY)
        PH_vr(L, NY, NX) = a_pH(L, NY)
      enddo
      PH_vr(0, NY, NX) = a_pH(a_NU(NY), NY)
    enddo
  end subroutine SetPHFromATS


  subroutine PackSourceFromEcoSIM(NYS)
  !
  ! Convert EcoSIM microbial source/sink rates to ATS transport
  ! source terms in a_MFrac_ss_source [mol m⁻³ s⁻¹].
  !
  ! Gas uptake (trcs_RMicbUptake_vr): positive = consumption.
  !   ATS convention: positive = production. So negate.
  !   Units: [g d⁻² h⁻¹] → [mol m⁻³ s⁻¹]
  !   = (-rate / mol_weight) / Volume / 3600
  !
  ! Nutrient release (RNut_MicbRelease_vr): positive = release.
  !   ATS convention: positive = production. Same sign.
  !   Units: same conversion.
  !
    use SharedDataMod,    only : a_MFrac_ss_source, a_Volume, a_NU, a_NL
    use SoilBGCDataType,  only : trcs_RMicbUptake_vr, RNut_MicbRelease_vr, &
                                 REcoDOMProd_vr
    implicit none
    integer, intent(in) :: NYS

    integer  :: NY, L, k, eid, NX, Kcplx
    real(r8) :: rate_g, rate_mol_m3_s

    NX = 1
    do NY = 1, NYS
      do L = a_NU(NY), a_NL(NY)
        do k = 1, n_mapped_species
          eid = species_map(k)%ecosim_index

          if (species_map(k)%phase == PHASE_GAS) then
            ! idg_AR (=7) is inert: trcs_RMicbUptake_vr upper bound is idg_NH3-1=7
            if (eid <= idg_NH3-1) then
              rate_g = trcs_RMicbUptake_vr(eid, L, NY, NX)
            else
              rate_g = 0._r8
            endif
            ! Negate: EcoSIM positive=consumption, ATS positive=production
            rate_mol_m3_s = (-rate_g / species_map(k)%mol_weight) &
                          / a_Volume(L,NY) / 3600.0_r8

          else if (species_map(k)%phase == PHASE_SOLUTE) then
            rate_g = RNut_MicbRelease_vr(eid, L, NY, NX)
            ! Same sign: EcoSIM positive=release = ATS positive=production
            rate_mol_m3_s = (rate_g / species_map(k)%mol_weight) &
                          / a_Volume(L,NY) / 3600.0_r8

          else  ! PHASE_DOM: eid is an idom_* index
            ! REcoDOMProd_vr [g m-2_horiz h-1]: net plant+microbial DOM flux into soil.
            ! Sum over all complexity classes; positive = net production into DOM pool.
            rate_g = 0._r8
            do Kcplx = 1, size(REcoDOMProd_vr, 2)
              rate_g = rate_g + REcoDOMProd_vr(eid, Kcplx, L, NY, NX)
            enddo
            ! Same sign: EcoSIM positive=production = ATS positive=source
            rate_mol_m3_s = (rate_g / species_map(k)%mol_weight) &
                          / a_Volume(L,NY) / 3600.0_r8
          endif

          a_MFrac_ss_source(L, NY, species_map(k)%ats_index+1) = rate_mol_m3_s
        enddo
      enddo
    enddo
  end subroutine PackSourceFromEcoSIM

end module ATSTracerMapMod
