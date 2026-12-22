module PlantChemConfigMod
  ! Description:
  ! Configuration of passively absorbed plant chemicals other than C, N and P.
  ! Reads the optional &plant_chem namelist group, which defines how many
  ! chemicals are simulated and, for each, its plant-mobility group, root
  ! uptake parameter, senescence remobilization, root-mycorrhiza exchange rate
  ! (immobile group), grain entry factor (mobile group), solubility and
  ! initial soil content. With no group
  ! present the count is zero and no chemical state is simulated.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use abortutils,    only: endrun, iulog
  use fileUtil,      only: ecosim_namelist_buffer_size
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  integer, parameter, public :: MaxPlantChems = 10        !maximum number of plant chemicals, [-]

  ! plant-mobility groups
  integer, parameter, public :: ichem_immobile = 1        !assimilated into shoot organs; dropped at senescence
  integer, parameter, public :: ichem_nlike    = 2        !follows organic N pathways; remobilized at senescence
  integer, parameter, public :: ichem_mobile   = 3        !moves with phloem and transpiration only

  ! shoot organ classes holding plant chemical, beside the shoot nonstructural pool
  integer, parameter, public :: ichemorg_leaf    = 1      !leaf
  integer, parameter, public :: ichemorg_sheath  = 2      !petiole and sheath
  integer, parameter, public :: ichemorg_stalk   = 3      !stalk
  integer, parameter, public :: ichemorg_reserve = 4      !stalk reserve
  integer, parameter, public :: ichemorg_huskear = 5      !husk and ear
  integer, parameter, public :: ichemorg_grain   = 6      !grain
  integer, parameter, public :: ichemorg_stdead  = 7      !standing dead
  integer, parameter, public :: ichemorg_nodule  = 8      !canopy nodule structure
  integer, parameter, public :: NumShootChemOrgs = 8      !number of shoot organ classes, [-]

  integer, public :: NumPlantChems = 0                    !number of simulated plant chemicals, [-]
  character(len=16), public :: PlantChemName(MaxPlantChems)      !chemical name used in output, [-]
  integer, public  :: PlantChemGroup(MaxPlantChems)              !plant-mobility group, [-]
  real(r8), public :: PlantChemTSCF(MaxPlantChems)               !transpiration stream concentration factor, [-]
  real(r8), public :: PlantChemRemob(MaxPlantChems)              !fraction retained by the plant when its shoot, root or nodule structure falls as litter (N-like group only), [-]
  real(r8), public :: PlantChemMycoExch(MaxPlantChems)           !fraction of the root-mycorrhiza nonstructural concentration difference removed per hour (immobile group only), [h-1]
  real(r8), public :: PlantChemGrainFrac(MaxPlantChems)          !grain chemical to carrier ratio relative to the shoot nonstructural pool (mobile group only), [-]
  real(r8), public :: PlantChemSolubility(MaxPlantChems)         !saturation concentration in soil water, [g m-3 water]
  real(r8), public :: PlantChemSoilInit(MaxPlantChems)           !initial dissolved plus precipitated content, [g m-3 soil]

  public :: ReadPlantChemNamelist
contains
!------------------------------------------------------------------------------------------
  subroutine ReadPlantChemNamelist(nml_buffer)
  ! Description:
  ! Read and check the optional &plant_chem namelist group. An absent group
  ! leaves NumPlantChems at zero.
  implicit none
  character(len=ecosim_namelist_buffer_size), intent(in) :: nml_buffer !namelist file content, [-]
  character(len=*), parameter :: subname='ReadPlantChemNamelist'
  integer :: nml_error,ic,jc
  character(len=256) :: ioerror_msg
  integer  :: plant_chem_num
  character(len=16) :: plant_chem_name(MaxPlantChems)
  integer  :: plant_chem_group(MaxPlantChems)
  real(r8) :: plant_chem_tscf(MaxPlantChems)
  real(r8) :: plant_chem_remob(MaxPlantChems)
  real(r8) :: plant_chem_myco_exch(MaxPlantChems)
  real(r8) :: plant_chem_grain_frac(MaxPlantChems)
  real(r8) :: plant_chem_solubility(MaxPlantChems)
  real(r8) :: plant_chem_soil_init(MaxPlantChems)

  namelist /plant_chem/plant_chem_num,plant_chem_name,plant_chem_group,plant_chem_tscf, &
    plant_chem_remob,plant_chem_myco_exch,plant_chem_grain_frac,plant_chem_solubility,plant_chem_soil_init

  plant_chem_num        = 0
  plant_chem_name       = ''
  plant_chem_group      = ichem_mobile
  plant_chem_tscf       = 1._r8
  plant_chem_remob      = 0._r8
  plant_chem_myco_exch  = 0._r8
  plant_chem_grain_frac = 0._r8
  plant_chem_solubility = 1.e3_r8
  plant_chem_soil_init  = 0._r8

  read(nml_buffer, nml=plant_chem, iostat=nml_error, iomsg=ioerror_msg)
  if (nml_error > 0) then
    write(iulog,'(a,i6,1x,a)')"ERROR reading plant_chem namelist ",nml_error,trim(ioerror_msg)
    call endrun('stopped in '//trim(mod_filename), __LINE__)
  end if
  if (nml_error < 0) plant_chem_num = 0     !group absent

  if(plant_chem_num<0 .or. plant_chem_num>MaxPlantChems)then
    write(iulog,*)'plant_chem_num must be within 0 and ',MaxPlantChems,', got ',plant_chem_num
    call endrun('stopped in '//trim(mod_filename), __LINE__)
  endif

  NumPlantChems=plant_chem_num
  DO ic=1,NumPlantChems
    if(len_trim(plant_chem_name(ic))==0)write(plant_chem_name(ic),'(a,i0)')'X_',ic
    if(plant_chem_group(ic)<ichem_immobile .or. plant_chem_group(ic)>ichem_mobile)then
      write(iulog,*)'plant_chem_group must be 1 (immobile), 2 (N-like) or 3 (mobile) for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_tscf(ic)<0._r8 .or. plant_chem_tscf(ic)>1._r8)then
      write(iulog,*)'plant_chem_tscf must be within 0 and 1 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_remob(ic)<0._r8 .or. plant_chem_remob(ic)>1._r8)then
      write(iulog,*)'plant_chem_remob must be within 0 and 1 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_group(ic)/=ichem_nlike .and. plant_chem_remob(ic)>0._r8)then
      write(iulog,*)'plant_chem_remob applies only to the N-like group (2); set it to 0 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_myco_exch(ic)<0._r8 .or. plant_chem_myco_exch(ic)>1._r8)then
      write(iulog,*)'plant_chem_myco_exch must be within 0 and 1 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_group(ic)/=ichem_immobile .and. plant_chem_myco_exch(ic)>0._r8)then
      write(iulog,*)'plant_chem_myco_exch applies only to the immobile group (1); the other groups use', &
        ' the root-mycorrhizal C,N,P exchange rate; set it to 0 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_grain_frac(ic)<0._r8 .or. plant_chem_grain_frac(ic)>1._r8)then
      write(iulog,*)'plant_chem_grain_frac must be within 0 and 1 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_group(ic)/=ichem_mobile .and. plant_chem_grain_frac(ic)>0._r8)then
      write(iulog,*)'plant_chem_grain_frac applies only to the mobile group (3); the N-like group follows', &
        ' grain N and the immobile group does not enter grain; set it to 0 for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_solubility(ic)<=0._r8)then
      write(iulog,*)'plant_chem_solubility must be positive for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    if(plant_chem_soil_init(ic)<0._r8)then
      write(iulog,*)'plant_chem_soil_init must be nonnegative for ',trim(plant_chem_name(ic))
      call endrun('stopped in '//trim(mod_filename), __LINE__)
    endif
    PlantChemName(ic)       = plant_chem_name(ic)
    PlantChemGroup(ic)      = plant_chem_group(ic)
    PlantChemTSCF(ic)       = plant_chem_tscf(ic)
    PlantChemRemob(ic)      = plant_chem_remob(ic)
    PlantChemMycoExch(ic)   = plant_chem_myco_exch(ic)
    PlantChemGrainFrac(ic)  = plant_chem_grain_frac(ic)
    PlantChemSolubility(ic) = plant_chem_solubility(ic)
    PlantChemSoilInit(ic)   = plant_chem_soil_init(ic)
  ENDDO
  ! Names label history and restart variables, so they must be unique,
  ! including defaults: a user name X_2 collides with an unnamed chemical 2.
  DO ic=2,NumPlantChems
    DO jc=1,ic-1
      if(PlantChemName(ic)==PlantChemName(jc))then
        write(iulog,'(a,i0,a,i0,a)')'plant_chem_name must be unique: chemicals ',jc,' and ',ic, &
          ' are both named '//trim(PlantChemName(ic))//' (unnamed chemical n defaults to X_n)'
        call endrun('stopped in '//trim(mod_filename), __LINE__)
      endif
    ENDDO
  ENDDO
  if(NumPlantChems>0)then
    write(iulog,*)'plant chemicals: name, group, TSCF, remobilized fraction, root-mycorrhiza exchange [h-1],', &
      ' grain entry factor, solubility [g m-3 water], initial content [g m-3 soil]'
    DO ic=1,NumPlantChems
      write(iulog,'(a16,i4,6es12.4)')PlantChemName(ic),PlantChemGroup(ic),PlantChemTSCF(ic), &
        PlantChemRemob(ic),PlantChemMycoExch(ic),PlantChemGrainFrac(ic),PlantChemSolubility(ic),PlantChemSoilInit(ic)
    ENDDO
  endif
  end subroutine ReadPlantChemNamelist
end module PlantChemConfigMod
