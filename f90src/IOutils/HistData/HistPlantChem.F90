submodule (HistDataType) HistPlantChem
  ! Description:
  ! History output of plant chemicals other than C, N and P: per chemical,
  ! grid-cell totals of the soil dissolved and precipitated pools, root and
  ! shoot pools, the root uptake rate, and the cumulative net gain by erosion. Fields are named after each
  ! chemical and exist only when plant chemicals are simulated.
  use data_const_mod,     only: spval => DAT_CONST_SPVAL
  use GridConsts,         only: JZ, JP
  use GridDataType,       only: AREA_3D, NU_col
  use DebugToolMod,       only: PrintInfo
  use HistFileMod,        only: hist_addfld1d
  use PlantChemConfigMod, only: NumPlantChems, PlantChemName
  use PlantChemDataType,  only: SoilChemDisol_vr, SoilChemPrecip_vr, RootChemUptk_vr, &
                                RootChemNonst_rpvr, ShootChem_pft, SoilChemErosCum_col
  implicit none
contains

  module procedure register_hist_plant_chem
  ! Description:
  ! Allocate and register the per-chemical column history fields.
    character(len=*), parameter :: subname='register_hist_plant_chem'
    integer :: beg_col, end_col, ic
    character(len=16) :: cname
    real(r8), pointer :: data1d_ptr(:)

    call PrintInfo('beg '//subname)
    beg_col=1; end_col=bounds%ncols
    allocate(this%h2D_SoilChemDisol_col(beg_col:end_col,NumPlantChems));  this%h2D_SoilChemDisol_col=spval
    allocate(this%h2D_SoilChemPrecip_col(beg_col:end_col,NumPlantChems)); this%h2D_SoilChemPrecip_col=spval
    allocate(this%h2D_RootChem_col(beg_col:end_col,NumPlantChems));       this%h2D_RootChem_col=spval
    allocate(this%h2D_ShootChem_col(beg_col:end_col,NumPlantChems));      this%h2D_ShootChem_col=spval
    allocate(this%h2D_RootChemUptk_col(beg_col:end_col,NumPlantChems));   this%h2D_RootChemUptk_col=spval
    allocate(this%h2D_SoilChemErosCum_col(beg_col:end_col,NumPlantChems)); this%h2D_SoilChemErosCum_col=spval

    DO ic=1,NumPlantChems
      cname=PlantChemName(ic)

      data1d_ptr => this%h2D_SoilChemDisol_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='SoilChemDisol_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='dissolved '//trim(cname)//' in soil water',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_SoilChemPrecip_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='SoilChemPrecip_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='precipitated '//trim(cname)//' in soil',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_RootChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='RootChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='root nonstructural '//trim(cname),ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_ShootChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='ShootChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='shoot '//trim(cname),ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_RootChemUptk_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='RootChemUptk_'//trim(cname)//'_col',units='g m-2 h-1',avgflag='A', &
        long_name='root uptake of '//trim(cname),ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_SoilChemErosCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='SoilChemErosCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative net '//trim(cname)//' gained by erosion (<0 loss)',ptr_col=data1d_ptr)
    ENDDO
    call PrintInfo('end '//subname)
  end procedure register_hist_plant_chem

  module procedure update_hist_plant_chem
  ! Description:
  ! Fill the per-chemical column history fields for one grid cell, per m2.
    character(len=*), parameter :: subname='update_hist_plant_chem'
    integer :: ic
    real(r8) :: area

    call PrintInfo('beg '//subname)
    area=AREA_3D(3,NU_col(NY,NX),NY,NX)
    DO ic=1,NumPlantChems
      this%h2D_SoilChemDisol_col(ncol,ic)  = sum(SoilChemDisol_vr(ic,1:JZ,NY,NX))/area
      this%h2D_SoilChemPrecip_col(ncol,ic) = sum(SoilChemPrecip_vr(ic,1:JZ,NY,NX))/area
      this%h2D_RootChem_col(ncol,ic)       = sum(RootChemNonst_rpvr(ic,:,1:JZ,1:JP,NY,NX))/area
      this%h2D_ShootChem_col(ncol,ic)      = sum(ShootChem_pft(ic,1:JP,NY,NX))/area
      this%h2D_RootChemUptk_col(ncol,ic)   = sum(RootChemUptk_vr(ic,1:JZ,NY,NX))/area
      this%h2D_SoilChemErosCum_col(ncol,ic)= SoilChemErosCum_col(ic,NY,NX)/area
    ENDDO
    call PrintInfo('end '//subname)
  end procedure update_hist_plant_chem

end submodule HistPlantChem
