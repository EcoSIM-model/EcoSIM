submodule (HistDataType) HistPlantChem
  ! Description:
  ! History output of plant chemicals other than C, N and P: per chemical,
  ! grid-cell totals of the soil dissolved and precipitated pools, the
  ! inorganic pool of the surface litter layer, root and live shoot pools,
  ! grain, standing dead and nodule pools, the root uptake rate, the cumulative net gain by erosion
  ! and by water from neighbouring columns, the pools held in
  ! litter and soil organic matter, and the cumulative off-site removal and
  ! dissolved organic and inorganic loss by water. Fields are named after each
  ! chemical and exist only when plant chemicals are simulated.
  use data_const_mod,     only: spval => DAT_CONST_SPVAL
  use GridConsts,         only: JZ, JP
  use GridDataType,       only: AREA_3D, NU_col
  use DebugToolMod,       only: PrintInfo
  use HistFileMod,        only: hist_addfld1d
  use PlantChemConfigMod, only: NumPlantChems, PlantChemName, ichemorg_grain, ichemorg_stdead, ichemorg_nodule
  use PlantChemDataType,  only: SoilChemDisol_vr, SoilChemPrecip_vr, RootChemUptk_vr, &
                                RootChemNonst_rpvr, RootChemStrut_rpvr, RootChemNodul_pvr, ShootChem_pft, ShootChemOrg_pft, &
                                SoilChemErosCum_col, &
                                SolidOMChem_vr, DOMChem_vr, ChemRemovCum_col, DOMChemLossCum_col, &
                                DisolChemLossCum_col, ChemLatGainCum_col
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
    allocate(this%h2D_LitrChem_col(beg_col:end_col,NumPlantChems));       this%h2D_LitrChem_col=spval
    allocate(this%h2D_SOMChem_col(beg_col:end_col,NumPlantChems));        this%h2D_SOMChem_col=spval
    allocate(this%h2D_DOMChem_col(beg_col:end_col,NumPlantChems));        this%h2D_DOMChem_col=spval
    allocate(this%h2D_ChemRemovCum_col(beg_col:end_col,NumPlantChems));   this%h2D_ChemRemovCum_col=spval
    allocate(this%h2D_DOMChemLossCum_col(beg_col:end_col,NumPlantChems)); this%h2D_DOMChemLossCum_col=spval
    allocate(this%h2D_LitrChemInorg_col(beg_col:end_col,NumPlantChems)); this%h2D_LitrChemInorg_col=spval
    allocate(this%h2D_DisolChemLossCum_col(beg_col:end_col,NumPlantChems)); this%h2D_DisolChemLossCum_col=spval
    allocate(this%h2D_GrainChem_col(beg_col:end_col,NumPlantChems));      this%h2D_GrainChem_col=spval
    allocate(this%h2D_StandDeadChem_col(beg_col:end_col,NumPlantChems));  this%h2D_StandDeadChem_col=spval
    allocate(this%h2D_NodulChem_col(beg_col:end_col,NumPlantChems));      this%h2D_NodulChem_col=spval
    allocate(this%h2D_ChemLatGainCum_col(beg_col:end_col,NumPlantChems)); this%h2D_ChemLatGainCum_col=spval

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
        long_name='root nonstructural and structural '//trim(cname),ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_ShootChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='ShootChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='live shoot '//trim(cname)//' (nonstructural and organs)',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_RootChemUptk_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='RootChemUptk_'//trim(cname)//'_col',units='g m-2 h-1',avgflag='A', &
        long_name='root uptake of '//trim(cname),ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_SoilChemErosCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='SoilChemErosCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative net '//trim(cname)//' in precipitates and solid organic matter gained by erosion (<0 loss)', &
        ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_LitrChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='LitrChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in surface litter solid organic matter',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_SOMChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='SOMChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in soil solid organic matter',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_DOMChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='DOMChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in dissolved and sorbed organic matter of litter and soil',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_ChemRemovCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='ChemRemovCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative '//trim(cname)//' removed off site by harvest, grazing and fire',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_DOMChemLossCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='DOMChemLossCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative dissolved organic '//trim(cname)//' carried out by drainage, lateral flow and runoff',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_LitrChemInorg_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='LitrChemInorg_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name='dissolved and precipitated '//trim(cname)//' in the surface litter layer',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_DisolChemLossCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='DisolChemLossCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative dissolved inorganic '//trim(cname)//' carried out by drainage, lateral flow and runoff',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_GrainChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='GrainChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in grain',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_StandDeadChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='StandDeadChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in standing dead',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_NodulChem_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='NodulChem_'//trim(cname)//'_col',units='g m-2',avgflag='A', &
        long_name=trim(cname)//' in root and canopy nodule structure (part of RootChem and ShootChem)',ptr_col=data1d_ptr)

      data1d_ptr => this%h2D_ChemLatGainCum_col(beg_col:end_col,ic)
      call hist_addfld1d(fname='ChemLatGainCum_'//trim(cname)//'_col',units='g m-2',avgflag='I', &
        long_name='cumulative net dissolved '//trim(cname)//' gained from neighbouring columns by water (<0 loss)', &
        ptr_col=data1d_ptr)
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
      this%h2D_RootChem_col(ncol,ic)       = (sum(RootChemNonst_rpvr(ic,:,1:JZ,1:JP,NY,NX)) &
        +sum(RootChemStrut_rpvr(ic,:,1:JZ,1:JP,NY,NX))+sum(RootChemNodul_pvr(ic,1:JZ,1:JP,NY,NX)))/area
      this%h2D_ShootChem_col(ncol,ic)      = (sum(ShootChem_pft(ic,1:JP,NY,NX)) &
        +sum(ShootChemOrg_pft(ic,:,1:JP,NY,NX))-sum(ShootChemOrg_pft(ic,ichemorg_stdead,1:JP,NY,NX)))/area
      this%h2D_GrainChem_col(ncol,ic)      = sum(ShootChemOrg_pft(ic,ichemorg_grain,1:JP,NY,NX))/area
      this%h2D_StandDeadChem_col(ncol,ic)  = sum(ShootChemOrg_pft(ic,ichemorg_stdead,1:JP,NY,NX))/area
      this%h2D_NodulChem_col(ncol,ic)      = (sum(RootChemNodul_pvr(ic,1:JZ,1:JP,NY,NX)) &
        +sum(ShootChemOrg_pft(ic,ichemorg_nodule,1:JP,NY,NX)))/area
      this%h2D_RootChemUptk_col(ncol,ic)   = sum(RootChemUptk_vr(ic,1:JZ,NY,NX))/area
      this%h2D_SoilChemErosCum_col(ncol,ic)= SoilChemErosCum_col(ic,NY,NX)/area
      this%h2D_LitrChem_col(ncol,ic)       = sum(SolidOMChem_vr(ic,:,:,0,NY,NX))/area
      this%h2D_SOMChem_col(ncol,ic)        = sum(SolidOMChem_vr(ic,:,:,1:JZ,NY,NX))/area
      this%h2D_DOMChem_col(ncol,ic)        = sum(DOMChem_vr(ic,0:JZ,NY,NX))/area
      this%h2D_ChemRemovCum_col(ncol,ic)   = ChemRemovCum_col(ic,NY,NX)/area
      this%h2D_DOMChemLossCum_col(ncol,ic) = DOMChemLossCum_col(ic,NY,NX)/area
      this%h2D_LitrChemInorg_col(ncol,ic)  = (SoilChemDisol_vr(ic,0,NY,NX)+SoilChemPrecip_vr(ic,0,NY,NX))/area
      this%h2D_DisolChemLossCum_col(ncol,ic) = DisolChemLossCum_col(ic,NY,NX)/area
      this%h2D_ChemLatGainCum_col(ncol,ic) = ChemLatGainCum_col(ic,NY,NX)/area
    ENDDO
    call PrintInfo('end '//subname)
  end procedure update_hist_plant_chem

end submodule HistPlantChem
