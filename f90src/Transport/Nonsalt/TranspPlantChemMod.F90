module TranspPlantChemMod
  ! Description:
  ! Move plant chemicals (other than C, N and P) with water during solute
  ! transport. Two pools are moved, each in proportion to a carrier:
  ! - Chemical in dissolved organic matter (DOMChem_vr) follows DOC. It is
  !   taken as spread evenly over the dissolved and sorbed DOC of a layer. The
  !   accepted DOC fluxes of every transport iteration are summed over the
  !   hour for each face: soil faces (micropore and macropore, vertical and
  !   lateral, including litter-to-soil infiltration and the domain
  !   boundaries) and surface-runoff faces of the litter layer.
  ! - Dissolved inorganic chemical (SoilChemDisol_vr) follows micropore
  !   water. It is held in micropore water (and the surface litter water of
  !   layer 0) only: water flowing in macropores, or exchanged between
  !   micropores and macropores, carries none. Its faces are those of the DOC,
  !   with the hour's micropore water fluxes; litter-to-soil infiltration
  !   (into micropores and macropores) carries litter-water chemical into the
  !   top soil layer's pool; flow from soil macropores back to the litter
  !   carries none. The precipitated pool does not move. Before
  !   the move, each layer's chemical is re-split between solution and
  !   precipitate against the water the move uses, max(gross outflow,
  !   start-of-hour water), not the end-of-hour water that the earlier
  !   partitioning saw, so outflow carries chemical at up to solubility.
  ! The hourly sums keep the two directions of each face apart: every
  ! iteration's flux of each organic complex and pore domain is added to the
  ! sum of the direction it flows in, so flows in opposite directions within
  ! the hour, or between micropores and macropores, exchange chemical instead
  ! of cancelling.
  ! After transport, each direction of a face carries chemical from its donor
  ! layer at the donor's chemical-to-carrier ratio at the start of the move.
  ! Chemical arriving during the hour moves on only in the next hour. A donor never
  ! loses more chemical than it held: when its gross carrier outflow exceeds
  ! its starting carrier, all its chemical leaves, split among its outflow
  ! faces. Advection only: there is no diffusion. Chemical leaving the domain
  ! (drainage, lateral subsurface flow and runoff across the boundary) is
  ! added to the pool's cumulative loss; chemical moving between columns is
  ! tallied per column in ChemLatGain_col. Water entering across the boundary,
  ! rain and snowmelt carry no chemical.
  ! Microbial DOC uptake deficits carried from the microbial model are paid
  ! during transport; the chemical in the DOC so removed is released to the
  ! solution of the same layer after the move, as the microbial model does
  ! for its uptake.
  use data_kind_mod,        only: r8 => DAT_KIND_R8
  use DebugToolMod,         only: PrintInfo
  use GridConsts,           only: JZ, JY, JX, JD, JV, JH
  use ElmIDMod,             only: iWestEastDirection, iNorthSouthDirection, iVerticalDirection, iFront, iBehind
  use TracerIDMod,          only: idom_doc
  use EcoSiMParDataMod,     only: micpar
  use EcoSIMSolverPar,      only: NPH
  use GridDataType,         only: NU_col, NL_col, FlowDirIndicator_col
  use SoilPropertyDataType, only: VLSoilPoreMicP_vr
  use EcoSIMCtrlDataType,   only: ZEROS2
  use SOMDataType,          only: DOM_MicP_vr, DOM_MacP_vr, SorbedOM_vr
  use SoilWaterDataType,    only: VLWatMicPM_vr, WaterFlow2MicPM_3D, QflxSurfRunoffM_2DH
  use SurfLitterDataType,   only: WatFLoLitr2SoilM_col, WatFLoLitr2MacPM_col
  use SoilFaceMappingMod,   only: SoilFaceSlot
  use TranspNoSaltDataMod,  only: DOM_MicpTranspFlxM_3D, DOM_MacpTranspFlxM_3D, DOM_FloXSurRof_flxM_2DH
  use PlantChemConfigMod,   only: NumPlantChems, PlantChemSolubility
  use PlantChemDataType,    only: DOMChem_vr, DOMChemLossCum_col, SoilChemDisol_vr, DisolChemLossCum_col, &
                                  ChemLatGain_col, SoilChemPrecip_vr
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  integer, parameter :: iCountOutflow = 1   !face pass that sums gross carrier outflow of each donor
  integer, parameter :: iMoveChem     = 2   !face pass that moves the chemical
  integer, parameter :: iPosFlow      = 1   !hourly sum of a face's flux in its positive direction
  integer, parameter :: iNegFlow      = 2   !hourly sum of a face's flux in its negative direction

  type :: ChemCarrier_type
    ! A chemical pool and the carrier (DOC or water) it moves with.
    real(r8), pointer     :: Chem(:,:,:,:)      => null() !chemical pool, (chem,layer 0:JZ,row,column), [g d-2]
    real(r8), pointer     :: LossCum(:,:,:)     => null() !cumulative chemical carried out of the domain, (chem,row,column), [g d-2]
    real(r8), allocatable :: Face_3D(:,:,:,:,:) !carrier flux through soil faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face slot 1:JD,row,column), [g or m3 d-2]
    real(r8), allocatable :: Rof_2DH(:,:,:,:,:) !carrier flux through surface-runoff faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face side,row,column), [g or m3 d-2]
    real(r8), allocatable :: Start_vr(:,:,:)    !carrier in each layer at the start of transport, (layer 0:JZ,row,column), [g or m3 d-2]
    real(r8), allocatable :: Out_vr(:,:,:)      !gross carrier leaving each layer through its faces this hour, (layer 0:JZ,row,column), [g or m3 d-2]
    real(r8), allocatable :: ChemStart_vr(:,:,:,:) !chemical at the start of the move, (chem,layer 0:JZ,row,column), [g d-2]
  end type ChemCarrier_type

  type(ChemCarrier_type) :: DOMCarrier     !dissolved organic chemical moving with DOC, [-]
  type(ChemCarrier_type) :: DisolCarrier   !dissolved inorganic chemical moving with micropore water, [-]

  real(r8), allocatable :: DOCSinkRemoved_vr(:,:,:) !microbial DOC uptake deficit removed during transport this hour, (layer 0:JZ,row,column), [gC d-2]

  public :: BeginPlantChemTransp
  public :: AccumDOMChemTranspFlx
  public :: AccumDOMChemSinkDOC
  public :: ApplyPlantChemTransp
  public :: DestructPlantChemTransp
contains
!------------------------------------------------------------------------------------------
  subroutine AllocCarrier(Carrier,Chem,LossCum)
  ! Description:
  ! Allocate the hourly work arrays of a carrier and point it to its
  ! chemical pool and cumulative domain loss.
  implicit none
  type(ChemCarrier_type), intent(inout) :: Carrier   !carrier to set up, [-]
  real(r8), target, intent(inout) :: Chem(:,0:,:,:)  !chemical pool, (chem,layer 0:JZ,row,column), [g d-2]
  real(r8), target, intent(inout) :: LossCum(:,:,:)  !cumulative domain loss, (chem,row,column), [g d-2]

  character(len=*), parameter :: subname='AllocCarrier'

  call PrintInfo('beg '//subname)
  Carrier%Chem    => Chem
  Carrier%LossCum => LossCum
  allocate(Carrier%Face_3D(2,3,JD,JV,JH))
  allocate(Carrier%Rof_2DH(2,2,2,JV,JH))
  allocate(Carrier%Start_vr(0:JZ,JY,JX))
  allocate(Carrier%Out_vr(0:JZ,JY,JX))
  allocate(Carrier%ChemStart_vr(NumPlantChems,0:JZ,JY,JX))
  call PrintInfo('end '//subname)
  end subroutine AllocCarrier
!------------------------------------------------------------------------------------------
  subroutine BeginPlantChemTransp(NHW,NHE,NVN,NVS)
  ! Description:
  ! Record each layer's dissolved plus sorbed DOC before transport and clear
  ! the hourly DOC face-flux sums and the lateral chemical exchange.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='BeginPlantChemTransp'
  integer :: NY,NX,L

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0)THEN
    IF(.not.allocated(DOCSinkRemoved_vr))THEN
      call AllocCarrier(DOMCarrier,DOMChem_vr,DOMChemLossCum_col)
      call AllocCarrier(DisolCarrier,SoilChemDisol_vr,DisolChemLossCum_col)
      allocate(DOCSinkRemoved_vr(0:JZ,JY,JX))
    ENDIF
    DOCSinkRemoved_vr    = 0._r8
    DOMCarrier%Face_3D   = 0._r8
    DOMCarrier%Rof_2DH   = 0._r8
    DOMCarrier%Start_vr  = 0._r8
    ChemLatGain_col      = 0._r8
    DO NX=NHW,NHE
      DO NY=NVN,NVS
        DO L=0,NL_col(NY,NX)
          DOMCarrier%Start_vr(L,NY,NX)=sum(max(0._r8,DOM_MicP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,DOM_MacP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,SorbedOM_vr(idom_doc,1:micpar%jcplx,L,NY,NX)))
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine BeginPlantChemTransp
!------------------------------------------------------------------------------------------
  subroutine AccumDOMChemTranspFlx(AcceptFrac)
  ! Description:
  ! Add the accepted share of this iteration's DOC face fluxes to the hourly
  ! sums: the flux of each organic complex and pore domain goes to the sum
  ! of the direction it flows in.
  implicit none
  real(r8), intent(in) :: AcceptFrac   !share of this iteration's DOC fluxes applied to the state, [-]

  character(len=*), parameter :: subname='AccumDOMChemTranspFlx'

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0 .AND. AcceptFrac.GT.0._r8)THEN
    DOMCarrier%Face_3D(iPosFlow,:,:,:,:)=DOMCarrier%Face_3D(iPosFlow,:,:,:,:) &
      +AcceptFrac*(sum(max(0._r8,DOM_MicpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:)),dim=1) &
      +sum(max(0._r8,DOM_MacpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:)),dim=1))
    DOMCarrier%Face_3D(iNegFlow,:,:,:,:)=DOMCarrier%Face_3D(iNegFlow,:,:,:,:) &
      +AcceptFrac*(sum(min(0._r8,DOM_MicpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:)),dim=1) &
      +sum(min(0._r8,DOM_MacpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:)),dim=1))
    DOMCarrier%Rof_2DH(iPosFlow,:,:,:,:)=DOMCarrier%Rof_2DH(iPosFlow,:,:,:,:) &
      +AcceptFrac*sum(max(0._r8,DOM_FloXSurRof_flxM_2DH(idom_doc,:,:,:,:,:)),dim=1)
    DOMCarrier%Rof_2DH(iNegFlow,:,:,:,:)=DOMCarrier%Rof_2DH(iNegFlow,:,:,:,:) &
      +AcceptFrac*sum(min(0._r8,DOM_FloXSurRof_flxM_2DH(idom_doc,:,:,:,:,:)),dim=1)
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine AccumDOMChemTranspFlx
!------------------------------------------------------------------------------------------
  subroutine AccumDOMChemSinkDOC(L,NY,NX,DOCRemoved)
  ! Description:
  ! Add DOC removed during transport to pay microbial uptake deficits.
  implicit none
  integer, intent(in)  :: L,NY,NX      !layer (0 = surface litter), row and column, [-]
  real(r8), intent(in) :: DOCRemoved   !micropore DOC removed, [gC d-2]

  character(len=*), parameter :: subname='AccumDOMChemSinkDOC'

  call PrintInfo('beg '//subname)
  IF(allocated(DOCSinkRemoved_vr) .AND. DOCRemoved.GT.0._r8)THEN
    DOCSinkRemoved_vr(L,NY,NX)=DOCSinkRemoved_vr(L,NY,NX)+DOCRemoved
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine AccumDOMChemSinkDOC
!------------------------------------------------------------------------------------------
  subroutine MineralizeSinkDOMChem(NHW,NHE,NVN,NVS)
  ! Description:
  ! Release to the solution of the same layer the dissolved organic chemical
  ! in the DOC that transport removed to pay microbial uptake deficits. The
  ! released fraction is that DOC over the layer's DOC (micropore, macropore
  ! and sorbed) before its removal.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='MineralizeSinkDOMChem'
  integer  :: NY,NX,L
  real(r8) :: DOCNow                       !layer DOC after transport, [gC d-2]
  real(r8) :: ChemMin(NumPlantChems)       !chemical released, (chem), [g d-2]

  call PrintInfo('beg '//subname)
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      DO L=0,NL_col(NY,NX)
        IF(DOCSinkRemoved_vr(L,NY,NX).GT.0._r8)THEN
          DOCNow=sum(max(0._r8,DOM_MicP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,DOM_MacP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,SorbedOM_vr(idom_doc,1:micpar%jcplx,L,NY,NX)))
          ChemMin=max(0._r8,DOMChem_vr(:,L,NY,NX))*DOCSinkRemoved_vr(L,NY,NX)/(DOCSinkRemoved_vr(L,NY,NX)+DOCNow)
          DOMChem_vr(:,L,NY,NX)       = DOMChem_vr(:,L,NY,NX)-ChemMin
          SoilChemDisol_vr(:,L,NY,NX) = SoilChemDisol_vr(:,L,NY,NX)+ChemMin
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine MineralizeSinkDOMChem
!------------------------------------------------------------------------------------------
  subroutine SumWaterFaceFluxes(NHW,NHE,NVN,NVS)
  ! Description:
  ! Sum this hour's micropore water fluxes over the transport iterations, in
  ! the face layout of the DOC fluxes, each iteration's flux to the sum of
  ! the direction it flows in, and record each layer's micropore water at
  ! the start of the hour. The top soil slot holds litter-to-soil
  ! infiltration into micropores and macropores, and micropore water
  ! returning to the litter; macropore water returning to the litter
  ! carries no chemical and is left out.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='SumWaterFaceFluxes'
  integer :: NY,NX,L

  call PrintInfo('beg '//subname)
  associate(                                             &
    WatFace_3D      => DisolCarrier%Face_3D            , & !output :micropore water flux through soil faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face slot,row,column), [m3 d-2]
    WatRof_2DH      => DisolCarrier%Rof_2DH            , & !output :water flux through surface-runoff faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face side,row,column), [m3 d-2]
    WatStart_vr     => DisolCarrier%Start_vr           , & !output :micropore water at the start of the hour, (layer 0:JZ,row,column), [m3 d-2]
    WatMicPM_3D     => WaterFlow2MicPM_3D              , & !input  :micropore water flux per iteration, (iteration,direction,face slot,row,column), [m3 d-2]
    RunoffM_2DH     => QflxSurfRunoffM_2DH             , & !input  :surface runoff per iteration, (iteration,direction,face side,row,column), [m3 d-2]
    Litr2SoilM      => WatFLoLitr2SoilM_col            , & !input  :litter-to-soil micropore water flux per iteration, (iteration,row,column), [m3 d-2]
    Litr2MacPM      => WatFLoLitr2MacPM_col            , & !input  :litter-to-macropore water flux per iteration, (iteration,row,column), [m3 d-2]
    VLWatMicPM      => VLWatMicPM_vr                     & !input  :micropore water per iteration, (iteration,layer 0:JZ,row,column), [m3 d-2]
  )
  WatFace_3D(iPosFlow,:,:,:,:) = sum(max(0._r8,WatMicPM_3D(1:NPH,:,:,:,:)),dim=1)
  WatFace_3D(iNegFlow,:,:,:,:) = sum(min(0._r8,WatMicPM_3D(1:NPH,:,:,:,:)),dim=1)
  WatRof_2DH(iPosFlow,:,:,:,:) = sum(max(0._r8,RunoffM_2DH(1:NPH,:,:,:,:)),dim=1)
  WatRof_2DH(iNegFlow,:,:,:,:) = sum(min(0._r8,RunoffM_2DH(1:NPH,:,:,:,:)),dim=1)
  WatStart_vr = 0._r8
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      WatFace_3D(iPosFlow,iVerticalDirection,NU_col(NY,NX),NY,NX)=sum(max(0._r8,Litr2SoilM(1:NPH,NY,NX))) &
        +sum(max(0._r8,Litr2MacPM(1:NPH,NY,NX)))
      WatFace_3D(iNegFlow,iVerticalDirection,NU_col(NY,NX),NY,NX)=sum(min(0._r8,Litr2SoilM(1:NPH,NY,NX)))
      DO L=0,NL_col(NY,NX)
        WatStart_vr(L,NY,NX)=max(0._r8,VLWatMicPM(1,L,NY,NX))
      ENDDO
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine SumWaterFaceFluxes
!------------------------------------------------------------------------------------------
  subroutine MoveWithCarrier(Carrier,NHW,NHE,NVN,NVS,Partition)
  ! Description:
  ! Move a carrier's chemical across all faces with this hour's carrier
  ! fluxes: first sum each donor's gross outflow, then move chemical. With
  ! Partition, the dissolved and precipitated chemical are first split
  ! against the water the move uses (see PartitionForTransp). A donor
  ! whose outflow empties it can be left with a round-off negative remainder;
  ! it is set to zero (the hourly column balance check bounds the error).
  implicit none
  type(ChemCarrier_type), intent(inout) :: Carrier   !chemical pool and its carrier, [-]
  integer, intent(in) :: NHW,NHE,NVN,NVS             !domain column and row bounds, [-]
  logical, intent(in) :: Partition                   !re-partition dissolved chemical before the move, [-]

  character(len=*), parameter :: subname='MoveWithCarrier'

  call PrintInfo('beg '//subname)
  Carrier%Out_vr       = 0._r8
  call VisitFaces(iCountOutflow,Carrier,NHW,NHE,NVN,NVS)
  IF(Partition)call PartitionForTransp(Carrier,NHW,NHE,NVN,NVS)
  Carrier%ChemStart_vr = max(0._r8,Carrier%Chem)
  call VisitFaces(iMoveChem,Carrier,NHW,NHE,NVN,NVS)
  Carrier%Chem         = max(0._r8,Carrier%Chem)
  call PrintInfo('end '//subname)
  end subroutine MoveWithCarrier
!------------------------------------------------------------------------------------------
  subroutine PartitionForTransp(Carrier,NHW,NHE,NVN,NVS)
  ! Description:
  ! Split each layer's chemical between solution and precipitate against
  ! the water the move uses, max(gross outflow, start-of-hour water), so the
  ! water leaving carries chemical at no more than solubility. Partitioning
  ! earlier in the hour used the end-of-hour water, which differs from the
  ! water that flowed. The layer total is conserved.
  implicit none
  type(ChemCarrier_type), intent(inout) :: Carrier   !dissolved chemical and micropore water carrier, [-]
  integer, intent(in) :: NHW,NHE,NVN,NVS             !domain column and row bounds, [-]

  character(len=*), parameter :: subname='PartitionForTransp'
  integer  :: NY,NX,L,ic
  real(r8) :: WatBasis       !water the move uses for the layer, [m3 d-2]
  real(r8) :: ChemTot        !dissolved plus precipitated chemical, [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                    &
    Disol      => Carrier%Chem                , & !inoput :dissolved chemical, (chem,layer 0:JZ,row,column), [g d-2]
    Out_vr     => Carrier%Out_vr              , & !input  :gross micropore water outflow of each layer this hour, (layer 0:JZ,row,column), [m3 d-2]
    Start_vr   => Carrier%Start_vr            , & !input  :micropore water at the start of the hour, (layer 0:JZ,row,column), [m3 d-2]
    Precip     => SoilChemPrecip_vr           , & !inoput :precipitated chemical, (chem,layer 0:JZ,row,column), [g d-2]
    Solubility => PlantChemSolubility           & !input  :saturation concentration in soil water, (chem), [g m-3 water]
  )
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      DO L=0,NL_col(NY,NX)
        IF(L.GT.0 .AND. L.LT.NU_col(NY,NX))CYCLE
        WatBasis=max(Out_vr(L,NY,NX),Start_vr(L,NY,NX))
        DO ic=1,NumPlantChems
          ChemTot                = Disol(ic,L,NY,NX)+Precip(ic,L,NY,NX)
          Disol(ic,L,NY,NX)      = min(ChemTot,Solubility(ic)*WatBasis)
          Precip(ic,L,NY,NX)     = ChemTot-Disol(ic,L,NY,NX)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine PartitionForTransp
!------------------------------------------------------------------------------------------
  subroutine ApplyPlantChemTransp(NHW,NHE,NVN,NVS)
  ! Description:
  ! Move dissolved organic chemical with this hour's DOC fluxes, release the
  ! chemical of DOC removed for microbial uptake deficits, then move
  ! dissolved inorganic chemical with this hour's micropore water fluxes.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='ApplyPlantChemTransp'

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0)THEN
    call MoveWithCarrier(DOMCarrier,NHW,NHE,NVN,NVS,.false.)
    call MineralizeSinkDOMChem(NHW,NHE,NVN,NVS)
    call SumWaterFaceFluxes(NHW,NHE,NVN,NVS)
    call MoveWithCarrier(DisolCarrier,NHW,NHE,NVN,NVS,.true.)
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine ApplyPlantChemTransp
!------------------------------------------------------------------------------------------
  subroutine VisitFaces(iPass,Carrier,NHW,NHE,NVN,NVS)
  ! Description:
  ! Visit every transport face once, in the face layout of the slow solute
  ! transport: litter-to-soil infiltration, soil faces owned by each layer
  ! with pore space (east, south, below, including domain boundaries;
  ! layers without pore space are skipped, as in TracerXInterGridsM), west and north
  ! boundary faces, and litter-layer surface-runoff faces.
  implicit none
  integer, intent(in) :: iPass                       !iCountOutflow or iMoveChem, [-]
  type(ChemCarrier_type), intent(inout) :: Carrier   !chemical pool and its carrier, [-]
  integer, intent(in) :: NHW,NHE,NVN,NVS             !domain column and row bounds, [-]

  character(len=*), parameter :: subname='VisitFaces'
  integer, parameter :: iOutside=-1        !layer index marking a cell outside the domain, [-]
  integer :: NY,NX,L,LL,N,N4,N5,N6
  logical :: Outside

  call PrintInfo('beg '//subname)
  associate(                              &
    Face_3D   => Carrier%Face_3D        , & !input  :carrier flux through soil faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face slot,row,column), [g or m3 d-2]
    Rof_2DH   => Carrier%Rof_2DH          & !input  :carrier flux through surface-runoff faces this hour, positive and negative parts, (iPosFlow:iNegFlow,direction,face side,row,column), [g or m3 d-2]
  )
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      ! Litter-to-soil infiltration, stored in the top soil slot.
      call MoveOnFace(iPass,Carrier,0,NY,NX,NU_col(NY,NX),NY,NX,Face_3D(:,iVerticalDirection,NU_col(NY,NX),NY,NX))

      ! Soil faces owned by each layer, as in the transport flux gathering.
      ! Layers without pore space own no faces: a vertical flux into the next
      ! active layer is stored at the receiver's slot, which the active layer
      ! above already visits.
      DO L=NU_col(NY,NX),NL_col(NY,NX)
        IF(VLSoilPoreMicP_vr(L,NY,NX).LE.ZEROS2(NY,NX))CYCLE
        DO N=FlowDirIndicator_col(NY,NX),3
          IF(N.EQ.iWestEastDirection)THEN
            N4=NX+1; N5=NY; N6=L
          ELSEIF(N.EQ.iNorthSouthDirection)THEN
            N4=NX; N5=NY+1; N6=L
          ELSE
            N4=NX; N5=NY; N6=L+1
          ENDIF
          IF(FlowDirIndicator_col(NY,NX).NE.3 .OR. N.EQ.iVerticalDirection)THEN
            DO LL=N6,NL_col(N5,N4)
              IF(VLSoilPoreMicP_vr(LL,N5,N4).GT.ZEROS2(N5,N4))THEN
                N6=LL
                exit
              ENDIF
            ENDDO
            Outside=(N.EQ.iVerticalDirection .AND. N6.GT.NL_col(NY,NX)) &
              .OR. (N.EQ.iWestEastDirection .AND. N4.GT.NHE) &
              .OR. (N.EQ.iNorthSouthDirection .AND. N5.GT.NVS)
            IF(Outside)THEN
              call MoveOnFace(iPass,Carrier,L,NY,NX,iOutside,NY,NX,Face_3D(:,N,SoilFaceSlot(N,L,N6),N5,N4))
            ELSE
              call MoveOnFace(iPass,Carrier,L,NY,NX,N6,N5,N4,Face_3D(:,N,SoilFaceSlot(N,L,N6),N5,N4))
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      ! West and north boundary faces: positive flux enters the domain.
      IF(FlowDirIndicator_col(NY,NX).LE.iWestEastDirection .AND. NX.EQ.NHW)THEN
        DO L=NU_col(NY,NX),NL_col(NY,NX)
          call MoveOnFace(iPass,Carrier,iOutside,NY,NX,L,NY,NX,Face_3D(:,iWestEastDirection,L,NY,NX))
        ENDDO
      ENDIF
      IF(FlowDirIndicator_col(NY,NX).LE.iNorthSouthDirection .AND. NY.EQ.NVN)THEN
        DO L=NU_col(NY,NX),NL_col(NY,NX)
          call MoveOnFace(iPass,Carrier,iOutside,NY,NX,L,NY,NX,Face_3D(:,iNorthSouthDirection,L,NY,NX))
        ENDDO
      ENDIF

      ! Surface runoff of the litter layer. Interior fluxes are stored at the
      ! receiving cell: iBehind from the west/north neighbour, iFront from the
      ! east/south neighbour. On the west/north boundary an iBehind flux < 0 leaves.
      IF(NX.GT.NHW)THEN
        call MoveOnFace(iPass,Carrier,0,NY,NX-1,0,NY,NX,Rof_2DH(:,iWestEastDirection,iBehind,NY,NX))
      ELSE
        call MoveOnFace(iPass,Carrier,iOutside,NY,NX,0,NY,NX,Rof_2DH(:,iWestEastDirection,iBehind,NY,NX))
      ENDIF
      IF(NY.GT.NVN)THEN
        call MoveOnFace(iPass,Carrier,0,NY-1,NX,0,NY,NX,Rof_2DH(:,iNorthSouthDirection,iBehind,NY,NX))
      ELSE
        call MoveOnFace(iPass,Carrier,iOutside,NY,NX,0,NY,NX,Rof_2DH(:,iNorthSouthDirection,iBehind,NY,NX))
      ENDIF
      IF(NX.LT.NHE)call MoveOnFace(iPass,Carrier,0,NY,NX+1,0,NY,NX,Rof_2DH(:,iWestEastDirection,iFront,NY,NX))
      IF(NY.LT.NVS)call MoveOnFace(iPass,Carrier,0,NY+1,NX,0,NY,NX,Rof_2DH(:,iNorthSouthDirection,iFront,NY,NX))
    ENDDO
  ENDDO
  ! East and south boundary runoff, stored beyond the domain edge.
  DO NY=NVN,NVS
    call MoveOnFace(iPass,Carrier,0,NY,NHE,iOutside,NY,NHE,Rof_2DH(:,iWestEastDirection,iFront,NY,NHE+1))
  ENDDO
  DO NX=NHW,NHE
    call MoveOnFace(iPass,Carrier,0,NVS,NX,iOutside,NVS,NX,Rof_2DH(:,iNorthSouthDirection,iFront,NVS+1,NX))
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine VisitFaces
!------------------------------------------------------------------------------------------
  subroutine MoveOnFace(iPass,Carrier,L1,NY1,NX1,L2,NY2,NX2,Flux)
  ! Description:
  ! Handle one face between cell 1 and cell 2, once for each direction of
  ! its hourly flux; a positive flux goes from 1 to 2. A layer index < 0
  ! marks a cell outside the domain. In the count pass the carrier leaving
  ! the donor is summed; in the move pass the donor gives chemical in the
  ! share flux/max(gross outflow, starting carrier).
  implicit none
  integer, intent(in)  :: iPass                      !iCountOutflow or iMoveChem, [-]
  type(ChemCarrier_type), intent(inout) :: Carrier   !chemical pool and its carrier, [-]
  integer, intent(in)  :: L1,NY1,NX1                 !layer, row and column of cell 1 (L1<0: outside), [-]
  integer, intent(in)  :: L2,NY2,NX2                 !layer, row and column of cell 2 (L2<0: outside), [-]
  real(r8), intent(in) :: Flux(iPosFlow:iNegFlow)    !carrier flux from cell 1 to cell 2 this hour, positive and negative parts, [g or m3 d-2]

  character(len=*), parameter :: subname='MoveOnFace'
  integer  :: iSense                     !iPosFlow or iNegFlow, [-]
  integer  :: LD,NYD,NXD,LR,NYR,NXR      !donor and receiver cell
  real(r8) :: Moved                      !carrier leaving the donor through this face, [g or m3 d-2]
  real(r8) :: Denom                      !donor carrier basis for the chemical share, [g or m3 d-2]
  real(r8) :: ChemMoved(NumPlantChems)   !chemical moved through this face, (chem), [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                    &
    Chem         => Carrier%Chem              , & !inoput :chemical pool, (chem,layer 0:JZ,row,column), [g d-2]
    LossCum      => Carrier%LossCum           , & !inoput :cumulative chemical carried out of the domain, (chem,row,column), [g d-2]
    Out_vr       => Carrier%Out_vr            , & !inoput :gross carrier outflow of each layer, (layer 0:JZ,row,column), [g or m3 d-2]
    Start_vr     => Carrier%Start_vr          , & !input  :carrier at the start of transport, (layer 0:JZ,row,column), [g or m3 d-2]
    ChemStart_vr => Carrier%ChemStart_vr      , & !input  :chemical at the start of the move, (chem,layer 0:JZ,row,column), [g d-2]
    ChemLatGain  => ChemLatGain_col             & !inoput :net chemical gained from neighbour columns by water this hour, (chem,row,column), [g d-2 h-1]
  )
  DO iSense=iPosFlow,iNegFlow
    IF(Flux(iSense).GT.0._r8)THEN
      LD=L1; NYD=NY1; NXD=NX1; LR=L2; NYR=NY2; NXR=NX2; Moved=Flux(iSense)
    ELSE
      LD=L2; NYD=NY2; NXD=NX2; LR=L1; NYR=NY1; NXR=NX1; Moved=-Flux(iSense)
    ENDIF
    IF(LD.GE.0 .AND. Moved.GT.0._r8)THEN
      IF(iPass.EQ.iCountOutflow)THEN
        Out_vr(LD,NYD,NXD)=Out_vr(LD,NYD,NXD)+Moved
      ELSE
        Denom=max(Out_vr(LD,NYD,NXD),Start_vr(LD,NYD,NXD))
        IF(Denom.GT.0._r8)THEN
          ChemMoved=ChemStart_vr(:,LD,NYD,NXD)*Moved/Denom
          Chem(:,LD,NYD,NXD)=Chem(:,LD,NYD,NXD)-ChemMoved
          IF(LR.GE.0)THEN
            Chem(:,LR,NYR,NXR)=Chem(:,LR,NYR,NXR)+ChemMoved
            IF(NYR.NE.NYD .OR. NXR.NE.NXD)THEN
              ChemLatGain(:,NYD,NXD)=ChemLatGain(:,NYD,NXD)-ChemMoved
              ChemLatGain(:,NYR,NXR)=ChemLatGain(:,NYR,NXR)+ChemMoved
            ENDIF
          ELSE
            LossCum(:,NYD,NXD)=LossCum(:,NYD,NXD)+ChemMoved
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine MoveOnFace
!------------------------------------------------------------------------------------------
  subroutine FreeCarrier(Carrier)
  ! Description:
  ! Release the hourly work arrays of a carrier.
  implicit none
  type(ChemCarrier_type), intent(inout) :: Carrier   !carrier to release, [-]

  character(len=*), parameter :: subname='FreeCarrier'

  call PrintInfo('beg '//subname)
  IF(allocated(Carrier%Face_3D))deallocate(Carrier%Face_3D)
  IF(allocated(Carrier%Rof_2DH))deallocate(Carrier%Rof_2DH)
  IF(allocated(Carrier%Start_vr))deallocate(Carrier%Start_vr)
  IF(allocated(Carrier%Out_vr))deallocate(Carrier%Out_vr)
  IF(allocated(Carrier%ChemStart_vr))deallocate(Carrier%ChemStart_vr)
  nullify(Carrier%Chem)
  nullify(Carrier%LossCum)
  call PrintInfo('end '//subname)
  end subroutine FreeCarrier
!------------------------------------------------------------------------------------------
  subroutine DestructPlantChemTransp
  ! Description:
  ! Release the hourly work arrays.
  implicit none
  character(len=*), parameter :: subname='DestructPlantChemTransp'

  call PrintInfo('beg '//subname)
  call FreeCarrier(DOMCarrier)
  call FreeCarrier(DisolCarrier)
  IF(allocated(DOCSinkRemoved_vr))deallocate(DOCSinkRemoved_vr)
  call PrintInfo('end '//subname)
  end subroutine DestructPlantChemTransp
!------------------------------------------------------------------------------------------
end module TranspPlantChemMod
