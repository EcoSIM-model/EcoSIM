module TranspDOMChemMod
  ! Description:
  ! Move the plant chemical held in dissolved organic matter (DOMChem_vr)
  ! with the DOC carried by water during solute transport.
  ! The chemical is taken as spread evenly over the dissolved and sorbed DOC
  ! of a layer. During transport the accepted DOC fluxes of every iteration
  ! are summed over the hour for each face: soil faces (micropore plus
  ! macropore, vertical and lateral, including litter-to-soil infiltration
  ! and the domain boundaries) and surface-runoff faces of the litter layer.
  ! After transport, each face carries chemical from its donor layer at the
  ! donor's chemical-to-DOC ratio at the start of the hour. A donor never
  ! loses more chemical than it held: when its gross DOC outflow exceeds its
  ! starting DOC, all its chemical leaves, split among its outflow faces.
  ! Chemical leaving the domain (drainage, lateral subsurface flow and
  ! runoff across the boundary) is added to DOMChemLossCum_col; chemical
  ! moving between columns is tallied per column in DOMChemLatGain_col. Water
  ! entering across the boundary carries no chemical, as it carries no DOC.
  ! Microbial DOC uptake deficits carried from the microbial model are paid
  ! during transport; the chemical in the DOC so removed is released to the
  ! soil solution after the move, as the microbial model does for its uptake.
  use data_kind_mod,        only: r8 => DAT_KIND_R8
  use DebugToolMod,         only: PrintInfo
  use GridConsts,           only: JZ, JY, JX, JD, JV, JH
  use ElmIDMod,             only: iWestEastDirection, iNorthSouthDirection, iVerticalDirection, iFront, iBehind
  use TracerIDMod,          only: idom_doc
  use EcoSiMParDataMod,     only: micpar
  use GridDataType,         only: NU_col, NL_col, FlowDirIndicator_col
  use SoilPropertyDataType, only: VLSoilPoreMicP_vr
  use EcoSIMCtrlDataType,   only: ZEROS2
  use SOMDataType,          only: DOM_MicP_vr, DOM_MacP_vr, SorbedOM_vr
  use SoilFaceMappingMod,   only: SoilFaceSlot
  use TranspNoSaltDataMod,  only: DOM_MicpTranspFlxM_3D, DOM_MacpTranspFlxM_3D, DOM_FloXSurRof_flxM_2DH
  use PlantChemConfigMod,   only: NumPlantChems
  use PlantChemDataType,    only: DOMChem_vr, DOMChemLossCum_col, DOMChemLatGain_col, SoilChemDisol_vr
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  integer, parameter :: iCountOutflow = 1   !face pass that sums gross DOC outflow of each donor
  integer, parameter :: iMoveChem     = 2   !face pass that moves the chemical

  real(r8), allocatable :: DOCFace_3D(:,:,:,:)    !accepted DOC flux through soil faces this hour, micropore plus macropore, (direction,face slot 1:JD,row,column), [gC d-2]
  real(r8), allocatable :: DOCRof_2DH(:,:,:,:)    !accepted DOC flux through surface-runoff faces this hour, (direction,face side,row,column), [gC d-2]
  real(r8), allocatable :: DOCStart_vr(:,:,:)     !dissolved plus sorbed DOC at the start of transport, (layer 0:JZ,row,column), [gC d-2]
  real(r8), allocatable :: DOCOut_vr(:,:,:)       !gross DOC leaving each layer through its faces this hour, (layer 0:JZ,row,column), [gC d-2]
  real(r8), allocatable :: ChemStart_vr(:,:,:,:)  !dissolved organic chemical at the start of the move, (chem,layer 0:JZ,row,column), [g d-2]
  real(r8), allocatable :: DOCSinkRemoved_vr(:,:,:) !microbial DOC uptake deficit removed during transport this hour, (layer 0:JZ,row,column), [gC d-2]

  public :: BeginDOMChemTransp
  public :: AccumDOMChemTranspFlx
  public :: AccumDOMChemSinkDOC
  public :: ApplyDOMChemTransp
  public :: DestructDOMChemTransp
contains
!------------------------------------------------------------------------------------------
  subroutine BeginDOMChemTransp(NHW,NHE,NVN,NVS)
  ! Description:
  ! Record each layer's dissolved plus sorbed DOC before transport and clear
  ! the hourly face-flux sums and the lateral chemical exchange.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='BeginDOMChemTransp'
  integer :: NY,NX,L

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0)THEN
    IF(.not.allocated(DOCFace_3D))THEN
      allocate(DOCFace_3D(3,JD,JV,JH))
      allocate(DOCRof_2DH(2,2,JV,JH))
      allocate(DOCStart_vr(0:JZ,JY,JX))
      allocate(DOCOut_vr(0:JZ,JY,JX))
      allocate(ChemStart_vr(NumPlantChems,0:JZ,JY,JX))
      allocate(DOCSinkRemoved_vr(0:JZ,JY,JX))
    ENDIF
    DOCSinkRemoved_vr = 0._r8
    DOCFace_3D  = 0._r8
    DOCRof_2DH  = 0._r8
    DOCStart_vr = 0._r8
    DOMChemLatGain_col = 0._r8
    DO NX=NHW,NHE
      DO NY=NVN,NVS
        DO L=0,NL_col(NY,NX)
          DOCStart_vr(L,NY,NX)=sum(max(0._r8,DOM_MicP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,DOM_MacP_vr(idom_doc,1:micpar%jcplx,L,NY,NX))) &
            +sum(max(0._r8,SorbedOM_vr(idom_doc,1:micpar%jcplx,L,NY,NX)))
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine BeginDOMChemTransp
!------------------------------------------------------------------------------------------
  subroutine AccumDOMChemTranspFlx(AcceptFrac)
  ! Description:
  ! Add the accepted share of this iteration's DOC face fluxes to the hourly
  ! sums, summed over organic complexes and pore domains.
  implicit none
  real(r8), intent(in) :: AcceptFrac   !share of this iteration's DOC fluxes applied to the state, [-]

  character(len=*), parameter :: subname='AccumDOMChemTranspFlx'

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0 .AND. AcceptFrac.GT.0._r8)THEN
    DOCFace_3D=DOCFace_3D+AcceptFrac*(sum(DOM_MicpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:),dim=1) &
      +sum(DOM_MacpTranspFlxM_3D(idom_doc,:,:,1:JD,:,:),dim=1))
    DOCRof_2DH=DOCRof_2DH+AcceptFrac*sum(DOM_FloXSurRof_flxM_2DH(idom_doc,:,:,:,:,:),dim=1)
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
  ! Release to the soil solution the dissolved organic chemical in the DOC
  ! that transport removed to pay microbial uptake deficits. The released
  ! fraction is that DOC over the layer's DOC (micropore, macropore and
  ! sorbed) before its removal; release from the surface litter goes to the
  ! top soil layer, which holds the inorganic pool.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='MineralizeSinkDOMChem'
  integer  :: NY,NX,L,LS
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
          LS=max(L,NU_col(NY,NX))
          DOMChem_vr(:,L,NY,NX)        = DOMChem_vr(:,L,NY,NX)-ChemMin
          SoilChemDisol_vr(:,LS,NY,NX) = SoilChemDisol_vr(:,LS,NY,NX)+ChemMin
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine MineralizeSinkDOMChem
!------------------------------------------------------------------------------------------
  subroutine ApplyDOMChemTransp(NHW,NHE,NVN,NVS)
  ! Description:
  ! Move dissolved organic chemical across all faces with this hour's DOC
  ! fluxes: first sum each donor's gross DOC outflow, then move chemical.
  implicit none
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='ApplyDOMChemTransp'

  call PrintInfo('beg '//subname)
  IF(NumPlantChems.GT.0)THEN
    DOCOut_vr    = 0._r8
    ChemStart_vr = max(0._r8,DOMChem_vr)
    call VisitDOCFaces(iCountOutflow,NHW,NHE,NVN,NVS)
    call VisitDOCFaces(iMoveChem,NHW,NHE,NVN,NVS)
    call MineralizeSinkDOMChem(NHW,NHE,NVN,NVS)
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine ApplyDOMChemTransp
!------------------------------------------------------------------------------------------
  subroutine VisitDOCFaces(iPass,NHW,NHE,NVN,NVS)
  ! Description:
  ! Visit every transport face once, in the face layout of the slow solute
  ! transport: litter-to-soil infiltration, soil faces owned by each layer
  ! (east, south, below, including domain boundaries), west and north
  ! boundary faces, and litter-layer surface-runoff faces.
  implicit none
  integer, intent(in) :: iPass             !iCountOutflow or iMoveChem, [-]
  integer, intent(in) :: NHW,NHE,NVN,NVS   !domain column and row bounds, [-]

  character(len=*), parameter :: subname='VisitDOCFaces'
  integer, parameter :: iOutside=-1        !layer index marking a cell outside the domain, [-]
  integer :: NY,NX,L,LL,N,N4,N5,N6
  logical :: Outside

  call PrintInfo('beg '//subname)
  DO NX=NHW,NHE
    DO NY=NVN,NVS
      ! Litter-to-soil infiltration and diffusion, stored in the top soil slot.
      call DOCFace(iPass,0,NY,NX,NU_col(NY,NX),NY,NX,DOCFace_3D(iVerticalDirection,NU_col(NY,NX),NY,NX))

      ! Soil faces owned by each layer, as in the transport flux gathering.
      DO L=NU_col(NY,NX),NL_col(NY,NX)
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
              call DOCFace(iPass,L,NY,NX,iOutside,NY,NX,DOCFace_3D(N,SoilFaceSlot(N,L,N6),N5,N4))
            ELSE
              call DOCFace(iPass,L,NY,NX,N6,N5,N4,DOCFace_3D(N,SoilFaceSlot(N,L,N6),N5,N4))
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      ! West and north boundary faces: positive flux enters the domain.
      IF(FlowDirIndicator_col(NY,NX).LE.iWestEastDirection .AND. NX.EQ.NHW)THEN
        DO L=NU_col(NY,NX),NL_col(NY,NX)
          call DOCFace(iPass,iOutside,NY,NX,L,NY,NX,DOCFace_3D(iWestEastDirection,L,NY,NX))
        ENDDO
      ENDIF
      IF(FlowDirIndicator_col(NY,NX).LE.iNorthSouthDirection .AND. NY.EQ.NVN)THEN
        DO L=NU_col(NY,NX),NL_col(NY,NX)
          call DOCFace(iPass,iOutside,NY,NX,L,NY,NX,DOCFace_3D(iNorthSouthDirection,L,NY,NX))
        ENDDO
      ENDIF

      ! Surface runoff of the litter layer. Interior fluxes are stored at the
      ! receiving cell: iBehind from the west/north neighbour, iFront from the
      ! east/south neighbour. On the west/north boundary an iBehind flux < 0 leaves.
      IF(NX.GT.NHW)THEN
        call DOCFace(iPass,0,NY,NX-1,0,NY,NX,DOCRof_2DH(iWestEastDirection,iBehind,NY,NX))
      ELSE
        call DOCFace(iPass,iOutside,NY,NX,0,NY,NX,DOCRof_2DH(iWestEastDirection,iBehind,NY,NX))
      ENDIF
      IF(NY.GT.NVN)THEN
        call DOCFace(iPass,0,NY-1,NX,0,NY,NX,DOCRof_2DH(iNorthSouthDirection,iBehind,NY,NX))
      ELSE
        call DOCFace(iPass,iOutside,NY,NX,0,NY,NX,DOCRof_2DH(iNorthSouthDirection,iBehind,NY,NX))
      ENDIF
      IF(NX.LT.NHE)call DOCFace(iPass,0,NY,NX+1,0,NY,NX,DOCRof_2DH(iWestEastDirection,iFront,NY,NX))
      IF(NY.LT.NVS)call DOCFace(iPass,0,NY+1,NX,0,NY,NX,DOCRof_2DH(iNorthSouthDirection,iFront,NY,NX))
    ENDDO
  ENDDO
  ! East and south boundary runoff, stored beyond the domain edge.
  DO NY=NVN,NVS
    call DOCFace(iPass,0,NY,NHE,iOutside,NY,NHE,DOCRof_2DH(iWestEastDirection,iFront,NY,NHE+1))
  ENDDO
  DO NX=NHW,NHE
    call DOCFace(iPass,0,NVS,NX,iOutside,NVS,NX,DOCRof_2DH(iNorthSouthDirection,iFront,NVS+1,NX))
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine VisitDOCFaces
!------------------------------------------------------------------------------------------
  subroutine DOCFace(iPass,L1,NY1,NX1,L2,NY2,NX2,Flux)
  ! Description:
  ! Handle one face between cell 1 and cell 2; a positive flux goes from 1
  ! to 2. A layer index < 0 marks a cell outside the domain. In the count
  ! pass the DOC leaving the donor is summed; in the move pass the donor
  ! gives chemical in the share Flux/max(gross outflow, starting DOC).
  implicit none
  integer, intent(in)  :: iPass          !iCountOutflow or iMoveChem, [-]
  integer, intent(in)  :: L1,NY1,NX1     !layer, row and column of cell 1 (L1<0: outside), [-]
  integer, intent(in)  :: L2,NY2,NX2     !layer, row and column of cell 2 (L2<0: outside), [-]
  real(r8), intent(in) :: Flux           !accepted DOC flux from cell 1 to cell 2 this hour, [gC d-2]

  character(len=*), parameter :: subname='DOCFace'
  integer  :: LD,NYD,NXD,LR,NYR,NXR      !donor and receiver cell
  real(r8) :: DOCMoved                   !DOC leaving the donor through this face, [gC d-2]
  real(r8) :: Denom                      !donor DOC basis for the chemical share, [gC d-2]
  real(r8) :: ChemMoved(NumPlantChems)   !chemical moved through this face, (chem), [g d-2]

  call PrintInfo('beg '//subname)
  IF(Flux.GT.0._r8)THEN
    LD=L1; NYD=NY1; NXD=NX1; LR=L2; NYR=NY2; NXR=NX2; DOCMoved=Flux
  ELSE
    LD=L2; NYD=NY2; NXD=NX2; LR=L1; NYR=NY1; NXR=NX1; DOCMoved=-Flux
  ENDIF
  IF(LD.GE.0 .AND. DOCMoved.GT.0._r8)THEN
    IF(iPass.EQ.iCountOutflow)THEN
      DOCOut_vr(LD,NYD,NXD)=DOCOut_vr(LD,NYD,NXD)+DOCMoved
    ELSE
      Denom=max(DOCOut_vr(LD,NYD,NXD),DOCStart_vr(LD,NYD,NXD))
      IF(Denom.GT.0._r8)THEN
        ChemMoved=ChemStart_vr(:,LD,NYD,NXD)*DOCMoved/Denom
        DOMChem_vr(:,LD,NYD,NXD)=DOMChem_vr(:,LD,NYD,NXD)-ChemMoved
        IF(LR.GE.0)THEN
          DOMChem_vr(:,LR,NYR,NXR)=DOMChem_vr(:,LR,NYR,NXR)+ChemMoved
          IF(NYR.NE.NYD .OR. NXR.NE.NXD)THEN
            DOMChemLatGain_col(:,NYD,NXD)=DOMChemLatGain_col(:,NYD,NXD)-ChemMoved
            DOMChemLatGain_col(:,NYR,NXR)=DOMChemLatGain_col(:,NYR,NXR)+ChemMoved
          ENDIF
        ELSE
          DOMChemLossCum_col(:,NYD,NXD)=DOMChemLossCum_col(:,NYD,NXD)+ChemMoved
        ENDIF
      ENDIF
    ENDIF
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine DOCFace
!------------------------------------------------------------------------------------------
  subroutine DestructDOMChemTransp
  ! Description:
  ! Release the hourly work arrays.
  implicit none
  character(len=*), parameter :: subname='DestructDOMChemTransp'

  call PrintInfo('beg '//subname)
  IF(allocated(DOCFace_3D))deallocate(DOCFace_3D)
  IF(allocated(DOCRof_2DH))deallocate(DOCRof_2DH)
  IF(allocated(DOCStart_vr))deallocate(DOCStart_vr)
  IF(allocated(DOCOut_vr))deallocate(DOCOut_vr)
  IF(allocated(ChemStart_vr))deallocate(ChemStart_vr)
  IF(allocated(DOCSinkRemoved_vr))deallocate(DOCSinkRemoved_vr)
  call PrintInfo('end '//subname)
  end subroutine DestructDOMChemTransp
!------------------------------------------------------------------------------------------
end module TranspDOMChemMod
