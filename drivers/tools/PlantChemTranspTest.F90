program PlantChemTranspTest
  ! Description:
  ! Verify the move of dissolved plant chemical with micropore water in one
  ! column with active layers 1 and 3 separated by a zero-pore layer 2.
  ! - Water flowing up from layer 3 to layer 1 skips layer 2, as in the
  !   solute transport: the chemical reaches layer 1 only, and none is left
  !   in layer 2.
  ! - A saturated layer 3 draining 0.9 of its start-of-hour water, whose
  !   chemical was split against the end-of-hour water (90% precipitated),
  !   loses chemical at solubility with the water drained.
  ! - Flows between layers 1 and 3 that cancel over the hour, water down in
  !   one iteration and up in the next, and micropore DOC down while
  !   macropore DOC moves up, still exchange chemical: layer 1's chemical
  !   moves down with each downward flow at layer 1's ratio.
  ! The column total is conserved in all cases.
  use data_kind_mod,        only: r8 => DAT_KIND_R8
  use GridConsts,           only: JX, JY, JZ, JD, JV, JH, jroots
  use EcoSiMParDataMod,     only: micpar
  use TracerIDMod,          only: InitTracerIDs, idom_beg, idom_end, idom_doc
  use EcoSIMSolverPar,      only: NPH
  use ElmIDMod,             only: iVerticalDirection
  use GridDataType,         only: NU_col, NL_col, FlowDirIndicator_col
  use SoilPropertyDataType, only: VLSoilPoreMicP_vr
  use EcoSIMCtrlDataType,   only: ZEROS2
  use SOMDataType,          only: DOM_MicP_vr, DOM_MacP_vr, SorbedOM_vr
  use SoilWaterDataType,    only: VLWatMicPM_vr, WaterFlow2MicPM_3D, QflxSurfRunoffM_2DH
  use SurfLitterDataType,   only: WatFLoLitr2SoilM_col, WatFLoLitr2MacPM_col
  use TranspNoSaltDataMod,  only: DOM_MicpTranspFlxM_3D, DOM_MacpTranspFlxM_3D, DOM_FloXSurRof_flxM_2DH
  use PlantChemConfigMod,   only: NumPlantChems, PlantChemSolubility
  use PlantChemDataType,    only: InitPlantChemData, SoilChemDisol_vr, SoilChemPrecip_vr, DisolChemLossCum_col, &
                                  DOMChem_vr, DOMChemLossCum_col
  use TranspPlantChemMod,   only: BeginPlantChemTransp, AccumDOMChemTranspFlx, ApplyPlantChemTransp
  use abortutils,           only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemTranspTest'
  real(r8), parameter :: Wat3=1._r8        !micropore water in layer 3 at the start of the hour, [m3 d-2]
  real(r8), parameter :: Chem3=1._r8       !dissolved chemical in layer 3 at the start of the hour, [g d-2]
  real(r8), parameter :: UpFlow=0.5_r8     !water flowing up from layer 3 to layer 1 this hour, [m3 d-2]
  real(r8), parameter :: Drain=0.9_r8      !water draining from layer 3 out of the column bottom this hour, [m3 d-2]
  real(r8), parameter :: Solub=1._r8       !solubility in the drainage case, [g m-3 water]
  real(r8), parameter :: Exch=0.3_r8       !water or DOC crossing between layers 1 and 3 each way in the counterflow case, [m3 or gC d-2]
  real(r8), parameter :: tol=1.e-12_r8
  integer :: jcplx

  ! One column with three soil layers.
  JX=1;JY=1;JZ=3;JD=JZ+1;JV=JY+1;JH=JX+1;NPH=1
  call micpar%Init()
  call InitTracerIDs(.false.)
  jcplx=micpar%jcplx
  NumPlantChems=1
  PlantChemSolubility(1)=1.e3_r8
  call InitPlantChemData(jroots)

  allocate(NU_col(JY,JX));NU_col=1
  allocate(NL_col(JV,JH));NL_col=3
  allocate(FlowDirIndicator_col(JY,JX));FlowDirIndicator_col=3
  allocate(VLSoilPoreMicP_vr(0:JZ,JY,JX));VLSoilPoreMicP_vr=1._r8
  VLSoilPoreMicP_vr(2,1,1)=0._r8
  allocate(ZEROS2(JY,JX));ZEROS2=1.e-10_r8
  allocate(DOM_MicP_vr(idom_beg:idom_end,1:jcplx,0:JZ,JY,JX));DOM_MicP_vr=0._r8
  allocate(DOM_MacP_vr(idom_beg:idom_end,1:jcplx,0:JZ,JY,JX));DOM_MacP_vr=0._r8
  allocate(SorbedOM_vr(idom_beg:idom_end,1:jcplx,0:JZ,JY,JX));SorbedOM_vr=0._r8
  allocate(VLWatMicPM_vr(60,0:JZ,JY,JX));VLWatMicPM_vr=0._r8
  allocate(WaterFlow2MicPM_3D(60,3,JD,JV,JH));WaterFlow2MicPM_3D=0._r8
  allocate(QflxSurfRunoffM_2DH(60,2,2,JV,JH));QflxSurfRunoffM_2DH=0._r8
  allocate(WatFLoLitr2SoilM_col(60,JY,JX));WatFLoLitr2SoilM_col=0._r8
  allocate(WatFLoLitr2MacPM_col(60,JY,JX));WatFLoLitr2MacPM_col=0._r8
  allocate(DOM_MicpTranspFlxM_3D(idom_beg:idom_end,1:jcplx,3,0:JD,JV,JH));DOM_MicpTranspFlxM_3D=0._r8
  allocate(DOM_MacpTranspFlxM_3D(idom_beg:idom_end,1:jcplx,3,JD,JV,JH));DOM_MacpTranspFlxM_3D=0._r8
  allocate(DOM_FloXSurRof_flxM_2DH(idom_beg:idom_end,1:jcplx,2,2,JV,JH));DOM_FloXSurRof_flxM_2DH=0._r8

  ! Layer 3 holds the water and chemical; the flux between layers 1 and 3
  ! is stored at the receiving layer's vertical slot (3); negative is upward.
  VLWatMicPM_vr(1,3,1,1)=Wat3
  SoilChemDisol_vr(1,3,1,1)=Chem3
  WaterFlow2MicPM_3D(1,iVerticalDirection,3,1,1)=-UpFlow

  call BeginPlantChemTransp(1,1,1,1)
  call ApplyPlantChemTransp(1,1,1,1)

  call check('upward flow carries its chemical share into the active layer above', &
    abs(SoilChemDisol_vr(1,1,1,1)-Chem3*UpFlow/Wat3)<tol)
  call check('no chemical is left in the zero-pore layer',abs(SoilChemDisol_vr(1,2,1,1))<tol)
  call check('the source layer keeps the rest',abs(SoilChemDisol_vr(1,3,1,1)-Chem3*(1._r8-UpFlow/Wat3))<tol)
  call check('chemical is conserved',abs(sum(SoilChemDisol_vr(1,:,1,1))+DisolChemLossCum_col(1,1,1)-Chem3)<tol)

  ! Saturated layer 3 drains through the column bottom (vertical slot 4).
  ! Partitioning against the end-of-hour water left 10% dissolved.
  PlantChemSolubility(1)=Solub
  SoilChemDisol_vr=0._r8;SoilChemPrecip_vr=0._r8;DisolChemLossCum_col=0._r8
  WaterFlow2MicPM_3D=0._r8
  SoilChemDisol_vr(1,3,1,1)=Solub*(Wat3-Drain)
  SoilChemPrecip_vr(1,3,1,1)=Solub*Wat3-SoilChemDisol_vr(1,3,1,1)
  WaterFlow2MicPM_3D(1,iVerticalDirection,4,1,1)=Drain

  call BeginPlantChemTransp(1,1,1,1)
  call ApplyPlantChemTransp(1,1,1,1)

  call check('drainage carries chemical at solubility',abs(DisolChemLossCum_col(1,1,1)-Solub*Drain)<tol)
  call check('the drained layer keeps the rest dissolved', &
    abs(SoilChemDisol_vr(1,3,1,1)-Solub*(Wat3-Drain))<tol .and. abs(SoilChemPrecip_vr(1,3,1,1))<tol)
  call check('chemical is conserved in drainage', &
    abs(sum(SoilChemDisol_vr(1,:,1,1))+sum(SoilChemPrecip_vr(1,:,1,1))+DisolChemLossCum_col(1,1,1)-Solub*Wat3)<tol)

  ! Counterflow between layers 1 and 3 (vertical slot 3, positive down):
  ! two iterations, micropore water down then up; within one iteration,
  ! micropore DOC down and macropore DOC up. Net flow is zero both ways.
  ! Layer 1 holds the chemical, layer 3 none.
  NPH=2
  PlantChemSolubility(1)=1.e3_r8
  SoilChemDisol_vr=0._r8;SoilChemPrecip_vr=0._r8;DisolChemLossCum_col=0._r8
  DOMChem_vr=0._r8;DOMChemLossCum_col=0._r8
  WaterFlow2MicPM_3D=0._r8
  VLWatMicPM_vr=0._r8
  VLWatMicPM_vr(1,1,1,1)=Wat3
  VLWatMicPM_vr(1,3,1,1)=Wat3
  SoilChemDisol_vr(1,1,1,1)=Chem3
  WaterFlow2MicPM_3D(1,iVerticalDirection,3,1,1)=Exch
  WaterFlow2MicPM_3D(2,iVerticalDirection,3,1,1)=-Exch
  DOM_MicP_vr(idom_doc,1,1,1,1)=1._r8
  DOM_MicP_vr(idom_doc,1,3,1,1)=1._r8
  DOMChem_vr(1,1,1,1)=Chem3
  DOM_MicpTranspFlxM_3D(idom_doc,1,iVerticalDirection,3,1,1)=Exch
  DOM_MacpTranspFlxM_3D(idom_doc,1,iVerticalDirection,3,1,1)=-Exch

  call BeginPlantChemTransp(1,1,1,1)
  call AccumDOMChemTranspFlx(1._r8)
  call ApplyPlantChemTransp(1,1,1,1)

  call check('cancelling water flows still carry chemical down', &
    abs(SoilChemDisol_vr(1,3,1,1)-Chem3*Exch/Wat3)<tol .and. abs(SoilChemDisol_vr(1,1,1,1)-Chem3*(1._r8-Exch/Wat3))<tol)
  call check('cancelling micropore and macropore DOC flows still carry chemical down', &
    abs(DOMChem_vr(1,3,1,1)-Chem3*Exch)<tol .and. abs(DOMChem_vr(1,1,1,1)-Chem3*(1._r8-Exch))<tol)
  call check('chemical is conserved in counterflow', &
    abs(sum(SoilChemDisol_vr(1,:,1,1))+DisolChemLossCum_col(1,1,1)-Chem3)<tol .and. &
    abs(sum(DOMChem_vr(1,:,1,1))+DOMChemLossCum_col(1,1,1)-Chem3)<tol)
  write(iulog,*)'PlantChemTranspTest passed'

contains
!------------------------------------------------------------------------------------------
  subroutine check(label,ok)
  ! Description:
  ! Stop with a nonzero status when a test condition fails.
  character(len=*), intent(in) :: label   !test description, [-]
  logical, intent(in) :: ok               !test outcome, [-]
  if(.not.ok)then
    write(iulog,*)'FAILED: ',label
    error stop 1
  endif
  end subroutine check
end program PlantChemTranspTest
