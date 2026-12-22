program PlantChemTranspTest
  ! Description:
  ! Verify that dissolved plant chemical moving with micropore water skips
  ! soil layers without pore space, as the solute transport does. One column
  ! has active layers 1 and 3 separated by a zero-pore layer 2; water flows
  ! up from layer 3 to layer 1. The chemical must reach layer 1 only, none
  ! may be left in layer 2, and the column total is conserved.
  use data_kind_mod,        only: r8 => DAT_KIND_R8
  use GridConsts,           only: JX, JY, JZ, JD, JV, JH, jroots
  use EcoSiMParDataMod,     only: micpar
  use TracerIDMod,          only: InitTracerIDs, idom_beg, idom_end
  use EcoSIMSolverPar,      only: NPH
  use ElmIDMod,             only: iVerticalDirection
  use GridDataType,         only: NU_col, NL_col, FlowDirIndicator_col
  use SoilPropertyDataType, only: VLSoilPoreMicP_vr
  use EcoSIMCtrlDataType,   only: ZEROS2
  use SOMDataType,          only: DOM_MicP_vr, DOM_MacP_vr, SorbedOM_vr
  use SoilWaterDataType,    only: VLWatMicPM_vr, WaterFlow2MicPM_3D, QflxSurfRunoffM_2DH
  use SurfLitterDataType,   only: WatFLoLitr2SoilM_col, WatFLoLitr2MacPM_col
  use TranspNoSaltDataMod,  only: DOM_MicpTranspFlxM_3D, DOM_MacpTranspFlxM_3D, DOM_FloXSurRof_flxM_2DH
  use PlantChemConfigMod,   only: NumPlantChems
  use PlantChemDataType,    only: InitPlantChemData, SoilChemDisol_vr, DisolChemLossCum_col
  use TranspPlantChemMod,   only: BeginPlantChemTransp, ApplyPlantChemTransp
  use abortutils,           only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemTranspTest'
  real(r8), parameter :: Wat3=1._r8        !micropore water in layer 3 at the start of the hour, [m3 d-2]
  real(r8), parameter :: Chem3=1._r8       !dissolved chemical in layer 3 at the start of the hour, [g d-2]
  real(r8), parameter :: UpFlow=0.5_r8     !water flowing up from layer 3 to layer 1 this hour, [m3 d-2]
  real(r8), parameter :: tol=1.e-12_r8
  integer :: jcplx

  ! One column with three soil layers.
  JX=1;JY=1;JZ=3;JD=JZ+1;JV=JY+1;JH=JX+1;NPH=1
  call micpar%Init()
  call InitTracerIDs(.false.)
  jcplx=micpar%jcplx
  NumPlantChems=1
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
