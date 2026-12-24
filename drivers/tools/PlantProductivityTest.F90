program PlantProductivityTest
  ! Description:
  ! Exercise final PFT accounting with stale respiration, nighttime losses,
  ! completed root fluxes after cohort removal, and empty PFT slots.
  use data_kind_mod, only: r8 => DAT_KIND_R8,yearIJ_type
  use EcoSiMParDataMod, only: micpar,pltpar
  use InitAllocMod, only: InitPlantMorphSize
  use PlantAPIData
  use TracerIDMod, only: InitTracerIDs
  use InitPlantMod, only: InitPlantPhenoMorphoBio
  use PlantBalMod, only: SumPlantBiome
  use PlantBGCPars, only: ReadSharedPlantParameters
  use DebugToolMod, only: PrintInfo
  use abortutils, only: iulog
  implicit none
  type(yearIJ_type) :: Clock
  real(r8) :: CompletedRootFlux(2,2,2)
  integer :: NZ

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=2;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  pltpar%inonstruct=0;pltpar%ifoliar=1;pltpar%inonfoliar=2
  pltpar%istalk=3;pltpar%iroot=4;pltpar%icwood=5
  call InitTracerIDs(.false.)
  call InitPlantAPIData()
  call ReadSharedPlantParameters('')
  do NZ=1,2
    call InitPlantPhenoMorphoBio(NZ)
  enddo
  Clock%year=1972;Clock%I=1;Clock%J=12
  plt_site%NU=1;plt_site%NL=2;plt_site%MaxNumRootLays=2;plt_site%ZERO=1.e-12_r8
  plt_morph%Myco_pft=2
  ! Management may already have removed axes/branches and reduced rooting depth.
  ! Their completed respiration must still be included in final productivity.
  plt_morph%NumStructuralRootAxes_pft=0;plt_morph%NumOfBranches_pft=0
  plt_morph%NMaxRootBotLayer_pft=1
  plt_rbgc%RootCO2Autor_pvr=0._r8
  plt_rbgc%RootCO2Autor_pvr(1,1,1)=-.1_r8
  plt_rbgc%RootCO2Autor_pvr(2,2,1)=-.2_r8
  plt_rbgc%RootCO2Autor_pvr(1,2,2)=-.1_r8
  CompletedRootFlux=plt_rbgc%RootCO2Autor_pvr
  plt_bgcr%GrossCO2Fix_pft=[1._r8,0._r8]
  plt_bgcr%CanopyGrosRCO2_pft=[-.2_r8,-.05_r8]
  plt_bgcr%GrossResp_pft=99._r8
  plt_bgcr%NetPrimProduct_pft=99._r8
  call SumPlantBiome(Clock,1,'daytime productivity test')
  call SumPlantBiome(Clock,2,'nighttime productivity test')
  call check('daytime NPP includes current canopy and all completed root respiration', &
    abs(plt_bgcr%NetPrimProduct_pft(1)-.5_r8)<1.e-14_r8)
  call check('nighttime NPP remains negative',abs(plt_bgcr%NetPrimProduct_pft(2)+.15_r8)<1.e-14_r8)
  call check('completed root fluxes are not changed',all(plt_rbgc%RootCO2Autor_pvr==CompletedRootFlux))
  call SumPlantBiome(Clock,1,'repeat accounting test')
  call check('repeated accounting does not accumulate productivity',abs(plt_bgcr%NetPrimProduct_pft(1)-.5_r8)<1.e-14_r8)
  call check('neighbor PFT remains unchanged',abs(plt_bgcr%NetPrimProduct_pft(2)+.15_r8)<1.e-14_r8)
  plt_bgcr%GrossCO2Fix_pft(1)=.1_r8
  call SumPlantBiome(Clock,1,'low-light productivity test')
  call check('daytime respiration can exceed GPP',abs(plt_bgcr%NetPrimProduct_pft(1)+.4_r8)<1.e-14_r8)
  plt_bgcr%GrossCO2Fix_pft=0._r8;plt_bgcr%CanopyGrosRCO2_pft=0._r8
  plt_rbgc%RootCO2Autor_pvr=0._r8
  do NZ=1,2
    call SumPlantBiome(Clock,NZ,'empty slot productivity test')
  enddo
  call check('empty slots clear stale respiration and NPP',all(plt_bgcr%NetPrimProduct_pft==0._r8) &
    .and.all(plt_bgcr%GrossResp_pft==0._r8))
  write(iulog,*)'Plant productivity accounting tests passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(Label,Condition)
    ! Description:
    ! Stop the regression when a signed productivity or accounting invariant fails.
    character(len=*), intent(in) :: Label ! checked invariant [-]
    logical, intent(in) :: Condition ! passing result [-]
    character(len=*), parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.Condition)then
      write(iulog,*)Label
      error stop 1
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program PlantProductivityTest
