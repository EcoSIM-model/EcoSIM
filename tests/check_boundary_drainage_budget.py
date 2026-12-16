"""Exercise drainage and saturated Darcy flow with shared water and heat budgets.

Extract the private production procedures to avoid adding a test-only public API.
Requires a GNU-compatible FC. No model inputs or reference results are modified.
"""
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'f90src/HydroTherm/SoilPhys/WatsubMod.F90'
PHYSICS = ROOT / 'f90src/HydroTherm/PhysData/SoilPhysParaMod.F90'


def procedure(source, name):
    match = re.search(rf'^  subroutine {name}\b.*?^  end subroutine {name}\b',
                      source.read_text(), re.M | re.S | re.I)
    if not match:
        raise ValueError(f'Missing {name} in {source}')
    return match[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    parser.add_argument('--source', type=Path, default=SOURCE)
    args = parser.parse_args()
    moisture_index = re.search(r'^  pure function getMoistK\b.*?^  end function getMoistK\b',
                               PHYSICS.read_text(), re.M | re.S | re.I)
    if not moisture_index:
        raise ValueError(f'Missing getMoistK in {PHYSICS}')
    code = moisture_index[0] + '\n' + procedure(args.source, 'RemainingLiquidAfterFlows') + '\n'
    code += '\n'.join(procedure(args.source, n) for n in
                      ('DischargeOverWaterTable', 'VertBoundaryDrainM',
                       'MicropXGridDarcyFlow', 'CorrectSaturatedThroughFlowM'))
    fixture = '''
module fixture
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: iWestEastDirection=1,iNorthSouthDirection=2,iVerticalDirection=3
  integer :: FlowDirIndicator_col(2,2)=1,NL_col(2,2)=2,NUM_col(2,2)=1
  real(r8) :: VLWatMicP1_vr(0:3,2,2),VLWatMacP1_vr(0:3,2,2)
  real(r8) :: WaterFlow2Micpt_3D(3,0:4,3,3),WaterFlow2Macpt_3D(3,0:4,3,3)
  real(r8) :: WaterFlow2MicptX_3D(3,0:4,3,3),HeatFlow2Soili_3D(3,0:4,3,3)
  real(r8) :: VLSoilPoreMicP_vr(0:3,2,2)=1._r8,ZEROS2(2,2)=1.e-16_r8
  real(r8) :: SLOPE_col(3,2,2)=1._r8,DLYR_3D(3,0:4,3,3)=1._r8
  real(r8) :: WaterTable2GroundSlope_col(2,2)=1._r8
  real(r8) :: SoilDepthMidLay_vr(0:3,2,2)=0._r8,WaterTableDepZi_col(2,2)=0._r8
  real(r8) :: PSISoilMatricPtmp_vr(0:3,2,2)=0._r8,PSI_at_Sautration_vr(0:3,2,2)=0._r8
  real(r8) :: SoilWatAirDry_vr(0:3,2,2)=0._r8,POROS_vr(0:3,2,2)=1._r8
  real(r8) :: VLSoilMicP_vr(0:3,2,2)=1._r8,HydroCond_3D(3,100,0:3,2,2)=1._r8
  real(r8) :: HydCondSoil_3D(3,0:4,3,3),AREA_3D(3,0:4,3,3)=1._r8
  real(r8) :: VLMacroPores1_vr(0:3,2,2)=1._r8,HydroCondMacP1_vr(0:3,2,2)=1._r8
  real(r8) :: TKSoil1_vr(0:3,2,2)=280._r8
  real(r8) :: QDrainM_col(2,2),QDrain_col(2,2),HeatDrain_col(2,2)
  real(r8) :: QDrain_cum_col(2,2),QDrainloss_vr(0:3,2,2)
  real(r8), parameter :: cpw=4.186_r8,dts_HeatWatTP=1._r8/30._r8
  real(r8), parameter :: dts_wat=0.33333_r8,mGravAccelerat=0.00981_r8
  logical :: use_ecosys_drainage=.false.
  integer, parameter :: JZ=3,JY=2,JX=2
  real(r8), parameter :: ZERO=0._r8,DENSICE=0.917_r8,HeatAdv_scal=0.8_r8,tol=1.e-12_r8
  real(r8) :: VLWatMicP2_vr(0:3,2,2),VLairMicP1_vr(0:3,2,2),VLairMicP_vr(0:3,2,2)
  real(r8) :: VLiceMicP1_vr(0:3,2,2),VLMicP1_vr(0:3,2,2)=1._r8,SoilBulkDensity_vr(0:3,2,2)
  real(r8) :: FWatIrrigate2MicP1_vr(0:3,2,2),TWaterPlantRoot2Soil_vr(0:3,2,2),IceVaporMicPM_vr(0:3,2,2)=0._r8
  real(r8) :: WaterFlow2Micptl_3D(3,0:4,3,3),WaterFlow2MicPM_3D(1,3,0:4,3,3)
  real(r8) :: WaterFlowSoiMicP_3D(3,0:4,3,3),WaterFlowSoiMicPX_3D(3,0:4,3,3),HeatFlow2Soil_3D(3,0:4,3,3)
  real(r8) :: PSISoilAirEntry_vr(0:3,2,2)=-1._r8,PSISM1_vr(0:3,2,2),PSIGrav_vr(0:3,2,2)
  real(r8) :: PSISoilOsmotic_vr(0:3,2,2)=0._r8,ThetaSat_vr(0:3,2,2)=1._r8
  real(r8) :: VLWatMicPX1_vr(0:3,2,2)=1._r8,VLSoilMicPMass_vr(0:3,2,2)=1._r8,ZEROS(2,2)=1.e-16_r8
  logical :: fixWaterLevel=.false.
  interface AMAX1
    module procedure max2
  end interface
  interface AMIN1
    module procedure min2
  end interface
contains
  subroutine PrintInfo(text)
    character(*),intent(in) :: text
  end subroutine
  real(r8) function min2(a,b,c)
    real(r8),intent(in) :: a,b
    real(r8),optional,intent(in) :: c
    min2=min(a,b)
    if(present(c))min2=min(min2,c)
  end function
  real(r8) function max2(a,b,c)
    real(r8),intent(in) :: a,b
    real(r8),optional,intent(in) :: c
    max2=max(a,b)
    if(present(c))max2=max(max2,c)
  end function
  real(r8) function AZMAX1(a)
    real(r8),intent(in) :: a
    AZMAX1=max(0._r8,a)
  end function
  real(r8) function AZMIN1(a)
    real(r8),intent(in) :: a
    AZMIN1=min(0._r8,a)
  end function
  real(r8) function AZERO(a)
    real(r8),intent(in) :: a
    AZERO=a
  end function
  logical function isclose(a,b)
    real(r8),intent(in) :: a,b
    isclose=abs(a-b)<1.e-20_r8
  end function
  real(r8) function safe_adb(a,b)
    real(r8),intent(in) :: a,b
    safe_adb=a/b
  end function
  integer function SoilFaceSlot(n,src,dst)
    integer,intent(in) :: n,src,dst
    SoilFaceSlot=src
    if(n==3)SoilFaceSlot=dst
  end function
  subroutine SoilFaceIncomingRange(n,l,ny,nx,first,last)
    integer,intent(in) :: n,l,ny,nx
    integer,intent(out) :: first,last
    ! The fixture uses aligned lateral layers and destination-indexed vertical faces.
    first=l;last=l
  end subroutine
  subroutine reset()
    VLWatMicP1_vr=0._r8; VLWatMacP1_vr=0._r8
    WaterFlow2Micpt_3D=0._r8;WaterFlow2Macpt_3D=0._r8
    WaterFlow2MicptX_3D=0._r8;HeatFlow2Soili_3D=0._r8
    QDrainM_col=0._r8;QDrain_col=0._r8;HeatDrain_col=0._r8
    QDrain_cum_col=0._r8;QDrainloss_vr=0._r8
  end subroutine
  subroutine ComputePsiMCM(l,y,x,theta,psi)
    integer,intent(in) :: l,y,x
    real(r8),intent(in) :: theta
    real(r8),intent(out) :: psi
    error stop 'unexpected wetting-front branch'
  end subroutine
  subroutine reset_column()
    call reset()
    NL_col=3
    HydroCond_3D=1._r8
    POROS_vr=1._r8
    VLSoilMicP_vr=1._r8
    VLWatMicP1_vr=1._r8
    VLWatMicP2_vr=1._r8
    VLairMicP1_vr=0._r8
    VLairMicP_vr=0._r8
    VLiceMicP1_vr=0._r8
    SoilBulkDensity_vr=1._r8
    TKSoil1_vr(1,:,:)=290._r8
    TKSoil1_vr(3,:,:)=270._r8
    WaterFlow2Micptl_3D=0._r8
    WaterFlow2MicPM_3D=0._r8
    WaterFlowSoiMicP_3D=0._r8
    WaterFlowSoiMicPX_3D=0._r8
    HeatFlow2Soil_3D=0._r8
    TWaterPlantRoot2Soil_vr=0._r8
    FWatIrrigate2MicP1_vr=0._r8
    PSIGrav_vr=0._r8
  end subroutine
  subroutine check_darcy(gradient,expected,blocked)
    real(r8),intent(in) :: gradient,expected,blocked
    real(r8) :: pred,flow,heat,psi1,psi2,request
    PSIGrav_vr(1,1,1)=gradient
    call MicropXGridDarcyFlow(3,1,1,1,1,1,2,1._r8,1._r8,1._r8,pred,flow,heat,psi1,psi2,request)
    if(abs(flow-expected)>tol.or.abs(request-blocked)>tol)error stop 'incorrect Darcy request or first pass'
  end subroutine
  subroutine check_throughflow()
    integer :: cells(3,2,2),axis(2),i
    real(r8) :: vol(2),mic,mac,heat,q
    call reset_column()
    call check_darcy(3._r8,0._r8,0.1_r8)
    call check_darcy(-3._r8,0._r8,-0.1_r8)
    call check_darcy(30._r8,0._r8,dts_wat)
    fixWaterLevel=.true.
    call check_darcy(3._r8,0._r8,0._r8)
    fixWaterLevel=.false.
    SoilBulkDensity_vr(2,1,1)=0._r8
    call check_darcy(3._r8,0._r8,0._r8)
    SoilBulkDensity_vr(2,1,1)=1._r8
    VLiceMicP1_vr(2,1,1)=0.1_r8
    call check_darcy(3._r8,0._r8,0._r8)
    VLiceMicP1_vr(2,1,1)=0._r8
    VLairMicP1_vr(2,1,1)=0.2_r8
    call check_darcy(3._r8,0.2_r8*dts_wat,0._r8)
    call reset_column()
    VLairMicP_vr(2,1,1)=-0.01_r8
    call check_darcy(3._r8,-0.01_r8,0._r8)

    ! Three saturated layers, including a closed outlet and a downstream bottleneck.
    cells=reshape([1,1,1,2,1,1,2,1,1,3,1,1],shape(cells))
    axis=3
    vol=0.1_r8
    do i=0,3
      call reset_column()
      q=real(i,r8)*0.04_r8
      WaterFlow2Micpt_3D(3,4,1,1)=q
      call CorrectSaturatedThroughFlowM(1,0._r8,cells,axis,vol)
      q=min(q,0.1_r8)
      if(any(abs(WaterFlow2Micpt_3D(3,2:3,1,1)-q)>tol))error stop 'downward chain'
      call RemainingLiquidAfterFlows(2,1,1,mic,mac)
      if(abs(mic-1._r8)>tol.or.mac/=0._r8)error stop 'middle layer storage'
      if(abs(sum(VLWatMicP2_vr(1:3,1,1))-3._r8)>tol)error stop 'internal mass balance'
      heat=cpw*290._r8*q*HeatAdv_scal
      if(abs(HeatFlow2Soili_3D(3,2,1,1)-heat)>tol.or.abs(HeatFlow2Soil_3D(3,2,1,1)-heat)>tol) &
        error stop 'downward donor heat'
      if(any(abs([WaterFlow2MicptX_3D(3,2,1,1),WaterFlow2Micptl_3D(3,2,1,1),WaterFlow2MicPM_3D(1,3,2,1,1), &
        WaterFlowSoiMicP_3D(3,2,1,1),WaterFlowSoiMicPX_3D(3,2,1,1)]-q)>tol))error stop 'transport records'
    enddo
    call reset_column()
    WaterFlow2Micpt_3D(3,1,1,1)=-0.1_r8
    cells=cells(:,2:1:-1,:)
    call CorrectSaturatedThroughFlowM(1,0._r8,cells,-axis,vol)
    if(any(abs(WaterFlow2Micpt_3D(3,2:3,1,1)+0.1_r8)>tol))error stop 'upward chain'
    if(abs(HeatFlow2Soili_3D(3,3,1,1)+cpw*270._r8*0.1_r8*HeatAdv_scal)>tol)error stop 'upward donor heat'

    ! Skip a zero-volume middle layer. Existing excess water must drain first,
    ! and the correction must add to the heat already conducted on this face.
    call reset_column()
    VLSoilPoreMicP_vr(2,1,1)=0._r8
    VLWatMicP1_vr(3,1,1)=1.06_r8
    WaterFlow2Micpt_3D(3,4,1,1)=0.1_r8
    HeatFlow2Soili_3D(3,3,1,1)=5._r8
    cells(:,1,1)=[1,1,1]
    cells(:,2,1)=[3,1,1]
    call CorrectSaturatedThroughFlowM(1,0._r8,cells(:,:,:1),[3],vol(:1))
    if(abs(WaterFlow2Micpt_3D(3,3,1,1)-0.04_r8)>tol.or.WaterFlow2Micpt_3D(3,2,1,1)/=0._r8) &
      error stop 'skipped layer or excess water'
    if(abs(HeatFlow2Soili_3D(3,3,1,1)-5._r8-cpw*290._r8*0.04_r8*HeatAdv_scal)>tol)error stop 'existing heat lost'
    VLSoilPoreMicP_vr(2,1,1)=1._r8

    ! Two inlets share one outlet. Pre-existing inflow and irrigation consume room.
    cells=reshape([1,1,1,2,1,1,2,1,2,2,1,1],shape(cells))
    axis=[3,-1]
    do i=1,2
      call reset_column()
      WaterFlow2Micpt_3D(3,3,1,1)=0.1_r8
      WaterFlow2Micpt_3D(2,2,1,1)=0.06_r8
      FWatIrrigate2MicP1_vr(2,1,1)=0.01_r8
      call CorrectSaturatedThroughFlowM(1,0._r8,cells,axis,vol)
      if(abs(WaterFlow2Micpt_3D(3,2,1,1)-0.015_r8)>tol.or.abs(WaterFlow2Micpt_3D(1,2,1,2)+0.015_r8)>tol) &
        error stop 'shared receiver or lateral sign'
      cells=cells(:,:,2:1:-1)
      axis=axis(2:1:-1)
    enddo
    call reset_column()
    WaterFlow2Micpt_3D(3,3,1,1)=0.1_r8
    call CorrectSaturatedThroughFlowM(1,0._r8,cells,axis,[0.15_r8,0.05_r8])
    if(abs(WaterFlow2Micpt_3D(3,2,1,1)-0.075_r8)>tol.or.abs(WaterFlow2Micpt_3D(1,2,1,2)+0.025_r8)>tol) &
      error stop 'unequal inflows must share space proportionally'
    ! Two outlets share a donor with only 0.02 left after drainage and root uptake.
    call reset_column()
    cells=reshape([2,1,1,1,1,1,2,1,1,2,1,2],shape(cells))
    axis=[-3,1]
    WaterFlow2Micpt_3D(3,1,1,1)=-0.1_r8
    WaterFlow2Micpt_3D(3,3,1,2)=0.1_r8
    WaterFlow2Micpt_3D(3,3,1,1)=0.95_r8
    TWaterPlantRoot2Soil_vr(2,1,1)=-0.06_r8
    call CorrectSaturatedThroughFlowM(1,0.5_r8,cells,axis,vol)
    if(abs(WaterFlow2Micpt_3D(3,2,1,1)+0.01_r8)>tol.or.abs(WaterFlow2Micpt_3D(1,2,1,2)-0.01_r8)>tol) &
      error stop 'shared donor or root reserve'
    print *, 'Saturated Darcy limits, bidirectional chains, shared faces and heat passed'
  end subroutine
''' + code + '''
end module
program check_outlets
  use fixture
  implicit none
  integer :: mode,n,side,tx,ty,tile,wetness
  real(r8) :: xn,mic,mac,before,expected,drop,conductivity
  real(r8), parameter :: water(3)=[0.0625_r8,0.125_r8,0.25_r8]
  real(r8), parameter :: k_local(3)=[0.001_r8,0.1_r8,1._r8]
  do mode=1,5
    call reset()
    use_ecosys_drainage=mode==4
    VLWatMicP1_vr(1,1,1)=1.e-6_r8
    VLWatMacP1_vr(1,1,1)=2.5e-8_r8
    ! Include the already accepted vertical inflow and outflow in the budget.
    WaterFlow2Macpt_3D(3,1,1,1)=1.67e-8_r8
    WaterFlow2Macpt_3D(3,2,1,1)=0.2e-8_r8
    before=1.e-6_r8+2.5e-8_r8+1.67e-8_r8-0.2e-8_r8
    if(mode==5)then
      call reset()
      before=0._r8
    endif
    do n=1,2
      do side=1,2
        xn=real(2*side-3,r8)
        tx=1;ty=1
        if(side==1.and.n==1)tx=2
        if(side==1.and.n==2)ty=2
        if(mode==3)then
          call VertBoundaryDrainM(60,13,n,1,1,1,tx,ty,1,1._r8,xn,1._r8,1._r8)
        else
          do tile=1,2
            expected=1._r8
            if(mode==2)expected=1.e-10_r8
            call DischargeOverWaterTable(60,13,n,1,1,1,tx,ty,1,.true.,.true., &
              1._r8,1._r8,0._r8,xn,expected,0._r8,IsNaturalOutlet=(tile==1))
          enddo
        endif
      enddo
    enddo
    call RemainingLiquidAfterFlows(1,1,1,mic,mac)
    if(abs(mic+mac+QDrain_col(1,1)-before)>1.e-18_r8) &
      error stop 'outlets overdraw the shared water inventory'
    if(abs(HeatDrain_col(1,1)-cpw*280._r8*QDrain_col(1,1))>1.e-15_r8) &
      error stop 'heat export does not match accepted liquid'
    if(abs(QDrainM_col(1,1)-QDrain_col(1,1))>1.e-18_r8.or. &
       abs(QDrain_cum_col(1,1)-QDrain_col(1,1))>1.e-18_r8.or. &
       abs(QDrainloss_vr(1,1,1)-QDrain_col(1,1))>1.e-18_r8)error stop 'drainage ledgers disagree'
    if(mode==2)then
      expected=16._r8*mGravAccelerat*1.e-10_r8/2._r8*dts_HeatWatTP
      if(abs(QDrain_col(1,1)-expected)>1.e-20_r8)error stop 'unlimited flux changed'
    endif
  enddo
  print *, 'Boundary drainage shared donor and heat budgets passed'

  ! Isolate conductivity from the head gradient and donor limit. At porosity
  ! 0.5 in 0.5 m3 of matrix, the three water volumes fill 25%, 50%, 100%.
  POROS_vr=0.5_r8
  VLSoilMicP_vr=0.5_r8
  HydroCond_3D=0._r8
  HydroCond_3D(1,76,1,1,1)=k_local(1)
  HydroCond_3D(1,51,1,1,1)=k_local(2)
  HydroCond_3D(1,1,1,1,1)=k_local(3)
  PSI_at_Sautration_vr=-0.001_r8
  do mode=1,2
    use_ecosys_drainage=mode==2
    drop=mGravAccelerat
    if(use_ecosys_drainage)drop=drop+0.001_r8
    do tile=1,2
      do wetness=1,3
        call reset()
        VLWatMicP1_vr(1,1,1)=water(wetness)
        call DischargeOverWaterTable(60,13,1,1,1,1,2,1,1,.true.,.false., &
          1._r8,1._r8,0._r8,-1._r8,1._r8,0._r8,IsNaturalOutlet=(tile==1))
        conductivity=k_local(wetness)
        if(mode==1.and.tile==2)conductivity=1._r8
        expected=drop*conductivity*dts_HeatWatTP/2._r8
        if(abs(QDrain_col(1,1)-expected)>1.e-13_r8*expected) &
          error stop 'incorrect micropore conductivity or outlet pressure'
        if(abs(HeatDrain_col(1,1)-cpw*280._r8*expected)>1.e-12_r8*expected*cpw*280._r8) &
          error stop 'incorrect heat export with moisture-dependent drainage'
      enddo
    enddo
  enddo
  print *, 'Natural and tile conductivity at three moisture levels passed'
  call check_throughflow()
end program
'''
    with tempfile.TemporaryDirectory(prefix='ecosim-boundary-budget-') as work:
        path = Path(work)
        (path / 'test.f90').write_text(fixture)
        subprocess.run(shlex.split(args.fc) + ['-ffree-line-length-none', '-fcheck=all',
                       str(path / 'test.f90'), '-o', str(path / 'test.x')], cwd=path, check=True)
        subprocess.run([str(path / 'test.x')], cwd=path, check=True)


if __name__ == '__main__':
    main()
