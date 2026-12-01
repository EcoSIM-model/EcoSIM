"""Exercise sink-driven seedling axis growth and its gate.

Compile the production SeedlingAxisGrowth subroutine and the SeedlingAxisActive
expression (PlantBranchMod) with isolated state. A buried seedling axis grows
at a rate set by seed-zone degree-days above HYP_TB (flat above the plateau) and
seed-zone water potential, so the degree-days to emerge from a given depth do
not depend on temperature or on the size of the reserve; the reserve, maintenance
and N,P only cap it. The gate is true only for the main branch of an unemerged
plant whose hypocotyl is at or below the seed depth: a resprout keeping its
established height, a non-main branch and an emerged plant are outside it.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    start = text.index('  subroutine SeedlingAxisGrowth(')
    stop = text.index('  end subroutine SeedlingAxisGrowth', start)
    growth = text[start:stop] + '  end subroutine SeedlingAxisGrowth\n'
    sub = text.index('  logical function SeedlingAxisActive(NZ,NB)')
    start = text.index('  SeedlingAxisActive = ', sub)
    stop = text.index('  end associate', start)
    gate = text[start:stop].replace('SeedlingAxisActive', 'active', 1)
    pars = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    consts = [l for l in pars.splitlines() if 'SeedlingTempPlateau =' in l or 'SeedlingPSIBase =' in l]
    assert len(consts) == 2, consts
    fixture = r'''
module axis_fixture
  ! Description:
  ! Constants and helpers needed by the extracted production statements.
  use iso_fortran_env, only: r8 => real64
  implicit none
  integer, parameter :: NumPlantChemElms=3, ielmc=1, ielmn=2, ielmp=3, ipltcal_Emerge=1
CONSTS
contains
  subroutine PrintInfo(msg)
  ! Description:
  ! Stand-in for the model logger.
  character(len=*), intent(in) :: msg
  end subroutine PrintInfo
  real(r8) function AZMAX1(x)
  ! Description:
  ! Non-negative part.
  real(r8), intent(in) :: x
  AZMAX1=max(x,0._r8)
  end function AZMAX1
GROWTH
end module axis_fixture

program seedling_axis_test
  ! Description:
  ! Hourly sink-driven axis growth and its gate.
  use axis_fixture
  implicit none
  real(r8), parameter :: PP=8._r8, SLM=8._r8, Y=0.6_r8, rN=0.05_r8, rP=0.005_r8, RTT=8.e-4_r8, TB=10._r8
  real(r8), parameter :: Big=1.e6_r8
  real(r8) :: G(3), R, D, dd15, dd25, h
  integer :: MainBranchNum_pft(1), iPlantCalendar_brch(1,2,1), NZ, NB
  real(r8) :: HypocotHeight_pft(1), SeedDepth_pft(1)
  logical :: active

  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(G(ielmc),RTT*10._r8/24._r8*PP/SLM,'demand: structural C = degree-days x HYP_RTT x PP/HYP_SLM')
  call near(D,G(ielmc),'unlimited supply: growth equals the reported demand')
  call near(R,G(ielmc)*(1._r8-Y)/Y,'growth respiration at the axis yield')
  call near(G(ielmn),G(ielmc)*rN,'axis N at tissue N:C')
  call near(G(ielmp),G(ielmc)*rP,'axis P at tissue P:C')

  dd15=degdays(15._r8); dd25=degdays(25._r8)
  call near(dd15,dd25,'degree-days to 5 cm do not depend on temperature',1.e-6_r8)
  call near(dd15,0.05_r8/RTT,'degree-days to 5 cm = depth / HYP_RTT',1.e-6_r8)

  call SeedlingAxisGrowth(35._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D); h=G(ielmc)
  call SeedlingAxisGrowth(30._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(h,G(ielmc),'rate flat above the temperature plateau')
  call SeedlingAxisGrowth(9._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(G(ielmc)+R,0._r8,'no growth below the base temperature')
  call near(D,0._r8,'no demand below the base temperature')

  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D); h=G(ielmc)
  call SeedlingAxisGrowth(20._r8,0.5_r8*SeedlingPSIBase,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(G(ielmc),0.5_r8*h,'half rate halfway to the base water potential')
  call SeedlingAxisGrowth(20._r8,1.2_r8*SeedlingPSIBase,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(G(ielmc),0._r8,'no growth below the base water potential')

  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,R,G,D); h=G(ielmc)
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,1.e3_r8,Big,Big,R,G,D)
  call near(G(ielmc),h,'rate independent of the size of the supply when not limiting')
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,1.e-4_r8,Big,Big,R,G,D)
  call near(R,1.e-4_r8,'supply-limited: growth respiration equals the available oxidation')
  call near(D,RTT*10._r8/24._r8*PP/SLM,'demand is reported before the supply limit')
  call check(G(ielmc)<D,'supply-limited growth falls below the demand')
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,1.e-6_r8,Big,R,G,D)
  call near(G(ielmn),1.e-6_r8,'N-limited: axis N equals the non-structural N')
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,1.e-8_r8,R,G,D)
  call near(G(ielmp),1.e-8_r8,'P-limited: axis P equals the non-structural P')
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,PP,SLM,Y,rN,rP,0._r8,Big,Big,R,G,D)
  call near(G(ielmc)+R,0._r8,'no growth when maintenance takes all the oxidation')
  call SeedlingAxisGrowth(20._r8,0._r8,RTT,TB,0._r8,SLM,Y,rN,rP,Big,Big,Big,R,G,D)
  call near(G(ielmc)+R,0._r8,'no growth without live plants')

  NZ=1; MainBranchNum_pft=1; SeedDepth_pft=0.04_r8
  NB=1; iPlantCalendar_brch=0; HypocotHeight_pft=0.01_r8
GATE
  call check(active,'gate open for a buried seedling axis')
  HypocotHeight_pft=0.05_r8
GATE
  call check(.not.active,'gate closed for a resprout keeping its established height')
  HypocotHeight_pft=0.01_r8; NB=2
GATE
  call check(.not.active,'gate closed for a non-main branch')
  NB=1; iPlantCalendar_brch(ipltcal_Emerge,1,1)=120
GATE
  call check(.not.active,'gate closed after emergence')
  print '(a)','PASS seedling axis growth'
contains
  real(r8) function degdays(T)
  ! Description:
  ! Degree-days above TB to grow a 5 cm axis at constant temperature T.
  real(r8), intent(in) :: T
  real(r8) :: H, RR, DD, GG(3)
  integer :: n
  H=0._r8; n=0
  do while(H<0.05_r8)
    call SeedlingAxisGrowth(T,0._r8,RTT,TB,PP,SLM,Y,rN,rP,Big,Big,Big,RR,GG,DD)
    H=H+SLM*GG(ielmc)/PP; n=n+1
  enddo
  degdays=(T-TB)/24._r8*real(n,r8)-(H-0.05_r8)/RTT
  end function degdays
  subroutine near(a,b,msg,tol)
  ! Description:
  ! Fail unless a and b agree to relative tol (default 1e-10; hourly sums use 1e-6).
  real(r8), intent(in) :: a,b
  character(len=*), intent(in) :: msg
  real(r8), intent(in), optional :: tol
  real(r8) :: t
  t=1.e-10_r8; if(present(tol))t=tol
  if(abs(a-b)>t*max(1._r8,abs(a),abs(b)))then
    print *, 'FAIL ', msg, a, b; error stop 1
  endif
  print '(a)', 'ok  '//msg
  end subroutine near
  subroutine check(ok,msg)
  ! Description:
  ! Fail unless ok.
  logical, intent(in) :: ok
  character(len=*), intent(in) :: msg
  if(.not.ok)then
    print *, 'FAIL ', msg; error stop 1
  endif
  print '(a)', 'ok  '//msg
  end subroutine check
end program seedling_axis_test
'''
    fixture = fixture.replace('CONSTS', '\n'.join(consts)).replace('GROWTH', growth).replace('GATE', gate.rstrip('\n'))
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / 'axis_test.F90'
        src.write_text(fixture)
        exe = Path(tmp) / 'axis_test'
        subprocess.run([args.fc, '-ffree-line-length-none', '-o', str(exe), str(src)], check=True, cwd=tmp)
        subprocess.run([str(exe)], check=True, cwd=tmp)


if __name__ == '__main__':
    main()
