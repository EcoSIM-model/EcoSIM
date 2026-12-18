"""Compile crop-harvest retention and test HCUT, classification and C/N/P conservation."""
import argparse,os,re,subprocess,tempfile
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'f90src/Plant_bgc'
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--fc',default=os.environ.get('FC','gfortran'));args=parser.parse_args()
 text=(P/'StandDeadTransformMod.F90').read_text();math=(P/'PlantMathFuncMod.F90').read_text()
 bodies='\n'.join(re.search(r'  (?:logical function|subroutine) '+name+r'\(.*?  end (?:function|subroutine) '+name+r'\b',text,re.S).group() for name in ['IsHerbaceousCrop','UsesCropStubbleHarvest','RetainCropStubble'])
 bodies+='\n'+re.search(r'  pure function is_plant_woody_vascular\(.*?  end function is_plant_woody_vascular',math,re.S).group()
 fixture="""module fixture
 implicit none
 integer,parameter :: r8=kind(1.d0),NumPlantChemElms=3,ielmc=1,jsken=4
 integer,parameter :: iplt_annual=0,iplt_bryophyte=0,iphenotyp_evgreen=0,iharvtyp_grain=1,jharvtyp_terminate=1
 real(r8),parameter :: PICON=acos(-1._r8)
 type pheno
  integer :: iPlantPhenolPattern_pft(2)=0,iPlantPhenolType_pft(2)=0
  integer :: iPlantRootProfile_pft(2)=[1,2],iPlant2ndGrothPattern_pft(2)=[0,1]
  real(r8) :: StandingDeadKdCrop_pft(2)=[2.e-4_r8,6.e-4_r8]
 end type
 type morph
  real(r8) :: CanopyHeightDead_pft(2)=2._r8,StandDeadSurfArea_pft(2)=0._r8
  real(r8) :: StemSpecVolume_pft(2)=.001_r8,StubbleTurnoverKd_pft(2)=-1._r8
 end type
 type biomass
  real(r8) :: StandDeadCompKElms_pft(3,4,2)=0._r8,StandDeadStrutElms_pft(3,2)=0._r8
 end type
 type site
  real(r8) :: PlantPopuDead_pft(2)=0._r8
 end type
 type chemistry
  real(r8) :: PlantElmAllocMat4Litr(3,0:5,4,2)=0._r8
 end type
 type disturbance
  integer :: iHarvstType_pft(2)=1,jHarvstType_pft(2)=1
  real(r8) :: THIN_pft(2)=1._r8,CanopyCutProxy_pft(2)=[.4_r8,.1_r8]
 end type
 type parameters
  integer :: istalk=3
 end type
 type(pheno) :: plt_pheno
 type(morph) :: plt_morph
 type(biomass) :: plt_biom
 type(site) :: plt_site
 type(chemistry) :: plt_soilchem
 type(disturbance) :: plt_distb
 type(parameters) :: pltpar
 contains
 subroutine PrintInfo(message)
  character(*),intent(in) :: message
 end subroutine
"""+bodies+"""
end module
program test
 use fixture
 implicit none
 integer :: ne,m,nz
 real(r8) :: donor(3),before(3),after(3),height,population,expected(3),neighbors(3,4)
 do nz=1,2
  do ne=1,3
   do m=1,4
    plt_soilchem%PlantElmAllocMat4Litr(ne,3,m,nz)=real(ne+m,r8)/real(4*ne+10,r8)
   enddo
  enddo
 enddo
 do nz=1,2
  if(.not.UsesCropStubbleHarvest(nz))error stop 'maize/soybean category'
  height=plt_distb%CanopyCutProxy_pft(nz);population=7._r8
  donor=[100._r8,2._r8,.2_r8];before=donor
  neighbors=plt_biom%StandDeadCompKElms_pft(:,:,3-nz)
  call RetainCropStubble(nz,donor,height/2._r8,height,population)
  after=donor+sum(plt_biom%StandDeadCompKElms_pft(:,:,nz),dim=2)
  if(any(abs(before-after)>1.e-12_r8))error stop 'CNP conservation'
  expected=before*height/2._r8
  if(any(abs(plt_biom%StandDeadStrutElms_pft(:,nz)-expected)>1.e-12_r8))error stop 'retained mass'
  if(plt_morph%CanopyHeightDead_pft(nz)/=height)error stop 'HCUT initialization'
  if(plt_site%PlantPopuDead_pft(nz)/=population)error stop 'standing population'
  if(plt_morph%StandDeadSurfArea_pft(nz)<=0._r8)error stop 'standing area'
  if(plt_morph%StubbleTurnoverKd_pft(nz)/=plt_pheno%StandingDeadKdCrop_pft(nz))error stop 'crop rate'
  if(any(plt_biom%StandDeadCompKElms_pft(:,:,3-nz)/=neighbors))error stop 'neighbor changed'
  ! More stalk reserve enters at the same height without resetting its origin rate.
  plt_pheno%StandingDeadKdCrop_pft(nz)=.01_r8
  before=after
  call RetainCropStubble(nz,donor,0._r8,height,population)
  after=donor+sum(plt_biom%StandDeadCompKElms_pft(:,:,nz),dim=2)
  if(any(after/=before))error stop 'zero fraction'
 enddo
 plt_distb%CanopyCutProxy_pft(1)=0._r8
 if(UsesCropStubbleHarvest(1))error stop 'HCUT0 legacy path'
 plt_distb%CanopyCutProxy_pft(1)=.1_r8;plt_distb%THIN_pft(1)=.5_r8
 if(UsesCropStubbleHarvest(1))error stop 'partial population'
 plt_distb%THIN_pft(1)=1._r8;plt_distb%jHarvstType_pft(1)=0
 if(UsesCropStubbleHarvest(1))error stop 'nonterminating'
 plt_distb%jHarvstType_pft(1)=1;plt_distb%iHarvstType_pft(1)=2
 if(UsesCropStubbleHarvest(1))error stop 'whole-crop export'
 print *, 'PASS HCUT initialization,maize/soybean rates,standing area,C/N/P,neighbor andharvest exclusions'
end program
"""
 with tempfile.TemporaryDirectory(prefix='ecosim-crop-stubble-') as t:
  p=Path(t)/'test.f90';p.write_text(fixture);exe=p.with_suffix('.x')
  subprocess.run([args.fc,'-ffree-line-length-none','-fcheck=all',str(p),'-o',str(exe)],cwd=t,check=True)
  subprocess.run([str(exe)],cwd=t,check=True)
if __name__=='__main__':main()
