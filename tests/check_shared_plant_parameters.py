"""Test all production shared scalar reads, signed values, integers and derivation.

Compile the actual parameter declarations and reader procedures with thin
NetCDF/log adapters. Optional --defaults-json exports exact compiled defaults.
"""
import argparse
import json
from pathlib import Path
import re
import shlex
import subprocess
import tempfile

from netCDF4 import Dataset
import numpy as np
from check_phenology_phases import procedure

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default='gfortran')
    parser.add_argument('--nf-config', type=Path, required=True)
    parser.add_argument('--defaults-json', type=Path)
    parser.add_argument('--vectors-json', type=Path)
    args = parser.parse_args()
    production = (ROOT/'f90src/Modelpars/PlantBGCPars.F90').read_text()
    reader = procedure(production, 'ReadSharedPlantParameters')
    readers = '\n'.join(procedure(production, name) for name in
                        ['ReadSharedPlantParameters','ReadSharedPlantParRealScalar','ReadSharedPlantParIntScalar',
                         'ReadSharedPlantParRealVector','ReadSharedPlantParIntVector','ReadSharedPlantParNumeric'])
    declarations = production[production.index('  implicit none'):production.index('  type, public :: plant_bgc_par_type')]
    fields = re.findall(r"call ReadSharedPlantParScalar\(ncid%fh,'([^']+)',(\w+)\)", reader)
    assert len(fields)==len({n for n,_ in fields})
    derived_all = re.findall(r'^\s+(\w+)\s*=', reader.split('! Derived controls')[1], re.M)
    def is_vector(name):
        return re.search(r'::\s*'+re.escape(name)+r'\(',declarations,re.I) is not None
    derived = [n for n in derived_all if not is_vector(n)]
    vector_fields = re.findall(r"call ReadSharedPlantParVector\(ncid%fh,'([^']+)',(\w+),(-?\d+)\)",reader)
    vector_names = [(n,v) for n,v,_ in vector_fields]+[(n,n) for n in derived_all if is_vector(n)]
    names = fields+[(n,n) for n in derived]
    source = '''module data_kind_mod
use iso_fortran_env,only:r8=>real64
end module
module DebugToolMod
contains
subroutine PrintInfo(message)
character(len=*),intent(in)::message
end subroutine
end module
module abortutils
integer,parameter::iulog=6
contains
subroutine endrun(message)
character(len=*),intent(in)::message
print *,message
stop 1
end subroutine
end module
module ncdio_pio
use netcdf
use abortutils
integer,parameter::ncd_nowrite=nf90_nowrite
type file_desc_t
 integer::fh
end type
contains
subroutine check_ret(status,message)
integer,intent(in)::status
character(len=*),intent(in)::message
if(status/=nf90_noerr)call endrun(message//nf90_strerror(status))
end subroutine
subroutine ncd_pio_openfile(ncid,filename,mode)
type(file_desc_t),intent(out)::ncid
character(len=*),intent(in)::filename
integer,intent(in)::mode
call check_ret(nf90_open(filename,mode,ncid%fh),'open')
end subroutine
subroutine ncd_pio_closefile(ncid)
type(file_desc_t),intent(in)::ncid
call check_ret(nf90_close(ncid%fh),'close')
end subroutine
end module
module shared_fixture
use data_kind_mod
use DebugToolMod
'''+declarations+'\ncontains\n'+readers+'''
subroutine FixtureIntVector(filename)
use ncdio_pio,only:file_desc_t,ncd_pio_openfile,ncd_pio_closefile,ncd_nowrite
character(len=*),intent(in)::filename
type(file_desc_t)::ncid
integer::values(0:2)=[10,20,30]
values=[10,20,30]
if(len_trim(filename)>0)then
 call ncd_pio_openfile(ncid,filename,ncd_nowrite)
 call ReadSharedPlantParVector(ncid%fh,'TestIntVector',values,0)
 call ncd_pio_closefile(ncid)
endif
write(*,'(A,1X,A,*(1X,ES25.17))')'VEC','TEST_INTVEC',real(values,r8)
end subroutine
end module
program check
use shared_fixture
implicit none
character(len=1024)::filename
integer::i
do i=1,command_argument_count()
 call get_command_argument(i,filename)
 call ReadSharedPlantParameters(trim(filename))
 write(*,'(A,1X,I0)')'CASE',i
'''+''.join(" write(*,'(A,1X,A,1X,ES25.17)')'PAR','"+n+"',real("+v+",r8)\n" for n,v in names)+''.join(" write(*,'(A,1X,A,*(1X,ES25.17))')'VEC','"+n+"',real("+v+",r8)\n" for n,v in vector_names)+'''
 call FixtureIntVector(trim(filename))
enddo
end program
'''
    config=str(args.nf_config.resolve())
    flags=lambda opt:shlex.split(subprocess.check_output([config,opt],text=True))
    with tempfile.TemporaryDirectory(prefix='ecosim-shared-plant-') as temp:
        work=Path(temp);(work/'check.F90').write_text(source)
        subprocess.run([*shlex.split(args.fc),'-cpp','-ffree-line-length-none','-fdefault-real-8','-fcheck=all',
                        *flags('--fflags'),'check.F90','-o','check',*flags('--flibs')],cwd=work,check=True)
        def run(paths, good=True):
            p=subprocess.run([str(work/'check'),*paths],capture_output=True,text=True)
            assert (p.returncode==0)==good,(paths,p.stdout,p.stderr)
            if not good:return p
            blocks=[]
            for line in p.stdout.splitlines():
                if line.startswith('CASE'):blocks.append({})
                elif line.startswith('VEC '):
                    pieces=line.split();blocks[-1][pieces[1]]=[float(x) for x in pieces[2:]]
                elif line.startswith('PAR '):
                    _,name,value=line.split();blocks[-1][name]=float(value)
            return blocks
        def fixture(label,values=None,dtype='f8',dims=(),fill=None,missing=None,unwritten=False):
            path=work/(label+'.nc')
            with Dataset(path,'w') as ds:
                if dims:ds.createDimension('pft',1)
                for name,value in (values or {}).items():
                    v=ds.createVariable(name,dtype,dims,fill_value=fill)
                    if not unwritten:v[:]=value
                    if missing is not None:v.missing_value=missing
            return str(path)
        def vector_fixture(label,values,dtype='f8',wrong_axis=False,lower=None,fill=None,missing=None,unwritten=False):
            path=work/(label+'.nc')
            indices={n:int(i) for n,_,i in vector_fields}
            with Dataset(path,'w') as ds:
                for name,value in values.items():
                    axis='npfts' if wrong_axis else 'shared_'+name
                    ds.createDimension(axis,len(value))
                    v=ds.createVariable(name,dtype,(axis,),fill_value=fill)
                    if not unwritten:v[:]=value
                    v.fortran_lower_bound=indices.get(name,0) if lower is None else lower
                    if missing is not None:v.missing_value=missing
            return str(path)
        empty=fixture('missing');defaults=run([''])[0]
        assert defaults['GrothStageNorm4VegetaPheno']==2. and defaults['GrothStageNorm4ReprodPheno']==.667
        assert defaults['SLA2']==-.33 and defaults['RTDPX']==0 and defaults['Days2CallFalseBreak']==10
        if args.defaults_json:
            args.defaults_json.parent.mkdir(parents=True,exist_ok=True)
            args.defaults_json.write_text(json.dumps({n:defaults[n] for n,_ in fields},indent=2)+'\n')
        if args.vectors_json:
            args.vectors_json.write_text(json.dumps({n:dict(lower=int(i),values=defaults[n]) for n,_,i in vector_fields},indent=2)+'\n')
        override=fixture('override',{'SLA2':-.5,'SSL2':0.,'SNL2':-.8,'RTDPX':0.,'VMXC':.03,'CURV':.6,
            'FCMassCO2BundleSheath_node':.1,'FWCLeaf':8.,'ZPLFM':.4,'ZPGRM':.6,'FSTK':.08,'ZSTX':.002,
            'Days2CallFalseBreak':7.,'HoursReq4LiterfalAftMature':1000.,'GrothStageNorm4VegetaPheno':1.5})
        states=run([override,empty]);z=states[0]
        assert z['SLA2']==-.5 and z['SSL2']==0 and z['Days2CallFalseBreak']==7
        np.testing.assert_allclose([z[k] for k in ['CURV2','CURV4','k_ligMM','FCMassHCO3BundleSheath_node','FWCBundlSheath','FWCMesophyll','ZPLFD','ZPGRD','FRTX','Aphol_ref']],
            [1.2,2.4,.003,.9,1.6,6.4,.6,.4,1/(1-(1-.08)**2),(2*.015-min(.002,.08*.015))*min(.002,.08*.015)],rtol=1e-15)
        assert states[1]==defaults,'A second read must restore every default, including derived values'
        all_fields=fixture('all_fields',{n:defaults[n] for n,_ in fields});assert run([all_fields])[0]==defaults
        integers=fixture('integer',{'Days2CallFalseBreak':0,'HoursReq4LiterfalAftMature':1000},dtype='i4')
        assert run([integers])[0]['Days2CallFalseBreak']==0
        integer_real=fixture('integer_real',{'VMXC':2},dtype='i4');assert run([integer_real])[0]['VMXC']==2
        for dtype in ['i1','i2','i8']:
            typed=fixture('signed_'+dtype,{'VMXC':2,'Days2CallFalseBreak':7},dtype=dtype)
            assert run([typed])[0]['Days2CallFalseBreak']==7
        single=fixture('single',{'SLA2':-.5},dtype='f4');assert run([single])[0]['SLA2']==-.5
        bad=[fixture('nan',{'SLA2':np.nan}),fixture('infinite',{'SLA2':np.inf}),fixture('array',{'SLA2':-.5},dims=('pft',)),
            fixture('text',{'SLA2':'x'},dtype='S1'),fixture('unwritten',{'SLA2':1},unwritten=True),
            fixture('float_unwritten',{'SLA2':1},dtype='f4',unwritten=True),fixture('int_unwritten',{'Days2CallFalseBreak':1},dtype='i4',unwritten=True),
            fixture('negative_fill',{'SLA2':-.5},fill=-.5),fixture('negative_missing',{'SLA2':-.5},missing=-.5),
            fixture('fractional_int',{'Days2CallFalseBreak':3.5}),fixture('int_overflow',{'Days2CallFalseBreak':2.**40}),
            fixture('zero_clock',{'GrothStageNorm4VegetaPheno':0}),fixture('negative_clock',{'GrothStageNorm4ReprodPheno':-1}),
            fixture('singular_geometry',{'FSTK':0})]
        bad.extend(fixture('unwritten_'+dtype,{'Days2CallFalseBreak':1},dtype=dtype,unwritten=True) for dtype in ['i1','i2','i8'])
        vv=vector_fixture('vectors',{'RCCZ':[-.1,0.,.2,.3],'FX2SH':[.2,.8],'kDCytof':[.01,.02]})
        z=run([vv,empty]);assert z[0]['RCCZ']==[-.1,0.,.2,.3] and z[0]['kDCytof']==[.01,.02]
        np.testing.assert_allclose(z[0]['FX2RT'],[.8,.2]);assert z[1]==defaults
        all_vectors=vector_fixture('all_vectors',{n:defaults[n] for n,_,_ in vector_fields});assert run([all_vectors])[0]==defaults
        iv=vector_fixture('integer_vector',{'TestIntVector':[0,-2,3]},dtype='i4');assert run([iv])[0]['TEST_INTVEC']==[0,-2,3]
        for dtype in ['i1','i2','i8']:
            iv=vector_fixture('integer_vector_'+dtype,{'TestIntVector':[0,-2,3]},dtype=dtype)
            assert run([iv])[0]['TEST_INTVEC']==[0,-2,3]
        bad.extend([
            fixture('vector_scalar',{'RCCZ':.1}),
            vector_fixture('short_vector',{'RCCZ':[.1,.2]}),
            vector_fixture('pft_axis',{'RCCZ':[.1,.2,.3,.4]},wrong_axis=True),
            vector_fixture('wrong_lower',{'RCCZ':[.1,.2,.3,.4]},lower=1),
            vector_fixture('fractional_lower',{'RCCZ':[.1,.2,.3,.4]},lower=.5),
            vector_fixture('nan_vector',{'RCCZ':[.1,np.nan,.3,.4]}),
            vector_fixture('inf_vector',{'RCCZ':[.1,.2,np.inf,.4]}),
            vector_fixture('fill_vector',{'RCCZ':[.1,-999.,.3,.4]},fill=-999.),
            vector_fixture('missing_vector',{'RCCZ':[.1,-999.,.3,.4]},missing=-999.),
            vector_fixture('unwritten_vector',{'RCCZ':[1,2,3,4]},unwritten=True),
            vector_fixture('int_fractional_vector',{'TestIntVector':[1,2.5,3]}),
            vector_fixture('int_overflow_vector',{'TestIntVector':[1,2**40,3]}),
            vector_fixture('int_unwritten_vector',{'TestIntVector':[1,2,3]},dtype='i4',unwritten=True)])
        rank_path=work/'rank2.nc'
        with Dataset(rank_path,'w') as ds:
            ds.createDimension('shared_RCCZ',4);ds.createDimension('extra',1)
            ds.createVariable('RCCZ','f8',('shared_RCCZ','extra'))[:]=.1
        bad.append(str(rank_path))
        attr_path=vector_fixture('array_metadata',{'RCCZ':[.1,.2,.3,.4]})
        with Dataset(attr_path,'a') as ds:ds['RCCZ'].fortran_lower_bound=[0,1]
        bad.append(attr_path)
        attr_path=vector_fixture('array_missing_metadata',{'RCCZ':[.1,.2,.3,.4]})
        with Dataset(attr_path,'a') as ds:ds['RCCZ'].missing_value=[-1.,-2.]
        bad.append(attr_path)
        optional_path=vector_fixture('optional_lower',{'RCCZ':[.1,.2,.3,.4]})
        with Dataset(optional_path,'a') as ds:ds['RCCZ'].delncattr('fortran_lower_bound')
        assert run([optional_path])[0]['RCCZ']==[.1,.2,.3,.4]
        for path in bad:run([path],good=False)
        print(f'PASS: {len(fields)} scalars, {len(vector_fields)} vectors; signed/zero and integer scalar/vector reads; lower-index/order checks; derived scalar and FX2RT relationships; default reset; {len(bad)} invalid inputs rejected')


if __name__=='__main__':main()
