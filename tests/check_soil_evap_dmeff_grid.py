"""Exercise the production soil-grid reader with real NetCDF fixtures."""
import argparse
from pathlib import Path
import shlex
import subprocess
import tempfile

import netCDF4 as nc
import numpy as np
from check_phenology_phases import procedure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default='gfortran')
    parser.add_argument('--nf-config', type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    reader = procedure((root/'f90src/IOutils/readimod.F90').read_text(), 'ReadSoilEvapDMeff')
    adapter = '''module fixture
use iso_fortran_env,only:r8=>real64
use netcdf
implicit none
type file_desc_t
 integer::fh
end type
type Var_desc_t
 integer::unused
end type
type(file_desc_t)::grid_nfid
real(r8)::DMeff_initial=.25_r8
contains
subroutine PrintInfo(message)
character(len=*),intent(in)::message
end subroutine
subroutine endrun(message,line)
character(len=*),intent(in)::message
integer,intent(in),optional::line
print *,message
stop 1
end subroutine
subroutine check_ret(status,message)
integer,intent(in)::status
character(len=*),intent(in)::message
if(status/=nf90_noerr)call endrun(message//nf90_strerror(status))
end subroutine
subroutine check_var(file,name,desc,found)
type(file_desc_t),intent(in)::file
character(len=*),intent(in)::name
type(Var_desc_t),intent(out)::desc
logical,intent(out)::found
integer::varid
found=nf90_inq_varid(file%fh,name,varid)==nf90_noerr
end subroutine
subroutine ncd_getvar(file,name,index,value)
type(file_desc_t),intent(in)::file
character(len=*),intent(in)::name
integer,intent(in)::index
real(r8),intent(out)::value
real(r8)::values(1)
integer::varid
call check_ret(nf90_inq_varid(file%fh,name,varid),'varid')
call check_ret(nf90_get_var(file%fh,varid,values,start=[index],count=[1]),'read')
value=values(1)
end subroutine
'''
    program = '''
end module
program test
use fixture
implicit none
character(len=512)::filename
real(r8)::values(2)
integer::k
call get_command_argument(1,filename)
call check_ret(nf90_open(trim(filename),nf90_nowrite,grid_nfid%fh),'open')
do k=1,2
 call ReadSoilEvapDMeff(k,values(k))
enddo
call check_ret(nf90_close(grid_nfid%fh),'close')
write(*,'(A,2(1X,ES25.17))')'VALUES',values
end program
'''
    flags = lambda key: shlex.split(subprocess.check_output([str(args.nf_config), key], text=True))
    with tempfile.TemporaryDirectory(prefix='soil-evap-grid-') as tmp:
        work = Path(tmp)
        (work/'reader.f90').write_text(adapter + reader + program)
        subprocess.run([*shlex.split(args.fc), '-cpp', '-ffree-line-length-none', '-fcheck=all',
                        '-ffpe-trap=invalid,zero,overflow',
                        *flags('--fflags'), 'reader.f90', '-o', 'reader', *flags('--flibs')],
                       cwd=work, check=True)

        def fixture(name, values=None, dims=('ntopou',), dtype='f8', attrs=None, fill=None):
            path = work/(name+'.nc')
            with nc.Dataset(path, 'w') as ds:
                ds.createDimension('ntopou', 2)
                ds.createDimension('other', 2)
                if values is not None:
                    var = ds.createVariable('soil_evap_dmeff', dtype, dims, fill_value=fill)
                    var[:] = values
                    for key, value in (attrs or {}).items():
                        var.setncattr(key, value)
            return path

        good = [(fixture('absent'), [.25, .25]),
                (fixture('spatial', [0., .75]), [0., .75]),
                (fixture('large', [1., 8.]), [1., 8.]),
                (fixture('nan_sentinel', [.5, .75], attrs={'missing_value':np.nan}), [.5, .75]),
                (fixture('custom_fill_attribute_ignored', [9., .75], fill=9.), [9., .75]),
                (fixture('missing_attribute_ignored', [7., .75], attrs={'missing_value':7.}), [7., .75]),
                (fixture('packing_attributes_ignored', [.5, .75],
                         attrs={'scale_factor':2., 'add_offset':3.}), [.5, .75]),
                (fixture('missing_vector_ignored', [.5, .75],
                         attrs={'missing_value':[7., 8.]}), [.5, .75])]
        # Grid-axis validation belongs to case_preflight. Here NetCDF performs
        # numeric conversion and reports incompatible text reads itself.
        bad = [(fixture('negative', [-.1, .75]), 'finite and nonnegative'),
               (fixture('nan', [np.nan, .75]), 'finite and nonnegative'),
               (fixture('inf', [np.inf, .75]), 'finite and nonnegative'),
               (fixture('default_fill', [nc.default_fillvals['f8'], .75]), 'NetCDF fill'),
               (fixture('text', [b'0', b'1'], dtype='S1'), None)]
        for path, expected in good + bad:
            result = subprocess.run([str(work/'reader'), str(path)], capture_output=True, text=True)
            if isinstance(expected, list):
                assert result.returncode == 0, (path.name, result.stdout, result.stderr)
                actual = [float(v) for v in result.stdout.split('VALUES')[1].split()]
                assert actual == expected, (actual, expected)
            else:
                assert result.returncode != 0, (path.name, result.stdout, result.stderr)
                if expected is not None:
                    assert expected in result.stdout, (path.name, result.stdout, result.stderr)
        print(f'Passed {len(good)} fallback/spatial cases and {len(bad)} invalid-grid cases.')


if __name__ == '__main__':
    main()
