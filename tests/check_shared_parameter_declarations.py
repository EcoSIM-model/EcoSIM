"""Guard file-driven shared parameters against constants and local import shadows.

Scan production sources only. Historical experiment snapshots remain immutable
records of the source used by those runs. Independent microbial parameters with
similar names belong to their own module and are not plant imports.
"""
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]


def split_top(text, separator=','):
    """Split a Fortran statement outside strings, parentheses and array brackets."""
    pieces=[];start=0;depth=0;quote=None
    for i,char in enumerate(text):
        if quote:
            if char==quote:quote=None
        elif char in "\"'":quote=char
        elif char in '([':depth+=1
        elif char in ')]':depth-=1
        elif char==separator and depth==0:
            pieces.append(text[start:i]);start=i+1
    return pieces+[text[start:]]


def statements(text):
    """Join free-form continuations and remove comments without dropping strings."""
    pending='';start=0
    for line_number,line in enumerate(text.splitlines(),1):
        if line.lstrip().startswith('#'):continue
        quote=None
        for i,char in enumerate(line):
            if quote:
                if char==quote:quote=None
            elif char in "\"'":quote=char
            elif char=='!':line=line[:i];break
        line=line.strip()
        if not line:continue
        if not pending:start=line_number
        pending+=' '+line.lstrip('&').rstrip('&')
        if line.endswith('&'):continue
        for statement in split_top(pending,';'):
            if statement.strip():yield start,statement.strip()
        pending=''


def scan(text, shared):
    """Collect typed declarations and direct import bindings by lexical scope."""
    scope=[];imports={};declarations=[];type_depth=0
    for line,statement in statements(text):
        module=re.match(r'module\s+(?!procedure\b)(\w+)',statement,re.I)
        if module:scope=[module[1].lower()]
        proc=re.match(r'(?:(?:recursive|pure|elemental|impure|real\([^)]*\)|integer|logical)\s+)*(?:subroutine|function)\s+(\w+)',statement,re.I)
        if proc:scope.append(proc[1].lower())
        if re.match(r'end\s*(subroutine|function)\b',statement,re.I):
            if scope:scope.pop()
            continue
        if re.match(r'end\s*module\b',statement,re.I):scope=[];continue
        if re.match(r'type\b[^(:]*::',statement,re.I):type_depth+=1;continue
        if re.match(r'end\s*type\b',statement,re.I):type_depth-=1;continue
        if type_depth:continue
        use=re.match(r'use\b\s*(?:,\s*non_intrinsic\s*)?(?:::)?\s*plantbgcpars\b(.*)',statement,re.I)
        if use:
            tail=use[1].strip().lstrip(',').strip();only=re.match(r'only\s*:\s*(.*)',tail,re.I)
            bindings={} if only else {name:name for name in shared}
            for item in split_top(only[1] if only else tail):
                pair=[x.strip().lower() for x in item.split('=>')]
                if len(pair)==2 and pair[1] in shared:
                    bindings.pop(pair[1],None);bindings[pair[0]]=pair[1]
                elif len(pair)==1 and pair[0] in shared:bindings[pair[0]]=pair[0]
            imports.setdefault(tuple(scope),{}).update(bindings)
        typed=re.match(r'(real(?:\s*\([^)]*\)|\*\d+)?|integer(?:\s*\([^)]*\)|\*\d+)?|double\s+precision|logical|complex)\b',statement,re.I)
        if typed and '::' in statement:
            prefix,tail=statement.split('::',1);parameter=bool(re.search(r'\bparameter\b',prefix,re.I))
        elif re.match(r'parameter\s*\(',statement,re.I):
            tail=statement[statement.index('(')+1:statement.rindex(')')];parameter=True
        else:continue
        for item in split_top(tail):
            name=re.match(r'\s*(\w+)',item)
            if name:declarations.append(dict(name=name[1].lower(),scope=tuple(scope),line=line,parameter=parameter))
    issues=[]
    for declaration in declarations:
        name=declaration['name'];where=declaration['scope'];bindings={}
        for i in range(1,len(where)+1):bindings.update(imports.get(where[:i],{}))
        if name in shared and declaration['parameter']:
            issues.append(dict(**declaration,reason='file-driven shared name declared PARAMETER'))
        if name in bindings:
            issues.append(dict(**declaration,reason='local declaration shadows import of '+bindings[name]))
    return issues,declarations


def check_scanner():
    """Exercise module, procedure, alias and multiline forms that can evade builds."""
    names={'vmxc','curv'}
    text='''module sample
use PlantBGCPars, only: &
 local_rate => VMXC, CURV
contains
subroutine evaluate()
real(r8),parameter :: CURV=0.7_r8
real(r8) :: local_rate
end subroutine evaluate
end module sample'''
    issues,_=scan(text,names)
    assert len(issues)==3,issues  # constant plus both local shadows
    issues,_=scan('module unrelated\nreal(r8)::VMXC\nend module unrelated',names)
    assert not issues
    issues,_=scan('module owner\nuse PlantBGCPars\ntype :: item\nreal(r8)::VMXC\nend type\nend module owner',names)
    assert not issues  # A type component is not a local shadow.
    issues,_=scan('module m\nuse :: PlantBGCPars, only: VMXC\ncontains\nsubroutine s()\nreal(r8)::VMXC\nend subroutine\nend module',names)
    assert len(issues)==1,issues


def main():
    check_scanner()
    owner=ROOT/'f90src/Modelpars/PlantBGCPars.F90'
    shared={name.lower() for name in re.findall(r"call\s+ReadSharedPlantPar(?:Scalar|Vector)\([^,]+,\s*['\"]([^'\"]+)['\"]",owner.read_text(),re.I)}
    assert shared,'No file-driven shared parameter registry found'
    issues=[];owner_declarations=[];files=[]
    for folder in [ROOT/'f90src',ROOT/'drivers']:
        for path in sorted(folder.rglob('*')):
            if path.suffix.lower()!='.f90':continue
            files.append(path);found,declarations=scan(path.read_text(errors='replace'),shared)
            issues.extend((path,issue) for issue in found)
            if path==owner:
                owner_declarations=[d for d in declarations if d['scope']==('plantbgcpars',) and d['name'] in shared]
    declared=[d['name'] for d in owner_declarations]
    assert set(declared)==shared and len(declared)==len(shared),'Shared inputs need one mutable declaration in PlantBGCPars'
    for path,issue in issues:
        print(f'{path.relative_to(ROOT)}:{issue["line"]}: {issue["name"]}: {issue["reason"]}')
    assert not issues,f'{len(issues)} shared parameter declaration/import conflicts'
    print(f'PASS: {len(shared)} mutable file-driven parameters; {len(files)} production source files; no PARAMETER declarations or direct-import shadows')


if __name__=='__main__':main()
