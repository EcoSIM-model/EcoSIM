program PlantChemNameTest
  ! Description:
  ! Check that the &plant_chem reader requires unique chemical names,
  ! counting default names. With argument "ok", three distinct names (one
  ! defaulted) are accepted. With argument "dup", a user name X_2 on
  ! chemical 1 collides with unnamed chemical 2's default and must stop
  ! the run with the duplicate-name message.
  use fileUtil,           only: ecosim_namelist_buffer_size
  use PlantChemConfigMod, only: ReadPlantChemNamelist, NumPlantChems, PlantChemName
  use abortutils,         only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemNameTest'
  character(len=1), parameter :: nl=new_line('a')
  character(len=ecosim_namelist_buffer_size) :: nml_buffer
  character(len=8) :: mode

  call get_command_argument(1,mode)
  IF(trim(mode).EQ.'dup')THEN
    nml_buffer='&plant_chem'//nl//"plant_chem_num=2"//nl//"plant_chem_name='X_2'"//nl//'/'//nl
    call ReadPlantChemNamelist(nml_buffer)
    write(iulog,*)'FAILED: duplicate name was accepted'
    error stop 1
  ELSE
    nml_buffer='&plant_chem'//nl//"plant_chem_num=3"//nl//"plant_chem_name='A','',''"//nl//'/'//nl
    call ReadPlantChemNamelist(nml_buffer)
    IF(NumPlantChems.NE.3 .OR. PlantChemName(1).NE.'A' .OR. PlantChemName(2).NE.'X_2' &
      .OR. PlantChemName(3).NE.'X_3')THEN
      write(iulog,*)'FAILED: unique names were not read as expected'
      error stop 1
    ENDIF
    write(iulog,*)'PlantChemNameTest passed'
  ENDIF
end program PlantChemNameTest
