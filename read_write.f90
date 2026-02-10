!-----------------------------------------------------------------------
!Module: read_write
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! 
!! Contains the subroutines to read input for code from namelist file, or use
!! default parameters and subroutines to write output to file
!!----------------------------------------------------------------------
!! Included subroutines:
!! Read_input                assigns values to initial conditions and reads
!!                           variable values for initialization from namelist
!!                           if it exists when prompted by command line
!! Write_results             writes the time, x and y coordinates of each
!!                           mass, and the x and y components of velocity, total
!!                           energy and angular momentum  of each mass to an 
!!                           output .dat file for a system with two planets orbiting
!!                           a primary
!! write_single_planet       writes the time, x and y coordinates, the x and y 
!!                           components of velocity, total energy and angular 
!!                           momentum to an output .dat file for a single
!!                           planet system
!!----------------------------------------------------------------------

module read_write
use types
implicit none

private
public :: read_input, write_results!, write_single_planet

contains

!-----------------------------------------------------------------------
!! Subroutine: read_input
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This subroutine defines the parameters needed to solve the differential
!! equations.
!! The inital conditions, parameters and number of steps are defined for
!! default values.
!! The subroutine then checks if the user provided a namelist file when running
!! the program in the command line. If the  user provided a namelist,
!! the program will save namelist values to variable name.
!!----------------------------------------------------------------------
!! Output:
!! work_array            array      1 x 3 array containing primary mass and
!!                                  masses of two planets         
!! initial_condition     array      1 x 8 array containing initial x and y coordinates of each
!!                                  mass, and the x and y components of velocity
!! initial_single        array      1 x 4 array containing initial x and y coordinates and 
!!                                  x and y components of velocity
!! final_time            real       final time  for evaluating orbit
!! n_steps               integer    number of evaluations, determines time steps
!! output_file           string     name of output file
!-----------------------------------------------------------------------
subroutine read_input(work_array, initial_condition, final_time, n_steps, output_file)
    implicit none
    real(dp), intent(out) :: work_array(1:3)
    real(dp), intent(out) :: initial_condition(1:8)!, initial_single(1:4)
    real(dp), intent(out) :: final_time
    integer, intent(out) :: n_steps
    character(len=*), intent(out) :: output_file
    real(dp) :: primary_mass, planet_mass_1, planet_mass_2
    real(dp) :: initial_pos_1(1:2), initial_pos_2(1:2)
    real(dp) :: initial_vel_1(1:2), initial_vel_2(1:2)

    integer :: n_arguments, file_unit, ierror
    character(len = 200) :: namelist_file
    logical :: file_exists


    namelist /masses/ primary_mass, planet_mass_1, planet_mass_2
    namelist /initial_conditions/ initial_pos_1, initial_pos_2, initial_vel_1, initial_vel_2
    namelist /solution_parameters/ final_time, n_steps
    namelist /output/ output_file


    print *, 'This program computes the numerical result of the second order,'
    print *, 'coupled ODE describing planetary motion for two objects revolving'
    print *, 'around a primary.'
    print *, 'Default values are already provided in source code, and any changes'
    print *, 'to masses and initial parameters can be adjusted with a namelist file.'
    print *, 'the output will be written to a "" .dat file'

    ! Set default values
    primary_mass = 1._dp
    planet_mass_1 = 1._dp
    planet_mass_2 = 0._dp
    initial_pos_1 = [1.2_dp,0._dp] ! 1 for circular ! 1.---- for elliptical
    initial_pos_2 = [4._dp, 0._dp]
    initial_vel_1 = [0._dp,1._dp]
    initial_vel_2 = [0._dp,0._dp]
    final_time =1000._dp
    n_steps = 10000
    output_file = 'results.dat'

    ! get namelist file name from command line

    n_arguments = command_argument_count()
  
    IF (n_arguments == 1) THEN
        ! Verify if File exists
        CALL get_command_argument(1,namelist_file)
        INQUIRE(file = TRIM(namelist_file), exist =  file_exists)
    
        ! read namelists
        IF (file_exists) THEN
            OPEN(newunit = file_unit, file = namelist_file)
            ! Read namelist for masses
            READ(file_unit, nml=masses, iostat= ierror) 
            
            IF (ierror /= 0) THEN
                PRINT *, "Error Reading masses namelist."
                STOP 
            END IF
            ! Read namelist for initial conditions
            READ(file_unit, nml=initial_conditions, iostat = ierror)
            IF (ierror /= 0) THEN
                
                PRINT *, "Error Reading initial_conditions namelist."
                STOP 
            END IF
            !Read Namelist for solution parameters
            READ(file_unit, nml=solution_parameters, iostat = ierror)
            IF (ierror .NE. 0) THEN
                PRINT *, "Error Reading Solution_parameters namelist."
                STOP
            END IF
            !Read Namelist for output
            READ(file_unit, nml=output, iostat = ierror)
            IF (ierror .NE. 0) THEN  
                PRINT *, "Error Reading output namelist."
                STOP 
            END IF
        
            CLOSE(file_unit)
        ELSE
            PRINT *, namelist_file, 'File not found.'
            STOP 
        END IF 
    ELSE IF (n_arguments .NE. 0) THEN
        PRINT *, 'Too many files, the program can only take up to one file only'
        PRINT *, 'See details in README.md'
        STOP 
    END IF


    ! You can follow what we did in class during the namelist example
    ! The code is in the class repository

    work_array = [primary_mass, planet_mass_1, planet_mass_2]
   ! initial_single = [initial_pos_1, initial_vel_1]
    initial_condition = [initial_pos_1, initial_pos_2, initial_vel_1, initial_vel_2]


end subroutine read_input


!-----------------------------------------------------------------------
!! Subroutine: write_single_planet
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!----------------------------------------------------------------------
!! This subroutine writes the time, x-coordinate , y- coordinate, and energy 
!! solutions to the planetary motion system of equations to a results file.
!!----------------------------------------------------------------------
!! Input:
!! filename             string     name of output file
!! time                 array      1 x n array containing time and time steps from
!!                                 0 to tf
!! solution             array      4 x n array containing x and y coordinates and 
!!                                 x and y components of velocity at each time step
!!                                 after evaluation
!! energy               array      1 x n array containing total energy of system
!!                                 at each time step
!! work_array           array      1 x 3 array containing primary mass and
!!                                 masses of two planets         
!! initial_condition    array      1 x 4 array containing initial x and y coordinates and 
!!                                 x and y components of velocity
!-----------------------------------------------------------------------
subroutine write_single_planet(filename, time, solution,work_array, initial_condition,energy)

    implicit none
    CHARACTER(len = *), INTENT(IN) :: filename
    REAL(dp), INTENT(IN) :: time(:), solution(:,:), work_array(:), initial_condition(:), energy(:)
    INTEGER :: i, unit

    OPEN(newunit = unit,file = trim(filename))
    
    WRITE(unit,*) 'primary mass:', work_array(1), 'mass of planet:', work_array(2)
    WRITE(unit,'(4a28)') 'time', 'x-position', 'y-position', 'energy'

    
    DO i = 1, size(time)
        WRITE(unit,*) time(i), solution(1,i), solution(2,i), energy(i)
    END DO

    CLOSE(unit)
end subroutine write_single_planet


!-----------------------------------------------------------------------
!! Subroutine: Write_results
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This subroutine writes the time, evaluated x and y coordinates for each mass
!! at each time step, as well as the total energy, and angular momentum
!! for each mass
!!----------------------------------------------------------------------
!! Input:
!! momentum            array       1 x n array containing magnitude of  total angular 
!!                                  momentum at each time step
!! filename             string     name of output file
!! time                 array      1 x n array containing time and time steps from
!!                                 0 to tf
!! solution             array      8 x n array containing x and y coordinates and 
!!                                 x and y components of velocity at each time step
!!                                 after evaluation
!! energy               array      1 x n array containing total energy of system
!!                                 at each time step
!! work_array           array      1 x 3 array containing primary mass and
!!                                 masses of two planets         
!! initial_condition    array      1 x 8 array containing initial x and y coordinates and 
!!                                 x and y components of velocity
!-----------------------------------------------------------------------
subroutine write_results(filename, time, solution, energy, momentum,  work_array, initial_condition)
    implicit none
    CHARACTER(len = *), INTENT(IN) :: filename
    REAL(dp), INTENT(IN) :: time(:), solution(:,:), energy(:), momentum(:),  work_array(:), initial_condition(:)
    INTEGER :: i, unit

    OPEN(newunit = unit,file = trim(filename))

    ! Write a header including the parameter values
    WRITE(unit,*) 'Primary Mass:' , work_array(1) , 'Mass 1:', work_array(2), 'Mass 2:' , work_array(3) 
    ! Write results to file

        WRITE(unit, '(7a28)') 'time' , 'x_1' , 'y_1' , 'x_2' , 'y_2' , 'energy' , 'total angular momentum'
        DO i = 1, size(time)
            WRITE(unit,'(7e28.6)') time(i), solution(1,i), solution(2,i), solution(3,i), solution(4,i), &
                                         energy(i), momentum(i)
        END DO

    CLOSE(unit)
end subroutine write_results


end module read_write
