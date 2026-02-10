! Program: planets
! By: Malida Hecht
!-----------------------------------------------------------------------------
! This program solves the coupled second order ODE's describing planetary motion
! using  the 4th order runge kutta numerical solution method.
! Default parameters are  already provided but can be modified by reading a
! namelist file. Results are then written to a .dat file
!
!-----------------------------------------------------------------------------
program planets

use types
use read_write, only : read_input, write_results!, write_single_planet
use ode_solver, only : solve_runge_kutta_4
use mechanics, only : planets_ode, calculate_energy, angular_momentum !,single_planet_ode, &
                    !calculate_single_energy

implicit none

real(dp) :: work_array(1:3), initial_condition(1:8)!, initial_single(1:4)
real(dp) :: final_time
integer :: n_steps
real(dp), allocatable :: time(:), solution(:,:), energy(:), momentum(:)
character(len=1024) :: output_file

call read_input(work_array, initial_condition, final_time, n_steps, output_file)


! Debugging with single planet orbiting

!call solve_runge_kutta_4(single_planet_ode, initial_single, final_time,work_array,n_steps,time,solution)
!call calculate_single_energy(solution, work_array, time,energy)
!call write_single_planet('single.dat', time, solution, work_array, initial_single,energy)

! Two planets

call solve_runge_kutta_4(planets_ode, initial_condition, final_time, work_array, n_steps, time, solution )

call calculate_energy(time, solution, work_array, energy)
call angular_momentum(time, solution, work_array, momentum)

call write_results(output_file, time, solution, energy, momentum, work_array, initial_condition)


end program planets