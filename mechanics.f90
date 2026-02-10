!-----------------------------------------------------------------------
!Module: mechanics
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This module contains the functions and subroutines needed to compute 
!! the mechanics of planetary orbits. 
!!----------------------------------------------------------------------
!! Included subroutines:
!! calculate_energy             subroutine to compute total energy of the
!!                              orbiting system
!! calculate_single_energy      subroutine to compute the total energy of
!!                              a single planet orbiting a primary
!! angular_momentum             subroutine to compute the magnitude of
!!                              total angular momentum of system
!!----------------------------------------------------------------------
!! Included functions:
!! single_planet_ode            function containing the ODE system of
!!                              equations describing a single planet orbiting
!!                              a primary
!! planets_ode                  function containing the ODE system of
!!                              equations describing two masses orbiting a 
!!                              primary
!-----------------------------------------------------------------------
module mechanics
use types
implicit none
private
public :: planets_ode, calculate_energy, angular_momentum!, single_planet_ode, calculate_single_energy

contains

function single_planet_ode(r,t,work) result(f)
    implicit none
    real(dp), intent(in) :: r(:), t, work(:)
    real(dp), allocatable :: f(:)
    REAL(dp) :: r1

    IF (ALLOCATED(f)) THEN
        DEALLOCATE(f)
        ALLOCATE(f(1:4))
    ELSE 
        ALLOCATE(f(1:4))
    END IF 

    r1 = sqrt( ( r(1) *r(1)) + (r(2) * r(2)) )

    f(1) = r(3)
    f(2) = r(4)
    f(3) = - work(1) * r(1) / r1**3._dp
    f(4) = - work(1) * r(2) / r1**3._dp
end function single_planet_ode


!-----------------------------------------------------------------------
!! function: planets_ode
!-----------------------------------------------------------------------
!! By Malida Hecht
!! This function is a system of first order differetnial equations
!! that describe the motion of two masses orbiting a primary.
!!----------------------------------------------------------------------
!! Input:
!! r        array   1 x 8 array containing x and y positions and velocities
!!                  of the two masses in x and y directions
!! work     array   1 x 3 array contianing the masses of the primary, 
!!                  planet 1 and planet 2
!!----------------------------------------------------------------------
!! Output:
!! f        array   1 x 8 array containing time derivatives of x and y positions
!!                  of the two masses, and time derivatives of the velocities
!!                  of the two masses in x and y directions
!-----------------------------------------------------------------------
function planets_ode(r, t, work) result(f)
    implicit none
    real(dp), intent(in) :: r(:), t, work(:)
    real(dp), allocatable :: f(:)
    REAL(dp) :: r1,r2, r12
    ! This is the function that will be sent to 
    ! solve_runge_kutta_4 as an argument.

    ! Your system of differential equation should 
    ! be defined here

    ! Make sure that the definition here matches
    ! your interface in the ode_solver module

    !Allocate f(:)
    IF (ALLOCATED(f)) THEN
        DEALLOCATE(f)
        ALLOCATE(f(1:size(r)))
    ELSE 
        ALLOCATE(f(1:size(r)))
    END IF 

    r1 = sqrt(r(1)*r(1) + r(2)*r(2))
    r2 = sqrt(r(3)*r(3) + r(4)*r(4))
    r12 = sqrt( (ABS(r(3)-r(1)))**2._dp + (ABS(r(4)-r(2)))**2._dp   )
    f(1) = r(5)
    f(2) = r(6)
    f(3) = r(7)
    f(4) = r(8)
    f(5) = - (work(1) * r(1)) / r1**3._dp - (work(3) * (r(1)-r(3))) / r12**3._dp 
    f(6) = - (work(1) * r(2)) / r1**3._dp - (work(3) * (r(2)-r(4))) / r12**3._dp 
    f(7) = - (work(1) * r(3)) / r2**3._dp - (work(2) * (r(3)-r(1))) / r12**3._dp 
    f(8) = - (work(1) * r(4)) / r2**3._dp - (work(2) * (r(4)-r(2))) / r12**3._dp
end function planets_ode

!-----------------------------------------------------------------------
!! Subroutine: calculate_energy
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This subroutine calculates the total energy of the planetary orbital
!! system.
!!----------------------------------------------------------------------
!! Input:
!! r        array   1 x 8 array containing x and y coordinates of mass1
!!                  and mass2 as well as their velocities in the x and y
!!                  directions
!! work    array    1 x 3 array containing primary mass, mass 1 and mass 2
!! t       array    1 x n array containing time from 0 to tf at n time steps
!!----------------------------------------------------------------------
!! Output:
!! energy  array    1 x n array containg total energy of the system
!!                  at each time t_n
!-----------------------------------------------------------------------
subroutine calculate_energy(t,r, work,energy)
    implicit none
    REAL(dp), INTENT(IN) :: r(:,:), work(:), t(:)
    REAL(dp), INTENT(OUT), allocatable :: energy(:)
    REAL(dp) :: r1, r2, r12 ,kinetic, potential
    INTEGER :: i

    !Allocate energy
    IF (allocated(energy)) THEN
        deallocate(energy)
        allocate(energy(1:size(t)))
    ELSE
        allocate(energy(1:size(t)))
    END IF

    DO i = 1, size(t)
        r1 = SQRT( r(1,i)* r(1,i) + r(2,i)*r(2,i) )
        r2 = SQRT( r(3,i)* r(3,i) + r(4,i)*r(4,i) )
        r12 = SQRT( (ABS( r(1,i) - r(3,i)) )**2._dp + (ABS(r(2,i) - r(4,i)))**2._dp )
        kinetic = 0.5_dp * work(2) * (r(5,i)* r(5,i) + r(6,i)* r(6,i) ) &
                    + 0.5_dp * work(3) * (r(7,i)* r(7,i) + r(8,i)* r(8,i) )
        potential = (work(1) * work(2)) / r1 + (work(1) * work(3)) / r2 &
                    + (work(2) * work(3)) / r12

        energy(i) = kinetic - potential
        
    END DO

end subroutine calculate_energy


!-----------------------------------------------------------------------
!! Subroutine: calculate_single_energy
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This sunroutine calculates the total energy of the system with one 
!! planet orbiting a primary.
!!----------------------------------------------------------------------
!! Input:
!! r        array   1 x 4 array containing x and y coordinates of mass1
!!                  and the velocity in the x and y  directions
!! work    array    1 x 3 array containing primary mass, mass 1 and mass 2 (mass 2 = 0)
!! t       array    1 x n array containing time from 0 to tf at n time steps
!!----------------------------------------------------------------------
!! Output:
!! energy  array    1 x n array containg total energy of the system
!!                  at each time t_n
!-----------------------------------------------------------------------
subroutine calculate_single_energy(r,work,t,energy)
    implicit none
    REAL(dp), INTENT(IN) :: r(:,:), work(:), t(:)
    REAL(dp), INTENT(OUT), allocatable :: energy(:)
    REAL(dp) :: r1, kinetic, potential
    INTEGER :: i

    !Allocate energy
    IF (allocated(energy)) THEN
        deallocate(energy)
        allocate(energy(1:size(t)))
    ELSE
        allocate(energy(1:size(t)))
    END IF

    DO i = 1, size(t)
        r1 = SQRT( r(1,i)* r(1,i) + r(2,i)*r(2,i) )

       kinetic = (0.5_dp * work(2)) * (r(3,i)*r(3,i) + r(4,i)*r(4,i)) 
     
       potential = (work(1) * work(2)) / r1 
       
        energy(i) = kinetic - potential 
        print*, energy(i)
    END DO
end subroutine calculate_single_energy

!-----------------------------------------------------------------------
!! Subroutine: angular_momentum
!-----------------------------------------------------------------------
!! By: Malida Hecht
!!
!! This subroutine computes the magnitude of the 
!! angular momentum for the two masses orbiting
!! a primary.
!!----------------------------------------------------------------------
!! Input:
!! r        array   1 x 8 array containing x and y coordinates of mass1
!!                  and mass2 as well as their velocities in the x and y
!!                  directions
!! work    array    1 x 3 array containing primary mass, mass 1 and mass 2
!! t       array    1 x n array containing time from 0 to tf at n time steps
!!----------------------------------------------------------------------
!! Output:
!! momentum  array      1 x n array containg magnitude of 
!!                      total angular momentum of system
!!                      at each time t_n
!! 
!-----------------------------------------------------------------------


subroutine angular_momentum(t, r, work, momentum)
    implicit none
    REAL(dp), INTENT(IN) :: r(:,:), work(:), t(:)
    REAL(dp), INTENT(OUT), ALLOCATABLE :: momentum(:)
    REAL(dp) :: momentum1, momentum2
    INTEGER :: i
    

    IF (allocated(momentum)) THEN
        deallocate(momentum)
        allocate(momentum(1:size(t)))
    ELSE
        allocate(momentum(1:size(t)))
    END IF



    DO i  = 1, size(t)
        momentum1 = work(2) * ( r(1,i) * r(6,i) - r(5,i) * r(2,i) )
        momentum2 = work(3) * ( r(3,i) * r(8,i) - r(7,i) * r(4,i) )
        momentum(i) = ABS(momentum1 + momentum2)
    END DO

end subroutine angular_momentum

   
end module mechanics