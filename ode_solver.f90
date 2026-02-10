!-----------------------------------------------------------------------
!Module: ode_solver
!-----------------------------------------------------------------------
!! By: Malida hecht
!! This module containes the subroutines for numerical solutions to solving
!! systems of ordinary differential equations.
!!----------------------------------------------------------------------
!! Included subroutines:
!! solve_runge_kutta_4
!!----------------------------------------------------------------------

module ode_solver
use types
implicit none
private

public :: solve_runge_kutta_4

interface
    function func(r, t, work) result(f)
        use types, only: dp
        real(dp), intent(in) :: r(:), t, work(:)
        real(dp), allocatable :: f(:)
    end function func
end interface

contains

!-----------------------------------------------------------------------
!! Subroutine: solve_runge_kutta_4
!-----------------------------------------------------------------------
!! By: Malida Hecht
!! This subroutine computes a system of ordinary differential equations
!! using the fourth order runge-kutta method. This works for any function
!! defined by user where initial conditions are defined in an array and other
!! parameters are provided in a work array. The subroutine returns
!! An array with dimensions  # parameters x # evaluations for each timestep.
!!----------------------------------------------------------------------
!! Input:
!! f            function        function used to solve runge kutta
!! r_i          array           array with initial conditions (m dimensions)
!! t_f          real            final time used to compute time step
!! work         array           array with any other parameters needed for fucntion
!! n_points     integer         number of time steps/evaluations (n)
!!----------------------------------------------------------------------
!! Output:
!! t            array           array of dimension n containing times from 0 to tf
!! r            array           m x n array containing parameters solved from runge
!!                              kutta at each time step
!-----------------------------------------------------------------------
subroutine solve_runge_kutta_4(f,r_i,t_f, work,n_points,t ,r)
    implicit none
    REAL(dp), INTENT(IN) ::r_i(:), t_f, work(:)
    INTEGER, INTENT(IN) :: n_points
    REAL(dp), INTENT(OUT), ALLOCATABLE :: t(:), r(:,:)
    REAl(dp), ALLOCATABLE :: k1(:),k2(:),k3(:),k4(:), r_sol(:)
    REAL(dp) :: h, t_sol, t_i
    INTEGER :: i , n_variables
    PROCEDURE(func) :: f
  
    n_variables = size(r_i)

    ! Check allocation status and allocate arrays
    IF (allocated(t)) THEN
        deallocate(t); allocate(t(1:n_points))
    ELSE 
        allocate(t(1:n_points))
    END IF

    IF (allocated(r)) THEN
        deallocate(r); allocate(r(1:n_variables,1:n_points))
    ELSE 
        allocate(r(1:n_variables,1:n_points))
    END IF

    IF (allocated(k1)) THEN
        deallocate(k1); allocate(k1(1:n_variables))
    ELSE 
        allocate(k1(1:n_variables))
    END IF

    
    IF (allocated(k2)) THEN
        deallocate(k2); allocate(k2(1:n_variables))
    ELSE 
        allocate(k2(1:n_variables))
    END IF

    
    IF (allocated(k3)) THEN
        deallocate(k3); allocate(k3(1:n_variables))
    ELSE 
        allocate(k3(1:n_variables))
    END IF

    
    IF (allocated(k4)) THEN
        deallocate(k4); allocate(k4(1:n_variables))
    ELSE 
        allocate(k4(1:n_variables))
    END IF


    IF (allocated(r_sol)) THEN
        deallocate(r_sol); allocate(r_sol(1:n_variables))
    ELSE 
        allocate(r_sol(1:n_variables))
    END IF
    
    t_i = 0._dp
    t = 0._dp

    h = t_f / n_points 
   
    ! Initialize r
    r_sol = r_i
    
    ! Initialize time
    t_sol = t_i
    
    ! Solve
    do i = 1,n_points
        ! Compute Runge Kutta Functions
        k1 = h * f(r_sol, t_sol, work)
        k2 = h * f(r_sol + 0.5_dp * k1, t_sol + 0.5 * h, work)
        k3 = h * f(r_sol + 0.5 * k2, t_sol + 0.5 * h, work)
        k4 = h * f(r_sol + k3, t_sol + h, work)
        ! Add Terms
        r_sol = r_sol + k1/6._dp + k2/3._dp + k3/3._dp + k4/6._dp
        ! Update Time
        t_sol = t_sol + h
        ! Save To Array
        t(i) = t_sol
        r(:, i) = r_sol  
        
    end do
    

end subroutine solve_runge_kutta_4

    
end module ode_solver