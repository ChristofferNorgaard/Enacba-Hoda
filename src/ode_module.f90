module ode_system
    implicit none
    ! Define the variables needed by the derivative function here
    real(8) :: k_param   ! We rename this slightly to avoid confusion
    real(8) :: T_env     ! This will store T_env
    real(8) :: A_param
    real(8) :: delta_param

contains
    ! Move the function here
    function temp_deriv(T, tt) result(dTdt)
        real(8) :: dTdt
        real(8), intent(in) :: T, tt
        
        ! Use the module variables k_param and T_env
        dTdt = -k_param * (T - T_env)
    end function temp_deriv

    function temp_derivA(T, tt) result(dTdt)
        real(8) :: dTdt
        real(8), intent(in) :: T, tt
        real(8), parameter :: pi = 3.141592653589793d0
        
        dTdt = -k_param * (T - T_env) + A_param * sin(2.0d0 * pi * (tt - delta_param) / 24.0d0)
    end function temp_derivA


    subroutine exact_solution(t, n, T_exact, T0)
        integer, intent(in) :: n
        real(8), intent(in) :: t(n), T0
        real(8), intent(out) :: T_exact(n)
        integer :: j
        do j = 1, n
            T_exact(j) = T_env + exp(-k_param * t(j)) * (T0 - T_env)
        end do
    end subroutine exact_solution
end module ode_system
