program error_analysis
    use diff
    implicit none
    
    integer, parameter :: nsteps = 20
    real(8) :: k, T_zun, T0_1, T0_2
    real(8) :: h_values(nsteps), t_end
    real(8) :: error_euler_1(nsteps), error_euler_2(nsteps)
    real(8) :: error_heun_1(nsteps), error_heun_2(nsteps)
    real(8) :: error_midpoint_1(nsteps), error_midpoint_2(nsteps)
    real(8) :: error_rk4_1(nsteps), error_rk4_2(nsteps)
    real(8) :: error_pc4_1(nsteps), error_pc4_2(nsteps)
    integer :: i, nt
    real(8), allocatable :: t(:), x(:), x_exact(:)
    
    ! Parameters
    k = 0.1d0
    T_zun = -5.0d0
    T0_1 = 21.0d0
    T0_2 = -15.0d0
    t_end = 500.0d0
    
    ! Step sizes
    call logspace(10.0d0, 200.0d0, nsteps, h_values)
    
    ! Compute errors for both initial conditions
    do i = 1, nsteps
        nt = int(t_end / h_values(i)) + 1
        allocate(t(nt), x(nt), x_exact(nt))
        
        ! Generate time array
        call linspace(0.0d0, t_end, nt, t)
        
        ! Case 1: T0 = 21
        call euler(temp_deriv, T0_1, t, nt, x)
        call exact_solution(t, nt, x_exact, T0_1)
        error_euler_1(i) = maxval(abs(x - x_exact))
        
        call heun(temp_deriv, T0_1, t, nt, x)
        error_heun_1(i) = maxval(abs(x - x_exact))

        call midpoint(temp_deriv, T0_1, t, nt, x)
        error_midpoint_1(i) = maxval(abs(x - x_exact))

        call rku4(temp_deriv, T0_1, t, nt, x)
        error_rk4_1(i) = maxval(abs(x - x_exact))
        
        call pc4(temp_deriv, T0_1, t, nt, x)
        error_pc4_1(i) = maxval(abs(x - x_exact))
        
        ! Case 2: T0 = -15
        call euler(temp_deriv, T0_2, t, nt, x)
        call exact_solution(t, nt, x_exact, T0_2)
        error_euler_2(i) = maxval(abs(x - x_exact))
        
        call heun(temp_deriv, T0_2, t, nt, x)
        error_heun_2(i) = maxval(abs(x - x_exact))

        call midpoint(temp_deriv, T0_2, t, nt, x)
        error_midpoint_2(i) = maxval(abs(x - x_exact))

        call rku4(temp_deriv, T0_2, t, nt, x)
        error_rk4_2(i) = maxval(abs(x - x_exact))
        
        call pc4(temp_deriv, T0_2, t, nt, x)
        error_pc4_2(i) = maxval(abs(x - x_exact))
        
        deallocate(t, x, x_exact)
    end do

    open(unit=10, file='error_vs_h.dat', status='replace')
    write(10, *) '# h	error_euler_T0=21	error_heun_T0=21       error_midpoint_T0=21	error_rk4_T0=21 error_pc4_T0=21	error_euler_T0=-15	error_heun_T0=-15       error_midpoint_T0=-15	error_rk4_T0=-15	error_pc4_T0=-15'
    do i = 1, nsteps
        write(10, *) h_values(i), error_euler_1(i), error_heun_1(i), error_midpoint_1(i),&
                     error_rk4_1(i), error_pc4_1(i), error_euler_2(i), &
                     error_heun_2(i), error_midpoint_2(i), error_rk4_2(i), error_pc4_2(i)
    end do
    close(10)
    
contains

    function temp_deriv(T, tt) result(dTdt)
        real(8) :: dTdt
        real(8), intent(in) :: T, tt
        dTdt = -k * (T - T_zun)
    end function temp_deriv
    
    subroutine exact_solution(t, n, T_exact, T0)
        integer, intent(in) :: n
        real(8), intent(in) :: t(n), T0
        real(8), intent(out) :: T_exact(n)
        integer :: i
        do i = 1, n
            T_exact(i) = T_zun + exp(-k * t(i)) * (T0 - T_zun)
        end do
    end subroutine exact_solution
    
    subroutine linspace(a, b, n, arr)
        real(8), intent(in) :: a, b
        integer, intent(in) :: n
        real(8), intent(out) :: arr(n)
        integer :: i
        do i = 1, n
            arr(i) = a + (b - a) * (i - 1) / (n - 1)
        end do
    end subroutine linspace

    subroutine logspace(a, b, n, arr)
        real(8), intent(in) :: a, b
        integer, intent(in) :: n
        real(8), intent(out) :: arr(n)
        integer :: i
        real(8) :: log_a, log_b
        
        log_a = log10(a)
        log_b = log10(b)
        
        do i = 1, n
            arr(i) = 10.0d0**(log_a + (log_b - log_a) * (i - 1) / (n - 1))
        end do
    end subroutine logspace

end program error_analysis
