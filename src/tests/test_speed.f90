program execution_time_analysis
    use diff
    implicit none
    
    integer, parameter :: nsteps = 8
    real(8) :: k, T_zun, T0_1, T0_2
    real(8) :: h_values(nsteps), t_end
    real(8) :: time_euler_1(nsteps), time_euler_2(nsteps)
    real(8) :: time_heun_1(nsteps), time_heun_2(nsteps)
    real(8) :: time_midpoint_1(nsteps), time_midpoint_2(nsteps)
    real(8) :: time_rk4_1(nsteps), time_rk4_2(nsteps)
    real(8) :: time_pc4_1(nsteps), time_pc4_2(nsteps)
    real(8) :: time_rkf_1(nsteps), time_rkf_2(nsteps)
    real(8) :: error_euler_1(nsteps), error_euler_2(nsteps)
    real(8) :: error_heun_1(nsteps), error_heun_2(nsteps)
    real(8) :: error_midpoint_1(nsteps), error_midpoint_2(nsteps)
    real(8) :: error_rk4_1(nsteps), error_rk4_2(nsteps)
    real(8) :: error_pc4_1(nsteps), error_pc4_2(nsteps)
    real(8) :: error_rkf_1(nsteps), error_rkf_2(nsteps)
    integer :: i, nt, npts
    real(8), allocatable :: t(:), x(:), x_exact(:), t_rkf(:), x_rkf(:)
    real(8) :: tol_values(nsteps)
    real(8) :: start_time, end_time
    
    ! Parameters
    k = 0.1d0
    T_zun = -5.0d0
    T0_1 = 21.0d0
    T0_2 = -15.0d0
    t_end = 500.0d0
    
    ! Step sizes for fixed methods
    h_values = [10.0d0, 5.0d0, 2.5d0, 1.25d0, 0.625d0, 0.3125d0, 0.15625d0, 0.078125d0]
    
    ! Tolerances for adaptive method
    call logspace(1.0d-1, 1.0d-6, nsteps, tol_values)
    
    ! Fixed step methods
    do i = 1, nsteps
        nt = int(t_end / h_values(i)) + 1
        allocate(t(nt), x(nt), x_exact(nt))
        call linspace(0.0d0, t_end, nt, t)
        
        ! Case 1: T0 = 21
        call cpu_time(start_time)
        call euler(temp_deriv, T0_1, t, nt, x)
        call cpu_time(end_time)
        time_euler_1(i) = end_time - start_time
        call exact_solution(t, nt, x_exact, T0_1)
        error_euler_1(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call heun(temp_deriv, T0_1, t, nt, x)
        call cpu_time(end_time)
        time_heun_1(i) = end_time - start_time
        error_heun_1(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call midpoint(temp_deriv, T0_1, t, nt, x)
        call cpu_time(end_time)
        time_midpoint_1(i) = end_time - start_time
        error_midpoint_1(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call rku4(temp_deriv, T0_1, t, nt, x)
        call cpu_time(end_time)
        time_rk4_1(i) = end_time - start_time
        error_rk4_1(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call pc4(temp_deriv, T0_1, t, nt, x)
        call cpu_time(end_time)
        time_pc4_1(i) = end_time - start_time
        error_pc4_1(i) = maxval(abs(x - x_exact))
        
        ! Case 2: T0 = -15
        call cpu_time(start_time)
        call euler(temp_deriv, T0_2, t, nt, x)
        call cpu_time(end_time)
        time_euler_2(i) = end_time - start_time
        call exact_solution(t, nt, x_exact, T0_2)
        error_euler_2(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call heun(temp_deriv, T0_2, t, nt, x)
        call cpu_time(end_time)
        time_heun_2(i) = end_time - start_time
        error_heun_2(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call midpoint(temp_deriv, T0_2, t, nt, x)
        call cpu_time(end_time)
        time_midpoint_2(i) = end_time - start_time
        error_midpoint_2(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call rku4(temp_deriv, T0_2, t, nt, x)
        call cpu_time(end_time)
        time_rk4_2(i) = end_time - start_time
        error_rk4_2(i) = maxval(abs(x - x_exact))
        
        call cpu_time(start_time)
        call pc4(temp_deriv, T0_2, t, nt, x)
        call cpu_time(end_time)
        time_pc4_2(i) = end_time - start_time
        error_pc4_2(i) = maxval(abs(x - x_exact))
        
        deallocate(t, x, x_exact)
    end do
    
    ! Adaptive method (RKF)
    do i = 1, nsteps
        ! Case 1: T0 = 21
        call cpu_time(start_time)
        call rkf(temp_deriv, 0.0d0, t_end, T0_1, tol_values(i), 10.0d0, 1.0d-6, t_rkf, x_rkf, npts)
        call cpu_time(end_time)
        time_rkf_1(i) = end_time - start_time
        allocate(x_exact(npts))
        call exact_solution(t_rkf, npts, x_exact, T0_1)
        error_rkf_1(i) = maxval(abs(x_rkf - x_exact))
        deallocate(t_rkf, x_rkf, x_exact)
        
        ! Case 2: T0 = -15
        call cpu_time(start_time)
        call rkf(temp_deriv, 0.0d0, t_end, T0_2, tol_values(i), 10.0d0, 1.0d-6, t_rkf, x_rkf, npts)
        call cpu_time(end_time)
        time_rkf_2(i) = end_time - start_time
        allocate(x_exact(npts))
        call exact_solution(t_rkf, npts, x_exact, T0_2)
        error_rkf_2(i) = maxval(abs(x_rkf - x_exact))
        deallocate(t_rkf, x_rkf, x_exact)
    end do
    
    ! Write results for T0 = 21
    open(unit=10, file='time_vs_error_T0_21.dat', status='replace')
    write(10, *) '# time_euler error_euler time_heun error_heun time_midpoint error_midpoint time_rk4 error_rk4 time_pc4 error_pc4 time_rkf error_rkf'
    do i = 1, nsteps
        write(10, *) time_euler_1(i), error_euler_1(i), time_heun_1(i), error_heun_1(i), &
                     time_midpoint_1(i), error_midpoint_1(i), time_rk4_1(i), error_rk4_1(i), &
                     time_pc4_1(i), error_pc4_1(i), time_rkf_1(i), error_rkf_1(i)
    end do
    close(10)
    
    ! Write results for T0 = -15
    open(unit=11, file='time_vs_error_T0_-15.dat', status='replace')
    write(11, *) '# time_euler error_euler time_heun error_heun time_midpoint error_midpoint time_rk4 error_rk4 time_pc4 error_pc4 time_rkf error_rkf'
    do i = 1, nsteps
        write(11, *) time_euler_2(i), error_euler_2(i), time_heun_2(i), error_heun_2(i), &
                     time_midpoint_2(i), error_midpoint_2(i), time_rk4_2(i), error_rk4_2(i), &
                     time_pc4_2(i), error_pc4_2(i), time_rkf_2(i), error_rkf_2(i)
    end do
    close(11)
    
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
        integer :: j
        do j = 1, n
            T_exact(j) = T_zun + exp(-k * t(j)) * (T0 - T_zun)
        end do
    end subroutine exact_solution
    
    subroutine linspace(a, b, n, arr)
        real(8), intent(in) :: a, b
        integer, intent(in) :: n
        real(8), intent(out) :: arr(n)
        integer :: j
        do j = 1, n
            arr(j) = a + (b - a) * (j - 1) / (n - 1)
        end do
    end subroutine linspace
    
    subroutine logspace(a, b, n, arr)
        real(8), intent(in) :: a, b
        integer, intent(in) :: n
        real(8), intent(out) :: arr(n)
        integer :: j
        real(8) :: log_a, log_b
        
        log_a = log10(a)
        log_b = log10(b)
        
        do j = 1, n
            arr(j) = 10.0d0**(log_a + (log_b - log_a) * (j - 1) / (n - 1))
        end do
    end subroutine logspace

end program execution_time_analysis
