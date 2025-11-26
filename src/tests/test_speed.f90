program execution_time_analysis
    use diff
    implicit none
    
    integer, parameter :: max_iterations = 20
    integer, parameter :: n_repeats = 100
    real(8) :: k, T_zun, T0_1, T0_2
    real(8) :: h, t_end, max_time
    real(8), allocatable :: time_euler_1(:), time_euler_2(:)
    real(8), allocatable :: time_heun_1(:), time_heun_2(:)
    real(8), allocatable :: time_midpoint_1(:), time_midpoint_2(:)
    real(8), allocatable :: time_rk4_1(:), time_rk4_2(:)
    real(8), allocatable :: time_pc4_1(:), time_pc4_2(:)
    real(8), allocatable :: time_rkf_1(:), time_rkf_2(:)
    real(8), allocatable :: error_euler_1(:), error_euler_2(:)
    real(8), allocatable :: error_heun_1(:), error_heun_2(:)
    real(8), allocatable :: error_midpoint_1(:), error_midpoint_2(:)
    real(8), allocatable :: error_rk4_1(:), error_rk4_2(:)
    real(8), allocatable :: error_pc4_1(:), error_pc4_2(:)
    real(8), allocatable :: error_rkf_1(:), error_rkf_2(:)
    integer :: i, nt, count1, count2, j, npts
    real(8), allocatable :: t(:), x(:), x_exact(:), t_rkf(:), x_rkf(:)
    real(8) :: start_time, end_time, avg_time
    real(8) :: tol_values(max_iterations)
    call logspace(1.0d-3, 1.0d-12, max_iterations, tol_values)
    
    ! Parameters
    k = 0.1d0
    T_zun = -5.0d0
    T0_1 = 21.0d0
    T0_2 = -15.0d0
    t_end = 500.0d0
    max_time = 0.01d0  ! Maximum execution time in seconds
    
    ! Allocate arrays
    allocate(time_euler_1(max_iterations), time_euler_2(max_iterations))
    allocate(time_heun_1(max_iterations), time_heun_2(max_iterations))
    allocate(time_midpoint_1(max_iterations), time_midpoint_2(max_iterations))
    allocate(time_rk4_1(max_iterations), time_rk4_2(max_iterations))
    allocate(time_pc4_1(max_iterations), time_pc4_2(max_iterations))
    allocate(time_rkf_1(max_iterations), time_rkf_2(max_iterations))
    allocate(error_euler_1(max_iterations), error_euler_2(max_iterations))
    allocate(error_heun_1(max_iterations), error_heun_2(max_iterations))
    allocate(error_midpoint_1(max_iterations), error_midpoint_2(max_iterations))
    allocate(error_rk4_1(max_iterations), error_rk4_2(max_iterations))
    allocate(error_pc4_1(max_iterations), error_pc4_2(max_iterations))
    allocate(error_rkf_1(max_iterations), error_rkf_2(max_iterations))
    
    ! Case 1: T0 = 21
    count1 = 0
    h = 10.0d0
    do i = 1, max_iterations
        nt = int(t_end / h) + 1
        allocate(t(nt), x(nt), x_exact(nt))
        call linspace(0.0d0, t_end, nt, t)
        
        ! Euler
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call euler(temp_deriv, T0_1, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        avg_time = avg_time / n_repeats
        if (avg_time < max_time) then
            count1 = count1 + 1
            time_euler_1(count1) = avg_time
            call exact_solution(t, nt, x_exact, T0_1)
            error_euler_1(count1) = maxval(abs(x - x_exact))
        else
            deallocate(t, x, x_exact)
            exit
        end if
        
        ! Heun
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call heun(temp_deriv, T0_1, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_heun_1(count1) = avg_time / n_repeats
        error_heun_1(count1) = maxval(abs(x - x_exact))
        
        ! Midpoint
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call midpoint(temp_deriv, T0_1, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_midpoint_1(count1) = avg_time / n_repeats
        error_midpoint_1(count1) = maxval(abs(x - x_exact))
        
        ! RK4
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call rku4(temp_deriv, T0_1, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_rk4_1(count1) = avg_time / n_repeats
        error_rk4_1(count1) = maxval(abs(x - x_exact))
        
        ! PC4
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call pc4(temp_deriv, T0_1, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_pc4_1(count1) = avg_time / n_repeats
        error_pc4_1(count1) = maxval(abs(x - x_exact))
        
        deallocate(t, x, x_exact)
        h = h / 2.0d0
    end do
    
    ! Case 2: T0 = -15
    count2 = 0
    h = 10.0d0
    do i = 1, max_iterations
        nt = int(t_end / h) + 1
        allocate(t(nt), x(nt), x_exact(nt))
        call linspace(0.0d0, t_end, nt, t)
        
        ! Euler
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call euler(temp_deriv, T0_2, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        avg_time = avg_time / n_repeats
        if (avg_time < max_time) then
            count2 = count2 + 1
            time_euler_2(count2) = avg_time
            call exact_solution(t, nt, x_exact, T0_2)
            error_euler_2(count2) = maxval(abs(x - x_exact))
        else
            deallocate(t, x, x_exact)
            exit
        end if
        
        ! Heun
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call heun(temp_deriv, T0_2, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_heun_2(count2) = avg_time / n_repeats
        error_heun_2(count2) = maxval(abs(x - x_exact))
        
        ! Midpoint
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call midpoint(temp_deriv, T0_2, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_midpoint_2(count2) = avg_time / n_repeats
        error_midpoint_2(count2) = maxval(abs(x - x_exact))
        
        ! RK4
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call rku4(temp_deriv, T0_2, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_rk4_2(count2) = avg_time / n_repeats
        error_rk4_2(count2) = maxval(abs(x - x_exact))
        
        ! PC4
        avg_time = 0.0d0
        do j = 1, n_repeats
            call cpu_time(start_time)
            call pc4(temp_deriv, T0_2, t, nt, x)
            call cpu_time(end_time)
            avg_time = avg_time + (end_time - start_time)
        end do
        time_pc4_2(count2) = avg_time / n_repeats
        error_pc4_2(count2) = maxval(abs(x - x_exact))
        
        deallocate(t, x, x_exact)
        h = h / 2.0d0
    end do
   
    do i = 1, max_iterations
        ! Case 1: T0 = -21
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
    write(10, *) '# time_euler error_euler time_heun error_heun time_midpoint error_midpoint time_rk4 error_rk4 time_pc4 error_pc4'
    do i = 1, count1
        write(10, *) time_euler_1(i), error_euler_1(i), time_heun_1(i), error_heun_1(i), &
                     time_midpoint_1(i), error_midpoint_1(i), time_rk4_1(i), error_rk4_1(i), &
                     time_pc4_1(i), error_pc4_1(i), time_rkf_1(i), error_rkf_1(i)
    end do
    close(10)
    
    ! Write results for T0 = -15
    open(unit=11, file='time_vs_error_T0_-15.dat', status='replace')
    write(11, *) '# time_euler error_euler time_heun error_heun time_midpoint error_midpoint time_rk4 error_rk4 time_pc4 error_pc4'
    do i = 1, count2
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
    integer :: i
    real(8) :: log_a, log_b
    
    log_a = log10(a)
    log_b = log10(b)
    
    do i = 1, n
        arr(i) = 10.0d0**(log_a + (log_b - log_a) * (i - 1) / (n - 1))
    end do
end subroutine logspace

end program execution_time_analysis
