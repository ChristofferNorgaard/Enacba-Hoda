program solve_temperature_ode
    use diff
    use ode_system
    implicit none
    
    integer, parameter :: n_A_values = 10
    real(8) :: A_values(n_A_values)
    real(8) :: T0, t_start, t_end, tol, hmax, hmin
    real(8), allocatable :: t(:), x(:)
    integer :: npts, i, j
    integer :: max_npts, all_npts(n_A_values)
    real(8), allocatable :: all_t(:,:), all_x(:,:)
    
    ! Set parameters
    T_env = 5.0d0
    T0 = 21.0d0
    k_param = 0.1d0
    delta_param = 10.0d0
    
    ! Time interval
    t_start = 0.0d0
    t_end = 100.0d0
    
    ! RKF parameters
    tol = 1.0d-6
    hmax = 1.0d0
    hmin = 1.0d-8
    
    ! Generate A values from 1 to 10
    call linspace(1.0d0, 10.0d0, n_A_values, A_values)
    
    ! First, solve all and find maximum npts
   
    max_npts = 0
    do i = 1, n_A_values
        A_param = A_values(i)
        call rkf(temp_derivA, t_start, t_end, T0, tol, hmax, hmin, t, x, npts)
        all_npts(i) = npts
        if (npts > max_npts) max_npts = npts
        print '(A,F5.2,A,I6,A)', 'Completed A = ', A_param, ' with ', npts, ' points'
        deallocate(t, x)
    end do
    
    ! Allocate arrays for all solutions
    allocate(all_t(max_npts, n_A_values))
    allocate(all_x(max_npts, n_A_values))
    all_t = 0.0d0
    all_x = 0.0d0
    
    ! Solve again and store
    do i = 1, n_A_values
        A_param = A_values(i)
        call rkf(temp_derivA, t_start, t_end, T0, tol, hmax, hmin, t, x, npts)
        all_t(1:npts, i) = t(1:npts)
        all_x(1:npts, i) = x(1:npts)
        deallocate(t, x)
    end do
    
    ! Write results in columns
    open(unit=20, file='temperature_solutions.dat', status='replace')
    write(20, '(A)', advance='no') '# t'
    do i = 1, n_A_values
        write(20, '(A,F5.2)', advance='no') ' T(A=', A_values(i)
        write(20, '(A)', advance='no') ')'
    end do
    write(20, *)
    
    do j = 1, max_npts
        if (all_t(j, 1) > 0.0d0) then
            write(20, '(ES20.10)', advance='no') all_t(j, 1)
            do i = 1, n_A_values
                if (j <= all_npts(i)) then
                    write(20, '(ES20.10)', advance='no') all_x(j, i)
                else
                    write(20, '(A)', advance='no') ' NaN'
                end if
            end do
            write(20, *)
        end if
    end do
    
    deallocate(all_t, all_x)
    
    close(20)
    
    print *
    print *, 'Results written to temperature_solutions.dat'
    print *, 'Parameters used:'
    print *, '  T_env  = ', T_env
    print *, '  T0     = ', T0
    print *, '  k      = ', k_param
    print *, '  delta  = ', delta_param
    print *, '  tol    = ', tol
    print *, '  A: 1 to 10'
    
contains

    subroutine linspace(a, b, n, arr)
        real(8), intent(in) :: a, b
        integer, intent(in) :: n
        real(8), intent(out) :: arr(n)
        integer :: j
        do j = 1, n
            arr(j) = a + (b - a) * (j - 1) / (n - 1)
        end do
    end subroutine linspace

end program solve_temperature_ode
