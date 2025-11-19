program dft_test 
    use ft 
    implicit none
    integer :: N, i, nfreq, npoints, j
    real(8), allocatable :: x(:), y(:), k_vals(:), y_reconstructed(:)
    complex(kind=8), allocatable :: f_k(:), f_n_back(:)
    real(8) :: mu, sigma, L, error
    real(8), allocatable :: freqs(:), amplitudes(:)
    integer, allocatable :: N_values(:)
    real(8), allocatable :: times(:)
    real(8) :: t_start, t_end
    integer :: nruns
    real(8) :: t1, t2, max_error
    real(8), allocatable :: times_fft(:), errors(:), dft_times(:), dft_times_std(:)
    real(8), allocatable :: fft_times(:), fft_times_std(:), fft_runs_times(:)
    complex(kind=8), allocatable :: f_k_dft(:), f_k_fft(:)

    ! ========================================
    ! Test: FFT vs DFT Benchmark with Error Analysis
    ! ========================================
    print *, "Test: FFT vs DFT Benchmark"

    npoints = 12
    allocate(N_values(npoints), times(npoints))
    allocate(times_fft(npoints), errors(npoints), dft_times(npoints))
    allocate(fft_times(npoints), dft_times_std(npoints), fft_times_std(npoints))

    ! Only powers of 2 for FFT
    N_values = [2, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192]
    nruns = 50  ! Multiple runs for better timing estimates

    allocate(fft_runs_times(nruns))
    print *, "Running benchmarks (", nruns, "runs per size)..."
    print *, ""

    do j = 1, npoints
        N = N_values(j)
        allocate(x(N), y(N), f_k(N), f_k_dft(N), f_k_fft(N))
        
        ! Create test signal
        call gaussian_distribution(x, y, N, 0.0d0, 1.0d0)
        
        ! Convert to complex for FFT
        do i = 1, N
            f_k(i) = cmplx(y(i), 0.0d0, kind=8)
        end do
        
        ! Benchmark DFT (average over multiple runs)
        dft_times(j) = 0.0d0
        do i = 1, nruns
            call cpu_time(t1)
            f_k_dft = dft(y, N)
            call cpu_time(t2)
            dft_times(j) = dft_times(j) + (t2 - t1)
            fft_runs_times(i) = (t2 - t1)
        end do
        dft_times(j) = dft_times(j) / nruns
        dft_times_std(j) = SQRT( SUM((fft_runs_times - dft_times(j))**2) / REAL(SIZE(fft_runs_times)) )
        
        ! Benchmark FFT (average over multiple runs)
        fft_times(j) = 0.0d0
        do i = 1, nruns
            call cpu_time(t1)
            f_k_fft = fft(f_k, N)
            call cpu_time(t2)
            fft_times(j) = fft_times(j) + (t2 - t1)
            fft_runs_times(i) = (t2 - t1)
        end do
        fft_times(j) = fft_times(j) / nruns
        fft_times_std(j) = SQRT( SUM((fft_runs_times - fft_times(j))**2) / REAL(SIZE(fft_runs_times)) )
        
        ! Calculate maximum absolute error between DFT and FFT
        max_error = 0.0d0
        do i = 1, N
            max_error = max(max_error, abs(f_k_dft(i) - f_k_fft(i)))
        end do
        errors(j) = max_error
        
        print *, "N =", N
        print *, "  DFT time:", dft_times(j), "s"
        print *, "  DFT time std:", dft_times_std(j), "s"
        print *, "  FFT time:", fft_times(j), "s"
        print *, "  FFT time std:", fft_times_std(j), "s"
        print *, "  Speedup:", dft_times(j)/fft_times(j), "x"
        print *, "  Max error:", max_error
        print *, ""
        
        deallocate(x, y, f_k, f_k_dft, f_k_fft)
    end do

    open(unit=10, file="speed.dat")
    do i = 1, npoints 
        write(10, *) N_values(i), dft_times(i), dft_times_std(i), fft_times(i), fft_times_std(i), dft_times(i)/fft_times(i)
    end do
    close(10)
    deallocate(N_values, times, times_fft, errors, dft_times, fft_times) 
end program dft_test
