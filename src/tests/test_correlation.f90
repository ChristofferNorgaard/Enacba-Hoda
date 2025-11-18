program correlation_test 
    use ft 
    implicit none
    integer :: N, i, nfreq
    real(8), allocatable :: x(:), y(:), s1(:), s2(:)
    real(8), allocatable :: corr_fft(:), corr_direct(:), acorr_fft(:), acorr_direct(:)
    integer, allocatable :: lags(:)
    real(8), allocatable :: freqs(:), amplitudes(:)
    real(8) :: L, max_error
    real(8) :: t1, t2, time_fft, time_direct

    print *, "========================================"
    print *, "FFT-based Correlation Tests"
    print *, "========================================"
    print *, ""

    ! ========================================
    ! Test 1: Autocorrelation of Gaussian pulse
    ! ========================================
    print *, "Test 1: Autocorrelation of Gaussian pulse"
    N = 512
    allocate(x(N), y(N), acorr_fft(N), acorr_direct(N), lags(N))
    
    call gaussian_distribution(x, y, N, 0.0d0, 1.0d0)
    
    ! Compute autocorrelation using both methods
    call cpu_time(t1)
    acorr_fft = autocorrelation_fft(y, N)
    call cpu_time(t2)
    time_fft = t2 - t1
    
    call cpu_time(t1)
    acorr_direct = autocorrelation_direct(y, N)
    call cpu_time(t2)
    time_direct = t2 - t1
    
    ! Calculate error
    max_error = 0.0d0
    do i = 1, N
        max_error = max(max_error, abs(acorr_fft(i) - acorr_direct(i)))
    end do
    
    ! Create lag array
    do i = 1, N
        lags(i) = i - 1
    end do
    
    call write_correlation_data('autocorr_gaussian.dat', lags, acorr_fft, N)
    
    print *, "  FFT time:    ", time_fft, "s"
    print *, "  Direct time: ", time_direct, "s"
    print *, "  Speedup:     ", time_direct/time_fft, "x"
    print *, "  Max error:   ", max_error
    print *, "  Data written to: autocorr_gaussian.dat"
    print *, ""
    
    deallocate(x, y, acorr_fft, acorr_direct, lags)

    ! ========================================
    ! Test 2: Autocorrelation of mixed frequencies
    ! ========================================
    print *, "Test 2: Autocorrelation of periodic signal"
    N = 512
    nfreq = 3
    L = 10.0d0
    
    allocate(x(N), y(N), acorr_fft(N), lags(N))
    allocate(freqs(nfreq), amplitudes(nfreq))
    
    freqs = [1.0d0, 3.0d0, 5.0d0]
    amplitudes = [1.0d0, 0.5d0, 0.3d0]
    
    call mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, .true.)
    
    acorr_fft = autocorrelation_fft(y, N)
    
    do i = 1, N
        lags(i) = i - 1
    end do
    
    call write_correlation_data('autocorr_periodic.dat', lags, acorr_fft, N)
    
    print *, "  Signal: sum of cosines with frequencies", freqs
    print *, "  Data written to: autocorr_periodic.dat"
    print *, ""
    
    deallocate(x, y, acorr_fft, lags, freqs, amplitudes)

    ! ========================================
    ! Test 3: Cross-correlation of two signals
    ! ========================================
    print *, "Test 3: Cross-correlation of two Gaussian pulses"
    N = 512
    allocate(x(N), s1(N), s2(N), corr_fft(N), corr_direct(N), lags(N))
    
    ! Create two Gaussians at different positions
    call gaussian_distribution(x, s1, N, -1.0d0, 0.8d0)
    call gaussian_distribution(x, s2, N, 1.5d0, 0.6d0)
    
    ! Compute cross-correlation
    call cpu_time(t1)
    corr_fft = correlation_fft(s1, s2, N)
    call cpu_time(t2)
    time_fft = t2 - t1
    
    call cpu_time(t1)
    corr_direct = correlation_direct(s1, s2, N)
    call cpu_time(t2)
    time_direct = t2 - t1
    
    ! Calculate error
    max_error = 0.0d0
    do i = 1, N
        max_error = max(max_error, abs(corr_fft(i) - corr_direct(i)))
    end do
    
    do i = 1, N
        lags(i) = i - 1
    end do
    
    call write_correlation_data('crosscorr_gaussians.dat', lags, corr_fft, N)
    call write_real_data('signal1.dat', x, s1, N)
    call write_real_data('signal2.dat', x, s2, N)
    
    print *, "  FFT time:    ", time_fft, "s"
    print *, "  Direct time: ", time_direct, "s"
    print *, "  Speedup:     ", time_direct/time_fft, "x"
    print *, "  Max error:   ", max_error
    print *, "  Data written to: crosscorr_gaussians.dat, signal1.dat, signal2.dat"
    print *, ""
    
    deallocate(x, s1, s2, corr_fft, corr_direct, lags)

    print *, "========================================"
    print *, "All tests completed!"
    print *, "========================================"

end program correlation_test
