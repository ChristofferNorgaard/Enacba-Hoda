program wav_autocorrelation_fft
    use wav_io
    use ft
    implicit none
    
    ! Variables for WAV file
    real(8), allocatable :: samples(:)
    integer :: N, sample_rate, num_channels
    logical :: success
    character(len=100) :: input_file
    
    ! Processing variables
    real(8), allocatable :: samples_proc(:)
    real(8), allocatable :: autocorr(:)
    complex(kind=8), allocatable :: fft_result(:)
    integer, allocatable :: lags(:)
    real(8), allocatable :: frequencies(:)
    real(8), allocatable :: magnitude(:), power(:)
    integer :: proc_N, i
    real(8) :: freq_resolution, nyquist_freq
    
    ! Get input file from command line or use default
    if (command_argument_count() > 0) then
        call get_command_argument(1, input_file)
    else
        input_file = "input.wav"
    end if
    
    ! Read WAV file
    print *, "================================================"
    print *, "  WAV Autocorrelation & FFT Analysis"
    print *, "================================================"
    print *, ""
    print *, "Reading WAV file: ", trim(input_file)
    call read_wav_file(input_file, samples, N, sample_rate, num_channels, success)
    
    if (.not. success) then
        print *, "Failed to read WAV file"
        stop
    end if
    
    print *, "  Samples:      ", N
    print *, "  Sample rate:  ", sample_rate, " Hz"
    print *, "  Channels:     ", num_channels
    print *, "  Duration:     ", real(N)/real(sample_rate), " seconds"
    print *, ""
    
    ! Find next power of 2 for FFT
    proc_N = 1
    do while (proc_N < N)
        proc_N = proc_N * 2
    end do
    
    ! Use the smaller power of 2 if the signal is too long
    if (proc_N > N) then
        proc_N = proc_N / 2
    end if
    
    print *, "Using N = ", proc_N, " samples (power of 2)"
    print *, ""
    
    ! Allocate arrays
    allocate(samples_proc(proc_N))
    allocate(autocorr(proc_N))
    allocate(fft_result(proc_N))
    allocate(lags(proc_N))
    allocate(frequencies(proc_N))
    allocate(magnitude(proc_N))
    allocate(power(proc_N))
    
    ! Copy and process samples
    samples_proc(1:proc_N) = samples(1:proc_N)
    
    ! Calculate autocorrelation using FFT
    print *, "Calculating autocorrelation..."
    autocorr = autocorrelation_fft(samples_proc, proc_N)
    
    ! Create lag array
    do i = 1, proc_N
        lags(i) = i - 1
    end do
    
    ! Write autocorrelation data (subsampled)
    call write_autocorr_data_subsampled('autocorrelation.dat', lags, autocorr, proc_N, sample_rate, 1)
    print *, "  Autocorrelation saved to: autocorrelation.dat (subsampled by 100)"
    
    ! Calculate FFT of the autocorrelation
    print *, "Calculating FFT of autocorrelation..."
    
    ! Convert autocorrelation to complex for FFT
    do i = 1, proc_N
        fft_result(i) = cmplx(autocorr(i), 0.0d0, kind=8)
    end do
    
    ! Perform FFT
    fft_result = fft(fft_result, proc_N)
    
    ! Calculate frequency array and magnitudes
    freq_resolution = real(sample_rate, 8) / real(proc_N, 8)
    nyquist_freq = real(sample_rate, 8) / 2.0d0
    
    do i = 1, proc_N
        frequencies(i) = (i - 1) * freq_resolution
        magnitude(i) = abs(fft_result(i))
        power(i) = magnitude(i)**2
    end do
    
    ! Write FFT data - only specific frequency ranges
    call write_fft_data_selective('autocorr_fft.dat', frequencies, magnitude, power, &
                                   proc_N, sample_rate)
    print *, "  FFT spectrum saved to: autocorr_fft.dat (50-60 Hz range)"
    
    ! Also calculate and save FFT of original signal for comparison
    print *, "Calculating FFT of original signal..."
    do i = 1, proc_N
        fft_result(i) = cmplx(samples_proc(i), 0.0d0, kind=8)
    end do
    
    fft_result = fft(fft_result, proc_N)
    
    do i = 1, proc_N
        magnitude(i) = abs(fft_result(i))
        power(i) = magnitude(i)**2
    end do
    
    call write_fft_data_selective('signal_fft.dat', frequencies, magnitude, power, &
                                  proc_N, sample_rate)
    print *, "  Signal FFT saved to: signal_fft.dat (50-60 Hz range)"
    
    ! Print some statistics
    print *, ""
    print *, "================================================"
    print *, "  Analysis Statistics"
    print *, "================================================"
    print *, "Frequency resolution: ", freq_resolution, " Hz"
    print *, "Nyquist frequency:    ", nyquist_freq, " Hz"
    print *, "Max autocorrelation:  ", maxval(autocorr)
    print *, "Autocorr at lag 0:    ", autocorr(1), " (signal variance)"
    print *, ""
    print *, "Run 'gnuplot plot_autocorr.gp' to visualize results."
    print *, ""
    
    ! Clean up
    deallocate(samples, samples_proc, autocorr, fft_result)
    deallocate(lags, frequencies, magnitude, power)
    
contains

    subroutine write_autocorr_data_subsampled(filename, lags, acorr, N, sr, subsample)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N, sr, subsample
        integer, intent(in) :: lags(N)
        real(8), intent(in) :: acorr(N)
        integer :: i
        real(8) :: time_lag
        
        open(unit=70, file=trim(filename), status='replace')
        write(70, '(A)') '# Lag(samples)  Lag(seconds)  Autocorrelation'
        
        ! Write every 'subsample'-th point
        do i = 1, N, subsample
            time_lag = real(lags(i), 8) / real(sr, 8)
            write(70, *) lags(i), time_lag, acorr(i)
        end do
        
        close(70)
    end subroutine write_autocorr_data_subsampled

    subroutine write_fft_data_selective(filename, freq, mag, pwr, N, sr)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N, sr
        real(8), intent(in) :: freq(*), mag(*), pwr(*)
        integer :: i, N_half
        real(8) :: f
        
        N_half = N / 2
        
        open(unit=80, file=trim(filename), status='replace')
        write(80, '(A)') '# Frequency(Hz)  Magnitude  Power  Power(dB)'
        
        ! Write data in 50-60 Hz range (high resolution)
        do i = 1, N_half
            f = freq(i)
            if (f >= 45.0d0 .and. f <= 65.0d0) then
                if (pwr(i) > 0.0d0) then
                    write(80, *) f, mag(i), pwr(i), 10.0d0*log10(pwr(i))
                else
                    write(80, *) f, mag(i), pwr(i), -100.0d0
                end if
            end if
        end do
        
        close(80)
    end subroutine write_fft_data_selective

end program wav_autocorrelation_fft
