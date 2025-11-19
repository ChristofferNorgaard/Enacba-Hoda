program spectrogram_autocorr
    use ft
    use wav_io
    implicit none
    
    character(len=256) :: wav_file1, wav_file2
    real(8), allocatable :: samples1(:), samples2(:)
    real(8), allocatable :: acorr1(:), acorr2(:)
    integer :: N1, N2, sample_rate1, sample_rate2, num_channels1, num_channels2
    logical :: success
    
    ! Get WAV filenames from command line or use defaults
    if (command_argument_count() >= 2) then
        call get_command_argument(1, wav_file1)
        call get_command_argument(2, wav_file2)
    else
        wav_file1 = 'bubomono.wav'
        wav_file2 = 'bubo2mono.wav'
        print *, "Usage: ./spectrogram file1.wav file2.wav"
        print *, "Using default files: ", trim(wav_file1), " and ", trim(wav_file2)
    end if
    
    ! Read first WAV file
    print *, "Reading ", trim(wav_file1), "..."
    call read_wav_file(wav_file1, samples1, N1, sample_rate1, num_channels1, success)
    if (.not. success) then
        print *, "Failed to read ", trim(wav_file1)
        stop
    end if
    print *, "Loaded ", N1, " samples at ", sample_rate1, " Hz"
    
    ! Read second WAV file
    print *, "Reading ", trim(wav_file2), "..."
    call read_wav_file(wav_file2, samples2, N2, sample_rate2, num_channels2, success)
    if (.not. success) then
        print *, "Failed to read ", trim(wav_file2)
        stop
    end if
    print *, "Loaded ", N2, " samples at ", sample_rate2, " Hz"
    
    ! Compute autocorrelation using FFT
    print *, "Computing autocorrelation for signal 1..."
    call compute_autocorr_padded(samples1, N1, acorr1)
    
    print *, "Computing autocorrelation for signal 2..."
    call compute_autocorr_padded(samples2, N2, acorr2)
    
    ! Generate spectrograms from autocorrelated signals
    print *, "Generating spectrogram from autocorrelated signal 1..."
    call generate_spectrogram(acorr1, size(acorr1), sample_rate1, 'spectrogram1.dat')
    
    print *, "Generating spectrogram from autocorrelated signal 2..."
    call generate_spectrogram(acorr2, size(acorr2), sample_rate2, 'spectrogram2.dat')
    
    print *, "Spectrograms saved to spectrogram1.dat and spectrogram2.dat"
    print *, "Run gnuplot with: gnuplot plot_spectrogram.gnu"
    
    deallocate(samples1, samples2, acorr1, acorr2)
    
contains

    function next_power_of_2(n) result(np2)
        implicit none
        integer, intent(in) :: n
        integer :: np2, p
        
        np2 = 1
        p = 0
        do while (np2 < n)
            np2 = np2 * 2
            p = p + 1
        end do
    end function next_power_of_2
    
    subroutine compute_autocorr_padded(signal, N, acorr_padded)
        implicit none
        real(8), intent(in) :: signal(:)
        integer, intent(in) :: N
        real(8), allocatable, intent(out) :: acorr_padded(:)
        real(8), allocatable :: signal_padded(:)
        integer :: N_padded, i
        
        ! Find next power of 2
        N_padded = next_power_of_2(N)
        
        print *, "Original length: ", N, " -> Padded to: ", N_padded
        
        ! Pad input signal with zeros before autocorrelation
        allocate(signal_padded(N_padded))
        do i = 1, N
            signal_padded(i) = signal(i)
        end do
        do i = N+1, N_padded
            signal_padded(i) = 0.0d0
        end do
        
        ! Compute autocorrelation on padded signal
        allocate(acorr_padded(N_padded))
        acorr_padded = autocorrelation_fft(signal_padded, N_padded)
        
        deallocate(signal_padded)
    end subroutine compute_autocorr_padded

    subroutine generate_spectrogram(samples, N, sample_rate, output_file)
        implicit none
        real(8), intent(in) :: samples(:)
        integer, intent(in) :: N, sample_rate
        character(len=*), intent(in) :: output_file
        
        integer :: window_size, hop_size, num_windows
        integer :: i, j, start_idx, end_idx
        real(8), allocatable :: window(:), windowed_signal(:)
        complex(kind=8), allocatable :: fft_result(:)
        real(8), allocatable :: magnitude(:)
        real(8) :: time_val, freq_val, mag_db
        integer :: freq_bins
        
        ! Spectrogram parameters
        window_size = 2048  ! Must be power of 2 for FFT
        hop_size = 512      ! 75% overlap
        num_windows = (N - window_size) / hop_size + 1
        freq_bins = window_size / 2
        
        allocate(window(window_size))
        allocate(windowed_signal(window_size))
        allocate(fft_result(window_size))
        allocate(magnitude(window_size))
        
        ! Create Hamming window
        do i = 1, window_size
            window(i) = 0.54d0 - 0.46d0 * cos(2.0d0*PI*(i-1)/(window_size-1))
        end do
        
        ! Open output file
        open(unit=50, file=output_file, status='replace')
        
        ! Process each window
        do i = 1, num_windows
            start_idx = (i-1) * hop_size + 1
            end_idx = start_idx + window_size - 1
            
            if (end_idx > N) exit
            
            ! Apply window
            do j = 1, window_size
                windowed_signal(j) = samples(start_idx + j - 1) * window(j)
            end do
            
            ! Convert to complex for FFT
            fft_result = cmplx(windowed_signal, 0.0d0, kind=8)
            
            ! Compute FFT
            fft_result = fft(fft_result, window_size)
            
            ! Compute magnitude spectrum
            do j = 1, window_size
                magnitude(j) = abs(fft_result(j))
            end do
            
            ! Calculate time for this window (center of window)
            time_val = real(start_idx + window_size/2 - 1, 8) / real(sample_rate, 8)
            
            ! Write frequency bins (only positive frequencies up to Nyquist)
            do j = 1, freq_bins
                freq_val = real(j-1, 8) * real(sample_rate, 8) / real(window_size, 8)
                
                ! Convert to dB scale with floor to avoid log(0)
                if (magnitude(j) > 1.0d-10) then
                    mag_db = 20.0d0 * log10(magnitude(j) + 1.0d-10)
                else
                    mag_db = -100.0d0
                end if
                
                write(50, *) time_val, freq_val, mag_db
            end do
            
            ! Blank line for gnuplot pm3d
            write(50, *)
        end do
        
        close(50)
        
        deallocate(window, windowed_signal, fft_result, magnitude)
        
    end subroutine generate_spectrogram

end program spectrogram_autocorr
