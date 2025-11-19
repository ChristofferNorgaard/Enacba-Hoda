program wav_correlation_analysis
    use wav_io
    use ft
    implicit none
    
    ! Variables for reference files
    real(8), allocatable :: ref1_samples(:), ref2_samples(:)
    integer :: ref1_N, ref2_N, ref1_sr, ref2_sr, ref1_ch, ref2_ch
    logical :: success
    
    ! Variables for test files - use separate allocatable arrays
    real(8), allocatable :: test1_samples(:), test2_samples(:)
    real(8), allocatable :: test3_samples(:), test4_samples(:)
    integer :: test_N(4), test_sr(4), test_ch(4)
    
    ! Temporary storage for processing
    real(8), allocatable :: ref1_proc(:), ref2_proc(:)
    real(8), allocatable :: test_proc(:)
    
    ! Correlation results
    real(8), allocatable :: corr1(:), corr2(:)
    integer, allocatable :: lags(:)
    
    ! File names
    character(len=100) :: ref1_file, ref2_file
    character(len=100) :: test_files(4)
    character(len=100) :: output_files(4)
    
    integer :: i, j, max_N, min_N, proc_N
    
    ! Define file names
    ref1_file = "bubomono.wav"
    ref2_file = "bubo2mono.wav"
    
    test_files(1) = "mix.wav"
    test_files(2) = "mix2.wav"
    test_files(3) = "mix1.wav"
    test_files(4) = "mix22.wav"
    
    output_files(1) = "mix1.dat"
    output_files(2) = "mix2.dat"
    output_files(3) = "mix3.dat"
    output_files(4) = "mix4.dat"

    ! Read reference files
    print *, "Reading reference file 1: ", trim(ref1_file)
    call read_wav_file(ref1_file, ref1_samples, ref1_N, ref1_sr, ref1_ch, success)
    if (.not. success) then
        print *, "Failed to read reference file 1"
        stop
    end if
    print *, "  Samples:", ref1_N, "  Sample rate:", ref1_sr
    
    print *, "Reading reference file 2: ", trim(ref2_file)
    call read_wav_file(ref2_file, ref2_samples, ref2_N, ref2_sr, ref2_ch, success)
    if (.not. success) then
        print *, "Failed to read reference file 2"
        stop
    end if
    print *, "  Samples:", ref2_N, "  Sample rate:", ref2_sr
    
    ! Read test file 1
    print *, "Reading test file 1: ", trim(test_files(1))
    call read_wav_file(test_files(1), test1_samples, test_N(1), &
                      test_sr(1), test_ch(1), success)
    if (.not. success) then
        print *, "Failed to read test file 1"
        stop
    end if
    print *, "  Samples:", test_N(1), "  Sample rate:", test_sr(1)
    
    ! Read test file 2
    print *, "Reading test file 2: ", trim(test_files(2))
    call read_wav_file(test_files(2), test2_samples, test_N(2), &
                      test_sr(2), test_ch(2), success)
    if (.not. success) then
        print *, "Failed to read test file 2"
        stop
    end if
    print *, "  Samples:", test_N(2), "  Sample rate:", test_sr(2)
    
    ! Read test file 3
    print *, "Reading test file 3: ", trim(test_files(3))
    call read_wav_file(test_files(3), test3_samples, test_N(3), &
                      test_sr(3), test_ch(3), success)
    if (.not. success) then
        print *, "Failed to read test file 3"
        stop
    end if
    print *, "  Samples:", test_N(3), "  Sample rate:", test_sr(3)
    
    ! Read test file 4
    print *, "Reading test file 4: ", trim(test_files(4))
    call read_wav_file(test_files(4), test4_samples, test_N(4), &
                      test_sr(4), test_ch(4), success)
    if (.not. success) then
        print *, "Failed to read test file 4"
        stop
    end if
    print *, "  Samples:", test_N(4), "  Sample rate:", test_sr(4)
    
    ! Determine the minimum length
    min_N = min(ref1_N, ref2_N, test_N(1), test_N(2), test_N(3), test_N(4))
    
    ! Find next power of 2 for FFT
    proc_N = 1
    do while (proc_N < min_N)
        proc_N = proc_N * 2
    end do
    
    print *, ""
    print *, "Using N =", proc_N, "samples for correlation (power of 2)"
    print *, ""
    
    ! Allocate processing and correlation arrays
    allocate(ref1_proc(proc_N))
    allocate(ref2_proc(proc_N))
    allocate(test_proc(proc_N))
    allocate(corr1(proc_N))
    allocate(corr2(proc_N))
    allocate(lags(proc_N))
    
    ! Copy reference data
    ref1_proc(1:proc_N) = ref1_samples(1:proc_N)
    ref2_proc(1:proc_N) = ref2_samples(1:proc_N)
    
    ! Create lag array
    do i = 1, proc_N
        lags(i) = i - 1
    end do
    
    ! Process test file 1
    print *, "Calculating correlations for test file 1"
    test_proc(1:proc_N) = test1_samples(1:proc_N)
    corr1 = correlation_fft(ref1_proc, test_proc, proc_N)
    corr2 = correlation_fft(ref2_proc, test_proc, proc_N)
    call write_correlation_combined(output_files(1), lags, corr1, corr2, proc_N)
    print *, "  Written to: ", trim(output_files(1))
    
    ! Process test file 2
    print *, "Calculating correlations for test file 2"
    test_proc(1:proc_N) = test2_samples(1:proc_N)
    corr1 = correlation_fft(ref1_proc, test_proc, proc_N)
    corr2 = correlation_fft(ref2_proc, test_proc, proc_N)
    call write_correlation_combined(output_files(2), lags, corr1, corr2, proc_N)
    print *, "  Written to: ", trim(output_files(2))
    
    ! Process test file 3
    print *, "Calculating correlations for test file 3"
    test_proc(1:proc_N) = test3_samples(1:proc_N)
    corr1 = correlation_fft(ref1_proc, test_proc, proc_N)
    corr2 = correlation_fft(ref2_proc, test_proc, proc_N)
    call write_correlation_combined(output_files(3), lags, corr1, corr2, proc_N)
    print *, "  Written to: ", trim(output_files(3))
    
    ! Process test file 4
    print *, "Calculating correlations for test file 4"
    test_proc(1:proc_N) = test4_samples(1:proc_N)
    corr1 = correlation_fft(ref1_proc, test_proc, proc_N)
    corr2 = correlation_fft(ref2_proc, test_proc, proc_N)
    call write_correlation_combined(output_files(4), lags, corr1, corr2, proc_N)
    print *, "  Written to: ", trim(output_files(4))
    
    print *, ""
    print *, "All correlations calculated and saved."
    print *, "Run 'gnuplot plot_correlations.gp' to visualize results."
    
    ! Clean up
    deallocate(ref1_samples, ref2_samples)
    deallocate(test1_samples, test2_samples, test3_samples, test4_samples)
    deallocate(ref1_proc, ref2_proc, test_proc)
    deallocate(corr1, corr2, lags)
    
contains

    subroutine write_correlation_combined(filename, lags, corr1, corr2, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        integer, intent(in) :: lags(N)
        real(8), intent(in) :: corr1(N), corr2(N)
        integer :: i
        
        open(unit=50, file=trim(filename), status='replace')
        write(50, '(A)') '# Lag  Correlation_Ref1  Correlation_Ref2'
        
        do i = 1, N
            write(50, *) lags(i), corr1(i), corr2(i)
        end do
        
        close(50)
    end subroutine write_correlation_combined

end program wav_correlation_analysis
