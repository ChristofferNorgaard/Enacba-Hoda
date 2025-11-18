module wav_io
    implicit none
    
contains
    subroutine read_wav_file(filename, samples, N, sample_rate, num_channels, success)
        implicit none
        character(len=*), intent(in) :: filename
        real(8), allocatable, intent(out) :: samples(:)
        integer, intent(out) :: N, sample_rate, num_channels
        logical, intent(out) :: success
        
        integer :: ios, i, total_samples
        character(len=1) :: b
        character(len=4) :: c
        integer :: pos
        integer(kind=2) :: w
        integer(kind=2), allocatable :: raw_samples(:)
        integer :: chunk_size
        
        success = .false.
        
        ! Open file as binary stream
        open(unit=30, file=trim(filename), status='old', access='stream', &
             form='unformatted', iostat=ios)
        if (ios /= 0) then
            print *, "Error: Cannot open file ", trim(filename)
            return
        end if
        
        ! Search for "data" chunk by reading byte by byte
        pos = 0
        c = '    '
        do while (.true.)
            read(30, iostat=ios) b
            if (ios /= 0) then
                print *, "Error: 'data' chunk not found"
                close(30)
                return
            end if
            
            if (pos < 4) then
                c(pos+1:pos+1) = b
            else
                c(1:3) = c(2:4)
                c(4:4) = b
                
                if (c == 'data') exit
            end if
            pos = pos + 1
        end do
        
        ! Skip chunk size (4 bytes)
        read(30, iostat=ios) chunk_size
        
        ! Count samples by reading until end of file
        N = 0
        do while (.true.)
            read(30, iostat=ios) w
            if (ios /= 0) exit
            N = N + 1
        end do
        
        ! Rewind to data start
        close(30)
        open(unit=30, file=trim(filename), status='old', access='stream', &
             form='unformatted', iostat=ios)
        
        ! Search for "data" chunk again
        pos = 0
        c = '    '
        do while (.true.)
            read(30, iostat=ios) b
            if (pos < 4) then
                c(pos+1:pos+1) = b
            else
                c(1:3) = c(2:4)
                c(4:4) = b
                if (c == 'data') exit
            end if
            pos = pos + 1
        end do
        
        ! Skip chunk size
        read(30, iostat=ios) chunk_size
        
        ! Read all samples
        allocate(raw_samples(N))
        do i = 1, N
            read(30, iostat=ios) raw_samples(i)
            if (ios /= 0) then
                print *, "Error reading sample", i
                deallocate(raw_samples)
                close(30)
                return
            end if
        end do
        
        close(30)
        
        ! Normalize samples to [-1, 1]
        allocate(samples(N))
        do i = 1, N
            samples(i) = real(raw_samples(i), 8) / 32768.0d0
        end do
        
        deallocate(raw_samples)
        
        ! Set default values (since we're not reading the header)
        sample_rate = 44100  ! You may want to read this from header
        num_channels = 1     ! Assuming mono
        
        success = .true.
        
    end subroutine read_wav_file
    
    subroutine write_spectrum(filename, freq, magnitude, N, sample_rate)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N, sample_rate
        complex(kind=8), intent(in) :: freq(N)
        real(8), intent(in) :: magnitude(N)
        integer :: i
        
        open(unit=40, file=trim(filename), status='replace')
        write(40, '(A)') '# Frequency(Hz)  Magnitude'
        
        ! Write only positive frequencies (up to Nyquist)
        do i = 1, N/2
            write(40, *) real(i-1,8)*sample_rate/N, magnitude(i)
        end do
        
        close(40)
    end subroutine write_spectrum

end module wav_io
