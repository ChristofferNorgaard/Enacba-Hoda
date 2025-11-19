module ft
    implicit none
    real(8), parameter :: PI = 4.d0*DATAN(1.D0)
    complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)

contains

    function dft(f_n, N) result(f_k)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: f_n(N)
        complex(kind=8) :: f_k(N)
        integer :: kk, nn
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        f_k = (0.0d0, 0.0d0)

        do kk = 0, N-1
            do nn = 0, N-1
                f_k(kk+1) = f_k(kk+1) + f_n(nn+1) * exp(-2.0d0*PI*i_unit*nn*kk/N)
            end do
        end do
    end function dft

    function idft(f_k, N) result(f_n)
        implicit none
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_k(N)
        complex(kind=8) :: f_n(N)
        integer :: kk, nn
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        
        f_n = (0.0d0, 0.0d0)
        
        do nn = 0, N-1
            do kk = 0, N-1
                f_n(nn+1) = f_n(nn+1) + f_k(kk+1) * exp(2.0d0*PI*i_unit*nn*kk/N)
            end do
        end do
        
        f_n = f_n / N
        
    end function idft

    recursive function fft(f_n, N) result(f_k)
        implicit none
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_n(N)
        complex(kind=8) :: f_k(N)
        complex(kind=8), allocatable :: f_even(:), f_odd(:), FF_even(:), FF_odd(:)
        complex(kind=8), parameter :: i_unit = (0.0d0, 1.0d0)
        complex(kind=8) :: w
        integer :: k, half_N
        
        if (N == 1) then
            f_k(1) = f_n(1)
            return
        end if
        
        if (mod(N, 2) /= 0) then
            print *, "Error: FFT requires N to be a power of 2"
            stop
        end if
        
        half_N = N / 2
        
        allocate(f_even(half_N), f_odd(half_N))
        allocate(FF_even(half_N), FF_odd(half_N))
        
        do k = 1, half_N
            f_even(k) = f_n(2*k - 1)
            f_odd(k) = f_n(2*k)
        end do
        
        FF_even = fft(f_even, half_N)
        FF_odd = fft(f_odd, half_N)
        
        do k = 1, half_N
            w = exp(-2.0d0*PI*i_unit*(k-1)/N)
            f_k(k) = FF_even(k) + w * FF_odd(k)
            f_k(k + half_N) = FF_even(k) - w * FF_odd(k)
        end do
        
        deallocate(f_even, f_odd, FF_even, FF_odd)
        
    end function fft

    function ifft(input_array, N) result(output_array)
        complex(kind=8), intent(in) :: input_array(:)
        complex(kind=8) :: output_array(size(input_array))
        integer :: N

        ! 1. Robust Power of 2 check (using bitwise logic)
        if (iand(N, N - 1) /= 0) then
            print *, "Error: IFFT requires N to be a power of 2"
            stop
        end if

        ! 2. Call the recursive kernel
        output_array = ifft_recursive_kernel(input_array, N)

        ! 3. Apply Scaling ONCE at the top level
        output_array = output_array / real(N, kind=8)

    end function ifft

    ! Private recursive kernel (Does NOT scale)
    recursive function ifft_recursive_kernel(f_k, N) result(f_n)
        integer, intent(in) :: N
        complex(kind=8), intent(in) :: f_k(N)
        complex(kind=8) :: f_n(N)
        
        complex(kind=8), allocatable :: f_even(:), f_odd(:)
        complex(kind=8), allocatable :: FF_even(:), FF_odd(:)
        complex(kind=8) :: w
        integer :: k, half_N
        
        ! Base case
        if (N == 1) then
            f_n(1) = f_k(1)
            return
        end if
        
        half_N = N / 2
        
        allocate(f_even(half_N), f_odd(half_N))
        allocate(FF_even(half_N), FF_odd(half_N))
        
        ! Split inputs
        do k = 1, half_N
            f_even(k) = f_k(2*k - 1)
            f_odd(k)  = f_k(2*k)
        end do
        
        ! Recursive calls
        FF_even = ifft_recursive_kernel(f_even, half_N)
        FF_odd  = ifft_recursive_kernel(f_odd, half_N)
        
        ! Recombine (Butterfly)
        do k = 1, half_N
            ! Fixed: PI is now defined
            w = exp(2.0_8 * PI * i_unit * (k - 1) / N)
            f_n(k)          = FF_even(k) + w * FF_odd(k)
            f_n(k + half_N) = FF_even(k) - w * FF_odd(k)
        end do
        
        ! Cleanup
        deallocate(f_even, f_odd, FF_even, FF_odd)
        
    end function ifft_recursive_kernel

    ! Cross-correlation using FFT: C(n) = sum_k s1(k) * s2(k+n)
    ! Using convolution theorem: corr(s1, s2) = IFFT(FFT(s1) * conj(FFT(s2)))
    function correlation_fft(s1, s2, N) result(corr)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: s1(N), s2(N)
        real(8) :: corr(N)
        complex(kind=8), allocatable :: s1_ext(:), s2_ext(:)
        complex(kind=8), allocatable :: S1_fft(:), S2_fft(:), C_fft(:)
        integer :: i, N_ext
        
        ! Extend to 2*N with zero padding
        N_ext = 2 * N
        allocate(s1_ext(N_ext), s2_ext(N_ext))
        allocate(S1_fft(N_ext), S2_fft(N_ext), C_fft(N_ext))
        
        ! Copy data and zero-pad
        do i = 1, N
            s1_ext(i) = cmplx(s1(i), 0.0d0, kind=8)
            s2_ext(i) = cmplx(s2(i), 0.0d0, kind=8)
        end do
        do i = N+1, N_ext
            s1_ext(i) = cmplx(0.0d0, 0.0d0, kind=8)
            s2_ext(i) = cmplx(0.0d0, 0.0d0, kind=8)
        end do
        
        ! FFT of both signals
        S1_fft = fft(s1_ext, N_ext)
        S2_fft = fft(s2_ext, N_ext)
        
        ! Multiply: S1 * conj(S2)
        do i = 1, N_ext
            C_fft(i) = S1_fft(i) * conjg(S2_fft(i))
        end do
        
        ! IFFT to get correlation
        s1_ext = ifft(C_fft, N_ext)
        
        ! Extract first N points and normalize by 1/N
        do i = 1, N
            corr(i) = real(s1_ext(i)) / N
        end do
        
        deallocate(s1_ext, s2_ext, S1_fft, S2_fft, C_fft)
        
    end function correlation_fft

    ! Autocorrelation using FFT: A(n) = sum_k s(k) * s(k+n)
    function autocorrelation_fft(s, N) result(acorr)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: s(N)
        real(8) :: acorr(N)
        complex(kind=8), allocatable :: s_ext(:)
        complex(kind=8), allocatable :: S_fft(:), A_fft(:)
        integer :: i, N_ext
        
        ! Extend to 2*N with zero padding
        N_ext = 2 * N
        allocate(s_ext(N_ext))
        allocate(S_fft(N_ext), A_fft(N_ext))
        
        ! Copy data and zero-pad
        do i = 1, N
            s_ext(i) = cmplx(s(i), 0.0d0, kind=8)
            s_ext(i+N) = cmplx(0.0d0, 0.0d0, kind=8)
        end do
        
        ! FFT of signal
        S_fft = fft(s_ext, N_ext)
        ! Multiply: S * conj(S) = |S|^2
        do i = 1, N_ext
            A_fft(i) = S_fft(i) * conjg(S_fft(i))
        end do
        
        ! IFFT to get autocorrelation
        s_ext = ifft(A_fft, N_ext)
        
        ! Extract first N points and normalize by 1/N
        do i = 1, N
            acorr(i) = real(s_ext(i)) / (N - i)
        end do
        
        deallocate(s_ext, S_fft, A_fft)
        
    end function autocorrelation_fft

    ! Direct correlation (for verification)
    function correlation_direct(s1, s2, N) result(corr)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: s1(N), s2(N)
        real(8) :: corr(N)
        integer :: nn, k
        
        do nn = 0, N-1
            corr(nn+1) = 0.0d0
            do k = 0, N-nn-1
                corr(nn+1) = corr(nn+1) + s1(k+1) * s2(k+nn+1)
            end do
            corr(nn+1) = corr(nn+1) / N
        end do
        
    end function correlation_direct

    ! Direct autocorrelation (for verification)
    function autocorrelation_direct(s, N) result(acorr)
        implicit none
        integer, intent(in) :: N
        real(8), intent(in) :: s(N)
        real(8) :: acorr(N)
        integer :: nn, k
        
        do nn = 0, N-1
            acorr(nn+1) = 0.0d0
            do k = 0, N-nn-1
                acorr(nn+1) = acorr(nn+1) + s(k+1) * s(k+nn+1)
            end do
            acorr(nn+1) = acorr(nn+1) / (N-nn)
        end do
        
    end function autocorrelation_direct

    subroutine gaussian_distribution(x, y, N, mu, sigma)
        implicit none
        integer, intent(in) :: N
        real(8), intent(out) :: x(N), y(N)
        real(8), intent(in) :: mu, sigma
        integer :: i
        real(8) :: xmin, xmax, dx
        
        xmin = mu - 4.0d0*sigma
        xmax = mu + 4.0d0*sigma
        dx = (xmax - xmin) / (N - 1)
        
        do i = 1, N
            x(i) = xmin + (i-1)*dx
            y(i) = exp(-0.5d0*((x(i)-mu)/sigma)**2) / (sigma*sqrt(2.0d0*PI))
        end do
    end subroutine gaussian_distribution

    subroutine mixed_frequencies(x, y, N, L, freqs, amplitudes, nfreq, periodic)
        implicit none
        integer, intent(in) :: N, nfreq
        real(8), intent(out) :: x(N), y(N)
        real(8), intent(in) :: L, freqs(nfreq), amplitudes(nfreq)
        logical, intent(in) :: periodic
        integer :: i, j
        real(8) :: dx, omega
        
        dx = L / N
        
        do i = 1, N
            x(i) = (i-1)*dx
            y(i) = 0.0d0
            do j = 1, nfreq
                if (periodic) then
                    omega = 2.0d0*PI*freqs(j)/L
                else
                    omega = 2.0d0*PI*freqs(j)
                end if
                y(i) = y(i) + amplitudes(j)*cos(omega*x(i))
            end do
        end do
    end subroutine mixed_frequencies

    subroutine write_real_data(filename, x, y, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        real(8), intent(in) :: x(N), y(N)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, N
            write(10, *) x(i), y(i)
        end do
        close(10)
    end subroutine write_real_data

    subroutine write_correlation_data(filename, lags, corr, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        integer, intent(in) :: lags(N)
        real(8), intent(in) :: corr(N)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, N
            write(10, *) lags(i), corr(i)
        end do
        close(10)
    end subroutine write_correlation_data

    subroutine write_complex_data(filename, k, f_k, N)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: N
        real(8), intent(in) :: k(N)
        complex(kind=8), intent(in) :: f_k(N)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, N
            write(10, *) k(i), abs(f_k(i)), real(f_k(i)), aimag(f_k(i))
        end do
        close(10)
    end subroutine write_complex_data

    subroutine write_timing_data(filename, N_values, times, npoints)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: npoints
        integer, intent(in) :: N_values(npoints)
        real(8), intent(in) :: times(npoints)
        integer :: i
        
        open(unit=10, file=filename, status='replace')
        do i = 1, npoints
            write(10, *) N_values(i), times(i)
        end do
        close(10)
    end subroutine write_timing_data
end module ft 
