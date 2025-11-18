program test_gaussian
    use ft
    implicit none
    integer, parameter :: N = 512
    real(8) :: x(N), y(N)
    complex(kind=8) :: y_complex(N), f_k(N)
    real(8) :: k_vals(N)
    integer :: i
    
    print *, "Testing FFT on Gaussian distribution"
    
    ! Generate Gaussian
    call gaussian_distribution(x, y, N, 0.0d0, 1.0d0)
    
    ! Convert to complex for FFT
    do i = 1, N
        y_complex(i) = cmplx(y(i), 0.0d0, kind=8)
    end do
    
    ! Compute FFT
    f_k = fft(y_complex, N)
    
    ! Generate frequency values
    do i = 1, N
        if (i <= N/2 + 1) then
            k_vals(i) = real(i-1, 8)
        else
            k_vals(i) = real(i-1-N, 8)
        end if
    end do
    
    ! Write output files
    call write_real_data('gaussian_input.dat', x, y, N)
    call write_complex_data('gaussian_fft.dat', k_vals, f_k, N)
    
    print *, "Data written successfully"
    
end program test_gaussian
