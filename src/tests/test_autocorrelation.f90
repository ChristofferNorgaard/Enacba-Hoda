program autocorrelation_analysis
    use ft
    implicit none
    
    integer, parameter :: num_samples = 1024
    real(8), parameter :: domain_length = 6.0d0 * PI
    real(8), parameter :: alpha = 0.3d0  ! Noise factor
    real(8), parameter :: frequency = 4.0d0  ! Cosine frequency
    
    real(8) :: x_signal(num_samples), y_signal(num_samples)
    real(8) :: autocorr_result(num_samples)
    real(8) :: noise_value
    integer :: lags(num_samples)
    integer :: ii
    real(8) :: dx_step, omega_val
    
    ! Initialize random seed
    call random_seed()
    
    ! Generate signal: cos(omega*x) + alpha * noise
    dx_step = domain_length / num_samples
    omega_val = 2.0d0 * PI * frequency / domain_length
    
    do ii = 1, num_samples
        x_signal(ii) = (ii - 1) * dx_step
        
        ! Generate random noise in range [-1, 1]
        call random_number(noise_value)
        noise_value = 2.0d0 * noise_value - 1.0d0
        
        ! Signal = cosine + alpha * noise
        y_signal(ii) = cos(omega_val * x_signal(ii)) + alpha * noise_value
    end do
    
    ! Calculate autocorrelation using FFT
    autocorr_result = autocorrelation_fft(y_signal, num_samples)
    
    ! Write autocorrelation to file
    do ii = 1, num_samples
        x_signal(ii) = (ii - 1) * dx_step
    end do 
   ! Write signal to file
    call write_real_data('signal.dat', x_signal, y_signal, num_samples)
   
    call write_real_data('autocorrelation.dat', x_signal, autocorr_result, num_samples)

    print *, 'Signal written to signal.dat'
    print *, 'Autocorrelation written to autocorrelation.dat'
    print *, 'Domain length: ', domain_length
    print *, 'Number of samples: ', num_samples
    print *, 'Noise factor (alpha): ', alpha
    
end program autocorrelation_analysis
