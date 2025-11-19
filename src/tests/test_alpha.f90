program autocorrelation_analysis
    use ft
    implicit none

    integer, parameter :: num_samples = 1024
    integer, parameter :: alpha_size = 4
    real(8), parameter :: domain_length = 6.0d0 * PI
    real(8) :: alphas(alpha_size) ! Noise factors
    real(8), parameter :: frequency = 4.0d0  ! Cosine frequency
    
    real(8) :: x_signal(num_samples), y_signal(num_samples)
    real(8) :: autocorr_result(alpha_size, num_samples)
    real(8) :: noise_value
    integer :: lags(num_samples)
    integer :: ii, j
    real(8) :: dx_step, omega_val

    alphas = [0.1, 1.0, 2.0, 5.0]
   
    ! Initialize random seed
    call random_seed()
    
    ! Generate signal: cos(omega*x) + alpha * noise
    dx_step = domain_length / num_samples
    omega_val = 2.0d0 * PI * frequency / domain_length
  
    do j = 1, alpha_size
        do ii = 1, num_samples
            x_signal(ii) = (ii - 1) * dx_step
            
            ! Generate random noise in range [-1, 1]
            call random_number(noise_value)
            noise_value = 2.0d0 * noise_value - 1.0d0
            
            ! Signal = cosine + alphas(j) * noise
            y_signal(ii) = cos(omega_val * x_signal(ii)) + alphas(j) * noise_value
        end do
        
        ! Calculate autocorrelation using FFT
        autocorr_result(j, :) = autocorrelation_fft(y_signal, num_samples)
        
        ! Write autocorrelation to file
        
     
    end do

    do ii = 1, num_samples
        x_signal(ii) = (ii - 1) * dx_step
    end do 

    open(unit=10, file="alphas.dat")
    do ii = 0, num_samples
        write(10, *), x_signal(ii), autocorr_result(:, ii)
    end do
    close(unit=10)

    print *, 'Domain length: ', domain_length
    print *, 'Number of samples: ', num_samples
end program autocorrelation_analysis
