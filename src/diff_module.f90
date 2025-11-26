module diff
    implicit none
    private
    
    ! Public procedures
    public :: euler, heun, midpoint, rku4, rkf, pc4
    
contains

    !---------------------------------------------------------------------------
    ! Euler's method to solve x' = f(x,t) with x(t(1)) = x0
    !---------------------------------------------------------------------------
    subroutine euler(f, x0, t, nt, x)
        implicit none
        integer, intent(in) :: nt
        real(8), intent(in) :: x0, t(nt)
        real(8), intent(out) :: x(nt)
        real(8) :: h
        integer :: i
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        x(1) = x0
        do i = 1, nt - 1
            h = t(i+1) - t(i)
            x(i+1) = x(i) + h * f(x(i), t(i))
        end do
    end subroutine euler

    !---------------------------------------------------------------------------
    ! Heun's method to solve x' = f(x,t) with x(t(1)) = x0
    !---------------------------------------------------------------------------
    subroutine heun(f, x0, t, nt, x)
        implicit none
        integer, intent(in) :: nt
        real(8), intent(in) :: x0, t(nt)
        real(8), intent(out) :: x(nt)
        real(8) :: h, k1, k2
        integer :: i
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        x(1) = x0
        do i = 1, nt - 1
            h = t(i+1) - t(i)
            k1 = h * f(x(i), t(i))
            k2 = h * f(x(i) + k1, t(i+1))
            x(i+1) = x(i) + (k1 + k2) / 2.0d0
        end do
    end subroutine heun

    !---------------------------------------------------------------------------
    ! Second-order Runge-Kutta method (Midpoint method)
    !---------------------------------------------------------------------------
    subroutine midpoint(f, x0, t, nt, x)
        implicit none
        integer, intent(in) :: nt
        real(8), intent(in) :: x0, t(nt)
        real(8), intent(out) :: x(nt)
        real(8) :: h, k1
        integer :: i
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        x(1) = x0
        do i = 1, nt - 1
            h = t(i+1) - t(i)
            k1 = h * f(x(i), t(i)) / 2.0d0
            x(i+1) = x(i) + h * f(x(i) + k1, t(i) + h / 2.0d0)
        end do
    end subroutine midpoint

    !---------------------------------------------------------------------------
    ! Fourth-order Runge-Kutta method
    !---------------------------------------------------------------------------
    subroutine rku4(f, x0, t, nt, x)
        implicit none
        integer, intent(in) :: nt
        real(8), intent(in) :: x0, t(nt)
        real(8), intent(out) :: x(nt)
        real(8) :: h, k1, k2, k3, k4
        integer :: i
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        x(1) = x0
        do i = 1, nt - 1
            h = t(i+1) - t(i)
            k1 = h * f(x(i), t(i))
            k2 = h * f(x(i) + 0.5d0 * k1, t(i) + 0.5d0 * h)
            k3 = h * f(x(i) + 0.5d0 * k2, t(i) + 0.5d0 * h)
            k4 = h * f(x(i) + k3, t(i+1))
            x(i+1) = x(i) + (k1 + 2.0d0 * (k2 + k3) + k4) / 6.0d0
        end do
    end subroutine rku4

    !---------------------------------------------------------------------------
    ! Runge-Kutta-Fehlberg method with adaptive step size
    !---------------------------------------------------------------------------
    subroutine rkf(f, a, b, x0, tol, hmax, hmin, t, x, npts)
        implicit none
        real(8), intent(in) :: a, b, x0, tol, hmax, hmin
        real(8), allocatable, intent(out) :: t(:), x(:)
        integer, intent(out) :: npts
        real(8) :: tcur, xcur, h, k1, k2, k3, k4, k5, k6, r, delta
        integer :: capacity, i
        
        ! Coefficients for independent variable
        real(8), parameter :: a2 = 2.5d-1, a3 = 3.75d-1
        real(8), parameter :: a4 = 9.230769230769231d-1
        real(8), parameter :: a5 = 1.0d0, a6 = 5.0d-1
        
        ! Coefficients for dependent variable
        real(8), parameter :: b21 = 2.5d-1
        real(8), parameter :: b31 = 9.375d-2, b32 = 2.8125d-1
        real(8), parameter :: b41 = 8.793809740555303d-1
        real(8), parameter :: b42 = -3.277196176604461d0
        real(8), parameter :: b43 = 3.320892125625853d0
        real(8), parameter :: b51 = 2.032407407407407d0
        real(8), parameter :: b52 = -8.0d0
        real(8), parameter :: b53 = 7.173489278752436d0
        real(8), parameter :: b54 = -2.058966861598441d-1
        real(8), parameter :: b61 = -2.962962962962963d-1
        real(8), parameter :: b62 = 2.0d0
        real(8), parameter :: b63 = -1.381676413255361d0
        real(8), parameter :: b64 = 4.529727095516569d-1
        real(8), parameter :: b65 = -2.75d-1
        
        ! Coefficients for error estimate
        real(8), parameter :: r1 = 2.777777777777778d-3
        real(8), parameter :: r3 = -2.994152046783626d-2
        real(8), parameter :: r4 = -2.919989367357789d-2
        real(8), parameter :: r5 = 2.0d-2
        real(8), parameter :: r6 = 3.636363636363636d-2
        
        ! Coefficients for 4th order estimate
        real(8), parameter :: c1 = 1.157407407407407d-1
        real(8), parameter :: c3 = 5.489278752436647d-1
        real(8), parameter :: c4 = 5.353313840155945d-1
        real(8), parameter :: c5 = -2.0d-1
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        ! Initialize
        capacity = 1000
        allocate(t(capacity), x(capacity))
        
        tcur = a
        xcur = x0
        h = hmax
        npts = 1
        t(1) = tcur
        x(1) = xcur
        
        do while (tcur < b)
            ! Adjust step size at end
            if (tcur + h > b) then
                h = b - tcur
            end if
            
            ! Compute k values
            k1 = h * f(xcur, tcur)
            k2 = h * f(xcur + b21 * k1, tcur + a2 * h)
            k3 = h * f(xcur + b31 * k1 + b32 * k2, tcur + a3 * h)
            k4 = h * f(xcur + b41 * k1 + b42 * k2 + b43 * k3, tcur + a4 * h)
            k5 = h * f(xcur + b51 * k1 + b52 * k2 + b53 * k3 + b54 * k4, &
                       tcur + a5 * h)
            k6 = h * f(xcur + b61 * k1 + b62 * k2 + b63 * k3 + b64 * k4 + &
                       b65 * k5, tcur + a6 * h)
            
            ! Compute error estimate
            r = abs(r1 * k1 + r3 * k3 + r4 * k4 + r5 * k5 + r6 * k6) / h
            
            if (r <= tol) then
                ! Accept step
                tcur = tcur + h
                xcur = xcur + c1 * k1 + c3 * k3 + c4 * k4 + c5 * k5
                npts = npts + 1
                
                ! Expand arrays if needed
                if (npts > capacity) then
                    capacity = capacity * 2
                    call expand_arrays(t, x, npts-1, capacity)
                end if
                
                t(npts) = tcur
                x(npts) = xcur
            end if
            
            ! Compute next step size
            delta = 0.84d0 * (tol / r)**0.25d0
            delta = min(max(delta, 0.1d0), 4.0d0)
            h = h * delta
            
            if (h > hmax) then
                h = hmax
            else if (h < hmin) then
                write(*,*) 'Error: stepsize should be smaller than ', hmin
                exit
            end if
        end do
        
        ! Trim arrays to actual size
        call trim_arrays(t, x, npts)
        
    end subroutine rkf
    
    !---------------------------------------------------------------------------
    ! Helper subroutine to expand arrays
    !---------------------------------------------------------------------------
    subroutine expand_arrays(t, x, old_size, new_size)
        real(8), allocatable, intent(inout) :: t(:), x(:)
        integer, intent(in) :: old_size, new_size
        real(8), allocatable :: temp_t(:), temp_x(:)
        
        allocate(temp_t(new_size), temp_x(new_size))
        temp_t(1:old_size) = t(1:old_size)
        temp_x(1:old_size) = x(1:old_size)
        deallocate(t, x)
        allocate(t(new_size), x(new_size))
        t = temp_t
        x = temp_x
        deallocate(temp_t, temp_x)
    end subroutine expand_arrays
    
    !---------------------------------------------------------------------------
    ! Helper subroutine to trim arrays
    !---------------------------------------------------------------------------
    subroutine trim_arrays(t, x, final_size)
        real(8), allocatable, intent(inout) :: t(:), x(:)
        integer, intent(in) :: final_size
        real(8), allocatable :: temp_t(:), temp_x(:)
        
        allocate(temp_t(final_size), temp_x(final_size))
        temp_t = t(1:final_size)
        temp_x = x(1:final_size)
        deallocate(t, x)
        allocate(t(final_size), x(final_size))
        t = temp_t
        x = temp_x
        deallocate(temp_t, temp_x)
    end subroutine trim_arrays

    !---------------------------------------------------------------------------
    ! Adams-Bashforth-Moulton 4th order predictor-corrector method
    !---------------------------------------------------------------------------
    subroutine pc4(f, x0, t, nt, x)
        implicit none
        integer, intent(in) :: nt
        real(8), intent(in) :: x0, t(nt)
        real(8), intent(out) :: x(nt)
        real(8) :: h, f0, f1, f2, f3, k1, k2, k3, k4, w, fw
        integer :: i, nstart
        
        interface
            function f(xval, tval)
                real(8) :: f
                real(8), intent(in) :: xval, tval
            end function f
        end interface
        
        x(1) = x0
        
        ! Start with 4th order Runge-Kutta for first 3 steps
        f1 = 0.0d0
        f2 = 0.0d0
        f3 = 0.0d0
        
        nstart = min(3, nt - 1)
        do i = 1, nstart
            h = t(i+1) - t(i)
            f0 = f(x(i), t(i))
            k1 = h * f0
            k2 = h * f(x(i) + 0.5d0 * k1, t(i) + 0.5d0 * h)
            k3 = h * f(x(i) + 0.5d0 * k2, t(i) + 0.5d0 * h)
            k4 = h * f(x(i) + k3, t(i+1))
            x(i+1) = x(i) + (k1 + 2.0d0 * (k2 + k3) + k4) / 6.0d0
            f3 = f2
            f2 = f1
            f1 = f0
        end do
        
        ! Adams-Bashforth-Moulton predictor-corrector
        do i = 4, nt - 1
            h = t(i+1) - t(i)
            f0 = f(x(i), t(i))
            
            ! Predictor (Adams-Bashforth)
            w = x(i) + h * (55.0d0 * f0 - 59.0d0 * f1 + 37.0d0 * f2 - &
                            9.0d0 * f3) / 24.0d0
            fw = f(w, t(i+1))
            
            ! Corrector (Adams-Moulton)
            x(i+1) = x(i) + h * (9.0d0 * fw + 19.0d0 * f0 - 5.0d0 * f1 + &
                                 f2) / 24.0d0
            
            f3 = f2
            f2 = f1
            f1 = f0
        end do
    end subroutine pc4

end module diff
