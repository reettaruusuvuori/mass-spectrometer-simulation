program accelerator_simulator
    implicit none
    
    real(8), parameter :: e = 1.0602176634e-19  ! physical constants
    real(8) :: mass, charge                     ! particle properties
    real(8) :: x(3), v(3), a(3)                 ! position, velocity and acceleration
    real(8) :: Efield(3), Bfield(3)             ! electric and magnetic fields
    real(8) :: dt, time                         ! simulation parameters
    integer :: steps, i

    ! Read initial values
    open(10, file="input.txt", status="old")
    close(10)

    mass = 2.324754e-26
    charge = 4.806530e-19

    x = 0.0d0
    v = [1.0d5, 0.0d0, 0.0d0]

    Efield = 0.0d0
    Bfield = 0.0d0

    dt = 1.0d-10
    steps = 1000

    time = 0.0d0

    ! create output file
    open(20, file="output.txt", status="replace")
    write(20,*) time, x(1), x(2), x(3)

    ! main simulation loop
    do i = 1, steps
        ! calculate Lorentz force
        a = e / mass * (Efield + cross_product(v,Bfield))

        ! update velocity and position
        v = v + a*dt
        x = x + v*dt
        
        time = time + dt

        write(20,*) time, x(1), x(2), x(3)
    end do
    
    close(20)

    print *, "Simulation completed"
    print *, "Final position: ", x
    print *, "Final velocity: ", v

contains

    function cross_product(a, b) result(c)
        real(8), intent(in) :: a(3), b(3)
        real(8) :: c(3)
        c(1) = a(2)*b(3) - a(3)*b(2)
        c(2) = a(3)*b(1) - a(1)*b(3)
        c(3) = a(1)*b(2) - a(2)*b(1)
    end function cross_product

end program accelerator_simulator

