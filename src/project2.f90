program accelerator_simulator
    implicit none
    
    ! Variable declarations
    real(8), parameter :: e_charge = 1.0602176634d-19   ! physical constants
    real(8) :: mass, charge                             ! particle properties
    real(8) :: x(3), v(3), a(3)                         ! position, velocity and acceleration
    real(8) :: E(3), B(3)                               ! electric and magnetic fields
    real(8) :: dt, time                                 ! simulation parameters
    real(8) :: r                                        ! radius
    integer :: steps, i

    ! Read initial values
    open(10, file="input.txt", status="old")
    close(10)

    mass = 2.324754d-26
    charge = 3.0d0*e_charge

    x = [0.0d0, 0.0d0, 0.0d0]
    v = [1.0d5, 0.0d0, 0.0d0]

    E = [0.0d0, 0.0d0, 0.0d0]
    B = [0.0d0, 0.0d0, 0.415d0]

    dt = 1.0d-10
    steps = 1000

    time = 0.0d0

    ! create output file
    open(20, file="output.txt", status="replace")
    write(20,*) time, x(1), x(2), x(3)

    ! main simulation loop
    do i = 1, steps
        ! calculate Lorentz force
        a = charge / mass * (E + cross_product(v,B))

        ! update velocity and position
        v = v + a*dt
        x = x + v*dt
        
        time = time + dt

        ! Check if particle hits a wall  ------------------------------
        !r = sqrt(x(1)**2 + x(2)**2)
        !if (r < 1.45d0 .or. r > 1.55d0) then
        !    print *, "Particle reached a wall"
        !    exit
        !end if

    ! Save position
        write(20,*) time, x(1), x(2), x(3)
    end do
    
    close(20)

    print *, "Simulation completed"
    print *, "Number of steps: ", steps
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


function in_sector(x, y, theta1, theta2) result(inside)
    implicit none

    real(8), intent(in) :: x, y, theta1, theta2
    real(8) :: theta
    logical :: inside

    theta = atan2(y, x)
    inside = theta >= theta1 .and. theta <= theta2
end function in_sector

end program accelerator_simulator

