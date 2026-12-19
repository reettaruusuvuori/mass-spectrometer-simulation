program accelerator_simulator
    implicit none

    #am i in the branch????
    
    ! physical constants
    real(8), parameter :: e_charge = 1.602176634d-19
    real(8), parameter :: atomic_mass = 1.660539068d-27

    !  input variables ------------------------------
    real(8) :: mass_number
    real(8) :: charge_number
    real(8) :: kinetic_energy_MeV
    real(8) :: x0, y0
    real(8) :: vx0, vy0
    real(8) :: Ex, Ey
    real(8) :: Bz
    real(8) :: dt
    integer :: steps

    integer :: ios
    integer :: file_size
    character(256) :: error_message
    character(256) :: test_line

    logical :: calculate_velocity


    ! particle variables
    real(8) :: mass, charge
    real(8) :: kinetic_energy
    real(8) :: v_initial

    ! position, velocity and acceleration
    real(8) :: x(2), v(2), a(2)

    ! electric and magnetic fields
    real(8) :: E(2)
    real(8) :: B

    ! simulation parameters
    real(8) :: time
    real(8) :: theoretical_radius
    integer :: i
    
    namelist /settings/ mass_number, charge_number, x0, y0, kinetic_energy_MeV, vx0, vy0, Ex, Ey, Bz, dt, steps, calculate_velocity
    ! Open input file 
    
    mass_number = 14.0d0
    charge_number = 3.0d0
    kinetic_energy_MeV = 12.0d0
    x0 = 0.0d0; y0 = 0.0d0
    vx0 = 0.0d0; vy0 = 0.0d0
    Ex = 0.0d0; Ey = 0.0d0
    Bz = 0.0d0
    dt = 1.0d-10
    steps = 1000
    calculate_velocity = .true.

    open(10, file="../run/input.txt", status="old", &
        action="read", form="formatted", &
        iostat=ios, iomsg=error_message)

    if (ios /= 0) then
        print *, "Error opening input file:", trim(error_message)
        stop 1
    end if

    inquire(unit=10, size=file_size)
    print *, "Input file size:", file_size
    print *, "Input file opened successfully"

    ! Print the actual file contents
    !rewind(10)

    !do
        !read(10, '(A)', iostat=ios) test_line
        read(10, nml=settings, iostat=ios, iomsg=error_message)

        if (ios /= 0) then
            print *, "Error reading namelist:", trim(error_message)
            close(10)
            stop 1
        end if
        close(10)
        print *, trim(test_line)
    !end do

    ! Return to the beginning before NAMELIST read
    !rewind(10)

    !print *, "Starting NAMELIST read..."

    !read(10, nml=settings, iostat=ios, iomsg=error_message)

    !if (ios /= 0) then
    !    print *, "Error reading namelist:", trim(error_message)
    !    print *, "IOSTAT =", ios
    !    close(10)
    !    stop 1
    !end if

    print *, "Namelist parameters read successfully"
    !close(10)

    ! Convert values to SI
    mass = mass_number * atomic_mass
    charge = charge_number * e_charge
    kinetic_energy = kinetic_energy_MeV * 1.0d6 * e_charge

    print *, "m =", mass
    print *, "A =", mass_number
    print *, "M =", atomic_mass
    print *, "E_k =", kinetic_energy_MeV

    ! Calculate initial velocity
    if (calculate_velocity) then

        if (mass <= 0.0d0 .or. kinetic_energy < 0.0d0) then
            print *, "error"
            stop
        end if

        v_initial = sqrt(2.0d0 * kinetic_energy / mass)
        vx0 = v_initial
        vy0 = 0.0d0

    end if

    ! initial conditions
    x = [x0, y0]
    v = [vx0, vy0]
    E = [Ex, Ey]
    B = Bz
    time = 0.0d0

    ! check input
    if (mass <= 0.0d0) then
        print *, "error: negative mass"
        stop
    end if
    
    if (dt <= 0.0d0 .or. steps <= 0) then
        print *, "settings error"
        stop
    end if

    ! calculate theoretical radius
    theoretical_radius = 0.0d0
    if (abs(B) > 0.0d0 .and. abs(charge) > 0.0d0) then
        theoretical_radius = mass * sqrt(v(1)**2 + v(2)**2) / (abs(charge) * abs(B))
    end if

    ! print used parameters (to check)
    print *, "A =", mass_number
    print *, "m = ", mass
    print *, "z =", charge_number
    print *, "Q =", charge
    print *, "E_k MeV =", kinetic_energy_MeV
    print *, "v =", v
    print *, "E =", E
    print *, "B =", B
    print *, "dt =", dt 
    print *, "steps =", steps
    print *, "r =", theoretical_radius

    ! create output file
    open(20, file="../run/output.txt", status="replace", action="write", iostat=ios, iomsg=error_message)
    if (ios /= 0) then
        print *, "Error creating output file:", trim(error_message)
        stop 1
    end if

    write(20, *) "time(s) x(m) y(m)"

    ! save initial position
    write(20, *) time, x(1), x(2)

    ! main simulation loop ------------------------------
    do i = 1, steps
        ! calculate Lorentz force
        a(1) = charge / mass * (E(1) + v(2)*B)
        a(2) = charge / mass * (E(2) - v(1)*B)

        ! update velocity, position and time
        x = x + v*dt
        v = v + a*dt
        time = time + dt

        ! save position
        write(20, *) time, x(1), x(2)
    end do
    close(20)

    ! finish simulation
    print *, "Simulation completed"
    print *, "Number of steps: ", steps
    print *, "Final position: ", x
    print *, "Final velocity: ", v

        ! Check if particle hits a wall  ------------------------------
        !r = sqrt(x(1)**2 + x(2)**2)
        !if (r < 1.45d0 .or. r > 1.55d0) then
        !    print *, "Particle reached a wall"
        !    exit
        !end if

        !logical function inside_magnet(x, y)
        !if (.not. inside_magnet(x(1), x(2))) then
            !print*, "Particle left the magnet"
            !exit
        !end if


contains

    !function cross_product(a, b) result(c)
        !real(8), intent(in) :: a(3), b(3)
        !real(8) :: c(3)
        !c(1) = a(2)*b(3) - a(3)*b(2)
        !c(2) = a(3)*b(1) - a(1)*b(3)
        !c(3) = a(1)*b(2) - a(2)*b(1)
    !end function cross_product


!function in_sector(x, y, theta1, theta2) result(inside)
    !implicit none

    !real(8), intent(in) :: x, y, theta1, theta2
    !real(8) :: theta
    !logical :: inside

    !theta = atan2(y, x)
    !inside = theta >= theta1 .and. theta <= theta2
!end function in_sector

end program accelerator_simulator


