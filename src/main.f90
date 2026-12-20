program accelerator_simulator
    implicit none
    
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
    logical :: calculate_velocity

    real(8) :: radius
    real(8) :: inner_wall, outer_wall
    real(8) :: B_used
    logical :: inside_magnet

    real(8) :: filter_radius
    real(8) :: filter_inner_wall, filter_outer_wall
    real(8) :: E_magnitude
    real(8) :: theta
    real(8) :: entry_angle, exit_angle

    integer :: io_status

    ! particle variables
    real(8) :: mass, charge
    real(8) :: kinetic_energy
    real(8) :: v_initial
    real(8) :: previous_y
    logical :: has_entered_magnet

    ! position, velocity and acceleration
    real(8) :: x(2), v(2), a(2)

    ! electric and magnetic fields
    real(8) :: E(2)
    real(8) :: B

    ! simulation parameters
    real(8) :: time
    real(8) :: theoretical_radius
    integer :: i
    
    ! Read input file 
    namelist /settings/ mass_number, charge_number, kinetic_energy_MeV, x0, y0, vx0, vy0, Ex, Ey, Bz, dt, steps, calculate_velocity
    
    open(10, file="input.txt", status="old", action="read", iostat=io_status)

    if (io_status /= 0) then
        print *, "Error opening input.txt"
        stop
    end if

    read(10, nml=settings, iostat=io_status)

    !if (io_status /= 0) then
        !print *, "Error reading input.txt"
        !close(10)
        !stop
    !end if

    close(10)

    ! Convert values to SI
    mass = mass_number * atomic_mass
    charge = charge_number * e_charge
    kinetic_energy = kinetic_energy_MeV * 1.0d6 * e_charge

    ! Calculate initial velocity
    if (calculate_velocity) then

        if (mass <= 0.0d0 .or. kinetic_energy < 0.0d0) then
            print *, "error"
            stop
        end if

        v_initial = sqrt(2.0d0 * kinetic_energy / mass)
        vx0 = v_initial
        vy0 = 0.0d0

        filter_radius = 1.2d0
        E_magnitude = mass * v_initial**2 / (abs(charge)* filter_radius)
        ! E_magnitude = xd0 * E_magnitude  ! change x to 1.2 if too high and 0.8 if too low
        print *, "Required filter E =", E_magnitude, "V/m"

    end if

    ! initial conditions
    x = [x0, y0]
    v = [vx0, vy0]
    E = [Ex, Ey]
    B = Bz
    time = 0.0d0
    inner_wall = 1.45d0
    outer_wall = 1.55d0

    filter_inner_wall = 1.19d0
    filter_outer_wall = 1.21d0

    entry_angle = 150.0d0 * acos(-1.0d0) / 180.0d0
    exit_angle = 120.0d0 * acos(-1.0d0) / 180d0

    ! initial position
    x(1) = filter_radius * cos(entry_angle)
    x(2) = filter_radius * sin(entry_angle)

    ! initial velocity
    v(1) = v_initial * sin(entry_angle)
    v(2) = -v_initial * cos(entry_angle)

    ! check input
    if (mass <= 0.0d0) then
        print *, "error: negative mass"
        stop
    end if
    
    if (dt <= 0.0d0 .or. steps <= 0) then
        print *, "invalid timestep or number of steps"
        stop
    end if

    if (mass_number <= 0.0d0) then
        print *, "error: negative mass number"
        stop
    end if

    if (charge_number == 0.0d0) then
        print *, "error: charge number cannot be zero"
        stop
    end if

    if (kinetic_energy_MeV <= 0.0d0) then
        print *, "error: kinetic energy negative"
        stop
    end if

    ! calculate theoretical radius
    !theoretical_radius = 0.0d0
    !if (abs(B) > 0.0d0 .and. abs(charge) > 0.0d0) then
        !theoretical_radius = mass * sqrt(v(1)**2 + v(2)**2) / (abs(charge) * abs(B))
    !end if

    ! expected magnetic radius
    print *, "Expected magnetic radius for different masses"
        do i = 10, 18, 1
            mass = dble(i) * atomic_mass

            theoretical_radius = sqrt(2.0d0 * mass * kinetic_energy / (abs(charge) * abs(B)))
            print *, "mass number =", i, ", ", "radius:", theoretical_radius
        end do

    ! print used parameters (to check)
    !print *, "A =", mass_number
    !print *, "m = ", mass
    !print *, "z =", charge_number
    !print *, "Q =", charge
    !print *, "E_k MeV =", kinetic_energy_MeV
    !print *, "v =", v
    !print *, "E =", E
    !print *, "B =", B
    !print *, "dt =", dt 
    !print *, "steps =", steps
    !print *, "r =", theoretical_radius

    ! create output file
    open(20, file="output.txt", status="replace")
    !write(20, *) "time(s) x(m) y(m)"

    ! save initial position
    write(20, *) time, x(1), x(2)

    has_entered_magnet = .false.
    ! Magnetic field -------------------------------------
    do i = 1, steps
        ! distance from the centre of curvature
        radius = sqrt(x(1)**2 + x(2)**2)

        ! check is the particle inside the magnet
        inside_magnet = ((x(1) >= 0.0d0 .and. x(2) >= 0.0d0 .and. radius >= inner_wall .and. radius <= outer_wall))

        ! magnetic field is zero outside the magnet
        B_used = 0.0d0

        if (inside_magnet) then
            B_used = B
            has_entered_magnet = .true.
        else
            B_used = 0.0d0
        end if

        if (inside_magnet .and. B_used /= 0.0d0) then
            if (mod(i, 100) == 0) then
            end if
        end if

        ! calculate Lorentz force
        a(1) = charge / mass * (E(1) + v(2)*B_used)
        a(2) = charge / mass * (E(2) - v(1)*B_used)

        ! Euler integration
        previous_y = x(2)
        v = v + a*dt
        x = x + v*dt
        time = time + dt


        ! save position
        write(20, *) time, x(1), x(2)

        ! check outer magnet wall
        radius = sqrt(x(1)**2 + x(2)**2)

        if (radius > outer_wall) then
            print *, "Particle hit magnet's outer wall"
            exit
        end if

        if (radius < inner_wall) then
            print *, "Particle hit magnet's inner wall"
            exit
        end if
        ! check if particle reached the exit
        if (has_entered_magnet .and. previous_y > 0.0d0 .and. x(2) <= 0.0d0 .and. x(1) > 0.0d0) then
            print *, "Particle reached magnet's exit"
            exit
        end if
    end do


    ! Electric field -------------------------------------
    do i = 1, steps
        radius = sqrt(x(1)**2 + x(2)**2)
        theta = atan2(x(2), x(1))

        ! check if particle is inside the filter's walls
        if (radius < filter_inner_wall .or. radius > filter_outer_wall) then
            print *, "Particle hit filter's wall"
            exit
        end if
    
        ! electric field points towards the centre
        E(1) = -E_magnitude * x(1) / radius
        E(2) = -E_magnitude * x(2) / radius

        ! no magnetic field in the filter
        B_used = 0.0d0

        ! Lorentz acceleration
        a(1) = charge / mass * E(1)
        a(2) = charge / mass * E(2)

        ! Euler integration
        v = v + a*dt
        x = x + v*dt
        time = time + dt

        write(20, *) time, x(1), x(2)

        ! check if particle has reached exit angle
        theta = atan2(x(2), x(1))

        if (theta <= exit_angle) then
            print *, "Particle reached the filter exit"
            exit
        end if
    end do

    close(20)

    ! finish simulation
    print *, "Simulation completed"
    print *, "Number of steps: ", steps
    print *, "Final position: ", x
    print *, "Final velocity: ", v

contains

end program accelerator_simulator


