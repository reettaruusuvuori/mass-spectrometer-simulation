program test_namelist
    implicit none

    real(8) :: mass_number
    real(8) :: charge_number
    real(8) :: kinetic_energy_MeV
    logical :: calculate_velocity
    real(8) :: x0, y0, vx0, vy0
    real(8) :: Ex, Ey, Bz, dt

    integer :: steps, ios
    character(len=256) :: message

    namelist /settings/ mass_number, charge_number, &
    kinetic_energy_MeV, x0, y0, vx0, vy0, &
    Ex, Ey, Bz, dt, steps, calculate_velocity

    message = ""

    open(unit=10, file="../run/input.txt", &
        status="old", action="read", &
        iostat=ios, iomsg=message)

    if (ios /= 0) then
        print *, "Open error:", trim(message)
        stop
    end if

    rewind(10)

    read(unit=10, nml=settings, iostat=ios, iomsg=message)

    print *, "IOSTAT:", ios
    print *, "Error message:", trim(message)

    if (ios == 0) then
        print *, "Mass:", mass_number
        print *, "Charge:", charge_number
        print *, "Energy:", kinetic_energy_MeV
        print *, "x0:", x0
        print *, "Calculate velocity:", calculate_velocity
    end if

    close(10)

end program test_namelist

